"""Select protein representatives and retain their original query membership."""

import csv
from collections import Counter, defaultdict
from heapq import heapify, heappop, heappush
from math import fsum, isfinite
from pathlib import Path
from tempfile import TemporaryDirectory

from . import pipeline as pf


def read_query_metadata(path, records):
    metadata = dict.fromkeys(records, ("", 1.0))
    if path is None:
        return metadata

    seen = set()
    with Path(path).expanduser().open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if "query_id" not in (reader.fieldnames or ()):
            raise ValueError("Query metadata TSV must contain a query_id column")
        for row in reader:
            name = row["query_id"]
            if name not in records or name in seen:
                raise ValueError(f"Unknown or duplicate query identifier in metadata: {name!r}")
            seen.add(name)
            try:
                weight = float(row.get("weight") or "1")
            except ValueError:
                raise ValueError(f"Invalid weight for query {name!r}") from None
            if not isfinite(weight) or weight < 0:
                raise ValueError(f"Weight for query {name!r} must be finite and nonnegative")
            metadata[name] = ((row.get("orthogroup") or "").strip(), weight)
    return metadata


def _alignment_edges(proteins, groups, identity, coverage, threads, destination):
    edges = {name: {name: 1.0} for name in proteins}
    if max(Counter(groups.values()).values(), default=0) < 2:
        return edges

    with TemporaryDirectory(prefix=".query-clustering-", dir=destination) as temporary:
        work = Path(temporary)
        ids = {f"p{i}": name for i, name in enumerate(sorted(proteins), 1)}
        pf._write_fasta(work / "queries.faa", ((key, proteins[name]) for key, name in ids.items()))
        command = [
            "mmseqs", "easy-search", "queries.faa", "queries.faa", "alignments.tsv", "tmp",
            "--dbtype", "1", "--search-type", "1", "--min-seq-id", str(identity),
            "-c", str(coverage), "--cov-mode", "0", "--alignment-mode", "3", "-a", "1",
            "--threads", str(threads), "--max-seqs", str(len(ids)),
            "--format-output", "query,target,nident,alnlen,qstart,qend,tstart,tend",
        ]
        try:
            pf._run(command, work / "mmseqs.log", work)
        except FileNotFoundError:
            raise FileNotFoundError(
                "MMseqs2 (mmseqs) is required for query clustering. Install it or set query_deduplication=False "
                "(--no-query-deduplication)."
            ) from None
        except pf._ToolError as error:
            if "No k-mer could be extracted for the database" not in str(error):
                raise
            pf._LOG.warning("MMseqs2 could not seed this query set. Using exact query deduplication.")
            return edges

        have_rows = have_counts = False
        with (work / "alignments.tsv").open() as handle:
            for line in handle:
                q, t, *fields = line.rstrip("\n").split("\t")
                q, t = ids[q], ids[t]
                matches, length, qstart, qend, tstart, tend = map(int, fields)
                have_rows = True
                have_counts |= matches > 0
                if q == t or groups[q] != groups[t]:
                    continue
                similarity = matches / length
                if (similarity < identity or (qend - qstart + 1) / len(proteins[q]) < coverage
                        or (tend - tstart + 1) / len(proteins[t]) < coverage):
                    continue
                edges[q][t] = edges[t][q] = max(similarity, edges[q].get(t, 0.0))
        if have_rows and not have_counts:
            raise ValueError("MMseqs2 returned alignments without residue identity counts")
    return edges


def _select_representatives(proteins, edges):
    pool = set(proteins)

    def rank(name):
        hits = pool.intersection(edges[name])
        return -len(hits), -fsum(edges[name][hit] for hit in hits), -len(proteins[name]), name

    queue = [rank(name) for name in pool]
    heapify(queue)
    while queue:
        previous = heappop(queue)
        name = previous[-1]
        if name not in pool:
            continue
        current = rank(name)
        # A stored rank can only get worse when neighbors are removed.
        if current != previous:
            heappush(queue, current)
            continue
        hits = pool.intersection(edges[name])
        pool.difference_update(hits)
        yield name, hits


def cluster_queries(records, metadata, identity, coverage, threads, destination):
    """Map each original query to a directly aligned representative."""
    exact = defaultdict(list)
    for name, protein in records.items():
        exact[metadata[name][0], protein].append(name)
    exact_members = {min(names): names for names in exact.values()}
    proteins = {name: records[name] for name in exact_members}
    groups = {name: metadata[name][0] for name in proteins}
    edges = _alignment_edges(proteins, groups, identity, coverage, threads, destination)
    return {
        member: rep
        for rep, hits in _select_representatives(proteins, edges)
        for hit in hits
        for member in exact_members[hit]
    }
