"""Batch miniprot searches and resume multi-query runs."""

from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
import csv
import fcntl
import hashlib
import json
from math import fsum
from pathlib import Path
from tempfile import TemporaryDirectory

from . import pipeline as pf
from ._indexes import file_signature
from ._parallel import completed_windows
from ._queries import cluster_queries


def _atomic_text(path, write):
    pending = path.with_name(path.name + ".partial")
    with pending.open("w", newline="") as handle:
        write(handle)
    pending.replace(path)


def _checked_command(args, output):
    pending = output.with_name(output.name + ".partial")
    pf._run(args, pending, output.parent)
    log = pending.with_name(pending.name + ".stderr")
    if log.exists():
        log.replace(output.with_name(output.name + ".stderr"))
    pending.replace(output)


def _scan_batch(target, genome, query_path, batch_dir, index_cache, parameters):
    threads, max_hits = parameters["threads"], parameters["max_hits"]
    max_intron = parameters.get("miniprot_max_intron_bp")
    batch_dir.mkdir(exist_ok=True)
    if parameters["miniprot_mode"] == "genome":
        output = batch_dir / "genome.gff3"
        if not output.is_file():
            reference = index_cache.reference("genome", threads, target=target)
            _checked_command([*pf._genome_miniprot_args(threads, max_hits, max_intron),
                              str(reference), str(query_path)], output)
        return [(output, 0)]

    options = [option for option in pf._windowed_miniprot_args(max_hits, max_intron) if option != "--aln"]
    manifest = batch_dir / "windows.tsv"
    partial_manifest = manifest.with_suffix(".tsv.partial")
    with partial_manifest.open("w") as handle:
        def scan(window):
            name, contig, offset, sequence = window
            output = batch_dir / f"{name}.gff3"
            if not output.is_file():
                reference = index_cache.reference(
                    name, 1, write_window=lambda path: pf._write_fasta(path, [(contig, sequence)]),
                )
                _checked_command([*options, str(reference), str(query_path)], output)
            return output, offset

        results = sorted(completed_windows(pf._miniprot_windows(genome, handle), scan, threads))
    partial_manifest.replace(manifest)
    return results


def _write_summary(destination, entries, support, metadata):
    locations = defaultdict(set)
    fields = None
    summary = destination / "loci.tsv"
    with summary.with_suffix(".tsv.partial").open("w", newline="") as handle:
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        for key, query_id, _ in entries:
            result = destination / "queries" / key
            with (result / "loci.tsv").open() as loci:
                reader = csv.reader(loci, delimiter="\t")
                header = next(reader)
                if fields is None:
                    fields = header
                    out.writerow(["query_id", *fields])
                out.writerows([query_id, *row] for row in reader)
            for locus in json.loads((result / "evidence.json").read_text())["loci"]:
                for model in locus["models"]:
                    if model["id"] == locus["selected_model"]:
                        coords = tuple(map(tuple, model["blocks"]))
                        locations[model["contig"], model["strand"], coords].add(query_id)
                        break
    summary.with_suffix(".tsv.partial").replace(summary)

    def write_support(handle):
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        out.writerow(("contig", "strand", "cds_1based_inclusive", "query_count", "query_ids_json",
                      "represented_query_count", "support_weight", "orthogroup_ids_json"))
        for (contig, strand, coords), query_ids in sorted(locations.items()):
            blocks = ",".join(f"{start + 1}-{end}" for start, end in coords)
            identifiers = sorted(query_ids)
            members = sum(support[name][0] for name in identifiers)
            weight = fsum(support[name][1] for name in identifiers)
            groups = sorted({metadata[name][0] for name in identifiers if metadata[name][0]})
            out.writerow((contig, strand, blocks, len(identifiers), json.dumps(identifiers, ensure_ascii=False),
                          members, weight, json.dumps(groups, ensure_ascii=False)))

    _atomic_text(destination / "locus_support.tsv", write_support)


def _query_plan(records, metadata, clustering, threads, destination):
    mapping = destination / "query_members.tsv"
    if mapping.exists():
        with mapping.open(newline="") as handle:
            membership = {}
            for row in csv.DictReader(handle, delimiter="\t"):
                name = row["member_id"]
                if name in membership:
                    raise ValueError(f"Duplicate query member {name!r} in {mapping}")
                membership[name] = row["representative_id"]
        if (membership.keys() != records.keys()
                or any(membership.get(rep) != rep or metadata[name][0] != metadata[rep][0]
                       for name, rep in membership.items())):
            raise ValueError(f"Invalid query membership in {mapping}")
    else:
        if clustering is not None and ((destination / "queries").exists() or (destination / "raw").exists()):
            raise ValueError(f"Cannot resume a clustered run without {mapping}")
        membership = (
            cluster_queries(records, metadata, clustering["min_identity"], clustering["min_coverage"],
                            threads, destination)
            if clustering is not None else {name: name for name in records}
        )

        def write_members(handle):
            out = csv.writer(handle, delimiter="\t", lineterminator="\n")
            out.writerow(("representative_id", "member_id", "orthogroup", "member_weight"))
            out.writerows((membership[name], name, *metadata[name]) for name in records)

        _atomic_text(mapping, write_members)

    weights = defaultdict(list)
    for name, rep in membership.items():
        weights[rep].append(metadata[name][1])
    support = {rep: (len(values), fsum(values)) for rep, values in weights.items()}
    entries = [(f"q{index:06d}", name, protein) for index, (name, protein) in enumerate(records.items(), 1)
               if name in support]
    pf._LOG.info("Using %d representatives for %d input queries", len(entries), len(records))
    representatives = destination / "query_representatives.faa"
    pending = representatives.with_suffix(".faa.partial")
    pf._write_fasta(pending, ((name, protein) for _, name, protein in entries))
    pending.replace(representatives)
    return entries, support


def _run_locked(records, metadata, has_metadata, clustering, target, annotation, annotations,
                destination, parameters, batch_size, index_cache_dir, simple):
    manifest = destination / "run.json"
    previous = json.loads(manifest.read_text()) if manifest.exists() else None
    genome_signature = file_signature(target)
    max_intron = parameters.get("miniprot_max_intron_bp")
    settings = {
        "format": 2,
        "query_sha256": hashlib.sha256(json.dumps(
            [(f"q{index:06d}", name, protein) for index, (name, protein) in enumerate(records.items(), 1)],
            ensure_ascii=False,
        ).encode()).hexdigest(),
        "genome_sha256": genome_signature,
        "annotation_sha256": file_signature(annotation) if annotation else None,
        "parameters": {name: value for name, value in parameters.items() if name != "threads"},
        "batch_size": batch_size,
        "miniprot_window": pf._MINIPROT_WINDOW,
        "miniprot_step": pf._MINIPROT_STEP,
        "windowed_miniprot_args": pf._windowed_miniprot_args(parameters["max_hits"], max_intron),
        "genome_miniprot_args": pf._genome_miniprot_args(1, parameters["max_hits"], max_intron),
    }
    if simple:
        settings.update(format=3, analysis_mode="simple", simple_report_version=2)
    elif previous is not None and previous.get("format") == 2 and not has_metadata:
        clustering = None
    else:
        settings.update(
            format=3,
            query_clustering=clustering,
            query_metadata_sha256=hashlib.sha256(json.dumps(metadata, ensure_ascii=False).encode()).hexdigest(),
        )
    if previous is not None:
        if previous != settings:
            raise ValueError(f"Inputs or analysis settings differ from the multi-query run in {destination}")
    else:
        _atomic_text(manifest, lambda handle: json.dump(settings, handle, indent=2))

    if simple:
        entries = [(f"q{index:06d}", name, protein)
                   for index, (name, protein) in enumerate(records.items(), 1)]
    else:
        entries, support = _query_plan(records, metadata, clustering, parameters["threads"], destination)

    def write_queries(handle):
        out = csv.writer(handle, delimiter="\t", lineterminator="\n")
        columns = ("query_id", "result_directory", "protein_length")
        out.writerow(columns if simple else (*columns, "member_count", "query_weight"))
        for key, query_id, protein in entries:
            row = (query_id, f"queries/{key}", len(protein))
            out.writerow(row if simple else (*row, *support[query_id]))

    _atomic_text(destination / "queries.tsv", write_queries)
    results_dir = destination / "queries"
    results_dir.mkdir(exist_ok=True)
    remaining = {key for key, _, _ in entries if not (results_dir / key).is_dir()}
    if not remaining:
        if not simple:
            _write_summary(destination, entries, support, metadata)
        return

    genome = {}
    for contig, sequence in pf._fasta(target):
        if contig in genome:
            raise ValueError(f"Duplicate target FASTA identifier: {contig}")
        genome[contig] = sequence
    if not genome or not any(genome.values()):
        raise ValueError("Target FASTA must contain a nonempty sequence")
    raw = destination / "raw" / "miniprot"
    raw.mkdir(parents=True, exist_ok=True)
    index_cache = pf._miniprot_index_cache(genome_signature, parameters["miniprot_mode"], index_cache_dir)
    threads = parameters["threads"]
    simple_annotations = None
    if simple:
        from ._simple import AnnotationFeatures

        simple_annotations = AnnotationFeatures(annotation, genome)

    with ThreadPoolExecutor(max_workers=threads) as tools:
        for start in range(0, len(entries), batch_size):
            batch = entries[start : start + batch_size]
            unfinished = [entry for entry in batch if entry[0] in remaining]
            if not unfinished:
                continue
            batch_dir = raw / f"batch{start // batch_size + 1:06d}"
            batch_dir.mkdir(exist_ok=True)
            query_path = batch_dir / "queries.faa"
            pf._write_fasta(query_path, ((key, seq) for key, _, seq in batch))
            outputs = _scan_batch(target, genome, query_path, batch_dir, index_cache, parameters)
            by_query = {key: [] for key, _, _ in unfinished}
            batch_keys = {key for key, _, _ in batch}
            for output, offset in outputs:
                source = (Path("../..") / output.relative_to(destination)).as_posix()
                counts = Counter()
                for key, model in pf._iter_miniprot_models(output, source, offset, output.stem + ".mp"):
                    if key not in batch_keys:
                        raise ValueError(f"Unexpected query identifier {key!r} in {output}")
                    if key in by_query:
                        if simple:
                            counts[key] += 1
                            model.id = f"{output.stem}.mp{counts[key]:06d}"
                        by_query[key].append(model)

            query_workers = min(threads, len(unfinished))

            def finish(entry):
                key, query_id, protein = entry
                with TemporaryDirectory(prefix=f".{key}-", dir=results_dir) as temporary:
                    stage = Path(temporary) / "result"
                    work = stage / "raw"
                    work.mkdir(parents=True)
                    pf._write_fasta(work / "query.fa", [("query", protein)])
                    # The shared executor caps total concurrency even when one query fills the queue.
                    pf._finish_query(by_query.pop(key), genome, stage, query_id, protein,
                                     annotations, parameters, executor=tools, genewise_workers=threads,
                                     simple_annotations=simple_annotations)
                    stage.rename(results_dir / key)

            for _ in completed_windows(unfinished, finish, query_workers):
                pass

    if not simple:
        _write_summary(destination, entries, support, metadata)


def run_batch(records, target, annotation, annotations, destination, parameters, batch_size, index_cache_dir,
              metadata, has_metadata, clustering, *, simple=False):
    """Run or resume a multi-query analysis using stable input-order identifiers."""
    destination.mkdir(parents=True, exist_ok=True)
    manifest = destination / "run.json"
    lock = destination / ".lock"
    if not manifest.is_file() and any(
        item.name not in {".lock", "run.json.partial"} for item in destination.iterdir()
    ):
        raise FileExistsError(f"Output path must be empty or contain a multi-query run: {destination}")
    with lock.open("a") as handle:
        try:
            fcntl.flock(handle, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            raise RuntimeError(f"A multi-query run is already using {destination}") from None
        _run_locked(records, metadata, has_metadata, clustering, target, annotation, annotations,
                    destination, parameters, batch_size, index_cache_dir, simple)
    return destination
