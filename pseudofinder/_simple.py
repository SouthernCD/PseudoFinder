"""Per-query reports for simple mode, including annotated matches."""

from bisect import bisect_left, bisect_right
from collections import defaultdict
from contextlib import ExitStack
import csv
from urllib.parse import quote, unquote

from . import pipeline as pf


class AnnotationFeatures:
    """Index original GFF3 features for overlap reporting on either strand."""

    def __init__(self, path, contigs):
        self.available = path is not None
        self.index = {}
        if path is None:
            return

        features = {}
        with pf._open_text(path) as handle:
            for number, line in enumerate(handle, 1):
                if line.startswith("##FASTA"):
                    break
                if line.startswith("#") or not line.strip():
                    continue
                contig, _, kind, left, right, _, strand, _, attrs = line.rstrip("\r\n").split("\t")
                contig = unquote(contig)
                if contig not in contigs:
                    continue
                properties = dict(item.split("=", 1) for item in attrs.split(";") if "=" in item)
                identifier = unquote(properties.get("ID", ""))
                parents = {unquote(parent) for parent in properties.get("Parent", "").split(",") if parent}
                key = (contig, identifier or number)
                record = features.setdefault(key, (kind, strand, [], set()))
                record[2].append((int(left) - 1, int(right)))
                record[3].update(parents)

        cds_by_parent = defaultdict(list)
        for (contig, _), (kind, strand, blocks, parents) in features.items():
            if kind != "CDS":
                continue
            pending, seen = list(parents), set()
            while pending:
                parent = pending.pop()
                if parent in seen:
                    continue
                seen.add(parent)
                ancestor = features.get((contig, parent))
                if ancestor is None:
                    continue
                if ancestor[1] in (strand, ".", "?"):
                    cds_by_parent[contig, parent].extend(blocks)
                pending.extend(ancestor[3])

        by_contig = defaultdict(list)
        for (contig, identifier), (kind, strand, regions, _) in features.items():
            cds = regions if kind == "CDS" else cds_by_parent.get((contig, identifier))
            blocks = pf._merged(cds or regions)
            label = f"gff_line_{identifier}" if isinstance(identifier, int) else identifier
            basis = "cds" if cds else "feature_span"
            by_contig[contig].append((blocks[0][0], blocks[-1][1], label, kind, strand, basis, blocks))

        for contig, entries in by_contig.items():
            entries.sort()
            starts, max_ends = [], []
            for start, end, *_ in entries:
                starts.append(start)
                max_ends.append(max(end, max_ends[-1]) if max_ends else end)
            self.index[contig] = starts, max_ends, entries

    def overlaps(self, model):
        if not self.available:
            return "no_gff", []
        left, right = model.span
        starts, max_ends, entries = self.index.get(model.contig, ((), (), ()))
        length = pf._size(model.blocks)
        hits = []
        for _, end, identifier, kind, strand, basis, blocks in entries[
            bisect_right(max_ends, left):bisect_left(starts, right)
        ]:
            if end <= left:
                continue
            shared = pf._overlap(blocks, model.blocks)
            if shared:
                hits.append(dict(
                    feature_id=identifier, feature_type=kind, strand=strand, basis=basis,
                    overlap_bp=shared, candidate_fraction=shared / length,
                    feature_fraction=shared / pf._size(blocks),
                ))
        return ("overlap" if hits else "no_overlap"), hits


_FIELDS = (
    "locus_id", "seqid", "start", "end", "strand", "classification", "selected_tool",
    "query_coverage", "frameshift_count", "premature_stop_count", "annotation_status",
    "best_annotation_id", "candidate_overlap_pct", "annotation_overlap_pct",
)
_GFF_SUMMARY = ("classification", "query_coverage", "frameshift_count", "premature_stop_count", "best_annotation_id")
_OVERLAP_FIELDS = (
    "locus_id", "feature_id", "feature_type", "strand", "basis", "overlap_bp",
    "candidate_overlap_pct", "annotation_overlap_pct",
)
_MODEL_FIELDS = (
    "locus_id", "model_id", "tool", "selected", "classification", "query_coverage",
    "cds_fraction", "model_score", "status", "genewise_trigger", "genewise_anchor",
    "genewise_window_start", "genewise_window_end", "cds_blocks", "cds_nt_length", "aa_length",
)
_EVENT_FIELDS = ("locus_id", "event_id", "event_type", "segment", "seqid", "start", "end", "strand", "interbase")


def _best_annotation(overlaps, strand):
    genes = (hit for hit in overlaps if hit["strand"] == strand
             and (hit["feature_type"] in {"gene", "pseudogene"} or hit["feature_type"].endswith("_gene")))
    return min(genes, key=lambda hit: (-hit["overlap_bp"], hit["basis"] != "cds", hit["feature_id"]), default=None)


def _overlap_percentages(hit):
    if hit is None:
        return None, None
    return round(100 * hit["candidate_fraction"], 2), round(100 * hit["feature_fraction"], 2)


def _coordinates(start, end):
    # A between-base location is anchored after the preceding reference base.
    return (start, end) if start == end else (start + 1, end)


def _query_coverage(model, length):
    return round(model.covered_residues / length, 4) if model.covered_residues is not None else None


def _attributes(fields):
    return ";".join(f"{key}={quote(str(value), safe='')}" for key, value in fields if value is not None)


def _gff_row(handle, model, kind, start, end, fields):
    seqid = quote(model.contig, safe=".:^*$@!+_?-|")
    handle.write(f"{seqid}\t{model.tool}\t{kind}\t{start}\t{end}\t.\t{model.strand}\t.\t"
                 f"{_attributes(fields)}\n")


def _gff_model(handle, locus, model, row, query, events):
    fields = [("ID", locus.id), ("Name", f"{query} {locus.id}"), ("query_id", query)]
    fields.extend((key, row[key]) for key in _GFF_SUMMARY)
    _gff_row(handle, model, "protein_match", row["start"], row["end"], fields)
    for index, (left, right) in enumerate(model.blocks, 1):
        part = f"{locus.id}.part{index}"
        _gff_row(handle, model, "match_part", left + 1, right, (("ID", part), ("Parent", locus.id)))
        for event_id, event in events:
            for segment, (start, end) in enumerate(event.spans, 1):
                interbase = start == end
                if interbase:
                    if not left < start <= right:
                        continue
                else:
                    start, end = max(left, start), min(right, end)
                    if start >= end:
                        continue
                a, b = _coordinates(start, end)
                _gff_row(handle, model, "sequence_feature", a, b, (
                    ("ID", f"{event_id}.{index}.{segment}"), ("Parent", part),
                    ("Name", event.kind), ("event_type", event.kind), ("event_id", event_id),
                    ("interbase", "true" if interbase else None),
                ))


def _table(files, path, header, *, delimiter="\t"):
    handle = files.enter_context(path.open("w", newline=""))
    writer = csv.writer(handle, delimiter=delimiter, lineterminator="\n")
    writer.writerow(header)
    return writer


def write_query(loci, genome, directory, query, length, parameters, annotations):
    """Write a per-query summary, linked details, and the selected sequences."""
    cds_records, peptide_records = [], []
    details = directory / "details"
    details.mkdir(exist_ok=True)
    threshold = parameters["coverage_threshold"]
    with ExitStack() as files:
        writer = _table(files, directory / "loci.csv", _FIELDS, delimiter=",")
        overlap_writer = _table(files, details / "annotation_overlaps.tsv", _OVERLAP_FIELDS)
        model_writer = _table(files, details / "models.tsv", _MODEL_FIELDS)
        event_writer = _table(files, details / "disruptions.tsv", _EVENT_FIELDS)
        gff = files.enter_context((directory / "predictions.gff3").open("w"))
        gff.write("##gff-version 3\n")
        for locus in loci:
            model = locus.winner or locus.annotated_resolution or max(
                locus.models, key=lambda candidate: candidate.representative_rank(length),
            )
            reference = genome[model.contig]
            cds = "".join(reference[a:b] for a, b in model.blocks)
            if model.strand == "-":
                cds = cds.translate(pf._COMPLEMENT)[::-1]
            cds_records.append((locus.id, cds))
            peptide_records.append((locus.id, model.protein))
            events = [(f"{locus.id}.event{i}", event) for i, event in enumerate(model.events, 1)]
            annotation_status, overlaps = annotations.overlaps(model)
            best = _best_annotation(overlaps, model.strand)
            candidate_pct, annotation_pct = _overlap_percentages(best)
            row = dict(
                locus_id=locus.id, seqid=model.contig, start=model.span[0] + 1,
                end=model.span[1], strand=model.strand,
                classification=pf._classification(model, threshold, length),
                selected_tool=model.tool, query_coverage=_query_coverage(model, length),
                frameshift_count=sum(event.kind == "frameshift" for event in model.events),
                premature_stop_count=sum(event.kind == "premature_stop" for event in model.events),
                annotation_status=annotation_status, best_annotation_id=best["feature_id"] if best else None,
                candidate_overlap_pct=candidate_pct, annotation_overlap_pct=annotation_pct,
            )
            writer.writerow(row[key] for key in _FIELDS)
            _gff_model(gff, locus, model, row, query, events)
            for hit in overlaps:
                overlap_writer.writerow((locus.id, *(hit[key] for key in _OVERLAP_FIELDS[1:-2]),
                                         *_overlap_percentages(hit)))
            window = _coordinates(*locus.window) if locus.window else (None, None)
            for candidate in locus.models:
                score, _ = candidate.representative_rank(length)
                model_writer.writerow((
                    locus.id, candidate.id, candidate.tool, int(candidate is model),
                    pf._classification(candidate, threshold, length), _query_coverage(candidate, length),
                    round(candidate.cds_fraction, 4), round(score, 4), locus.status,
                    locus.genewise_trigger, locus.genewise_anchor, *window,
                    ",".join(f"{a + 1}-{b}" for a, b in candidate.blocks),
                    sum(b - a for a, b in candidate.blocks), len(candidate.protein),
                ))
            for event_id, event in events:
                for segment, (start, end) in enumerate(event.spans, 1):
                    event_writer.writerow((locus.id, event_id, event.kind, segment, model.contig,
                                           *_coordinates(start, end), model.strand, int(start == end)))
    pf._write_fasta(directory / "pseudo_cds.fna", cds_records)
    pf._write_fasta(directory / "pseudo_aa.faa", peptide_records)
