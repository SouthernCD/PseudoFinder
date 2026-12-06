"""Discover and refine candidate loci in a single target genome."""

from __future__ import annotations

import csv
import gzip
import json
import logging
import re
import signal
import subprocess
from collections import defaultdict
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from contextlib import nullcontext
from dataclasses import asdict, dataclass, field
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote, unquote

from ._indexes import MiniprotIndexCache, file_signature
from ._parallel import completed_windows

_LOG = logging.getLogger(__name__)
Span = tuple[int, int]
_CIGAR = re.compile(r"(\d+)([MIDFGNUV])")
_BTOP = re.compile(r"\d+|[A-Z*\-]{2}")
_WISE_COLUMN = re.compile(r',\s*\[(-?\d+):(-?\d+)\s+"([^"]+)"')
_COMPLEMENT = str.maketrans("ACGTRYMKBDHVN", "TGCAYRKMVHDBN")
_STOPS = {"TAA", "TAG", "TGA"}
_MINIPROT_WINDOW = 500_000
_MINIPROT_STEP = 250_000
_MINIPROT_SECONDARY_LIMIT = 200
_MINIPROT_LOCUS_OVERLAP = 0.50
_GENEWISE_INTRON_THRESHOLD = 0.50
_WHOLE_GENOME_HIT_LIMIT = 50
_MINIPROT_INDEX_OPTIONS = ("-L", "15")
_WINDOWED_MINIPROT_OPTIONS = (
    "-t", "1", "--gff", "--aln", "--trans", *_MINIPROT_INDEX_OPTIONS, "-B", "5", "-J", "25",
    "-F", "23", "-p", "0.2", "--outs", "0.1", "--outc", "0.1",
)


@dataclass
class _Event:
    kind: str
    spans: list[Span]


@dataclass
class _Model:
    id: str
    tool: str
    contig: str
    strand: str
    blocks: list[Span]
    protein: str
    events: list[_Event]
    raw_output: str
    annotated_by: list[str] = field(default_factory=list)
    covered_residues: int | None = None
    coding_overlap: dict[str, float] = field(default_factory=dict)
    coding_overlap_union: float = 0.0
    miniprot_alignment: tuple[Span, Span, str] | None = None

    @property
    def span(self) -> Span:
        return self.blocks[0][0], self.blocks[-1][1]

    @property
    def max_coding_overlap(self) -> float:
        return max(self.coding_overlap.values(), default=0.0)

    @property
    def cds_fraction(self) -> float:
        start, end = self.span
        return _size(self.blocks) / (end - start)

    @property
    def intron_fraction(self) -> float:
        start, end = self.span
        return (end - start - _size(self.blocks)) / (end - start)

    def representative_rank(self, query_length: int) -> tuple[float, int]:
        covered = self.covered_residues or 0
        coverage = covered / query_length
        cds = self.cds_fraction
        return 2 * coverage * cds / (coverage + cds), covered

    @property
    def filtered_by_annotation(self) -> bool:
        return bool(self.annotated_by) or self.coding_overlap_union == 1.0


@dataclass
class _Locus:
    id: str
    models: list[_Model]
    status: str = "filtered_annotation"
    winner: _Model | None = None
    window: Span | None = None
    genewise_output: str | None = None
    genewise_trigger: str | None = None
    genewise_anchor: str | None = None
    genewise_focus: list[Span] | None = None
    genewise_error: str | None = None
    annotated_resolution: _Model | None = None


def _open_text(path):
    return gzip.open(path, "rt") if path.suffix == ".gz" else path.open()


def _fasta(path, wanted=None):
    name, parts = None, []
    with _open_text(path) as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None and (wanted is None or name in wanted):
                    yield name, "".join(parts).upper()
                header = line[1:].split()
                if not header:
                    raise ValueError(f"Empty FASTA identifier in {path}")
                name, parts = header[0], []
            elif name is not None and (wanted is None or name in wanted):
                parts.append("".join(line.split()))
            elif name is None and line.strip():
                raise ValueError(f"Sequence before FASTA header in {path}")
    if name is not None and (wanted is None or name in wanted):
        yield name, "".join(parts).upper()


def _write_fasta(path, records):
    with path.open("w") as handle:
        for name, sequence in records:
            handle.write(f">{name}\n")
            for start in range(0, len(sequence), 80):
                handle.write(sequence[start : start + 80] + "\n")


class _ToolError(RuntimeError):
    def __init__(self, tool, returncode, stderr):
        self.returncode = returncode
        super().__init__(f"{tool} exited with status {returncode}: {stderr[-4000:]}")


def _run(args, output, cwd):
    with output.open("w") as stdout:
        result = subprocess.run(args, cwd=cwd, stdout=stdout, stderr=subprocess.PIPE, text=True)
    if result.stderr:
        output.with_name(output.name + ".stderr").write_text(result.stderr)
    if result.returncode:
        raise _ToolError(args[0], result.returncode, result.stderr)


def _genomic(start, end, strand, left, right):
    return (start + left, start + right) if strand == "+" else (end - right, end - left)


def _miniprot_translation(cigar, native, start, end, strand):
    operations = _CIGAR.findall(cigar)
    if not operations or "".join(n + op for n, op in operations) != cigar:
        raise ValueError(f"Unsupported miniprot CIGAR: {cigar}")
    dna = amino = 0
    protein, events = [], []

    def residue(spans):
        nonlocal amino
        if amino >= len(native):
            raise ValueError("miniprot translation is shorter than its CIGAR")
        aa = native[amino]
        amino += 1
        if aa == "*":
            events.append(_Event("premature_stop", spans))
            aa = "X"
        protein.append(aa)

    def genomic(left, right):
        return _genomic(start, end, strand, left, right)

    for count, operation in operations:
        count = int(count)
        if operation in "MD":
            for _ in range(count):
                residue([genomic(dna, dna + 3)])
                dna += 3
        elif operation in "FG":
            events.append(_Event("frameshift", [genomic(dna, dna + count)]))
            protein.append("X")
            dna += count
        elif operation in "UV":
            left = 1 if operation == "U" else 2
            residue([genomic(dna, dna + left), genomic(dna + count - (3 - left), dna + count)])
            dna += count
        elif operation == "N":
            dna += count
    if dna != end - start or len(native) - amino not in (0, 1):
        raise ValueError("miniprot CIGAR, translation and genomic span disagree")
    return "".join(protein), events


def _iter_miniprot_models(path, raw_name, offset=0, prefix="mp"):
    def model(paf, translated, blocks, number):
        if paf[4] == "*":
            return None
        if translated is None or not blocks:
            raise ValueError("Mapped miniprot hit lacks --trans translation or CDS rows")
        cigar = next((tag[5:] for tag in paf[12:] if tag.startswith("cg:Z:")), "")
        start, end = int(paf[7]) + offset, int(paf[8]) + offset
        protein, events = _miniprot_translation(cigar, translated, start, end, paf[4])
        return _Model(
            f"{prefix}{number:06}", "miniprot", paf[5], paf[4], sorted(blocks), protein, events, raw_name,
            miniprot_alignment=((int(paf[2]), int(paf[3])), (start, end), cigar),
        )

    paf, translated, blocks = None, None, []
    number = 0
    with path.open() as handle:
        for line in handle:
            fields = line.rstrip("\r\n").split("\t")
            if fields[0] == "##PAF":
                if paf is not None:
                    number += 1
                    hit = model(paf, translated, blocks, number)
                    if hit is not None:
                        yield paf[0], hit
                paf, translated, blocks = fields[1:], None, []
            elif fields[0] == "##STA":
                translated = fields[1].upper()
            elif not line.startswith("#") and len(fields) == 9 and fields[2] == "CDS":
                blocks.append((int(fields[3]) - 1 + offset, int(fields[4]) + offset))
    if paf is not None:
        hit = model(paf, translated, blocks, number + 1)
        if hit is not None:
            yield paf[0], hit


def _miniprot_models(path, raw_name, offset=0, prefix="mp"):
    return [model for _, model in _iter_miniprot_models(path, raw_name, offset, prefix)]


def _miniprot_windows(genome, manifest):
    writer = csv.writer(manifest, delimiter="\t", lineterminator="\n")
    writer.writerow(("window", "contig", "start_0based", "end_exclusive"))
    number = 0
    for contig, sequence in _genome_records(genome):
        for start in range(0, len(sequence), _MINIPROT_STEP):
            end = min(start + _MINIPROT_WINDOW, len(sequence))
            number += 1
            name = f"w{number:06}"
            writer.writerow((name, contig, start, end))
            yield name, contig, start, sequence[start:end]
            if end == len(sequence):
                break


def _windowed_miniprot_args(max_hits, max_intron=None):
    max_secondary = _MINIPROT_SECONDARY_LIMIT if max_hits is None else max_hits
    args = ["miniprot", *_WINDOWED_MINIPROT_OPTIONS]
    if max_intron is not None:
        args.extend(["-G", str(max_intron)])
    args.extend(["-N", str(max_secondary)])
    if max_hits is not None:
        args.extend(["--outn", str(max_hits)])
    return args


def _genome_miniprot_args(threads, max_hits, max_intron=None):
    limit = str(_WHOLE_GENOME_HIT_LIMIT if max_hits is None else max_hits)
    intron_options = ["-I"] if max_intron is None else ["-G", str(max_intron)]
    return [
        "miniprot", "--gff", "--trans", "-t", str(threads), *intron_options, *_MINIPROT_INDEX_OPTIONS,
        "-p", "0.2", "--outs", "0.2", "--outc", "0.1", "--outn", limit, "-N", limit,
    ]


def _miniprot_index_cache(genome_sha256, mode, root):
    cache = MiniprotIndexCache(
        root, genome_sha256, mode, _MINIPROT_WINDOW, _MINIPROT_STEP, _MINIPROT_INDEX_OPTIONS, _run,
    )
    _LOG.info("Using shared miniprot index cache %s", cache.directory)
    return cache


def _windowed_miniprot(genome, work, threads, max_hits, index_cache=None, *, max_intron=None):
    directory = work / "miniprot_windows"
    directory.mkdir()
    args = _windowed_miniprot_args(max_hits, max_intron)
    with (directory / "windows.tsv").open("w") as manifest, TemporaryDirectory(
        prefix=".windows-", dir=work,
    ) as temporary:
        fasta_dir = Path(temporary)

        def scan(window):
            name, contig, offset, sequence = window
            fasta = fasta_dir / f"{name}.fa"
            output = directory / f"{name}.gff3"
            if index_cache is None:
                _write_fasta(fasta, [(contig, sequence)])
                reference = fasta
            else:
                reference = index_cache.reference(
                    name, 1, write_window=lambda path: _write_fasta(path, [(contig, sequence)]),
                )
            try:
                _run(args + [str(reference), "query.fa"], output, work)
            finally:
                fasta.unlink(missing_ok=True)
            models = _miniprot_models(output, f"raw/miniprot_windows/{output.name}", offset, f"{name}.mp")
            return int(name[1:]), models

        windows = _miniprot_windows(genome, manifest)
        # Preserve model ordering for equal-coverage ties, regardless of worker completion order.
        ordered = sorted(completed_windows(windows, scan, threads), key=lambda result: result[0])
    return [model for _, models in ordered for model in models]


def _unique_miniprot_models(models):
    unique = {}
    for model in models:
        key = (
            model.contig, model.strand, tuple(model.blocks), model.miniprot_alignment, model.protein,
            tuple((event.kind, tuple(event.spans)) for event in model.events),
        )
        unique.setdefault(key, model)
    return list(unique.values())


def _merged(blocks):
    merged = []
    for start, end in sorted(blocks):
        if merged and start <= merged[-1][1]:
            merged[-1] = (merged[-1][0], max(end, merged[-1][1]))
        else:
            merged.append((start, end))
    return merged


def _overlap(first, second):
    return sum(max(0, min(b, d) - max(a, c)) for a, b in _merged(first) for c, d in _merged(second))


def _size(blocks):
    return sum(end - start for start, end in _merged(blocks))


def _group_loci(models):
    groups = []
    cds_lengths = {model.id: _size(model.blocks) for model in models}
    for model in sorted(models, key=lambda m: (m.contig, m.strand, m.span)):
        matches = [
            group for group in groups
            if group[0].contig == model.contig and group[0].strand == model.strand
            and any(
                member.span[1] > model.span[0]
                and _overlap(member.blocks, model.blocks)
                >= _MINIPROT_LOCUS_OVERLAP * min(cds_lengths[member.id], cds_lengths[model.id])
                for member in group
            )
        ]
        members = [model]
        for group in matches:
            groups.remove(group)
            members.extend(group)
        groups.append(members)
    groups.sort(key=lambda group: (group[0].contig, min(m.span[0] for m in group), group[0].strand))
    return [_Locus(f"PF{number:06}", sorted(group, key=lambda m: m.id))
            for number, group in enumerate(groups, 1)]


def _coding_annotations(path, contigs, *, intron_spans=None):
    # Resolve children after reading the file because GFF3 parents may follow their children.
    genes, parents, parts = {}, {}, []
    pseudogenic, protein_coding, untyped = set(), set(), set()
    with _open_text(path) as handle:
        for number, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if line.startswith("#") or not line.strip():
                continue
            columns = line.rstrip("\r\n").split("\t")
            if len(columns) != 9:
                raise ValueError(f"Expected nine GFF3 columns at {path}:{number}")
            contig, _, kind, start, end, _, strand, _, attrs = columns
            contig = unquote(contig)
            if contig not in contigs:
                continue
            properties = dict(item.split("=", 1) for item in attrs.split(";") if "=" in item)
            identifier = unquote(properties.get("ID", ""))
            parent_ids = [unquote(parent) for parent in properties.get("Parent", "").split(",") if parent]
            key = (contig, identifier)
            if identifier:
                parents[key] = [(contig, parent) for parent in parent_ids]
            block = int(start) - 1, int(end)
            if kind == "pseudogene" or kind.startswith("pseudogenic_") or properties.get("locus_type") == "pseudogene":
                if identifier:
                    pseudogenic.add(key)
            elif kind == "gene" or kind.endswith("_gene"):
                if identifier:
                    genes[key] = strand, block
                    biotype = properties.get("locus_type") or properties.get("gene_biotype") or properties.get("biotype")
                    if biotype == "protein_coding":
                        protein_coding.add(key)
                    elif not biotype:
                        untyped.add(key)
            elif kind == "CDS":
                parts.append(([(contig, parent) for parent in parent_ids], strand, block))

    coding = defaultdict(list)
    coding_ancestors = {}
    transcript_cds = defaultdict(list)
    intron_genes = protein_coding or untyped
    for parent_ids, strand, block in parts:
        for direct_parent in parent_ids:
            if direct_parent not in coding_ancestors:
                pending, seen, found = [direct_parent], set(), set()
                while pending:
                    parent = pending.pop()
                    if parent in seen or parent in pseudogenic:
                        continue
                    seen.add(parent)
                    if parent in genes:
                        found.add(parent)
                    else:
                        pending.extend(parents.get(parent, ()))
                coding_ancestors[direct_parent] = found
            ancestors = coding_ancestors[direct_parent]
            for gene in ancestors:
                coding[gene].append(block)
            if intron_spans is not None and not ancestors.isdisjoint(intron_genes):
                transcript_cds[direct_parent, strand].append(block)

    if intron_spans is not None:
        for ((contig, _), strand), cds in transcript_cds.items():
            blocks = _merged(cds)
            intron_spans.update((contig, strand, left[1], right[0]) for left, right in zip(blocks, blocks[1:]))
    by_location = defaultdict(list)
    for key, cds in coding.items():
        contig, identifier = key
        strand, block = genes[key]
        blocks = _merged(cds)
        by_location[contig, strand].append((block, identifier, blocks))
    return {key: sorted(entries) for key, entries in by_location.items()}


def _mark_annotations(model, annotations, threshold):
    length = _size(model.blocks)
    start, end = model.span
    known_cds = []
    for (left, right), name, blocks in annotations.get((model.contig, model.strand), ()):
        if left >= end:
            break
        if right > start:
            fraction = _overlap(model.blocks, blocks) / length
            if fraction:
                model.coding_overlap[name] = fraction
                known_cds.extend(blocks)
                if fraction >= threshold:
                    model.annotated_by.append(name)
    model.coding_overlap_union = _overlap(model.blocks, known_cds) / length


def _unannotated_cds(blocks, known_cds):
    remaining = []
    for start, end in _merged(blocks):
        for left, right in known_cds:
            if left >= end:
                break
            if right <= start:
                continue
            if left > start:
                remaining.append((start, left))
            start = min(right, end)
        if start < end:
            remaining.append((start, end))
    return remaining


def _genewise_focus(contig, strand, blocks, annotations, flank):
    start, end = blocks[0][0], blocks[-1][1]
    annotated = annotations.get((contig, strand), ())
    known_cds = _merged([
        block for (left, right), _, cds in annotated
        if left < end + flank and right > start - flank
        for block in cds
    ])
    focus = _unannotated_cds(blocks, known_cds)
    if not focus:
        return [], (start, end)
    start, end = focus[0][0], focus[-1][1]
    left_limit = max((right for _, right in known_cds if right <= start), default=0)
    right_limit = min((left for left, _ in known_cds if left >= end), default=end + flank)
    return focus, (max(start - flank, left_limit), min(end + flank, right_limit))


def _hsp_weight(trace, predicted_length, query_length):
    tokens = _BTOP.findall(trace)
    if "".join(tokens) != trace:
        raise ValueError(f"Unsupported DIAMOND BTOP alignment: {trace}")
    predicted = query = paired = 0
    for token in tokens:
        if token.isdigit():
            count = int(token)
            predicted += count
            query += count
            paired += count
        else:
            predicted += token[0] != "-"
            query += token[1] != "-"
            paired += "-" not in token
    if (predicted, query) != (predicted_length, query_length):
        raise ValueError("DIAMOND BTOP and HSP endpoints disagree")
    return paired


def _best_chain(hsps):
    """Count paired residues across a collinear, nonoverlapping chain."""
    hsps = sorted(hsps)
    best = []
    for index, (ps, _, qs, _, weight) in enumerate(hsps):
        predecessor = max(
            (best[i] for i in range(index) if hsps[i][1] < ps and hsps[i][3] < qs),
            default=0,
        )
        best.append(weight + predecessor)
    return max(best, default=0)


def _coverage(models, work, label, threads, query_length):
    if not models:
        return
    usable = [model for model in models if model.protein and model.protein.strip("X")]
    hits = defaultdict(list)
    if usable:
        proteins = work / f"{label}.faa"
        output = work / f"{label}.diamond.tsv"
        _write_fasta(proteins, ((model.id, model.protein) for model in usable))
        command = [
            "diamond", "blastp", "--db", "query", "--query", proteins.name,
            "--threads", str(threads), "--max-hsps", "0", "--sensitive",
            "--outfmt", "6", "qseqid", "qstart", "qend", "sstart", "send", "btop",
        ]
        try:
            _run(command, output, work)
        except RuntimeError as error:
            if "The sequences are expected to be proteins but only contain DNA letters" not in str(error):
                raise
            # The query file contains peptides translated by miniprot or GeneWise.
            _LOG.warning("Retrying DIAMOND for %s: a translated peptide looks like DNA", work)
            _run([*command, "--ignore-warnings"], output, work)
        with output.open() as handle:
            for line in handle:
                name, ps, pe, qs, qe, trace = line.rstrip("\r\n").split("\t")
                ps, pe, qs, qe = map(int, (ps, pe, qs, qe))
                if not 1 <= qs <= qe <= query_length or not 1 <= ps <= pe:
                    raise ValueError("Invalid DIAMOND protein alignment coordinates")
                weight = _hsp_weight(trace, pe - ps + 1, qe - qs + 1)
                hits[name].append((ps, pe, qs, qe, weight))
    for model in models:
        model.covered_residues = _best_chain(hits[model.id])


def _genewise_model(path, raw_name, original, identifier, window, sequence):
    blocks, peptide, events = [], [], []
    matches = 0
    reading_peptide = False
    split_codon = None

    def genomic(left, right):
        if not 0 <= left <= right <= len(sequence):
            raise ValueError(f"Out-of-window GeneWise coordinates in {raw_name}")
        return _genomic(*window, original.strand, left, right)

    def inspect_codon(spans):
        codon = "".join(sequence[left:right] for left, right in spans)
        if codon in _STOPS:
            events.append(_Event("premature_stop", [genomic(*span) for span in spans]))

    with path.open() as handle:
        for raw in handle:
            line = raw.strip()
            if line.startswith(">window.pep"):
                reading_peptide = True
                continue
            if line == "//":
                reading_peptide = False
                continue
            if reading_peptide:
                peptide.append(line.upper())
                continue
            fields = line.split("\t")
            if len(fields) == 9 and fields[1] == "GeneWise":
                if fields[2] == "match":
                    matches += 1
                elif fields[2].lower() == "cds":
                    if fields[6] != "+":
                        raise ValueError(f"Expected forward-only GeneWise output in {raw_name}")
                    blocks.append(genomic(int(fields[3]) - 1, int(fields[4])))
                continue
            column = _WISE_COLUMN.search(line)
            if column is None:
                continue
            start, end, label = column.groups()
            left, right = int(start) + 1, int(end) + 1
            if label in {"SEQUENCE_INSERTION", "SEQUENCE_DELETION"}:
                events.append(_Event("frameshift", [genomic(left, right)]))
            elif "CODON" in label:
                inspect_codon([(left, left + 3)])
            elif label in {"5SS_PHASE_1", "5SS_PHASE_2"}:
                split_codon = (left, int(label[-1]))
            elif label.startswith("3SS") and split_codon is not None:
                donor, phase = split_codon
                acceptor = left + 3
                inspect_codon([(donor, donor + phase), (acceptor, acceptor + 3 - phase)])
                split_codon = None
    if not blocks:
        return None
    if matches != 1 or not peptide:
        raise ValueError(f"Expected one GeneWise model with CDS and peptide in {raw_name}")
    translation = "".join(peptide)
    if not re.fullmatch(r"[A-Z*]+", translation):
        raise ValueError(f"Invalid GeneWise peptide in {raw_name}")
    if translation.count("*") > sum(event.kind == "premature_stop" for event in events):
        raise ValueError(f"Could not map GeneWise peptide stop coordinates in {raw_name}")
    return _Model(
        identifier, "genewise", original.contig, original.strand, sorted(blocks),
        translation.replace("*", "X"), events, raw_name,
    )


def _genome_records(genome, wanted=None):
    if isinstance(genome, Path):
        yield from _fasta(genome, wanted)
    else:
        for contig in genome if wanted is None else tuple(wanted):
            yield contig, genome[contig]


def _genewise_windows(genome, pending, flank):
    for contig, sequence in _genome_records(genome, pending):
        for locus, anchor, focus, bounds in pending.pop(contig):
            start, end = anchor.span
            if end > len(sequence):
                raise ValueError(f"miniprot locus extends beyond genome contig {contig}")
            left, right = bounds or (start - flank, end + flank)
            window = max(0, left), min(len(sequence), right)
            local = sequence[window[0] : window[1]]
            if anchor.strand == "-":
                local = local.translate(_COMPLEMENT)[::-1]
            yield locus, anchor, focus, window, local
    if pending:
        raise ValueError(f"miniprot contigs missing from genome FASTA: {', '.join(pending)}")


def _run_genewise(job, work):
    locus, anchor, focus, window, local = job
    window_fasta = work / f"{locus.id}.window.fa"
    output = work / f"{locus.id}.genewise.txt"
    _write_fasta(window_fasta, [("window", local)])
    command = [
        "genewise", "-tfor", "-pseudo", "-gff", "-alb", "-pep",
        "query.fa", window_fasta.name,
    ]
    raw_name = f"raw/{output.name}"
    crash_codes = {-signal.SIGABRT, -signal.SIGSEGV}
    try:
        _run(command, output, work)
    except _ToolError as error:
        if error.returncode not in crash_codes:
            raise
        stderr = output.with_name(output.name + ".stderr")
        if stderr.is_file():
            stderr.replace(output.with_name(output.name + ".first-attempt.stderr"))
        _LOG.warning("Retrying GeneWise after signal %d for %s/%s", -error.returncode, work, locus.id)
        try:
            _run(command, output, work)
        except _ToolError as retry_error:
            if retry_error.returncode not in crash_codes:
                raise
            locus.genewise_error = f"GeneWise crashed twice (exit status {retry_error.returncode})"
            _LOG.warning("%s for %s/%s; using the miniprot model", locus.genewise_error, work, locus.id)
            return locus, anchor, focus, window, raw_name, None
    model = _genewise_model(output, raw_name, anchor, f"{locus.id}.gw", window, local)
    return locus, anchor, focus, window, raw_name, model


def _genewise_results(windows, work, workers, executor=None):
    if workers == 1 and executor is None:
        return [_run_genewise(job, work) for job in windows]

    submitted, running = [], set()
    with (nullcontext(executor) if executor is not None else ThreadPoolExecutor(max_workers=workers)) as pool:
        for job in windows:
            future = pool.submit(_run_genewise, job, work)
            running.add(future)
            submitted.append(future)
            # Bound the number of genomic windows held by outstanding jobs.
            if len(running) == workers:
                completed, running = wait(running, return_when=FIRST_COMPLETED)
                for future in completed:
                    future.result()
        # Keep result and DIAMOND input order independent of completion order.
        return [future.result() for future in submitted]


def _refine(loci, genome, work, annotations, coverage, length, flank,
            annotation_overlap, rescue_overlap, coding_overlap_threshold, threads, executor=None,
            genewise_workers=None, *, intron_fraction_threshold=_GENEWISE_INTRON_THRESHOLD):
    pending = defaultdict(list)
    for locus in loci:
        unannotated = [model for model in locus.models if not model.filtered_by_annotation]
        if not unannotated:
            if any(not model.annotated_by for model in locus.models):
                locus.status = "filtered_known_cds_union"
            continue
        best = max(unannotated, key=lambda model: model.representative_rank(length))
        locus.winner = best
        merged_locus = len(locus.models) > 1
        merged_cds = _merged(block for model in unannotated for block in model.blocks) if merged_locus else None
        long_intron = max(
            (model for model in unannotated if model.intron_fraction > intron_fraction_threshold),
            key=lambda model: model.covered_residues,
            default=None,
        )
        if long_intron is not None:
            # Include both sides of a possible cross-gene join in the reconstruction.
            locus.genewise_trigger = "long_intron"
            locus.genewise_anchor = long_intron.id
            locus.genewise_focus = merged_cds or long_intron.blocks
            start, end = locus.genewise_focus[0][0], locus.genewise_focus[-1][1]
            pending[long_intron.contig].append((locus, long_intron, None, (start - flank, end + flank)))
            continue
        suspect = max(
            (model for model in unannotated if model.max_coding_overlap > coding_overlap_threshold),
            key=lambda model: model.covered_residues,
            default=None,
        )
        if suspect is not None:
            focus, bounds = _genewise_focus(
                suspect.contig, suspect.strand, merged_cds or suspect.blocks, annotations, flank,
            )
            locus.genewise_trigger = "coding_overlap"
            locus.genewise_anchor = suspect.id
            locus.genewise_focus = focus
            if focus:
                pending[suspect.contig].append((locus, suspect, focus, bounds))
            else:
                locus.status = "genewise_no_unannotated_cds"
        elif merged_locus:
            locus.genewise_trigger = "merged_miniprot_hits"
            locus.genewise_anchor = best.id
            locus.genewise_focus = merged_cds
            start, end = merged_cds[0][0], merged_cds[-1][1]
            pending[best.contig].append((locus, best, None, (start - flank, end + flank)))
        elif best.covered_residues / length >= coverage:
            locus.status = "miniprot_threshold_met"
        else:
            locus.genewise_trigger = "low_coverage"
            locus.genewise_anchor = best.id
            pending[best.contig].append((locus, best, None, None))
    if not pending:
        return

    count = sum(map(len, pending.values()))
    workers = min(genewise_workers or threads, count)
    _LOG.info("Running GeneWise for %d loci with %d workers", count, workers)
    rescues, eligible = [], []
    windows = _genewise_windows(genome, pending, flank)
    for locus, anchor, focus, window, raw_name, model in _genewise_results(windows, work, workers, executor):
        locus.window = window
        locus.genewise_output = raw_name
        if model is None:
            locus.status = "genewise_failed" if locus.genewise_error else "genewise_no_model"
            continue
        locus.models.append(model)
        _mark_annotations(model, annotations, annotation_overlap)
        if locus.genewise_trigger == "long_intron":
            reference = locus.genewise_focus
            covered_anchor = max(_overlap([block], model.blocks) / (block[1] - block[0]) for block in reference)
            candidate_span = (reference[0][0], reference[-1][1])
            inside_candidate = _overlap([candidate_span], model.blocks) / _size(model.blocks)
            overlap = min(covered_anchor, inside_candidate)
        elif focus is None:
            reference = locus.genewise_focus or anchor.blocks
            overlap = _overlap(reference, model.blocks) / min(_size(reference), _size(model.blocks))
        else:
            overlap = _overlap(focus, model.blocks) / _size(focus)
        rescues.append(model)
        if model.filtered_by_annotation and locus.genewise_trigger != "long_intron":
            locus.status = "genewise_annotated"
        elif focus is not None and model.max_coding_overlap > coding_overlap_threshold:
            locus.status = "genewise_coding_overlap"
        elif overlap < rescue_overlap:
            locus.status = "genewise_off_locus"
        else:
            eligible.append((locus, model))

    if executor is None:
        _coverage(rescues, work, "genewise", threads, length)
    elif rescues:
        executor.submit(_coverage, rescues, work, "genewise", threads, length).result()
    for locus, model in eligible:
        better = model.representative_rank(length) > locus.winner.representative_rank(length)
        if model.filtered_by_annotation:
            # A stronger reconstruction inside known coding CDS resolves a false candidate.
            if better and model.covered_residues:
                locus.annotated_resolution = model
                locus.winner = None
                locus.status = "genewise_long_intron_resolved_annotated"
            else:
                locus.status = "genewise_annotated"
            continue
        repaired = (
            locus.genewise_trigger == "coding_overlap"
            and locus.winner.max_coding_overlap > coding_overlap_threshold
        )
        if repaired and model.covered_residues > 0:
            locus.winner = model
            locus.status = "genewise_reduced_coding_overlap"
        elif better:
            locus.winner = model
            locus.status = "genewise_improved"
        else:
            locus.status = "miniprot_equal_or_better"


def _classification(model, threshold, length):
    if model.events:
        return "pseudogene_candidate"
    if model.covered_residues is None:
        return "no_disruption_detected"
    if model.covered_residues / length >= threshold:
        return "coding_candidate"
    return "incomplete_candidate"


def _outputs(loci, directory, query, length, parameters):
    threshold = parameters["coverage_threshold"]
    table = directory / "loci.tsv"
    gff = directory / "predictions.gff3"
    evidence = []
    with table.open("w", newline="") as handle, gff.open("w") as features:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow([
            "locus", "contig", "start", "end", "strand", "status", "classification",
            "selected_model", "miniprot_coverage", "genewise_coverage", "genewise_trigger",
            "genewise_anchor", "selected_coding_overlap", "selected_cds_fraction", "selected_model_score",
        ])
        features.write("##gff-version 3\n")

        def write_feature(model, kind, start, end, attrs):
            seqid = quote(model.contig, safe=".:^*$@!+_?-|")
            features.write(
                f"{seqid}\t{model.tool}\t{kind}\t{start + 1}\t{end}\t.\t{model.strand}\t.\t{attrs}\n"
            )

        for locus in loci:
            winner = locus.winner
            anchor = winner or locus.models[0]
            start, end = anchor.span
            classification = _classification(winner, threshold, length) if winner else ""
            records = []
            best_scores = {"miniprot": None, "genewise": None}
            for model in locus.models:
                record = asdict(model)
                coverage = model.covered_residues / length if model.covered_residues is not None else None
                record.update(
                    coverage=coverage, cds_fraction=model.cds_fraction,
                    intron_fraction=model.intron_fraction,
                    model_score=model.representative_rank(length)[0] if coverage is not None else None,
                    classification=_classification(model, threshold, length),
                )
                records.append(record)
                previous = best_scores[model.tool]
                if coverage is not None and (previous is None or coverage > previous):
                    best_scores[model.tool] = coverage
            writer.writerow([
                locus.id, anchor.contig, start + 1, end, anchor.strand, locus.status,
                classification, winner.id if winner else "", best_scores["miniprot"], best_scores["genewise"],
                locus.genewise_trigger, locus.genewise_anchor, winner.max_coding_overlap if winner else "",
                winner.cds_fraction if winner else "", winner.representative_rank(length)[0] if winner else "",
            ])
            evidence.append({
                "id": locus.id, "status": locus.status, "classification": classification or None,
                "selected_model": winner.id if winner else None, "genewise_window": locus.window,
                "genewise_output": locus.genewise_output, "genewise_trigger": locus.genewise_trigger,
                "genewise_anchor": locus.genewise_anchor, "genewise_focus": locus.genewise_focus,
                "models": records,
            })
            if locus.genewise_error:
                evidence[-1]["genewise_error"] = locus.genewise_error
            if winner:
                tag = f"ID={locus.id};classification={classification};model={winner.id}"
                write_feature(winner, "protein_match", start, end, tag)
                for index, (left, right) in enumerate(winner.blocks, 1):
                    write_feature(winner, "match_part", left, right, f"ID={locus.id}.{index};Parent={locus.id}")

    _write_fasta(directory / "predicted_proteins.faa", (
        (locus.id, locus.winner.protein) for locus in loci if locus.winner
    ))
    with (directory / "evidence.json").open("w") as handle:
        json.dump({
            "coordinate_system": "0-based half-open",
            "query_id": query, "query_length": length, "coverage_threshold": threshold,
            "parameters": parameters,
            "loci": evidence,
        }, handle, indent=2)
        handle.write("\n")


def _score_miniprot(models, work, threads, length):
    _run([
        "diamond", "makedb", "--in", "query.fa", "--db", "query", "--threads", str(threads),
    ], work / "diamond-makedb.log", work)
    _coverage(models, work, "miniprot", threads, length)


def _finish_query(models, genome, stage, query_id, protein, annotations, parameters,
                  executor=None, genewise_workers=None, *, simple_annotations=None):
    work = stage / "raw"
    raw_count = len(models)
    models = _unique_miniprot_models(models)
    _LOG.info("%s: kept %d unique miniprot models from %d hits", query_id, len(models), raw_count)
    loci = _group_loci(models)
    for model in models:
        _mark_annotations(model, annotations, parameters["annotation_overlap"])
    unannotated = [model for model in models if not model.filtered_by_annotation]
    _LOG.info("%s: found %d loci and %d unannotated miniprot models", query_id, len(loci), len(unannotated))
    threads = parameters["threads"] if executor is None else 1
    if unannotated:
        if executor is None:
            _score_miniprot(unannotated, work, threads, len(protein))
        else:
            executor.submit(_score_miniprot, unannotated, work, threads, len(protein)).result()
    _refine(
        loci, genome, work, annotations, parameters["coverage_threshold"], len(protein),
        parameters["genewise_flank_bp"], parameters["annotation_overlap"], parameters["genewise_rescue_overlap"],
        parameters["genewise_coding_overlap_threshold"], threads, executor, genewise_workers,
        intron_fraction_threshold=parameters["genewise_intron_fraction_threshold"],
    )
    if simple_annotations is None:
        _outputs(loci, stage, query_id, len(protein), parameters)
    else:
        from ._simple import write_query

        annotated = [model for model in models if model.covered_residues is None]
        if annotated:
            def score_annotated():
                if unannotated:
                    _coverage(annotated, work, "annotated_miniprot", threads, len(protein))
                else:
                    _score_miniprot(annotated, work, threads, len(protein))

            if executor is None:
                score_annotated()
            else:
                executor.submit(score_annotated).result()
        write_query(loci, genome, stage, query_id, len(protein), parameters, simple_annotations)


def run_pseudofinder(
    query_fasta: str | Path,
    genome_fasta: str | Path,
    output_dir: str | Path,
    gff: str | Path | None = None,
    *,
    coverage_threshold: float = 0.90,
    flank: int = 1000,
    annotation_overlap: float = 0.50,
    rescue_overlap: float = 0.50,
    coding_overlap_threshold: float = 0.10,
    intron_fraction_threshold: float = _GENEWISE_INTRON_THRESHOLD,
    threads: int = 1,
    max_hits: int | None = None,
    max_intron: int | None = None,
    miniprot_mode: str = "windowed",
    query_batch_size: int = 128,
    index_cache_dir: str | Path | None = None,
    query_deduplication: bool = True,
    query_min_identity: float = 0.80,
    query_min_coverage: float = 0.80,
    query_metadata: str | Path | None = None,
    _simple_output: bool = False,
) -> Path:
    """Find candidate pseudogene and coding loci for one or more query proteins.

    Workflow
    --------
    Discover structures with miniprot across the target genome. Group same-strand
    models when shared CDS cover at least half of the shorter model's CDS, then
    filter annotated coding models. Score translated models against the original
    query with DIAMOND BLASTP, counting paired query residues in the best collinear,
    nonoverlapping HSP chain.
    Refine merged, low-coverage, intron-rich, or partially annotated loci with
    GeneWise. Rank models by the harmonic mean of CDS fraction and query coverage.
    For a model that
    crosses into annotated CDS, prefer a supported reconstruction that
    removes the excessive overlap. Use X for stops and frameshifts in peptides.

    Parameters
    ----------
    query_fasta : str or Path
        FASTA with one or more proteins and unique identifiers. One trailing stop
        marker per protein is allowed.
    genome_fasta : str or Path
        FASTA containing the target genomic DNA. Gzip-compressed input is allowed.
    output_dir : str or Path
        New or empty result directory, or a matching multi-query run directory.
    gff : str or Path, optional
        Existing GFF3 annotation in the same assembly, optionally gzip-compressed.
        Only CDS linked to a non-pseudogenic gene contribute to filtering.
    coverage_threshold : float, default 0.90
        Fraction of the original query needed to skip GeneWise refinement.
    flank : int, default 1000
        Base pairs added to each end of the miniprot CDS span, including merged loci,
        clipped to the contig and, for coding-overlap refinement, nearby annotated CDS.
    annotation_overlap : float, default 0.50
        Fraction of candidate CDS overlapped by the annotated CDS of a single
        same-strand coding gene. Models wholly covered by the union of known
        coding CDS are also filtered.
    rescue_overlap : float, default 0.50
        Minimum shared CDS fraction. For ordinary refinement, use the smaller
        of the GeneWise model and the input CDS (the union for a merged locus).
        For coding-overlap refinement, use the unannotated anchor CDS.
        For long-intron refinement, require this fraction of at least one input
        CDS block to be recovered and this fraction of the reconstruction CDS to
        lie within the candidate span.
    coding_overlap_threshold : float, default 0.10
        Refine surviving loci if a miniprot model overlaps one same-strand
        coding gene by more than this fraction of its CDS. A reconstruction
        that clears the threshold must have positive DIAMOND coverage.
    intron_fraction_threshold : float, default 0.50
        Run GeneWise across the whole candidate and flanks when the fraction of its
        first-to-last CDS span lying between CDS blocks exceeds this threshold.
        This trigger takes priority over coding overlap, merging, and low coverage.
    threads : int, default 1
        Threads for DIAMOND and whole-genome miniprot and maximum concurrent
        GeneWise jobs. In windowed mode miniprot uses one thread per window
        and this setting limits the number of concurrent windows.
    max_hits : int, optional
        Set miniprot's secondary-hit and reporting limits. Defaults to 50
        for both in genome mode. Windowed mode defaults to 200 secondary
        hits and leaves the reporting limit to miniprot.
    max_intron : int, optional
        Override miniprot's maximum intron setting in bp. By default PF uses
        five times the nearest-rank 99th percentile of unique intervals between
        annotated coding CDS blocks within each transcript. Without eligible
        introns the windowed scan uses miniprot's default and the genome scan uses
        miniprot's automatic setting (-I).
    miniprot_mode : {"windowed", "genome"}, default "windowed"
        Windowed mode scans 500 kb windows every 250 kb with a secondary
        score ratio of 0.2 and output score ratio of 0.1. Raw window alignments
        use local coordinates.
        The window manifest records offsets used to restore genome coordinates.
    query_batch_size : int, default 128
        Maximum number of query proteins per multi-query miniprot batch.
    index_cache_dir : str or Path, optional
        Shared miniprot cache root. Defaults to PSEUDOFINDER_INDEX_CACHE or the
        user's cache directory. Compatible runs reuse window FASTAs and indexes.
    query_deduplication : bool, default True
        Cluster multiple input proteins before batching and align their
        representatives. Resuming a legacy run reuses its original queries.
    query_min_identity : float, default 0.80
        Minimum fraction of identical residues across each direct alignment
        between a representative and a member.
    query_min_coverage : float, default 0.80
        Minimum alignment coverage of both the representative and the member.
    query_metadata : str or Path, optional
        TSV keyed by query_id with optional orthogroup and weight columns.
        Missing weights default to 1. If supplied, orthogroup labels restrict
        clustering to queries with the same label. Blank labels group together.
        Supplying metadata uses batch outputs even for one input protein.

    Returns
    -------
    pathlib.Path
        Absolute result directory containing loci.tsv, evidence.json,
        predictions.gff3, predicted_proteins.faa, and raw tool files for a single
        query. Multi-query runs put per-query outputs under queries/ and add
        top-level query_representatives.faa, query_members.tsv, queries.tsv,
        loci.tsv, and locus_support.tsv files.

    Notes
    -----
    Requires miniprot and DIAMOND on PATH. Similar-query clustering uses
    MMseqs2. GeneWise and its configuration
    files are required for loci selected for refinement. Use Python logging for
    progress messages. JSON uses zero-based half-open coordinates. GFF3 and
    TSV use one-based inclusive coordinates. Standard nuclear genetic code is
    assumed. Candidate labels describe the selected alignment evidence.
    """
    for name, value in (
        ("coverage_threshold", coverage_threshold),
        ("annotation_overlap", annotation_overlap),
        ("rescue_overlap", rescue_overlap),
        ("coding_overlap_threshold", coding_overlap_threshold),
        ("intron_fraction_threshold", intron_fraction_threshold),
        ("query_min_identity", query_min_identity),
        ("query_min_coverage", query_min_coverage),
    ):
        if not 0 < value <= 1:
            raise ValueError(f"{name} must be in (0, 1]")
    if miniprot_mode not in {"genome", "windowed"}:
        raise ValueError("miniprot_mode must be 'genome' or 'windowed'")
    if type(query_deduplication) is not bool:
        raise ValueError("query_deduplication must be a boolean")
    if max_hits is not None and (type(max_hits) is not int or max_hits < 1):
        raise ValueError("max_hits must be an integer >= 1")
    if max_intron is not None and (type(max_intron) is not int or max_intron < 1):
        raise ValueError("max_intron must be an integer >= 1")
    for name, value, minimum in (("flank", flank, 0), ("threads", threads, 1),
                                 ("query_batch_size", query_batch_size, 1)):
        if type(value) is not int or value < minimum:
            raise ValueError(f"{name} must be an integer >= {minimum}")
    query, genome, destination = (Path(path).expanduser().resolve() for path in (query_fasta, genome_fasta, output_dir))
    annotation = Path(gff).expanduser().resolve() if gff is not None else None
    for path in (query, genome, annotation):
        if path is not None and not path.is_file():
            raise FileNotFoundError(path)
    records = {}
    for query_id, sequence in _fasta(query):
        if query_id in records:
            raise ValueError(f"Duplicate query FASTA identifier: {query_id}")
        protein = sequence.removesuffix("*")
        if not re.fullmatch(r"[A-Z]+", protein):
            raise ValueError(f"Query {query_id!r} must be a nonempty protein without internal stop markers")
        records[query_id] = protein
    if not records:
        raise ValueError("Query FASTA must contain at least one protein")

    parameters = {
        "miniprot_mode": miniprot_mode,
        "miniprot_locus_overlap": _MINIPROT_LOCUS_OVERLAP,
        "threads": threads,
        "max_hits": max_hits,
        "annotation_filter": "coding_cds" if annotation else None,
        "annotation_overlap": annotation_overlap,
        "coverage_threshold": coverage_threshold,
        "genewise_flank_bp": flank,
        "genewise_rescue_overlap": rescue_overlap,
        "genewise_coding_overlap_threshold": coding_overlap_threshold,
        "genewise_intron_fraction_threshold": intron_fraction_threshold,
    }
    annotations = {}
    if annotation is not None:
        with _open_text(genome) as handle:
            contigs = {line[1:].split()[0] for line in handle if line.startswith(">") and line[1:].split()}
        introns = set() if max_intron is None else None
        annotations = _coding_annotations(annotation, contigs, intron_spans=introns)
        if introns:
            lengths = sorted(end - start for _, _, start, end in introns)
            rank = (99 * len(lengths) + 99) // 100
            p99 = lengths[rank - 1]
            max_intron = 5 * p99
            parameters.update(miniprot_intron_p99_bp=p99, miniprot_intron_count=len(lengths))
            _LOG.info("Using miniprot -G %d bp (5 × P99 of %d annotated coding introns)", max_intron, len(lengths))
        elif introns is not None:
            _LOG.info("No annotated coding introns found; using miniprot's intron setting for %s mode", miniprot_mode)
    if max_intron is not None:
        parameters["miniprot_max_intron_bp"] = max_intron

    if _simple_output or len(records) > 1 or query_metadata is not None:
        from ._batch import run_batch
        from ._queries import read_query_metadata

        metadata = read_query_metadata(query_metadata, records)
        clustering = ({"min_identity": query_min_identity, "min_coverage": query_min_coverage}
                      if query_deduplication and not _simple_output else None)
        return run_batch(records, genome, annotation, annotations, destination, parameters, query_batch_size,
                         index_cache_dir, metadata, query_metadata is not None, clustering, simple=_simple_output)

    if destination.exists() and (not destination.is_dir() or any(destination.iterdir())):
        raise FileExistsError(f"Output path must be a new or empty directory: {destination}")
    query_id, protein = next(iter(records.items()))
    index_cache = _miniprot_index_cache(file_signature(genome), miniprot_mode, index_cache_dir)
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".pseudofinder-", dir=destination.parent) as temporary:
        stage = Path(temporary) / "result"
        work = stage / "raw"
        work.mkdir(parents=True)
        _write_fasta(work / "query.fa", [("query", protein)])
        if miniprot_mode == "windowed":
            _LOG.info("Scanning 500 kb genome windows with miniprot (%d concurrent jobs)", threads)
            models = _windowed_miniprot(genome, work, threads, max_hits, index_cache, max_intron=max_intron)
        else:
            raw_name = "miniprot.gff3"
            _LOG.info("Scanning the genome with miniprot")
            reference = index_cache.reference("genome", threads, target=genome)
            _run([
                *_genome_miniprot_args(threads, max_hits, max_intron), str(reference), "query.fa",
            ], work / raw_name, work)
            models = _miniprot_models(work / raw_name, f"raw/{raw_name}")
        _finish_query(models, genome, stage, query_id, protein, annotations, parameters)
        stage.rename(destination)
    _LOG.info("Wrote results to %s", destination)
    return destination
