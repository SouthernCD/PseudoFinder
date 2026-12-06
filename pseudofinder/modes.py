"""Public entry points for the three ways of organizing queries."""

from collections import defaultdict
import csv
from pathlib import Path
from tempfile import TemporaryDirectory
from urllib.parse import quote

from .pipeline import _fasta, _open_text, _write_fasta, run_pseudofinder


def run_simple(
    query_fasta: str | Path,
    genome_fasta: str | Path,
    output_dir: str | Path,
    *,
    gff: str | Path | None = None,
    **options,
) -> Path:
    """Scan each original protein independently and retain annotated matches.

    Parameters
    ----------
    query_fasta, genome_fasta, output_dir, gff
        See `run_pseudofinder`.
    **options
        Additional settings accepted by `run_pseudofinder`. Simple mode
        always scans the original queries.

    Returns
    -------
    pathlib.Path
        Results directory containing `queries.tsv` and one CSV, GFF3,
        nucleotide FASTA, and protein FASTA per query.
    """
    return run_pseudofinder(query_fasta, genome_fasta, output_dir, gff=gff, _simple_output=True, **options)


def run_family(
    query_fasta: str | Path,
    genome_fasta: str | Path,
    output_dir: str | Path,
    *,
    gff: str | Path | None = None,
    query_metadata: str | Path | None = None,
    **options,
) -> Path:
    """Collect one protein family's structure evidence in one batch run.

    Parameters
    ----------
    query_fasta, genome_fasta, output_dir, gff
        See `run_pseudofinder`. All proteins in the FASTA belong to one
        family for this analysis.
    query_metadata : str or pathlib.Path, optional
        TSV with `query_id` and optional `orthogroup` and `weight` fields.
    **options
        Additional settings accepted by `run_pseudofinder`.

    Returns
    -------
    pathlib.Path
        Directory containing per-representative evidence and support for
        exact selected CDS structures, including for a one-protein family.
    """
    if query_metadata is not None:
        return run_pseudofinder(query_fasta, genome_fasta, output_dir, gff=gff,
                                query_metadata=query_metadata, **options)
    with TemporaryDirectory(prefix="pf-family-") as temporary:
        metadata = Path(temporary) / "metadata.tsv"
        metadata.write_text("query_id\n")
        return run_pseudofinder(query_fasta, genome_fasta, output_dir, gff=gff,
                                query_metadata=metadata, **options)


def _read_orthogroups(table):
    """Read an OrthoFinder-style table, preserving its row and column order."""
    with _open_text(table) as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader, [])
        if len(header) < 2 or header[0].strip().lstrip("\ufeff") != "Orthogroup":
            raise ValueError(f"{table}: expected Orthogroup followed by one or more species columns")
        species = [name.strip() for name in header[1:]]
        if len(set(species)) != len(species) or any(
            not name or name in {".", ".."} or "/" in name or "\\" in name for name in species
        ):
            raise ValueError(f"{table}: species columns must have unique, nonempty file names")
        rows = []
        groups = set()
        assigned = {}
        for number, row in enumerate(reader, 2):
            if not row or not any(value.strip() for value in row):
                continue
            if len(row) != len(header):
                raise ValueError(f"{table}:{number}: expected {len(header)} TSV columns")
            group = row[0].strip()
            if not group or group in groups:
                raise ValueError(f"{table}:{number}: empty or duplicate orthogroup ID {group!r}")
            groups.add(group)
            for name, cell in zip(species, row[1:]):
                if not cell.strip():
                    continue
                for protein in map(str.strip, cell.split(",")):
                    if not protein or len(protein.split()) != 1:
                        raise ValueError(f"{table}:{number}: invalid protein ID in species {name!r}")
                    key = name, protein
                    if key in assigned:
                        raise ValueError(f"{table}:{number}: {name}/{protein} is already assigned in {assigned[key]}")
                    assigned[key] = group
                    rows.append((group, name, protein))
    if not rows:
        raise ValueError(f"{table}: no protein IDs listed")
    return species, rows


def _load_proteins(directory, species, members):
    if not directory.is_dir():
        raise NotADirectoryError(directory)
    requested = defaultdict(set)
    for _, name, protein in members:
        requested[name].add(protein)

    sequences, problems = {}, []
    for name in species:
        matches = [directory / (name + suffix) for suffix in (".faa", ".faa.gz")]
        files = [path for path in matches if path.is_file()]
        if len(files) != 1:
            reason = "missing" if not files else "ambiguous"
            problems.append(f"{name}: {reason} proteome ({matches[0].name} or {matches[1].name})")
            continue
        wanted = requested[name]
        seen = set()
        duplicate = set()
        for protein, sequence in _fasta(files[0]):
            if protein in seen:
                duplicate.add(protein)
            seen.add(protein)
            if protein in wanted:
                sequences[name, protein] = sequence
        for label, ids in (("duplicate FASTA IDs", duplicate), ("IDs missing from FASTA", wanted - seen)):
            if ids:
                examples = ", ".join(sorted(ids)[:10])
                problems.append(f"{name}: {label} ({len(ids)}): {examples}")
    if problems:
        raise ValueError("Invalid proteome inputs:\n" + "\n".join(problems))
    return sequences


def _write_tsv(handle, columns, rows):
    writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
    writer.writerow(columns)
    writer.writerows(rows)


def run_genome(
    orthogroups: str | Path,
    proteomes_dir: str | Path,
    genome_fasta: str | Path,
    output_dir: str | Path,
    *,
    gff: str | Path | None = None,
    **options,
) -> Path:
    """Collect all orthogroups' structure evidence against one target genome.

    Parameters
    ----------
    orthogroups : str or pathlib.Path
        TSV with an `Orthogroup` first column, one column per species, and
        comma-separated protein IDs or empty cells.
    proteomes_dir : str or pathlib.Path
        Directory containing one `<species>.faa` or `<species>.faa.gz` file
        for each species column. IDs are the first tokens in FASTA headers.
    genome_fasta, output_dir, gff
        See `run_pseudofinder`.
    **options
        Additional settings accepted by `run_pseudofinder`, with query
        metadata derived from the orthogroup table.

    Returns
    -------
    pathlib.Path
        Directory containing per-representative evidence, support for exact
        selected CDS structures, and `query_sources.tsv` for provenance.
    """
    if "query_metadata" in options:
        raise TypeError("run_genome derives query metadata from the orthogroup table")
    species, members = _read_orthogroups(Path(orthogroups).expanduser())
    sequences = _load_proteins(Path(proteomes_dir).expanduser(), species, members)
    sources = [(f"{quote(name, safe='')}|{quote(protein, safe='')}", group, name, protein)
               for group, name, protein in members]
    with TemporaryDirectory(prefix="pf-genome-") as temporary:
        work = Path(temporary)
        query, metadata = work / "queries.faa", work / "metadata.tsv"
        _write_fasta(query, ((key, sequences[name, protein]) for key, _, name, protein in sources))
        with metadata.open("w", newline="") as handle:
            _write_tsv(handle, ("query_id", "orthogroup"), ((key, group) for key, group, _, _ in sources))
        result = run_pseudofinder(query, genome_fasta, output_dir, gff=gff,
                                  query_metadata=metadata, **options)
    with TemporaryDirectory(prefix=".query-sources-", dir=result) as temporary:
        source_table = Path(temporary) / "query_sources.tsv"
        with source_table.open("w", newline="") as handle:
            _write_tsv(handle, ("query_id", "orthogroup", "species_id", "protein_id"), sources)
        source_table.replace(result / source_table.name)
    return result
