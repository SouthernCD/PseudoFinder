"""Command-line entry point for PseudoFinder."""

import argparse
import logging
import sys

from .modes import run_family, run_genome, run_simple
from .pipeline import run_pseudofinder


def _add_analysis_arguments(parser):
    parser.add_argument("--gff", help="GFF3 annotation used to filter coding CDS and estimate intron length")
    parser.add_argument("--threads", type=int, help="Number of workers or threads")
    parser.add_argument("--query-batch-size", type=int, help="Maximum proteins per multi-query batch (default: 128)")
    parser.add_argument("--no-query-deduplication", dest="query_deduplication", action="store_false",
                        help="Align every input protein instead of clustering multiple queries")
    parser.add_argument("--query-min-identity", type=float, help="Minimum query cluster identity (default: 0.80)")
    parser.add_argument("--query-min-coverage", type=float,
                        help="Minimum query cluster coverage of both proteins (default: 0.80)")
    parser.add_argument("--index-cache-dir", help="Shared directory for miniprot window FASTAs and indexes")
    parser.add_argument("--miniprot-mode", choices=("windowed", "genome"), help="Genome scan mode (default: windowed)")
    parser.add_argument("--max-hits", type=int, help="Override miniprot secondary-hit and reporting limits")
    parser.add_argument("--max-intron", type=int,
                        help="miniprot -G in bp (default: 5 × P99 of annotated coding introns, if available)")
    parser.add_argument("--coverage-threshold", type=float, help="Query coverage required to skip GeneWise (default: 0.90)")
    parser.add_argument("--flank", type=int, help="GeneWise flank in bp on each side (default: 1000)")
    parser.add_argument("--annotation-overlap", type=float, help="CDS overlap fraction used for annotation filtering (default: 0.50)")
    parser.add_argument("--rescue-overlap", type=float, help="Minimum CDS overlap fraction for GeneWise replacement (default: 0.50)")
    parser.add_argument("--coding-overlap-threshold", type=float,
                        help="Annotated coding CDS overlap that triggers GeneWise (default: 0.10)")
    parser.add_argument("--intron-fraction-threshold", type=float,
                        help="Gene-body intron fraction above which GeneWise runs (default: 0.50)")


def _add_query_metadata(parser):
    parser.add_argument("--query-metadata", help="TSV keyed by query_id with optional orthogroup and weight columns")


def main(argv=None) -> None:
    """Parse both the mode-based and the original positional command line."""
    argv = sys.argv[1:] if argv is None else argv
    modes = {"simple": run_simple, "family": run_family, "genome": run_genome}
    if argv and argv[0] not in {*modes, "-h", "--help"}:
        parser = argparse.ArgumentParser(prog="pseudofinder", argument_default=argparse.SUPPRESS)
        parser.add_argument("query_fasta", help="FASTA containing one or more query proteins")
        parser.add_argument("genome_fasta", help="Target genome FASTA")
        parser.add_argument("output_dir", help="New, empty, or matching multi-query results directory")
        _add_analysis_arguments(parser)
        _add_query_metadata(parser)
        run = run_pseudofinder
        arguments = vars(parser.parse_args(argv))
    else:
        parser = argparse.ArgumentParser(
            prog="pf",
            description="Identify candidate pseudogene loci in one target genome.",
            epilog="Original syntax: pseudofinder QUERY_FASTA GENOME_FASTA OUTPUT_DIR [options]",
        )
        subparsers = parser.add_subparsers(dest="mode", required=True)
        descriptions = {
            "simple": "Analyze a protein FASTA and report results by query",
            "family": "Collect evidence from one protein family",
            "genome": "Collect evidence from an orthogroup table and species proteomes",
        }
        for mode, description in descriptions.items():
            command = subparsers.add_parser(
                mode, help=description, description=description, argument_default=argparse.SUPPRESS,
            )
            command.add_argument("--target", dest="genome_fasta", required=True, help="Target genome FASTA")
            command.add_argument("--out", dest="output_dir", required=True, help="Results directory")
            _add_analysis_arguments(command)
            if mode == "genome":
                command.add_argument("--orthogroups", required=True, help="OrthoFinder-style Orthogroups.tsv")
                command.add_argument("--proteomes", dest="proteomes_dir", required=True,
                                     help="Directory of <species>.faa or <species>.faa.gz files")
            else:
                command.add_argument("--query", dest="query_fasta", required=True, help="Query protein FASTA")
                _add_query_metadata(command)
        arguments = vars(parser.parse_args(argv))
        run = modes[arguments.pop("mode")]

    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    print(run(**arguments))


if __name__ == "__main__":
    main()
