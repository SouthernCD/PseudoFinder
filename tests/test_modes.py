"""Exercise the mode interfaces and OrthoFinder input validation."""

import csv
import gzip
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from pseudofinder import run_family, run_genome, run_simple
from pseudofinder.__main__ import main
from pseudofinder.pipeline import _fasta


class ModeTests(unittest.TestCase):
    def setUp(self):
        root = Path(self.enterContext(TemporaryDirectory()))
        self.table = root / "Orthogroups.tsv"
        self.proteomes = root / "proteomes"
        self.proteomes.mkdir()
        self.results = root / "results"

    def test_genome_resolves_ids_by_species_and_preserves_og_membership(self):
        self.table.write_text("Orthogroup\tA\tB\nOG0\tshared, other\t\nOG1\t\tshared\n")
        (self.proteomes / "A.faa").write_text(">shared description\nMFL\n>other\nMHR\n>unused\nMVV\n")
        with gzip.open(self.proteomes / "B.faa.gz", "wt") as handle:
            handle.write(">shared\nMAK\n")

        def capture(query, target, output, *, gff, query_metadata, threads):
            self.assertEqual((target, output, gff, threads), ("target.fa", self.results, None, 2))
            self.assertEqual(list(_fasta(query)), [("A|shared", "MFL"), ("A|other", "MHR"), ("B|shared", "MAK")])
            self.assertEqual(query_metadata.read_text(), "query_id\torthogroup\nA|shared\tOG0\nA|other\tOG0\nB|shared\tOG1\n")
            self.results.mkdir()
            return self.results

        with patch("pseudofinder.modes.run_pseudofinder", side_effect=capture):
            self.assertEqual(run_genome(self.table, self.proteomes, "target.fa", self.results, threads=2),
                             self.results)
        with (self.results / "query_sources.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(rows[-1], {"query_id": "B|shared", "orthogroup": "OG1",
                                    "species_id": "B", "protein_id": "shared"})

    def test_genome_reports_multiple_input_problems_before_analysis(self):
        self.table.write_text("Orthogroup\tA\tB\nOG0\tmissing\tb\n")
        (self.proteomes / "A.faa").write_text(">extra\nMFL\n>extra\nMHR\n")
        with patch("pseudofinder.modes.run_pseudofinder") as run:
            with self.assertRaises(ValueError) as failure:
                run_genome(self.table, self.proteomes, "target.fa", self.results)
            run.assert_not_called()
        self.assertIn("A: duplicate FASTA IDs (1): extra", str(failure.exception))
        self.assertIn("A: IDs missing from FASTA (1): missing", str(failure.exception))
        self.assertIn("B: missing proteome", str(failure.exception))

    def test_genome_rejects_protein_assigned_to_multiple_ogs(self):
        self.table.write_text("Orthogroup\tA\nOG0\tgene\nOG1\tgene\n")
        with self.assertRaisesRegex(ValueError, "A/gene is already assigned in OG0"):
            run_genome(self.table, self.proteomes, "target.fa", self.results)

    def test_simple_preserves_direct_entry_and_family_uses_batch_metadata(self):
        def capture(query, target, output, **options):
            self.assertEqual((query, target, output), ("query.faa", "target.fa", self.results))
            if "query_metadata" in options:
                self.assertEqual(options["query_metadata"].read_text(), "query_id\n")
            return self.results

        with patch("pseudofinder.modes.run_pseudofinder", side_effect=capture) as run:
            run_simple("query.faa", "target.fa", self.results)
            run_family("query.faa", "target.fa", self.results)
        self.assertNotIn("query_metadata", run.call_args_list[0].kwargs)
        self.assertTrue(run.call_args_list[0].kwargs["_simple_output"])
        self.assertIn("query_metadata", run.call_args_list[1].kwargs)

    def test_cli_dispatch_and_legacy_compatibility(self):
        shared = ["--target", "target.fa", "--out", "results"]
        with patch("builtins.print"), patch("pseudofinder.__main__.logging.basicConfig"):
            for mode in ("simple", "family"):
                with patch(f"pseudofinder.__main__.run_{mode}") as run:
                    main([mode, "--query", "query.faa", *shared])
                    run.assert_called_once_with(genome_fasta="target.fa", output_dir="results", query_fasta="query.faa")
            with patch("pseudofinder.__main__.run_genome") as run:
                main(["genome", "--orthogroups", "Orthogroups.tsv", "--proteomes", "proteomes", *shared,
                      "--miniprot-mode", "genome"])
                run.assert_called_once_with(genome_fasta="target.fa", output_dir="results",
                                            orthogroups="Orthogroups.tsv", proteomes_dir="proteomes",
                                            miniprot_mode="genome")
            with patch("pseudofinder.__main__.run_pseudofinder") as run:
                main(["query.faa", "target.fa", "results", "--threads", "3"])
                run.assert_called_once_with(query_fasta="query.faa", genome_fasta="target.fa",
                                            output_dir="results", threads=3)
