"""Regression coverage for query isolation, batching, and resuming."""

import csv
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from threading import Barrier
import unittest
from unittest.mock import patch

from pseudofinder.pipeline import _fasta, run_pseudofinder
from pseudofinder import run_simple


class MultiQueryTests(unittest.TestCase):
    def setUp(self):
        self.root = Path(self.enterContext(TemporaryDirectory()))
        self.genome = self.root / "genome.fa"
        self.genome.write_text(">Chr1\n" + "A" * 510_000 + "\n")
        self.queries = self.root / "queries.faa"
        self.queries.write_text(">a/first\nMMM\n>b\nKKK*\n")
        self.destination = self.root / "out"
        self.cache = self.root / "cache"
        self.scans = []
        self.scan_args = []
        self.indexes = []
        self.fail_window = False

    def run_tool(self, args, output, cwd):
        if args[:2] == ["mmseqs", "easy-search"]:
            (cwd / args[4]).touch()
            return
        if args[0] != "miniprot":
            return
        if "-d" in args:
            self.assertEqual(args[args.index("-L") + 1], "15")
            index = Path(args[args.index("-d") + 1])
            self.indexes.append(index.name)
            index.write_text("index")
            output.touch()
            return
        batch = list(_fasta(cwd / args[-1]))
        self.scan_args.append(args)
        self.scans.append((output.stem, tuple(name for name, _ in batch)))
        if self.fail_window and output.stem.startswith("w000002"):
            self.fail_window = False
            raise RuntimeError("interrupted window")
        output.write_text("".join(
            f"##PAF\t{name}\t{len(sequence)}\t0\t{len(sequence)}\t+\tChr1\t500000\t10\t"
            f"{10 + 3 * len(sequence)}\t{3 * len(sequence)}\t{3 * len(sequence)}\t0\tcg:Z:{len(sequence)}M\n"
            f"##STA\t{sequence}\nChr1\tminiprot\tCDS\t11\t{10 + 3 * len(sequence)}\t.\t+\t0\tParent=m\n"
            for name, sequence in batch
        ))

    def coverage(self, models, work, label, threads, length):
        self.assertEqual(threads, 1)
        query = next(_fasta(work / "query.fa"))[1]
        for model in models:
            self.assertEqual(model.protein, query)
            model.covered_residues = length

    def analyze(self, **kwargs):
        with (patch("pseudofinder.pipeline._run", side_effect=self.run_tool),
              patch("pseudofinder._indexes.which", return_value=sys.executable),
              patch("pseudofinder.pipeline._coverage", side_effect=self.coverage)):
            return run_pseudofinder(self.queries, self.genome, self.destination, index_cache_dir=self.cache, **kwargs)

    def test_simple_single_and_batch_keep_all_queries_and_annotated_matches(self):
        annotation = self.root / "annotation.gff3"
        annotation.write_text(
            "Chr1\tref\tgene\t11\t19\t.\t+\t.\tID=g;gene_biotype=protein_coding\n"
            "Chr1\tref\tCDS\t11\t19\t.\t+\t0\tParent=g\n"
            "Chr1\tref\tpseudogene\t11\t28\t.\t-\t.\tID=p\n"
            "Chr1\tref\tgene\t100\t219\t.\t+\t.\tID=g2;gene_biotype=protein_coding\n"
            "Chr1\tref\tmRNA\t100\t219\t.\t+\t.\tID=t2;Parent=g2\n"
            "Chr1\tref\tCDS\t100\t119\t.\t+\t0\tParent=t2\n"
            "Chr1\tref\tCDS\t200\t219\t.\t+\t0\tParent=t2\n"
        )
        single = self.root / "single.faa"
        single.write_text(">a\nMMM\n")
        self.queries.write_text(">a\nMMM\n>b\nMMM\n")
        with (patch("pseudofinder.pipeline._run", side_effect=self.run_tool),
              patch("pseudofinder._indexes.which", return_value=sys.executable),
              patch("pseudofinder.pipeline._coverage", side_effect=self.coverage),
              patch("pseudofinder._batch._query_plan", side_effect=AssertionError("simple clusters queries"))):
            one = run_simple(single, self.genome, self.root / "one", gff=annotation, threads=2,
                             index_cache_dir=self.cache)
            both = run_simple(self.queries, self.genome, self.destination, gff=annotation, threads=2,
                              index_cache_dir=self.cache)
        self.assertEqual([keys for _, keys in self.scans], [
            ("q000001",), ("q000001",), ("q000001", "q000002"), ("q000001", "q000002"),
        ])
        self.assertTrue(all(args[args.index("-G") + 1] == "400" for args in self.scan_args))
        self.assertFalse((both / "locus_support.tsv").exists())
        for name in ("loci.csv", "predictions.gff3", "pseudo_cds.fna", "pseudo_aa.faa",
                     "details/annotation_overlaps.tsv", "details/models.tsv", "details/disruptions.tsv"):
            self.assertEqual((one / "queries/q000001" / name).read_bytes(),
                             (both / "queries/q000001" / name).read_bytes())
        with (both / "queries/q000002/loci.csv").open() as handle:
            rows = list(csv.DictReader(handle))
        self.assertEqual(len(rows), 2)
        self.assertEqual(rows[0]["best_annotation_id"], "g")
        self.assertEqual(rows[0]["candidate_overlap_pct"], "100.0")
        with (both / "queries/q000002/details/models.tsv").open() as handle:
            self.assertEqual(next(csv.DictReader(handle, delimiter="\t"))["status"], "filtered_annotation")
        with (both / "queries/q000002/details/annotation_overlaps.tsv").open() as handle:
            hits = {entry["feature_id"]: entry for entry in csv.DictReader(handle, delimiter="\t")
                    if entry["locus_id"] == rows[0]["locus_id"]}
        self.assertEqual((hits["g"]["basis"], hits["g"]["candidate_overlap_pct"]), ("cds", "100.0"))
        self.assertEqual((hits["p"]["strand"], hits["p"]["annotation_overlap_pct"]), ("-", "50.0"))

    def test_shared_scan_preserves_query_identity_and_reports_shared_structures(self):
        result = self.analyze(threads=2)
        self.assertEqual(len(self.scans), 2)
        self.assertTrue(all(keys == ("q000001", "q000002") for _, keys in self.scans))
        self.assertEqual(len(self.indexes), 2)
        with (result / "loci.tsv").open() as handle:
            rows = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([row["query_id"] for row in rows], ["a/first", "a/first", "b", "b"])
        self.assertTrue(all(row["classification"] == "coding_candidate" for row in rows))
        with (result / "locus_support.tsv").open() as handle:
            support = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([json.loads(row["query_ids_json"]) for row in support], [["a/first", "b"]] * 2)
        self.assertEqual(self.analyze(threads=1), result)
        self.assertEqual(len(self.scans), 2)
        with self.assertRaisesRegex(ValueError, "analysis settings differ"):
            self.analyze(flank=2)

    def test_resume_reuses_successful_window_and_indexes_across_batches(self):
        self.fail_window = True
        with self.assertRaisesRegex(RuntimeError, "interrupted window"):
            self.analyze(query_batch_size=1)
        first = self.destination / "raw/miniprot/batch000001/w000001.gff3"
        self.assertTrue(first.is_file())
        self.assertFalse((first.parent / "w000002.gff3").exists())

        self.scans.clear()
        self.analyze(query_batch_size=1)
        self.assertEqual(len(self.scans), 3)
        self.assertNotIn(("w000001.gff3", ("q000001",)), self.scans)
        self.assertEqual(len(self.indexes), 2)
        self.assertTrue((self.destination / "queries/q000002/evidence.json").is_file())

    def test_default_query_clustering_preserves_members_and_sums_weights(self):
        self.queries.write_text(
            ">a\nMACDEFHIKL\n>a-copy\nMACDEFHIKL\n>b\nMACDEFHIVM\n"
            ">c\nMACDEFHVML\n>d\nMACKELHIKL\n>e\nMACDEFHVVV\n"
        )
        metadata = self.root / "metadata.tsv"
        metadata.write_text(
            "query_id\torthogroup\tweight\na\tOG1\t2\na-copy\tOG1\t3\nb\tOG1\t0.5\n"
            "c\tOG1\t\nd\tOG2\t\ne\tOG1\t\n"
        )
        other_tool = self.run_tool

        def run_tool(args, output, cwd):
            if args[:2] != ["mmseqs", "easy-search"]:
                return other_tool(args, output, cwd)
            self.assertEqual(args[args.index("--min-seq-id") + 1], "0.8")
            self.assertEqual(args[args.index("-c") + 1], "0.8")
            self.assertEqual(args[args.index("--cov-mode") + 1], "0")
            self.assertEqual(args[args.index("-a") + 1], "1")
            self.assertEqual(len(list(_fasta(cwd / args[2]))), 5)
            (cwd / args[4]).write_text(
                "p1\tp2\t8\t10\t1\t10\t1\t10\n"
                "p1\tp3\t7\t10\t1\t10\t1\t10\n"
                "p1\tp4\t9\t10\t1\t10\t1\t10\n"
                "p1\tp5\t7\t8\t1\t8\t1\t7\n"
            )

        with patch.object(self, "run_tool", side_effect=run_tool) as tools:
            result = self.analyze(query_metadata=metadata)
            self.analyze(query_metadata=metadata, threads=2)
        self.assertEqual(sum(call.args[0][0] == "mmseqs" for call in tools.call_args_list), 1)
        self.assertEqual([name for name, _ in _fasta(result / "query_representatives.faa")],
                         ["a", "c", "d", "e"])
        with (result / "query_members.tsv").open() as handle:
            members = list(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual([row["member_id"] for row in members if row["representative_id"] == "a"],
                         ["a", "a-copy", "b"])
        with (result / "queries.tsv").open() as handle:
            representative = next(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual(float(representative["query_weight"]), 5.5)
        with (result / "locus_support.tsv").open() as handle:
            locus = next(csv.DictReader(handle, delimiter="\t"))
        self.assertEqual((locus["query_count"], locus["represented_query_count"]), ("4", "6"))
        self.assertEqual(float(locus["support_weight"]), 8.5)
        self.assertEqual(json.loads(locus["orthogroup_ids_json"]), ["OG1", "OG2"])

    def test_legacy_batch_resumes_without_reclustering(self):
        self.queries.write_text(">a\nMMM\n>b\nMMM\n")
        result = self.analyze(query_deduplication=False)
        manifest = result / "run.json"
        settings = json.loads(manifest.read_text())
        settings["format"] = 2
        del settings["query_clustering"], settings["query_metadata_sha256"]
        manifest.write_text(json.dumps(settings))
        (result / "query_members.tsv").unlink()
        self.scans.clear()

        self.assertEqual(self.analyze(), result)
        self.assertFalse(self.scans)
        self.assertEqual([name for name, _ in _fasta(result / "query_representatives.faa")], ["a", "b"])

    def test_passes_five_times_p99_to_windowed_and_genome_scans(self):
        gff = self.root / "annotation.gff3"
        rows = [
            "Chr1\tref\tgene\t1000\t8000\t.\t+\t.\tID=g;locus_type=protein_coding",
            "Chr1\tref\tmRNA\t1000\t8000\t.\t+\t.\tID=t;Parent=g",
            "Chr1\tref\tmRNA\t1000\t8000\t.\t+\t.\tID=alt;Parent=g",
            "Chr1\tref\tpseudogene\t9000\t15000\t.\t+\t.\tID=p",
            "Chr1\tref\tmRNA\t9000\t15000\t.\t+\t.\tID=pt;Parent=p",
            "Chr1\tref\tCDS\t9000\t9010\t.\t+\t0\tParent=pt",
            "Chr1\tref\tCDS\t14990\t15000\t.\t+\t0\tParent=pt",
            "Chr1\tref\tgene\t20000\t26000\t.\t+\t.\tID=untyped",
            "Chr1\tref\tmRNA\t20000\t26000\t.\t+\t.\tID=ut;Parent=untyped",
            "Chr1\tref\tCDS\t20000\t20029\t.\t+\t0\tParent=ut",
            "Chr1\tref\tCDS\t25971\t26000\t.\t+\t0\tParent=ut",
        ]
        positions = [1000 + 40 * i for i in range(100)] + [5560]
        for start in positions:
            rows.append(f"Chr1\tref\tCDS\t{start}\t{start + 29}\t.\t+\t0\tParent=t,alt")
        gff.write_text("\n".join(rows) + "\n")

        for mode, query_count in (("windowed", 2), ("genome", 2), ("windowed", 1), ("genome", 1)):
            with self.subTest(mode=mode, query_count=query_count):
                self.destination = self.root / f"{mode}-{query_count}"
                self.queries.write_text(">a\nMMM\n" + (">b\nKKK\n" if query_count == 2 else ""))
                self.scan_args.clear()
                self.analyze(gff=gff, miniprot_mode=mode)
                self.assertTrue(self.scan_args)
                for args in self.scan_args:
                    self.assertEqual(args[args.index("-G") + 1], "50")
                    self.assertNotIn("-I", args)
                relative = "queries/q000001/evidence.json" if query_count == 2 else "evidence.json"
                params = json.loads((self.destination / relative).read_text())["parameters"]
                self.assertEqual(params["miniprot_intron_p99_bp"], 10)
                self.assertEqual(params["miniprot_intron_count"], 100)
                self.assertEqual(params["miniprot_max_intron_bp"], 50)

    def test_override_and_annotation_without_introns(self):
        gff = self.root / "annotation.gff3"
        gff.write_text(
            "Chr1\tref\tgene\t1000\t1029\t.\t+\t.\tID=g\n"
            "Chr1\tref\tCDS\t1000\t1029\t.\t+\t0\tParent=g\n"
        )
        self.analyze(gff=gff, miniprot_mode="genome")
        self.assertTrue(all("-I" in args and "-G" not in args for args in self.scan_args))
        with self.assertRaisesRegex(ValueError, "analysis settings differ"):
            self.analyze(gff=gff, miniprot_mode="genome", max_intron=300)
        self.destination = self.root / "override"
        self.scan_args.clear()
        self.analyze(max_intron=300)
        self.assertTrue(all(args[args.index("-G") + 1] == "300" for args in self.scan_args))
        self.assertNotIn("miniprot_intron_p99_bp", json.loads((self.destination / "run.json").read_text())["parameters"])

    def test_final_query_can_use_both_workers_for_genewise(self):
        concurrent_jobs = Barrier(2)
        original_coverage = self.coverage

        def coverage(models, work, label, threads, length):
            original_coverage(models, work, label, threads, length)
            if next(_fasta(work / "query.fa"))[1] == "KKK":
                for model in models:
                    model.covered_residues = 1

        def genewise(job, work):
            concurrent_jobs.wait(timeout=5)
            locus, anchor, focus, window, _ = job
            return locus, anchor, focus, window, "raw/wise.txt", None

        with (patch.object(self, "coverage", side_effect=coverage),
              patch("pseudofinder.pipeline._run_genewise", side_effect=genewise) as wise):
            self.analyze(threads=2)
        self.assertEqual(wise.call_count, 2)

    def test_independent_runs_reuse_only_matching_reference_and_window_indexes(self):
        self.analyze(threads=2)
        self.assertEqual(len(self.indexes), 2)
        index_dir, = self.cache.iterdir()
        self.assertTrue(index_dir.name.endswith("-w500000-s250000"))
        self.assertEqual(len(list(index_dir.glob("*.fa"))), 2)
        self.assertEqual(len(list(index_dir.glob("*.mpi"))), 2)
        self.queries.write_text(">c\nHHH\n>d\nPPP\n")
        self.destination = self.root / "second-run"
        self.analyze(threads=1, max_hits=30)
        self.assertEqual(len(self.indexes), 2)

        self.destination = self.root / "third-run"
        with patch("pseudofinder.pipeline._MINIPROT_STEP", 100_000):
            self.analyze()
        self.assertEqual(len(self.indexes), 4)
        self.assertTrue(any(directory.name.endswith("-w500000-s100000") for directory in self.cache.iterdir()))

        self.genome.write_text(">Chr1\n" + "C" * 510_000 + "\n")
        self.destination = self.root / "changed-genome"
        self.analyze()
        self.assertEqual(len(self.indexes), 6)
