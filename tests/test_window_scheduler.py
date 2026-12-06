"""Tests for window scheduling and genomic hit reconciliation."""

import json
import sys
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from threading import Event
from unittest.mock import patch

from pseudofinder._parallel import completed_windows
from pseudofinder.pipeline import _windowed_miniprot, run_pseudofinder


class WindowSchedulerTests(unittest.TestCase):
    def test_idle_worker_takes_next_window_without_waiting_for_first(self):
        later_window_started = Event()

        def scan(window):
            if window == 0:
                self.assertTrue(later_window_started.wait(5))
            if window == 8:
                later_window_started.set()
            return window

        results = list(completed_windows(range(9), scan, workers=2))
        self.assertEqual(sorted(results), list(range(9)))
        self.assertNotEqual(results[0], 0)

    def test_windowed_miniprot_restores_genomic_order(self):
        later_window_finished = Event()
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            genome = root / "genome.fa"
            genome.write_text(">Chr1\n" + "A" * 510_000 + "\n")
            work = root / "raw"
            work.mkdir()

            def run(args, output, cwd):
                self.assertEqual(args[args.index("-t") + 1], "1")
                if output.stem == "w000001":
                    self.assertTrue(later_window_finished.wait(5))
                output.write_text(
                    "##PAF\tquery\t3\t0\t3\t+\tChr1\t500000\t10\t19\t9\t9\t0\tcg:Z:3M\n"
                    "##STA\tMMM\nChr1\tminiprot\tCDS\t11\t19\t.\t+\t0\tParent=m\n"
                )
                if output.stem == "w000002":
                    later_window_finished.set()

            with patch("pseudofinder.pipeline._run", side_effect=run):
                models = _windowed_miniprot(genome, work, threads=2, max_hits=None)

            self.assertEqual([m.id for m in models], ["w000001.mp000001", "w000002.mp000001"])
            self.assertEqual([m.span for m in models], [(10, 19), (250_010, 250_019)])

    def test_pipeline_only_discards_identical_hits_from_overlapping_windows(self):
        with TemporaryDirectory() as temporary:
            root = Path(temporary)
            genome, query = root / "genome.fa", root / "query.fa"
            genome.write_text(">Chr1\n" + "A" * 510_000 + "\n")
            query.write_text(">query\nMMMMM\n")

            def hit(start, qstart=0, qend=3, strand="+", cigar="3M", peptide="MMM"):
                return (
                    f"##PAF\tquery\t5\t{qstart}\t{qend}\t{strand}\tChr1\t500000\t"
                    f"{start}\t{start + 9}\t3\t3\t0\tcg:Z:{cigar}\n##STA\t{peptide}\n"
                    f"Chr1\tminiprot\tCDS\t{start + 1}\t{start + 9}\t.\t{strand}\t0\tParent=m\n"
                )

            def run(args, output, cwd):
                if "-d" in args:
                    Path(args[args.index("-d") + 1]).write_text("index")
                elif output.stem == "w000001":
                    output.write_text(hit(250_010))
                elif output.stem == "w000002":
                    output.write_text(
                        hit(10) + hit(10, qstart=1, qend=4) + hit(10, qend=4, cigar="1M1I2M")
                        + hit(10, peptide="M*M") + hit(10, strand="-")
                    )

            def coverage(models, work, tool, threads, length):
                if tool == "miniprot":
                    self.assertEqual(len(models), 5)
                for model in models:
                    model.covered_residues = length

            def genewise(job, work):
                locus, anchor, focus, window, _ = job
                return locus, anchor, focus, window, "raw/wise.txt", None

            with (patch("pseudofinder.pipeline._run", side_effect=run),
                  patch("pseudofinder._indexes.which", return_value=sys.executable),
                  patch("pseudofinder.pipeline._coverage", side_effect=coverage),
                  patch("pseudofinder.pipeline._run_genewise", side_effect=genewise)):
                result = run_pseudofinder(query, genome, root / "results", threads=2, index_cache_dir=root / "cache")

            evidence = json.loads((result / "evidence.json").read_text())
            models = [model for locus in evidence["loci"] for model in locus["models"]]
            self.assertEqual(len(models), 5)
            self.assertEqual({model["id"] for model in models}, {
                "w000001.mp000001", *(f"w000002.mp{i:06d}" for i in range(2, 6)),
            })
