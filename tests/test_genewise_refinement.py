"""Regression tests for prioritizing intact loci over cross-gene models."""

import csv
import unittest
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest.mock import patch

from pseudofinder.pipeline import _Locus, _Model, _ToolError, _coverage, _group_loci, _mark_annotations, _refine
from pseudofinder._simple import AnnotationFeatures, write_query


def model(identifier, blocks, coverage=None, tool="miniprot"):
    return _Model(
        identifier, tool, "Chr1", "+", blocks, "MMMM", [], "raw/example",
        covered_residues=coverage,
    )


class GeneWiseRefinementTests(unittest.TestCase):
    def setUp(self):
        temporary = self.enterContext(TemporaryDirectory())
        self.work = Path(temporary)
        self.genome = self.work / "genome.fa"
        self.genome.write_text(">Chr1\n" + "A" * 1000 + "\n")
        self.annotations = {
            ("Chr1", "+"): [
                ((20, 30), "upstream", [(20, 30)]),
                ((180, 220), "neighbor", [(180, 220)]),
                ((500, 530), "first", [(500, 530)]),
                ((525, 560), "second", [(525, 560)]),
                ((558, 590), "third", [(558, 590)]),
            ],
        }

    def refine(self, original, replacement=None):
        _mark_annotations(original, self.annotations, 0.5)
        locus = _Locus("PF000001", [original])

        def run_genewise(job, work):
            queued, anchor, focus, window, _ = job
            return queued, anchor, focus, window, "raw/wise.txt", replacement

        with patch("pseudofinder.pipeline._run_genewise", side_effect=run_genewise) as wise, patch(
            "pseudofinder.pipeline._coverage",
        ):
            _refine([locus], self.genome, self.work, self.annotations, 0.9, 100, 100, 0.5, 0.5, 0.1, 1)
        return locus, wise.call_count

    def test_clean_reconstruction_can_replace_high_coverage_cross_gene_hit(self):
        original = model("mp1", [(40, 100), (160, 200)], 99)
        repaired = model("gw1", [(42, 100), (160, 175)], 65, "genewise")

        locus, calls = self.refine(original, repaired)

        self.assertEqual(calls, 1)
        self.assertEqual(original.coding_overlap, {"neighbor": 0.2})
        self.assertEqual(locus.genewise_trigger, "coding_overlap")
        self.assertEqual(locus.genewise_anchor, "mp1")
        self.assertEqual(locus.genewise_focus, [(40, 100), (160, 180)])
        self.assertEqual(locus.window, (30, 180))
        self.assertEqual(locus.status, "genewise_reduced_coding_overlap")
        self.assertIs(locus.winner, repaired)

    def test_exactly_ten_percent_does_not_trigger_high_coverage_hit(self):
        original = model("mp1", [(80, 170), (180, 190)], 100)

        locus, calls = self.refine(original)

        self.assertEqual(original.max_coding_overlap, 0.1)
        self.assertEqual(calls, 0)
        self.assertIsNone(locus.genewise_trigger)
        self.assertIs(locus.winner, original)

    def test_intron_fraction_threshold_is_strict(self):
        original = model("mp1", [(40, 70), (130, 160)], 100)

        locus, calls = self.refine(original)

        self.assertEqual(original.intron_fraction, 0.5)
        self.assertEqual(calls, 0)
        self.assertIs(locus.winner, original)

    def test_long_intron_uses_full_window_and_prefers_compact_supported_model(self):
        original = model("mp1", [(40, 65), (190, 240)], 95)
        repaired = model("gw1", [(40, 65), (70, 100)], 85, "genewise")

        locus, calls = self.refine(original, repaired)

        self.assertEqual(calls, 1)
        self.assertEqual(locus.genewise_trigger, "long_intron")
        self.assertEqual(locus.window, (0, 340))
        self.assertEqual(locus.genewise_focus, original.blocks)
        self.assertIs(locus.winner, repaired)

    def test_long_intron_does_not_replace_good_coverage_with_tiny_fragment(self):
        original = model("mp1", [(40, 65), (190, 240)], 95)
        fragment = model("gw1", [(40, 54)], 8, "genewise")

        locus, _ = self.refine(original, fragment)

        self.assertIs(locus.winner, original)
        self.assertEqual(locus.status, "miniprot_equal_or_better")

    def test_long_intron_resolved_into_known_coding_gene_filters_candidate(self):
        original = model("mp1", [(40, 65), (190, 240)], 90)
        annotated = model("gw1", [(180, 220)], 95, "genewise")

        locus, _ = self.refine(original, annotated)

        self.assertIsNone(locus.winner)
        self.assertEqual(locus.status, "genewise_long_intron_resolved_annotated")
        self.assertIn(annotated, locus.models)
        genome = {"Chr1": "A" * 1000}
        write_query([locus], genome, self.work, "query", 100, {"coverage_threshold": 0.9},
                    AnnotationFeatures(None, genome))
        with (self.work / "details/models.tsv").open() as handle:
            exported, = (row for row in csv.DictReader(handle, delimiter="\t") if row["selected"] == "1")
        self.assertEqual(exported["model_id"], "gw1")
        self.assertEqual(exported["status"], "genewise_long_intron_resolved_annotated")

    def test_long_intron_does_not_replace_model_with_a_hit_in_the_flank(self):
        original = model("mp1", [(80, 100), (200, 230)], 92)
        shifted = model("gw1", [(30, 95)], 100, "genewise")

        locus, _ = self.refine(original, shifted)

        self.assertIs(locus.winner, original)
        self.assertEqual(locus.status, "genewise_off_locus")

    def test_gene_wise_model_that_still_crosses_annotated_cds_is_rejected(self):
        original = model("mp1", [(40, 100), (160, 200)], 95)
        still_crosses = model("gw1", [(44, 100), (160, 195)], 100, "genewise")

        locus, calls = self.refine(original, still_crosses)

        self.assertEqual(calls, 1)
        self.assertEqual(locus.status, "genewise_coding_overlap")
        self.assertIs(locus.winner, original)
        self.assertIn(still_crosses, locus.models)

    def test_full_union_of_known_cds_filters_cross_gene_model(self):
        original = model("mp1", [(500, 590)])

        locus, calls = self.refine(original)

        self.assertEqual(original.annotated_by, [])
        self.assertEqual(original.coding_overlap_union, 1.0)
        self.assertEqual(calls, 0)
        self.assertEqual(locus.status, "filtered_known_cds_union")
        self.assertIsNone(locus.winner)

    def test_diamond_retries_translated_peptides_with_dna_letters(self):
        hit = model("mp1", [(40, 52)])
        hit.protein = "ACGT"

        def run(command, output, work):
            if "--ignore-warnings" not in command:
                raise RuntimeError("The sequences are expected to be proteins but only contain DNA letters")
            output.write_text("mp1\t1\t4\t1\t4\t4\n")

        with patch("pseudofinder.pipeline._run", side_effect=run) as diamond:
            _coverage([hit], self.work, "miniprot", 1, 4)
        self.assertEqual(hit.covered_residues, 4)
        self.assertEqual(diamond.call_count, 2)

    def test_genewise_crash_preserves_miniprot_model_after_retry(self):
        original = model("mp1", [(40, 100)], 55)
        locus = _Locus("PF000001", [original])

        def crash(command, output, work):
            output.with_name(output.name + ".stderr").write_text("aborted")
            raise _ToolError(command[0], -6, "aborted")

        with patch("pseudofinder.pipeline._run", side_effect=crash) as genewise:
            _refine([locus], self.genome, self.work, {}, 0.9, 100, 100, 0.5, 0.5, 0.1, 1)

        self.assertEqual(genewise.call_count, 2)
        self.assertIs(locus.winner, original)
        self.assertEqual(locus.status, "genewise_failed")
        self.assertIn("crashed twice", locus.genewise_error)
        self.assertTrue((self.work / "PF000001.genewise.txt.first-attempt.stderr").is_file())

    def test_groups_connected_models_at_half_of_shorter_cds(self):
        first = model("mp1", [(50, 90)])
        middle = model("mp2", [(70, 110)])
        last = model("mp3", [(90, 140)])
        below_threshold = model("mp4", [(121, 161)])
        opposite = model("mp5", [(50, 90)])
        opposite.strand = "-"

        loci = _group_loci([last, middle, below_threshold, opposite, first])

        self.assertEqual([[hit.id for hit in locus.models] for locus in loci], [
            ["mp1", "mp2", "mp3"], ["mp5"], ["mp4"],
        ])

    def test_merged_locus_runs_genewise_once_with_flanks_even_above_coverage_threshold(self):
        first = model("mp1", [(40, 100)], 95)
        second = model("mp2", [(70, 160)], 92)
        replacement = model("gw1", [(50, 145)], 100, "genewise")
        loci = _group_loci([first, second])

        def run_genewise(job, work):
            locus, anchor, focus, window, sequence = job
            self.assertEqual(window, (0, 260))
            self.assertEqual(len(sequence), 260)
            return locus, anchor, focus, window, "raw/wise.txt", replacement

        with (patch("pseudofinder.pipeline._run_genewise", side_effect=run_genewise) as wise,
              patch("pseudofinder.pipeline._coverage")):
            _refine(loci, self.genome, self.work, {}, 0.9, 100, 100, 0.5, 0.5, 0.1, 1)

        self.assertEqual(len(loci), 1)
        self.assertEqual(wise.call_count, 1)
        self.assertEqual(loci[0].genewise_trigger, "merged_miniprot_hits")
        self.assertEqual(loci[0].genewise_focus, [(40, 160)])
        self.assertIs(loci[0].winner, replacement)
