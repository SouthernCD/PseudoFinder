"""Verify the common per-query output and GFF3 event hierarchy."""

import csv
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from urllib.parse import unquote

from pseudofinder import pipeline as pf
from pseudofinder._simple import AnnotationFeatures, write_query


class SimpleOutputTests(unittest.TestCase):
    def test_reverse_cds_and_split_stop_use_consistent_event_ids(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            genome = {"Chr1": "AAAACCGGTTTGGGCCCATAGC"}
            model = pf._Model("mp1", "miniprot", "Chr1", "-", [(1, 5), (15, 20)], "MXX", [
                pf._Event("frameshift", [(4, 4)]),
                pf._Event("premature_stop", [(4, 5), (15, 17)]),
            ], "", covered_residues=2)
            locus = pf._Locus("PF000001", [model], winner=model)
            write_query([locus], genome, out, "query;id=1", 3, {"coverage_threshold": 0.90},
                        AnnotationFeatures(None, genome))
            expected_cds = (genome["Chr1"][1:5] + genome["Chr1"][15:20]).translate(pf._COMPLEMENT)[::-1]
            self.assertEqual(list(pf._fasta(out / "pseudo_cds.fna")), [(locus.id, expected_cds)])
            self.assertEqual(list(pf._fasta(out / "pseudo_aa.faa")), [(locus.id, "MXX")])
            with (out / "loci.csv").open() as handle:
                row = next(csv.DictReader(handle))
            self.assertEqual(len(row), 14)
            self.assertEqual(row["premature_stop_count"], "1")
            self.assertEqual(row["annotation_status"], "no_gff")
            self.assertEqual(row["best_annotation_id"], "")
            with (out / "details/models.tsv").open() as handle:
                self.assertEqual(next(csv.DictReader(handle, delimiter="\t"))["cds_blocks"], "2-5,16-20")
            with (out / "details/disruptions.tsv").open() as handle:
                segments = list(csv.DictReader(handle, delimiter="\t"))
            self.assertEqual(len(segments), 3)
            self.assertEqual(len({r["event_id"] for r in segments}), 2)
            features = []
            for line in (out / "predictions.gff3").read_text().splitlines()[1:]:
                *cols, attrs = line.split("\t")
                self.assertEqual(len(cols), 8)
                features.append((cols, {key: unquote(value) for key, value in
                                        (item.split("=", 1) for item in attrs.split(";"))}))
            self.assertEqual(features[0][1]["query_id"], "query;id=1")
            self.assertEqual(set(features[0][1]), {
                "ID", "Name", "query_id", "classification", "query_coverage", "frameshift_count",
                "premature_stop_count",
            })
            frameshift, = [(cols, fields) for cols, fields in features if fields.get("interbase") == "true"]
            self.assertEqual(frameshift[0][3:5], ["4", "4"])
            stops = [fields for _, fields in features if fields.get("event_type") == "premature_stop"]
            self.assertEqual(len({fields["event_id"] for fields in stops}), 1)
            self.assertEqual({fields["Parent"] for fields in stops}, {"PF000001.part1", "PF000001.part2"})

    def test_no_hits_still_creates_four_files(self):
        with TemporaryDirectory() as tmp:
            out = Path(tmp)
            write_query([], {}, out, "empty", 3, {"coverage_threshold": 0.90}, AnnotationFeatures(None, {}))
            self.assertEqual(len((out / "loci.csv").read_text().splitlines()), 1)
            self.assertEqual((out / "predictions.gff3").read_text(), "##gff-version 3\n")
            self.assertEqual((out / "pseudo_cds.fna").read_text(), "")
            self.assertEqual((out / "pseudo_aa.faa").read_text(), "")
            for filename in ("annotation_overlaps.tsv", "models.tsv", "disruptions.tsv"):
                self.assertEqual(len((out / "details" / filename).read_text().splitlines()), 1)
