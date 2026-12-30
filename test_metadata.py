"""Check the GEO joins before fitting. No remote data or external runtime needed."""

from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import pandas as pd

from metadata import extract, read_table


class MetadataTests(unittest.TestCase):
    def setUp(self):
        self.table = pd.DataFrame(
            {"orig.ident": ["libB", "libA"], "sample": ["s2", "s1"],
             "timepoint": ["baseline", "followup"]},
            index=["barcode2", "barcode1"],
        )

    def test_barcodes_are_required(self):
        for index in (["same", "same"], [None, "abc"], range(2)):
            table = self.table.set_axis(index)
            with self.subTest(index=index), patch("metadata.pyreadr.read_r", return_value={None: table}):
                with self.assertRaisesRegex(ValueError, "barcode"):
                    read_table(Path("data.rds"))

    def test_missing_values_or_columns(self):
        blank = self.table.copy()
        blank.loc["barcode2", "sample"] = None
        for table in (blank, self.table.drop(columns=["timepoint"])):
            with patch("metadata.pyreadr.read_r", return_value={None: table}):
                with self.assertRaisesRegex(ValueError, "metadata"):
                    read_table(Path("data.rds"))

    def test_keep_visit_and_library_order(self):
        baseline = pd.DataFrame({"orig.ident": [f"lib{i}" for i in reversed(range(28))]})
        rest = pd.DataFrame(
            {"orig.ident": "libB", "sample": "s2", "timepoint": "baseline"},
            index=[f"extra{i}" for i in range(85044)],
        )
        followup = pd.concat([self.table, rest])
        with tempfile.TemporaryDirectory() as temp:
            folder = Path(temp)
            with patch("metadata.read_table", side_effect=[baseline, followup]):
                extract(folder)
            libraries = (folder / "baseline-libraries.txt").read_text().splitlines()
            self.assertEqual(libraries, list(baseline["orig.ident"]))
            with (folder / "GSE314416-followup-barcodes.tsv").open() as fh:
                self.assertEqual(next(fh), "barcode\tlibrary\tsample\tvisit\n")
                self.assertEqual(next(fh), "barcode2\tlibB\ts2\tbaseline\n")
                self.assertEqual(next(fh), "barcode1\tlibA\ts1\tfollowup\n")
