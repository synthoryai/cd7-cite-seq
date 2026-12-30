"""Console and integration checks, all offline."""

import hashlib
import io
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

import reproduce
import sanger
from fetch import retrieve
from progress import Progress
from sanger import copy_download


class TestProgress(unittest.TestCase):
    def test_live_percentage_bar_and_elapsed_time(self):
        out = io.StringIO()
        with patch("progress.time.monotonic", return_value=0) as now:
            display = Progress([("Working", "Finished", 1)], True, out)
            display.start()
            now.return_value = 64
            display.update(0.64, "32/50 donors")
            text = out.getvalue()
            self.assertIn("Reproduction in progress — 64%", text)
            self.assertIn("🟩" * 6 + "⬜" * 4, text)
            self.assertIn("Elapsed: 0.00 seconds", text)
            self.assertIn("Elapsed: 64 seconds", text)
            self.assertNotIn("Time remaining", text)
            self.assertIn("⏳ Working — 32/50 donors", text)
            display.update(1, "50/50 donors")
            self.assertLess(display.percent, 100)
            display.fail()
            self.assertIn("✗ Working", out.getvalue())
            self.assertNotIn("100%", out.getvalue())

    def test_elapsed_time_at_completion(self):
        out = io.StringIO()
        with patch("progress.time.monotonic", side_effect=[10, 10, 81]):
            display = Progress([("Working", "Finished", 1)], True, out)
            display.start()
            display.advance()
        self.assertIn("Elapsed: 71 seconds", out.getvalue())
        self.assertNotIn("Time remaining", out.getvalue())

    def test_download_retry_and_cache(self):
        out = io.StringIO()
        display = Progress([("Loading", "Ready", 1)], False, out)
        transfers = reproduce.Transfers(display)
        transfers.record("cached", 100, True)
        for payload in (b"x" * 10, b"x" * 40):
            copy_download(io.BytesIO(payload), io.BytesIO(), transfers.record, 0)
        transfers.ready()
        self.assertIn("40 bytes downloaded, 100 bytes cached", out.getvalue())
        self.assertNotIn("\x1b", out.getvalue())

    def test_partial_ranges_and_cached_rerun(self):
        payload = b"abcde"
        (self.work / "sanger-0000000000.part").write_bytes(payload[:3])
        response = io.BytesIO(payload[3:])
        response.status = 206
        response.headers = {"ETag": sanger.ETAG, "Content-Range": "bytes 3-4/5"}
        received = []
        with (
            patch("sanger.OUT", self.work),
            patch("sanger.SCRATCH", self.work),
            patch("sanger.PART", 3),
            patch("sanger.SIZE", len(payload)),
            patch("sanger.ATLAS_MD5", hashlib.md5(payload).hexdigest()),
            patch("sanger.urlopen", return_value=response) as request,
        ):
            asset = sanger.assemble(lambda *args: received.append(args))
            self.assertCountEqual(received, [(0, 3, True), (3, 2, False)])
            self.assertEqual(asset.read_bytes(), payload)
            sanger.verify_asset(asset, quiet=True)
            self.assertTrue((self.work / "source-receipt.json").is_file())
            sanger.assemble(lambda *args: received.append(args))
            self.assertEqual(received[-1], (asset.name, len(payload), True))
            request.assert_called_once()
            asset.write_bytes(b"abcdf")
            with self.assertRaisesRegex(ValueError, "checksum"):
                sanger.verify_asset(asset, quiet=True)

    def test_checked_download_and_cache(self):
        target = self.work / "example"
        row = {"uri": "https://example.invalid/test", "bytes": 3,
               "sha256": hashlib.sha256(b"abc").hexdigest()}
        received = []
        with patch("fetch.urlopen", return_value=io.BytesIO(b"abc")) as request:
            for _ in range(2):
                retrieve((target, row), lambda *args: received.append(args))
            request.assert_called_once()
        self.assertEqual(received, [("example", 3, False), ("example", 3, True)])
        target.write_bytes(b"abd")
        with self.assertRaisesRegex(ValueError, "Unexpected data"):
            retrieve((target, row))

    def setUp(self):
        directory = TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        self.work = Path(directory.name)
        self.enterContext(patch("analysis.WORK", self.work))
        self.enterContext(patch("reproduce.WORK", self.work))
        self.out = io.StringIO()
        self.enterContext(patch("sys.stdout", self.out))
        self.enterContext(patch("sys.argv", ["reproduce.py", "--quick"]))
        self.enterContext(patch.dict(os.environ, GITHUB_ACTIONS="false"))

    def test_quick_offline(self):
        with patch("reproduce.fetch") as download:
            reproduce.main()
            download.assert_not_called()
        text = self.out.getvalue()
        self.assertIn("Computationally reproduced", text)
        self.assertIn("Intermediate-data reproduction", text)
        self.assertIn("57 eligible donors", text)
        self.assertIn("100% (193 published fields)", text)
        self.assertIn("Local (", text)
        self.assertNotIn("downloaded", text)
        self.assertNotIn("\x1b", text)
        html = (self.work / "index.html").read_text(encoding="utf8")
        self.assertIn('href="results.json"', html)
        self.assertIn('href="estimates.csv"', html)
        self.assertTrue((self.work / "results.json").is_file())
        self.assertTrue((self.work / "estimates.csv").is_file())

    def test_full_display_with_standins_for_external_work(self):
        def fetch(record, ready):
            record("first", 80, True)
            record("second", 20, False)
            ready()

        def fit(report):
            data = json.loads((reproduce.ROOT / "coefficients.json").read_text())
            report(42, "Stephenson")
            return data

        with (
            patch("sys.argv", ["reproduce.py"]),
            patch.dict(os.environ, GITHUB_ACTIONS="true"),
            patch("reproduce.fetch", fetch),
            patch("metadata.extract") as read_metadata,
            patch("model.fit", fit),
        ):
            reproduce.main()
            read_metadata.assert_called_once_with(self.work)
        text = self.out.getvalue()
        self.assertIn("20 bytes downloaded, 80 bytes cached", text)
        self.assertIn("42/63 donors", text)
        self.assertIn("63 donors screened", text)
        self.assertIn("Cell-level reproduction", text)
        self.assertIn("Execution environment — GitHub Actions", text)

    def test_mismatch_and_report_failure(self):
        for target in ("reproduce.compare", "build_page.main"):
            self.out.seek(0)
            self.out.truncate()
            with patch(target, side_effect=ValueError("deliberate failure")):
                with self.assertRaisesRegex(SystemExit, "deliberate failure"):
                    reproduce.main()
            text = self.out.getvalue()
            self.assertIn("Reproduction failed", text)
            self.assertNotIn("Computationally reproduced", text)
            self.assertNotIn("100%", text)

    def test_interrupted(self):
        with patch("reproduce.digest", side_effect=KeyboardInterrupt):
            with self.assertRaises(SystemExit) as stopped:
                reproduce.main()
        self.assertEqual(stopped.exception.code, 130)
        self.assertIn("Reproduction interrupted", self.out.getvalue())
        self.assertNotIn("Computationally reproduced", self.out.getvalue())
