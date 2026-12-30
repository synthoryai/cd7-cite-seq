"""Run from the public inputs by default or verify the smaller intermediate-data release."""

import argparse
import json
import math
import os
import platform
import sys
from threading import Lock

from fetch import INDEX, ROOT, WORK, digest, fetch
from progress import Progress, terminal


def stages(quick):
    # Weights estimate work, not wall-clock time. Only completed work advances the bar.
    steps = [
        ("Preparing computing environment", "Computing environment prepared", 3),
        ("Checking release files", "Release integrity verified", 2),
    ]
    if not quick:
        steps.extend([
            ("Retrieving public datasets", "Public datasets ready", 57),
            ("Verifying dataset integrity", "Dataset integrity verified", 10),
            ("Reading sample metadata", "Sample metadata read", 3),
            ("Processing measurements", "Identities and measurements checked", 19),
        ])
    return steps + [
        ("Statistical analysis", "Statistical analysis complete", 3),
        ("Verifying published results", "Published results verified", 2),
        ("Generating figures and report", "Figures and report generated", 1),
    ]


def size(n):
    if n >= 10**9:
        return f"{n / 10**9:.2f} GB"
    if n >= 10**6:
        return f"{n / 10**6:.1f} MB"
    return f"{n:,} bytes"


class Transfers:
    """One entry per file or range, shared by the download workers."""

    def __init__(self, progress):
        self.progress = progress
        self.total = sum(row["bytes"] for row in INDEX.values() if "uri" in row or "source" in row)
        self.lock = Lock()
        self.sizes = {}
        self.cached = 0

    def record(self, key, position, cached):
        with self.lock:
            if cached:
                self.cached += position - self.sizes.get(key, 0)
            self.sizes[key] = position
            current = sum(self.sizes.values())
            self.progress.update(current / self.total, f"{size(current)} / {size(self.total)}")

    def ready(self):
        downloaded = sum(self.sizes.values()) - self.cached
        parts = []
        if downloaded:
            parts.append(f"{size(downloaded)} downloaded")
        if self.cached:
            parts.append(f"{size(self.cached)} cached")
        self.progress.advance(", ".join(parts))


def run(quick, progress):
    from analysis import summarize

    if not quick:
        from metadata import extract
        from model import fit
    WORK.mkdir(exist_ok=True)
    progress.advance()
    for name, expected in json.loads((ROOT / "checksums.json").read_text()).items():
        if digest(ROOT / name) != expected:
            raise ValueError("Source changed: " + name)
    saved = json.loads((ROOT / "coefficients.json").read_text())
    progress.advance()

    if quick:
        actual = saved
    else:
        transfers = Transfers(progress)
        fetch(transfers.record, transfers.ready)
        progress.advance()
        extract(WORK)
        progress.advance()
        cohorts = ("GSE314416", "Mule", "Stephenson")
        candidates = sum(saved[key]["candidates"] for key in cohorts)

        def measurements(n, cohort):
            progress.update(n / candidates, f"{n}/{candidates} donors ({cohort})")

        actual = fit(measurements)
        for key in cohorts:
            actual[key]["rows"].sort(key=lambda x: x["adjusted"])
        compare(actual, saved, "model")
        progress.advance(f"{candidates} donors screened")

    def statistics(n, total):
        progress.update(n / total, f"{n}/{total} eligible donors")

    results = summarize(actual, statistics)
    donors = results["joint"]["adjusted"]["n"] + results["Stephenson"]["adjusted"]["n"]
    progress.advance(f"{donors} eligible donors")
    return results, donors


def compare(actual, reference, path="results"):
    """Check the entire structure, returning the number of matched scalar fields."""
    if isinstance(reference, dict):
        assert actual.keys() == reference.keys(), path
        return sum(compare(actual[k], v, path + "." + k) for k, v in reference.items())
    if isinstance(reference, list):
        assert len(actual) == len(reference), path
        return sum(
            compare(a, b, path + f"[{i}]")
            for i, (a, b) in enumerate(zip(actual, reference, strict=True))
        )
    if isinstance(reference, float):
        if not math.isclose(actual, reference, rel_tol=2e-7, abs_tol=1e-7):
            raise ValueError(f"{path} changed: {actual} versus {reference}")
    else:
        assert actual == reference, path
    return 1


def reproduce(quick, progress):
    progress.start()
    if not __debug__:
        raise RuntimeError("Assertions must be enabled")
    results, donors = run(quick, progress)
    reference = json.loads((ROOT / "docs/evidence.json").read_text())
    matched = compare(results, reference)
    progress.advance(f"{matched} fields")
    from build_page import main as build_report

    build_report(WORK, results)
    progress.advance()
    actions = os.getenv("GITHUB_ACTIONS", "").lower() == "true"
    progress.summary([
        ("Verification level", "Intermediate-data reproduction" if quick else "Cell-level reproduction"),
        ("Data source", "Bundled donor coefficients" if quick else "NCBI GEO, Zenodo, COVID-19 Cell Atlas"),
        ("Samples", f"{donors} eligible donors"),
        ("Matched results", f"100% ({matched} published fields)"),
        ("Execution environment", "GitHub Actions" if actions else f"Local ({platform.system()})"),
        ("Report", "work/index.html"),
    ])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--quick", action="store_true",
        help="Use the checked intermediate data included with the release.",
    )
    parser.add_argument("--plain", action="store_true", help="Print a log instead of a live dashboard.")
    args = parser.parse_args()
    with terminal(sys.stdout) as live:
        progress = Progress(stages(args.quick), live and not args.plain)
        try:
            reproduce(args.quick, progress)
        except KeyboardInterrupt:
            progress.fail(interrupted=True)
            raise SystemExit(130) from None
        except (AssertionError, ValueError, OSError, RuntimeError, ImportError) as exc:
            progress.fail()
            raise SystemExit(str(exc) or type(exc).__name__) from None
        except Exception:
            progress.fail()
            raise


if __name__ == "__main__":
    main()
