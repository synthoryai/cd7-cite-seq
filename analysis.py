"""Donor-level inference and exploratory label checks. All intervals are two-sided."""

import json
import numpy as np
from scipy.stats import t
from fetch import WORK


def estimate(values, split=False):
    groups = [np.array(g) for g in (values if split else [values])]
    n = sum(map(len, groups))
    v = [len(x) * x.var(ddof=1) / n**2 for x in groups]
    df = sum(v) ** 2 / sum(a * a / (len(x) - 1) for a, x in zip(v, groups))
    x = np.concatenate(groups)
    mean = x.mean()
    half = t.ppf(0.975, df) * np.sqrt(sum(v))
    return dict(
        n=n,
        mean=mean,
        low=mean - half,
        high=mean + half,
        df=df,
        negative=int((x < 0).sum()),
        belowMargin=int((x < -0.30).sum()),
    )


def describe(rows):
    out = {k: estimate([x[k] for x in rows]) for k in ("adjusted", "depth")}
    out["cells"] = np.sum([r["cells"] for r in rows], axis=0).tolist()
    if "zeroADT0" in rows[0]:
        for k in (
            "zeroADT0",
            "zeroADT1",
            "positiveRNA0",
            "positiveRNA1",
            "atlasCD8_0",
            "atlasCD8_1",
            "atlasEffector",
        ):
            out[k] = np.mean([r[k] for r in rows])
    return out


def summarize(data, progress=None):
    studies = ["GSE314416", "Mule", "Stephenson"]
    records = [data[k]["rows"] for k in studies]
    assert [len(r) for r in records] == [17, 19, 21]
    assert [data[k]["candidates"] for k in studies] == [17, 25, 21]
    out = {}
    processed = 0
    for k, z in zip(studies, records):
        out[k] = dict(
            **describe(z),
            candidates=data[k]["candidates"],
            observations=data[k]["observations"],
        )
        processed += len(z)
        if progress:
            progress(processed, sum(map(len, records)))
    for subset in records[1:]:
        for group in sorted(set(r["group"] for r in subset)):
            out[group] = describe([r for r in subset if r["group"] == group])
    out["joint"] = {
        k: estimate([[r[k] for r in z] for z in records[:2]], True)
        for k in ("adjusted", "depth")
    }
    a = out["joint"]["adjusted"]
    b = out["Stephenson"]["adjusted"]
    assert (
        a["high"] < -0.30
        and a["negative"] >= 30
        and all(out[k]["adjusted"]["mean"] < 0 for k in studies[:2])
    )
    assert b["low"] < -0.30 < b["high"] and b["negative"] >= 18
    out["decision"] = dict(
        joint="supported", third="inconclusive", negative=a["negative"] + b["negative"]
    )
    out["emptyBaselineLibraries"] = data["empty_baseline_libraries"]
    third = records[2]
    for k in ("one", "CD8.EM", "CD8.TE"):
        out[k] = estimate([r[k] for r in third if k in r])
    paired = [r for r in third if {"CD8.EM", "CD8.TE"} <= r.keys()]
    out["matched"] = {k: estimate([r[k] for r in paired]) for k in ("CD8.EM", "CD8.TE")}
    out["matched"]["moreNegative"] = sum(r["CD8.TE"] < r["CD8.EM"] for r in paired)
    (WORK / "results.json").write_text(
        json.dumps(out, indent=2, allow_nan=False) + "\n"
    )
    return out


if __name__ == "__main__":
    summarize(json.loads((WORK / "coefficients.json").read_text()))
