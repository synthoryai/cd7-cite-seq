"""Render the public results, including the data behind both chart views."""

import csv, json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DOC = ROOT / "docs"
data = json.loads((DOC / "evidence.json").read_text())


def fmt(x, n=3):
    return f"{x:+.{n}f}".replace("-", "−")


def panel(key, caption, ticks, ref, rows, precision=3):
    left, right = ticks[0], ticks[-1]
    pct = lambda x: 100 * (x - left) / (right - left)
    labels = "".join(f"<span>{str(t).replace('-', '−')}</span>" for t in ticks)
    html = f'<div class="panel" id="{key}" style="--ref:{pct(ref):.4f}%"><p class="note">{caption}</p><div class="scale"><div>Comparison</div><div class="ticks">{labels}</div><div>Mean and confidence interval</div></div>'
    for title, n, values, color in rows:
        m, l, h = values
        assert left <= l <= m <= h <= right
        a, b, c = (fmt(x, precision) for x in values)
        html += f'<div class="cohort"><div class="series"><strong>{title}</strong><span>{n}</span></div><div class="tracks" aria-hidden="true"><div class="line {color}"><i style="left:{pct(l):.5f}%;width:{pct(h) - pct(l):.5f}%"></i><b style="left:{pct(m):.5f}%"></b></div></div><div class="num {color}"><strong>{a}</strong><span>({b} to {c})</span></div></div>'
    return html + "</div>"


def table(head, rows):
    lines = [
        "<table><thead><tr>"
        + "".join('<th scope="col">' + h + "</th>" for h in head)
        + "</tr></thead><tbody>"
    ]
    for row in rows:
        lines.append(
            '<tr><th scope="row">'
            + str(row[0])
            + "</th>"
            + "".join(
                f'<td data-label="{label}">{v}</td>'
                for label, v in zip(head[1:], row[1:], strict=True)
            )
            + "</tr>"
        )
    return "".join(lines) + "</tbody></table>"


def main(output=DOC, evidence=data):
    fragments, rows = results(evidence)
    doc = (ROOT / "article.html").read_text(encoding="utf8")
    for key, value in fragments.items():
        doc = doc.replace("@@" + key + "@@", value)
    assert "@@" not in doc
    if output != DOC:
        doc = doc.replace('href="evidence.json"', 'href="results.json"')
    (output / "index.html").write_bytes(doc.encode())
    with (output / "estimates.csv").open("w", encoding="utf8", newline="") as h:
        w = csv.writer(h, lineterminator="\n")
        w.writerows(rows)


def results(data=data):
    labels = {
        "GSE314416": "GSE314416",
        "Mule": "Mulè",
        "joint": "Joint estimate",
        "Stephenson": "Stephenson",
        "Cambridge": "Cambridge",
        "Ncl": "Newcastle",
        "one": "One RNA count",
        "CD8.EM": "Effector memory",
        "CD8.TE": "Terminal effector",
        "H1N1": "H1N1",
        "H5N1": "H5N1",
    }

    def line(key):
        d = data[key].get("adjusted", data[key])
        return (
            labels[key],
            f"{d['negative']}/{d['n']} negative",
            [d[k] for k in ("mean", "low", "high")],
            "secondary" if key in ("joint", "one", "CD8.EM", "CD8.TE") else "primary",
        )

    charts = panel(
        "cohorts",
        "Experienced-like minus early-like, log₂(1 + antibody count). Dashed line at −0.30. The joint estimate combines the first two rows.",
        [-1.2, -0.9, -0.6, -0.3, 0],
        -0.3,
        [line(k) for k in list(labels)[:4]],
    )
    charts += panel(
        "checksView",
        "Stephenson only. Experienced-like minus early-like staining, log₂(1 + antibody count). The dashed line marks −0.30. Site, one-count and atlas subsets are exploratory with overlapping donors and pointwise 95% intervals.",
        [-1.2, -0.9, -0.6, -0.3, 0],
        -0.3,
        [line(k) for k in list(labels)[3:9]],
    )
    csvrows = [
        [
            "comparison",
            "model",
            "donors",
            "negative",
            "below_minus_0.30",
            "mean_log2",
            "lower95",
            "upper95",
            "df",
        ]
    ]
    for key, title in labels.items():
        for mode in ("adjusted", "depth"):
            if mode == "depth" and mode not in data[key]:
                continue
            x = data[key].get(mode, data[key])
            csvrows.append(
                [
                    title,
                    mode if key != "one" else "depth in one-count bin",
                    *[
                        x[k]
                        for k in (
                            "n",
                            "negative",
                            "belowMargin",
                            "mean",
                            "low",
                            "high",
                            "df",
                        )
                    ],
                ]
            )
    rows = []
    for k in ["GSE314416", "Mule", "Stephenson"]:
        x = data[k]
        rows.append(
            [
                labels[k],
                f"{x['adjusted']['n']}/{x['candidates']}",
                *[f"{n:,}" for n in x["cells"]],
                fmt(x["depth"]["mean"]),
                fmt(x["adjusted"]["mean"]),
            ]
        )
    return dict(
        CHART=charts,
        COUNTS=table(
            [
                "Cohort",
                "Eligible donors",
                "Early-like cells",
                "Experienced-like cells",
                "Depth only",
                "With RNA bins",
            ],
            rows,
        ),
    ), csvrows


if __name__ == "__main__":
    main()
