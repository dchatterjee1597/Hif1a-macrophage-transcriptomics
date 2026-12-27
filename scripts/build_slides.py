"""Build the standalone Pages document from verified display tables and fitted contrasts."""

import csv, gzip, json
from pathlib import Path

root = Path(__file__).resolve().parents[1]
tables = root / "manuscript/assets/tables"
expected = root / "expected"
out = root / "work/slides"
out.mkdir(parents=True, exist_ok=True)


def read(p):
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rt", encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t" if p.suffix == ".tsv" else ","))


def model(name, test):
    return {r["gene"]: r for r in read(expected / f"model/{name}__{test}.csv.gz")}


contrasts = ["genotype_control", "genotype_LPS", "LPS_WT", "LPS_KO", "interaction"]
M = [model(n, "ordinary") for n in contrasts]
genes = sorted(M[0])
assert len(genes) == 16142 and all(set(m) == set(genes) for m in M)


def lfc(i, g):
    return float(M[i][g]["log2FoldChange"])


def adj(v):
    return None if v == "NA" else float(v)


def short(v):
    return round(v, 5)


D = {
    n: read(tables / f"{n}.tsv")
    for n in [
        "PCA_label_layout",
        "driver_sample_expression",
        "driver_effects",
        "hallmark_focus",
        "alignment_summary",
        "GO_display",
        "heatmap_values",
    ]
}
D["results"] = []
for i, n in enumerate(contrasts):
    series = []
    for test in ("ordinary", "effect_threshold"):
        m = M[i] if test == "ordinary" else model(n, test)
        vals = sorted(float(r["padj"]) for r in m.values() if r["padj"] != "NA")
        series.append([sum(x < k / 1000 for x in vals) for k in range(1, 51)])
        summary = next(
            r
            for r in read(expected / "model_summary.tsv")
            if r["contrast"] == n and r["hypothesis"] == test
        )
        assert series[-1][-1] == int(summary["significant"])
    D["results"].append(series)

D["scatter"] = [
    [g, short(lfc(2, g)), short(lfc(3, g)), adj(M[4][g]["padj"])] for g in genes
]
D["examples"] = {
    g: [*[lfc(i, g) for i in range(5)], adj(M[4][g]["padj"])]
    for g in [
        "Cxcl5",
        "Ccrl2",
        "Il1b",
        "Pdk1",
        "Ldha",
        "Pgk1",
        "Tpi1",
        "Hif1a",
        "Cxcl1",
        "Cxcl2",
        "Cxcl3",
        "Eno1",
        "Slc16a3",
    ]
}
D["curves"] = {}
sets = {
    x[0]: set(x[2:])
    for x in (
        line.split("\t")
        for line in next((root / "resources/gene-sets").glob("*.gmt"))
        .read_text()
        .splitlines()
    )
}
for c in ("interaction", "genotype_LPS"):
    rank = read(expected / f"{c}_hallmark_ranks.tsv")
    for r in D["hallmark_focus"]:
        if r["contrast"] != c:
            continue
        members = sets[r["pathway"]]
        hits = {
            i: abs(float(x["signed_Wald_stat"]))
            for i, x in enumerate(rank)
            if x["gene"] in members
        }
        total = sum(hits.values())
        score = 0
        points = [[0, 0]]
        for i in range(len(rank)):
            if i in hits:
                points.append([i, short(score)])
                score += hits[i] / total
                points.append([i + 1, short(score)])
            else:
                score -= 1 / (len(rank) - len(hits))
        points.append([len(rank), 0])
        assert (
            abs(score) < 1e-8
            and abs(min(p[1] for p in points) - float(r["ES"])) < 0.001
        )
        D["curves"][c + r["pathway"]] = points
# Embed the same source panels in both offline versions.
import base64
D["panels"] = {name:base64.b64encode((root/"scripts/slides/figures"/(name+".png")).read_bytes()).decode("ascii")
               for name in ["dispersion","scree","set_hypoxia","set_glycolysis","set_inflammatory_response","volcano_set_hypoxia","volcano_set_glycolysis","volcano_set_inflammatory_response"]}
template = Path(__file__).with_name("slides")
html = (
    (template / "page.html")
    .read_text(encoding="utf8")
    .replace("/*STYLE*/", (template / "deck.css").read_text(encoding="utf8"))
    .replace(
        "/*DATA*/",
        json.dumps(D, separators=(",", ":"), allow_nan=False).replace("<", r"\u003c"),
    )
    .replace("/*CODE*/", (template / "deck.js").read_text(encoding="utf8"))
)
(out / "index.html").write_text(html, encoding="utf8", newline="\n")
print("Verified 10 discovery series and 6 enrichment curves. Wrote", out / "index.html")
