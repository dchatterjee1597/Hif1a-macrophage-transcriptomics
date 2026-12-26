"""Verify the December thesis against retained model outputs and the final rendering."""

import csv
import hashlib
import gzip
import io
import json
import math
import re
from pathlib import Path
from docx import Document
from PIL import Image
from pypdf import PdfReader
from thesis_run import ROOT, rows

if not __debug__:
    raise RuntimeError("Run without -O so verification assertions execute")
hosted = json.loads((ROOT / "expected/hosted-sha256.json").read_text())
def check_table(actual, reference):
    data = actual.read_bytes()
    raw = reference.read_bytes()
    if reference.suffix == ".gz":
        raw = gzip.decompress(raw)
    key = reference.relative_to(ROOT).as_posix()
    assert data == raw or hashlib.sha256(data).hexdigest() == hosted.get(key), key

src = ROOT / "work/full/manuscript"
out = ROOT / "work/full/thesis"
t = src / "assets/tables"
pf = ROOT / "expected"
core = ROOT / "work/full"
fit = core / "profiles/modern_factorial/tables"
doc = Document(out / "Hif1a-revised-thesis.docx")
pdf = PdfReader(out / "Hif1a-revised-thesis.pdf")
pages = [" ".join(p.extract_text().split()) for p in pdf.pages]
text = "\n".join(pages)
source = (src / "thesis.qmd").read_text(encoding="utf8")
assert not any(
    s in text for s in ("Error!", "??", "@fig-", "@tbl-", "{{<", "C:\\", "\ufffd")
)
assert len(pdf.pages)>0
assert all(re.search(r"\b" + str(n) + r"\b", p[:5]) for n, p in enumerate(pages, 1))
refs = json.loads((src / "references.json").read_text(encoding="utf8"))
links = set()
targets = {p.indirect_reference.idnum for p in pdf.pages}
for p in pdf.pages:
    for obj in p.get("/Annots", []):
        a = obj.get_object()
        if "/Dest" in a:
            assert a["/Dest"][0].indirect_reference.idnum in targets
        if "/URI" in a.get("/A", {}):
            links.add(a["/A"]["/URI"].lower())
for ref in refs:
    assert "@" + ref["id"] in source
    assert (
        "https://doi.org/" + ref["DOI"] if ref.get("DOI") else ref["URL"]
    ).lower() in links
names = re.findall(r"^!\[.*?\]\(([^)]+)\)", source, re.M)
assert len(names) == len(doc.inline_shapes)-1 == 27
for i, (name, shape) in enumerate(zip(names, list(doc.inline_shapes)[1:]), 1):
    assert shape._inline.docPr.get("descr")
    blob = doc.part.related_parts[
        shape._inline.graphic.graphicData.pic.blipFill.blip.embed
    ].blob
    assert (
        Image.open(io.BytesIO(blob)).convert("RGB").tobytes()
        == Image.open(src / name).convert("RGB").tobytes()
    )
    label="1 2 3a 3b 4a 4b 5 6 7a 7b 8 9 10 11 12 13 14a 14b 14c 15a 15b 15c 16a 16b 16c 17 18".split()[i-1]
    (idx,) = [j for j, p in enumerate(pages) if re.search(rf"Figure {label}\s*:", p)]
    assert b" Do" in pdf.pages[idx].get_contents().get_data(), i
assert sum(p.get_contents().get_data().count(b" Do") for p in pdf.pages) == 28
tables = []
for i, (tbl, path) in enumerate(
    zip(doc.tables, re.findall(r"include (\S+) >", source), strict=True), 1
):
    actual = [[c.text for c in row.cells] for row in tbl.rows]
    expected = [
        [x.strip().replace("∥", "|") for x in line.replace("\\|", "∥").split("|")[1:-1]]
        for line in (src / path).read_text(encoding="utf8").splitlines()
        if line.startswith("|")
    ]
    assert actual == expected[:1] + expected[2:], path
    (page,) = [p for p in pages if re.search(rf"Table {i}\s*:", p)]
    for row in actual:
        for cell in row:
            assert "".join(cell.split()) in "".join(page.split()), (i, cell)
    tables.append(actual[1:])
assert len(tables) == 7
assert {tuple(r[1:]) for r in tables[0]} == {
    (x["sample_alias"], x["run_accession"], x["sample_accession"])
    for x in rows(ROOT / "metadata/source/ena_selected_runs.tsv")
}
align = rows(ROOT / "metadata/thesis-audit/alignment_table_comparison.tsv")
for r in tables[1]:
    label = "Hif1a " + r[0].replace("control", "unstim").replace("LPS", "stim")
    assert [float(v.replace(",", "")) for v in r[1:]] == [
        float(x["log_value"]) for x in align if x["sample"] == label
    ]
qc = rows(t / "sample_qc.tsv")
assert len(qc) == 12 and sum(x["Per base sequence content"] == "FAIL" for x in qc) == 11
assert all(
    x["Sequence Duplication Levels"] == "FAIL"
    and x["Per base sequence quality"] == "PASS"
    for x in qc
)
models = {}
contrasts = ["genotype_control", "genotype_LPS", "LPS_WT", "LPS_KO", "interaction"]
for i, r in enumerate(tables[2]):
    c = contrasts[i // 2]
    file = c + "__" + ("effect_threshold" if i % 2 else "ordinary") + ".csv"
    check_table(fit / file, pf / "model" / (file + ".gz"))
    m = rows(fit / file)
    if i % 2 == 0:
        models[c] = {x["gene"]: x for x in m}
    eligible = [x for x in m if x["padj"] != "NA"]
    sig = [x for x in eligible if float(x["padj"]) < 0.05]
    assert len(m) == 16142 and sum(x["pvalue"] != "NA" for x in m) == 16138
    assert list(map(int, r[2:])) == [
        len(eligible),
        len(sig),
        sum(float(x["log2FoldChange"]) < 0 for x in sig),
        sum(float(x["log2FoldChange"]) > 0 for x in sig),
    ]
assert all(
    x in text
    for x in [
        "6,544",
        "3,926",
        "13,947",
        "2,191",
        "94.13%",
        "4.91%",
        "0.341",
        "0.721",
        "0.969",
    ]
)
h = rows(pf / "hallmark_all_contrasts.csv")
assert len(h) == 245
for r in tables[3]:
    (x,) = [
        x
        for x in h
        if x["contrast"] == ("interaction" if r[0] == "Interaction" else "genotype_LPS")
        and x["pathway"][9:].replace("_", " ").lower() == r[1]
    ]
    assert round(float(x["NES"]), 3) == float(r[2]) and math.isclose(
        float(x["padj"]), float(r[3].strip("*")), rel_tol=0.005
    )
    assert (x["pvalue_at_eps_floor"] == "TRUE") == ("*" in r[3]) and len(
        x["leadingEdge"].split("/")
    ) == int(r[4])
    assert float(x["padj_across_contrasts"]) < 0.05
for r in tables[4]:
    for i, c in [(1, "genotype_LPS"), (3, "interaction")]:
        x = models[c][r[0]]
        assert round(float(x["log2FoldChange"]), 3) == float(r[i]) and math.isclose(
            float(x["padj"]), float(r[i + 1].strip("*")), rel_tol=0.005
        )
assert {tuple(r[1:]) for r in tables[5]} == {
    tuple(list(x.values())[1:]) for x in rows(ROOT / "history/controlled_GO.tsv")
}
for gene, vals in [
    ("Il1b", [8.26, 8.42, 0.16]),
    ("Cxcl5", [6.83, 3.96, -2.87]),
    ("Ccrl2", [1.53, 1.52, -0.01]),
]:
    assert [
        round(float(models[c][gene]["log2FoldChange"]), 2) for c in contrasts[2:]
    ] == vals
go = rows(t / "GO_lower_LPS_complete.tsv")
assert len(go) == 5517 and sum(float(x["padj"]) < 0.05 for x in go) == 437
assert go[:10] == rows(t / "GO_display.tsv")
assert go[0]["Count"] == "135" and go[0]["Description"] == "angiogenesis"
ledger = rows(t / "pathway_driver_complete.tsv")
assert len(ledger) == 814
focus = {x["pathway"] for x in ledger}
assert {(x["contrast"], x["pathway"], x["gene"]) for x in ledger} == {
    (x["contrast"], x["pathway"], g)
    for x in h
    if x["pathway"] in focus
    for g in x["leadingEdge"].split("/")
}
for x in ledger:
    y = models[x["contrast"]][x["gene"]]
    for k in (
        "log2FoldChange",
        "lfcSE",
        "stat",
        "pvalue",
        "padj",
        "log2FoldChange_shrunken",
        "lfcSE_posterior",
    ):
        assert x[k] == y[k] or math.isclose(float(x[k]), float(y[k]), rel_tol=1e-11)
    for k, sign in [("Wald_lower_95", -1), ("Wald_upper_95", 1)]:
        assert math.isclose(
            float(x[k]),
            float(y["log2FoldChange"]) + sign * 1.96 * float(y["lfcSE"]),
            abs_tol=1e-11,
        )
norm = {x[""]: x for x in rows(fit / "normalized_counts.csv")}
matrix = rows(t / "all_driver_normalised_counts.tsv")
assert len(matrix) == 278 and {x["gene"] for x in matrix} == {x["gene"] for x in ledger}
for x in matrix:
    for y in rows(ROOT / "metadata/samples.tsv"):
        assert math.isclose(
            float(x[y["sample_id"]]),
            float(norm[x["gene"]][y["saved_column"]]),
            rel_tol=1e-11,
        )
ranks = rows(t / "driver_ranks.tsv")
assert len({(x["gene"], x["contrast"]) for x in ranks}) == 1390
for c in contrasts:
    ranked = sorted(
        [x for x in models[c].values() if x["pvalue"] != "NA"],
        key=lambda x: (-float(x["stat"]), x["gene"]),
    )
    for x in ranks:
        if x["contrast"] == c:
            y = ranked[int(x["rank"]) - 1]
            assert y["gene"] == x["gene"] and float(x["signed_Wald"]) == float(
                y["stat"]
            )
for file in [
    "heatmap_values",
    "PCA_label_layout",
    "PCA_variance",
    "driver_effects",
    "driver_sample_expression",
    "pathway_driver_selection",
    "pathway_membership_complete",
    "pathway_overlap",
    "hallmark_focus",
    "original_gene_evidence",
]:
    check_table(t / (file + ".tsv"), ROOT / "manuscript/assets/tables" / (file + ".tsv"))
assert len(rows(src / "corrections.tsv")) == 78
print(
    "PASS",
    len(pages),
    "pages, cover and 27 scientific graphics,",
    sum(len(r) for tbl in tables for r in tbl)
    + sum(len(tbl.columns) for tbl in doc.tables),
    "cells,",
    len(refs),
    "references, 814 driver records, 3336 counts, 1390 ranks.",
)
