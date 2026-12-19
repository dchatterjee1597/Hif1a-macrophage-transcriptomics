"""Build the December edition without touching the October documents."""

from pathlib import Path
import re, subprocess, sys
from docx import Document
from docx.shared import Pt, RGBColor, Inches
import build_thesis as styles
from thesis_run import ROOT, rows, write_rows

source = ROOT / "work" / sys.argv[1] / "manuscript"
tables = source / "assets/tables"
figures = source / "assets/figures"
output = ROOT / "work" / sys.argv[1] / "thesis"
name = "Hif1a-revised-thesis.docx"


def prepare():
    # Reuse the historical table definitions, without the legacy PDF audit.
    styles.T, styles.F = tables, figures
    styles.prepare_displays()
    qc = {}
    for x in rows(ROOT / "metadata/thesis-audit/fastqc_module_statuses.tsv"):
        key = x["sample_id"]
        entry = qc.setdefault(key, {"sample_id": key})
        assert x["module"] not in entry
        entry[x["module"]] = x["status"]
    assert len(qc) == 12 and all(len(x) == 11 for x in qc.values())
    write_rows(tables / "sample_qc.tsv", list(qc.values()))
    labels = dict(
        genotype_control="KO vs WT, control",
        genotype_LPS="KO vs WT, LPS",
        LPS_WT="LPS in WT",
        LPS_KO="LPS in KO",
        interaction="Interaction",
    )
    styles.mdtable(
        "DE_summary",
        "Discoveries at BH adjusted P < 0.05. Eligible counts exclude missing adjusted P values. Lower and higher indicate negative and positive estimates. LFC denotes log2 fold change.",
        ["Contrast", "Test", "Eligible", "Total", "Lower", "Higher"],
        [
            [
                labels[x["contrast"]],
                "Zero effect" if x["hypothesis"] == "ordinary" else "|LFC| > 1",
                x["BH_eligible"],
                x["significant"],
                x["lower"],
                x["higher"],
            ]
            for x in rows(tables / "model_summary.tsv")
            if x["hypothesis"] in ("ordinary", "effect_threshold")
        ],
        "de",
    )
    for file, changes in {
        "original_genes": {
            "LPS LFC": "KO vs WT under LPS, LFC",
            "LPS BH P": "KO vs WT under LPS, BH P",
        },
        "hallmark": {
            "genotype LPS": "KO vs WT, LPS",
            "interaction": "Interaction",
            "An asterisk denotes an enrichment estimate at the declared P floor; BH P itself is preserved.": "An asterisk marks raw P at the estimation floor of 1e-10. The column shows BH-adjusted values.",
        },
        "provenance": {
            "Accepted saved-count analysis": "Retained count reanalysis",
            "245 accepted tests": "245 tests",
            "Frozen input verification and clean document build": "Versioned tables and figures",
        },
    }.items():
        p = tables / (file + ".qmd")
        s = p.read_text(encoding="utf8")
        for a, b in changes.items():
            s = s.replace(a, b)
        p.write_text(s, encoding="utf8", newline="\n")


def finish(path):
    doc = Document(path)
    black = RGBColor.from_string("000000")
    for p in doc.paragraphs:
        if p.style.name in ("Title", "Subtitle", "Author", "Date"):
            p.alignment = 1
            p.paragraph_format.space_before = Pt(
                dict(Title=130, Subtitle=20, Author=64, Date=5)[p.style.name]
            )
            for r in p.runs:
                r.font.color.rgb = black
                r.font.size = Pt(
                    dict(Title=25, Subtitle=15, Author=15, Date=12)[p.style.name]
                )
            if p.style.name == "Date":
                a = doc.add_paragraph(
                    "© 2026 Debaditya Chatterjee. All rights reserved.", style="Normal"
                )
                p._p.addnext(a._p)
                a.alignment = 1
                a.paragraph_format.space_before = Pt(45)
                a.runs[0].font.size = Pt(10)
                a.runs[0].font.color.rgb = black
                p.paragraph_format.space_before = Pt(18)
        if p.style.name.startswith("Heading"):
            for r in p.runs:
                r.font.color.rgb = black
        if (
            "Genes contributing to pathway enrichment" in p.text
            or p.text.startswith(("3. Results", "4. Discussion", "References"))
            or p.text == "Results"
        ):
            p.paragraph_format.page_break_before = True
        if p.style.name == "Table Caption" or p.text.startswith("Table "):
            p.paragraph_format.keep_with_next = True
        if "Caption" in p.style.name:
            p.paragraph_format.keep_together = True
    for table, widths in zip(
        doc.tables,
        [
            [1.2, 1.6, 1.6, 1.8],
            [1.7, 1.6, 1.6, 1.3],
            [1.58, 1.16, 0.95, 0.84, 0.83, 0.84],
            [1.4, 1.52, 0.8, 1.15, 1.33],
            [0.78, 1.38, 1.4, 1.28, 1.36],
            [1.92, 1, 1.1, 1.12, 1.06],
            [1.3, 2.65, 2.25],
        ],
        strict=True,
    ):
        for col, w in zip(table.columns, widths):
            col.width = Inches(w)
        for i, row in enumerate(table.rows):
            for j, (cell, w) in enumerate(zip(row.cells, widths)):
                cell.width = Inches(w)
                for p in cell.paragraphs:
                    p.paragraph_format.keep_with_next = i < len(table.rows) - 1
                    if (
                        j
                        and len(widths) != 3
                        and (j > 1 or widths[0] in (1.7, 0.78, 1.92))
                    ):
                        p.alignment = 2
                    for r in p.runs:
                        if not i:
                            r.bold = True
                            r.font.color.rgb = black
    captions = re.findall(
        r"^!\[(.*?)\]\(", (source / "thesis.qmd").read_text(encoding="utf8"), re.M
    )
    for img, caption in zip(doc.inline_shapes, captions, strict=True):
        img._inline.docPr.set("descr", caption)
    doc.save(path)


if __name__ == "__main__":
    if "--prepare" in sys.argv:
        prepare()
    if "--tables-only" in sys.argv:
        sys.exit()
    output.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        [
            sys.executable,
            "-B",
            str(ROOT / "scripts/build_thesis.py"),
            "--render-only",
            "--source",
            str(source),
            "--output",
            str(output),
        ],
        check=True,
    )
    finish(output / name)
