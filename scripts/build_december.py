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
    from edition import finish
    finish(output / name,source)
