"""Build the manuscript from frozen results; no raw-data or model execution."""

from pathlib import Path
import csv, json, re, subprocess, sys, hashlib, shutil, argparse
from PIL import Image
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.style import WD_STYLE_TYPE
from thesis_run import ROOT, rows, write_rows

M = ROOT / "manuscript"
T = M / "assets/tables"
F = M / "assets/figures"


def number(x, digits=3):
    v = float(x)
    if v == 0:
        return "0*"
    return f"{v:.{digits}g}"


def mdtable(name, caption, headers, values, ident):
    def cell(x):
        return str(x).replace("|", "\\|").replace("\n", " ")

    text = (
        "| "
        + " | ".join(headers)
        + " |\n| "
        + " | ".join(["---"] * len(headers))
        + " |\n"
    )
    text += "".join("| " + " | ".join(cell(x) for x in row) + " |\n" for row in values)
    text += "\n: " + caption + " {#tbl-" + ident + "}\n"
    (T / (name + ".qmd")).write_text(text, encoding="utf-8")


def prepare_displays():
    s = rows(T / "samples.tsv")
    mdtable(
        "samples",
        "Sample identifiers. C denotes control and L denotes LPS; the final number is the replicate identifier, with no implied animal pairing.",
        ["Sample", "GEO sample", "Run", "BioSample"],
        [
            [
                x["sample_id"].replace("_control_", " C").replace("_LPS_", " L"),
                x["gsm"],
                x["srr"],
                x["biosample"],
            ]
            for x in s
        ],
        "samples",
    )
    a = rows(T / "alignment_summary.tsv")
    mdtable(
        "alignment",
        "STAR alignment metrics by library. Uniquely mapped percentage uses recorded input reads as its denominator.",
        ["Library", "Input reads", "Unique reads", "Unique %"],
        [
            [
                x["sample"]
                .replace("Hif1a ", "")
                .replace("unstim", "control")
                .replace("stim", "LPS"),
                f"{int(float(x['input_reads'])):,}",
                f"{int(float(x['unique_reads'])):,}",
                f"{float(x['unique_percent']):.2f}",
            ]
            for x in a
        ],
        "alignment",
    )
    summary = rows(T / "model_summary.tsv")
    mdtable(
        "DE_summary",
        "Main modern inference. Lower/higher indicate the sign of the named contrast; for interaction they denote less/more positive KO response. Ordinary and effect-threshold hypotheses have separate test families.",
        ["Contrast", "Hypothesis", "Discoveries", "Lower", "Higher"],
        [
            [
                x["contrast"].replace("_", " "),
                "Zero effect" if x["hypothesis"] == "ordinary" else "|LFC| > 1",
                x["significant"],
                x["lower"],
                x["higher"],
            ]
            for x in summary
            if x["hypothesis"] in ("ordinary", "effect_threshold")
        ],
        "de",
    )
    f = rows(T / "hallmark_focus.tsv")
    mdtable(
        "hallmark",
        "Focal curated results. Set sizes are 165 hypoxia, 164 glycolysis and 173 inflammatory-response ranked members. An asterisk denotes an enrichment estimate at the declared P floor; BH P itself is preserved.",
        ["Contrast", "Signature", "NES", "BH P", "Leading edge"],
        [
            [
                x["contrast"].replace("_", " "),
                x["pathway"].replace("HALLMARK_", "").replace("_", " ").lower(),
                f"{float(x['NES']):.3f}",
                number(x["padj"]) + ("*" if x["pvalue_at_eps_floor"] == "TRUE" else ""),
                len(x["leadingEdge"].split("/")),
            ]
            for x in f
            if x["contrast"] in ("genotype_LPS", "interaction")
        ],
        "hallmark",
    )
    ge = rows(T / "original_gene_evidence.tsv")
    by = {(x["contrast"], x["gene"]): x for x in ge}
    genes = [x["gene"] for x in ge if x["contrast"] == "genotype_LPS"]
    mdtable(
        "original_genes",
        "Ordinary-test effects for selected metabolic and inflammatory genes. LFC is the unshrunken log2 effect. Stored zero probabilities, marked 0*, reflect numerical precision and are not mathematical zero.",
        ["Gene", "LPS LFC", "LPS BH P", "Interaction LFC", "Interaction BH P"],
        [
            [
                g,
                f"{float(by['genotype_LPS', g]['log2FoldChange']):.3f}",
                number(by["genotype_LPS", g]["padj"]),
                f"{float(by['interaction', g]['log2FoldChange']):.3f}",
                number(by["interaction", g]["padj"]),
            ]
            for g in genes
        ],
        "genes",
    )
    go = rows(T / "GO_sensitivity.tsv")
    labels = {
        "old_annotation_default_universe": "Old annotation, default universe",
        "old_annotation_tested_universe": "Old annotation, tested universe",
        "new_annotation_tested_universe": "New annotation, overlap family",
        "new_annotation_all_terms": "New annotation, complete family",
    }
    order = list(labels)
    mdtable(
        "GO_sensitivity",
        "Controlled GO analysis of the same 130 lower-expression genes. Mapping, universe and multiplicity differ as specified; FDR terms are counts at BH P < 0.05.",
        ["Policy", "Universe", "Mapped input", "Tested terms", "FDR terms"],
        [
            [
                labels[x["profile"]],
                x["universe"],
                x["mapped_input"],
                x["tested_terms"],
                x["FDR_terms"],
            ]
            for key in order
            for x in go
            if x["profile"] == key
        ],
        "go-sensitivity",
    )
    mdtable(
        "provenance",
        "How to interpret the main measurements.",
        ["Quantity", "Definition", "Interpretation"],
        [
            ["Count", "Reads assigned to a gene", "Input to DESeq2"],
            [
                "Normalised count",
                "Count divided by a library size factor",
                "Compare one gene across libraries",
            ],
            [
                "Log2 fold change",
                "Log2 ratio of fitted expression",
                "One unit means a twofold difference",
            ],
            [
                "Interaction",
                "KO response minus WT response",
                "Negative means a less positive KO response",
            ],
            ["NES", "Normalised enrichment score", "Direction within one ranking"],
            [
                "BH P",
                "Adjusted probability within a test family",
                "Discovery threshold below 0.05",
            ],
        ],
        "provenance",
    )
    # Combine the two accepted-contrast curves without changing chart pixels.
    for label in ["hypoxia", "glycolysis", "inflammatory_response"]:
        images = [
            Image.open(F / f"curve_{c}_{label}.png").convert("RGB")
            for c in ["genotype_LPS", "interaction"]
        ]
        canvas = Image.new(
            "RGB",
            (max(i.width for i in images), sum(i.height for i in images)),
            "white",
        )
        y = 0
        for im in images:
            canvas.paste(im, (0, y))
            y += im.height
        canvas.save(F / f"curves_{label}.png")
        panel_images = [
            Image.open(F / f"{part}_{label}.png").convert("RGB")
            for part in ["effects", "samples"]
        ]
        width = max(im.width for im in panel_images)
        scaled = [
            im.resize(
                (width, round(im.height * width / im.width)), Image.Resampling.LANCZOS
            )
            for im in panel_images
        ]
        combined = Image.new("RGB", (width, sum(im.height for im in scaled)), "white")
        y = 0
        for im in scaled:
            combined.paste(im, (0, y))
            y += im.height
        combined.save(F / f"drivers_{label}.png")


def postprocess(path):
    doc = Document(path)
    # Quarto wraps numbered figures/tables in one-cell layout tables. Unwrap
    # those containers before styling so the actual data tables remain native
    # Word tables and render consistently in both Word and LibreOffice.
    for wrapper in list(doc.tables):
        if (
            len(wrapper.rows) == 1
            and len(wrapper.columns) == 1
            and (wrapper._tbl.xpath(".//w:drawing") or wrapper._tbl.xpath(".//w:tbl"))
        ):
            parent = wrapper._tbl.getparent()
            position = parent.index(wrapper._tbl)
            cell = wrapper.cell(0, 0)._tc
            for child in list(cell):
                if child.tag in (
                    qn("w:p"),
                    qn("w:tbl"),
                    qn("w:bookmarkStart"),
                    qn("w:bookmarkEnd"),
                ):
                    cell.remove(child)
                    parent.insert(position, child)
                    position += 1
            parent.remove(wrapper._tbl)
    # Rebuild cell containers with python-docx's valid native structure. The
    # Pandoc table shell is retained semantically through its exact cell text,
    # but its undefined Compact/Table styles and layout remnants are removed.
    for original in list(doc.tables):
        values = [[cell.text for cell in row.cells] for row in original.rows]
        fresh = doc.add_table(rows=len(values), cols=len(values[0]))
        fresh.style = "Normal Table"
        for row, values_row in zip(fresh.rows, values):
            for cell, text in zip(row.cells, values_row):
                cell.text = text
                for paragraph in cell.paragraphs:
                    paragraph.style = doc.styles["Normal"]
        original._tbl.addprevious(fresh._tbl)
        original._tbl.getparent().remove(original._tbl)
    for name in [
        "Title",
        "Subtitle",
        "Author",
        "Date",
        "Heading 1",
        "Heading 2",
        "Heading 3",
        "TOC Heading",
        "Normal",
        "Body Text",
    ]:
        if name not in doc.styles:
            continue
        style = doc.styles[name]
        style.font.name = "Times New Roman"
        style.font.color.rgb = RGBColor(0, 0, 0)
        if name == "Title":
            style.font.size = Pt(20)
        elif name == "Subtitle":
            style.font.size = Pt(14)
        elif name.startswith("Heading"):
            style.font.size = Pt(14 if name == "Heading 1" else 12)
        else:
            style.font.size = Pt(12)
        for border in style.element.xpath(".//w:pBdr"):
            border.getparent().remove(border)
        for fonts in style.element.xpath(".//w:rFonts"):
            for key in ["asciiTheme", "hAnsiTheme", "eastAsiaTheme", "cstheme"]:
                fonts.attrib.pop(qn("w:" + key), None)
            fonts.set(qn("w:ascii"), "Times New Roman")
            fonts.set(qn("w:hAnsi"), "Times New Roman")
    for table in doc.tables:
        if table._tbl.xpath(".//w:drawing"):
            continue
        table.autofit = False
        count = len(table.columns)
        widths = (
            [1.25, 2.7, 2.25]
            if count == 3
            else [1.6, 1.6, 1.45, 1.55]
            if count == 4
            else [1.6, 1.6, 1.0, 1.0, 1.0]
            if count == 5
            else [6.2 / count] * count
        )
        for column, width in zip(table.columns, widths):
            column.width = Inches(width)
        for i, row in enumerate(table.rows):
            trpr = row._tr.get_or_add_trPr()
            n = OxmlElement("w:cantSplit")
            trpr.append(n)
            if i == 0:
                el = OxmlElement("w:tblHeader")
                trpr.append(el)
            for cell, width in zip(row.cells, widths):
                cell.width = Inches(width)
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing = 1.05
                    p.paragraph_format.space_after = Pt(3)
                    for r in p.runs:
                        r.font.size = Pt(9.5)
                        r.font.name = "Times New Roman"
                if i == 0:
                    shade = OxmlElement("w:shd")
                    shade.set(qn("w:fill"), "FFFFFF")
                    cell._tc.get_or_add_tcPr().append(shade)
        pr = table._tbl.tblPr
        borders = OxmlElement("w:tblBorders")
        for side in ["top", "left", "bottom", "right", "insideH", "insideV"]:
            el = OxmlElement("w:" + side)
            el.set(qn("w:val"), "single")
            el.set(qn("w:sz"), "4")
            el.set(qn("w:color"), "000000")
            borders.append(el)
        pr.append(borders)
    for p in doc.paragraphs:
        if p.text == "2026-10-08":
            p.text = "8 October 2026"
        if p.text in ["Table of contents", "Abstract"]:
            p.paragraph_format.page_break_before = True
        if p.style.name in ["Title", "Subtitle"]:
            for r in p.runs:
                r.font.name = "Times New Roman"
                r.font.color.rgb = RGBColor(0, 0, 0)
            for border in p._p.xpath(".//w:pBdr"):
                border.getparent().remove(border)
        if p._p.xpath(".//w:drawing"):
            p.paragraph_format.keep_with_next = True
        if "Caption" in p.style.name:
            p.paragraph_format.keep_with_next = False
        if re.match(r"^Table\s+\d+:", p.text):
            p.paragraph_format.keep_with_next = True
        if p.style.name.startswith("Heading"):
            p.paragraph_format.keep_with_next = True
    for style in doc.styles:
        if style.type == WD_STYLE_TYPE.PARAGRAPH:
            for border in style.element.xpath(".//w:pBdr"):
                border.getparent().remove(border)
    # Pandoc's TOC is a structured block rather than Document.paragraphs.
    for node in doc.element.body.xpath(".//w:p"):
        text = "".join(node.xpath(".//w:t/text()"))
        if text == "Table of contents":
            pr = node.get_or_add_pPr()
            el = OxmlElement("w:pageBreakBefore")
            pr.append(el)
    doc.save(path)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--render-only", action="store_true")
    parser.add_argument("--source", type=Path, default=M)
    parser.add_argument("--output", type=Path, default=ROOT / "outputs/thesis")
    args = parser.parse_args()

    output = args.output.resolve()
    output.mkdir(parents=True, exist_ok=True)
    source = args.source.resolve()
    stage = (
        ROOT
        / "work/thesis/quarto-stage"
        / __import__("datetime")
        .datetime.now(__import__("datetime").timezone.utc)
        .strftime("%Y%m%dT%H%M%S%fZ")
    )
    shutil.copytree(
        source,
        stage,
        ignore=shutil.ignore_patterns("Hif1a-revised-thesis.docx", "_freeze", "*.log"),
    )
    quarto = ROOT / "environments/workflow/runtime/bin/quarto.cmd"
    doc = Document()
    section = doc.sections[0]
    section.page_width = Inches(8.2681)
    section.page_height = Inches(11.6931)
    section.top_margin = section.bottom_margin = section.left_margin = (
        section.right_margin
    ) = Inches(1)
    section.header_distance = section.footer_distance = Inches(0.45)
    for name in [
        "Normal",
        "Body Text",
        "Title",
        "Subtitle",
        "Author",
        "Date",
        "Heading 1",
        "Heading 2",
        "Heading 3",
        "Caption",
        "Image Caption",
        "Table Caption",
        "Bibliography",
        "TOC Heading",
    ]:
        style = (
            doc.styles[name]
            if name in doc.styles
            else doc.styles.add_style(name, WD_STYLE_TYPE.PARAGRAPH)
        )
        style.font.name = "Times New Roman"
        style.font.size = Pt(12)
        style.font.color.rgb = RGBColor(0, 0, 0)
        style.paragraph_format.space_after = Pt(6)
        style.paragraph_format.line_spacing = 1.2
        if name.startswith("Heading"):
            style.font.bold = True
            style.font.size = Pt(14 if name == "Heading 1" else 12)
            style.paragraph_format.keep_with_next = True
            style.paragraph_format.space_before = Pt(14)
        if "Caption" in name:
            style.font.size = Pt(10)
            style.paragraph_format.line_spacing = 1.05
    doc.styles["Title"].font.size = Pt(20)
    doc.styles["Title"].font.bold = True
    doc.styles["Title"].paragraph_format.space_before = Pt(65)
    doc.styles["Subtitle"].font.size = Pt(14)
    doc.styles["Author"].paragraph_format.space_before = Pt(24)
    footer = section.footer.paragraphs[0]
    footer.alignment = 1
    field = OxmlElement("w:fldSimple")
    field.set(qn("w:instr"), "PAGE")
    footer._p.append(field)
    doc.core_properties.title = (
        "A Bioinformatics Study of the Transcriptional Response of the Hif1a Genotype on LPS-Activated Mouse Macrophages"
    )
    doc.core_properties.author = "Debaditya Chatterjee"
    doc.save(stage / "reference.docx")
    argv = [
        str(quarto),
        "render",
        str(stage / "thesis.qmd"),
        "--to",
        "docx",
        "--output",
        "Hif1a-revised-thesis.docx",
    ]
    subprocess.run(argv, cwd=stage, check=True)
    shutil.copy2(
        stage / "Hif1a-revised-thesis.docx", output / "Hif1a-revised-thesis.docx"
    )
    postprocess(output / "Hif1a-revised-thesis.docx")
    print("Built editable thesis:", output / "Hif1a-revised-thesis.docx")


if __name__ == "__main__":
    main()
