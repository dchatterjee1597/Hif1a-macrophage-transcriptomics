"""Rebuild in work/ only. Published reference material remains immutable."""

import re, sys, os, shutil, subprocess, gzip, csv, io, json
from pathlib import Path
from audit import audit

root = Path(__file__).resolve().parent
os.chdir(root)
if not __debug__ or Path(sys.prefix).resolve() != root / ".venv":
    sys.exit("Run with .venv\\Scripts\\python.exe without -O")
if sys.argv[1:] not in (["full"], ["frozen"]):
    sys.exit("Choose frozen or full")
audit()
mode = sys.argv[1]
out = Path("work") / mode
src = out / "manuscript"
tmp = root / "work/tmp"
os.environ.update(
    TEMP=str(tmp),
    TMP=str(tmp),
    TMPDIR=str(tmp),
    R_LIBS_USER="NULL",
    R_LIBS_SITE="NULL",
    DECEMBER_ASSETS=(src / "assets").as_posix(),
)
os.environ.pop("R_LIBS", None)
r = "environments/modern/runtime/app/bin/Rscript.exe"
uno = "environments/thesis/runtime/App/libreoffice/program/python.exe"
fit = out / "profiles/modern_factorial"


def run(*cmd):
    print(">", *cmd, flush=True)
    subprocess.run(cmd, check=True)


def same(actual, expected):
    def data(p):
        b = p.read_bytes()
        return gzip.decompress(b) if p.suffix == ".gz" else b

    if data(actual) != data(expected):
        raise ValueError(f"Drift: {actual} vs {expected}")


def rows(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def R(script, *args):
    run(r, "--vanilla", script, *args)


if mode == "full":
    R("versions.R")
if out.exists():
    raise SystemExit(f"Archive or rename {out} before repeating this route")
shutil.copytree(
    "manuscript",
    src,
    ignore=shutil.ignore_patterns("assets") if mode == "full" else None,
)
if mode == "full":
    R("tests/test_thesis_drivers.R", ".", out / "driver-tests.tsv")
    R("prepare.R")
    ledger = rows(Path("history/gene_filter_ledger.tsv"))
    for x, y in zip(rows(out / "filter.tsv"), ledger, strict=True):
        assert all(y[k] == v for k, v in x.items()), x
    R("scripts/modern_fit.R", ".", out / "input.rds", fit, "modern_factorial", "modern")
    for f in Path("expected/model").glob("*.gz"):
        same(fit / "tables" / f.stem, f)
    same(fit / "summary.tsv", Path("expected/model_summary.tsv"))
    same(fit / "tables/PCA_selected_genes.tsv", Path("expected/PCA_selected_genes.tsv"))
    print(
        "PASS filter, fitted model, shrinkage, normalisation, VST and PCA", flush=True
    )
    R("scripts/hallmark.R", ".", out, out, out)
    for f in Path("expected").glob("*hallmark*"):
        same(out / "tables" / f.name, f)
    print("PASS five Hallmark families and signed ranks", flush=True)
    R("scripts/modern_enrichment.R", ".", out, out)
    for f in Path("expected/go").glob("*.gz"):
        same(out / "enrichment" / f.stem, f)
    print("PASS all GO ranks, ORA and GSEA families", flush=True)
    R("scripts/december_analysis.R", ".")
    R("scripts/december_design.R", ".")
run(
    sys.executable,
    "-B",
    "scripts/build_december.py",
    mode,
    *(["--prepare"] if mode == "full" else []),
)
if mode == "full":
    for f in Path("manuscript/assets").rglob("*"):
        if f.is_file() and f.suffix != ".pdf":
            same(src / f.relative_to("manuscript"), f)
    print("PASS all regenerated display data, table includes and PNGs", flush=True)
base = out / "thesis/Hif1a-revised-thesis"
run(
    uno,
    "-B",
    "scripts/export_december_uno.py",
    base.with_suffix(".docx"),
    base.with_suffix(".pdf"),
)
from pypdf import PdfReader
from docx import Document
from PIL import Image
from hashlib import sha256


def pixels(image):
    return image.size, sha256(image.convert("RGB").tobytes()).hexdigest()


def pages(p):
    pdf = PdfReader(p.with_suffix(".pdf"))
    return [
        [
            " ".join(page.extract_text().split()),
            [
                pixels(page.images[n.decode()].image)
                for n in re.findall(rb"(/\S+)\s+Do", page.get_contents().get_data())
            ],
        ]
        for page in pdf.pages
    ]


def verify_word():
    doc = Document(base.with_suffix(".docx"))
    source = (src / "thesis.qmd").read_text(encoding="utf8")
    descriptions = re.findall(r"^!\[(.*?)\]\(", source, re.M)
    assert len(descriptions) == 18 and descriptions == [
        s._inline.docPr.get("descr") for s in doc.inline_shapes
    ]
    paths = re.findall(r"^!\[.*?\]\(([^)]+)\)", source, re.M)
    for shape, path in zip(doc.inline_shapes, paths, strict=True):
        rid = shape._inline.graphic.graphicData.pic.blipFill.blip.embed
        with Image.open(io.BytesIO(doc.part.related_parts[rid].blob)) as embedded:
            with Image.open(src / path) as original:
                assert pixels(embedded) == pixels(original), path
    assert len(doc.tables) == 7
    for t, path in zip(doc.tables, re.findall(r"include (\S+) >", source), strict=True):
        raw = (src / path).read_text(encoding="utf8")
        rows = [
            [
                x.strip().replace("∥", "|")
                for x in line.replace("\\|", "∥").split("|")[1:-1]
            ]
            for line in raw.splitlines()
            if line.startswith("|")
        ]
        assert [[c.text for c in row.cells] for row in t.rows] == rows[:1] + rows[2:], (
            path
        )


verify_word()
a = pages(base)
assert len(a) == 37 and sum(len(p[1]) for p in a) == 18
source_images = re.findall(r"^!\[.*?\]\(([^)]+)\)", (src / "thesis.qmd").read_text("utf8"), re.M)
for rendered, path in zip((img for _, imgs in a for img in imgs), source_images, strict=True):
    with Image.open(src / path) as original:
        assert rendered == pixels(original), f"PDF source pixel mismatch: {path}"
print("PASS exact source pixels for 18 Word and PDF figures")
reference = pages(Path("thesis") / base.name)
if a != reference:
    import difflib
    for page, ((actual, images), (expected, figures)) in enumerate(zip(a, reference, strict=True), 1):
        if actual != expected:
            differences = [x for x in difflib.ndiff(expected.split(), actual.split()) if x.startswith(("+ ", "- "))]
            print("Page", page, "text differences", len(differences), ascii(differences[:8]))
        if images != figures:
            print("Page", page, "image fingerprints", images, "expected", figures)
    raise AssertionError("Rendered page or image drift")
print("PASS 37 pages, 18 images and seven Word tables")
if mode == "full":
    run(sys.executable, "-B", "scripts/verify_december.py")
print("PASS", mode, base.with_suffix(".pdf"))
