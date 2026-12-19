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


def run(*cmd, **kwargs):
    print(">", *cmd, flush=True)
    subprocess.run(cmd, check=True, **kwargs)


import hashlib
import json

hosted = json.loads(Path("expected/hosted-sha256.json").read_text())
assert len(hosted) == 66
matched = set()
drift = []


def compare_rows(left, right, delimiter):
    import math
    def read(blob):
        return csv.reader(io.StringIO(blob.decode("utf8")), delimiter=delimiter)
    rows_a, rows_b = read(left), read(right)
    header = next(rows_b)
    assert next(rows_a) == header, "column mismatch"
    different, nonnumeric, max_abs, max_rel = 0, 0, 0., 0.
    example = None
    for row, (a, b) in enumerate(zip(rows_a, rows_b, strict=True), 2):
        if a == b:
            continue
        for key, x, y in zip(header, a, b, strict=True):
            if x == y:
                continue
            different += 1
            if key in ("pvalue", "padj", "pval"):
                assert (float(x) < 0.05) == (float(y) < 0.05), (row, key)
            if key in ("log2FoldChange", "signed_Wald_stat"):
                assert (float(x) > 0) == (float(y) > 0), (row, key)
            if example is None:
                example = row, key, x[:50], y[:50]
            try:
                u, v = float(x), float(y)
                assert math.isfinite(u) and math.isfinite(v)
            except ValueError:
                nonnumeric += 1
                continue
            max_abs = max(max_abs, abs(u-v))
            max_rel = max(max_rel, abs(u-v)/max(abs(u), abs(v), 1e-300))
    if nonnumeric:
        raise ValueError("Changed identifiers, ordering, missingness or text")
    print("Cell differences", different, "non-numeric", nonnumeric,
          "max absolute", max_abs, "max relative", max_rel, "first", ascii(example), flush=True)


def same(actual, expected):
    def data(p):
        b = p.read_bytes()
        return gzip.decompress(b) if p.suffix == ".gz" else b

    left, right = data(actual), data(expected)
    if left != right:
        key = expected.as_posix()
        digest = hashlib.sha256(left).hexdigest()
        print("Difference from local reference", key, digest, flush=True)
        if actual.suffix == ".png":
            from PIL import Image, ImageChops, ImageStat
            with Image.open(actual) as a, Image.open(expected) as b:
                assert a.size == b.size
                diff = ImageChops.difference(a.convert("RGB"), b.convert("RGB"))
                rms = ImageStat.Stat(diff).rms
                print("Raster delta", actual.name, diff.getbbox(), rms, flush=True)
                assert max(rms) < 0.5, actual
        if digest == hosted.get(key):
            matched.add(key)
        else:
            drift.append(str(actual))
        if actual.suffix in (".csv", ".tsv"):
            compare_rows(left, right, "," if actual.suffix == ".csv" else "\t")


def rows(p):
    with p.open(encoding="utf-8-sig") as f:
        return list(csv.DictReader(f, delimiter="\t"))


def R(script, *args):
    # Windows sorts punctuation and case differently across regional settings.
    # Use the reference collation for pathway membership lists and tied ranks.
    run(r, "--vanilla", script, *args, env={**os.environ, "LC_ALL": "C", "LANG": "C"})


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
    def report(stage, start):
        changes = len(drift) - start
        print("FAIL" if changes else "PASS", stage, "differences:", changes, flush=True)
        return len(drift)

    checkpoint = report("filter, fitted model, shrinkage, normalisation, VST and PCA", 0)
    R("scripts/hallmark.R", ".", out, out, out)
    for f in Path("expected").glob("*hallmark*"):
        same(out / "tables" / f.name, f)
    checkpoint = report("five Hallmark families and signed ranks", checkpoint)
    R("scripts/modern_enrichment.R", ".", out, out)
    for f in Path("expected/go").glob("*.gz"):
        same(out / "enrichment" / f.stem, f)
    checkpoint = report("all GO ranks, ORA and GSEA families", checkpoint)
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
    report("all regenerated display data, table includes and PNGs", checkpoint)
    # Require a whole numerical or graphics profile, never a file-by-file mixture.
    for kind, png in (("numerical", False), ("graphics", True)):
        family = {k for k in hosted if k.endswith(".png") == png}
        found = matched & family
        if found and (found != family or os.getenv("STRICT_LOCAL") == "1"):
            raise ValueError(f"{kind} profile incomplete or forbidden: {sorted(family - found)}")
        print(kind, "profile:", "hosted" if found else "local", len(found), "alternate hashes")
    if drift:
        raise ValueError(f"Reference comparisons failed for {len(drift)} files: {drift}")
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
# The reference and regenerated documents must each embed their own source
# PNGs exactly. Only the two complete, locked graphics sets are accepted.
for rendered, path in zip((img for _, imgs in reference for img in imgs), source_images, strict=True):
    with Image.open(Path("manuscript") / path) as original:
        assert rendered == pixels(original), f"Reference pixel mismatch: {path}"
def layout(doc):
    return [(text, [size for size, digest in images]) for text, images in doc]
if layout(a) != layout(reference):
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
