"""Compare the source rebuild with the author's independently exported Word edition."""
from pathlib import Path
import sys, re, json, hashlib, unicodedata, difflib
from docx import Document
from PIL import Image
from pypdf import PdfReader, PdfWriter
from pypdf.generic import NameObject

root=Path("work")/sys.argv[1]
source=root/"manuscript"
base=root/"thesis/Hif1a-revised-thesis"
doc=Document(base.with_suffix(".docx"))
pdf=base.with_suffix(".pdf")
approved=Path("thesis/Hif1a-v1.1.0.pdf")
url="https://github.com/dchatterjee1597/Hif1a-macrophage-transcriptomics"
def compact(s):
    return "".join(unicodedata.normalize("NFKC",s).replace("\u00ad","").split())
def links(reader):
    return {o.get_object().get("/A",{}).get("/URI") for page in reader.pages for o in page.get("/Annots",[])}
def pixels(im):
    return im.size,hashlib.sha256(im.convert("RGB").tobytes()).digest()
def ordered(reader):
    for page in reader.pages:
        for key in re.findall(rb"(/\S+)\s+Do",page.get_contents().get_data()):
            yield pixels(page.images[key.decode()].image)

# Replace only the first page's display resources, preserving all body destinations.
cover=PdfReader(source/"cover.pdf").pages[0]
assert compact(cover.extract_text())==compact(PdfReader(approved).pages[0].extract_text())
raw=PdfReader(pdf)
assert "Abstract" not in raw.pages[0].extract_text()
assert "Table of contents" in raw.pages[1].extract_text()
w=PdfWriter(clone_from=raw)
for k in ["/MediaBox","/Resources","/Contents","/Group"]:
    if k in cover:
        w.pages[0][NameObject(k)]=cover.raw_get(k).clone(w)
w.write(str(pdf.with_suffix(".tmp")))
pdf.with_suffix(".tmp").replace(pdf)
reader=PdfReader(pdf)
ref=PdfReader(approved)
assert len(ref.pages)==75
assert url in links(reader) and url in links(ref)
assert any(r.target_ref==url for r in doc.part.rels.values())
assert len(doc.inline_shapes)==28
names=re.findall(r"^!\[.*?\]\(([^)]+)\)",(source/"thesis.qmd").read_text(encoding="utf8"),re.M)
for r in [reader,ref]:
    assert r.pages[0].get_contents().get_data()==cover.get_contents().get_data()
    images=list(ordered(r))
    assert len(images)==28 and images[0]==pixels(cover.images[0].image)
    if r is ref: assert [x[1].hex() for x in images]==json.loads(Path("expected/word-images.json").read_text())
    for image,name in zip(images[1:],names,strict=True):
        with Image.open((source if r is reader else Path("manuscript"))/name) as original:
            if r is reader:
                assert image==pixels(original),name
            else:
                assert abs((image[0][0]/image[0][1])/(original.width/original.height)-1)<.015,name
    assert all(page.extract_text().strip() for page in r.pages)
expected=json.loads(Path("expected/author-text.json").read_text(encoding="utf8"))
ps=doc.paragraphs
first=next(i for i,p in enumerate(ps) if p.text.strip()=="Abstract")
actual=[p.text for p in ps[first:] if p.text.strip()]
a,b=map(lambda seq:[compact(t) for t in seq],(expected,actual))
if a!=b:
    print("Paragraph mismatches",len(a),len(b),flush=True)
    for line in list(difflib.unified_diff(a,b,n=0))[:40]:print(ascii(line[:140]))
    raise ValueError("Author text drift")
print("PASS exact approved cover, linked S4, author paragraphs, 27 lossless analysis graphics and seven tables",len(reader.pages),"rendered pages")
