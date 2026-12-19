"""Repository-local LibreOffice field refresh and PDF export when Word COM fails.

Run with the pinned LibreOffice program/python.exe, which supplies its UNO bridge.
"""

from pathlib import Path
import sys, subprocess, time, uuid, json, os
import uno
from com.sun.star.beans import PropertyValue


def prop(name, value):
    p = PropertyValue()
    p.Name = name
    p.Value = value
    return p


root = Path(__file__).resolve().parents[1]
docx = Path(sys.argv[1]).resolve()
pdf = Path(sys.argv[2]).resolve()
if not docx.is_relative_to(root) or not pdf.is_relative_to(root):
    raise ValueError("Export target outside repository")
work = root / "work/tfn"
profile = work / ("uno-" + uuid.uuid4().hex[:10])
profile.mkdir(parents=True)
pipe = "thesis_" + uuid.uuid4().hex
exe = root / "environments/thesis/runtime/App/libreoffice/program/soffice.exe"
argv = [
    str(exe),
    "-env:UserInstallation=" + profile.as_uri(),
    "--headless",
    "--invisible",
    "--norestore",
    "--nodefault",
    "--nofirststartwizard",
    "--accept=pipe,name=" + pipe + ";urp;StarOffice.ServiceManager",
]
log = (work / "uno-export-server.log").open("w", encoding="utf-8")
server = subprocess.Popen(
    argv,
    stdout=log,
    stderr=log,
    creationflags=subprocess.CREATE_NO_WINDOW if os.name == "nt" else 0,
)
desktop = None
doc = None
try:
    local = uno.getComponentContext()
    resolver = local.ServiceManager.createInstanceWithContext(
        "com.sun.star.bridge.UnoUrlResolver", local
    )
    context = None
    for attempt in range(60):
        try:
            context = resolver.resolve(
                "uno:pipe,name=" + pipe + ";urp;StarOffice.ComponentContext"
            )
            break
        except Exception:
            time.sleep(0.5)
    if context is None:
        raise RuntimeError("UNO startup timeout")
    desktop = context.ServiceManager.createInstanceWithContext(
        "com.sun.star.frame.Desktop", context
    )
    doc = desktop.loadComponentFromURL(
        docx.as_uri(),
        "_blank",
        0,
        (
            prop("Hidden", True),
            prop("ReadOnly", False),
            prop("UpdateDocMode", 3),
            prop("MacroExecutionMode", 0),
        ),
    )
    if doc is None:
        raise RuntimeError("DOCX load failed")
    for index in doc.getDocumentIndexes():
        index.update()
    doc.refresh()
    for index in doc.getDocumentIndexes():
        index.update()
    doc.store()
    doc.storeToURL(
        pdf.as_uri(),
        (
            prop("FilterName", "writer_pdf_Export"),
            prop("Overwrite", True),
            prop("FilterData", uno.Any("[]com.sun.star.beans.PropertyValue", (
                prop("UseLosslessCompression", True),
                prop("ReduceImageResolution", False),
            ))),
        ),
    )
    print(
        "Field refresh and PDF export completed using pinned LibreOffice 26.2.4:", pdf
    )
finally:
    if doc is not None:
        try:
            doc.close(True)
        except Exception:
            pass
    if desktop is not None:
        try:
            desktop.terminate()
        except Exception:
            pass
    try:
        server.wait(timeout=15)
    except subprocess.TimeoutExpired:
        server.terminate()
    log.close()
