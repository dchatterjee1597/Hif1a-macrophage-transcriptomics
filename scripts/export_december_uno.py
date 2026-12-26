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
    for style in doc.StyleFamilies.getByName("ParagraphStyles"):
        if style.Name in ("Contents 1","Contents 2"):
            style.CharHeight=11.0
            style.ParaBottomMargin=0
    for index in doc.getDocumentIndexes():
        index.update()
    framed=0
    for obj in doc.GraphicObjects:
        if obj.Description.startswith(("Significant BP terms","Ten leading BP terms")):
            line=uno.createUnoStruct("com.sun.star.table.BorderLine2")
            line.Color=0
            line.LineStyle=0
            line.LineWidth=18
            line.OuterLineWidth=18
            for side in ("Left","Right","Top","Bottom"):
                setattr(obj,side+"Border",line)
            framed+=1
        obj.LeftMargin=0
        obj.RightMargin=0
        anchor=doc.Text.createTextCursorByRange(obj.Anchor)
        anchor.ParaAdjust=3  # CENTER
        anchor.ParaFirstLineIndent=0
        anchor.ParaLeftMargin=0
        anchor.ParaRightMargin=0
        anchor.ParaKeepTogether=True
    assert framed==2
    cursor=doc.CurrentController.ViewCursor
    paragraphs=doc.Text.createEnumeration()
    items=[]
    while paragraphs.hasMoreElements():
        par=paragraphs.nextElement()
        if hasattr(par,'ParaStyleName') and par.ParaStyleName.startswith("Heading"):
            items.append(par)
    for i,par in enumerate(items):
        cursor.gotoRange(par.Start,False)
        page=cursor.Page
        y=cursor.Position.Y
        cursor.jumpToStartOfPage()
        offset=y-cursor.Position.Y
        below=False
        if offset>0:
            for obj in doc.GraphicObjects:
                cursor.gotoRange(obj.Anchor,False)
                if cursor.Page==page and cursor.Position.Y<y:
                    below=True
                    break
        print(page,offset,below,par.String[:26],flush=True)
        if offset>11500 or below:
            if i and items[i-1].ParaStyleName=="Heading 1" and par.ParaStyleName=="Heading 2":
                par=items[i-1]
            par.BreakType=uno.Enum("com.sun.star.style.BreakType","PAGE_BEFORE")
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
