from pathlib import Path
import shutil, re, subprocess, sys
from docx import Document
from docx.shared import Pt, Inches
from docx.text.paragraph import Paragraph
from docx.oxml import OxmlElement
from PIL import Image

from lxml import etree
from docx.text.run import Run
from docx.oxml.ns import qn

def prepare(stage):
    src=stage
    tables=stage/'edition/tables'
    tables.mkdir(exist_ok=True)
    for f in (src/'assets/tables').glob('*.qmd'):
        s=f.read_text(encoding='utf8').replace(', with no implied animal pairing','').replace(' and are not mathematical zero','').replace(' No stage is represented as a newly collected experiment.','')
        if f.stem=='original_genes':
            s='| Gene | KO vs WT after LPS, log2-fold change | KO vs WT after LPS, BH-adjusted P | Interaction, log2-fold change | Interaction, BH-adjusted P |\n'+s.split('\n',1)[1]
            s=s.replace('LFC is the unshrunken log2 effect.', 'Fold changes are unshrunken estimates.')
        s=s.replace("BH P","BH-adjusted P").replace("BH adjusted P","BH-adjusted P")
        s=s.replace("Mapping, universe and multiplicity differ as specified; FDR terms are counts at BH-adjusted P < 0.05.","The FDR (false discovery rate) column counts terms with BH-adjusted P < 0.05 under each policy.")
        (tables/f.name).write_text(s,encoding='utf8')
    for f in (src/'assets/figures').glob('*.png'):
        if f.stem in ('alignment','design','workflow','PCA'):
            shutil.copy(f,stage/'edition/figures')
    for signature in ['hypoxia','glycolysis','inflammatory_response']:
        folder=stage/'edition/figures'
        panels=[Image.open(folder/f'curve_{c}_{signature}.png') for c in ['genotype_LPS','interaction']]
        canvas=Image.new('RGB',(panels[0].width,sum(x.height for x in panels)),'white')
        canvas.paste(panels[0],(0,0))
        canvas.paste(panels[1],(0,panels[0].height))
        canvas.save(folder/f'curves_{signature}.png')

def finish(path,stage):
    doc=Document(path)
    for style in doc.styles:
        if style.type==1:
            style.paragraph_format.line_spacing=2.0
    for node in doc.element.body.xpath('.//w:p'):
        p=Paragraph(node,doc)
        p.paragraph_format.line_spacing=2.0
        if p.style.name.startswith('Heading'):
            p.paragraph_format.page_break_before=p.text in ('Abstract','References','3. Results')
        if node.xpath('.//w:drawing'):
            p.alignment=1
            p.paragraph_format.keep_with_next=True
        match=re.match(r'^(Figure|Table)\s+(\d+):\s*(.*)',p.text)
        if match:
            kind,num,description=match.groups()
            numbers='1 2 3a 3b 4a 4b 5 6 7a 7b 8 9 10 11 12 13 14a 14b 14c 15a 15b 15c 16a 16b 16c 17 18'.split()
            label=numbers[int(num)-1] if kind=='Figure' else num
            p.clear()
            p.add_run(kind+'\u00a0'+label).underline=True
            p.add_run(': '+description)
            for r in p.runs:r.font.size=Pt(12)
            p.paragraph_format.keep_together=True
            p.paragraph_format.keep_with_next=kind=='Table'
            if kind=='Table' and num in ('2','5'):p.paragraph_format.page_break_before=True
        if p.text.startswith('Per-base quality and adapter'):
            p.paragraph_format.page_break_before=True
    for table,widths in zip(doc.tables,[[1.2,1.6,1.6,1.8],[1.7,1.6,1.6,1.3],[1.58,1.16,.95,.84,.83,.84],[1.4,1.52,.8,1.15,1.33],[.74,1.43,1.42,1.26,1.35],[1.92,1,1.1,1.12,1.06],[1.3,2.65,2.25]],strict=True):
        for col,w in zip(table.columns,widths):col.width=Inches(w)
        for i,row in enumerate(table.rows):
            pr=row._tr.get_or_add_trPr()
            pr.append(OxmlElement('w:cantSplit'))
            if not i:pr.append(OxmlElement('w:tblHeader'))
            for cell,w in zip(row.cells,widths):
                cell.width=Inches(w)
                for p in cell.paragraphs:
                    p.paragraph_format.keep_with_next=not i
                    p.paragraph_format.space_after=Pt(0)
                    for r in p.runs:
                        r.font.size=Pt(10)
                        if not i:r.bold=True
    captions=re.findall(r'^!\[(.*?)\]\(', (stage/'thesis.qmd').read_text(encoding='utf8'),re.M)
    for img,caption in zip(doc.inline_shapes,captions,strict=True):
        img._inline.docPr.set('descr',caption)
    for p in list(doc.paragraphs):
        if p.style.name in ("Title","Author","Date","Subtitle"):
            p._p.getparent().remove(p._p)
        elif not p.style.name.startswith("Heading"):
            pt=12 if re.match(r"^(?:Table|Figure)\s+\w+:",p.text) else 14
            for node in p._p.xpath(".//w:r[w:t]"):
                Run(node,p).font.size=Pt(pt)
    cover=etree.parse(str(stage/'cover.xml')).getroot()
    rid,_=doc.part.get_or_add_image(str(stage/'university.jpeg'))
    for blip in cover.iter(qn("a:blip")):blip.set(qn("r:embed"),rid)
    for node in reversed(list(cover)):doc.element.body.insert(0,node)
    doc.save(path)
