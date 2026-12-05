from pathlib import Path
from docx import Document
from docx.shared import Inches, Pt
from docx.oxml.ns import qn

root=Path(__file__).resolve().parent
out=root/'deliverables'
out.mkdir(exist_ok=True)
lines=(root/'notes/highlights_draft.txt').read_text().strip().splitlines()
assert 3 <= len(lines) <= 5
assert all(len(x) <= 85 for x in lines)
doc=Document()
sec=doc.sections[0]
sec.page_width=Inches(8.5);sec.page_height=Inches(11)
sec.top_margin=sec.bottom_margin=sec.left_margin=sec.right_margin=Inches(1)
for name in ['Normal','Title','Heading 1','List Bullet']:
    style=doc.styles[name]
    style.font.name='Times New Roman'
    style.font.size=Pt(12)
    rpr=style.element.get_or_add_rPr()
    fonts=rpr.rFonts
    if fonts is not None:
        for attr in list(fonts.attrib):
            if attr.endswith('Theme'):del fonts.attrib[attr]
        for attr in ['ascii','hAnsi','eastAsia','cs']:fonts.set(qn('w:'+attr),'Times New Roman')
    style.paragraph_format.space_before=Pt(0)
    style.paragraph_format.space_after=Pt(6)
    style.paragraph_format.line_spacing=1.1
doc.styles['Title'].font.size=Pt(18)
for border in doc.styles['Title'].element.xpath('./w:pPr/w:pBdr/w:bottom'):
    border.set(qn('w:val'),'nil')
doc.add_paragraph('Highlights',style='Title')
p=doc.add_paragraph('Shared Ritz enrichment for nested finite-element thermal operating envelopes')
p.paragraph_format.space_after=Pt(18)
for line in lines:doc.add_paragraph(line,style='List Bullet')
doc.core_properties.title='Highlights: Shared Ritz enrichment for thermal operating envelopes'
doc.core_properties.author='Chenxiao Tian; Zehui Zhu'
doc.core_properties.subject='Research manuscript highlights'
doc.save(out/'Highlights.docx')
print('Highlights saved; character counts:',[len(x) for x in lines])

