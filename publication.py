from analysis import *
from docx import Document
from docx.shared import Pt,Inches,RGBColor,Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
import re
m=Path('07_MANUSCRIPT')
def doc():
    d=Document()
    section=d.sections[0]
    section.page_height=Cm(29.7)
    section.page_width=Cm(21)
    section.left_margin=section.right_margin=Cm(1.9)
    section.top_margin=section.bottom_margin=Cm(1.9)
    d.core_properties.author=''
    d.core_properties.last_modified_by=''
    normal=d.styles['Normal']
    normal.font.name='Liberation Serif'
    normal.font.size=Pt(11.5)
    normal.paragraph_format.space_after=Pt(7)
    normal.paragraph_format.line_spacing=1.12
    normal.paragraph_format.widow_control=True
    for i,size in enumerate([21,15,12]):
        style=d.styles['Heading '+str(i+1)]
        style.font.size=Pt(size)
        style.font.name='Liberation Sans'
        style.font.color.rgb=RGBColor.from_string('123F52')
        style.paragraph_format.keep_with_next=True
    return d
def write(d,s):
    for block in s.strip().split('\n\n'):
        text=block.strip()
        if not text:continue
        if text.startswith('#'):
            level,_,caption=text.partition(' ')
            d.add_heading(caption,len(level))
        else:
            p=d.add_paragraph()
            for i,z in enumerate(text.split('**')):
                r=p.add_run(z)
                r.bold=bool(i%2)
                if text.startswith('**Figure') or 'doi.org' in text:
                    r.font.size=Pt(9.5)
            if 'doi.org' in text:
                p.paragraph_format.keep_together=True
def insert(d,path,legend):
    d.add_picture(str(path),width=Cm(17.1))
    p=d.paragraphs[-1]
    p.paragraph_format.keep_with_next=True
    p.alignment=WD_ALIGN_PARAGRAPH.CENTER
    write(d,legend)
def main():
    text=(m/'MAIN_MANUSCRIPT.md').read_text()
    doc1=doc()
    write(doc1,text.split('## References')[0])
    write(doc1,'## References'+text.split('## References')[1])

    doc1.add_page_break()
    for j,leg in enumerate((m/'FIGURE_LEGENDS.md').read_text().strip().split('\n\n'),1):
        insert(doc1,Path(f'05_FIGURES/main/Figure{j}.png'),leg)
    doc1.save(m/'Article.docx')
    doc2=doc()
    s=Path('06_SUPPLEMENTARY')
    write(doc2,(s/'SUPPLEMENTARY_METHODS.md').read_text())
    doc2.add_page_break()
    for j,leg in enumerate((s/'SUPPLEMENTARY_FIGURE_LEGENDS.md').read_text().strip().split('\n\n'),1):
        insert(doc2,Path(f'05_FIGURES/supplementary/FigureS{j}.png'),leg)
    doc2.save(s/'Supplement.docx')
    d=doc()
    write(d,(m/'COVER_LETTER.md').read_text())
    d.save(m/'Cover.docx')
if __name__=='__main__':
    main()
