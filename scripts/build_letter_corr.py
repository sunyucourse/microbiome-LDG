# -*- coding: utf-8 -*-
"""Build the point-to-point response letter .docx (TNR).
Comments in italics; responses regular. ~{...} italic; ^{...} superscript."""
import re, os, sys
sys.path.insert(0, '/workspace/rev')
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

import letter_text_corr as lt

OUT = '/workspace/response_letter_IMO2-26-00458.docx'
FIG_DIR = '/workspace/figures_corr'

doc = Document()
sec = doc.sections[0]
sec.page_width, sec.page_height = Inches(8.5), Inches(11)
for a in ('left_margin', 'right_margin', 'top_margin', 'bottom_margin'):
    setattr(sec, a, Inches(1))
fp = sec.footer.paragraphs[0]
fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = fp.add_run()
for el, attrs, txt in (('w:fldChar', {'w:fldCharType': 'begin'}, None),
                       ('w:instrText', {'xml:space': 'preserve'}, ' PAGE '),
                       ('w:fldChar', {'w:fldCharType': 'end'}, None)):
    e = OxmlElement(el)
    for k, v in attrs.items():
        e.set(qn(k), v)
    if txt: e.text = txt
    run._r.append(e)
run.font.name = 'Times New Roman'; run.font.size = Pt(10)

st = doc.styles['Normal']
st.font.name = 'Times New Roman'; st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
st.paragraph_format.line_spacing = 1.4
st.paragraph_format.space_after = Pt(6)

TOKEN = re.compile(r'(\^\{[^}]*\}|~\{[^}]*\})')

def rich_into(p, text, size, base_italic=False):
    for part in TOKEN.split(text):
        if not part:
            continue
        sup = part.startswith('^{'); ita = part.startswith('~{')
        r = p.add_run(part[2:-1] if (sup or ita) else part)
        r.font.name = 'Times New Roman'; r.font.size = Pt(size)
        r.font.superscript = sup or None
        r.font.italic = True if (ita or base_italic) else None
    return p

def para(text, size=11, bold=False, italic=False, align=None, space_after=6, line=1.4,
         left_indent=None):
    p = doc.add_paragraph()
    if align: p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line
    if left_indent: p.paragraph_format.left_indent = Inches(left_indent)
    rich_into(p, text, size, base_italic=italic)
    for r in p.runs:
        if bold: r.bold = True
    return p

def item(label, comment, response, fig=None):
    para(label, size=11, bold=True, space_after=3, line=1.25)
    para(comment, size=10.5, italic=True, left_indent=0.35, space_after=4, line=1.3)
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(10)
    p.paragraph_format.line_spacing = 1.4
    r = p.add_run('Response: ')
    r.bold = True; r.font.name = 'Times New Roman'; r.font.size = Pt(11)
    rich_into(p, response, 11)
    if fig:
        fname, caption = fig
        doc.add_picture(os.path.join(FIG_DIR, fname), width=Inches(6.0))
        doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
        para(caption, size=9.5, space_after=12, line=1.2)

# ---------- header ----------
para(lt.TITLE, size=15, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=8, line=1.25)
para(lt.SUBTITLE, size=11, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=4, line=1.25)
para(lt.AUTHORS + '  |  ' + lt.DATE, size=11, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=14, line=1.25)
for t in lt.INTRO:
    para(t, size=11, space_after=8)

def section(title, items):
    para(title, size=12.5, bold=True, space_after=6, line=1.25)
    for it in items:
        item(*it)

section('Comments from the handling editor', lt.EDITOR)
section('Reviewer 1 \u2014 major comments', lt.R1_MAJOR)
section('Reviewer 1 \u2014 minor comments', lt.R1_MINOR)
section('Reviewer 2 \u2014 major comments', lt.R2_MAJOR)
section('Reviewer 2 \u2014 minor comments', lt.R2_MINOR)
section('Reviewer 3 \u2014 comments', lt.R3)

para('Closing', size=12.5, bold=True, space_after=6, line=1.25)
for t in lt.CLOSING:
    para(t, size=11, space_after=8)

doc.save(OUT)
n = len(lt.EDITOR) + len(lt.R1_MAJOR) + len(lt.R1_MINOR) + len(lt.R2_MAJOR) + len(lt.R2_MINOR) + len(lt.R3)
print('saved', OUT, os.path.getsize(OUT), 'bytes;', n, 'points answered')
