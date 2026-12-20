# -*- coding: utf-8 -*-
"""Build the revised Supplementary Document .docx (TNR; methods + figures S1-S6 + refs).
Markup: {cite keys} -> [n] by first appearance; ~{...} italic; ^{...} superscript."""
import re, os, sys
sys.path.insert(0, '/workspace/ldg')
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

import manuscript_text_corr as mc
import supp_doc_text_corr as sd

OUT = '/workspace/supplementary_document_LDG.docx'
REFERENCES = dict(mc.REFERENCES); REFERENCES.update(sd.EXTRA_REFERENCES)

order = []
def cite_num(key):
    if key not in REFERENCES:
        raise KeyError(key)
    if key not in order:
        order.append(key)
    return order.index(key) + 1

def render_citations(text):
    def repl(m):
        nums = sorted(cite_num(k) for k in m.group(1).split(','))
        parts, i = [], 0
        while i < len(nums):
            j = i
            while j + 1 < len(nums) and nums[j+1] == nums[j] + 1:
                j += 1
            if j - i >= 2:
                parts.append(f'{nums[i]}\u2013{nums[j]}')
            else:
                parts.extend(str(n) for n in nums[i:j+1])
            i = j + 1
        return '[' + ','.join(parts) + ']'
    return re.sub(r'\{([a-z0-9_,]+)\}', repl, text)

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
st.font.name = 'Times New Roman'; st.font.size = Pt(12)
st.element.rPr.rFonts.set(qn('w:eastAsia'), 'Times New Roman')
st.paragraph_format.line_spacing = 1.5
st.paragraph_format.space_after = Pt(6)

TOKEN = re.compile(r'(\^\{[^}]*\}|~\{[^}]*\})')

def rich_into(p, text, size):
    for part in TOKEN.split(text):
        if not part:
            continue
        sup = part.startswith('^{'); ita = part.startswith('~{')
        r = p.add_run(part[2:-1] if (sup or ita) else part)
        r.font.name = 'Times New Roman'; r.font.size = Pt(size)
        r.font.superscript = sup or None
        r.font.italic = ita or None
    return p

def para(text, size=12, bold=False, italic=False, align=None, space_after=6, line=1.5):
    p = doc.add_paragraph()
    if align: p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.line_spacing = line
    rich_into(p, text, size)
    for r in p.runs:
        if bold: r.bold = True
        if italic: r.italic = True
    return p

# ---------- title ----------
para(sd.TITLE, size=15, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=10, line=1.25)
para(sd.AUTHORS, size=12, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=12, line=1.25)
para(sd.NOTE, size=10.5, italic=True, space_after=14, line=1.25)

# ---------- methods ----------
para('Supplementary Methods', size=14, bold=True, space_after=8, line=1.25)
for head, paras in sd.METHODS:
    para(head, size=12.5, bold=True, italic=True, space_after=5, line=1.25)
    for t in paras:
        para(render_citations(t), size=11.5, space_after=8)

# ---------- figures ----------
doc.add_page_break()
para('Supplementary Figures', size=14, bold=True, space_after=8, line=1.25)
for path, caption in sd.FIGURES:
    doc.add_picture(path, width=Inches(6.5))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    para(render_citations(caption), size=10.5, space_after=12, line=1.15)

# ---------- references ----------
doc.add_page_break()
para('Supplementary References', size=14, bold=True, space_after=8, line=1.25)
for i, key in enumerate(order, 1):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.left_indent = Inches(0.4)
    p.paragraph_format.first_line_indent = Inches(-0.4)
    r = p.add_run(f'{i}. {REFERENCES[key]}')
    r.font.name = 'Times New Roman'; r.font.size = Pt(10.5)

doc.save(OUT)
print('saved', OUT, os.path.getsize(OUT), 'bytes;', len(order), 'supp references')
print('cited keys:', order)
