# -*- coding: utf-8 -*-
"""Build the iMetaOmics Correspondence .docx (TNR, line numbers, embedded figures).
Markup: {cite keys} -> [n] by first appearance; ~{...} italic; ^{...} superscript."""
import json, re, os
from docx import Document
from docx.shared import Pt, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

import manuscript_text_corr as mt

FIG_DIR = '/workspace/figures_corr'
OUT = '/workspace/manuscript_LDG_iMetaOmics_correspondence.docx'

order = []
def cite_num(key):
    if key not in mt.REFERENCES:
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
ln = OxmlElement('w:lnNumType')
ln.set(qn('w:countBy'), '1'); ln.set(qn('w:start'), '0')
ln.set(qn('w:distance'), '240'); ln.set(qn('w:restart'), 'continuous')
sec._sectPr.append(ln)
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
    """Add runs to paragraph p, honoring ^{sup} and ~{italic} markup."""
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

def add_figure(fname, caption):
    doc.add_picture(os.path.join(FIG_DIR, fname), width=Inches(6.5))
    doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
    para(caption, size=10.5, space_after=10, line=1.15)

# ---------- title page ----------
para(mt.TITLE, size=16, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=14, line=1.25)
para('Yu Sun^{1,*}, Rujian He^{2}, Xi Fu^{2,*}', size=13, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=4, line=1.25)
para('^{1} State Key Laboratory of Swine and Poultry Breeding Industry, Guangdong Provincial Key Laboratory for the Development Biology and Environmental Adaptation of Agricultural Organisms, South China Agricultural University, Guangzhou 510642, China.', size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=2, line=1.15)
para('^{2} Guangdong-Hong Kong-Macao Joint Laboratory for Contaminants Exposure and Health, School of Public Health, Guangdong Pharmaceutical University, Guangzhou 510006, China.', size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=2, line=1.15)
para('^{*}Correspondence: fuxi@gdpu.edu.cn (Xi Fu), sunyu@scau.edu.cn (Yu Sun)', size=10.5, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=16, line=1.15)

# ---------- graphical abstract (figure above text; no abstract in Correspondence) ----------
doc.add_picture(os.path.join(FIG_DIR, mt.GA_FIG), width=Inches(4.5))
doc.paragraphs[-1].alignment = WD_ALIGN_PARAGRAPH.CENTER
ga = doc.add_paragraph()
ga.paragraph_format.space_after = Pt(10)
ga.paragraph_format.line_spacing = 1.15
rich_into(ga, render_citations(mt.GA_TEXT), 11.5)
doc.add_page_break()

# ---------- body ----------
for kind, val in mt.BODY:
    if kind == 'h1':
        para(val, size=14, bold=True, space_after=8, line=1.25)
    elif kind == 'h2':
        if val.isupper():  # declarations headings
            para(val, size=12, bold=True, space_after=4, line=1.25)
        else:
            para(val, size=12.5, bold=True, italic=True, space_after=6, line=1.25)
    elif kind == 'salut':
        para(val, size=12, space_after=8)
    elif kind == 'p':
        para(render_citations(val), size=12, space_after=8)
    elif kind == 'fig':
        add_figure(*val)

# ---------- references ----------
doc.add_page_break()
para('References', size=14, bold=True, space_after=8, line=1.25)
for i, key in enumerate(order, 1):
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.line_spacing = 1.15
    p.paragraph_format.left_indent = Inches(0.4)
    p.paragraph_format.first_line_indent = Inches(-0.4)
    r = p.add_run(f'{i}. {mt.REFERENCES[key]}')
    r.font.name = 'Times New Roman'; r.font.size = Pt(10.5)

doc.save(OUT)

# ---------- word count (GA text + body narrative + figure captions; excludes declarations/refs) ----------
def words(s):
    s = re.sub(r'\{[a-z0-9_,]+\}', '', s)
    s = TOKEN.sub(lambda m: m.group(0)[2:-1], s)
    return len(s.split())

n_ga = words(mt.GA_TEXT)
in_decl = False
n_body, n_cap = 0, 0
for kind, val in mt.BODY:
    if kind == 'h2' and val == 'AUTHOR CONTRIBUTIONS':
        in_decl = True
    if in_decl:
        continue
    if kind in ('p', 'salut'):
        n_body += words(val)
    elif kind == 'fig':
        n_cap += words(val[1])
print('saved', OUT, os.path.getsize(OUT), 'bytes;', len(order), 'references')
print(f'words: GA text {n_ga}, body {n_body}, captions {n_cap}, total {n_ga + n_body + n_cap}')
print('cited keys:', order)
