#!/usr/bin/env python3
"""Render paper.md to PDF in the v3.3 style (Markdown -> HTML -> headless Chrome)."""
import re, html, sys, subprocess, os
src, out = sys.argv[1], sys.argv[2]
base = os.path.dirname(os.path.abspath(src))
footer = sys.argv[3] if len(sys.argv) > 3 else ''

def math(s):
    s = s.replace(r'\text{', '{').replace(r'\mathrm{', '{').replace(r'\%', '%').replace(r'\to', '→')
    def grp(m):
        return m.group(1)
    s = re.sub(r'\^\{([^{}]*)\}', r'<sup>\1</sup>', s)
    s = re.sub(r'_\{([^{}]*)\}', r'<sub>\1</sub>', s)
    s = re.sub(r'\^(\S)', r'<sup>\1</sup>', s)
    s = re.sub(r'_(\S)', r'<sub>\1</sub>', s)
    for a,b in [(r'\le','≤'),(r'\ge','≥'),(r'\times','×'),(r'\mu','μ'),(r'\pi','π'),(r'\pm','±'),(r'\rho','ρ'),(r'\sim','~'),(r'\text','')]:
        s = s.replace(a,b)
    s = re.sub(r'\\[,;! ]', ' ', s)
    s = s.replace('{', '').replace('}', '')
    return s

def inline(t):
    t = html.escape(t, quote=False)
    codes = []
    def savecode(m):
        codes.append(m.group(1)); return f'\x00{len(codes)-1}\x00'
    t = re.sub(r'`([^`]+)`', savecode, t)
    maths = []
    def savemath(m):
        maths.append(math(m.group(1))); return f'\x01{len(maths)-1}\x01'
    t = re.sub(r'\$([^$]+)\$', savemath, t)
    t = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', t)
    t = re.sub(r'(?<![\w*])\*([^*]+)\*(?![\w*])', r'<em>\1</em>', t)
    t = re.sub(r'\x01(\d+)\x01', lambda m: '<span class="math">'+maths[int(m.group(1))]+'</span>', t)
    t = re.sub(r'\x00(\d+)\x00', lambda m: '<code>'+codes[int(m.group(1))]+'</code>', t)
    t = re.sub(r'(https?://[^\s<)]+)', r'<a href="\1">\1</a>', t)
    return t

lines = open(src, encoding='utf-8').read().split('\n')
head, body = [], []
cur = head
refs = False
i = 0
out_parts_head, out_parts_body, out_parts_refs = [], [], []
mode = 'head'
parts = {'head': out_parts_head, 'body': out_parts_body, 'refs': out_parts_refs}
while i < len(lines):
    L = lines[i]
    s = L.strip()
    if not s:
        i += 1; continue
    if s.startswith('# '):
        parts[mode].append('<h1>'+inline(s[2:])+'</h1>'); i += 1; continue
    if s.startswith('## '):
        title = s[3:]
        if title.startswith('1. Introduction'):
            mode = 'body'
        if title.startswith('6. References'):
            mode = 'refs'; refs = True
            parts[mode].append('<h2 class="refs">'+inline(title)+'</h2>'); i += 1; continue
        cls = ' class="abstract"' if title == 'Abstract' else ''
        label = 'ABSTRACT' if title == 'Abstract' else title
        parts[mode].append(f'<h2{cls}>'+inline(label)+'</h2>'); i += 1; continue
    if s.startswith('### '):
        parts[mode].append('<h3>'+inline(s[4:])+'</h3>'); i += 1; continue
    if s == '---':
        parts[mode].append('<hr>'); i += 1; continue
    m = re.match(r'!\[(.*?)\]\((.*?)\)', s)
    if m:
        p = os.path.normpath(os.path.join(base, m.group(2)))
        parts[mode].append(f'<figure><img src="file://{p}" alt="{html.escape(m.group(1))}"></figure>'); i += 1; continue
    if s.startswith('|'):
        rows = []
        while i < len(lines) and lines[i].strip().startswith('|'):
            rows.append(lines[i].strip()); i += 1
        cells = [[c.strip() for c in r.strip('|').split('|')] for r in rows]
        aligns = []
        for c in cells[1]:
            aligns.append('right' if c.endswith(':') and not c.startswith(':') else ('center' if c.startswith(':') and c.endswith(':') else 'left'))
        t = ['<table><thead><tr>'] + [f'<th style="text-align:{a}">{inline(c)}</th>' for c,a in zip(cells[0], aligns)] + ['</tr></thead><tbody>']
        for r in cells[2:]:
            t.append('<tr>' + ''.join(f'<td style="text-align:{a}">{inline(c)}</td>' for c,a in zip(r, aligns)) + '</tr>')
        t.append('</tbody></table>')
        parts[mode].append(''.join(t)); continue
    if s.startswith('> '):
        ql = []
        while i < len(lines) and lines[i].strip().startswith('>'):
            ql.append(lines[i].strip()[1:].strip()); i += 1
        paras = [x for x in ql if x]
        parts[mode].append('<blockquote>'+''.join('<p>'+inline(x)+'</p>' for x in paras)+'</blockquote>'); continue
    if s.startswith('- '):
        items = []
        while i < len(lines) and lines[i].strip().startswith('- '):
            items.append('<li>'+inline(lines[i].strip()[2:])+'</li>'); i += 1
        parts[mode].append('<ul>'+''.join(items)+'</ul>'); continue
    if re.match(r'\d+\.\s', s):
        items = []
        start = int(s.split('.')[0])
        while i < len(lines) and re.match(r'\d+\.\s', lines[i].strip()):
            items.append('<li>'+inline(re.sub(r'^\d+\.\s+', '', lines[i].strip()))+'</li>'); i += 1
        cls = ' class="reflist"' if refs else ''
        parts[mode].append(f'<ol{cls} start="{start}">'+''.join(items)+'</ol>'); continue
    # paragraph (single line paragraphs in this manuscript)
    cls = ''
    if s.startswith('*Figure') or s.startswith('*Table'):
        cls = ' class="caption"'
    elif mode == 'head' and s.startswith('**'):
        cls = ' class="meta"'
    parts[mode].append(f'<p{cls}>'+inline(s)+'</p>'); i += 1

css = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'style.css')).read()
hh = ''.join(out_parts_head)
import re as _re
hh = _re.sub(r'</p>\s*<p class="meta">', ' &nbsp;|&nbsp; ', hh)
doc = f'''<!DOCTYPE html><html><head><meta charset="utf-8"><title>{html.escape(lines[0][2:])}</title><style>{css}</style></head><body>
<div class="front">{hh}</div>
<div class="cols">{''.join(out_parts_body)}</div>
<div class="refs">{''.join(out_parts_refs)}</div>
</body></html>'''
hp = out.replace('.pdf', '.html')
open(hp, 'w', encoding='utf-8').write(doc)
