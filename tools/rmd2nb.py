#!/usr/bin/env python3
"""Rebuild a Module 0/1 notebook (.ipynb, R kernel) from its .Rmd twin.

The .Rmd is the source; students run the .ipynb in JupyterLab. Edit the .Rmd,
then run:  python3 tools/rmd2nb.py Module1_16S/M1_S1_reads_to_ASVs.Rmd
The YAML header and the knitr setup chunk are dropped; title/subtitle become
the first markdown cell. Every ```{r ...} chunk becomes a code cell.
"""
import json, re, sys, uuid

def convert(path):
    text = open(path).read()
    title = subtitle = ''
    m = re.match(r'---\n(.*?)\n---\n', text, flags=re.S)
    if m:
        hdr = m.group(1)
        t = re.search(r'^title:\s*"(.*)"', hdr, flags=re.M)
        s = re.search(r'^subtitle:\s*"(.*)"', hdr, flags=re.M)
        title, subtitle = (t.group(1) if t else ''), (s.group(1) if s else '')
        text = text[m.end():]
    text = re.sub(r'```\{r setup[^}]*\}\n.*?\n```\n?', '', text, count=1, flags=re.S)
    cells = [('markdown', f'# {title}\n### {subtitle}\n')] if title else []
    pos = 0
    for m in re.finditer(r'```\{r[^}]*\}\n(.*?)\n```', text, flags=re.S):
        md = text[pos:m.start()].strip('\n')
        if md.strip():
            cells.append(('markdown', md))
        cells.append(('code', m.group(1)))
        pos = m.end()
    tail = text[pos:].strip('\n')
    if tail.strip():
        cells.append(('markdown', tail))
    nb = {'cells': [], 'nbformat': 4, 'nbformat_minor': 5,
          'metadata': {'kernelspec': {'display_name': 'R', 'language': 'R', 'name': 'ir'},
                       'language_info': {'name': 'R'}}}
    for kind, src in cells:
        cell = {'cell_type': kind, 'id': uuid.uuid4().hex[:8], 'metadata': {}, 'source': src}
        if kind == 'code':
            cell.update(execution_count=None, outputs=[])
        nb['cells'].append(cell)
    out = path[:-4] + '.ipynb'
    with open(out, 'w') as fh:
        json.dump(nb, fh, indent=1, ensure_ascii=False)
        fh.write('\n')
    print(f'{out}: {len(nb["cells"])} cells')

for p in sys.argv[1:]:
    convert(p)
