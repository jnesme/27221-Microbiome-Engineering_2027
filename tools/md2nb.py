#!/usr/bin/env python3
"""Rebuild a copy-paste reference notebook (.ipynb, bash kernel) from its .md twin.

The Module 2 notebooks are kept in two forms with the same content. Edit the
.md, then run:  python3 tools/md2nb.py Module2_MetaG/M2_S1_reads_to_contigsDB.md
Every ```bash fenced block becomes a code cell; everything else a markdown cell.
"""
import json, re, sys, uuid

def convert(md_path):
    text = open(md_path).read()
    cells, pos = [], 0
    for m in re.finditer(r'```bash\n(.*?)\n```', text, flags=re.S):
        md = text[pos:m.start()].strip('\n')
        if md.strip():
            cells.append(('markdown', md))
        cells.append(('code', m.group(1)))
        pos = m.end()
    tail = text[pos:].strip('\n')
    if tail.strip():
        cells.append(('markdown', tail))
    nb = {'cells': [], 'nbformat': 4, 'nbformat_minor': 5,
          'metadata': {'kernelspec': {'display_name': 'Bash', 'language': 'bash', 'name': 'bash'},
                       'language_info': {'codemirror_mode': 'shell', 'file_extension': '.sh',
                                         'mimetype': 'text/x-sh', 'name': 'bash', 'pygments_lexer': 'bash'}}}
    for kind, src in cells:
        cell = {'cell_type': kind, 'id': uuid.uuid4().hex[:8], 'metadata': {}, 'source': src}
        if kind == 'code':
            cell.update(execution_count=None, outputs=[])
        nb['cells'].append(cell)
    out = md_path[:-3] + '.ipynb'
    json.dump(nb, open(out, 'w'), indent=1, ensure_ascii=False)
    open(out, 'a').write('\n')
    print(f'{out}: {len(nb["cells"])} cells')

for p in sys.argv[1:]:
    convert(p)
