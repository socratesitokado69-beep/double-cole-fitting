"""Convert Word document to Markdown."""
import sys, os
sys.stdout = __import__('io').TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
from docx import Document

INPUT = r'C:\Users\lenovo-pc\Desktop\rc电路转化.docx'
OUTPUT = r'C:\Users\lenovo-pc\Desktop\rc电路转化.md'

doc = Document(INPUT)
lines = []

def collapse_runs(runs):
    """Merge adjacent runs with identical formatting to avoid doubled ** markers."""
    merged = []
    for run in runs:
        t = run.text
        if not t:
            continue
        b = run.bold
        i = run.italic
        if merged and merged[-1]['bold'] == b and merged[-1]['italic'] == i:
            merged[-1]['text'] += t
        else:
            merged.append({'text': t, 'bold': b, 'italic': i})
    return merged


for p in doc.paragraphs:
    text = p.text.strip()
    if not text:
        lines.append('')
        continue

    style = p.style.name if p.style else ''

    # Detect heading level
    if style.startswith('Heading'):
        level = int(style.replace('Heading ', ''))
        lines.append('#' * level + ' ' + text)
    elif style == 'Title':
        lines.append('# ' + text)
    else:
        result = ''
        for chunk in collapse_runs(p.runs):
            t = chunk['text']
            if chunk['bold'] and chunk['italic']:
                t = f'***{t}***'
            elif chunk['bold']:
                t = f'**{t}**'
            elif chunk['italic']:
                t = f'*{t}*'
            result += t
        lines.append(result)

# Tables
for table in doc.tables:
    lines.append('')
    for ri, row in enumerate(table.rows):
        cells = [cell.text.replace('\n', ' ').strip() for cell in row.cells]
        lines.append('| ' + ' | '.join(cells) + ' |')
        if ri == 0:
            lines.append('| ' + ' | '.join(['---'] * len(cells)) + ' |')
    lines.append('')

content = '\n'.join(lines)

# Remove excessive blank lines
import re
content = re.sub(r'\n{3,}', '\n\n', content)

with open(OUTPUT, 'w', encoding='utf-8') as f:
    f.write(content)

print(f'Markdown saved: {OUTPUT}')
print(f'Lines: {len(lines)}, Tables: {len(doc.tables)}')
