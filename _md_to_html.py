"""Convert the RC methodology markdown to a self-contained HTML file with MathJax rendering."""
import sys
sys.stdout = __import__('io').TextIOWrapper(sys.stdout.buffer, encoding='utf-8')
import re

md_path = r'C:\Users\lenovo-pc\Desktop\rc电路转化.md'
html_path = r'C:\Users\lenovo-pc\Desktop\rc电路转化.html'

with open(md_path, 'r', encoding='utf-8') as f:
    md = f.read()

# ── Convert markdown to HTML ──

def convert_md_to_html(text):
    lines = text.split('\n')
    out = []
    in_table = False
    in_thead = False
    table_rows = []

    for line in lines:
        # Display math $$...$$ (may span lines)
        line = re.sub(r'\$\$\s*(.+?)\s*\$\$', r'<div class="equation">\1</div>', line)

        # Inline math $...$
        line = re.sub(r'\$(.+?)\$', r'\\(\1\\)', line)

        # Headings
        if line.startswith('# '):
            if in_table:
                out.append(flush_table(table_rows))
                table_rows = []
                in_table = False
            out.append(f'<h1>{line[2:]}</h1>')
        elif line.startswith('## '):
            if in_table:
                out.append(flush_table(table_rows))
                table_rows = []
                in_table = False
            out.append(f'<h2>{line[3:]}</h2>')
        elif line.startswith('### '):
            if in_table:
                out.append(flush_table(table_rows))
                table_rows = []
                in_table = False
            out.append(f'<h3>{line[4:]}</h3>')

        # Blockquote
        elif line.startswith('> '):
            out.append(f'<blockquote>{convert_inline(line[2:])}</blockquote>')

        # Table separator
        elif re.match(r'^\|[\s\-:|]+\|$', line):
            in_thead = True
            continue

        # Table row
        elif line.startswith('|'):
            cells = [c.strip() for c in line.split('|')[1:-1]]
            if in_thead:
                # skip separator row
                in_thead = False
            else:
                table_rows.append(cells)
            in_table = True

        # Horizontal rule
        elif line.strip() == '---':
            if in_table:
                out.append(flush_table(table_rows))
                table_rows = []
                in_table = False
            out.append('<hr>')

        # Empty line
        elif not line.strip():
            if in_table:
                out.append(flush_table(table_rows))
                table_rows = []
                in_table = False

        # Normal paragraph
        else:
            if in_table:
                out.append(flush_table(table_rows))
                table_rows = []
                in_table = False
            out.append(f'<p>{convert_inline(line)}</p>')

    if in_table and table_rows:
        out.append(flush_table(table_rows))

    return '\n'.join(out)


def convert_inline(text):
    """Convert inline markdown: bold, italic."""
    text = re.sub(r'\*\*\*(.+?)\*\*\*', r'<strong><em>\1</em></strong>', text)
    text = re.sub(r'\*\*(.+?)\*\*', r'<strong>\1</strong>', text)
    text = re.sub(r'\*(.+?)\*', r'<em>\1</em>', text)
    return text


def flush_table(rows):
    if not rows:
        return ''
    html = '<table>\n'
    for i, row in enumerate(rows):
        tag = 'th' if i == 0 else 'td'
        html += '<tr>\n'
        for cell in row:
            html += f'  <{tag}>{convert_inline(cell)}</{tag}>\n'
        html += '</tr>\n'
    html += '</table>'
    return html


body = convert_md_to_html(md)

# ── Wrap in full HTML with MathJax + CSS ──
html = f'''<!DOCTYPE html>
<html lang="zh-CN">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>RC电路转换思路</title>
<script>
MathJax = {{
  tex: {{
    inlineMath: [['\\\\(', '\\\\)']],
    displayMath: [['<div class="equation">', '</div>']],
    processEscapes: true,
  }},
  options: {{
    ignoreHtmlClass: 'no-math',
    processHtmlClass: 'equation|math',
  }},
}};
</script>
<script id="MathJax-script" async src="https://cdn.jsdelivr.net/npm/mathjax@3/es5/tex-chtml.js"></script>
<style>
  body {{
    max-width: 820px;
    margin: 40px auto;
    padding: 0 24px;
    font-family: "Times New Roman", "宋体", serif;
    font-size: 16px;
    line-height: 1.8;
    color: #222;
    background: #fff;
  }}
  h1 {{
    font-size: 22px;
    font-family: "黑体", "Microsoft YaHei", sans-serif;
    border-bottom: 2px solid #333;
    padding-bottom: 6px;
    margin-top: 36px;
  }}
  h2 {{
    font-size: 18px;
    font-family: "黑体", "Microsoft YaHei", sans-serif;
    margin-top: 28px;
    color: #333;
  }}
  h3 {{
    font-size: 16px;
    font-family: "黑体", "Microsoft YaHei", sans-serif;
    margin-top: 20px;
    color: #444;
  }}
  .equation {{
    margin: 16px 0;
    text-align: center;
    font-size: 17px;
  }}
  table {{
    border-collapse: collapse;
    width: 100%;
    margin: 12px 0 20px 0;
  }}
  th, td {{
    border: 1px solid #999;
    padding: 6px 10px;
    text-align: left;
    font-size: 14px;
  }}
  th {{
    background: #f0f0f0;
    font-weight: bold;
  }}
  blockquote {{
    border-left: 3px solid #bbb;
    margin: 12px 0;
    padding: 4px 16px;
    color: #555;
    font-size: 14px;
    background: #fafafa;
  }}
  hr {{
    border: none;
    border-top: 1px solid #ddd;
    margin: 28px 0;
  }}
  p {{
    text-indent: 2em;
    margin: 6px 0;
  }}
  p:first-of-type {{
    text-indent: 0;
  }}
  h2 + p, h3 + p, hr + p, blockquote + p {{
    text-indent: 0;
  }}
</style>
</head>
<body>
{body}
</body>
</html>'''

with open(html_path, 'w', encoding='utf-8') as f:
    f.write(html)

print(f'HTML saved: {html_path}')
