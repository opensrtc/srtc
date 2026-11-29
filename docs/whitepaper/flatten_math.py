#!/usr/bin/env python3
"""Replace MathML in Typst's HTML export with plain inline HTML.

Google Docs does not render MathML: an imported <math> element arrives empty or
as run-together glyphs. The paper's maths is almost all inline and simple — π,
superscripted units, a few fractions — so it reads correctly as italic-free text
with <sup>/<sub>. Display equations are kept on their own line.

    python3 flatten_math.py in.html out.html
"""
import re
import sys
import xml.etree.ElementTree as ET

MATHML = "{http://www.w3.org/1998/Math/MathML}"


def local(tag):
    return tag.split("}", 1)[-1]


def render(el):
    tag = local(el.tag)
    kids = list(el)
    text = (el.text or "").strip() if tag in ("mi", "mn", "mo", "mtext", "ms") else ""
    if tag in ("mi", "mn", "mo", "mtext", "ms"):
        return escape(text)
    if tag == "mspace":
        return " "
    if tag == "msup" and len(kids) == 2:
        return f"{render(kids[0])}<sup>{render(kids[1])}</sup>"
    if tag == "msub" and len(kids) == 2:
        return f"{render(kids[0])}<sub>{render(kids[1])}</sub>"
    if tag == "msubsup" and len(kids) == 3:
        return f"{render(kids[0])}<sub>{render(kids[1])}</sub><sup>{render(kids[2])}</sup>"
    if tag == "mfrac" and len(kids) == 2:
        return f"({render(kids[0])})/({render(kids[1])})"
    if tag == "msqrt":
        return "√(" + "".join(render(k) for k in kids) + ")"
    if tag in ("mover", "munder", "munderover") and kids:
        return "".join(render(k) for k in kids)
    return "".join(render(k) for k in kids)


def escape(s):
    return s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")


def flatten(match):
    frag = match.group(0)
    block = 'display="block"' in frag
    try:
        root = ET.fromstring(frag.replace("<math", f'<math xmlns="{MATHML[1:-1]}"', 1)
                             if "xmlns" not in frag else frag)
        out = render(root)
    except ET.ParseError:
        out = escape(re.sub(r"<[^>]+>", "", frag))
    return f"<p>{out}</p>" if block else out


def main():
    src, dst = sys.argv[1], sys.argv[2]
    html = open(src, encoding="utf-8").read()
    n = len(re.findall(r"<math[ >]", html))
    html = re.sub(r"<math\b.*?</math>", flatten, html, flags=re.S)
    open(dst, "w", encoding="utf-8").write(html)
    print(f"flattened {n} math elements -> {dst}")


if __name__ == "__main__":
    main()
