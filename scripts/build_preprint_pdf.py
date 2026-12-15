#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Typeset README.md and README.zh-CN.md as the two web PDFs.

    python3 scripts/build_preprint_pdf.py            # both languages
    python3 scripts/build_preprint_pdf.py en         # one language

Run it from the repository root. It needs XeLaTeX (the TeX Live `xelatex`
binary) and the Arial Unicode MS font, which carries both the Latin and the
CJK coverage the two documents need.

The Markdown is the source of truth: every heading, paragraph, figure and
caption in the PDF comes from the README, so the two never drift apart. The
script understands the subset of Markdown those two files use and nothing
more; it stops with an error rather than guessing.
"""

import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "assets", "publication", "six-figures")
BUILD = os.path.join(ROOT, ".build-pdf")
REPO_BLOB = "https://github.com/XX-114514/Pancancer_log/blob/main/"

LANGS = {
    "en": {"src": "README.md", "pdf": "Atlas-EN-web.pdf", "cjk": False},
    "zh": {"src": "README.zh-CN.md", "pdf": "Atlas-ZH-web.pdf", "cjk": True},
}

# Palette shared with the figure scripts in assets/publication/six-figures/code.
INK = "15303F"      # title and lead-ins
TEAL = "0E8A7D"     # section headings, running head
BODY = "2E4552"     # running text
MUTED = "8A98A2"    # separators, footer
RULE = "D6DDE2"

# Major divisions that start on a fresh page; this also flushes any float
# still waiting, so a figure never drifts out of its own section.
BREAK_BEFORE = {
    "Methods", "Extended data and sensitivity analyses", "Selected references",
    "Supplementary figures", "Data and code availability",
    "\u65b9\u6cd5", "\u6269\u5c55\u6570\u636e\u4e0e\u654f\u611f\u6027\u5206\u6790", "\u53c2\u8003\u6587\u732e\u9009\u5f55", "\u8865\u5145\u56fe",
    "\u6570\u636e\u4e0e\u4ee3\u7801\u53ef\u5f97\u6027",
}

# The citation strings carry long unbreakable runs (page ranges, DOIs), so
# this one section is set ragged rather than justified.
SLOPPY = {"Selected references", "参考文献选录"}

MONTHS = ["JAN", "FEB", "MAR", "APR", "MAY", "JUN",
          "JUL", "AUG", "SEP", "OCT", "NOV", "DEC"]
MONTH_NAMES = ["January", "February", "March", "April", "May", "June", "July",
               "August", "September", "October", "November", "December"]


# --------------------------------------------------------------------------
# inline Markdown -> LaTeX
# --------------------------------------------------------------------------

ESCAPES = [
    ("\\", r"\textbackslash{}"),
    ("{", r"\{"), ("}", r"\}"),
    ("$", r"\$"), ("&", r"\&"), ("#", r"\#"),
    ("%", r"\%"), ("_", r"\_"),
    ("^", r"\textasciicircum{}"), ("~", r"\textasciitilde{}"),
]


def esc(text):
    for a, b in ESCAPES:
        text = text.replace(a, b)
    return text


def url_for(target):
    """Resolve a Markdown link target to something a PDF reader can open."""
    if target.startswith("#"):
        return None                       # in-page anchor: keep the words only
    if target.startswith(("http://", "https://", "mailto:")):
        return target
    return REPO_BLOB + target.lstrip("./")


LINK = re.compile(r"\[([^\]]*)\]\(([^)]+)\)")
BOLD = re.compile(r"\*\*(.+?)\*\*", re.S)
CODE = re.compile(r"`([^`]+)`")


def inline(text):
    """Convert one run of Markdown text. Code spans are protected first."""
    guard = []

    def stash(piece):
        guard.append(piece)
        return "\x00%d\x00" % (len(guard) - 1)

    text = CODE.sub(lambda m: stash(r"\texttt{%s}" % esc(m.group(1))), text)

    def link(m):
        label, target = m.group(1), m.group(2)
        href = url_for(target)
        body = inline(label)
        if href is None:
            return stash(body)
        return stash(r"\href{%s}{%s}" % (href.replace("%", r"\%"), body))

    text = LINK.sub(link, text)
    text = BOLD.sub(lambda m: stash(r"\textbf{%s}" % inline(m.group(1))), text)
    text = esc(text)
    text = re.sub(r"\x00(\d+)\x00", lambda m: guard[int(m.group(1))], text)
    return text


# --------------------------------------------------------------------------
# block structure
# --------------------------------------------------------------------------

IMG = re.compile(r"^\[!\[[^\]]*\]\(([^)]+)\)\]\([^)]+\)$")
BARE_IMG = re.compile(r"^!\[[^\]]*\]\(([^)]+)\)$")
CAPTION = re.compile(r"^\*\*(?:Figure|图)\s")


TEXT_W_MM = 166.0        # A4 less the 22 mm side margins
TEXT_H_MM = 203.0        # less the top and bottom margins, head and foot


# Pixel ceilings carried over from the first build of these PDFs: about
# 280 ppi for a main figure at full measure and 210 ppi for the rest.
MAIN_PX = 1900
PLATE_PX = 1400


def image_size(path, max_h=0.74):
    """Display width and height in mm: full measure, shortened if very tall."""
    from PIL import Image
    with Image.open(os.path.join(ROOT, path)) as im:
        w, h = im.size
    ratio = h / w
    width = min(TEXT_W_MM, max_h * TEXT_H_MM / ratio)
    return width, width * ratio


def prepare(path, max_px):
    """Downsample and palette-encode one figure for embedding.

    The figures are drawn far wider than any page needs them; left alone they
    would make each PDF four times its size for no visible gain.
    """
    from PIL import Image
    dst = os.path.join(BUILD, "img",
                       path.replace("/", "_").replace("\\", "_"))
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    src = os.path.join(ROOT, path)
    if os.path.exists(dst) and os.path.getmtime(dst) >= os.path.getmtime(src):
        return os.path.relpath(dst, ROOT)
    with Image.open(src) as im:
        if im.mode in ("RGBA", "LA", "P"):
            flat = Image.new("RGB", im.size, "white")
            im = im.convert("RGBA")
            flat.paste(im, mask=im.split()[-1])
            im = flat
        else:
            im = im.convert("RGB")
        if im.width > max_px:
            im = im.resize((max_px, round(im.height * max_px / im.width)),
                           Image.LANCZOS)
        im.convert("P", palette=Image.ADAPTIVE, colors=256).save(
            dst, optimize=True)
    return os.path.relpath(dst, ROOT)


def parse(src_path):
    """Markdown lines -> a list of (kind, payload) blocks."""
    lines = open(os.path.join(ROOT, src_path), encoding="utf-8").read().split("\n")
    blocks = []
    para = []

    def flush():
        if para:
            blocks.append(("para", " ".join(para).strip()))
            del para[:]

    i = 0
    while i < len(lines):
        raw = lines[i]
        line = raw.strip()
        i += 1

        if not line:
            flush()
            continue
        if line.startswith("<a name=") or line == "</details>":
            flush()
            continue
        if line.startswith("<details"):
            flush()
            continue
        if line.startswith("<summary>"):
            flush()
            blocks.append(("sub", re.sub(r"</?summary>", "", line)))
            continue
        if line.startswith("# "):
            flush()
            blocks.append(("title", line[2:].strip()))
            continue
        if line.startswith("## "):
            flush()
            blocks.append(("sec", line[3:].strip()))
            continue
        if line.startswith("> "):
            flush()
            blocks.append(("note", line[2:].strip()))
            continue
        m = IMG.match(line) or BARE_IMG.match(line)
        if m:
            flush()
            blocks.append(("img", m.group(1)))
            continue
        if line.startswith("- "):
            flush()
            items = [line[2:].strip()]
            while i < len(lines):
                nxt = lines[i].strip()
                if not nxt:
                    i += 1
                    continue
                if nxt.startswith("- "):
                    items.append(nxt[2:].strip())
                    i += 1
                    continue
                break
            blocks.append(("list", items))
            continue
        para.append(line)
    flush()
    return blocks


# --------------------------------------------------------------------------
# preamble
# --------------------------------------------------------------------------

PREAMBLE = r"""\documentclass[11pt,a4paper]{article}
\usepackage{fontspec}
\usepackage[a4paper,top=22mm,bottom=22mm,left=22mm,right=22mm,
            headheight=16pt,headsep=12pt,footskip=22pt]{geometry}
\usepackage{graphicx}
\usepackage{xcolor}
\usepackage{fancyhdr}
\usepackage{titlesec}
\usepackage{enumitem}
\usepackage{needspace}
\usepackage{microtype}
\usepackage[hidelinks]{hyperref}

\definecolor{ink}{HTML}{%(ink)s}
\definecolor{teal}{HTML}{%(teal)s}
\definecolor{body}{HTML}{%(body)s}
\definecolor{muted}{HTML}{%(muted)s}
\definecolor{rulegrey}{HTML}{%(rule)s}

\setmainfont{Arial Unicode MS}[
  BoldFont={Arial Unicode MS}, BoldFeatures={FakeBold=2.0},
  ItalicFont={Arial Unicode MS}, ItalicFeatures={FakeSlant=0.18},
  BoldItalicFont={Arial Unicode MS},
  BoldItalicFeatures={FakeBold=2.0, FakeSlant=0.18}]
%(cjk)s

\hypersetup{pdftitle={%(pdftitle)s}, pdfauthor={%(pdfauthor)s},
            colorlinks=true, allcolors=teal, urlcolor=teal}

\color{body}
\raggedbottom
\linespread{1.16}
\renewcommand{\topfraction}{0.96}
\renewcommand{\bottomfraction}{0.80}
\renewcommand{\textfraction}{0.04}
\renewcommand{\floatpagefraction}{0.70}
\setlength{\intextsep}{10pt}
\setlength{\textfloatsep}{12pt}
\setlength{\parindent}{0pt}
\setlength{\parskip}{6pt}
\tolerance=1800
\setlength{\emergencystretch}{2em}
\newcommand{\normalpar}{\tolerance=1800 \emergencystretch=2em}
\newcommand{\loosepar}{\tolerance=9999 \emergencystretch=4em}

\titleformat{\section}{\color{teal}\bfseries\large}{}{0pt}{}
\titlespacing*{\section}{0pt}{16pt}{6pt}
\titleformat{\subsection}{\color{ink}\bfseries\normalsize}{}{0pt}{}
\titlespacing*{\subsection}{0pt}{14pt}{4pt}

\renewcommand{\headrulewidth}{0.4pt}
\renewcommand{\footrulewidth}{0.4pt}
\renewcommand{\headrule}{\color{rulegrey}\hrule height \headrulewidth}
\renewcommand{\footrule}{\color{rulegrey}\hrule height \footrulewidth}
\pagestyle{fancy}
\fancyhf{}
\fancyhead[L]{\footnotesize\color{teal}\textbf{PAN-CANCER ATLAS}%%
  \ \ {\color{muted}/}\ \ \textbf{%(headdate)s}}
\fancyhead[R]{\footnotesize\color{muted}%(headright)s}
\fancyfoot[L]{\footnotesize\color{muted}Xiong, Wang \& Cai\ \ /\ \ %(footmid)s}
\fancyfoot[R]{\footnotesize\color{ink}\textbf{\thepage}}

\makeatletter
\newcommand{\floatbarrier}{\par\ifx\@deferlist\@empty\else\clearpage\fi}
\makeatother
\newcommand{\figcap}[1]{{\small\color{body}#1\par}}
\newcommand{\sep}{{\color{muted}\ \ /\ \ }}

\begin{document}
"""

CJK_SETUP = r"""\XeTeXlinebreaklocale "zh"
\XeTeXlinebreakskip = 0pt plus 0.1pt minus 0.01pt"""


def render(lang):
    spec = LANGS[lang]
    blocks = parse(spec["src"])

    # --- front matter: title, byline, the working-draft note ---------------
    title = next(p for k, p in blocks if k == "title")
    byline = next(p for k, p in blocks if k == "para" and p.startswith("**"))
    note = next((p for k, p in blocks if k == "note"), None)

    en_byline = open(os.path.join(ROOT, "README.md"),
                     encoding="utf-8").read().split("\n")[4]
    m = re.search(r"(\d{1,2})\s+(%s)\s+(\d{4})" % "|".join(MONTH_NAMES), en_byline)
    if not m:
        sys.exit("cannot read the date from the English by-line")
    headdate = "%s %s %s" % (m.group(1),
                             MONTHS[MONTH_NAMES.index(m.group(2))],
                             m.group(3))

    out = [PREAMBLE % {
        "ink": INK, "teal": TEAL, "body": BODY, "muted": MUTED, "rule": RULE,
        "cjk": CJK_SETUP if spec["cjk"] else "",
        "pdftitle": title.replace("\\", " "),
        "pdfauthor": "Xin Xiong, Kun Wang, Haoyang Cai",
        "headdate": headdate,
        "headright": "Working preprint",
        "footmid": "Pan-cancer cell states",
    }]

    out.append(r"{\color{ink}\bfseries\fontsize{19pt}{24pt}\selectfont"
               r"\raggedright %s\par}" % inline(title))
    out.append(r"\vspace{6pt}")
    # the language switcher and the PDF links in the by-line are web-only
    parts = [p.strip() for p in byline.replace("　", " ").split("·")]
    parts = [p for p in parts if p and "](README" not in p]
    out.append(r"{\small\raggedright %s\par}"
               % inline(" · ".join(parts)))
    if note:
        out.append(r"\vspace{8pt}{\color{rulegrey}\hrule height 0.4pt}"
                   r"\vspace{6pt}")
        out.append(r"{\small\color{muted} %s\par}" % inline(note))
        out.append(r"\vspace{4pt}{\color{rulegrey}\hrule height 0.4pt}")
    out.append(r"\vspace{6pt}")
    skip_caption = set()
    sloppy_on = False

    # --- body --------------------------------------------------------------
    skip_nav = True
    for pos, (kind, payload) in enumerate(blocks):
        nxt = blocks[pos + 1] if pos + 1 < len(blocks) else ("", "")
        if kind in ("title", "note"):
            continue
        if kind == "para" and payload is byline:
            continue
        if skip_nav and kind == "para":
            # the two navigation lines under the by-line are web-only
            if payload.startswith("[PDF ") or re.match(r"^\[[^\]]+\]\(#", payload):
                continue
        if kind == "sec":
            skip_nav = False
            if payload in BREAK_BEFORE:
                out.append(r"\clearpage")
            else:
                out.append(r"\floatbarrier")
            out.append(r"\normalpar")
            sloppy_on = payload in SLOPPY
            out.append(r"\section*{%s}" % inline(payload))
            if sloppy_on:
                out.append(r"\loosepar")
        elif kind == "sub":
            # keep a heading with the figure that belongs to it
            if nxt[0] == "img":
                out.append(r"\needspace{%.0fmm}"
                           % min(0.80 * TEXT_H_MM, image_size(nxt[1])[1] + 18))
            out.append(r"\subsection*{%s}" % inline(payload))
        elif kind == "img":
            w, h = image_size(payload)
            main = nxt[0] == "para" and CAPTION.match(nxt[1])
            art = (r"{\centering\includegraphics[width=%.1fmm]{%s}\par}"
                   % (w, prepare(payload, MAIN_PX if main else PLATE_PX)))
            if main:
                # a numbered main figure: float it with its caption
                out.append(r"\begin{figure}[!ht]%s\par\vspace{4pt}"
                           r"\figcap{%s}\end{figure}"
                           % (art, inline(nxt[1])))
                skip_caption.add(pos + 1)
            else:
                out.append(r"\vspace{4pt}\begin{center}%s\end{center}" % art)
        elif kind == "list":
            out.append(r"\begin{itemize}[leftmargin=14pt,itemsep=2pt,topsep=2pt]")
            out += [r"  \item %s" % inline(it) for it in payload]
            out.append(r"\end{itemize}")
        elif kind == "para":
            if payload == "[↑ Contents](#top)":
                continue
            if pos in skip_caption:
                continue
            if CAPTION.match(payload):
                out.append(r"\figcap{%s}" % inline(payload))
            else:
                out.append(inline(payload))
        out.append("")

    out.append(r"\end{document}")
    return "\n".join(out)


def build(lang):
    spec = LANGS[lang]
    os.makedirs(BUILD, exist_ok=True)
    stem = "atlas-" + lang
    tex = os.path.join(BUILD, stem + ".tex")
    open(tex, "w", encoding="utf-8").write(render(lang))

    for _ in range(2):                      # second pass settles the page refs
        r = subprocess.run(
            ["xelatex", "-interaction=nonstopmode", "-halt-on-error",
             "-output-directory", BUILD, tex],
            cwd=ROOT, capture_output=True, text=True)
        if r.returncode != 0:
            tail = [l for l in r.stdout.split("\n") if l.startswith("!")][:6]
            sys.exit("xelatex failed for %s:\n%s" % (lang, "\n".join(tail) or r.stdout[-2000:]))

    shutil.copy(os.path.join(BUILD, stem + ".pdf"),
                os.path.join(OUT, spec["pdf"]))
    pages = subprocess.run(["pdfinfo", os.path.join(OUT, spec["pdf"])],
                           capture_output=True, text=True).stdout
    pages = re.search(r"Pages:\s+(\d+)", pages)
    print("wrote %s (%s pages)" % (spec["pdf"], pages.group(1) if pages else "?"))


if __name__ == "__main__":
    which = sys.argv[1:] or ["en", "zh"]
    for lang in which:
        if lang not in LANGS:
            sys.exit("unknown language: " + lang)
        build(lang)
