"""Generate the notebooks (notebooks/*.ipynb) from their sources (source/notebooks/*.nbsrc).

    python tools/make_course.py

Current phase: the repository is the COMPLETE course project. The C++/CMake files at the top level
are edited directly; every gap is marked like this:

    // TODO (gap N): what the student has to do
    // ===== BEGIN SOLUTION (gap N) =====
    ... reference code ...
    // ===== END SOLUTION (gap N) =====

The gap-filled student version is derived from these markers later.

Notebook source format: cells start with "%% md" or "%% code", optionally followed by
"solution" or "student" (cell only in that version; the notebooks are generated in the
solution version for now). {{BOOTSTRAP}} is the standard first code cell. In cells, a
"BEGIN SOLUTION" ... "END SOLUTION" block is kept in the solution; lines starting with
"//S " or "#S " are student-only.
"""
import pathlib
import re

import nbformat as nbf

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC_NB = ROOT / "source" / "notebooks"

BOOTSTRAP = r'''# Run this cell first: it moves to the top folder of the project, where all commands are run.
import os, sys, pathlib
root = pathlib.Path.cwd()
while not (root / "CMakeLists.txt").exists() and root != root.parent:
    root = root.parent
os.chdir(root)
sys.path.insert(0, str(root / "notebooks"))
from helpers import load_csv, check
print("working in", root)'''

STUDENT_LINE = re.compile(r"^(\s*)(//S|#S) ?(.*)$")


def transform(text, flavor):
    out, skipping = [], False
    for line in text.split("\n"):
        if "BEGIN SOLUTION" in line:
            skipping = flavor == "student"
            continue
        if "END SOLUTION" in line:
            skipping = False
            continue
        if skipping:
            continue
        m = STUDENT_LINE.match(line)
        if m:
            if flavor == "student":
                out.append(m.group(1) + m.group(3))
            continue
        out.append(line)
    return "\n".join(out)


FILE_REF = re.compile(r"(?<![\[/])`((?:include|apps|basics|notebooks)/[\w./-]+\.(?:hpp|cpp|txt|py))`(?!\]|\()")


def linkify(text):
    """Turn `include/rk/x.hpp` etc. into clickable links that open the file in the editor."""
    def repl(m):
        rel = m.group(1)
        return f"[`{rel}`](../{rel})" if (ROOT / rel).exists() else m.group(0)
    out, in_fence = [], False
    for line in text.split("\n"):
        if line.startswith("```"):
            in_fence = not in_fence
        out.append(line if in_fence else FILE_REF.sub(repl, line))
    return "\n".join(out)


def parse(path):
    cells, cur = [], None
    for line in path.read_text().split("\n"):
        if line.startswith("%% "):
            parts = line[3:].split()
            cur = {"type": parts[0], "only": parts[1] if len(parts) > 1 else None, "lines": []}
            cells.append(cur)
        elif cur is not None:
            cur["lines"].append(line)
    return cells


def build_notebook(path, flavor, nxt):
    nb = nbf.v4.new_notebook()
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    skipped = False
    for c in parse(path):
        if c["only"] and c["only"] != flavor:
            skipped = True
            continue
        text = "\n".join(c["lines"]).strip("\n").replace("{{BOOTSTRAP}}", BOOTSTRAP)
        text = transform(text, flavor)
        if c["type"] == "md":
            if not text.strip():
                continue
            if skipped and nb.cells and nb.cells[-1].cell_type == "markdown":   # text around a solution-only cell
                nb.cells[-1].source += "\n\n" + linkify(text)
            else:
                nb.cells.append(nbf.v4.new_markdown_cell(linkify(text)))
            skipped = False
            continue
        nb.cells.append(nbf.v4.new_code_cell(text))
        skipped = False
    if nxt and path.stem != "00_setup":
        nb.cells.append(nbf.v4.new_markdown_cell(f"---\n**Next:** [{nxt}]({nxt}.ipynb)"))
    for i, cell in enumerate(nb.cells):
        cell["id"] = f"{path.stem[:2]}-{i:02d}"
    return nb


def main():
    names = sorted(p.stem for p in SRC_NB.glob("*.nbsrc"))
    nxt = dict(zip(names, names[1:]))
    out = ROOT / "notebooks"
    out.mkdir(exist_ok=True)
    for name in names:
        nbf.write(build_notebook(SRC_NB / f"{name}.nbsrc", "solution", nxt.get(name)), out / f"{name}.ipynb")
    print(f"{len(names)} notebooks written to {out}")


if __name__ == "__main__":
    main()
