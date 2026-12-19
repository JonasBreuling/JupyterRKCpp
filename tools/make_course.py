"""Generate the student project (repository top level) and the reference solution (solution/)
from one source.

    python tools/make_course.py

Sources (edit these, never the generated files):
    source/code/**            C++ / CMake files with gap markers -> ./**          and solution/**
    source/notebooks/*.nbsrc  notebook guides                    -> ./notebooks/  and solution/notebooks/

Markers in code files and notebook cells:
    a line containing "BEGIN SOLUTION" ... a line containing "END SOLUTION"
        -> kept (without the marker lines) in the solution, removed in the student version
    a line whose first non-blank characters are "//S " or "#S "
        -> student-only line (marker removed); dropped in the solution
Notebook source format: cells start with "%% md" or "%% code", optionally followed by
"solution" or "student" (cell only in that version). {{BOOTSTRAP}} is the standard first code cell.
"""
import pathlib
import re
import shutil

import nbformat as nbf

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC_CODE = ROOT / "source" / "code"
SRC_NB = ROOT / "source" / "notebooks"
TARGETS = {"student": ROOT, "solution": ROOT / "solution"}
RENAME = {"notebooks_helpers.py": "notebooks/helpers.py"}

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
        return f"[`{rel}`](../{rel})" if (SRC_CODE / rel).exists() or (ROOT / rel).exists() else m.group(0)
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
    if flavor == "solution":
        nb.cells.insert(0, nbf.v4.new_markdown_cell(
            "> **Reference solution.** This is the `solution/` copy of the project with all gaps filled. "
            "Its commands run in `solution/`, so they never touch the student files."))
    for i, cell in enumerate(nb.cells):
        cell["id"] = f"{path.stem[:2]}-{i:02d}"
    return nb


def clean(target, flavor):
    """Remove previously generated files (never a build folder)."""
    if flavor == "solution":
        if target.exists():
            for p in target.iterdir():
                if p.name != "build":
                    shutil.rmtree(p) if p.is_dir() else p.unlink()
        return
    for d in ("include", "apps", "basics"):
        if (target / d).exists():
            for p in (target / d).rglob("*"):
                if p.is_file() and "build" not in p.relative_to(target / d).parts:
                    p.unlink()
    if (target / "notebooks").exists():
        for p in (target / "notebooks").glob("*.ipynb"):
            p.unlink()


def main():
    names = sorted(p.stem for p in SRC_NB.glob("*.nbsrc"))
    nxt = dict(zip(names, names[1:]))
    for flavor, target in TARGETS.items():
        clean(target, flavor)
        for src in sorted(SRC_CODE.rglob("*")):
            if not src.is_file():
                continue
            rel = str(src.relative_to(SRC_CODE))
            dst = target / RENAME.get(rel, rel)
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_text(transform(src.read_text(), flavor))
        (target / "notebooks").mkdir(parents=True, exist_ok=True)
        for name in names:
            nbf.write(build_notebook(SRC_NB / f"{name}.nbsrc", flavor, nxt.get(name)),
                      target / "notebooks" / f"{name}.ipynb")
        print(f"{flavor}: {target}")


if __name__ == "__main__":
    main()
