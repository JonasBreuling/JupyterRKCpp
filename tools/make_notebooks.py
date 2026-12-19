"""Build the student and solution notebooks from one source per notebook.

    python tools/make_notebooks.py            # writes notebooks/student and notebooks/solution

Source format (notebooks/src/NN_name.nbsrc): cells start with a header line
    %% md            markdown cell (both versions)
    %% code          code cell (both versions)
    %% md solution   / %% code solution   only in the solution version
    %% md student    / %% code student    only in the student version
Inside a cell:
    a line containing "BEGIN SOLUTION" ... a line containing "END SOLUTION"
        -> kept (without the marker lines) in the solution, removed in the student version
    a line whose first non-blank characters are "//S " or "#S "
        -> student-only line; the marker is removed in the student version, the line is
           dropped in the solution version
    {{COURSE_DIR}} -> folder name of the course project (differs for students and solutions)
    {{BOOTSTRAP}}  -> replaced by the standard first code cell
"""
import pathlib
import re
import sys

import nbformat as nbf

ROOT = pathlib.Path(__file__).resolve().parent.parent
SRC = ROOT / "notebooks" / "src"
FLAVORS = {
    "student": {"dir": ROOT / "notebooks" / "student", "course_dir": "rk_course"},
    "solution": {"dir": ROOT / "notebooks" / "solution", "course_dir": "rk_course_solution"},
}

BOOTSTRAP = r'''# Run this cell first. It moves into your course folder and loads the helpers from 00_setup.
import os, sys, pathlib
COURSE = pathlib.Path(os.environ.get("RK_COURSE_DIR", pathlib.Path.home() / "work" / "{{COURSE_DIR}}"))
if not (COURSE / "rkcourse.py").exists():
    raise RuntimeError(f"{COURSE} not found: run notebook 00_setup first.")
os.chdir(COURSE)
sys.path.insert(0, str(COURSE))
from rkcourse import *'''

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


def build(path, flavor):
    cfg = FLAVORS[flavor]
    nb = nbf.v4.new_notebook()
    nb.metadata["kernelspec"] = {"name": "python3", "display_name": "Python 3", "language": "python"}
    for c in parse(path):
        if c["only"] and c["only"] != flavor:
            continue
        text = "\n".join(c["lines"]).strip("\n")
        text = text.replace("{{BOOTSTRAP}}", BOOTSTRAP)
        text = transform(text, flavor).replace("{{COURSE_DIR}}", cfg["course_dir"])
        cell = nbf.v4.new_markdown_cell(text) if c["type"] == "md" else nbf.v4.new_code_cell(text)
        nb.cells.append(cell)
    nxt = NEXT.get(path.stem)
    if nxt and path.stem != "00_setup":  # 00 links to 01 in its own text
        nb.cells.append(nbf.v4.new_markdown_cell(
            f"---\n**Next:** [{nxt}]({nxt}.ipynb)"))
    if flavor == "solution":
        nb.cells.insert(0, nbf.v4.new_markdown_cell(
            "> **Reference solution.** Do not hand this notebook to students. "
            "It uses its own course folder `~/work/rk_course_solution`, so running it "
            "does not touch the students' `~/work/rk_course`."))
    for i, cell in enumerate(nb.cells):
        cell["id"] = f"{path.stem[:2]}-{i:02d}"
    return nb


_ALL = sorted(x.stem for x in SRC.glob("*.nbsrc"))
NEXT = dict(zip(_ALL, _ALL[1:]))  # links to the following notebook (relative, opens in JupyterLab / VS Code)


def main(names=None):
    for flavor, cfg in FLAVORS.items():
        cfg["dir"].mkdir(parents=True, exist_ok=True)
        for path in sorted(SRC.glob("*.nbsrc")):
            if names and path.stem not in names:
                continue
            nbf.write(build(path, flavor), cfg["dir"] / (path.stem + ".ipynb"))
            print("wrote", (cfg["dir"] / (path.stem + ".ipynb")).relative_to(ROOT))


if __name__ == "__main__":
    main(sys.argv[1:])
