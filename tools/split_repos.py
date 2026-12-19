"""Prepare two repository trees: a public one for students, a private one for the lecturer.

    python tools/split_repos.py OUTDIR      # writes OUTDIR/student-repo and OUTDIR/solution-repo

student-repo:  README (student version), .devcontainer, .gitignore, notebooks/*.ipynb (gap-filled)
solution-repo: README (lecturer version), notebooks/solution/*.ipynb, notebooks/src/*.nbsrc, tools/
"""
import pathlib
import shutil
import subprocess
import sys

ROOT = pathlib.Path(__file__).resolve().parent.parent

STUDENT_README = """# The Art of Writing Runge-Kutta Codes in C++

Self-study workshop: write your own `ode23` and `ode45` (explicit embedded Runge-Kutta methods with
step-size control and dense output) in C++17 with CMake and Eigen.

## Getting started

* **GitHub Codespaces:** *Code > Codespaces > Create codespace*, then open `notebooks/00_setup.ipynb`
  and pick the kernel *Python Environments > /usr/bin/python3*.
* **bwJupyter / any JupyterLab:** upload or clone this repository and open `notebooks/00_setup.ipynb` with the Python 3 kernel.
* **Local:** g++ (or clang++), CMake >= 3.24, Python 3 with numpy, scipy and matplotlib.

Work through the notebooks in order; each one ends with a link to the next.
Your C++ code lives in `~/work/rk_course` (a normal CMake project), so you can also build in a terminal:

```
cd ~/work/rk_course
cmake -S . -B build -G Ninja -DFETCHCONTENT_BASE_DIR=$HOME/work/.rk_deps
cmake --build build --target test_06_ode23 && ./build/test_06_ode23
```

| # | Notebook | Content |
|---|---|---|
| 00 | setup | tools, course folder |
| 01 | cpp_cmake_basics | C++ and CMake basics, explicit Euler |
| 02 | euler_eigen | Eigen via FetchContent, lambdas |
| 03 | fixed_step_rk | Butcher tableaus, generic RK step |
| 04 | convergence | order of convergence |
| 05 | embedded_error | error estimate, error norm |
| 06 | ode23 | step-size control |
| 07 | ode45 | Dormand-Prince, order conditions |
| 08 | dense_output | cubic Hermite interpolation |
| 09 | mass_matrix | M(t,x) xdot = h(t,x) |
| 10 | benchmarks | work-precision diagrams, stiffness |
| 11 | dae_benchmarks | bonus: constrained mechanical systems |
"""


def main(out):
    out = pathlib.Path(out).resolve()
    subprocess.run([sys.executable, str(ROOT / "tools" / "make_notebooks.py")], check=True,
                   stdout=subprocess.DEVNULL)
    st, so = out / "student-repo", out / "solution-repo"
    for d in (st, so):
        shutil.rmtree(d, ignore_errors=True)
        d.mkdir(parents=True)

    # student repository
    shutil.copytree(ROOT / "notebooks" / "student", st / "notebooks")
    if (ROOT / ".devcontainer").exists():
        shutil.copytree(ROOT / ".devcontainer", st / ".devcontainer")
    shutil.copy(ROOT / ".gitignore", st / ".gitignore")
    (st / "README.md").write_text(STUDENT_README)

    # solution repository
    (so / "notebooks").mkdir()
    shutil.copytree(ROOT / "notebooks" / "solution", so / "notebooks" / "solution")
    shutil.copytree(ROOT / "notebooks" / "src", so / "notebooks" / "src")
    shutil.copytree(ROOT / "tools", so / "tools", ignore=shutil.ignore_patterns("__pycache__"))
    shutil.copy(ROOT / "README.md", so / "README.md")
    shutil.copy(ROOT / ".gitignore", so / ".gitignore")
    print("wrote", st, "and", so)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "split")
