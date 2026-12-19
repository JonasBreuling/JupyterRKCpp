# The Art of Writing Runge-Kutta Codes in C++

Self-study workshop (4 days) in which students write their own `ode23` and `ode45`
(explicit embedded Runge-Kutta methods with step-size control and dense output) in C++17 with CMake and Eigen,
apply them to linearly implicit systems `M(t,x) ẋ = h(t,x)` (one evaluation of `f` solves `M f = h`), run benchmarks with closed-form solutions,
and, as a bonus, to constrained mechanical systems (DAEs) after index reduction.
The notation follows the lecture notes *Differential Algebraic Equations I & II* (J. Breuling) and the lecture handout (`lecture/`).

## Getting started

The repository **is** the course project: students clone it and fill in the gaps in the real C++ files.

> **Current phase: complete version.** All gaps are filled with the reference solution, so the whole project builds and every check passes.
> Each gap is marked by a `TODO (gap N)` comment followed by the solution between `===== BEGIN SOLUTION (gap N) =====` and `===== END SOLUTION (gap N) =====`.
> The gap-filled student version is derived from these markers once the content is final.
The notebooks in `notebooks/` are only the guide (theory, instructions, build commands, plots and checks).

* **bwJupyter (default, works for everyone).** Open a terminal and run
  `cd ~/work && git clone https://github.com/JonasBreuling/JupyterRKCpp.git`, then open `JupyterRKCpp/notebooks/00_setup.ipynb`.
  `00_setup` installs CMake and Ninja with `pip --user` if they are missing.
* **GitHub Codespaces (optional).**
  [![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/JonasBreuling/JupyterRKCpp?ref=main)
  The container (`.devcontainer/`) has g++ 13, CMake, Ninja, gdb, Python with numpy/scipy/matplotlib and an offline copy of Eigen 5.0.1 (`$EIGEN_SOURCE_DIR`).
  Notebook kernel: *Python Environments > /usr/bin/python3*.
* **Own computer (optional).** Linux, macOS or WSL with `g++` (or `clang++`), CMake ≥ 3.24, Ninja, Python 3 with numpy, scipy, matplotlib and Jupyter.

## Project layout

```
CMakeLists.txt          # Eigen 5.0.1 via FetchContent, library rk, one executable per apps/*.cpp (gaps in 02)
include/rk/*.hpp        # the header-only solver library, built up notebook by notebook (gaps marked TODO)
apps/*.cpp              # demo and test programs (CHECK PASSED / CHECK FAILED)
basics/                 # first steps in 01: compiled by hand with g++, then with a tiny CMakeLists.txt
notebooks/*.ipynb       # the guide, 00-11
notebooks/helpers.py    # load_csv(), check()
dry-run/                # platform test (see below)
```

Everything is done with ordinary commands that also work in any terminal:

```
g++ -std=c++17 -O2 -Wall -Wextra basics/hello.cpp -o basics/hello                 # 01: by hand
cmake -S . -B build -G Ninja                                                       # 02: configure once
cmake --build build --target test_06_ode23 && ./build/test_06_ode23                # build and run one program
```

## Notebooks

| # | Notebook | Day | Time | Content |
|---|---|---|---|---|
| 00 | `00_setup` | 1 pm | 20 min | getting the repository, how the course works, terminal basics, tool check |
| 01 | `01_cpp_cmake_basics` | 1 pm | 2 h | `g++` by hand: compile vs link, compiler errors, warnings; explicit Euler with `std::vector`, CSV; why a build system, first `CMakeLists.txt` |
| 02 | `02_euler_eigen` | 2 am | 2 h | why not just `g++`; Eigen via `FetchContent`, `INTERFACE` library, `VectorXd`, lambdas, `std::function`, generic Euler |
| 03 | `03_fixed_step_rk` | 2 am | 1.5 h | Butcher tableau `struct`, generic explicit RK step, Euler/Heun/RK4 |
| 04 | `04_convergence` | 2 pm | 1 h | global/local error, observed order, work vs error, explicit midpoint rule |
| 05 | `05_embedded_error` | 2 pm | 1.25 h | embedded error estimate, scaled RMS norm, step-size factor, Bogacki–Shampine |
| 06 | `06_ode23` | 3 am | 2 h | adaptive driver: accept/reject, FSAL, initial step, end point; comparison with SciPy `RK23` |
| 07 | `07_ode45` | 3 pm | 1 h | Dormand–Prince tableau, order conditions up to order 4, Arenstorf orbit |
| 08 | `08_dense_output` | 3 pm | 1.25 h | cubic Hermite dense output (ode23 and ode45), DOPRI continuous extension as comparison |
| 09 | `09_mass_matrix` | 4 am | 2 h | `M(t,x) ẋ = h(t,x)` and mechanical systems `q̇ = u, M(t,q) u̇ = h(t,q,u)` (no block matrix); LU per evaluation, Cholesky once; time-dependent `M(t)` with closed form; FE bar with sparse triplet assembly, fixed-size element matrices, CSC/CSR, `SimplicialLDLT`/`SparseLU`; double pendulum |
| 10 | `10_benchmarks` | 4 pm | 2 h | work-precision diagrams vs SciPy; oscillator, Kepler, Arenstorf, van der Pol, Prothero–Robinson; stiffness |
| 11 | `11_dae_benchmarks` | 4 pm | 2 h | symmetric saddle-point system `[M −W; −Wᵀ 0]` with LDLᵀ in natural ordering, constraint drift, Baumgarte; particle on a circular track and knife edge (closed forms) |

Each notebook states its goals, gives the theory it needs, tells the student which file to open (✏️ with gaps `TODO (gap N)`, 📄 read only),
builds and runs the programs, and ends with automatic checks and questions.
In 01 and 02 every command is typed in the terminal (shown in boxes with a Copy button); from 03 on, `!` cells run the same commands as a shortcut.
Later notebooks use the headers of earlier ones; a student who is stuck can get the corresponding file from the reference solution.

## For the lecturer

* The C++/CMake files at the top level are edited directly (with the gap markers above).
* The notebooks are generated from `source/notebooks/*.nbsrc`: edit those, then run `python tools/make_course.py` (needs `nbformat`).
  `%% md solution` / `%% code solution` cells (answers, solution runs of the terminal commands) will be dropped in the student version.
* Before the course: generate the student version (gaps instead of solutions) and move the complete version to a private repository.

## Verification

All 12 notebooks were executed end to end from a fresh build (g++ 13.3, CMake 3.28, Eigen 5.0.1, about 2 minutes); every check passes.
Cross-checks of the reference implementation:

* `ode23`/`ode45` reproduce SciPy's `RK23`/`RK45` step counts (harmonic oscillator, `rtol = atol = 1e-6`: 246 and 38 accepted steps in both codes).
* Observed orders 1, 2, 2, 4 for Euler, midpoint, Heun, RK4; work-precision slopes ≈ −3 (`ode23`) and ≈ −5 (`ode45`).
* DAE closed forms are matched: knife edge q to 6e-8 and λ to 2e-8 at `tol = 1e-8`.

## Platform dry run (about 15 minutes)

1. Click the badge above, or on the repository page *Code > Codespaces*, then create a codespace on the branch `main`.
   The first start builds the container and takes a few minutes.
2. **Terminal + CMake test.** In the terminal at the bottom (*Terminal > New Terminal* if none is open):

   ```bash
   cmake -S dry-run -B build/dry-run          # configure: fetches Eigen via FetchContent
   cmake --build build/dry-run                # compile
   ./build/dry-run/dry_run solution.csv       # run: should print "CHECK PASSED"
   ctest --test-dir build/dry-run             # run the test
   ```

3. **Edit, rebuild, see the error.** Open `dry-run/main.cpp`, change `const int N = 200;` to
   `const int N = 20;`, save, and run the last three commands again. The check should now fail
   (the RK4 error is too large). Change it back.
4. **Debugger (optional).** Build a debug version and step through it:

   ```bash
   cmake -S dry-run -B build/debug -DCMAKE_BUILD_TYPE=Debug && cmake --build build/debug
   gdb ./build/debug/dry_run      # then: break main, run, next, print y, quit
   ```

5. **Notebook test.** Open `dry-run/00_dry_run.ipynb`, click *Select Kernel* (top right) and pick
   *Python Environments > /usr/bin/python3*, then *Run All*. Copy the report table at the end.
6. **Stop the codespace** when you are done: <https://github.com/codespaces> > *...* > *Stop codespace*.
   A stopped codespace keeps your files but uses no compute quota.

Quota: GitHub Free accounts get 120 core-hours of compute and 15 GB storage per month (60 hours on the
2-core machine this course uses); GitHub Pro / GitHub Education gets 180 core-hours and 20 GB.
