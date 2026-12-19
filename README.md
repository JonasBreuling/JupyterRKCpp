# The Art of Writing Runge-Kutta Codes in C++

Self-study workshop (3 days, extendable to 4–5) in which students write their own `ode23` and `ode45`
(explicit embedded Runge-Kutta methods with step-size control and dense output) in C++17 with CMake and Eigen,
apply them to linearly implicit systems `M(t,x) ẋ = h(t,x)` (one evaluation of `f` solves `M f = h`), run benchmarks with closed-form solutions,
and, as a bonus, to constrained mechanical systems (DAEs) after index reduction.
The notation follows the lecture notes *Differential Algebraic Equations I & II* (J. Breuling) and the lecture handout.

## Open in GitHub Codespaces

[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/JonasBreuling/JupyterRKCpp?ref=main)

The container (`.devcontainer/`) has g++ 13, CMake, Ninja, gdb, Python with numpy/scipy/matplotlib,
and an offline copy of Eigen 3.4.0 in `/opt/eigen`.

Students open the notebooks in `notebooks/student/` in VS Code (kernel: *Python Environments > /usr/bin/python3*) and can run every build command in the terminal as well (see *How the notebooks work*).

## Notebooks

| # | Notebook | Day | Time | Content |
|---|---|---|---|---|
| 00 | `00_setup` | 1 pm | 15 min | CMake/Ninja via pip if missing, course folder, helpers |
| 01 | `01_cpp_cmake_basics` | 1 pm | 1.5 h | `main`, compile/link, `add_executable`, functions, `std::vector`, explicit Euler, CSV |
| 02 | `02_euler_eigen` | 1 pm | 1.5 h | Eigen via `FetchContent`, `INTERFACE` library, `VectorXd`, lambdas, `std::function`, generic Euler |
| 03 | `03_fixed_step_rk` | 2 am | 1.5 h | Butcher tableau `struct`, generic explicit RK step, Euler/Heun/RK4 |
| 04 | `04_convergence` | 2 am | 1 h | global/local error, observed order, work vs error, explicit midpoint rule |
| 05 | `05_embedded_error` | 2 pm | 1.25 h | embedded error estimate, scaled RMS norm, step-size factor, Bogacki–Shampine |
| 06 | `06_ode23` | 2 pm | 2 h | adaptive driver: accept/reject, FSAL, initial step, end point; comparison with SciPy `RK23` |
| 07 | `07_ode45` | 3 am | 1 h | Dormand–Prince tableau, order conditions up to order 4, Arenstorf orbit |
| 08 | `08_dense_output` | 3 am | 1.25 h | cubic Hermite (Exercise 5.6), DOPRI continuous extension |
| 09 | `09_mass_matrix` | 3 pm | 1.5 h | `M(t,x) ẋ = h(t,x)`: LU per evaluation, Cholesky once, sparse LDLᵀ; time-dependent `M(t)` with closed form, FE bar (modal closed form), double pendulum |
| 10 | `10_benchmarks` | 3 pm | 2 h | work-precision diagrams vs SciPy; oscillator, Kepler, Arenstorf, van der Pol, Prothero–Robinson; stiffness |
| 11 | `11_dae_benchmarks` | bonus | 2 h | saddle-point system, constraint drift, Baumgarte; particle on a circular track and knife edge (closed forms) |

Each notebook states its goals, gives the theory it needs, has numbered `TODO (gap N)` gaps with foldable hints,
and ends with automatic checks (`CHECK PASSED` / `CHECK FAILED` from the C++ test programs, ✅/❌ from Python) and questions.

* `notebooks/student/` – gap-filled notebooks for the students.
* `notebooks/solution/` – reference solutions (*Musterlösung*) with answers to the questions. **Do not hand these out.**
  They work in their own folder `~/work/rk_course_solution`, so running them never touches a student's `~/work/rk_course`.
* `notebooks/src/*.nbsrc` – the single source of both versions. Edit these, then run
  `python tools/make_notebooks.py` (needs `nbformat`). Markers: `// BEGIN SOLUTION` … `// END SOLUTION` (solution only),
  lines starting with `//S ` or `#S ` (student only), `%% md solution` / `%% code solution` cells (solution only).

## How the notebooks work

All C++ code is real C++17 in a normal CMake project, the student's course folder (default `~/work/rk_course`,
override with the environment variable `RK_COURSE_DIR`):

```
rk_course/
  CMakeLists.txt        # written in 02: Eigen 3.4.0 via FetchContent, one executable per apps/*.cpp
  include/rk/*.hpp      # the header-only solver library, built up notebook by notebook
  apps/*.cpp            # demo and test programs
  rkcourse.py           # notebook helpers: build(), run(), load_csv(), check()
```

`%%writefile` cells write the C++ files, `build("target")` runs `cmake --build build --target target`,
`run("target")` runs `./build/target`, and Python cells plot the CSV files. Eigen is downloaded once into `~/work/.rk_deps`
and shared by all course folders (the bwJupyter home folder is only about 2 GB).

Nothing depends on Jupyter specifically: the same project builds in any terminal,

```
cd ~/work/rk_course
cmake -S . -B build -G Ninja -DFETCHCONTENT_BASE_DIR=$HOME/work/.rk_deps
cmake --build build --target test_06_ode23 && ./build/test_06_ode23
```

so the course runs unchanged on bwJupyter (Python profile, tested in the dry run), in GitHub Codespaces
(VS Code with the Jupyter extension, plus its terminal), or on a local Linux/macOS/WSL machine with
`g++` (or `clang++`), CMake ≥ 3.24, Python 3 with `numpy`, `scipy` and `matplotlib`.

**Dependencies between notebooks.** Later notebooks include the headers of earlier ones (`tableau.hpp` from 03,
`error_control.hpp` from 05, `solve_ivp.hpp` from 06, …). A student who is stuck can catch up by running the
corresponding `%%writefile` cells of the solution notebook with `RK_COURSE_DIR` pointing to their own folder,
or the lecturer hands out the solution headers of the previous day.

## Verification

All 12 solution notebooks were executed end to end from an empty folder (g++ 13.3, CMake 3.28, Eigen 3.4.0, about 2 minutes in total);
every check passes. The student versions were run as well: every gap stub compiles (except the intentional CMake gaps in 01/02)
and fails its checks with a readable message. Cross-checks of the reference implementation:

* `ode23`/`ode45` reproduce SciPy's `RK23`/`RK45` step counts (harmonic oscillator, `rtol = atol = 1e-6`: 246 and 38 accepted steps in both codes).
* Observed orders 1, 2, 2, 4 for Euler, midpoint, Heun, RK4; work-precision slopes ≈ −3 (`ode23`) and ≈ −5 (`ode45`).
* DAE closed forms (lecture notes, Exercises 1.6 and 2.4) are matched: knife edge q to 6e-8 and λ to 2e-8 at `tol = 1e-8`.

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

5. **Notebook test.** Open `notebooks/00_dry_run.ipynb`, click *Select Kernel* (top right) and pick
   *Python Environments > /usr/bin/python3*, then *Run All*. Copy the report table at the end.
6. **Stop the codespace** when you are done: <https://github.com/codespaces> > *...* > *Stop codespace*.
   A stopped codespace keeps your files but uses no compute quota.

Quota: GitHub Free accounts get 120 core-hours of compute and 15 GB storage per month (60 hours on the
2-core machine this course uses); GitHub Pro / GitHub Education gets 180 core-hours and 20 GB.
