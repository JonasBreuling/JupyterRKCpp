# The Art of writing Runge-Kutta Codes in C++

Course material for a self-study workshop: write your own `ode23` and `ode45` (embedded explicit
Runge-Kutta methods with step-size control and dense output) in modern C++ with CMake and Eigen.

> Status: platform dry run. The course notebooks are not here yet.

## Open in GitHub Codespaces

[![Open in GitHub Codespaces](https://github.com/codespaces/badge.svg)](https://codespaces.new/JonasBreuling/JupyterRKCpp?ref=main)

The container (`.devcontainer/`) has g++ 13, CMake, Ninja, gdb, Python with numpy/scipy/matplotlib,
and an offline copy of Eigen 3.4.0 in `/opt/eigen`.

## Dry run (about 15 minutes)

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
