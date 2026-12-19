# Lecture handout

- `rk_handout.tex` / `rk_handout.pdf`: theory for the day-1 lecture (RK23 with cubic Hermite dense output, order conditions, step-size control, benchmarks with closed-form solutions). Build with `latexmk -pdf rk_handout.tex`.
- `checks/`: Python scripts used to verify the handout. `check_exact.py` checks the closed-form solutions with sympy, `rk23_checks.py` reproduces the order-condition table and the reference results (needs numpy, sympy; run from `checks/`).
