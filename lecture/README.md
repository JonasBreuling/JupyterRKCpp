# Lecture handout

- `rk_handout.tex` / `rk_handout.pdf`: theory for the day-1 lecture: problem class (mass matrices, mechanical systems, symmetric saddle point system), RK23 with cubic Hermite dense output, order conditions, step-size control, the step to ode45, stiffness, and all test problems of the notebooks. Build with `latexmk -pdf rk_handout.tex`.
- `checks/`: Python scripts used to verify the handout. `check_exact.py` checks the closed-form solutions with sympy, `rk23_checks.py` reproduces the order-condition table; `run2.py` (with `problems2.py`, `erk.py`) reproduces the reference table of the test problems (needs numpy, sympy; run from `checks/`).
