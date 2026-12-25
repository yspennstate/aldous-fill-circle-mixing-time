# The mixing time of the Aldous-Fill particle process on the circle

Zenodo: [doi:10.5281/zenodo.25051221](https://doi.org/10.5281/zenodo.25051221) (all versions).

Yitzchak Shmalo

Place m balls in K boxes arranged in a circle, at most one ball to a box. At each step a box and a direction are chosen uniformly at random; if the box is empty, the first ball met from the box in that direction is moved to the box. We prove that two copies of this chain that use the same box and the same direction and differ in the position of one ball meet after at most (3/4)(m+1)^2(3m+2) steps in expectation, for every K. Consequently the variation threshold time satisfies tau_1 <= (3/2)(m+1)^2(3m+2)(log_2 m + 3) uniformly in K, which is the bound tau_1 = O(m^3 log m) conjectured by Aldous and Fill.

`main.tex` and `main.pdf` are the paper. The scripts in `code/` (`README.md`, `check_phi.py`, `check_phi_largeK.py`, `check_marks.py`, `check_marks_E.py`, `check_marks_F.py`) produce the files in `data/`.
