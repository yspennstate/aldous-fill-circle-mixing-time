# Programs

Python 3 with NumPy; `check_marks.py` also uses SciPy. Run each from this directory. The recorded output is in `../data/`.

In the paper the statements are numbered Theorem 1 (the meeting time), Theorem 2 (mixing), Lemma 3 (marks), Lemma 4 (the
distance S between the marks), Lemma 5 (drift of the pair potential Psi) and Lemma 6 (drift of the mark potential Phi_p).
The programs print part letters; the table says which statement each part checks.

| command | what it checks | output file |
|---|---|---|
| `python check_phi.py` | Lemma 5 and Lemma 6 in exact arithmetic on all states of small (K, n); the stopped identity in the proof of Theorem 1 and the value of max E T on small two-mark chains, both from a linear solve (to about 1e-15), against the bound of Theorem 1 | `check_phi.out.txt` |
| `python check_phi_largeK.py` | Lemma 5 and Lemma 6 in exact arithmetic on sampled marked states with K between 50 and 331 | `check_phi_largeK.out.txt` |
| `python check_marks.py A B` | Lemma 3 and Lemma 4 by enumeration | `check_marks_AB.out.txt` |
| `python check_marks.py C` | max E T from the linear equations over a range of (K, n) (the values quoted in the last remark) | `check_marks_C.out.txt` |
| `python check_marks.py D` | simulation of the meeting time on the continuous circle | `check_marks_D.out.txt` |
| `python check_marks_E.py` | the uniform law on marked states is stationary for the one-mark chain (second remark) | `check_marks_E.out.txt` |
| `python check_marks_F.py` | an independent set-level computation of the meeting time, compared with part C | `check_marks_F.out.txt` |

`check_phi.py` and `check_phi_largeK.py` take under a minute each.
