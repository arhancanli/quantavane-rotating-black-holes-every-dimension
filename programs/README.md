# Programs
The proofs of the paper do not use a computer. These programs test the formulas of Section 3 (static perturbations) in exact rational arithmetic at random rational values of all parameters. Python 3, no packages. `../run_and_check.sh` runs everything.

| program | what it does |
|---|---|
| `check_identities.py` | Lemma 2 is consistent with the derivative of (15), and the decoupled equation (18) follows from (13) to (16) and Lemma 2; D = 4 to 13, both roots occur |
| `check_identities.py control` | the same with one coefficient changed: every case must fail |
| `check_linearised.py` | written independently of the first program: solutions of (13), (15), (16) and Lemma 2, as power series in r, are inserted into all components of the linearised Einstein-Maxwell equations that are not zero by symmetry, computed from the curvature, and into (18) for both roots; D = 4 to 11 |
| `check_linearised.py control` | mu is changed in (15) and Lemma 2: the five metric components and (18) must fail in every case. The Maxwell component stays correct, because (16) does not contain mu. So this control says nothing about the Maxwell component |
| `check_linearised.py control2` | the coefficient of G in (16) is changed: the Maxwell component must fail in every case |

Every program prints one line that begins with RESULT and ends with exit code 1 if something is wrong. The odd perturbations and Sections 4 to 7 are not tested by a program.
