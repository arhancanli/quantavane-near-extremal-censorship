Programs for "The slowly decaying quasinormal modes of near-extremal Reissner-Nordstroem-de Sitter black holes".

Python 3.9 or newer. figure.py and paths.py need only the standard library and rnds.py (which imports mpmath); modes.py and count.py need mpmath
(tested with 1.4.1). Each program prints its checks, contains wrong statements that it must reject (controls), and ends with one line
"RESULT ALL CHECKS PASSED". run_and_check.sh is used by the workflow. Units: Lambda = 3. A black hole is given by r_+ and d = r_+ - r_-.
The proofs in the paper do not depend on these programs. All numbers are floating point numbers without error bounds.

modes.py             Modes from power series at the horizons. (1) Four modes printed by Cardoso et al. (arXiv:1711.10502, Table I). (2) The slowest mode
                     for three values of r_+ and d = 0.01, 0.005, 0.0025, 0.00125, compared with the first order formula. (3) l = 1, 2: the limit nu+1.
                     (4) The Wronskian compared with its limit. About half a minute.
count.py             Counts the zeros of the Wronskian in boxes from the change of its argument along the boundary. About one minute.
paths.py             The condition K(P+h'+hb) > (|h|+|beta'|/2)^2 on the rotated path and on the broken path, for 13 choices of the parameters.
figure.py [write]    Draws Figure 1. With "write" it writes ../paper/figure.tex, without it compares with this file. It also checks two bounds for the
                     angle chi on the broken path.
rnds.py              Common parts: the black hole, series, Wronskian.
