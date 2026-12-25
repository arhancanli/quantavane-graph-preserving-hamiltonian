Programs for "A symmetric Hamiltonian of loop quantum gravity that keeps the graph is not essentially self-adjoint on a special graph with four vertices".
Python 3 with numpy, scipy, mpmath and python-flint. Every program prints "ok" or "FAILED" for each statement, contains wrong statements as controls that
have to be rejected, and ends with "RESULT ALL CHECKS PASSED". All of them together need about two minutes on one core.

    pip install numpy scipy mpmath python-flint
    ./run_and_check.sh python3 cell_direct.py        (and so on)

Used in the proof, in exact or ball arithmetic:

cell_direct.py    Proposition 8 for 0 <= N <= 205: t_N, d_N and f_N = -t_N/3 from all index triples at x = 0.885. Controls: the term with both spins left out;
                  the commutator [r,gamma] left out. About 25 seconds.
tail_hand.py      Proposition 8 for all N >= 200: exact coefficients b_5, .., b_17 and the bound of Lemma 9, which is proved by hand. Control: the order K V K.
tail_balls.py     The same for all N >= 16 with a bound found by the program, and N <= 18. Control: the order K V K.
tail_direct.py    The coefficients b_5, .., b_17 against cell_direct.py at N = 10^20. Controls: one coefficient changed; the volume with three free spins left out.
cell_series.py    Library: the operators of Lemma 6 on states, as power series in N^(-1/2) with exact coefficients, or in balls at a given N.
point.py          Lemma 13, the inequalities at one point of the family. Controls: two points where delta is not in the interval (0, 5/36).

Tests in floating point, not used in the proof:

closed_forms.py   Theorem 21: the closed forms and the factor 8 against finite matrices, and the limit. Controls: the term from [R_z,gamma_z] left out or with the
                  wrong sign.
family_spins.py   Lemma 14: the leading operator near the family at finite spins, j = 400 and 800, from Clebsch-Gordan coefficients. About 10 seconds.
finite_spins.py   t_0, d_0, f_0 from the operator at finite spins, j = 40 and 80, in an explicit basis of weight vectors. About one minute.

run_and_check.sh  Runs one program and succeeds only if it ends without an error, prints exactly one RESULT line, and this line is
                  "RESULT ALL CHECKS PASSED".
