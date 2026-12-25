# A symmetric Hamiltonian of loop quantum gravity that keeps the graph is not essentially self-adjoint on a special graph with four vertices

**Arhan Canli** (Quantavane). Preprint, 26 December 2026, version 1.0: `paper/main.tex`, `paper/main.pdf`. Not peer reviewed.

## The question
In a review of 2020 ([arXiv:2003.13622](https://arxiv.org/abs/2003.13622), equation (3.25) on p. 13) **T. Thiemann** gives a concrete formula for a Hamiltonian of Lorentzian loop quantum gravity that keeps the graph: no arcs are added, the loops run along edges of the graph, and every edge has non-zero spin before and after the action. It is the gravitational part of a physical Hamiltonian, the integral of the Hamiltonian constraint in a model where dust serves as a system of reference. The formula goes back to work of **K. Giesel and T. Thiemann**. The review calls the operator "essentially self-adjoint", without a proof, and names the order of its factors as one of several open choices. It also calls the formula doubtful on very coarse graphs. A symmetric operator generates a unitary group only after a self-adjoint extension has been chosen; "essentially self-adjoint" means that there is exactly one.

## The result
Take one graph: a circle with three points on it, and a point v outside its plane that is joined to the three points by straight edges. It has four vertices of valence three and six edges.

**Theorem 1.** On the gauge invariant states of this graph both deficiency indices of b H_L + c H_E are infinite, for all real b ≠ 0 and c. Here H_E and H_L are the Euclidean and the Lorentzian part, with the factors in the order that is printed in (3.25): curvature, curvature, volume, plus the adjoint.

**Theorem 2.** The same is true if the volume stands between the two curvatures, as in the symmetric operator of 1996.

So on this graph neither operator is essentially self-adjoint. There are uncountably many self-adjoint extensions, and a unitary group needs one more choice, like a boundary condition at infinite spin. The Euclidean part alone is essentially self-adjoint, on every finite graph whose edges have two different end points (Proposition 4, close to an earlier result).

**Conventions.** The volume is that of A. Ashtekar and J. Lewandowski. The sum over triples of edges needs a sign for each triple; we use the sign of the determinant of the tangents, as in the papers of Giesel and Thiemann, so triples with tangents in one plane do not contribute. The formula contains no lapse, because the dust fixes it to one. If a weight N(v) is put in front of the vertices, only its value at v matters, and it has to be non-zero.

**Why.** The spins of the three edges at v form a thin triangle. For the printed order its small defect is trapped, and along a family of configurations, in which the three loops at v turn about one common axis, the spins run to infinity in finite time. For the order of 1996 the defect is not trapped in this way, but there is another way to infinity, found in [our earlier preprint](https://github.com/arhancanli/quantavane-thiemann-constraint-uniqueness).

## What does not follow
- Nothing for other graphs. The simplest open case are two points joined by three edges. Cubic lattices are open too. The graph above is special and very coarse: at three of its four vertices the tangents lie in one plane, and all its states have volume zero.
- Nothing for mixtures of the two orders, for other sign rules, other loops or higher representations. We do not say that every order of the factors leads to many extensions.
- Nothing about positive operators, such as the master constraint or the physical Hamiltonian in the [handbook chapter of Thiemann and Giesel](https://arxiv.org/abs/2303.18172), where one extension is chosen by positivity.
- Nothing about solutions of the constraint, the constraint algebra or the semiclassical limit. We know no physical criterion that selects an extension, and we do not say that there is none.
- "Infinite spin" is not infinite volume.
- The result is no objection to loop quantum gravity. It says that one form of one operator, on one graph, needs a further choice.

## What is proved in which way
- By hand: all steps except the following two.
- Computer-assisted: signs, sizes and limits of two sequences of numbers t_N, d_N (Proposition 8), in exact and ball arithmetic. The form of the matrices and the bound that controls all large N are proved by hand.
- Theorem 2 uses two computer-assisted propositions of [the earlier preprint](https://github.com/arhancanli/quantavane-thiemann-constraint-uniqueness). Theorem 1 does not. Both theorems use the expansion at large spins that is proved there by hand.

## Whose ideas these are
- The constraint operators and the question of uniqueness: T. Thiemann ([gr-qc/9606089](https://arxiv.org/abs/gr-qc/9606089), [gr-qc/9606090](https://arxiv.org/abs/gr-qc/9606090), [arXiv:2003.13622](https://arxiv.org/abs/2003.13622)).
- Loops with the smallest number of edges, signs of triples, projection on a fixed graph: K. Giesel, T. Thiemann ([gr-qc/0607099](https://arxiv.org/abs/gr-qc/0607099), [arXiv:0711.0119](https://arxiv.org/abs/0711.0119), [arXiv:1206.3807](https://arxiv.org/abs/1206.3807)).
- The same operator on cubic lattices, with the remark that a self-adjoint extension exists and is chosen: C. Zhang, S. Song, M. Han ([arXiv:2102.03591](https://arxiv.org/abs/2102.03591)). This agrees with our theorems: extensions exist, but on the graph above there are many.
- Other symmetric constraints, with a curvature operator: E. Alesci, M. Assanioussi, J. Lewandowski, I. Mäkinen ([arXiv:1504.02068](https://arxiv.org/abs/1504.02068), [arXiv:1506.00299](https://arxiv.org/abs/1506.00299)).
- Extensions that are not unique in loop quantum cosmology: M. Assanioussi, A. Dapor, K. Liegener, T. Pawłowski ([arXiv:1906.05315](https://arxiv.org/abs/1906.05315)); W. Kamiński, T. Pawłowski ([arXiv:0912.0162](https://arxiv.org/abs/0912.0162)).
- Solutions near an attracting ray: A. Hassell, R. Melrose, A. Vasy ([math/0502398](https://arxiv.org/abs/math/0502398)); square integrability for order larger than one: K. Taira ([arXiv:2004.07547](https://arxiv.org/abs/2004.07547)).

The paper says what was searched and what was not. There is no statement of priority.

## Programs
Python 3 with NumPy, SciPy, mpmath and python-flint, about two minutes in all:

    cd programs
    ./run_and_check.sh python3 cell_direct.py

`programs/README.txt` lists them. Used in the proof: `cell_direct.py`, `tail_hand.py`, `tail_balls.py`, `tail_direct.py` (with the library `cell_series.py`), `point.py`. Tests in floating point: `closed_forms.py`, `family_spins.py`, `finite_spins.py`. All contain wrong statements as controls, which have to be rejected.

## How it was made
AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content. Nobody outside the project has checked it.

## Versions
- **1.0** (26 December 2026).

## License
Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
