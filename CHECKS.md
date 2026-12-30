# How to check the two papers

The [v1.0.0 release](https://github.com/Patr1ck2005/photonic-pair-sources/releases/tag/v1.0.0) includes both papers, a Chinese guide and a complete offline archive. The archive needs no access to a working repository, an upstream data service, a solver or an AI model.

## Run the checks

In the archive's top directory, run

```sh
python -I -B verify.py --hashes
```

Use Python 3.9 or later without optimization. Only the standard library is needed. The isolated mode ignores user site packages and Python environment variables. No network call or package installation is made. A complete run takes roughly a minute on the release machine. The checks are sequential. On success the final line is `All requested checks passed.` An exception or nonzero exit signals failure.

The optional `--hashes` checks every listed file in [MANIFEST.sha256](MANIFEST.sha256) before any algebra. The manifest covers every distributed file except itself. Use an unmodified extraction with LF line endings for this check. The [release checksums](https://github.com/Patr1ck2005/photonic-pair-sources/releases/download/v1.0.0/SHA256SUMS) separately identify the three PDFs and the complete ZIP. Digests test file integrity, not mathematical truth.

To check one paper at a time, use

```sh
python -I -B verify.py --paper w-state
python -I -B verify.py --paper capacity
```

## A. Optimal pair sources for exact W states

Read [Theorem 1 and Table 1](w-state.pdf) first. The theorem assumes an exact output, no ancillary sites and an even number of sites. Section 2 reduces all sizes except four to Theorem 2 on the zero set of the hafnian. Its minimizer satisfies the row rescaling identity (10). The extra sign conditions for the polynomial multipliers follow at this minimizer. They are not imposed on the original source.

### Required finite statements

| Sizes | Where in the proof | Data | First calculation | Second calculation |
| --- | --- | --- | --- | --- |
| 6 | Lemma 5, (12) and (13) | [low](checks/six/low.json), [high](checks/six/high.json) | [integer expansion](checks/six/verify.py) | [all permutations](checks/six/replay.py) |
| 8 | Lemma 6, (16) | [eight](checks/eight/eight.json) | [integer expansion](checks/eight/verify.py) | [degree classes](checks/eight/replay.py) |
| 10 | Lemma 6, (16) | [compact](checks/ten/compact.json) | [fixed-degree products](checks/ten/verify.py) | [ordered endpoints](checks/ten/replay.py) |
| 12 through 100, even | Section 8 | No input for the first method, [tree shapes](checks/cover.txt) for the second | [adaptive rational inequalities](checks/finite.py) | [quadratic bounds on binary grids](checks/finite_replay.py) |

For 10 sites use [compact.py](checks/ten/compact.py) as the entry point. It decodes the data twice and passes the expanded terms to the two implementations. The following commands reproduce the finite proof separately from the supporting checks.

```sh
python -I -B checks/six/verify.py
python -I -B checks/six/replay.py
python -I -B checks/eight/verify.py
python -I -B checks/eight/replay.py
python -I -B checks/ten/compact.py
python -I -B checks/finite.py
python -I -B checks/finite_replay.py
```

### Reading the integer certificates

Appendix A gives the actual identities. A reader can implement a third checker directly from these rules.

1. Give sites labels from 0 to $n-1$. Number unordered edges from 0 in lexicographic order. A term `[a,b,t]` stands for $t z^a \bar z^b$ with sorted lists of edge numbers as exponents. Repeated entries count with multiplicity. Every `grams` item gives the list of components of a polynomial vector, then a flat list for the lower triangle of a symmetric integer matrix, row by row.
2. At six sites the left side is `den` times the indicated polynomial of bidegree $(4,4)$ in the ground entries and their conjugates. The two targets are (12) and (13). Each `ideal` entry `[a,t]` contributes $t P(z) z_{14}\bar z^a$ inside the average. The `slack` metadata is unnecessary for the identity.
3. At eight sites the left side is $25Q_8$ times `den`. At ten sites it is $14Q_{10}$ times `den`, hence $7{,}000{,}000Q_{10}$. The field `ideal` multiplies $|P|^2$. The first `plain` blocks have no multiplier. Multiply every later square by $\sigma-qb_{n-1}$ **before** averaging. The variables $b_i$ are the ground row strengths of (4).
4. In the ten-site file a component is a pair `[groups,seeds]`. Groups contain signed, disjoint, **one-based** site labels. Permute the absolute labels independently within each group. A negative group contributes the sign of that permutation. Count each image of a seed once, even if several permutations give it. Reject opposite signs for one image and any overlap of distinct seed orbits. This expands 501 seeds into 10,693 terms across 246 components. The outer average is separate.
5. Check matrix positivity by exact elimination. For the identities compare coefficients after averaging under all site permutations and complex conjugation. The coefficient of each averaged monomial is the sum over its orbit divided by its orbit size. For the marked multiplier, first average only over permutations fixing the marked site. This commutes with multiplication by that factor. Then average over the full group. The first ten-site method lists 262 marked orbits. The second constructs 256 as needed. The omitted six have zero contribution. Both comparisons finish on the same 406 full orbits.

| Target | Ordinary + multiplied matrices | Positive pivots | Final orbits | Labeled monomial pairs | Residual |
| --- | ---: | ---: | ---: | ---: | ---: |
| $L_6$ | 116 + 0 | 320 | 57 | 20,970 | 0 |
| $U_6$ | 102 + 0 | 276 | 57 | 20,970 | 0 |
| $Q_8$ | 85 + 47 | 243 | 69 | 438,445 | 0 |
| $Q_{10}$ | 33 + 13 | 246 | 406 | 141,569,568 | 0 |

The two methods differ in their expansion of the target, treatment of the orbits and matrix tests. One checks leading minors with fraction-free elimination. The other uses reverse rational Schur complements. Numerical semidefinite optimization helped find certificates. Its status, tolerances and intermediate outputs have no role in the proof.

### Closed intervals and rectangles

[finite.py](checks/finite.py) starts with the full ranges in Section 8.4. It bisects an unresolved cell and requires success for both closed children. The code uses rational bounds with directed rounding at spacing $10^{-11}$. Each $k$th root is bracketed by checking consecutive integer powers. The program tests inequalities on the whole cell. It never samples individual source matrices.

| Sites | Leaves | Maximum depth | Maximum updates | Excluded by mass | By spectrum |
| --- | ---: | ---: | ---: | ---: | ---: |
| 12 | 88 | 14 | 41 | 11 | 77 |
| 14 | 370 | 19 | 49 | 15 | 355 |
| 16 to 100 | 1,114 | 12 | 24 | 0 | 1,114 |

The smallest positive spectral margin $s/n-g$ exceeds 0.000076. The first strong-row check evaluates 135 feasible intervals each for 12 and 14 sites. For 16 through 100 the largest upper bound in (23) is 0.47519487893, strictly below one half.

[finite_replay.py](checks/finite_replay.py) imports no part of the first program. The only input, [cover.txt](checks/cover.txt), gives one line per even size with the size and the prefix trees of Section 8.4 in order. `E` and `T` mean to bisect the current interval of $\eta$ or $t$, respectively. A period marks a leaf and contains no numerical result. The replay reconstructs both children of each split. It uses $2^{-48}$ enclosures, the uncollected Gram and projection terms, the quadratic shift and a quadratic inequality in the residual energy (Appendix B). It verifies 1,572 leaves with 10,815 spectral bounds. Using a separate partition in (45) it checks 486 and 489 intervals at the two smaller sizes, then all 43 larger sizes.

### Hand arguments and auxiliary checks

* Section 10 proves the four-site weighted theorem directly from the tensor equations. The relaxed scalar claim fails there.
* Section 9 covers **every** even size at least 102 by inequalities on $0<1/(n-2)\le0.01$. [constants.py](checks/constants.py) is an optional audit of 40 rational comparisons in that calculation. It is not an extrapolation from a finite list of graph sizes.
* [identities.py](checks/identities.py) enumerates the proposed optimal sources on 4 through 12 sites, verifies the six-site parabola calculations, reconstructs both quartic minorants and compares the coefficients of (25) on four formal labels. Verification of (25) on four labels suffices since every term there uses at most four distinct sites.

## B. Four-qubit universality and the sharp ancilla count

Both the universal leading constant and the no-ancilla theorems in [capacity.pdf](capacity.pdf) have analytic proofs. The scripts below test steps and examples. No conclusion about all input tensors or the infinite limit depends on the examples.

* [capacity.py](checks/capacity.py) computes gate sums $(-1,0,0,0,24)$, then uses the actual pair tables for the smallest rectangular array, of dimensions $(2,2,2,4)$. It has 22 ancillas and 82 nonzero source entries. A direct matching recursion gives 32 zero amplitudes and a derivative with 32 independent directions by exact integer elimination. This rectangular example is distinct from the four-qubit theorem. The same script checks 95 pairs of off-diagonal cells and 135 examples of the rounding rule.
* [qubits.py](checks/qubits.py) checks 3,071 entries of the derivative at a matching, 18 rational source tables, 81 cases in a quadratic quotient algebra including 20 double roots, and 60 incidence examples. It also includes a small numerical constructor. Its separate test of 40 numerical graphs gave a maximum residual of about $2.85\cdot10^{-13}$ on the release machine. That value may depend on floating-point arithmetic. The existence proof uses the inverse function theorem, with a direct construction at four sites.

## Rebuild the documents

Use a complete TeX Live distribution with pdfLaTeX, XeLaTeX, TikZ, Palatino math fonts, TeX Gyre and Fandol. The [build script](build.py) copies only the TeX sources and [shared style](pairs.sty) into a temporary directory. It runs three pdfLaTeX passes per paper and two XeLaTeX passes for the Chinese guide with shell escape disabled. Bibliographies and drawings are in the sources.

```sh
python -I -B build.py
python -I -B build.py --check
```

The first command writes PDFs to `build/`. The second builds in a fresh directory and compares the bytes against all three distributed files without replacing them. The release uses TeX Live 2026, pdfTeX 1.40.29, XeTeX 0.999998 and xdvipdfmx 20260317, with `SOURCE_DATE_EPOCH=1798675200` and `FORCE_SOURCE_DATE=1`. Font subsets or metadata can differ across toolchains. A different PDF digest alone is not a failed mathematical check.

## Limits of the checks

The replays were developed within this project. Their success verifies the finite statements and selected algebra, not every logical step of the manuscripts. Neither paper has independent human review or proof-assistant verification. The source-strength objective and the no-rate universality problem are different mathematical models of a design goal. No laboratory probability is inferred.
