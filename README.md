# Photonic pair sources

**Keren Wang and GPT-6.3 Astra (AI system)** · Research preprints · 31 December 2026 · [v1.0.0](https://github.com/Patr1ck2005/photonic-pair-sources/releases/tag/v1.0.0)

[两页中文导读](guide-zh.pdf) · [Verification guide](CHECKS.md) · [Full offline bundle](https://github.com/Patr1ck2005/photonic-pair-sources/releases/download/v1.0.0/photonic-pair-sources-v1.0.0.zip) · [BibTeX](CITATION.bib)

If every source emits a pair, where should the excitation in a W state come from? A symmetric output turns out to require an asymmetric optimal design. A related question asks how many extra sites are needed to generate *any* state when the rate is unrestricted.

| Paper | Main result | Files |
| --- | --- | --- |
| **Optimal pair sources for exact W states** | Sharp rate and all optimizers at every even size. Complete weighted answer at four sites. | [PDF, 23 pages](w-state.pdf) · [TeX](w-state.tex) |
| **Four-qubit universality and the sharp ancilla count for photonic pair sources** | Every four-qubit tensor with no ancillas. A sharp leading constant for universal state preparation. | [PDF, 11 pages](capacity.pdf) · [TeX](capacity.tex) |
| **中文导读** | 从六站 W 态和四比特的三种配对讲起。 | [PDF, 2 页](guide-zh.pdf) · [TeX](guide-zh.tex) |

## 1. Exact W states at fixed strength

Each unordered pair of sites carries an arbitrary complex table of amplitudes for the colors at its two ends. The output tensor $H$ is the coherent sum of products of these tables over perfect matchings. Write $S$ for the sum of their squared Frobenius norms, counting each edge once.

For even $n=2m\ge4$ let $N=n-1$. Require equal nonzero amplitudes on the $n$ words with one excitation and zero on all other words. Allow extra local colors and no ancillas. The sharp normalized rate is

$$
\max \frac{\lVert H\rVert^2}{S^m}
= \frac{n (N!!)^2}{(mN)^m (N^2+1)} .
$$

Every optimizer singles out one site. On pairs avoiding that root the only entry is the ground pair with amplitude one. On incident pairs the amplitudes exciting the root and its partner are respectively $1/\sqrt{N^2+1}$ and $N/\sqrt{N^2+1}$. This describes all optimizers up to overall scaling, site phases and relabeling.

| Sites | 4 | 6 | 8 | 10 |
| --- | ---: | ---: | ---: | ---: |
| Maximum rate | 1/10 | 1/65 | 9/3136 | 49/83025 |

At six sites the root can be excited in all 15 matchings. Any other specified site can be excited in just three. Its fivefold amplitude compensates exactly. The proof shows that arbitrary complex interference cannot improve this rate.

[Gu, Chen, Zeilinger and Krenn, Fig. 9](https://arxiv.org/pdf/1812.09558#page=9) gave the weighted graph and amplitude ratio. [Rajasekaran's W-state project](https://github.com/rrajasek95/krenn-conjecture/blob/ae4d76b08a6d59c1f134de0b52bed2f44cb844b6/research/w-state-design/README.md) gave the normalized construction, optimality under structural restrictions and an unrestricted upper bound. The new conclusion here is global optimality and rigidity for arbitrary tables. At $n\ge6$ the proof gives a stronger reciprocal-gradient inequality for a zero hafnian. It includes the [six-site scalar question, Eq. (5)](https://github.com/rrajasek95/krenn-conjecture/blob/ae4d76b08a6d59c1f134de0b52bed2f44cb844b6/notes/w-state-unrestricted-response-bound-2026-09-27.md#3-a-concrete-sufficient-route-to-the-six-site-global-optimum).

At four sites the scalar argument fails. Using the full tensor gives a boundary effect. For weights $(1,1,1,\epsilon)$ the optimum approaches $3/20$ as $\epsilon$ decreases to zero through positive values. At zero it is $1/6$.

## 2. Which states are reachable?

An ancillary site must be matched and has one accepted local output. The construction allows arbitrary complex weights and separate local projections. It imposes no rate constraint.

* **Four qubits.** The sum of the three pairing products reaches every complex tensor, including the exceptional cases where a generic-rank argument would not decide the question. Thus $\kappa_2(4)=0$.
* **Up to two excitations.** On any even $n\ge4$ qubits all amplitudes on words of weight zero, one or two can be prescribed independently with zero higher weights and no ancillary sites.
* **Universal cost.** Let $\kappa_d(n)$ be the fewest ancillas sufficient for every tensor on $n$ sites with $d$ levels. For $n\ge3$, $d\ge2$ and $D=d^n$,

$$
\sqrt{2D}-nd \le \kappa_d(n) \le \sqrt{2D}+O(D^{9/20}).
$$

In particular $\kappa_d(n)/d^{n/2}\to\sqrt2$ uniformly as $D$ grows. The argument uses the parameter count, regular-zero graph and register encoding of [Kumar, Srinivasan, Rithish MR and Ramadas N](https://github.com/Quantum-Research-Center/quantumexperiments/blob/4511b306936d345babe1363aa0d7850719d12ec3/paper/ancilla.pdf). A rectangular four-site construction separates both orders of every label pair using two signs. It improves their leading upper constant of $3/2$ to the counting lower constant. These results address [their question 1 and the four-qubit case of question 3](https://github.com/Quantum-Research-Center/quantumexperiments/blob/4511b306936d345babe1363aa0d7850719d12ec3/paper/ancilla.tex#L964-L971).

## Verification

Download the [offline bundle](https://github.com/Patr1ck2005/photonic-pair-sources/releases/download/v1.0.0/photonic-pair-sources-v1.0.0.zip) or check out the tag. From the extracted directory run the following commands.

```sh
python -I -B verify.py --hashes
python -I -B build.py --check
```

The first command uses Python 3.9 or newer and the standard library. It checks file digests, polynomial certificates, interval coverage and supporting examples. The second additionally requires the TeX toolchain and compares all three rebuilt PDFs byte for byte. For other TeX versions use `python -I -B build.py` to generate new copies. See [CHECKS.md](CHECKS.md) for the exact scope, inputs and expected counts.

The W proof uses exact finite computations at even sizes 6 through 100. Four sites and all even sizes from 102 onwards are proved by hand. The preparation paper is analytic throughout. Its examples include an explicitly labeled floating-point test. Neither paper claims an optimal laboratory success probability.

## Remaining questions

The full weighted optimum beyond four sites, the sharp lower-order term in the universal ancilla count, and the exact worst-case counts for five and six qubits are not settled by these papers. Allowing joint entangled projections changes the model.

## Authorship and status

Keren Wang selected the direction and commissioned the study. GPT-6.3 Astra, an AI system, developed the proofs, wrote the manuscripts and programs, and performed the checks. The two implementations for the finite proof are part of this project. These are research preprints without peer review, independent human validation or proof-assistant formalization.
