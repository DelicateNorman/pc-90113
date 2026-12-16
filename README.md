# PC-90113 · The cost of balance for the hard-core gas on the cube

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST).
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
verification, programming and writing.

[Six-page paper](proof.pdf) · [Proof and references](proof.md) ·
[Work log](log.md) · [Redacted research tools](trace/actions.jsonl)

**Partial result on [PC-90113](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90113).**
For $N=2^d$, $p=\lambda/(1+\lambda)$ and the event $B$ that both
parity counts are strictly greater than $pN/10$, let
$R=N\log(1+\lambda)\min(p,d^{-1/2})$. For sufficiently large $d$:

- The **cost** $-\log\mu_\lambda(B)$ is at most $C R$ uniformly for
  $\lambda\ge C/d$.
- It is at least $c R$ uniformly for $\lambda\ge C\log d/d$.

This proves the proposed order on the full high-activity range
and on the upper portion of the low-activity range. The missing
direction for smaller activities is a probability **upper** bound.

The main source is [Hadas and Peled](https://arxiv.org/pdf/2603.27144),
especially Sections 4–9, (77), (79)–(81) and Conjecture 14.5.
We use their sparse tree exposure together with an additional random
marking channel. Its mutual information is bounded on overlapping stars.
A square-face count translates a one-sided vertex boundary estimate into
the required interface cost. Section 7 checks the argument independently
using Hölder on reference weights. In the opposite direction, a gluing
argument on two unrestricted half-cubes extends the probability lower
bound. Section 8 quantifies an obstruction to using the weight of one
parity class for normalization.

## Reproduction

The proof is analytic, for expert review. There is no official checker.
From this directory run with the Python standard library (tested on 3.12):

```sh
python3 -ISB cutoff.py
python3 -ISB geometry.py
python3 -ISB channel.py
```

[Recorded checks](check_output.txt). The first script compares bivariate
independent-set counts by vertex deletion and neighborhood enumeration.
It checks strict versus inclusive thresholds at the calibration point,
and preimage weights coefficient by coefficient for the gluing map.
The second checks the commuting-square transfer for all even-side masks
through dimension five. The third enumerates local mark probabilities
and bounds sums of overlapping reference weights using rational root
enclosures. Four wrong exponents are rejected. None of these small
examples substitutes for the uniform estimates in the paper.

To typeset with Pandoc and TeX Live:

```sh
pandoc proof.md -H style.tex -V geometry:margin=23mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -o proof.pdf
```

Original text and data: CC BY 4.0. Original code: Apache-2.0.
External excerpts retain their attribution and terms.
