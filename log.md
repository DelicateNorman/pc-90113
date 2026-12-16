# PC-90113 — UTC 2026-12-16

04:08–04:10. Read #1242. No prior solution found on the initial
all-state search. Downloaded all five sources; located equations
(79),(80) and Conjecture 14.5 in Hadas–Peled, arXiv:2603.27144.
The stated lower bound on balanced probability starts at C log d/d.
Candidate extension to C/d: sample two independent half-cubes,
use a regular bipartite partition-function upper bound at a lower
activity to show total size exceeds .42 p times the half size
(p=lambda/(1+lambda)) with high probability. By symmetry both can
have high occupancy of the same local parity with constant probability.
Global parities reverse across the split. Control cross-collisions
by marginal <= p and Markov; delete them from one half. The preimage
factor for its weighted partition sum is at most (1+lambda)^|first|.
This addresses one direction only. Check sharp constants, strict
cutoffs, literature and the reverse large-deviation bound next.

04:11–04:14. Rechecked Hadas–Peled (HP) Sections 4–9, 14.
Potential sharp upper for lambda>=C log(d)/d: expose one HP anchor
per odd neighborhood by a random dominating tree, then a Z-channel
thinning with probability alpha ~ min(log(1+lambda),1). Pay mutual
information via Shearer on entire stars. Compare with Bern(alpha)
when the anchor is one and its rare mixture with delta-zero otherwise.
Gain (1-x)(1-(1-alpha)^(dx)). Need a one-sided square-root boundary
on the majority extension of phi, and a transfer by commuting square
faces. Low activities need a different argument because bulk corrections
are larger than the sought exponent.

04:14–04:15. To reach C/d for the upper probability bound, the
all-even partition function is too weak a normalization. Fold Q_d
along one coordinate. This yields a two-colour independent-mark
model on Q_(d-1): distinct colours cannot touch, within colours
there is no constraint. Occupied sites have weight lambda and
components have two colours. Try retaining exact small-component
weights in both numerator and denominator, and estimating the
probability of no giant in the residual site-percolation model.

04:16. For percolation sprinkling, a possible geometric tool:
a balanced cut has sum sqrt(charged degrees) of order N even
assigning each edge to either endpoint (induction on half-cubes).
Therefore the cut carries cN edges of maximum degree sqrt d via
vertex capacities. If nearly every vertex has c d neighbors leading
to large seeds, Janson on four-vertex bridges seems sufficient.
Check whether sparse defects can spoil this across a thin cut.

04:18–04:23. Wrote the lower-bound argument using the activity
change 7/8 and a strict 0.42 p M total-size threshold in each half.
At Q5, lambda=5/11, independent bivariate counts via neighborhoods
and deletion agree: 254475 independent sets. The balanced probability
rounds to 0.256673 strictly and 0.638271 inclusively. Checked all
552049 pairs of independent half samples at d=5. The square-transfer
test checked all 65536 even masks at d=5. Located the antecedents
of the regular bipartite bound and the square-root inequality via
OpenAlex, then read the relevant statements in Zhao and Eldan et al.
The Hamming support must use an even cutoff to ensure a gap between
opposite parities.

04:24–04:30. Derived the information bound for an arbitrary law,
not assuming conditional Bernoulli occupation after conditioning on B.
Only the auxiliary marks are independent given the entire odd configuration.
For an independent audit of the entropy accounting, built a pointwise
subprobability reference via Hölder and Jensen. This recovers (13)
and the two extreme cases. The tree's anchor must hit every odd
star; sampling just a random sparse subset would leave uncovered
stars.

04:31–04:35. Verified all mark patterns on stars of sizes 2 through 8.
The first overlapping-star numerical check could not decide an exact
equality at d=2; added integer perfect-power tests for the numerator
and denominator and removed the equality shortcut. Verified 40
reference laws and rejected 4 invalid multiplicities. Added the
normalization obstruction (14) and checked the liminf direction,
including the distinction between fixed and diverging d lambda.
Rechecked the two regimes at the crossover, t versus p, the
constants and strictness, and typeset six pages. Neither the
auxiliary percolation idea nor a low-activity upper probability
estimate outside the stated theorem is claimed.
