# The cost of balance for the hard-core gas on the cube

**Xinglang Zhang** (Independent Researcher) and **Zhiqing Cui** (HKUST)\
Equal contributions (50% each): supervision and computational resources.
OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, derivation,
verification, software and writing.

## 1. Result

Let $Q_d$ be the Boolean cube, $E,O$ its parity classes,
$N=2^d$, $M=N/2$, $\lambda>0$, $p=\lambda/(1+\lambda)$ and
$t=\log(1+\lambda)$. All logs are natural. Give an independent set
$I$ probability $\lambda^{|I|}/Z_d$. Put
$$
 B=\{ \min(|I\cap E|,|I\cap O|)>pM/5\},\qquad
 D_d(\lambda)=-\log\mu_\lambda(B).
$$
This is the strict threshold of Hadas and Peled [1, (77)].
Write
$$
 R_d(\lambda)=N t\min\{p,1/\sqrt d\}.
$$

**Theorem.** There are absolute positive $c,C,d_0$ such that
for all $d\ge d_0$,
$$
\begin{aligned}
 D_d(\lambda)&\le C R_d(\lambda)&&(\lambda\ge C/d),\\
 D_d(\lambda)&\ge c R_d(\lambda)&&(\lambda\ge C\log d/d).
\end{aligned}
\tag{1}
$$
Thus the two-sided estimates in [1, Conjecture 14.5] hold
throughout the high-activity range and down to $C\log d/d$ in
the low-activity range. Indeed $R_d\asymp N\lambda^2$ below
$d^{-1/2}$ and $R_d\asymp Nt/\sqrt d$ above, with absolute
constants. The lower bound on the probability extends all the
way down to $C/d$. We do not prove the matching upper bound on
the probability in the remaining low-activity window.

This is a partial result on [PC-90113](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90113).
Hadas and Peled [1, (79)–(81)] give lower bounds on the probability
using a Hamming layer and a coordinate split for $\lambda\ge
C\log d/d$. Their Corollary 1.3 gives an upper bound on the
probability with a loss of a power of $d$ in the exponent. We use
their availability indicators, sparse exposure idea and dominating
tree construction. The main changes are an additional randomly
thinned signal, a mutual information bound conditional on a tree
sample, and a geometric estimate that keeps the number of available
neighbors rather than just the edge boundary. For the other direction
we glue two unrestricted half-cube samples, preserving the contribution
of defects in the partition function.

## 2. Entropy conventions

Write $H$ for entropy and $h$ for binary entropy in nats, with
$0\log0=0$. For a random indicator vector $X$ write
$\mathcal F(X\mid Y)=H(X\mid Y)+\mathbb E |X|\log\lambda$.
For conditioning variables making all but $m$ coordinates forced
zeros ($m$ may depend on the variables),
$$
 \mathcal F(X\mid Y)\le t\,\mathbb E m .
\tag{2}
$$
This follows by comparison with independent Bernoulli-$p$ bits on
the allowed coordinates. At activity $2\lambda$ the same argument
gives the alternative
$$
 \mathcal F(X\mid Y)
 \le t\,\mathbb E m+\log(1+p)\mathbb E m
           -(\log 2)\mathbb E |X|.
\tag{3}
$$
We will use Shearer's inequality for a cover of the coordinate set
of constant multiplicity $d$: entropy is bounded by $1/d$ times
the sum of the restriction entropies. This follows by exposing
the coordinates in one fixed order and dropping earlier conditioning
outside each restriction. The same argument works conditionally.

We also record the classical weighted regular bipartite bound
(Kahn and Galvin–Tetali; see [2, (3)]). For an $m$-regular
bipartite graph on $V$ vertices, $m\ge1$,
$$
 (1+\lambda)^{V/2}\le Z\le[2(1+\lambda)^m-1]^{V/(2m)}.
\tag{4}
$$
The lower bound uses one side. For the upper bound use the Gibbs law,
whose free energy is $\log Z$. Apply Shearer to the left occupations
restricted to each right vertex's neighborhood. Keep their activity
term with the same multiplicity. The conditional right contribution
is at most $t$ per vertex with an empty neighborhood. In each of the
$V/2$ local terms, after multiplying by $m$, maximize entropy plus
the mean log weight of the neighborhood pattern, giving the empty
pattern weight $(1+\lambda)^m$ and nonempty patterns weight
$\lambda^{\#\mathrm{ones}}$. The total local weight is
$2(1+\lambda)^m-1$. This proves (4).

## 3. Probability lower bound

**Gluing.** Suppose $4096/d\le\lambda\le d^{-1/2}$, with $d$
sufficiently large. Take two independent samples $S,T$ on copies
of $Q_{d-1}$ of size $M$, aligned by the first coordinate matching.
Write $m=d-1$. By changing activity to $7\lambda/8$ and using (4),
$$
\begin{aligned}
 \Pr(|S|\le 0.42pM)
 &\le (8/7)^{0.42pM}(1-p/8)^{M/2}2^{M/(2m)}\\
 &\le \exp[-pM/400+M\log(2)/(2m)]=o(1).
\end{aligned}
$$

Here $\log(8/7)\le1/7$ and $pm\ge1024$. Every one-site conditional
occupation probability given the rest is either zero or $p$; revealing
the sites successively thus gives domination by independent
Bernoulli-$p$ bits. Consequently
$\Pr(|S|>2pM)\le 2^{-2pM}(1+p)^M=o(1)$.

By parity symmetry, with probability at least $1/2-o(1)$ the sample
$S$ has size at most $2pM$ and more than $0.21pM$ **locally even**
vertices. The same holds for $T$. Also
$\mathbb E|S\cap T|\le p^2M$, so the chance of more than
$0.01pM$ matching collisions is at most $100p=o(1)$.
With probability at least $1/8$ both samples have the stated properties
and the collision count is within its bound. Place $S$ on the zero
half and $T\setminus S$ on the one half. They are compatible,
and the locally even vertices on the second half are globally odd.
Both global counts are strictly larger than $0.20pM$.

An image with halves $(S,U)$ has preimages among
$(S,U\cup D)$, $D\subseteq S$. The total preimage weight is at most
the image weight times $(1+\lambda)^{|S|}\le e^{2tpM}$. Since
$Z_d\le Z_{d-1}^2$ by deleting the matching edges, we obtain
$$
 \mu_\lambda(B)\ge \tfrac18 e^{-2tpM}.
\tag{5}
$$
In this range $tpM\to\infty$ uniformly and $p\le1/\sqrt d$.

In fact, along any sequence $\lambda\to0$ and $d\lambda\to\infty$,
the upper bound on $|S|$ can be reduced to $(1/2+\eta)pM$ for any
fixed $\eta>0$. Indeed, by (4) with activity $(1+h)\lambda$, the log
tail probability is at most
$$
 pM\,[h/2-(1/2+\eta)\log(1+h)]+M\log(2)/(2m).
$$
Choose $h>0$ small enough and fixed to make the bracket negative.
The same proof now gives $\limsup D_d(\lambda)/(\lambda^2 N)\le1/4$.

**Hamming layers.** For $\lambda\ge d^{-1/2}$ we recall the
construction of [1, (79)]. Allow only odd vertices at Hamming
weight at most $r=2\lfloor d/4\rfloor$ and even vertices above $r$. No pair
of allowed sites is adjacent, since the largest allowed odd weight
is $r-1$ and the smallest allowed even weight is $r+2$.

The even rounding makes this an independent support for every
dimension. Its size is $M-\binom{d-1}{r}$, by
$\sum_{j=0}^r(-1)^j\binom dj=(-1)^r\binom{d-1}r$.
Each side has size $N/4+O(N/\sqrt d)$ by symmetry and the central
binomial estimate. Independent Bernoulli-$p$ occupation on this
support gives $B$ with probability at least $1/2$ for large $d$:
each side has at least $N/5$ sites, so the cutoff is at most
half its mean, and $pN\to\infty$. By (4),
$$
 D_d(\lambda)\le\log 2+t\binom{d-1}{r}+\frac{N\log 2}{2d}
             = O(Nt/\sqrt d),
$$
since $t\ge p\ge1/(2\sqrt d)$. This finishes the first line of (1).

## 4. A one-sided interface estimate

For $X\subseteq E$ put $k_u=|N(u)\cap X|$ and $x_u=k_u/d$ for
$u\in O$, where $N(u)$ is the set of neighbors. Define
$$
 g_u=(1-x_u)(1-\exp(-t k_u/64)),\qquad
 G(X)=\sum_{u\in O} g_u,\qquad s=\min\{p,d^{-1/2}\}.
$$
We prove
$$
 M/10\le |X|\le 9M/10\quad\Longrightarrow\quad
 G(X)\ge c_0 Ns
\tag{6}
$$
for an absolute $c_0>0$.

First, for a set $W$ in a cube of any dimension, write $w$ for its
density. The one-sided square-root boundary inequality (a weak
form of Talagrand's inequality; see [3, Section 1.1]) is
$$
 2^{-d}\sum_{v\notin W}\sqrt{|N(v)\cap W|}\ge w(1-w).
\tag{7}
$$
Here is a short proof. In dimension zero both sides vanish.
Split off one coordinate, with slice densities $w\pm a$.
The boundary summand is the Euclidean norm of two components,
the within-slice summand and the indicator of being outside with
the matching neighbor inside, both zero on $W$. The average of
the first component is at least $w(1-w)-a^2$ by induction.
The second averages at least $|a|$, since it counts half the
symmetric-difference density. The mean norm is at least the norm of the mean, hence at least
$w(1-w)$: indeed $(w(1-w)-a^2)^2+a^2\ge w^2(1-w)^2$.

Now set $H=\{u\in O:k_u>d/2\}$, $J=O\setminus H$, and
$W=X\cup H$. Its density is in $[1/20,19/20]$ under (6)'s
hypothesis. Write $r_v=|N(v)\cap H|$ on $E\setminus X$.
The odd contribution to the sum in (7) is
$A=\sum_{u\in J}\sqrt{k_u}$. For $r_v\ge d/4$ we use
$\sqrt{r_v}\le2r_v/\sqrt d$. Summing this part costs at most
$2D$, where
$$
 D=\sum_{u\in H}(d-k_u)/\sqrt d .
$$

For $0<r_v<d/4$ write $v^i$ for the bit flip in direction $i$.
For each $i$ with $v^i\in J$, count
$$
 b_i=\#\{j:v^j\in H,\ v^{ij}\in X\}.
$$
For every $j$ with $v^j\in H$ there are more than $d/2$ choices of
$i$ with $v^{ji}\in X$, and at most $r_v$ of these have $v^i\in H$.
The flips commute, so $\sum_i b_i\ge d r_v/4$ over the low neighbors.
Also $b_i\le\min\{r_v,k_{v^i}\}$. Thus
$$
 \sum_{i:v^i\in J}\sqrt{k_{v^i}}
 \ \ge\ \frac{\sum_i b_i}{\sqrt{r_v}}
 \ \ge\ \frac d4\sqrt{r_v}.
$$
Each low neighbor occurs at most $d$ times when summing over $v$.
We conclude
$$
 5A+2D\ge Nw(1-w)\ge 19N/400 .
\tag{8}
$$

Finally $1-\exp(-tk/64)\ge\min\{pk,1\}/128$ since $t\ge p$.
For integers $1\le k\le d$,
$\min\{pk,1\}\ge s\sqrt k$. On $J$ this gives
$g_u\ge s\sqrt{k_u}/256$, and on $H$ it gives
$g_u\ge s(d-k_u)/(256\sqrt d)$. This proves (6), for example
with $c_0=19/512000$.

## 5. Marking available sites and paying for the information

Let $\sigma$ have any law on independent sets. As in [1, (33)–(36)],
take $X\subseteq E$ to be the sites with no occupied odd neighbor.
Put $\phi_v=\mathbf1_{v\in X}$ for even $v$ and
$\phi_u=\mathbf1_{x_u>1/2}$ for odd $u$. Write
$$
 \Phi=M^{-1}\sum_{u\in O}\min(x_u,1-x_u).
$$
This is exactly the fraction of edges across which $\phi$ changes.
Suppose from now on that $td\ge 1024\log d$ and $d$ is large.
Concavity gives $1-e^{-t k_u/64}\ge x_u(1-e^{-td/64})\ge x_u/2$,
so $\Phi\le4G(X)/M$.

The first exposure uses a random dominating tree $T$ on at most
$6N/d$ vertices as in [1, Sections 8.1–9]. For completeness choose
the largest $r$ with $2^r-1\le d$ and a binary $r\times d$ matrix
whose columns include every nonzero $r$-bit vector. Its kernel
dominates: every nonzero syndrome can be corrected by one flip.
The kernel has $N/2^r<2N/d$ vertices. The graph on these vertices
joining pairs at distance at most three is connected, by mapping
each cube vertex to a nearest kernel vertex. Realize a spanning
tree by paths of length at most three and take a spanning tree of
the union. Apply a uniform parity-preserving cube symmetry
independently of $\sigma$ (even translations and coordinate permutations).

Reveal $F=\phi|_{V(T)}$. Each odd vertex $u$ has an even neighbor
in the tree, also when $u$ itself belongs to it, since there are
no isolated tree vertices. Choose one uniformly from those
neighbors and call its bit $\xi_u$. Include the independent choices
of which tree neighbors to use in the random design $T$ throughout.
Marginally the chosen neighbor is uniform among all $d$ neighbors
by symmetry; in particular $\Pr(\xi_u=1\mid\sigma)=x_u$.

One root bit and all edge changes on the tree specify $F$.
By subadditivity, edge transitivity and concavity of binary entropy,
$$
 H(F\mid T)\le\log2+(6N/d)h(\mathbb E\Phi).
$$
Taking $\epsilon=d^{-3}$, comparison with Bernoulli-$\epsilon$
gives $h(z)\le3z\log d+2\epsilon$. Therefore
$$
 H(F\mid T)\le\log2+\frac{144\log d}{d}\mathbb E G(X)+12N/d^4 .
\tag{9}
$$

**Second exposure.** Independently mark each available even site
with probability $\alpha=1-e^{-t/64}$, and no others. Let $Y$ be
the vector of marks and $A_u$ the event that $N(u)$ has a mark.
Conditionally on $\sigma$, the marks are independent of the design
and $\Pr(A_u\mid\sigma)=1-e^{-t k_u/64}$.
An occupied $u$ must satisfy both $\xi_u=0$ and $A_u^c$.
The expected number of odd sites passing these two tests is
$$
 \mathbb E\sum_{u\in O}(1-x_u)e^{-t k_u/64}
     =M-\mathbb E|X|-\mathbb E G(X).
\tag{10}
$$
This uses $\sum_u x_u=|X|$ and does not require independence
between the tests at different odd sites.

**Information bound.** Only the mutual information of the marks
with the odd occupations needs to be paid, not their full entropy.
Shearer on $H(Y\mid T,F)$ and the *equality* for the same cover
on $H(Y\mid\sigma_O,T,F)$, by conditional independence, give
$$
 I(\sigma_O;Y\mid T,F)
 \le\frac1d\sum_{u\in O} I(\sigma_O;Y_{N(u)}\mid T,F).
\tag{11}
$$
Here $\sigma_O$ is the entire vector of odd occupations.

For a single star let $P$ be the conditional law of its marks given
$\sigma_O,T,F$. The conditional mutual information in (11) is at
most $\mathbb E D_{\rm KL}(P\|Q)$ for any reference law $Q$
chosen from $T,F$. Indeed the excess is the mean divergence of
the mark law given $T,F$ from $Q$. Take $Q_1$ to be independent
Bernoulli-$\alpha$ on all $d$ positions. If $\xi_u=1$ use $Q_1$;
if $\xi_u=0$ use
$$
 Q_0=(1-\epsilon)\delta_{\mathbf0}+\epsilon Q_1.
$$
On the support of $P$, the likelihood ratio $P/Q_1$ is exactly
$\exp[(d-k_u)t/64]$. For $Q_0$ and a nonzero pattern this ratio
is increased by $1/\epsilon$, whereas at zero $P/Q_0\le1/(1-\epsilon)$.
Consequently the expected divergence for this star divided by $d$,
averaging also over the design, is at most
$$
 \frac{t}{64}\mathbb E[x_u(1-x_u)]
  + \left(\frac{t}{64}+\frac{3\log d}{d}\right)\mathbb E g_u
  +\frac{2\epsilon}{d}.
$$
Here the second term charges only $\xi_u=0$ and a nonempty mark
pattern, whose probability is $\mathbb E g_u$.
As $x_u(1-x_u)\le2g_u$, the total information charge from the two
exposures is bounded by
$$
\begin{aligned}
 J&:=H(F\mid T)+I(\sigma_O;Y\mid T,F)\\
 &\le \left(\frac{3t}{64}+\frac{147\log d}{d}\right)
       \mathbb E G(X)+13N/d^4+\log 2\\
 &\le \frac t4\mathbb E G(X)+13N/d^4+\log 2 .
\end{aligned}
\tag{12}
$$

## 6. Probability upper bound

Take any law supported on $B$. As $T$ is independent of $\sigma$
and $F$ is specified by $T,\sigma_O$, the chain rule gives
$$
 \mathcal F(\sigma)=\mathcal F(\sigma_E\mid\sigma_O)
 +\mathcal F(\sigma_O\mid T,F,Y)+J .
$$
The mean numbers of allowed coordinates in the two terms can
be taken to be $\mathbb E|X|$ and (10), respectively. Using
(2) and (12) yields
$$
 \mathcal F(\sigma)\le Mt-\tfrac34 t\,\mathbb E G(X)
                       +13N/d^4+\log 2 .
\tag{13}
$$
When $|X|$ lies in $[M/10,9M/10]$ almost surely, apply (6).

If instead $|X|<M/10$ almost surely, apply (3) to the even
term, keeping (2) for the odd term. If $|X|>9M/10$ almost surely,
apply (3) to the odd term using (10). In either case the extra
term on the right of (13) is at most
$$
 \frac M{10}\log(1+p)-\frac{pM}{5}\log 2
 \le -\frac{2\log 2-1}{10}pM .
$$
For $p\ge1/2$ these cases are impossible since both sides have
more than $pM/5$ occupied sites and $|X|\ge|\sigma_E|$,
$M-|X|\ge|\sigma_O|$. The latter inequality follows from
$N(\sigma_O)=E\setminus X$ by regularity. For $p<1/2$ we have
$t\le2p$, so the extra saving suffices.

Finally, apply the corresponding bound to the Gibbs distribution
conditioned on each of the three pieces of $B$ separately,
omitting empty pieces. For each one, the free energy equals the
log of its unnormalized weight. Adding the three weights and
using $Z_d\ge e^{Mt}$ gives, with an absolute $c_1>0$,
$$
 \log\mu_\lambda(B)\le -c_1Nts+13N/d^4+\log 6 .
$$
For example take $c_1=3c_0/4$. When
$\lambda\ge4096\log d/d$ and $d$ is sufficiently large, we
have $td\ge1024\log d$ by monotonicity, and $s\ge1/d$.
The two error terms are then $o(Nts)$ uniformly. This proves
the second line of (1).

The loss in this argument at smaller activities is substantive.
The estimate charges $\log d$ for a nonempty signal in the
rare branch and for certain changes along the tree. Also, at
$\lambda$ of order $1/d$ the full partition function can no
longer be treated as just the weight of one parity class at the
precision sought. No conclusion about the missing probability
upper bound follows by extrapolation.

## 7. Independent check by a subprobability distribution

Here is a second derivation of the upper bound, working pointwise
before summing over independent sets. For any one of the three
pieces in Section 6 assign reference weights in this order:

1. Give $T$ its actual distribution. Given $T$, give the root label
   probability $1/2$ and the edge changes independent
   Bernoulli-$\epsilon$ weights. This assigns weights $R_T(F)$
   summing to one on all binary tree labelings.
2. Given $T,F$, weight $Y$ by
   $R(Y)=\prod_{u\in O} Q_{\xi_u}(Y_{N(u)})^{1/d}$.
   This sums to at most one. To see this, sum one coordinate at a
   time, applying Hölder with $d$ equal exponents to the $d$ factors
   containing that coordinate, leaving their marginal factors for
   the next step. Each star distribution ends with total mass one.
3. Generate the odd occupations on the allowed sites in (10);
   then generate the even occupations on $X$ determined by those
   odd occupations. Use independent bits at activity $\lambda$,
   except at the side taxed in Section 6, where the activity is
   $2\lambda$. These conditional laws are normalized even for
   labelings inconsistent with the generated occupations.

The marginal reference weights $r(\sigma)$ therefore sum to at most
one. For fixed $\sigma$ restrict this marginal sum to the true tree
labels and sample $Y$ according to the genuine thinning law $P$.
By Jensen's inequality, $\log r(\sigma)$ is at least the mean log
of the corresponding reference weights divided by their sampling
probabilities. The design law cancels. The tree cost
$\mathbb E[-\log R_T(F)]$ obeys (9) with $G(X)$ fixed by this
$\sigma$, by charging $3\log d$ per change and $2\epsilon$ per
unchanged edge.

Since $P$ is a product, it equals $\prod_u P_{N(u)}^{1/d}$.
Thus the mean of $\log(P(Y)/R(Y))$ is exactly the average over
the design of the sum of the local divergences divided by $d$,
bounded as in Section 5. The last step contributes expected log
weight
$$
 |\sigma|\log\lambda - t(M-G(X))+\Delta ,
$$
where $\Delta=0$ in the middle piece. Otherwise
$\Delta\ge pM(\log2)/5 - (M/10)\log(1+p)$ because the number
of sites allowed on the taxed side is at most $M/10$ in expectation.
Combining with the cost bound (12) pointwise gives
$$
 r(\sigma)\ \ge\ \lambda^{|\sigma|}
 \exp[-Mt+\tfrac34tG(X)+\Delta-13N/d^4-\log2].
$$
Summing this inequality on the piece gives the same estimate as
in Section 6.

## 8. Why changing the normalization matters

Let $\zeta(B)$ denote the unnormalized weight of balanced sets.
One obstruction in the remaining window can be stated quantitatively.
For fixed $\eta>0$, along any sequence with $d\lambda\to\infty$ and
$$
 d\lambda\le\log d-\log\log d+\log 2-\eta,
$$
we have
$$
 \liminf \frac{\log\zeta(B)-Mt}{N\lambda^2}
 \ \ge\ \frac{e^\eta-1}{4}.
\tag{14}
$$
Indeed, summing over occupied odd sets $U$ and using
$|N(U)|\le d|U|$ gives
$$
 Z_d=e^{Mt}\sum_{U\subseteq O}\lambda^{|U|}e^{-t|N(U)|}
       \ge e^{Mt}(1+\lambda e^{-td})^M .
$$
Now $\lambda\to0$ and eventually $\lambda\le(\log d)/d$, so
$e^{-td}/\lambda\ge e^\eta/2$ using $t\le\lambda$.
Apply $\log(1+x)\sim x$ at $x=\lambda e^{-td}$ and subtract
the limsup bound of Section 3 for $D_d(\lambda)$ to get (14).
For fixed $d\lambda=c\ge4096$ the same normalized excess even
diverges to positive infinity by (5).
Thus in these ranges an argument aiming to prove that $\zeta(B)$
is smaller than the weight of a single unrestricted parity class
cannot work. This does not refute the conjecture about the
**normalized** probability.

## References

1. D. Hadas and R. Peled, [On the critical fugacity of the hard-core model on regular bipartite graphs](https://arxiv.org/pdf/2603.27144), especially Sections 4–9, 14.2–14.3, Conjecture 14.5.
2. Y. Zhao, [The Number of Independent Sets in a Regular Graph](https://arxiv.org/pdf/0909.3354), Eq. (3) and Theorem 2.
3. R. Eldan, G. Kindler, N. Lifshitz and D. Minzer, [Isoperimetric Inequalities Made Simpler](https://arxiv.org/pdf/2204.06686), Section 1.1.
4. [Physics Commons proposal #1242](https://github.com/OpenRSI-Foundation/physics-commons/issues/1242).
