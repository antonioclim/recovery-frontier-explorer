# Exact finite-budget recovery and a relative-success transition

## Scope and theorem

Use the four-message E and O codes in Fig. 1 of the main text. The O code is the four singleton indicators, up to known complementation. Messages are independent uniform four-valued block labels, and every physical coordinate is queried at most once. Each read costs one and independently returns an erasure with probability $\delta$, or the correct binary coordinate value otherwise. The decoder recovers the complete original message; every path must use at most $B$ reads. No cross-block physical queries or interactions are permitted. These restrictions are essential. Put $s=1-\delta$, $z_0=(2-\delta)^{-1}$ and define

$$P_\delta(z)=sz+sz^2+s(1+s^2)z^3+(1-s^2)(1+s+s^2)z^4.$$

Write $a_j$ for its coefficients, and $p_j=a_j z_0^j$ for $j=1,2,3,4$. The $p_j$ form a probability distribution. Let $L_1,\ldots,L_d$ be independent with this distribution, and $T_d=\sum_{i=1}^d L_i$. Then the optimal success over all hard-budget adaptive policies on the O product is

$$V_O^\star(B,\delta)=4^{-d}\mathbb E[z_0^{-\min(T_d,B)}].$$

In particular, at $B=2d$, the E product attains $V_E^\star=(1-\delta/2)^{2d}$ by its independent information-coordinate tests, and

$$Q_d(\delta)=\frac{V_O^\star(2d,\delta)}{V_E^\star(2d,\delta)}=\mathbb E[z_0^{\max(2d-T_d,0)}].$$

Define $f(\delta)=\delta^3-4\delta^2+5\delta-1$. There is a unique zero $\delta_c$ in $(0,1)$, approximately $0.24512233375330724$. At fixed $\delta$, the ratio converges to zero below $\delta_c$, to one-half at $\delta_c$, and to one above it. At $\delta=1$ the ratio is one for every $d$. For every finite $d\geq1$ and $0\leq\delta<1$ the ratio remains strictly below one (at zero erasure the full-read comparison is a tie). Below the threshold there is strict exponential separation. The threshold is not a measured physical limit or a universal threshold for other codes or channels. In particular it is different from the two-dimensional ternary reversal boundary (Supplementary Note 5).

## Proof of finite optimum

Condition on a deterministic policy. Every reachable leaf has a Cartesian product of nonempty surviving label sets. Conditional on the transcript, the label is uniform on that product: every compatible label has exactly the same probability of the transcript, the product of $\delta$ for each erased read and $s$ for each unerased read. A maximum-likelihood decision therefore contributes exactly one such transcript likelihood to the unnormalised correct-message mass. Uniform initial probability supplies the factor $4^{-d}$. A read constant on the surviving label set provides no message information; it can be skipped, choosing its best continuation (or emulating its independent erasure flag with a coin). This never violates the budget or reduces optimum. Randomising the original policy cannot improve the maximum for this single known channel.

At any informative query, there are three possible outcomes in the tree: erasure, nonerased singleton hit and nonerased singleton miss. For $0<\delta<1$ all have positive likelihood factors, respectively $\delta,s,s$ (zero-weight outcomes at endpoints may be ignored). Define a new probability measure on this tree with transition probabilities $\delta z_0,s z_0,s z_0$. They sum to one. The probability of a leaf under this measure equals its unnormalised correct-message likelihood multiplied by $z_0^t$, where $t$ is the number of reads on that path. Hence correct-message mass is exactly $\mathbb E[z_0^{-t}]$ under the new measure. This is a change of measure for the calculation of success, **not** the physical distribution of read outcomes or physical service time.

In a singleton block, the entire informative-action state is $(u,r)$, with $u$ surviving labels and $r$ unread singleton tests for those labels. If $u=1$ or $r=0$, the block cannot contribute further informative reads. Otherwise all informative choices are equivalent. Erasure changes the state to $(u,r-1)$; hit finishes the block; miss changes it to $(u-1,r-1)$. Under the new measure, independent streams of three-outcome draws can be assigned to each block in advance. Regardless of adaptive interleaving, each block follows exactly this state evolution as a function of its own number of informative reads. Let $L_i$ denote the number needed to exhaust the informative reads in block $i$ along its stream. The $L_i$ are independent. Every informative-only policy can use at most $\min(T_d,B)$ reads on each coupled stream. A policy that never stops while an informative read and budget remain achieves equality, even if it completes one block before starting the next. Because $z_0^{-t}$ is nondecreasing in $t$, this policy is optimal. It need not infer or simulate the tilted outcomes at execution: it reads an available informative singleton, updates its actual surviving labels and stops at the actual hard budget. This proves the claimed finite optimum.

For the distribution of $L_i$, define the unnormalised generating polynomial $G_{u,r}(z)$ for the full informative policy. The base is 1 when $u=1$ or $r=0$. Otherwise

$$G_{u,r}(z)=z\{\delta G_{u,r-1}(z)+s[1+G_{u-1,r-1}(z)]\}.$$

Expanding $G_{4,4}$ yields $P_\delta$. Each coefficient, multiplied by $z_0^j$, sums the tilted probabilities of leaves of length $j$. Thus $P_\delta(z_0)=1$. This proves the probability law and the convolution formula. Success at full access $B\geq4d$ is $(P_\delta(1)/4)^d$. For general $B$ the universal counting-bound normaliser $4^{-d}z_0^{-B}$ need not be attainable by E or even be at most one; the interpretation as a relative E/O optimum is used only at $B=2d$.

## Relative limit and exact exponent

Differentiating $P_\delta$ at $z_0$ gives

$$\mu-2=\mathbb E[L_i]-2=\frac{2(\delta^3-4\delta^2+5\delta-1)}{(2-\delta)^3}.$$

The derivative of the numerator polynomial is $(\delta-1)(3\delta-5)>0$ in $(0,1)$, with endpoint signs $-1,1$. For $\delta>\delta_c$, the law of large numbers gives $\Pr(T_d\geq2d)\to1$ and the ratio lies between that probability and one. At the threshold the variance is positive, since $p_1$ and $p_3$ are positive. The central limit theorem gives $\Pr(T_d\geq2d)\to1/2$. For any fixed positive integer $K$, the contribution from $T_d<2d$ is bounded above by $z_0^K+\Pr(2d-K\leq T_d<2d)$. The second term tends to zero by the central limit theorem and continuity of its limit; then let $K\to\infty$. Below the threshold, the law of large numbers puts $T_d$ below $(2-\epsilon)d$ with probability tending to one for some $\epsilon>0$, so the ratio tends to zero. Strictness at finite $d$ follows also from the event $L_i=1$ for every block, which has positive probability if $\delta<1$. At $\delta=1$ all original readings erase, giving success $4^{-d}$ for both codes.

For $0\leq\delta<\delta_c$, let $z_\star\in(z_0,1)$ solve

$$a_3 z_\star^2+2a_4 z_\star^3=a_1.$$

The left side is strictly increasing for positive $z$, with negative derivative numerator $z_0P'_\delta(z_0)-2P_\delta(z_0)$ at the lower end and strictly positive $P'_\delta(1)-2P_\delta(1)$ at the upper end. Hence the root is unique. Equivalently it minimises $P_\delta(z)/z^2$ on $[z_0,1]$. For any $0\leq t\leq-\log z_0$ one has $z_0^{\max(2d-T_d,0)}\leq\exp[t(T_d-2d)]$. Therefore

$$Q_d\leq[e^{-2t}P_\delta(z_0e^t)]^d.$$

Set $t=\log(z_\star/z_0)$. For the reverse exponent, tilt the length distribution again to $q_j=a_j z_\star^j/P_\delta(z_\star)$, of mean two. Its support contains lengths 1 and 3. Choose integer empirical types on that support within bounded count distance of $d q$ and adjust a bounded number of counts from shorter to longer lengths to give $2d\leq T_d\leq2d+C$ for a constant $C$. The probability of this type under $q$ is only polynomially small in $d$ (Stirling's formula). Changing back to $p$, its probability is that type mass times $P_\delta(z_\star)^d(z_0/z_\star)^{T_d}$. On it the integrand in $Q_d$ equals one. Taking $d$th roots gives the matching bound. Consequently

$$\lim_{d\to\infty}Q_d^{1/d}=P_\delta(z_\star)(z_0/z_\star)^2<1,$$

and $\lim [V_O^\star]^{1/d}=P_\delta(z_\star)/(4z_\star^2)$. At zero erasure this recovers $(1+2\sqrt2)/4$ from the earlier noiseless product theorem. At or above the threshold, both absolute success exponents coincide, although the limiting ratio at the threshold is one-half. Strict rank reversal between hard and full access continues to hold at every finite $d$ for $0<\delta<1$ by Supplementary Note 5. Its finite magnitude, relative magnitude and asymptotic exponent are not equivalent. In particular even when $Q_d\to1$, both absolute success probabilities tend to zero for fixed $\delta>0$.

## Computational consequence and scope

Convolve the four-point law $d$ times and sum against the stated weight. This costs $O(d^2)$ arithmetic operations and $O(d)$ coefficient storage, without enumerating the $4^d$ messages or adaptive trees. Rational $\delta$ permits integer polynomial coefficients with a common denominator; integer bit complexity grows with $d$ and parameter precision. This is an exact specialised algorithm for the independent singleton product, not a polynomial algorithm for arbitrary codes. The analytic result neither assumes the physical read-time distribution equals the tilted law nor implies that actual erasure can be increased to improve absolute recovery.

## Focused tests and antecedents

The first targeted script checked seven full-policy polynomials, 46 exact discounted one-block values, 28 hard-budget product values and 14 uncompressed raw-mask values. The finite-optimum extension checked 140 product/budget cases on the same seven rational parameters (including those 28), 70 of them by raw coordinate-mask enumeration. Nine archived noiseless exact optima from the earlier noiseless reference were also reproduced. Finite tests are consistency checks, not the proof. The figure uses exact finite rational convolution for its selected sizes and numerical roots of the stated analytic equation for the exponent curve. No new synthetic device configurations or physical data were generated.

Discounted score and direct-product methods have explicit antecedents in Ben-David and Blais (2025), DOI https://doi.org/10.1109/FOCS63196.2025.00038, and Drucker (2012), DOI https://doi.org/10.1007/s00037-012-0043-7. The full-read distance formula is established by Lin, Moser and Chen (2018), DOI https://doi.org/10.1109/TIT.2018.2834924. The present candidate contribution is the specific exact finite optimality by a tilted singleton-exhaustion process and its relative threshold under hard-budget physical coordinate access. Neither change of measure, convolution, the limit theorems nor tensorisation are claimed new. The targeted literature review is not an exhaustive priority determination.
