# Supplementary Note 8. Exact inverse recovery frontiers and the critical window

## Scope and an optimal policy common to the erasure laws

Use the four-message E and O blocks from Fig. 1. There are $d\geq1$ independent uniform block labels, $4d$ physical coordinates, independent homogeneous BEC erasures with fixed probability $\delta\in[0,1]$, unit costs and at most one read per coordinate. The budget $B$ is a nonnegative integer and applies on every path. No cross-block query or physical coupling is allowed. As in Note 7, $s=1-\delta$, $z_0=(2-\delta)^{-1}$. A surviving label set is defined by nonerased observations. The posterior for every compatible label is uniform, since the likelihood of its transcript is the product of the same erasure and nonerasure factors. This statement remains true for any unknown fixed $\delta$ for which the transcript has positive probability. A deterministic decoder may choose the first surviving label in a fixed order.

For an informative read, the transformed probabilities of the three outcomes are $\delta z_0,sz_0,sz_0$. An uninformative read can be deleted: its flag can instead be emulated independently, for a known channel, without consuming budget. Randomisation cannot increase the optimum for a known channel; the pointwise optimal policies constructed below require no such flag emulation. The O length law is given in Note 7. The E block has a constant coordinate and three distinct balanced coordinate partitions (the two information coordinates and their exclusive-or). Initially every nonconstant unread coordinate is informative. After one nonerased informative observation, every other unread nonconstant coordinate separates the two surviving labels. A second nonerased informative observation identifies the label. Thus, until identification or exhaustion, the next informative choice is immaterial. Two transformed nonerasure outcomes occur with combined probability $2sz_0$ at each informative step. The auxiliary informative length of E is two if the first two reads are both nonerased, and three otherwise. The generating polynomial before the change of measure is

$$P_{E,\delta}(z)=4s^2z^2+\delta(4-3\delta)(2-\delta)z^3.$$

Let $P_{O,\delta}(z)=P_\delta(z)$ from Note 7. For either family $C\in\{E,O\}$ put $p_{C,j}=[z^j]P_{C,\delta}(z)\,z_0^j$. The coefficients are nonnegative and sum to one. The independent auxiliary streams argument in Note 7 applies to E as well as O. For a fixed local stream all informative choices have the same evolution up to relabelling; adaptive interleavings only determine which block consumes the next draw from its own stream. Consequently every policy that reads whenever budget and an informative unread coordinate remain uses exactly $\min(T_{C,d},B)$ informative reads, where $T_{C,d}$ is the sum of $d$ independent lengths with the stated law. This statement concerns the changed measure, not actual physical read times. The policy maximises the transformed payoff pathwise and achieves

$$V_C^\star(B,\delta)=4^{-d}\mathbb E[z_0^{-\min(T_{C,d},B)}].$$

In particular E's optimum saturates by $3d$ and O's by $4d$. At $\delta=0$, E's length is identically two; O's law is supported on 1, 2 and 3. At $\delta=1$, all observed values erase and both successes are $4^{-d}$ at every budget. The work-conserving policy (for example first informative unread coordinate of the first unfinished block, then the first compatible label per block) is optimal for every $\delta$ without knowing it. No estimation of the physical parameter is needed by the policy. Only the evaluation of its success uses that parameter.

## Exact marginal value, inverse budgets and a robust certificate

Write $r=2-\delta=z_0^{-1}$. The exact marginal value of one additional unit of budget is

$$V_C^\star(B+1,\delta)-V_C^\star(B,\delta)=4^{-d}(r-1)r^B\Pr(T_{C,d}>B).$$

This follows by subtracting the two payoffs for each integer length. It establishes monotonicity without a concavity assumption. The sequence need not have decreasing increments. The optimum plateaux at the full-read value. For a target $\alpha\in[0,1]$, define $B_C(\alpha,\delta)$ to be the least budget with $V_C^\star(B,\delta)\geq\alpha$, or declare infeasible if $\alpha>V_C^\star(4d,\delta)$. For a positive optimum budget, the certificate consists of the inequalities

$$V_C^\star(B-1,\delta)<\alpha\leq V_C^\star(B,\delta).$$

For $B=0$ only the right inequality is required. Infeasibility is certified by the full-read upper limit. Computing the length coefficients by integer convolution takes $O(d^2)$ arithmetic operations and $O(d)$ coefficient storage. One prefix sum of weighted coefficients and one suffix sum of their masses give all integer-budget values in another $O(d)$ arithmetic operations. Binary search on the common-denominator numerators finds the least feasible budget with $O(\log d)$ comparisons. This count excludes bit lengths, input/output and exact-rational normalisation costs.

If $0\leq\delta_1\leq\delta_2\leq1$, a reader observing BEC($\delta_1$) can emulate BEC($\delta_2$) by independently discarding some nonerased outputs, using probability $(\delta_2-\delta_1)/(1-\delta_1)$ when $\delta_1<1$. Every virtual query consumes the actual physical cost, including discarded outputs. This simulation preserves the pathwise budget, and proves $V_C^\star(B,\delta_1)\geq V_C^\star(B,\delta_2)$, with the case $\delta_1=1$ trivial. For a fixed but unknown common erasure parameter in $[\delta_{\mathrm{lo}},\delta_{\mathrm{hi}}]$, any policy has worst-case success at most the known-law optimum at $\delta_{\mathrm{hi}}$. The single work-conserving policy above attains the known-law optimum at every parameter, so it attains this upper bound. In particular,

$$V_C^{\mathrm{rob}}(B,[\delta_{\mathrm{lo}},\delta_{\mathrm{hi}}])=V_C^\star(B,\delta_{\mathrm{hi}}).$$

Here the robust value maximises the worst-regime probability of exact whole-message recovery over all admissible policies.

The robust minimum budget is therefore exactly $B_C(\alpha,\delta_{\mathrm{hi}})$, and the optimistic minimum is $B_C(\alpha,\delta_{\mathrm{lo}})$. This result requires a common homogeneous BEC parameter, fixed during the experiment. It does not cover heterogeneous, time-varying or message-dependent erasure or coupled physical states. Nor does it imply that the ordering of two codes is monotone in erasure. An interval from a device requires separate justification; the theorem does not assign a confidence level to it.

A sensitivity certificate also follows by using the same message, the same independent uniforms for physical erasure flags and the same work-conserving policy for both parameters. Until the first differing flag, queries and outcomes coincide. At each common query, the conditional probability of a different flag is $\delta_2-\delta_1$, by independence of unused flags. Pad any stopped path with unused virtual draws. At most $B$ such draws are needed; hence the probability that decisions differ is at most $1-(1-\delta_2+\delta_1)^B$. With pointwise optimality and monotonicity this gives

$$0\leq V_C^\star(B,\delta_1)-V_C^\star(B,\delta_2)\leq1-(1-\delta_2+\delta_1)^B.$$

The bound is conservative and may be replaced by the exact endpoint values. At $B=0$ the right side is defined to be zero. At budgets above the informative saturation point, that point can be used instead of $B$.

For one block and interval $[2/5,1/2]$, the optimistic and robust inverse certificates are as follows. In particular the E representation is robustly infeasible at target $73/100$, although its optimistic optimum uses three reads. The O representation meets that target in four reads throughout the interval. At target $11/20$ the O minimum rises from two reads to three whereas E needs two at both endpoints. These are exact statements about the specified channel, not physical measurements.

| Target | Family | Optimistic minimum | Robust minimum | Robust full-read success |
|---|---|---:|---:|---:|
| 0.55 | E | 2 | 2 | 23/32 |
| 0.55 | O | 2 | 3 | 47/64 |
| 0.73 | E | 3 | Infeasible | 23/32 |
| 0.73 | O | 4 | 4 | 47/64 |

## The joint critical window

Define $H_C(d,B,\delta)=\mathbb E[z_0^{\max(B-T_{C,d},0)}]$. Then $V_C^\star=4^{-d}z_0^{-B}H_C$ and the relative optimum at any common budget is $H_O/H_E$. The normalising factor may be greater than one away from the original hard budget and is not asserted attainable there. The E law has mean $\mu_E(\delta)=3-(2sz_0)^2$. At the critical erasure $\delta_c$ of Note 7, $\mu_E(\delta_c)>2$, whereas $\mu_O(\delta_c)=2$. Let $\sigma_c^2$ be the variance of the O law at $\delta_c$, and

$$\mu'_c=\frac{2(3\delta_c^2-8\delta_c+5)}{(2-\delta_c)^3}.$$

For fixed real $x,b$, take $\delta_d=\delta_c+x/\sqrt d$ and $B_d=2d+\lfloor b\sqrt d\rfloor$. These are admissible for sufficiently large $d$. The same result holds if the erasure sequence differs from this expression by $o(d^{-1/2})$, and the budget differs by $o(\sqrt d)$ with integer budgets. The exact limiting relative optimum is

$$\lim_{d\to\infty}\frac{V_O^\star(B_d,\delta_d)}{V_E^\star(B_d,\delta_d)}=\Phi\left(\frac{\mu'_c x-b}{\sigma_c}\right).$$

Proof: the independent four-point O length law in each row of this triangular array is bounded and has variance converging to the positive $\sigma_c^2$. The centred, variance-normalised sum obeys the central limit theorem (or the uniform Berry–Esseen bound below). Smoothness of the coefficients at the interior $\delta_c$ implies $\sqrt d(\mu_O(\delta_d)-2)\to\mu'_c x$. Thus $\Pr(T_{O,d}\geq B_d)$ converges to the stated normal probability. The contribution from $T_{O,d}<B_d$ tends to zero: for a fixed positive integer $K$, it is bounded by $z_0^K+\Pr(B_d-K\leq T_{O,d}<B_d)$; the second term tends to zero by the CLT and the first can be made arbitrarily small, since $z_0$ stays bounded away from one. The E mean remains strictly above two, with bounded variance, so Chebyshev's inequality gives $\Pr(T_{E,d}\geq B_d)\to1$. Since this tail is at most $H_E\leq1$, $H_E\to1$. Combining the limits proves the formula. Numerically $\mu'_c\simeq1.191372839$, $\sigma_c\simeq1.034989334$ and $\mu'_c/\sigma_c\simeq1.151096731$. The case $x=b=0$ recovers the critical half limit of Note 7. This is a joint budget–erasure scaling statement for four-message products; neither a universal storage threshold nor a claim about the full-access reversal of other families follows from it.

## A finite normal-approximation error bound

For an interior erasure parameter let $\mu,\sigma^2,\rho_3$ be the O length mean, variance and third absolute central moment. Use $\eta=0.56\rho_3/(\sigma^3\sqrt d)$. The classical uniform Berry–Esseen inequality with this conservative absolute constant bounds the distance of the standardised sum CDF from $\Phi$ by $\eta$ (main reference 16). Taking left limits at the integer threshold $B$ gives a tail approximation error of at most $\eta$. Every atom has probability at most $2\eta$, by comparing left and right limits to the continuous normal CDF. Summing the geometrically weighted atoms below $B$ therefore yields

$$\left|H_O-\Phi\left(\frac{d\mu-B}{\sigma\sqrt d}\right)\right|\leq\varepsilon,\qquad \varepsilon=\eta\left(1+\frac{2z_0}{1-z_0}\right).$$

Writing $N=\Phi((d\mu-B)/(\sigma\sqrt d))$ and using $H_E>0$, the relative optimum error obeys

$$\left|\frac{H_O}{H_E}-N\right|\leq\frac{\varepsilon+1-H_E}{H_E}.$$

Both $H_E$ and the exact ratio can be computed without approximating a Gaussian CDF. This bound is useful for explaining convergence; it can be loose, particularly for small $d$, small $H_E$ or $z_0$ close to one. It is not used to certify a required recovery probability. The exact rational frontier and predecessor inequality are used for that purpose. Neither the central limit theorem nor the Berry–Esseen inequality is new; the specific normalisation, finite optimum and joint scaling law identify the transition of these code families.

## Focused computational audit

The new exact module `frontier14.py` calculates both length laws with rational arithmetic, convolves integer numerator coefficients and evaluates all budget numerators with a common denominator. The check script `check14.py` includes independent raw-mask dynamic programming that maximises over every unread coordinate, separate evaluation of a fixed work-conserving policy and independent full-read projection enumeration. On seven rational erasures including 0 and 1, for one and two blocks and every budget up to $4d$, each of the 196 raw optimum comparisons and 196 fixed-policy comparisons agreed exactly. The 28 full-read checks, 376 inverse certificates, 168 adjacent budget inequalities, 588 parameter inequalities and 588 coupling-bound checks agreed. The 588 robust endpoint checks reuse these evaluated frontiers; they are not independent experimental observations. There are 84 orientation/coordinate-order checks and 28 above-saturation checks. Separate parity checks verify 268 proper distances, 512 proper-subset partition availability cases, 14 full-read gap identities and 20 exact discounted split optima. These mathematical checks do not constitute a physical benchmark.

For the critical-window illustration, 27 selected configurations use $d=16,64,256$, $x,b\in\{-1/2,0,1/2\}$ and erasures rounded to a rational denominator $10^6$; the exact ratio and absolute successes are retained as fractions in `Critical_Window_14_Exact.json`. A separate unweighted transcript-generating polynomial implementation reproduces 18 values at the central rational erasure. At $b=0$ and the central erasure $0.245122$, the respective finite ratios are approximately 0.64637, 0.58000 and 0.54115, approaching the critical prediction 0.5. The largest error against the finite normal approximation among the 27 configurations is approximately 0.19458; for $d=256$ it is approximately 0.04116. One conservative error bound exceeds one. The finite normal approximation and its error bound are rendered numerically; all design certificates remain rational. These results explicitly retain finite discrepancies and do not treat agreement with the limiting curve as a proof.
