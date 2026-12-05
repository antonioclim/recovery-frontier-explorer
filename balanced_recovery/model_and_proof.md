# Balanced-column access-induced reversal and exact noiseless separation

## 1. Model and theorem

Fix an integer \(m\ge 2\), set \(M=2^m\) and \(n=2^{M-2}\). Let \(E\) and \(O\) be the labelled binary matrices formed by all even- and odd-parity columns of length \(M\), respectively, with their first entry normalised to zero. A coordinate may be read once, at unit cost; no cross-block query is allowed. Messages are uniform. The homogeneous independent binary erasure channel (BEC) returns the correct bit with probability \(1-\delta\) and a flagged erasure otherwise. The criterion is whole-message exact recovery and the read bound holds on every history.

For \(d\ge 2\), lift the Cartesian product using a **single common** independent fair bit \(z\):

\[
 \widetilde C(x_1,\ldots,x_d,z)=(C(x_1),\ldots,C(x_d))\oplus z\mathbf1_{nd}.
\]

Both matrices have \(2M^d\) distinct messages, length \(nd\) and balanced columns. Their labelled \(t\)-wise Hamming distances (counts of coordinates nonconstant on a specified set of \(t\) labels) agree for all \(1\le t\le M-1\). At \(B=md+1\),

\[
 V_{\widetilde E}^*(B,\delta)=(1-\delta/2)^B>V_{\widetilde O}^*(B,\delta),\quad 0\le\delta<1.
\]

In fact the deficit is at least \((1-\delta)^B/(2M^d)\). At full access,

\[
 V_{\widetilde O}^{\rm full}(\delta)>V_{\widetilde E}^{\rm full}(\delta),\quad 0<\delta<1.
\]

Full-read ties occur at both endpoints. For one block the lifts are equivalent under a relabelling and coordinate permutation, so the strict full-read conclusion requires \(d\ge2\). Independent complement bits in each block also give a full-read tie. Balanced marginal coordinates need not be distinct partitions: in E the former constant coordinate of each block becomes a repeated observation of the common bit. The theorem does not establish a reversal of the unrestricted optimal code design, practical storage performance, nonvanishing relative distance or a uniform lower bound on the magnitude of the full-read gap.

## 2. Geometry and the hard budget

Use the unnormalised full parity classes modulo complementation. Since \(M\) is even, complementation preserves parity and does not change any even sign character. Averaging a proper even character over either parity class gives zero except for the empty character; its proper-subset assignments can be completed in equally many ways in both classes. The normalised columns thus have equal proper even moments. Any two distinct rows differ in exactly \(n/2\) coordinates. Product rows differ by at most \(nd/2\), so no two are complements; adjoining the common bit is injective. For each fixed product row, the two choices of \(z\) give complementary bits in every coordinate, proving balance.

For a set of lifted labels \(S\), write the indicator that a coordinate is constant as \(2^{1-|S|}\sum_{T\subseteq S,\,|T|\,\mathrm{even}}\prod_{v\in T}\sigma_v\), where \(\sigma_v\in\{-1,1\}\) is the corresponding sign. In a block, each product factors into the sign from the complement labels and the original character indexed by those block labels appearing an odd number of times. Its order is even and at most \(|T|\le |S|\). Thus for \(|S|\le M-1\), all such terms agree in expectation over the two column inventories, including repeated projected labels. Summation over the block coordinates proves the claimed equality.

E contains a constant column and \(m\) columns whose bits label the \(M\) rows bijectively (each binary labelling coordinate is balanced on the base labels and hence has even parity). One former constant coordinate supplies \(z\); the remaining \(md\) selected coordinates together with it form an invertible binary map. All \(2^B\) words occur on these \(B\) coordinates. For any deterministic adaptive policy, condition on a length-\(B\) stream of independent erasure flags in read order (pad a shorter policy with unused flags). A fixed stream with \(J\) accepted observations gives at most \(2^J\) possible transcripts. Each can decode at most one label correctly. Uniformity and flag independence give the bound \(2^J/2^B\); E reaches it for every stream. Averaging gives \((1-\delta/2)^B\). Randomisation cannot exceed a bound valid for each deterministic policy.

For O, every nonconstant first split of the full block has odd-sized children. The larger child has at least \(M/2+1\) labels, so worst-case depth \(m\) is impossible. A proper subset permits all its binary partitions: assign the omitted row(s) to enforce parity and normalise by complementing if necessary. Thus worst-case depth is exactly \(m+1\). For a product in which each query reads one block, the sum of residual worst-case depths is an adversary potential: for each query some feasible child has depth at least the parent's depth minus one. The other block depths remain unchanged. Consequently the sum must decrease to zero before all labels can be distinguished. The argument holds even if \(z\) is disclosed for free, so identifying all O messages requires at least \(d(m+1)>md+1\) queries. On the all-accepted flag event no deterministic O policy distinguishes all lifted labels; at least one of the \(2M^d\) labels must fail. On the other flag events the universal counting bound applies. Averaging gives the asserted strict deficit, including at \(\delta=0\). This is a lower bound on the gap, not an exact expression for the finite noisy O optimum of the lift.

## 3. Full-access reversal: independent derivation

For one block let \(J\) be its random set of unerased coordinates and \(A_C(J)\) its distinct projected words. Write \(\overline A_C\) for their bitwise complements; the empty word is self-complementary. Define

\[
 a_C=\mathbb E|A_C(J)|,\qquad b_C=\mathbb E|A_C(J)\cap\overline A_C(J)|,\qquad u_C=2a_C-b_C.
\]

Uniform prior implies that full-read success is the expected number of distinct projected words divided by the number of labels. Inclusion–exclusion gives \(a_C=\sum_{\emptyset\ne S}(-1)^{|S|+1}\delta^{h_C(S)}\), using the established full-read BEC identity (Lin, Moser & Chen, 2018, https://doi.org/10.1109/TIT.2018.2834924). For a proper nonempty set of \(t\) base labels the number of constant columns is \(2^{M-1-t}\), hence \(h_t=n-2^{M-1-t}\). For the full set the respective distances are \(n-1,n\). Since \(M\) is even,

\[
 a_E=\sum_{t=1}^{M-1}(-1)^{t+1}\binom Mt\delta^{h_t}-\delta^{n-1},\quad
 a_O=a_E+x,\quad x=\delta^{n-1}(1-\delta).
\]

There are two independent ways to establish equality of \(u_C\). First, toggle one fixed non-first row in every column of E to obtain O, up to column order. In the single-block lift, exchanging the two complement labels of that row absorbs the toggle. This preserves the distinct projected union on corresponding erasure masks. Second, use inclusion–exclusion directly on the \(2M\) lifted labels. A subset containing both complement labels of any base row has distance \(n\); its aggregate alternating coefficient is 1, since the total alternating sum over nonempty subsets is 1 and the sum over subsets with at most one lift per base label is \(1-(1-2)^M=0\). For \(t<M\) different base labels, any choice of one lift per base label has distance \(h_t\). For all \(M\) base labels, half the complement assignments select the constant signed partition in E and half in O. Thus for either family

\[
 u=\sum_{t=1}^{M-1}(-1)^{t+1}\binom Mt2^t\delta^{h_t}-2^{M-1}\delta^{n-1}-(2^{M-1}-1)\delta^n.
\]

Therefore \(u_E=u_O\), \(b_O-b_E=2x\). Under common \(z\), the projected set on \(d\) blocks is the union of the Cartesian products of the \(A_C(J_i)\) and their complements. Their intersection is the Cartesian product of the intersections. Independence of the masks yields

\[
 \boxed{V_{\widetilde C}^{\rm full}(\delta)=\frac{2a_C^d-b_C^d}{2M^d}.}
\]

Let \(a=a_E,b=b_E\). The quantity \(a-b\) counts in expectation those projected words lacking their complement. On the event that only E's constant coordinate is accepted, the contribution is 1 with probability \(x\). On the disjoint full-acceptance event it is \(M\) with probability \((1-\delta)^n\), since distinct base words are never complements. Other events contribute nonnegative counts. In particular

\[
 a-b\ge x+M(1-\delta)^n>x\quad(0<\delta<1).
\]

The numerator difference is

\[
 2[(a+x)^d-a^d]-[(b+2x)^d-b^d]
 =2d\int_0^x[(a+t)^{d-1}-(b+2t)^{d-1}]\,\mathrm dt>0.
\]

The integrand is positive since \(a+t>b+2t\) on the interval and \(d-1\ge1\). At \(d=1\) it vanishes. At \(\delta=0,1\) we have \(x=0\) and both full-read values agree. This proves the reversal analytically throughout the open interval; the finite test grid is not its justification.

## 4. Simultaneous balance and rate one-half

For \(M\ge8\), append an identical independent systematic single-parity-check (SPC) code of rank \(\ell=d(n-2m)-1\ge1\), length \(\ell+1\), to both lifted codes. Each appended column is balanced. The total information and physical length are

\[
 K=md+1+\ell=d(n-m),\qquad N=nd+\ell+1=2d(n-m)=2K.
\]

The distances of sets of labels add across the two components, so bounded-order equality and balance persist. E reads the \(md+1\) invertible lift coordinates and the \(\ell\) independent information coordinates. O, even with \(z\) disclosed, needs worst-case \(d(m+1)+\ell>K\), by the same direct-sum potential and the rank of the independent linear code. Thus E attains \((1-\delta/2)^K\) with strict O deficit at the common hard budget for \(0\le\delta<1\). At full access the MAP success factors: the original lift value is multiplied by the same positive SPC success factor

\[
 W_\ell(\delta)=\sum_{e=0}^{\ell+1}\binom{\ell+1}{e}\delta^e(1-\delta)^{\ell+1-e}2^{-\max(0,e-1)}.
\]

Indeed, for \(e\) erased coordinates the number of free erased bits after using the parity equation is \(\max(0,e-1)\). This proves strict full-read reversal and rate one-half together. Example: \(M=8,d=2\) gives \(\ell=115,K=122,N=244\). No enumeration of \(2^{122}\) messages is claimed.

**Lowest-order branch.** for \(M=4\), the SPC formula gives a negative rank and must not be used. Instead append the independent binary repetition code \(\{0000,1111\}\) of rank 1 and length 4. Then \(K=2d+2,N=4d+4=2K\); all columns remain balanced. The worst-case lower bound after disclosing \(z\) is \(3d+1>K\) for \(d\ge2\). The common full-read factor is \(1-\delta^4/2>0\). Direct enumeration at \(d=2\) verifies this branch (64 messages, 12 physical coordinates). This branch deliberately has repeated partitions; it does not assert that repetitions are necessary or optimal.

In both branches minimum distance is exactly two: the lift minimum is \(n/2\), achieved by changing one block with fixed \(z\), and opposite complement labels are at distance at least \(nd/2\). The SPC minimum is two; for the lowest-order repetition branch the lift minimum is two. The relative minimum distance tends to zero as \(d\) grows. No asymptotically good code claim follows.

## 5. Exact noiseless exponent survives both restrictions

For fixed \(M\), let \(\lambda_*=1/\sqrt2\) and

\[
 r_M=\frac{M-3+2\sqrt2}{M}=1-\frac{3-2\sqrt2}{M}<1.
\]

The base O discounted correct-leaf optimum for \(1/2<\lambda<1\) is

\[
 F_O(\lambda)=\lambda^{m-1}+(M-3)\lambda^m+2\lambda^{m+1}.
\]

For completeness, on any proper set of \(s\) labels all partitions are available. The recurrence for discounted correct leaves is \(f(s)=\max\{1,\max_{1\le a<s}\lambda[f(a)+f(s-a)]\}\). A full optimal tree has depths differing by at most one: moving a deepest sibling pair into a shallower leaf increases the score by \((2\lambda-1)(\lambda^j-\lambda^{l-1})>0\) when \(j<l-1\). The full binary tree Kraft equality fixes the multiplicities. Equivalently for \(h=\lfloor\log_2 s\rfloor\), \(f(s)=(2^{h+1}-s)\lambda^h+(2s-2^{h+1})\lambda^{h+1}\), with nonincreasing increments. The closest odd root split \(M/2-1,M/2+1\) maximises the sum, giving \(F_O\). The discounted score tensorises: stopping yields 1, and each informative read acts on only one factor and is bounded by the local recurrence multiplied by the other factors' scores. Induction over residual supports gives the upper bound; sequential optimal trees attain it. This is the specialisation of the prior discounted-score technique, not a claim that tensorisation is new (Ben-David & Blais, 2025, https://doi.org/10.1109/FOCS63196.2025.00038).

Consider either the unpadded lift (rank \(h=0\) appended) or one of the padded constructions with appended independent rank \(h\) (SPC \(h=\ell\) or repetition \(h=1\)). At hard budget \(B=md+1+h\), disclose \(z\) for free. Under perfect observations the linear component's optimal discounted score is \((2\lambda)^h\): each informative query halves an affine space, and further splitting increases the score when \(\lambda>1/2\). Each successful leaf at depth at most \(B\) contributes at least \(\lambda^B\). Hence

\[
 V_{\widetilde O+\mathrm{pad}}^*(B,0)
 \le\frac{F_O(\lambda)^d(2\lambda)^h}{M^d2^h\lambda^{md+1+h}}
 =\lambda^{-1}\left(\frac{\lambda^{-1}+M-3+2\lambda}{M}\right)^d.
\]

At \(\lambda_*\) the upper bound is \(\sqrt2\,r_M^d\). The factor \(\sqrt2\) does not affect the limiting root.

For the matching lower bound, read all \(n\) coordinates of one lifted O block to identify both its label and \(z\); read \(h\) independent appended coordinates. Sequentially decode the remaining \(d-1\) blocks with the depth-multiplicity tree above, stopping at the hard budget. The remaining budget is \(m(d-1)+(m+1-n)\), a constant displacement from the mean-budget scaling for fixed \(M\). Assign each base label of depth \(L\) tilted probability \(q_L\propto\lambda_*^L\) (one label at depth \(m-1\), \(M-3\) at \(m\), two at \(m+1\)). Its mean depth is \(m\). There exist integer empirical types converging to this positive tilted law satisfying the displaced budget: round counts and transfer a bounded number of counts from deepest to shortest labels. Their uniform probability has \((d-1)\)-th root tending to \(\exp(H(q))/M=F_O(\lambda_*)/(M\lambda_*^m)=r_M\), by Stirling's formula. The first block and appended payload are decoded certainly, so this feasible policy gives the lower root. Consequently

\[
 \boxed{\lim_{d\to\infty}V_{\widetilde O+\mathrm{pad}}^*(md+1+h,0)^{1/d}=r_M,\qquad V_{\widetilde E+\mathrm{pad}}^*(md+1+h,0)=1.}
\]

The same proof applies with the appended rank depending on \(d\), because its entire rank cost cancels from the upper bound and the feasible lower construction. In the SPC branch \(K=d(n-m)\), so the asymptotic separation exponent per information bit is \(-\log_2(r_M)/(n-m)\); in the repetition branch \(K=2d+2\), it is \(-\log_2(r_4)/2\). The per-block exponent is unchanged while the exponent per information bit is diluted. The statement concerns perfect reads at the specified budget, not the exact noisy finite O frontier of the lift.

## 6. Exact finite check and adversarial qualifications

For M=4, d=2 and δ=1/2, the unpadded lift has 32 messages and eight balanced coordinates. The optimum at B=5 is E=243/1024, O=239/1024; full-read success is E=3871/8192, O=3977/8192. For the optional repetition branch (64 messages, 12 coordinates, B=6), E=729/4096 and O=721/4096; full-read success E=120001/262144 and O=123287/262144. These are exact rational results from adaptive-tree optimisation and direct projection enumeration. Further checks, including d=1 ties, endpoints, M=8 projection polynomials, raw SPC factors and large dimension arithmetic, are in the verification_results.json.

The arbitrary-distance comparator D in the preceding comparison is a rank-two linear four-message code with the three nonconstant balanced partitions and one repeated partition. It dominates E and O at every one-block budget under BEC, but its labelled distances differ. In particular the D–O full-read gap is δ²(1−δ)². Hence the matched-distance reversal cannot be represented as an unrestricted code-design optimum. The new balanced construction eliminates the constant-column objection only; it does not eliminate redundancy or establish a distance-constrained global optimum across every code. The exact two-family finite-budget polynomial, threshold and Gaussian window in the original unlifted construction are for the unlifted four-message product; they are not automatically transferred to the common-bit lift or padded codes. The fixed-plan minimax benchmark and the ternary boundary retain their separate scopes.


## Absolute recovery at full access

For any fixed interior erasure probability, the all-erased mask yields one projection and every other mask has at most M projections. Thus a_C <= M-(M-1)delta^n < M. The lifted success is at most (a_C/M)^d; independent padding multiplies it by a factor at most one. For fixed M and fixed interior delta both full-read absolute successes therefore tend to zero with d. The strict relative preference is not a guarantee of absolute reliability.
