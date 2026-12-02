# Fixed-tolerance separation under bounded joint discrepancy

This construction strengthens the varying-tolerance example in T1 of `Mathematical_foundations.md`. The labels T1–T6 refer to that supporting note. The new result is a fixed-design, deterministic, pointwise-regret theorem. It does not concern adaptive completion or a probability distribution.

## T1+ — Finite, unbounded relative loss with fixed tolerance and uniformly bounded utilities

Let the nominal state be s in {-d,d}, with d=1/10. Let the common latent discrepancy satisfy |u| <= min(L x,U), where x>=0, U=1/5, and L>=1. Let the instrumental error satisfy |v|<=t, t>=0. The performances to be maximised are

    H_1 = 1/2+s+u, H_2 = 1/2-s-u.

The fixed tolerance is epsilon=1/25. Both performances lie in [1/5,4/5] for every x,t and every L. Consider two equal-cost probes, with common terminal qualification cost:

    A: y=s+u+v;
    B: y=s.

Only one probe may be selected. In the factorised version of A, replace the observation occurrence of u by u', with |u'|<=min(L x,U), independently admissible of u. Retain the joint performance pair (H_1,H_2), and factorise only the observation block from the performance block conditional on s. Thus both marginal blocks are exactly preserved, with no probabilistic interpretation. B is unchanged.

Put e=epsilon/2=1/50 and m=min(L x,U). The exact failure regions are

    F_joint,A = {(x,t)>=0 : t>e, Lx+t>=d},
    F_product,A = {(x,t)>=0 : Lx+t>=d},
    F_joint,B = F_product,B = {(x,t)>=0 : Lx>d+e}.

### Proof

Write z=s+u. Alternative 1 is unacceptable exactly if z<-e; alternative 2 is unacceptable exactly if z>e. For joint A, a conflicting observation exists iff the observation intervals of some positive violating z>e and some negative violating z'<-e intersect. If t<=e this cannot occur: z-z'>2e>=2t. If m+t<d, m<d, and the two nominal components have disjoint observation intervals and fixed opposing signs of z, so A is sufficient. Conversely, when t>e and m+t>=d, choose z in [d-m,d+m] intersect (e,t]. This intersection is nonempty because d>e, d-m<=t and t>e. Its reflection -z is admissible in the opposite nominal component. Both permit y=0 and strict opposing violations. As U>=d, m+t>=d iff Lx+t>=d. This establishes the first region including its open boundary t=e.

For product A, if m+t<d the observation identifies s and the score sign is fixed. Otherwise the nominal observation bands intersect. In the two nominal components the performance realisation u=0 gives z=d and z=-d, which already invalidate opposite decisions; independent admissibility of u' makes the same observation possible in both. The second region follows. For B, the nominal state is identified exactly. Both alternatives can be invalidated inside that component iff m>d+e. Since U>d+e, this is equivalent to Lx>d+e. Equality is safe. Every support is nonempty; all conditions are pointwise.

Now restrict to the common nonnegative ray (x,t)=(r,r/10), r>=0. For every L>=1, the exact radii and endpoint status are

    R_joint(A) = 1/5 (failure only above the radius),
    R_product(A) = 1/(10L+1) (failure at the radius),
    R_joint(B) = R_product(B) = 3/(25L) (failure only above the radius).

Indeed, the t>e condition on joint A requires r>1/5, at which Lr+r/10>d. The other thresholds follow directly. For L>=1,

    1/(10L+1) < 3/(25L) < 1/5.

Therefore A uniquely maximises the true critical radius and B uniquely maximises the radius in the product model. The relative loss of true robustness from using the product-optimal design is exactly

    R_joint(A)/R_joint(B) = 5L/3.

This ratio is unbounded while epsilon, d, U and the performance range are fixed, and all radii are positive and finite. QED.

### Interpretation and boundaries

The result strengthens the original T1, which varied tolerance and nominal gap. Here the admissible latent set expands with sensitivity L and saturates at a fixed cap. L is not held fixed; the theorem does not disprove a bound under a uniform sensitivity restriction or a lower bound on every true radius. The same normalisation of r is used for both designs within an instance. The ratio is not unbounded absolute regret, measured sensor performance or a statement about correlation coefficients. The cap keeps all scores normalised for arbitrary r. The construction is an exact counterexample to preservation of optimal design by within-component observation/score marginal productisation.

The three failure regions also give an analytic two-dimensional atlas; in particular, the lower vertical threshold of joint A at x is max(e,d-Lx), included only if d-Lx>e. Product A has threshold max(0,d-Lx), included; B has threshold 0 included for Lx>d+e, and no vertical failure otherwise. These strict endpoint distinctions are checked against the IBC implementation and an independent original-tuple Fourier–Motzkin reference. The capped latent family falls entirely within T2's rational polyhedral model.

## Relation to the supporting derivations

T2 supplies a finite exact factored representation via common infinitesimal basis cover (IBC); T3 supplies ray queries and the exact two-dimensional atlas; T4 separates fixed-dimension polynomial evaluation from NP-complete failure and coNP-complete sufficiency with variable dimensions, and establishes W[1]-hardness in the nonuniform-width subclass. T5 supplies valid coupled witness cuts under conditionally rectangular measurement residuals. The companion supporting note gives the proofs and limitations. Priority of this precise construction in the international literature has not been established. Classical quantifier elimination, parametric bases and DDID are credited rather than presented as inventions.
