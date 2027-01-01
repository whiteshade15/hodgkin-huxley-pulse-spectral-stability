# Spectral stability of the Hodgkin-Huxley pulse (1952, 18.5 °C): computer-assisted proof
Cyrus White (whiteshade15), with an AI assistant (Claude, by Anthropic). No human has checked this proof.

## 0. Model and statement
Depolarisation is positive, units are mV and ms. φ = 3^1.22 (18.5 °C). Rates of 1952: α_m = x((V-25)/10), β_m = 4e^{-V/18}, α_h = 0.07e^{-V/20}, β_h = 1/(e^{(30-V)/10}+1), α_n = x((V-10)/10)/10, β_n = e^{-V/80}/8, where x(u) = u/(1-e^{-u}), x(0) = 1.
I(V,m,h,n) = 36n⁴(V+12) + 120m³h(V-115) + 0.3(V-10.613), C = 1. With space rescaled, s = t - x/θ and K = 2Rθ²C/a, the cable equations are

  V_t + V_s = V_ss/K - I,   g_t + g_s = φ(α_g(V)(1-g) - β_g(V)g),   g = m, h, n.   (1)

A pulse is a bounded, non-constant stationary solution of (1) that tends to the rest state E0 as s → ±∞. With q = V' it solves y' = F(y;K) in R⁵: V' = q, q' = K(q+I), g' = φ(α_g(1-g)-β_g g).

Linearisation around the pulse: LU = (p''/K - p' - F_V p - Σ F_g r_g ; -r_g' - S_g r_g + G_g p), where F_V = ∂I/∂V, F_g = ∂I/∂g, S_g = φ(α_g+β_g), G_g = φ(α_g'(1-g)-β_g'g), on L²(R;C⁴) with domain H²×H¹×H¹×H¹.

**Theorem (computer-assisted).** Let Kc = 10.43805106010112369227648623831857912185866977197832623694584313175797668937586036832413375 and W = 6.4·10⁻⁷⁴. There is K* in [Kc-W/2, Kc+W/2] for which the system has a pulse. For every pulse from this tube (every K* in the interval for which the orbit followed here stays in the block N of section 3 for all s ≥ T; section 3 gives at least one):
(i) the essential spectrum of L lies in {Re λ < -1/10};
(ii) the only eigenvalue of L in {Re λ ≥ -1/10} is λ = 0;
(iii) 0 is an algebraically simple eigenvalue.

Not claimed: nonlinear stability (section 7), uniqueness of K* inside or outside the interval, the slow pulse, other temperatures. That this is the so-called fast pulse is a numerical identification.

## 1. Rest state and unstable manifold (hh.h, prof.h, tube.c)
- E0: sign change of I(V, m∞, h∞, n∞) on an interval of width 2^-(p-61), p the working precision. Everything after is computed on the resulting ball.
- The unstable rate μ0(K) is the root of χ(μ) = μ² - Kμ - K(F_V + Σ F_gG_g/(μ+S_g)); the sign change is checked.
- Unstable manifold: y(σ) = E0 + Σ_{k≤40} c_kσ^k + z(σ), σ = σ0e^{μ0 s}, c_1 = (1, μ0, G_g/(μ0+S_g)), (kμ0 - A)c_k = nonlinear part, with A = DF(E0). Write y_40 for the polynomial part. The residual g = F(y_40) - μ0σy_40' vanishes to order 41, so by Cauchy |g(σ)| ≤ sup_{|σ|=2^-8}|g|·(2^8σ)^41. The remainder z is the fixed point of z(s) = ∫_{-∞}^s [F(y_40+z)-F(y_40)+g]dτ among functions O(σ^41). If Λ bounds the norm of DF on the ball and 41μ0 > Λ, this is a contraction and |z(σ)| ≤ sup|g|(2^8σ)^41/(41μ0-Λ). Norm: maximum weighted by (1, 11, 0.02, 0.05, 0.05).
- Derivative in K: the coefficients are differentiated formally. At fixed σ the remainder z_K = ∂_K z satisfies μσz_K' = DF(y+z)z_K + [DF(y+z)-DF(y)]∂_K y_40 + ∂_K g + (z_q + I(y+z) - I(y))e_q - μ'(K)σz', where y = y_40. The four sources are bounded: the first with |DF(y+z)-DF(y)| ≤ 2Λ/Θ, where Θ is the largest factor for which y+ζz stays in the doubled ball for |ζ| ≤ Θ (Schwarz lemma in ζ, Λ bounding |DF| on that ball); the second by Cauchy; the third by Λ|z|/K; the last by 41|μ'|Z, since |μσz'| ≤ Λ|z|+|g| ≤ 41μZ, where Z is the bound on |z|. Then divide by 41μ0-Λ. The bound on |y-E0| used for the left tail is computed on the whole ball of K.

## 2. The tube (tube.c)
- Centre (K = Kc): high-order Taylor series in ball arithmetic (about 1,000 bits). If |F_j| ≤ r_j/R on the complex polydisc of radii r_j around the point, the solution is analytic for |s| < R and stays in the polydisc, so the remainder of order n is ≤ r_j(h/R)^{n+1}/(1-h/R), with h ≤ R/4. α_m and α_n have a removable singularity: on complex balls close to it they are evaluated through the power series of (1-e^{-u})/u.
- Other K: orbit(K) = orbit(Kc) + (K-Kc)·D, where D encloses ∂_K y over the whole interval (mean value theorem, component by component). D satisfies D' = DF·D + (q+I)e_q. It is enclosed by a Lohner scheme (QR basis), with matrices computed on the whole tube.
- At each step the program stores the series in s of the ten coefficients F_V, F_g, S_g, G_g with their remainders.

## 3. Existence (block.py)
Linear coordinates z = P⁻¹(y-E0), with z1 unstable and z_s ∈ R⁴. For y in the block N = {|z_s| ≤ b, |z1| ≤ Lb}, z' = Mz with M ∈ P⁻¹DF(N)P, since N is convex and contains E0. Let ν bound the largest eigenvalue of the symmetric part of M_ss. The program checks m11L - |M_1s| > νL + |M_s1|L², m11 - |M_1s|/L > 0 and κ = -(ν+L|M_s1|) > 0. Then
- the cone {|z1| ≥ L|z_s|} is invariant in N; in it |z1| grows exponentially with constant sign, and the orbit leaves N through |z1| = Lb;
- as long as |z1| < L|z_s|, |z_s| decays at least like e^{-κs}.

At time T = 16 the whole tube is in the interior of N, and the orbits of the two ends K = Kc ± W/2 are in the cone with opposite signs. The K that leave with z1 > 0 and those that leave with z1 < 0 form two disjoint non-empty open subsets of the interval. By connectedness some K* is in neither. Its orbit stays in {|z1| < L|z_s|}, so it tends to E0, and |z_s| decreases. It is not constant.

Effective rate: κ depends on the size of the box. With the ladder x_j = |z_s(T)|·0.8^j, the time spent between x_j and x_{j+1} contributes at most (x_j-x_{j+1})/κ(x_j) to ∫|z_s|, so ∫_T^∞|z_s| ≤ |z_s(T)|/κ_eff, with κ_eff in the output.

## 4. Essential spectrum (block.py)
Let L0 be the constant-coefficient operator at rest. L - L0 is multiplication by continuous functions tending to 0 at infinity: the deviations from rest of F_V and F_g (first component), G_g and S_g (component r_g). As p ∈ H² and r_g ∈ H¹, it is compact from the domain H²×H¹×H¹×H¹ to L² (Rellich on bounded intervals, small norm at infinity). So L and L0 have the same essential spectrum. By Fourier transform, the spectrum of L0 is {λ : λ + ik ∈ spec(J_{k²/K}), k ∈ R}, where J_σ = J0 - σe1e1^T and J0 is the matrix of the space-independent linearisation at rest. The program shows spec(J_σ) ⊂ {Re < -1/10} for all σ ≥ 0, by the Routh-Hurwitz criterion for the shifted polynomial: the quantities to be positive are polynomials in σ with non-negative coefficients and positive constant term.

Consequences, on Ω = {Re λ ≥ -1/10}:
- L0 - λ is invertible, so L - λ is Fredholm of index 0, and every λ ∈ Ω that is not an eigenvalue is in the resolvent set.
- The matrix A∞(λ) of the first-order system (section 5) has no purely imaginary eigenvalue, so the number of those with positive real part is constant on the connected set Ω. For real λ → +∞, an eigenvalue μ with Re μ ≥ 0 is a root of μ² - Kμ - K(λ+F_V) - KΣF_gG_g/(μ+λ+S_g) = 0, where the sum is O(1/λ). By Rouché there is exactly one such root, close to √(Kλ). Hence A∞(λ) has one eigenvalue with positive real part and four with negative real part for every λ ∈ Ω.

The criterion also holds with 0.44 in place of 1/10. This covers the boxes of section 5, which extend about 10⁻¹³ to the left of -1/10.

## 5. Evans function (evans.c)
LU = λU is equivalent to Y' = A(s,λ)Y, Y = (p,q,r): p' = q, q' = K(q+(λ+F_V)p+ΣF_g r_g), r_g' = G_g p - (λ+S_g)r_g. Let μ(λ) be the unstable eigenvalue of A∞(λ), and v(λ) = (1, μ, G_g/(μ+λ+S_g)), ℓ(λ) = (μ-K, 1, KF_g/(μ+λ+S_g)) its right and left eigenvectors, analytic in Ω. The solution Y⁻ ~ e^{μs}v(λ) at -∞ spans the solutions bounded at -∞. Define

  D(λ) = lim_{s→+∞} e^{-μ(λ)s} ℓ(λ)Y⁻(s,λ) / ℓ(λ)v(λ).

D is analytic in Ω and real on the real axis. λ ∈ Ω is an eigenvalue if and only if D(λ) = 0: if D ≠ 0, Y⁻ grows; if D = 0, Y⁻ lies in the stable space and decays.

Computation:
- Each step gives the fundamental matrix as a polynomial of degree 56 in λ, with a remainder uniform for |λ| ≤ 77.
- On a disc |λ-c| ≤ ρ these polynomials are recentred and multiplied along a binary tree, with errors in operator norm.
- Tails: in the basis P(λ) = [v ; s_i(e_i - (ℓ_i/ℓ_q)e_q)], A∞-μ is block diagonal (0, stable block). The program checks that the stable block is dissipative in the sup norm, so |e^{(A∞-μ)t}| ≤ 1. By the Schwarz lemma on the boxes, |A(s)-A∞| ≤ r|z_s(s)|/|z_s(T)| on the right and ≤ r e^{μ0 s} on the left (s ≤ 0 there, the tube starting at s = 0). On the left the relative error is ≤ ε/(1-ε), ε = β/μ0, where β bounds P⁻¹(A-A∞)P at the start of the tube. On the right, let w be the row solution of w' = -wA with w ~ e^{-μs}ℓ at +∞, so that D(λ) = w(T)Y⁻(T)/ℓv. Write w = e^{-μs}(ℓ+ζ) and η = ζP = (η1, η_s). Then η(s) = ∫_s^∞ (ℓP+η)B̂e^{(A∞-μ)(τ-s)}dτ with B̂ = P⁻¹(A-A∞)P. The stable block decays at a rate g > 0. With N1 = sup|η1|, Ns = sup|η_s|₁ (in units of |ℓv|) and b11, b1s, bs1, bss the block norms of B̂: N1 ≤ [(1+N1)b11+Ns·bs1]/κ_eff, Ns ≤ [(1+N1)b1s+Ns·bss]/g. D(λ) is approximated by e^{-μT}ℓY⁻(T)/ℓv, with an error ≤ |e^{-μT}|(N1|(P⁻¹Y)_1|+Ns|(P⁻¹Y)_s|), where Y = Y⁻(T) and |·| is the sup norm on the stable components.
- The contour is covered by short segments. On each, D(segment) lies in a rectangle avoiding 0, so the argument changes by the principal value of arg(D(end)/D(start)). The sum is telescoped with approximate values d_j in the ball of D(z_j): interior errors cancel and only those at the two ends of the path remain, where D is real. So the total change is an integer multiple of π.

Contour: the upper half through (70,0), (70,29), (29,70), (-0.1,70), (-0.1,0), and its mirror image. It encloses {|λ| ≤ 70, Re λ ≥ -1/10}. Number of zeros = change of argument along the upper half / π. Result: 204 discs, 1.0000000000 ± 0.0393, hence exactly 1.

## 6. Large eigenvalues (big.c)
Let f0 = 15, ν = √(K²+4K(λ+f0)), μ± = (K±ν)/2, p = ξ+ξ', q = μ₊ξ+μ₋ξ', and Q(Y) = |ξ|²-|ξ'|²-Σω_g|r_g|², with ω = (1500, 18000, 15500) for (m, h, n). A direct computation gives

  Q' - KQ ≥ Re ν(|ξ|²+|ξ'|²) - 2K|F_V-f0||p|²/|ν| - Σ2(K|F_g|/|ν|+ω_g|G_g|)|p||r_g| + Σ2(Re λ+S_g+K/2)ω_g|r_g|².

Since |ξ|²+|ξ'|² ≥ |p|²/2, this is > 0 for Y ≠ 0 as soon as

  Re ν/2 - 2K|F_V-f0|/|ν| > Σ (K|F_g|/|ν|+ω_g|G_g|)² / (2(S_g-1/10+K/2)ω_g).   (2)

(If p = 0, r = 0 and ξ = -ξ' ≠ 0, the first term is 2Re ν|ξ|² > 0.) For Re λ ≥ -1/10 and |λ| ≥ R, |ν| and Re ν are at least their values at Re λ = -1/10, |λ| = R. So it is enough to check (2) for R = 70, at rest, in the tails and along the whole tube.

Conclusion: at rest, Q' - KQ > 0 and the signature (1,4) of Q give, by the inertia theorem, exactly one eigenvalue of A∞ with Re μ > K/2, the others having Re μ < K/2. By section 4 only one has positive real part, so it is this one, and the solutions bounded at -∞ are those belonging to it. A bounded non-zero solution satisfies e^{-Ks}Q → 0 at -∞ (as Re μ > K/2) and (e^{-Ks}Q)' > 0. So Q > 0 and Q ≥ c e^{Ks} → ∞, a contradiction. There is no eigenvalue with |λ| ≥ 70, Re λ ≥ -1/10.

## 7. Conclusion
D has exactly one zero inside the contour, counted with multiplicity. The derivative y*' of the pulse gives D(0) = 0. So 0 is the only zero and D'(0) ≠ 0. The kernel of L has dimension 1, since Y⁻ is unique up to a factor. Algebraic simplicity: if LU1 = y*', differentiating the equation in λ shows that D'(0) is, up to a non-zero factor, the obstruction ∫ψ·(0, Kp, -r)ds to the existence of U1, where (p, q, r) = y*' and ψ is the bounded adjoint solution; D'(0) ≠ 0 excludes it. Together with sections 4 and 6 this proves the theorem.

Nonlinear stability: for nerve axon equations J. W. Evans deduced it from linear stability in the 1970s. We have not read those papers and do not claim it.

## Dependencies
The C compiler and its mathematical library, IEEE double arithmetic (used for some error bounds, with safety factors), FLINT/Arb 3.0.1, Python and python-flint are assumed correct. numpy is used only for approximate values that are then checked. Everything else is in this repository. Earlier work is described in README.md.
