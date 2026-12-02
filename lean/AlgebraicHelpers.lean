/-
  AlgebraicHelpers.lean
  Standalone Lean 4.36.0 algebraic and congruence helper lemmas supporting:
    "Effective Shimura-Curve Integrality Bounds and an Effective R^(5/3+eps)
     Divisor-Product Estimate for abc-Triples"

  Scope note: This file formalizes ONLY the self-contained polynomial, matrix,
  and modular-arithmetic helper identities used in Sections 2 and 4. It does NOT
  formalize the analytic, hyperbolic-geometric, or Shimura-curve arguments of the paper.

  Zero external dependencies (pure Lean 4 core), 0 sorry, 0 warnings.
-/

namespace EffectiveShimuraHelpers

/-- Helper 1 (3D Frobenius Cross-Product Commutator Identity, Lemma 2.2(3)):
    For trace-zero 2x2 real matrices expanded in the Frobenius-orthonormal basis
    (e1, e2, e3) of M_2(R)^0, ||[v1, v2]||_F^2 = 2*(||v1||^2 * ||v2||^2 - <v1, v2>^2),
    verified here as an exact polynomial identity over Int. -/
theorem frobenius_commutator_cross_identity (a1 a2 a3 b1 b2 b3 : Int) :
    2 * ((a2 * b3 - a3 * b2) ^ 2 + (a3 * b1 - a1 * b3) ^ 2 + (a1 * b2 - a2 * b1) ^ 2) =
    2 * ((a1 ^ 2 + a2 ^ 2 + a3 ^ 2) * (b1 ^ 2 + b2 ^ 2 + b3 ^ 2) -
         (a1 * b1 + a2 * b2 + a3 * b3) ^ 2) := by
  grind

/-- Helper 2 (Local Eichler-Order Commutator Level Divisibility, Lemma 2.2(3)):
    For any two trace-zero elements b1, b2 in O_0(p^a) = [[Z, Z], [p^a Z, Z]],
    det([b1, b2]) is divisible by p^a. -/
theorem eichler_commutator_det_divisible (pa x1 y1 z1 x2 y2 z2 : Int) :
    let u := pa * (y1 * z2 - y2 * z1)
    let v := 2 * (x1 * y2 - x2 * y1)
    let w := 2 * pa * (z1 * x2 - z2 * x1)
    (-u * u - v * w) =
    pa * (-pa * (y1 * z2 - y2 * z1) ^ 2 - 4 * (x1 * y2 - x2 * y1) * (z1 * x2 - z2 * x1)) := by
  grind

/-- Helper 3 (Dual-Sign Matrix Trace/Det Witness in S_{c, l^(2c+1)}, Lemma 4.1):
    For gamma = [[1 + L^2, L], [L, 1]] (L = l^c):
      - det(+gamma) = 1 and tr(+gamma) - (1 + det(+gamma)) = L^2,
      - det(-gamma) = 1 and tr(-gamma) - (1 + det(-gamma)) = -(4 + L^2).
    This handles both +gamma and -gamma when working with H = <im(rho), -I>. -/
theorem matrix_trace_det_witness_both_signs (L : Int) :
    let a := 1 + L ^ 2
    let b := L
    let c := L
    let d := (1 : Int)
    (a * d - b * c = 1 ∧ (a + d) - (1 + (a * d - b * c)) = L ^ 2) ∧
    ((-a) * (-d) - (-b) * (-c) = 1 ∧ ((-a) + (-d)) - (1 + ((-a) * (-d) - (-b) * (-c))) = -(4 + L ^ 2)) := by
  grind

/-- Helper 4 (Mod-16 Parity Elimination for x^4 + y^4 = 2^k z^4, Lemma 4.2):
    For any odd natural numbers x, y, x^4 + y^4 == 2 (mod 16), forcing k = 1. -/
theorem odd_fourth_power_sum_mod16 (x y : Nat) (hx : x % 2 = 1) (hy : y % 2 = 1) :
    (x ^ 4 + y ^ 4) % 16 = 2 := by
  have hx16 : x ^ 4 % 16 = 1 := by
    have hm : x % 16 = 1 ∨ x % 16 = 3 ∨ x % 16 = 5 ∨ x % 16 = 7 ∨
              x % 16 = 9 ∨ x % 16 = 11 ∨ x % 16 = 13 ∨ x % 16 = 15 := by omega
    rcases hm with h | h | h | h | h | h | h | h <;> rw [Nat.pow_mod, h]
  have hy16 : y ^ 4 % 16 = 1 := by
    have hm : y % 16 = 1 ∨ y % 16 = 3 ∨ y % 16 = 5 ∨ y % 16 = 7 ∨
              y % 16 = 9 ∨ y % 16 = 11 ∨ y % 16 = 13 ∨ y % 16 = 15 := by omega
    rcases hm with h | h | h | h | h | h | h | h <;> rw [Nat.pow_mod, h]
  rw [Nat.add_mod, hx16, hy16]

/-- Helper 5 (Algebraic Reduction of x^4 + y^4 = 2 z^4 to Fermat's u^4 - v^4 = w^2, Lemma 4.2):
    With 2u = x^2 + y^2 and 2v = x^2 - y^2, x^4 + y^4 = 2*z^4 implies
    u^4 - v^4 = (x * y * z^2)^2. -/
theorem quartic_to_fermat_right_triangle (x y z u v : Int)
    (hu : 2 * u = x ^ 2 + y ^ 2) (hv : 2 * v = x ^ 2 - y ^ 2)
    (heq : x ^ 4 + y ^ 4 = 2 * z ^ 4) :
    u ^ 4 - v ^ 4 = (x * y * z ^ 2) ^ 2 := by
  grind

/-- Helper 6 (Mod-8 Identity and Odd-k Reduction for z^4 - y^4 = 2^k x^4, Lemma 4.2):
    For any odd natural numbers z, y, z^2 + y^2 == 2 (mod 8), forcing v_2(z^2 + y^2) = 1. -/
theorem odd_sum_of_squares_mod8 (z y : Nat) (hz : z % 2 = 1) (hy : y % 2 = 1) :
    (z ^ 2 + y ^ 2) % 8 = 2 := by
  have hz8 : z ^ 2 % 8 = 1 := by
    have hm : z % 8 = 1 ∨ z % 8 = 3 ∨ z % 8 = 5 ∨ z % 8 = 7 := by omega
    rcases hm with h | h | h | h <;> rw [Nat.pow_mod, h]
  have hy8 : y ^ 2 % 8 = 1 := by
    have hm : y % 8 = 1 ∨ y % 8 = 3 ∨ y % 8 = 5 ∨ y % 8 = 7 := by omega
    rcases hm with h | h | h | h <;> rw [Nat.pow_mod, h]
  rw [Nat.add_mod, hz8, hy8]

/-- Helper 7 (Odd-k Reduction of z^4 - y^4 = 2^(2m+1) x^4 to Fermat's X^4 + Y^4 = Z^4):
    Setting T = 2^(m-1), if z = r^4 + T^2 * s^4, y = r^4 - T^2 * s^4, and
    z^2 + y^2 = 2 * u^4, then (r^2)^4 + (T * s^2)^4 = u^4. -/
theorem odd_k_quartic_to_fermat (z y r s T u : Int)
    (hz : z = r ^ 4 + T ^ 2 * s ^ 4) (hy : y = r ^ 4 - T ^ 2 * s ^ 4)
    (hsum : z ^ 2 + y ^ 2 = 2 * u ^ 4) :
    (r ^ 2) ^ 4 + (T * s ^ 2) ^ 4 = u ^ 4 := by
  grind

end EffectiveShimuraHelpers
