import Mathlib

namespace WormholeKink

noncomputable def geom (k s t : ℝ) : ℝ :=
  k / (s + t) + (2 * s - t) / (4 * (s + t) ^ 2)

theorem flux_pos {u w fu fw d p : ℝ}
    (hu : 0 < u) (hw : 0 < w) (hf : fw / w < fu / u)
    (hd : 0 ≤ d) (hp : 0 ≤ p) :
    0 < w * fu - u * fw + d * u * p := by
  sorry

theorem no_ratio_excursion (ratio flux : ℝ → ℝ) (a x : ℝ)
    (hax : a < x) (hstart : 0 ≤ flux a)
    (hgain : ∀ y : ℝ, a < y → y ≤ x → flux a < flux y)
    (hreturn : ∃ y : ℝ, x < y ∧ ratio y < ratio x ∧
      ∀ t : ℝ, x ≤ t → t ≤ y → 1 < ratio t)
    (hrise : ∀ y : ℝ, x < y → 0 < flux x →
      (∀ t : ℝ, x ≤ t → t ≤ y → 1 < ratio t) → ratio x ≤ ratio y) : False := by
  sorry

theorem geom_drop {k s S t : ℝ} (hk : 1 ≤ k)
    (hs : 0 < s) (hS : s < S) (ht : 0 ≤ t) :
    3 / (4 * (S + t)) ≤ geom k S t ∧ geom k S t < geom k s t := by
  sorry

theorem kernel_gain {A B x y q : ℝ}
    (hA : 0 < A) (hB : A < B) (hq : 0 < q) (hd : y ≤ x) :
    Real.sqrt A * Real.exp (-q * x) / (2 * q) <
    Real.sqrt B * Real.exp (-q * y) / (2 * q) := by
  sorry

theorem birth_iff (f : ℝ → ℝ) (hf : ContinuousOn f (Set.Ioi 0))
    (lo hi : ℝ) (hl : 0 < lo) (lh : lo < hi)
    (fl : f lo < 0) (fh : 0 < f hi)
    (push : ∀ x y : ℝ, 0 < x → x < y → 0 ≤ f x → 0 < f y) :
    ∃ c ∈ Set.Ioo lo hi, f c = 0 ∧
      ∀ r : ℝ, 0 < r → (0 < f r ↔ c < r) := by
  sorry

end WormholeKink
