import Mathlib

namespace WormholeKink

noncomputable def geom (k s t : ℝ) : ℝ :=
  k / (s + t) + (2 * s - t) / (4 * (s + t) ^ 2)

theorem flux_pos {u w fu fw d p : ℝ}
    (hu : 0 < u) (hw : 0 < w) (hf : fw / w < fu / u)
    (hd : 0 ≤ d) (hp : 0 ≤ p) :
    0 < w * fu - u * fw + d * u * p := by
  have hcross : fw * u < fu * w := (div_lt_div_iff₀ hw hu).mp hf
  have hdup : 0 ≤ d * u * p := mul_nonneg (mul_nonneg hd (le_of_lt hu)) hp
  nlinarith

theorem no_ratio_excursion (ratio flux : ℝ → ℝ) (a x : ℝ)
    (hax : a < x) (hstart : 0 ≤ flux a)
    (hgain : ∀ y : ℝ, a < y → y ≤ x → flux a < flux y)
    (hreturn : ∃ y : ℝ, x < y ∧ ratio y < ratio x ∧
      ∀ t : ℝ, x ≤ t → t ≤ y → 1 < ratio t)
    (hrise : ∀ y : ℝ, x < y → 0 < flux x →
      (∀ t : ℝ, x ≤ t → t ≤ y → 1 < ratio t) → ratio x ≤ ratio y) : False := by
  have hfx : 0 < flux x := lt_of_le_of_lt hstart (hgain x hax (le_refl x))
  rcases hreturn with ⟨y, hxy, hyx, hgt⟩
  have hle : ratio x ≤ ratio y := hrise y hxy hfx hgt
  linarith

theorem geom_drop {k s S t : ℝ} (hk : 1 ≤ k)
    (hs : 0 < s) (hS : s < S) (ht : 0 ≤ t) :
    3 / (4 * (S + t)) ≤ geom k S t ∧ geom k S t < geom k s t := by
  have hS_pos : 0 < S := lt_trans hs hS
  have hSt_pos : 0 < S + t := add_pos_of_pos_of_nonneg hS_pos ht
  have hst_pos : 0 < s + t := add_pos_of_pos_of_nonneg hs ht
  constructor
  · have hdiff :
        geom k S t - 3 / (4 * (S + t)) =
          ((4 * k - 1) * S + (4 * k - 4) * t) / (4 * (S + t) ^ 2) := by
      unfold geom
      field_simp
      ring
    have hnum : 0 ≤ (4 * k - 1) * S + (4 * k - 4) * t := by
      have h1 : 0 ≤ (4 * k - 1) * S := mul_nonneg (by linarith) (le_of_lt hS_pos)
      have h2 : 0 ≤ (4 * k - 4) * t := mul_nonneg (by linarith) ht
      linarith
    have hden : 0 < 4 * (S + t) ^ 2 := by positivity
    linarith [div_nonneg hnum (le_of_lt hden)]
  · have hdiff :
        geom k s t - geom k S t =
          (S - s) * ((4 * k + 2) * S * s + (4 * k - 1) * S * t +
            (4 * k - 1) * s * t + (4 * k - 4) * t ^ 2) /
          (4 * (S + t) ^ 2 * (s + t) ^ 2) := by
      unfold geom
      field_simp
      ring
    have h1 : 0 < (4 * k + 2) * S * s := by positivity
    have h2 : 0 ≤ (4 * k - 1) * S * t := mul_nonneg (mul_nonneg (by linarith) (le_of_lt hS_pos)) ht
    have h3 : 0 ≤ (4 * k - 1) * s * t := mul_nonneg (mul_nonneg (by linarith) (le_of_lt hs)) ht
    have h4 : 0 ≤ (4 * k - 4) * t ^ 2 := mul_nonneg (by linarith) (sq_nonneg t)
    have hnum : 0 < (S - s) * ((4 * k + 2) * S * s + (4 * k - 1) * S * t +
        (4 * k - 1) * s * t + (4 * k - 4) * t ^ 2) :=
      mul_pos (sub_pos.mpr hS) (by linarith)
    have hden : 0 < 4 * (S + t) ^ 2 * (s + t) ^ 2 := by positivity
    linarith [div_pos hnum hden]

theorem kernel_gain {A B x y q : ℝ}
    (hA : 0 < A) (hB : A < B) (hq : 0 < q) (hd : y ≤ x) :
    Real.sqrt A * Real.exp (-q * x) / (2 * q) <
    Real.sqrt B * Real.exp (-q * y) / (2 * q) := by
  have hsq : Real.sqrt A < Real.sqrt B := Real.sqrt_lt_sqrt (le_of_lt hA) hB
  have hexp_le : Real.exp (-q * x) ≤ Real.exp (-q * y) := by
    apply Real.exp_le_exp.mpr
    nlinarith
  have hexp_pos : 0 < Real.exp (-q * x) := Real.exp_pos (-q * x)
  have hsq_pos : 0 ≤ Real.sqrt B := Real.sqrt_nonneg B
  have hmul : Real.sqrt A * Real.exp (-q * x) < Real.sqrt B * Real.exp (-q * y) := by
    calc Real.sqrt A * Real.exp (-q * x)
        < Real.sqrt B * Real.exp (-q * x) := mul_lt_mul_of_pos_right hsq hexp_pos
      _ ≤ Real.sqrt B * Real.exp (-q * y) := mul_le_mul_of_nonneg_left hexp_le hsq_pos
  exact div_lt_div_of_pos_right hmul (by linarith)

theorem birth_iff (f : ℝ → ℝ) (hf : ContinuousOn f (Set.Ioi 0))
    (lo hi : ℝ) (hl : 0 < lo) (lh : lo < hi)
    (fl : f lo < 0) (fh : 0 < f hi)
    (push : ∀ x y : ℝ, 0 < x → x < y → 0 ≤ f x → 0 < f y) :
    ∃ c ∈ Set.Ioo lo hi, f c = 0 ∧
      ∀ r : ℝ, 0 < r → (0 < f r ↔ c < r) := by
  have hsub : Set.Icc lo hi ⊆ Set.Ioi 0 := fun x hx => lt_of_lt_of_le hl hx.1
  have hcont : ContinuousOn f (Set.Icc lo hi) := hf.mono hsub
  have hivt := intermediate_value_Icc (le_of_lt lh) hcont
  have hmem : (0 : ℝ) ∈ Set.Icc (f lo) (f hi) := ⟨le_of_lt fl, le_of_lt fh⟩
  rcases hivt hmem with ⟨c, ⟨hcl, hch⟩, hfc⟩
  have hcl_lt : lo < c := lt_of_le_of_ne hcl (fun h => by subst h; linarith)
  have hch_lt : c < hi := lt_of_le_of_ne hch (fun h => by subst h; linarith)
  have hc_pos : 0 < c := lt_trans hl hcl_lt
  refine ⟨c, ⟨hcl_lt, hch_lt⟩, hfc, ?_⟩
  intro r hr
  constructor
  · intro hfr
    by_contra hrc
    have hle : r ≤ c := not_lt.mp hrc
    rcases lt_or_eq_of_le hle with hlt | heq
    · have hfc_pos : 0 < f c := push r c hr hlt (le_of_lt hfr)
      linarith
    · subst heq
      linarith
  · intro hcr
    exact push c r hc_pos hcr (le_of_eq hfc.symm)

end WormholeKink
