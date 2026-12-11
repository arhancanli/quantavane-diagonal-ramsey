/- Off-diagonal record vs CFW: THIN soundness module (12 Dec 2026). Proofs copied unchanged from OffdiagCore.lean (lines 40-282),
   but importing only the Mathlib files needed (ordered field on Rat, linarith/nlinarith, push_neg) instead of all of Mathlib,
   and the definitions from the core-Lean file OffdiagDefs.lean. A finite Bool certificate implies a statement about EVERY
   rational x in [U J0, U N] and EVERY y in every CFW piece. -/
import OffdiagDefs
import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Push

namespace QVOffdiag

theorem of_mono {U S T : ℕ → ℚ} {N : ℕ} (h : chkMono U S T N = true) :
    0 < U 0 ∧ ∀ j < N, U j < U (j+1) ∧ S j ≤ S (j+1) ∧ T (j+1) ≤ T j := by
  unfold chkMono at h
  rw [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at h
  exact ⟨h.1, fun j hj => of_decide_eq_true (h.2 j (List.mem_range.mpr hj))⟩

theorem of_piece {U S T : ℕ → ℚ} {N : ℕ} {P : Pc} (h : chkPiece U S T N P = true) :
    P.ia < P.ib ∧ P.ib ≤ N ∧ ∀ i, P.ia ≤ i → i ≤ P.ib → S i ≤ ev P (U i) ∧ T i * U i ≤ ev P (U i) := by
  unfold chkPiece at h
  rw [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at h
  obtain ⟨⟨h1, h2⟩, h3⟩ := h
  exact ⟨h1, h2, fun i hi1 hi2 => of_decide_eq_true (h3 i (List.mem_range'_1.mpr ⟨hi1, by omega⟩))⟩

theorem of_rec {U S T : ℕ → ℚ} {N : ℕ} {CF : List Pc} {r : Rec} (h : chkRec U S T N CF r = true) :
    (r.l.ia ≤ r.j ∧ r.j < r.l.ib ∧ r.l.ib ≤ N ∧
      ev r.l (U r.j) < S (r.j+1) ∧ ev r.l (U (r.j+1)) < S (r.j+1) ∧
      ev r.l (U r.j) < U r.j * T r.j ∧ ev r.l (U (r.j+1)) < U (r.j+1) * T r.j) ∧
    ∀ P ∈ CF, (P.ia ≤ r.j ∧ r.j < P.ib →
      ev r.l (U r.j) < ev P (U r.j) ∧ ev r.l (U (r.j+1)) < ev P (U (r.j+1)) ∧
      ev r.l (U r.j) < ev P (U (r.j+1)) ∧ U r.j * ev r.l (U (r.j+1)) < U (r.j+1) * ev P (U r.j)) := by
  unfold chkRec at h
  rw [Bool.and_eq_true, decide_eq_true_eq, List.all_eq_true] at h
  exact ⟨h.1, fun P hP => of_decide_eq_true (h.2 P hP)⟩

theorem of_cov {N J0 : ℕ} {R : List Rec} (h : chkCov N J0 R = true) :
    ∀ j, J0 ≤ j → j < N → ∃ r ∈ R, r.j = j := by
  intro j h1 h2
  unfold chkCov at h
  rw [List.all_eq_true] at h
  have := h j (List.mem_range'_1.mpr ⟨h1, by omega⟩)
  rw [List.any_eq_true] at this
  obtain ⟨r, hr, he⟩ := this
  exact ⟨r, hr, beq_iff_eq.mp he⟩

/-- an affine function positive at both ends of `[p, q]` is positive on it -/
theorem aff_pos (α β p q y : ℚ) (hpy : p ≤ y) (hyq : y ≤ q) (hp : 0 < α * p + β) (hq : 0 < α * q + β) :
    0 < α * y + β := by
  rcases eq_or_lt_of_le hyq with h | h
  · rw [h]; exact hq
  · have h1 : 0 < (q - y) * (α * p + β) := mul_pos (by linarith) hp
    have h2 : 0 ≤ (y - p) * (α * q + β) := mul_nonneg (by linarith) hq.le
    by_contra hc
    push_neg at hc
    have h3 : 0 ≤ (q - p) * (-(α * y + β)) := mul_nonneg (by linarith) (by linarith)
    linarith

theorem aff_nonneg (α β p q y : ℚ) (hpy : p ≤ y) (hyq : y ≤ q) (hp : 0 ≤ α * p + β) (hq : 0 ≤ α * q + β) :
    0 ≤ α * y + β := by
  rcases eq_or_lt_of_le hyq with h | h
  · rw [h]; exact hq
  · have h1 : 0 ≤ (q - y) * (α * p + β) := mul_nonneg (by linarith) hp
    have h2 : 0 ≤ (y - p) * (α * q + β) := mul_nonneg (by linarith) hq
    by_contra hc
    push_neg at hc
    have h3 : 0 < (q - y) * (-(α * y + β)) := mul_pos (by linarith) (by linarith)
    have h4 : 0 ≤ (y - p) * (-(α * y + β)) := mul_nonneg (by linarith) (by linarith)
    linarith

theorem chain_le (f : ℕ → ℚ) (N : ℕ) (h : ∀ j < N, f j ≤ f (j+1)) : ∀ a b, a ≤ b → b ≤ N → f a ≤ f b := by
  intro a b hab hb
  induction b with
  | zero => rw [Nat.le_zero.mp hab]
  | succ b ih =>
    by_cases h1 : a ≤ b
    · exact le_trans (ih h1 (by omega)) (h b (by omega))
    · have : a = b + 1 := by omega
      subst this; exact le_refl _

theorem chain_lt (f : ℕ → ℚ) (N : ℕ) (h : ∀ j < N, f j < f (j+1)) : ∀ a b, a < b → b ≤ N → f a < f b := by
  intro a b hab hb
  induction b with
  | zero => exact absurd hab (Nat.not_lt_zero a)
  | succ b ih =>
    by_cases h1 : a < b
    · exact lt_trans (ih h1 (by omega)) (h b (by omega))
    · have : a = b := by omega
      subst this; exact h a (by omega)

theorem idx_le (f : ℕ → ℚ) (N : ℕ) (h : ∀ j < N, f j < f (j+1)) (a b : ℕ) (ha : a ≤ N) (hab : f a ≤ f b) :
    a ≤ b := by
  by_contra hc
  push_neg at hc
  have := chain_lt f N h b a hc ha
  linarith

theorem cover (U : ℕ → ℚ) (y : ℚ) : ∀ n a, 0 < n → U a ≤ y → y ≤ U (a + n) →
    ∃ i, a ≤ i ∧ i < a + n ∧ U i ≤ y ∧ y ≤ U (i+1) := by
  intro n
  induction n with
  | zero => intro a h; exact absurd h (lt_irrefl 0)
  | succ n ih =>
    intro a _ ha hb
    by_cases hy : y ≤ U (a+1)
    · exact ⟨a, le_refl _, by omega, ha, hy⟩
    · push_neg at hy
      rcases Nat.eq_zero_or_pos n with h0 | h0
      · subst h0
        have e : a + (0 + 1) = a + 1 := by omega
        rw [e] at hb
        exact absurd hb (not_le.mpr hy)
      · have hb' : y ≤ U (a + 1 + n) := by rw [show a + 1 + n = a + (n+1) by omega]; exact hb
        obtain ⟨i, h1, h2, h3, h4⟩ := ih (a+1) h0 hy.le hb'
        exact ⟨i, by omega, by omega, h3, h4⟩

theorem sound (U S T : ℕ → ℚ) (N J0 : ℕ) (CF : List Pc) (R : List Rec) (hJ : J0 < N)
    (h1 : chkMono U S T N = true) (h2 : CF.all (chkPiece U S T N) = true)
    (h3 : R.all (chkRec U S T N CF) = true) (h4 : chkCov N J0 R = true) :
    ∀ x : ℚ, U J0 ≤ x → x ≤ U N →
      ∃ r ∈ R, U r.l.ia ≤ x ∧ x ≤ U r.l.ib ∧
        ∀ P ∈ CF, ∀ y : ℚ, U P.ia ≤ y → y ≤ U P.ib →
          (x ≤ y → ev r.l x < ev P y) ∧ (y ≤ x → ev r.l x * y < x * ev P y) := by
  intro x hx0 hx1
  obtain ⟨hU0, hM⟩ := of_mono h1
  have hUlt : ∀ j < N, U j < U (j+1) := fun j hj => (hM j hj).1
  have hSle : ∀ j < N, S j ≤ S (j+1) := fun j hj => (hM j hj).2.1
  have hTle : ∀ j < N, (fun i => -T i) j ≤ (fun i => -T i) (j+1) := fun j hj => by
    show -T j ≤ -T (j+1); linarith [(hM j hj).2.2]
  have hUle : ∀ a b, a ≤ b → b ≤ N → U a ≤ U b := chain_le U N (fun j hj => (hUlt j hj).le)
  have hUpos : ∀ a, 0 < U a ∨ N < a := by
    intro a
    by_cases ha : a ≤ N
    · exact Or.inl (lt_of_lt_of_le hU0 (hUle 0 a (Nat.zero_le _) ha))
    · exact Or.inr (by omega)
  have Upos : ∀ a, a ≤ N → 0 < U a := fun a ha => by
    rcases hUpos a with h | h
    · exact h
    · omega
  -- locate x
  have hJN : J0 + (N - J0) = N := by omega
  obtain ⟨j, hj1, hj2, hxp, hxq⟩ := cover U x (N - J0) J0 (by omega) hx0 (by rw [hJN]; exact hx1)
  rw [hJN] at hj2
  obtain ⟨r, hr, hrj⟩ := of_cov h4 j hj1 hj2
  rw [List.all_eq_true] at h2 h3
  obtain ⟨⟨hla, hlb, hlN, hS1, hS2, hT1, hT2⟩, hCF⟩ := of_rec (h3 r hr)
  rw [hrj] at hla hlb hS1 hS2 hT1 hT2
  have hp0 : 0 < U j := Upos j (by omega)
  have hx0' : 0 < x := lt_of_lt_of_le hp0 hxp
  refine ⟨r, hr, le_trans (hUle _ _ hla (by omega)) hxp, le_trans hxq (hUle _ _ hlb hlN), ?_⟩
  intro P hP y hy1 hy2
  obtain ⟨hPab, hPN, hPpt⟩ := of_piece (h2 P hP)
  have hPia : P.ia ≤ N := by omega
  have hy0 : 0 < y := lt_of_lt_of_le (Upos P.ia hPia) hy1
  -- our line at x, below the suffix bound S (j+1) and the prefix bound x * T j
  have hlS : ev r.l x < S (j+1) := by
    have := aff_pos (-r.l.c) (S (j+1) - r.l.d) (U j) (U (j+1)) x hxp hxq
      (by unfold ev at hS1; linarith) (by unfold ev at hS2; linarith)
    unfold ev; linarith
  have hlT : ev r.l x < x * T j := by
    have := aff_pos (T j - r.l.c) (-r.l.d) (U j) (U (j+1)) x hxp hxq
      (by unfold ev at hT1; linarith) (by unfold ev at hT2; linarith)
    unfold ev; linarith
  -- suffix: every y >= U (j+1) in P has S (j+1) <= ev P y
  have hsuf : ∀ k, k ≤ N → U k ≤ y → S k ≤ ev P y := by
    intro k hk hky
    obtain ⟨i, hi1, hi2, hi3, hi4⟩ := cover U y (P.ib - P.ia) P.ia (by omega) hy1
      (by rw [show P.ia + (P.ib - P.ia) = P.ib by omega]; exact hy2)
    rw [show P.ia + (P.ib - P.ia) = P.ib by omega] at hi2
    by_cases hki : k ≤ i
    · have hSk : S k ≤ S i := chain_le S N hSle k i hki (by omega)
      have hA := (hPpt i hi1 (by omega)).1
      have hB := (hPpt (i+1) (by omega) (by omega)).1
      have hSi : S i ≤ S (i+1) := hSle i (by omega)
      have := aff_nonneg P.c (P.d - S i) (U i) (U (i+1)) y hi3 hi4
        (by unfold ev at hA; linarith) (by unfold ev at hB; linarith)
      unfold ev; linarith
    · push_neg at hki
      have hyk : y = U k := le_antisymm (le_trans hi4 (hUle (i+1) k (by omega) hk)) hky
      have hkb : k ≤ P.ib := idx_le U N hUlt k P.ib hk (by rw [← hyk]; exact hy2)
      rw [hyk]; exact (hPpt k (by omega) hkb).1
  -- prefix: every y <= U k in P has T k * y <= ev P y
  have hpre : ∀ k, k ≤ N → y ≤ U k → T k * y ≤ ev P y := by
    intro k hk hyk
    obtain ⟨i, hi1, hi2, hi3, hi4⟩ := cover U y (P.ib - P.ia) P.ia (by omega) hy1
      (by rw [show P.ia + (P.ib - P.ia) = P.ib by omega]; exact hy2)
    rw [show P.ia + (P.ib - P.ia) = P.ib by omega] at hi2
    by_cases hki : i + 1 ≤ k
    · have hTk : T k ≤ T (i+1) := by
        have := (chain_le (fun i => -T i) N hTle (i+1) k hki hk : -T (i+1) ≤ -T k)
        linarith
      have hA := (hPpt i hi1 (by omega)).2
      have hB := (hPpt (i+1) (by omega) (by omega)).2
      have hTi : T (i+1) ≤ T i := (hM i (by omega)).2.2
      have hUi : 0 < U i := Upos i (by omega)
      have hm : T (i+1) * U i ≤ T i * U i := mul_le_mul_of_nonneg_right hTi hUi.le
      have := aff_nonneg (P.c - T (i+1)) P.d (U i) (U (i+1)) y hi3 hi4
        (by unfold ev at hA; linarith) (by unfold ev at hB; linarith)
      have hm2 : T k * y ≤ T (i+1) * y := mul_le_mul_of_nonneg_right hTk hy0.le
      unfold ev; linarith
    · push_neg at hki
      have hyk' : y = U k := le_antisymm hyk (le_trans (hUle k i (by omega) (by omega)) hi3)
      have hka : P.ia ≤ k := idx_le U N hUlt P.ia k hPia (by rw [← hyk']; exact hy1)
      rw [hyk']; exact (hPpt k hka (by omega)).2
  by_cases hyq : U (j+1) ≤ y
  · -- y to the right of the subinterval: suffix bound
    have hSy := hsuf (j+1) (by omega) hyq
    refine ⟨fun _ => by linarith, fun hyx => ?_⟩
    have hxy : x = y := le_antisymm (le_trans hxq hyq) hyx
    rw [← hxy] at hSy ⊢
    have : ev r.l x < ev P x := by linarith
    nlinarith [mul_pos hx0' (sub_pos.mpr this)]
  · push_neg at hyq
    by_cases hyp : y ≤ U j
    · -- y to the left of the subinterval: prefix bound
      have hTy := hpre j (by omega) hyp
      refine ⟨fun hxy => ?_, fun _ => ?_⟩
      · have hxy' : x = y := le_antisymm hxy (le_trans hyp hxp)
        rw [← hxy'] at hTy ⊢
        nlinarith
      · have e1 : ev r.l x * y < x * T j * y := mul_lt_mul_of_pos_right hlT hy0
        have e2 : x * (T j * y) ≤ x * ev P y := mul_le_mul_of_nonneg_left hTy hx0'.le
        nlinarith
    · -- y strictly inside the subinterval: P covers it, in-cell checks
      push_neg at hyp
      have hPa : P.ia ≤ j := by
        by_contra hc; push_neg at hc
        have := hUle (j+1) P.ia hc hPia
        linarith
      have hPb : j < P.ib := by
        by_contra hc; push_neg at hc
        have := hUle P.ib j hc (by omega)
        linarith
      obtain ⟨C1, C2, C3, C4⟩ := hCF P hP (by rw [hrj]; exact ⟨hPa, hPb⟩)
      rw [hrj] at C1 C2 C3 C4
      unfold ev at C1 C2 C3 C4
      have D1 : ev r.l x < ev P x := by
        have := aff_pos (P.c - r.l.c) (P.d - r.l.d) (U j) (U (j+1)) x hxp hxq (by linarith) (by linarith)
        unfold ev; linarith
      have D2 : ev r.l x < ev P (U (j+1)) := by
        have := aff_pos (-r.l.c) (P.c * U (j+1) + P.d - r.l.d) (U j) (U (j+1)) x hxp hxq (by linarith) (by linarith)
        unfold ev; linarith
      refine ⟨fun hxy => ?_, fun hyx => ?_⟩
      · have := aff_pos P.c (P.d - ev r.l x) x (U (j+1)) y hxy hyq.le
          (by unfold ev at D1 ⊢; linarith) (by unfold ev at D2 ⊢; linarith)
        unfold ev at this ⊢; linarith
      · have E1 : U j * ev r.l x < x * ev P (U j) := by
          have hpp : 0 < U j * ((P.c * U j + P.d) - (r.l.c * U j + r.l.d)) := mul_pos hp0 (by linarith)
          have := aff_pos (P.c * U j + P.d - U j * r.l.c) (-(U j * r.l.d)) (U j) (U (j+1)) x hxp hxq
            (by nlinarith) (by nlinarith)
          unfold ev; nlinarith
        have E2 : ev r.l x * x < x * ev P x := by nlinarith [mul_pos hx0' (sub_pos.mpr D1)]
        have := aff_pos (x * P.c - ev r.l x) (x * P.d) (U j) x y hyp.le hyx
          (by unfold ev at E1 ⊢; nlinarith) (by unfold ev at E2 ⊢; nlinarith)
        unfold ev at this ⊢; nlinarith

#print axioms sound
end QVOffdiag
