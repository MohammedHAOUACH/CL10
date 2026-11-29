/-
Ordering independence of the half-angle identity.

The `45` plane-rotation factors `h_a h_b` of the canonical ordering
(`CL10.Data.pairs45`) multiply to the pseudoscalar `w`
(`CL10.Clifford.U2_eq_w`). This module promotes the V556 census
(`CL10.Clifford.census_pm_w`) to a structural theorem: every re-ordering of
the `45` factors — every element of the adjacent-swap closure of the
canonical ordering, and in particular every `reorder σ` for
`σ : Equiv.Perm (Fin 45)` — multiplies to `±w` (`reachable_dichotomy`,
`prod_perm_w_or_negw`), and on the `299`-family the sign is the parity of
the re-ordering (`census_sign_parity`).

Paper anchors (`doc/paper_exact.md`): Section 4.3 (ordering independence and
the sign-parity refinement), Theorem 11 (additive angles: `phase_mul`).
-/
import CL10.Clifford
import CL10.Data

/-! ## The canonical list and its re-orderings -/

theorem length_pairs45 : pairs45.length = 45 := by decide

theorem pairs45_nodup : pairs45.Nodup := by decide

/-- Re-ordering of the `45` factor codes by a permutation of the positions. -/
def reorder (σ : Equiv.Perm (Fin 45)) : List Nat :=
  List.ofFn fun i => pairs45.getD (σ i).val 0

theorem length_reorder (σ : Equiv.Perm (Fin 45)) : (reorder σ).length = 45 :=
  List.length_ofFn

/-- `getD` at a valid index is `get`. -/
theorem getD_eq_get (l : List Nat) (i : Nat) (h : i < l.length) :
    l.getD i 0 = l.get ⟨i, h⟩ := by
  rw [List.get_eq_getElem, List.getElem_eq_getD]

theorem mem_reorder {σ : Equiv.Perm (Fin 45)} {n : Nat} :
    n ∈ reorder σ ↔ n ∈ pairs45 := by
  rw [reorder, List.mem_ofFn]
  constructor
  · rintro ⟨i, h⟩
    have hlt : (σ i).val < pairs45.length := by
      rw [length_pairs45]; exact (σ i).isLt
    rw [← h, getD_eq_get pairs45 _ hlt]
    exact List.get_mem pairs45 _
  · intro h
    obtain ⟨⟨i, hi⟩, hget⟩ := List.mem_iff_get.mp h
    refine ⟨σ.symm ⟨i, hi⟩, ?_⟩
    rw [Equiv.apply_symm_apply, getD_eq_get pairs45 _ hi, hget]

theorem nodup_reorder (σ : Equiv.Perm (Fin 45)) : (reorder σ).Nodup := by
  rw [reorder, List.nodup_ofFn]
  refine fun i j h => σ.injective ?_
  have hlt : ∀ n : Fin 45, (σ n).val < pairs45.length := by
    rw [length_pairs45]
    exact fun n => (σ n).isLt
  exact Fin.val_inj.mp ((List.Nodup.getD_inj (hlt i) (hlt j) pairs45_nodup).mp h)

/-! ## Monomial-layer algebra: associativity and the sign -/

theorem mul_one_M (M : MonMat) : M * 1 = M := by
  show MonMat.mk (fun i => (M * 1).perm i) (fun i => (M * 1).phase i) =
    MonMat.mk M.perm M.phase
  exact (MonMat.mk.injEq (fun i => (M * 1).perm i) (fun i => (M * 1).phase i)
    M.perm M.phase |>.symm)
    ▸ ⟨funext fun i => by rw [mul_perm, one_perm],
        funext fun i => by rw [mul_phase, one_phase, add_zero]⟩

theorem one_mul_M (M : MonMat) : 1 * M = M := by
  show MonMat.mk (fun i => (1 * M).perm i) (fun i => (1 * M).phase i) =
    MonMat.mk M.perm M.phase
  exact (MonMat.mk.injEq (fun i => (1 * M).perm i) (fun i => (1 * M).phase i)
    M.perm M.phase |>.symm)
    ▸ ⟨funext fun i => by rw [mul_perm, one_perm],
        funext fun i => by rw [mul_phase, one_phase, one_perm, zero_add]⟩

theorem mul_assoc_M (M N P : MonMat) : (M * N) * P = M * (N * P) := by
  show MonMat.mk (fun i => ((M * N) * P).perm i) (fun i => ((M * N) * P).phase i) =
    MonMat.mk (fun i => (M * (N * P)).perm i) (fun i => (M * (N * P)).phase i)
  exact (MonMat.mk.injEq (fun i => ((M * N) * P).perm i) (fun i => ((M * N) * P).phase i)
    (fun i => (M * (N * P)).perm i) (fun i => (M * (N * P)).phase i) |>.symm)
    ▸ ⟨funext fun i => by simp [mul_perm],
        funext fun i => by simp [mul_phase, mul_perm, add_assoc]⟩

theorem neg_mul_M (M N : MonMat) : -(M * N) = (-M) * N := by
  show MonMat.mk (fun i => (-(M * N)).perm i) (fun i => (-(M * N)).phase i) =
    MonMat.mk (fun i => ((-M) * N).perm i) (fun i => ((-M) * N).phase i)
  exact (MonMat.mk.injEq (fun i => (-(M * N)).perm i) (fun i => (-(M * N)).phase i)
    (fun i => ((-M) * N).perm i) (fun i => ((-M) * N).phase i) |>.symm)
    ▸ ⟨funext fun i => by simp [neg_perm, mul_perm],
        funext fun i => by
          simp [neg_phase, neg_perm, mul_phase, mul_perm, add_assoc, add_comm, add_left_comm]⟩

theorem mul_neg_M (M N : MonMat) : M * -N = -(M * N) := by
  show MonMat.mk (fun i => (M * -N).perm i) (fun i => (M * -N).phase i) =
    MonMat.mk (fun i => (-(M * N)).perm i) (fun i => (-(M * N)).phase i)
  exact (MonMat.mk.injEq (fun i => (M * -N).perm i) (fun i => (M * -N).phase i)
    (fun i => (-(M * N)).perm i) (fun i => (-(M * N)).phase i) |>.symm)
    ▸ ⟨funext fun i => by simp [neg_perm, mul_perm],
        funext fun i => by simp [neg_phase, mul_phase, mul_perm, add_assoc]⟩

theorem neg_neg_M (M : MonMat) : -(-M) = M := by
  have h22 : (2 : Fin 4) + 2 = 0 := by decide
  show MonMat.mk (fun i => (-(-M)).perm i) (fun i => (-(-M)).phase i) =
    MonMat.mk M.perm M.phase
  exact (MonMat.mk.injEq (fun i => (-(-M)).perm i) (fun i => (-(-M)).phase i)
    M.perm M.phase |>.symm)
    ▸ ⟨funext fun i => by simp [neg_perm],
        funext fun i => by rw [neg_phase, neg_phase, add_assoc, h22, add_zero]⟩

/-! ## Running products: `prodOrd` as an accumulator fold -/

/-- The running product of an ordering with an accumulator. -/
def foldFac (l : List Nat) (acc : MonMat) : MonMat :=
  l.foldl (fun acc n => acc * factor n) acc

theorem foldFac_nil (acc : MonMat) : foldFac [] acc = acc := rfl

theorem foldFac_cons (l : List Nat) (a : Nat) (acc : MonMat) :
    foldFac (a :: l) acc = foldFac l (acc * factor a) := rfl

theorem foldFac_eq (l : List Nat) (acc : MonMat) : foldFac l acc = acc * foldFac l 1 := by
  induction l generalizing acc with
  | nil => rw [foldFac_nil, foldFac_nil, mul_one_M]
  | cons a t ih =>
    rw [foldFac_cons, ih, mul_assoc_M, foldFac_cons, one_mul_M, ← ih]

theorem foldFac_append (l₁ l₂ : List Nat) (acc : MonMat) :
    foldFac (l₁ ++ l₂) acc = foldFac l₂ (foldFac l₁ acc) := by
  unfold foldFac
  rw [List.foldl_append]

theorem prodOrd_eq_foldFac (l : List Nat) : prodOrd l = foldFac l 1 := rfl

theorem prodOrd_append (l₁ l₂ : List Nat) :
    prodOrd (l₁ ++ l₂) = prodOrd l₁ * prodOrd l₂ := by
  rw [prodOrd_eq_foldFac, foldFac_append, foldFac_eq, prodOrd_eq_foldFac,
    prodOrd_eq_foldFac]

/-! ## Commutation/anticommutation of the factors (census, then lemma) -/

/-- Two distinct factors of `pairs45` commute or anticommute. -/
def commOrAnti (p q : Nat) : Bool :=
  factor p * factor q == factor q * factor p ||
    factor p * factor q == -(factor q * factor p)

theorem comm_anti_census :
    (pairs45.all fun p => (pairs45.filter (· ≠ p)).all fun q => commOrAnti p q) = true := by
  native_decide

theorem factor_comm_or_anti (p q : Nat) (hp : p ∈ pairs45) (hq : q ∈ pairs45)
    (hpq : p ≠ q) :
    factor p * factor q = factor q * factor p ∨
      factor p * factor q = -(factor q * factor p) := by
  have hqf : q ∈ pairs45.filter (· ≠ p) := by
    refine List.mem_filter.mpr ⟨hq, ?_⟩
    rw [decide_eq_true_eq]
    exact fun hpeq => hpq hpeq.symm
  have h := comm_anti_census
  rw [List.all_eq_true] at h
  have h1 := h p hp
  rw [List.all_eq_true] at h1
  have h2 := h1 q hqf
  rw [commOrAnti, Bool.or_eq_true] at h2
  rcases h2 with h3 | h4
  · exact Or.inl (of_decide_eq_true h3)
  · exact Or.inr (of_decide_eq_true h4)

/-! ## Adjacent swaps -/

/-- Swap of the adjacent positions `i`, `i+1`. -/
def swapAdj (l : List Nat) (i : Fin (l.length - 1)) : List Nat :=
  l.take i.val ++
    [l.get ⟨i.val + 1, by omega⟩, l.get ⟨i.val, by omega⟩] ++
    l.drop (i.val + 2)

/-- The decomposition of a list at two adjacent positions. -/
theorem take_get_succ_get_drop (l : List Nat) (k : Nat) (h : k + 1 < l.length) :
    l.take k ++ [l.get ⟨k, by omega⟩, l.get ⟨k + 1, by omega⟩] ++
      l.drop (k + 2) = l := by
  induction l generalizing k with
  | nil => simp at h
  | cons a t ih =>
    match k with
    | 0 =>
      rw [List.take_zero]
      match t with
      | [] => simp at h
      | b :: t' =>
        rw [List.get_cons_succ]
        simp [List.get_cons_zero, List.drop_succ_cons, List.drop_zero, List.append_nil]
    | k' + 1 =>
      rw [List.take_succ_cons, List.get_cons_succ, List.get_cons_succ, List.drop_succ_cons]
      rw [List.cons_append, List.cons_append]
      rw [ih k' (by rw [List.length_cons] at h; omega)]

theorem get_append_of_lt {α : Type} {l₁ l₂ : List α}
    (k : Fin (l₁ ++ l₂).length) (hk : k.val < l₁.length) :
    (l₁ ++ l₂).get k = l₁.get ⟨k.val, hk⟩ := by
  induction l₁ with
  | nil => exact absurd hk (by simp)
  | cons a t ih =>
    match k with
    | ⟨0, _⟩ => simp [List.get_cons_zero]
    | ⟨k' + 1, h⟩ =>
      show (t ++ l₂).get ⟨k', _⟩ = t.get ⟨k', _⟩
      have h1 : k' + 1 < (t ++ l₂).length + 1 := by
        rw [← List.length_cons (as := t ++ l₂)]; exact h
      rw [ih ⟨k', Nat.lt_of_succ_lt_succ h1⟩ (by simpa using hk)]

theorem get_append_of_le {α : Type} {l₁ l₂ : List α}
    (k : Fin (l₁ ++ l₂).length) (hk : l₁.length ≤ k.val) :
    (l₁ ++ l₂).get k =
      l₂.get ⟨k.val - l₁.length,
        by have h : (l₁ ++ l₂).length = l₁.length + l₂.length := List.length_append; omega⟩ := by
  induction l₁ with
  | nil =>
    simp only [List.nil_append, Nat.sub_zero]
    exact congrArg (l₂.get ·) (by simp [Fin.cast])
  | cons a t ih =>
    match k with
    | ⟨0, _⟩ => exact absurd hk (by simp [List.length_cons])
    | ⟨k' + 1, h⟩ =>
      show (t ++ l₂).get ⟨k', _⟩ = l₂.get ⟨k' + 1 - (a :: t).length, _⟩
      have h1 : k' + 1 < (t ++ l₂).length + 1 := by
        rw [← List.length_cons (as := t ++ l₂)]; exact h
      rw [ih ⟨k', Nat.lt_of_succ_lt_succ h1⟩
        (by rw [List.length_cons] at hk; exact_mod_cast Nat.le_of_succ_le_succ hk)]
      simp

theorem length_take_of_lt {α : Type} {l : List α} {n : Nat} (h : n ≤ l.length) :
    (l.take n).length = n := by
  induction l generalizing n with
  | nil => simp [List.take_nil] at h ⊢; omega
  | cons a t ih =>
    match n with
    | 0 => simp [List.take_zero]
    | n' + 1 =>
      rw [List.take_succ_cons, List.length_cons,
        ih (by rw [List.length_cons] at h; omega)]

theorem get_take {α : Type} {l : List α} {n : Nat} (hn : n ≤ l.length)
    (k : Fin (l.take n).length) (hk : k.val < n) :
    (l.take n).get k =
      l.get ⟨k.val, by have h := length_take_of_lt hn; omega⟩ := by
  induction n generalizing l with
  | zero => exact absurd hk (by omega)
  | succ n ih =>
    cases l with
    | nil => simp at hn
    | cons a t =>
      show (a :: List.take n t).get k = (a :: t).get ⟨k.val, _⟩
      match k with
      | ⟨0, _⟩ => rfl
      | ⟨k' + 1, _⟩ =>
        show (List.take n t).get ⟨k', _⟩ = t.get ⟨k', _⟩
        have hlen2 : (List.take n t).length = n :=
          length_take_of_lt (by rw [List.length_cons] at hn; omega)
        have hkl : k' + 1 < (List.take n t).length + 1 := by
          rw [hlen2]; exact hk
        exact ih (by rw [List.length_cons] at hn; omega) ⟨k', by omega⟩
          (by exact_mod_cast Nat.lt_of_succ_lt_succ (by simpa using hk))

theorem get_drop {α : Type} {l : List α} {n : Nat} (hn : n ≤ l.length)
    (k : Fin (l.drop n).length) :
    (l.drop n).get k =
      l.get ⟨k.val + n,
        by have h : (l.drop n).length = l.length - n := List.length_drop; omega⟩ := by
  induction l generalizing n with
  | nil => exact absurd k.isLt (by simp [List.length_drop])
  | cons a t ih =>
    cases n with
    | zero =>
      show (a :: t).get k = (a :: t).get ⟨k.val, _⟩
      exact congrArg (List.get (a :: t)) (by apply Fin.val_inj.mp; rfl)
    | succ n =>
      show (List.drop n t).get k = (a :: t).get ⟨k.val + (n + 1), _⟩
      rw [ih (by rw [List.length_cons] at hn; omega) k]
      show t.get ⟨k.val + n, _⟩ = t.get ⟨k.val + n, _⟩
      rfl

theorem length_swapAdj {l : List Nat} {i : Fin (l.length - 1)} :
    (swapAdj l i).length = l.length := by
  unfold swapAdj
  rw [List.length_append, List.length_append, length_take_of_lt (by omega),
    List.length_drop, List.length_cons, List.length_cons, List.length_nil]
  omega

/-- Distinct positions of a `Nodup` list carry distinct elements. -/
theorem get_pairwise_ne (l : List Nat) (h : l.Nodup) (i j : Nat)
    (hi : i < l.length) (hj : j < l.length) (hij : i ≠ j) :
    l.get ⟨i, hi⟩ ≠ l.get ⟨j, hj⟩ := by
  induction l generalizing i j with
  | nil => exact absurd hi (by simp)
  | cons a t ih =>
    intro heq
    rw [List.nodup_cons] at h
    match i, j with
    | 0, 0 => exact absurd rfl hij
    | 0, j' + 1 =>
      rw [List.get_cons_succ] at heq
      simp at heq
      exact absurd (heq.symm ▸ List.get_mem t ⟨j', by rw [List.length_cons] at hj; omega⟩) h.1
    | i' + 1, 0 =>
      rw [List.get_cons_succ] at heq
      simp at heq
      exact absurd (heq ▸ List.get_mem t ⟨i', by rw [List.length_cons] at hi; omega⟩) h.1
    | i' + 1, j' + 1 =>
      rw [List.get_cons_succ, List.get_cons_succ] at heq
      exact ih h.2 _ _ (by rw [List.length_cons] at hi; omega)
        (by rw [List.length_cons] at hj; omega) (by omega) heq

/-- Swapping adjacent factors flips the running product by at most a sign. -/
theorem foldFac_swap_dichotomy (pre : List Nat) (a b : Nat) (suf : List Nat)
    (acc : MonMat)
    (h : factor a * factor b = factor b * factor a ∨
      factor a * factor b = -(factor b * factor a)) :
    foldFac (pre ++ [a, b] ++ suf) acc = foldFac (pre ++ [b, a] ++ suf) acc ∨
      foldFac (pre ++ [a, b] ++ suf) acc = -(foldFac (pre ++ [b, a] ++ suf) acc) := by
  induction pre generalizing acc with
  | nil =>
    have h₁ : foldFac ([] ++ [a, b] ++ suf) acc
        = (acc * factor a * factor b) * foldFac suf 1 := by
      rw [List.nil_append, foldFac_append, foldFac_eq, foldFac_cons, foldFac_cons,
        foldFac_nil]
    have h₂ : foldFac ([] ++ [b, a] ++ suf) acc
        = (acc * factor b * factor a) * foldFac suf 1 := by
      rw [List.nil_append, foldFac_append, foldFac_eq, foldFac_cons, foldFac_cons,
        foldFac_nil]
    rw [h₁, h₂]
    rcases h with h | h
    · exact Or.inl (by rw [mul_assoc_M acc (factor a) (factor b), h,
        ← mul_assoc_M acc (factor b) (factor a)])
    · exact Or.inr (by rw [mul_assoc_M acc (factor a) (factor b), h, mul_neg_M,
        ← neg_mul_M, ← mul_assoc_M acc (factor b) (factor a)])
  | cons c t ih =>
    have h₁ : foldFac (c :: t ++ [a, b] ++ suf) acc
        = foldFac (t ++ [a, b] ++ suf) (acc * factor c) := foldFac_cons _ c acc
    have h₂ : foldFac (c :: t ++ [b, a] ++ suf) acc
        = foldFac (t ++ [b, a] ++ suf) (acc * factor c) := foldFac_cons _ c acc
    rw [h₁, h₂]
    exact ih (acc * factor c)

/-- The dichotomy for `swapAdj` on a list of distinct factors of `pairs45`. -/
theorem swap_adj_dichotomy (l : List Nat) (k : Nat) (hk : k < l.length - 1)
    (hmem : ∀ n ∈ l, n ∈ pairs45) (hnd : l.Nodup) :
    prodOrd (swapAdj l ⟨k, hk⟩) = prodOrd l ∨
      prodOrd (swapAdj l ⟨k, hk⟩) = -(prodOrd l) := by
  have hlt : k + 1 < l.length := by omega
  set a := l.get ⟨k, by omega⟩ with ha
  set b := l.get ⟨k + 1, by omega⟩ with hb
  have hab : a ≠ b := by
    rw [ha, hb]
    exact get_pairwise_ne l hnd k (k + 1) (by omega) (by omega) (by omega)
  have hfac : factor a * factor b = factor b * factor a ∨
      factor a * factor b = -(factor b * factor a) :=
    factor_comm_or_anti a b (hmem a (List.get_mem l ⟨k, by omega⟩))
      (hmem b (List.get_mem l ⟨k + 1, by omega⟩)) hab
  have hdec := take_get_succ_get_drop l k hlt
  have hsw : swapAdj l ⟨k, hk⟩ =
      l.take k ++ [b, a] ++ l.drop (k + 2) := rfl
  have heq : prodOrd (l.take k ++ [a, b] ++ l.drop (k + 2)) = prodOrd l :=
    congrArg prodOrd hdec
  rw [hsw, ← heq, prodOrd_eq_foldFac, prodOrd_eq_foldFac]
  rcases foldFac_swap_dichotomy (l.take k) a b (l.drop (k + 2)) 1 hfac with h | h
  · exact Or.inl h.symm
  · exact Or.inr (by rw [h, neg_neg_M])

/-- Adjacent swaps permute the list. -/
theorem perm_swapAdj (l : List Nat) (i : Fin (l.length - 1)) :
    List.Perm (swapAdj l i) l := by
  have hlt : i.val + 1 < l.length := by
    cases l with
    | nil => exact absurd i.isLt (by simp)
    | cons a t => omega
  have hdec : l.take i.val ++
      [l.get ⟨i.val, by omega⟩, l.get ⟨i.val + 1, by omega⟩] ++
      l.drop (i.val + 2) = l := take_get_succ_get_drop l i.val hlt
  have hsw : swapAdj l i =
      l.take i.val ++
        [l.get ⟨i.val + 1, by omega⟩, l.get ⟨i.val, by omega⟩] ++
        l.drop (i.val + 2) := rfl
  rw [hsw]
  conv => rhs; rw [← hdec]
  try simp only [List.append_assoc]
  refine List.Perm.append (List.Perm.refl _) ?_
  exact List.Perm.swap _ _ _

/-- Adjacent swaps preserve membership. -/
theorem mem_swapAdj {l : List Nat} {i : Fin (l.length - 1)} {n : Nat} :
    n ∈ swapAdj l i ↔ n ∈ l := List.Perm.mem_iff (perm_swapAdj l i)

/-- Adjacent swaps preserve pairwise distinctness. -/
theorem nodup_swapAdj {l : List Nat} {i : Fin (l.length - 1)} (h : l.Nodup) :
    (swapAdj l i).Nodup := (List.Perm.nodup_iff (perm_swapAdj l i)).mpr h

/-! ## The adjacent-swap closure and the ordering-independence theorem -/

/-- Orderings reachable from the canonical one by adjacent swaps. -/
inductive Reachable : List Nat → Prop where
  | base : Reachable pairs45
  | swap {l : List Nat} (k : Nat) (hk : k < l.length - 1) (h : Reachable l) :
      Reachable (swapAdj l ⟨k, hk⟩)

theorem reachable_length {l : List Nat} (h : Reachable l) : l.length = 45 := by
  induction h with
  | base => exact length_pairs45
  | swap k _ _ ih => rw [length_swapAdj]; exact ih

theorem reachable_mem {l : List Nat} (h : Reachable l) : ∀ n ∈ l, n ∈ pairs45 := by
  induction h with
  | base => exact fun n hn => hn
  | swap k _ _ ih =>
    intro n hn
    rw [mem_swapAdj] at hn
    exact ih n hn

theorem reachable_nodup {l : List Nat} (h : Reachable l) : l.Nodup := by
  induction h with
  | base => exact pairs45_nodup
  | swap k _ _ ih => exact nodup_swapAdj ih

theorem prodOrd_pairs45 : prodOrd pairs45 = wMon := by
  unfold prodOrd
  rw [← List.foldl_map]
  exact U2_eq_w

/-- Every reachable ordering realizes `U(pi/2) = ±w`: the ordering
independence of the half-angle identity, structural (no census). -/
theorem reachable_dichotomy (l : List Nat) (h : Reachable l) :
    prodOrd l = wMon ∨ prodOrd l = -wMon := by
  induction h with
  | base => exact Or.inl prodOrd_pairs45
  | @swap l k hk h ih =>
    rcases swap_adj_dichotomy l k hk (reachable_mem h) (reachable_nodup h) with h1 | h1
    · rcases ih with h2 | h2
      · exact Or.inl (by rw [h1, h2])
      · exact Or.inr (by rw [h1, h2])
    · rcases ih with h2 | h2
      · exact Or.inr (by rw [h1, h2])
      · exact Or.inl (by rw [h1, h2, neg_neg_M])

/-! ## Every permutation of the positions is reachable -/

/-- Re-ordering of an arbitrary length-`45` list by a position permutation. -/
def reorderList (l : List Nat) (σ : Equiv.Perm (Fin 45)) : List Nat :=
  List.ofFn fun i => l.getD (σ i).val 0

theorem reorder_eq (σ : Equiv.Perm (Fin 45)) : reorder σ = reorderList pairs45 σ := rfl

theorem reorderList_length (l : List Nat) (σ : Equiv.Perm (Fin 45)) :
    (reorderList l σ).length = 45 := List.length_ofFn

theorem getD_ofFn {n : Nat} (f : Fin n → Nat) (i : Nat) (hi : i < n) :
    (List.ofFn f).getD i 0 = f ⟨i, hi⟩ := by
  have hlen : i < (List.ofFn f).length := by rw [List.length_ofFn]; exact hi
  have h1 : (List.ofFn f).getD i 0 = (List.ofFn f).get ⟨i, hlen⟩ := by
    simp [List.getD, List.length_ofFn, dif_pos hi, List.get_ofFn]
  rw [h1, List.get_ofFn]
  exact congrArg f (by simp [Fin.cast])

theorem reorderList_reorderList (l : List Nat) (σ τ : Equiv.Perm (Fin 45)) :
    reorderList (reorderList l σ) τ = reorderList l (σ * τ) := by
  unfold reorderList
  refine congrArg List.ofFn (funext fun i => ?_)
  rw [getD_ofFn (fun x => l.getD (σ x).val 0) _ (τ i).isLt]
  have hη : (⟨(τ i).val, (τ i).isLt⟩ : Fin 45) = τ i := by
    apply Fin.val_inj.mp; rfl
  exact congrArg (fun x => l.getD x.val 0) (congrArg σ hη)

theorem reorderList_one (l : List Nat) (hl : l.length = 45) : reorderList l 1 = l := by
  unfold reorderList
  rw [← hl]
  have hfun :
      (fun i : Fin l.length => l.getD ((1 : Equiv.Perm (Fin l.length)) i).val 0) =
      List.get l := by
    funext i
    rw [Equiv.Perm.one_apply, getD_eq_get]
  rw [hfun, List.ofFn_get]

/-- An adjacent transposition of positions is `swapAdj`. -/
theorem reorderList_adjSwap (m : List Nat) (hm : m.length = 45) (i : Fin 44) :
    reorderList m (Equiv.swap i.castSucc i.succ) =
      swapAdj m ⟨i.val, by omega⟩ := by
  set s := swapAdj m ⟨i.val, by omega⟩ with hs
  have hslen : s.length = 45 := by rw [hs, length_swapAdj]; exact hm
  have h1 : (m.take i.val).length = i.val := length_take_of_lt (by omega)
  have h2 : (m.drop (i.val + 2)).length = m.length - (i.val + 2) := List.length_drop
  have hlen2 : (m.take i.val ++ [m.get ⟨i.val + 1, by omega⟩, m.get ⟨i.val, by omega⟩] ++
      m.drop (i.val + 2)).length = 45 := by
    rw [List.length_append, List.length_append, h1, List.length_drop,
      List.length_cons, List.length_cons, List.length_nil]; omega
  have hblock : (m.take i.val ++ [m.get ⟨i.val + 1, by omega⟩, m.get ⟨i.val, by omega⟩]).length
      = i.val + 2 := by
    rw [List.length_append, h1, List.length_cons, List.length_cons, List.length_nil]
  rw [reorderList, ← List.ofFn_get s]
  refine Eq.trans (congrArg List.ofFn (funext fun x => ?_))
    ((List.ofFn_congr hslen (List.get s)).symm)
  show m.getD (↑((Equiv.swap i.castSucc i.succ) x)) 0 =
    List.get (swapAdj m ⟨i.val, by omega⟩) (Fin.cast hslen.symm x)
  simp only [swapAdj, Fin.cast]
  rcases Nat.lt_trichotomy x.val i.val with hlt | heq | hgt
  · have hx1 : x ≠ (i.castSucc : Fin 45) := by
      intro h
      have hv : x.val = i.val := congrArg Fin.val h
      omega
    have hx2 : x ≠ (i.succ : Fin 45) := by
      intro h
      have hv : x.val = i.val + 1 := congrArg Fin.val h
      omega
    rw [Equiv.swap_apply_of_ne_of_ne hx1 hx2]
    conv => rhs; rw [get_append_of_lt ⟨x.val, by rw [hlen2]; exact x.isLt⟩
      (by simp only [hblock] at *; omega)]
    conv => rhs; rw [get_append_of_lt ⟨x.val, by rw [hblock]; omega⟩
      (by rw [h1]; exact hlt)]
    conv => rhs; rw [get_take (by omega) ⟨x.val, by rw [h1]; exact hlt⟩ (by omega)]
    rw [← getD_eq_get]
  · have hxS : x = (i.castSucc : Fin 45) :=
      Fin.val_inj.mp (by simpa using heq)
    rw [hxS, Equiv.swap_apply_left]
    simp only [Fin.val_castSucc]
    conv => rhs; rw [get_append_of_lt ⟨i.val, by rw [hlen2]; omega⟩ (by rw [hblock]; simp)]
    conv => rhs; rw [get_append_of_le ⟨i.val, by rw [hblock]; simp⟩ (by rw [h1])]
    conv => rhs; simp only [h1, Nat.sub_self, Nat.add_sub_cancel, List.get_cons_zero]
    exact getD_eq_get m (i.val + 1) (by omega)
  · have hge : i.val + 1 ≤ x.val := by omega
    rcases Nat.eq_or_lt_of_le hge with hsucc | hgt2
    · have hxS : x = (i.succ : Fin 45) :=
        Fin.val_inj.mp (show x.val = (i.succ : Fin 45).val from hsucc.symm)
      rw [hxS, Equiv.swap_apply_right]
      simp only [Fin.val_castSucc]
      conv => rhs; simp only [Fin.succ]
      conv => rhs; rw [get_append_of_lt ⟨i.val + 1, by rw [hlen2]; omega⟩
        (by rw [hblock]; simp)]
      conv => rhs; rw [get_append_of_le ⟨i.val + 1, by rw [hblock]; omega⟩
        (by rw [h1]; simp)]
      conv => rhs; simp only [h1, Nat.add_sub_cancel_left, List.get_cons_succ,
        List.get_cons_zero]
      exact getD_eq_get m i.val (by omega)
    · have hx1 : x ≠ (i.castSucc : Fin 45) := by
        intro h; have hv : x.val = i.val := congrArg Fin.val h; omega
      have hx2 : x ≠ (i.succ : Fin 45) := by
        intro h; have hv : x.val = i.val + 1 := congrArg Fin.val h; omega
      rw [Equiv.swap_apply_of_ne_of_ne hx1 hx2]
      conv => rhs; rw [get_append_of_le ⟨x.val, by rw [hlen2]; omega⟩
        (by rw [hblock]; exact hgt2)]
      conv => rhs; simp only [hblock]
      conv => rhs; rw [get_drop (n := i.val + 2) (l := m)
        (by have h := i.isLt; have h' := hm; omega)
        ⟨x.val - (i.val + 2), by rw [h2, hm]; omega⟩]
      conv => rhs; rw [← getD_eq_get]
      exact congrArg (m.getD · 0) (by have h := hgt2; simp; omega)

/-- Every permutation-generated re-ordering of a reachable ordering is
reachable: the adjacent transpositions generate the symmetric group. -/
theorem reachable_reorderList :
    ∀ x : Equiv.Perm (Fin 45),
      x ∈ Submonoid.closure (Set.range fun i : Fin 44 => Equiv.swap i.castSucc i.succ) →
      ∀ m : List Nat, Reachable m → Reachable (reorderList m x) := by
  intro x hx
  induction hx using Submonoid.closure_induction with
  | one =>
    intro m hm
    rw [reorderList_one m (reachable_length hm)]
    exact hm
  | mem y hy =>
    intro m hm
    obtain ⟨i, rfl⟩ := hy
    rw [reorderList_adjSwap m (reachable_length hm) i]
    exact Reachable.swap i.val (by have := reachable_length hm; omega) hm
  | mul a b ha hb iha ihb =>
    intro m hm
    rw [← reorderList_reorderList]
    exact ihb (reorderList m a) (iha m hm)

theorem reorder_reachable (σ : Equiv.Perm (Fin 45)) : Reachable (reorder σ) := by
  have htop : σ ∈ Submonoid.closure
      (Set.range fun i : Fin 44 => Equiv.swap i.castSucc i.succ) := by
    rw [Equiv.Perm.mclosure_swap_castSucc_succ 44]
    exact Submonoid.mem_top σ
  exact reachable_reorderList σ htop pairs45 Reachable.base

/-- **Ordering independence.** Every re-ordering of the `45` half-angle
factors multiplies to `±w`. -/
theorem prod_perm_w_or_negw (σ : Equiv.Perm (Fin 45)) :
    prodOrd (reorder σ) = wMon ∨ prodOrd (reorder σ) = -wMon :=
  reachable_dichotomy (reorder σ) (reorder_reachable σ)

/-! ## The sign is the parity (V556 family) -/
/-- The sign of a product realizing `±w`: `false` for `+w`, `true` for `-w`. -/
def signOf (M : MonMat) : Bool := if M = wMon then false else true

/-- Two factors of `pairs45` anticommute. -/
def anti (p q : Nat) : Bool := factor p * factor q == -(factor q * factor p)

/-- Anticommuting inversions of an ordering relative to the canonical one:
the pairs that anticommute and sit in the opposite relative order from
`pairs45`. -/
def antiInv : List Nat → Nat
  | [] => 0
  | a :: t =>
      (t.filter (fun b => anti a b && pairs45.idxOf a > pairs45.idxOf b)).length + antiInv t

/-- The V556 refinement: over the `299`-family, the sign of `±w` is the
parity of the anticommuting inversions of the re-ordering. -/
theorem census_sign_parity :
    (census.all fun ord => signOf (prodOrd ord) == (antiInv ord % 2 == 1)) = true := by
  native_decide

/-! ## Additive angles (Theorem 11) -/

/-- Additivity of the angles (phases) under composition, weighted by the
composed path counts (`perm` composed) — the structural content of the
Theorem 11 (additive-angle no-go); angle division is unavailable because the
phases live in `Fin 4` by construction. -/
theorem phase_mul (M N : MonMat) :
    (M * N).phase = fun i => M.phase i + N.phase (M.perm i) := rfl

/-! ## The census counts as booked data (Section 4.3 and Section 8's ordering)

The `299` and the `79` are `Data.census` and `Data.closed`, read off the V556
artefact by `LEAN/export_data.py`; the bucket composition the paper prints
(`1 + 44 + 1 + 44 + 9 + 200` and its `79` survivors) is computed from the same
frozen family, not typed. The closure-rate comparison of Section 8's ordering item
is arithmetic between booked counts. -/

/-- The census lengths are the printed ones: `299` re-orderings of the `45` factors,
`79` of them closing at order eight at the quarter clock. -/
theorem orderCensus_lengths : census.length = 299 ∧ closed.length = 79 := by
  set_option maxRecDepth 100000 in decide

/-- The partition the paper prints: the census splits as canonical, rotations,
reversal, adjacent transpositions, stage reversals and shuffles
(`1 + 44 + 1 + 44 + 9 + 200`), the closures as
(`1 + 44 + 1 + 7 + 2 + 24`), and `220` destroyed plus `79` preserved is the total. -/
theorem orderCensus_partition :
    220 + 79 = 299 ∧ censusComposition = [1, 44, 1, 44, 9, 200] ∧
      closedComposition = [1, 44, 1, 7, 2, 24] ∧
        censusComposition.sum = 299 ∧ closedComposition.sum = 79 := by decide

/-- The closure-rate comparison of the ordering item, as rational arithmetic rather
than as percentages: the shuffle survival rate of the Section 4.3 census
(`24 / 200 = 3/25`, `12 %`), the GPU census of `4000` random re-orderings closing
`537` (`537/4000 = 13.425 %`), and the `79/299` of all closures (`26 %`) — the
middle rate strictly between the other two, so the random census is neither the
shuffle rate nor the structured one. -/
theorem closure_rates_rat :
    (24 : Rat) / 200 = 3 / 25 ∧ (537 : Rat) / 4000 = 13425 / 100000 ∧
      (24 : Rat) / 200 < 537 / 4000 ∧ (537 : Rat) / 4000 < 79 / 299 := by norm_num
