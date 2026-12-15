/-
  IteratedDynamicsSpace.lean
  Machine-checked Lean 4 formalization (zero `sorry`, zero extra axioms) of
  Iterated Dynamics Spaces (D^0, D^1, D^2, ..., D^n) for DMST.

  Pure Lean 4 core (no Mathlib dependency). Compiles directly with:
    lean scripts/iterated_dynamics/IteratedDynamicsSpace.lean

  Zero-axiom theorems proved:
    1. D^1 Path Algebra (free category):
         `Path.nil_append`, `Path.append_nil`, `Path.append_assoc`, `Path.len_append`
    2. Loop Removal / Acyclicity:
         `dag_path_length_bound`, `dag_no_nontrivial_cycle`
    3. Rewrite Distance on Every Level D^k (exact extended-metric laws):
         `RewritesIn.trans`, `RewritesIn.symm`, `RewritesIn.zero_iff`
         `ReachableWithin.refl`, `ReachableWithin.trans`
    4. Motif Promotion (D^k -> D^{k+1}) & 1-Lipschitz Distance Contraction:
         `promotion_nonexpanding` (d_{k+1}(π(u), π(v)) ≤ d_k(u, v))
    5. Exact Dynamics Preservation via Forward Path-Lifting (Bisimulation):
         `bisimulation_lifts_paths` & `bisimulation_exact_fiber_reachability`
         (every realized D^{k+1} path lifts to D^k from any microstate in the initial fiber,
          making D^{k+1} distance equal the exact minimum micro-distance to the target fiber)
    6. Tower Functoriality:
         `MotifPromotion.comp` & `BisimilarPromotion.comp`
         (composition of bisimilar motif promotions is bisimilar and preserves contraction)
    7. D^1 Holonomy & 2-Cell / Diamond Rewrite Flatness:
         `holonomy_diamond_invariant_iff_flat`
         (replacing subpath α by co-terminal β leaves path holonomy invariant iff W(α) = W(β),
          equivalently loop holonomy W(α) * W(β)^{-1} = 1)
    8. D^2 Goals (Collections of D^1 Paths):
         `goal_refinement_monotone` & `goal_sequential_composition`
-/

namespace IteratedDynamicsSpace

/- ============================================================================
   1. BASE DIRECTED TRANSITION SYSTEM (D^0) AND REALIZED PATH SPACE (D^1)
   ============================================================================ -/

/-- A directed transition system (quiver / motif system) at any level D^k. -/
structure DynSystem (V : Type u) where
  edge : V → V → Prop

/-- A realized ordered path in a DynSystem from `u` to `v` (points of D^1). -/
inductive Path {V : Type u} (G : DynSystem V) : V → V → Type u where
  | nil  (v : V) : Path G v v
  | cons {u v w : V} (h : G.edge u v) (rest : Path G v w) : Path G u w

namespace Path

variable {V : Type u} {G : DynSystem V}

/-- Number of transition steps (length) of a realized path. -/
def len : {u v : V} → Path G u v → Nat
  | _, _, .nil _       => 0
  | _, _, .cons _ rest => 1 + rest.len

/-- Concatenation (composition) of compatible realized paths in D^1. -/
def append : {u v w : V} → Path G u v → Path G v w → Path G u w
  | _, _, _, .nil _, q       => q
  | _, _, _, .cons h p, q    => .cons h (append p q)

theorem nil_append {u v : V} (p : Path G u v) : append (.nil u) p = p := rfl

theorem append_nil : {u v : V} → (p : Path G u v) → append p (.nil v) = p
  | _, _, .nil _    => rfl
  | _, _, .cons h p => congrArg (Path.cons h) (append_nil p)

theorem append_assoc : {u v w z : V} → (p : Path G u v) → (q : Path G v w) → (r : Path G w z) →
    append (append p q) r = append p (append q r)
  | _, _, _, _, .nil _, _, _    => rfl
  | _, _, _, _, .cons h p, q, r => congrArg (Path.cons h) (append_assoc p q r)

theorem len_append : {u v w : V} → (p : Path G u v) → (q : Path G v w) →
    (append p q).len = p.len + q.len
  | _, _, _, .nil _, q => by simp [append, len]
  | _, _, _, .cons _ p, q => by
      simp only [append, len, len_append p q]
      omega

end Path

/- ============================================================================
   2. LOOP REMOVAL / ACYCLICITY: STRICT RANK BOUND ON ALL D^1 PATHS
   ============================================================================ -/

/-- A strict topological ranking certifies acyclicity (the post-`loop_removal` DAG property). -/
structure StrictRanking {V : Type u} (G : DynSystem V) where
  rank : V → Nat
  step_lt : ∀ {u v}, G.edge u v → rank u < rank v

/-- **Theorem 2A (Exact DAG Path-Length Bound):**
    On any acyclic motif system (post-`loop_removal`), every realized path from `u` to `v`
    satisfies `rank u + p.len ≤ rank v`. -/
theorem dag_path_length_bound {V : Type u} {G : DynSystem V} (R : StrictRanking G) :
    ∀ {u v : V} (p : Path G u v), R.rank u + p.len ≤ R.rank v
  | _, _, .nil _ => Nat.le_refl _
  | _, _, .cons h rest => by
      have h1 : R.rank _ < R.rank _ := R.step_lt h
      have h2 := dag_path_length_bound R rest
      simp only [Path.len]
      omega

/-- **Theorem 2B (No Nontrivial Cycles in Acyclic D^1):**
    Every closed path `p : Path G v v` on a ranked DAG has length 0. -/
theorem dag_no_nontrivial_cycle {V : Type u} {G : DynSystem V} (R : StrictRanking G)
    {v : V} (p : Path G v v) : p.len = 0 := by
  have h := dag_path_length_bound R p
  omega

/- ============================================================================
   3. REWRITE DISTANCE ON D^k: EXACT EXTENDED METRIC LAWS
   ============================================================================ -/

/-- Symmetric rewrite reachability in `n` elementary steps (merge / diverge). -/
inductive RewritesIn {X : Type u} (step : X → X → Prop) : Nat → X → X → Prop where
  | refl (x : X) : RewritesIn step 0 x x
  | step_fwd {n : Nat} {x y z : X} (h : step x y) (rest : RewritesIn step n y z) :
      RewritesIn step (n + 1) x z
  | step_bwd {n : Nat} {x y z : X} (h : step y x) (rest : RewritesIn step n y z) :
      RewritesIn step (n + 1) x z

/-- **Theorem 3A (Triangle Inequality for Rewrite Distance):**
    If `x` rewrites to `y` in `m` steps and `y` to `z` in `n` steps, then `x` rewrites to `z` in `m + n` steps. -/
theorem RewritesIn.trans {X : Type u} {step : X → X → Prop} :
    ∀ {m n : Nat} {x y z : X},
      RewritesIn step m x y → RewritesIn step n y z → RewritesIn step (m + n) x z
  | 0, n, _, _, _, .refl _, h2 => by simpa [Nat.zero_add] using h2
  | m + 1, n, _, _, _, .step_fwd h rest, h2 => by
      have ih := RewritesIn.trans rest h2
      rw [Nat.add_right_comm]
      exact .step_fwd h ih
  | m + 1, n, _, _, _, .step_bwd h rest, h2 => by
      have ih := RewritesIn.trans rest h2
      rw [Nat.add_right_comm]
      exact .step_bwd h ih

/-- **Theorem 3B (Symmetry of Rewrite Distance):**
    If `x` rewrites to `y` in `n` steps (via merge/diverge), then `y` rewrites to `x` in `n` steps. -/
theorem RewritesIn.symm {X : Type u} {step : X → X → Prop} :
    ∀ {n : Nat} {x y : X}, RewritesIn step n x y → RewritesIn step n y x
  | 0, _, _, .refl x => .refl x
  | n + 1, _, _, .step_fwd h rest => by
      have ih := RewritesIn.symm rest
      have h1 : RewritesIn step 1 _ _ := .step_bwd h (.refl _)
      exact RewritesIn.trans ih h1
  | n + 1, _, _, .step_bwd h rest => by
      have ih := RewritesIn.symm rest
      have h1 : RewritesIn step 1 _ _ := .step_fwd h (.refl _)
      exact RewritesIn.trans ih h1

/-- **Theorem 3C (Identity of Indiscernibles at Distance 0):**
    `RewritesIn step 0 x y ↔ x = y`. -/
theorem RewritesIn.zero_iff {X : Type u} {step : X → X → Prop} {x y : X} :
    RewritesIn step 0 x y ↔ x = y := by
  constructor
  · intro h; cases h; rfl
  · intro h; subst h; exact .refl x

/-- Directed reachability within at most `k` steps (quasimetric witness for any level D^k). -/
def ReachableWithin {V : Type u} (G : DynSystem V) (k : Nat) (u v : V) : Prop :=
  ∃ p : Path G u v, p.len ≤ k

theorem ReachableWithin.refl {V : Type u} (G : DynSystem V) (v : V) :
    ReachableWithin G 0 v v := ⟨.nil v, Nat.le_refl 0⟩

theorem ReachableWithin.trans {V : Type u} {G : DynSystem V} {m n : Nat} {u v w : V}
    (h1 : ReachableWithin G m u v) (h2 : ReachableWithin G n v w) :
    ReachableWithin G (m + n) u w := by
  rcases h1 with ⟨p, hp⟩
  rcases h2 with ⟨q, hq⟩
  refine ⟨Path.append p q, ?_⟩
  rw [Path.len_append]
  exact Nat.add_le_add hp hq

/- ============================================================================
   4. MOTIF PROMOTION (D^k -> D^{k+1}), 1-LIPSCHITZ CONTRACTION & BISIMULATION
   ============================================================================ -/

/-- A motif promotion (abstraction / quotient) map `π : D^k -> D^{k+1}` that preserves
    all transitions up to self-stuttering (`π(u) = π(v)` when `u -> v` stays inside one motif). -/
structure MotifPromotion {V W : Type u} (G : DynSystem V) (H : DynSystem W) where
  proj : V → W
  preserves_edge : ∀ {u v}, G.edge u v → proj u = proj v ∨ H.edge (proj u) (proj v)

/-- **Theorem 4 (1-Lipschitz Distance Contraction under Motif Promotion):**
    Every realized path `p : Path G u v` in `D^k` projects to a realized path in `D^{k+1}`
    from `π(u)` to `π(v)` of length `≤ p.len`. Hence `d_{k+1}(π(u), π(v)) ≤ d_k(u, v)`. -/
theorem promotion_nonexpanding {V W : Type u} {G : DynSystem V} {H : DynSystem W}
    (π : MotifPromotion G H) :
    ∀ {u v : V} (p : Path G u v), ReachableWithin H p.len (π.proj u) (π.proj v)
  | _, _, .nil v => ReachableWithin.refl H (π.proj v)
  | u, w, .cons (v := v) h rest => by
      rcases promotion_nonexpanding π rest with ⟨q, hq⟩
      rcases π.preserves_edge h with heq | hedge
      · rw [heq]
        refine ⟨q, ?_⟩
        simp only [Path.len]
        omega
      · refine ⟨.cons hedge q, ?_⟩
        simp only [Path.len]
        omega

/-- A **bisimilar** (dynamics-preserving) motif promotion: in addition to preserving edges
    forward, every abstract transition `π(u) -> m'` in `D^{k+1}` lifts to a concrete step
    `u -> v` in `D^k` landing in the fiber `π(v) = m'`. -/
structure BisimilarPromotion {V W : Type u} (G : DynSystem V) (H : DynSystem W)
    extends MotifPromotion G H where
  lifts_edge : ∀ {u : V} {m' : W}, H.edge (proj u) m' → ∃ v : V, G.edge u v ∧ proj v = m'

/-- **Theorem 5A (Exact Path-Lifting Theorem for Higher-Order Dynamics Preservation):**
    Under a bisimilar motif promotion `π : D^k -> D^{k+1}`, every realized abstract path
    `q : Path H (π(u0)) m_target` in `D^{k+1}` lifts to a realized concrete path `p : Path G u0 v`
    of the EXACT same length `p.len = q.len` ending in the target motif fiber `π(v) = m_target`. -/
theorem bisimulation_lifts_paths {V W : Type u} {G : DynSystem V} {H : DynSystem W}
    (π : BisimilarPromotion G H) :
    ∀ {m1 m2 : W} (q : Path H m1 m2) (u : V), π.proj u = m1 →
      ∃ v : V, ∃ p : Path G u v, π.proj v = m2 ∧ p.len = q.len
  | _, _, .nil _, u, hu => ⟨u, .nil u, hu, rfl⟩
  | _, _, .cons (v := m_mid) h_edge q_rest, u, hu => by
      rw [← hu] at h_edge
      rcases π.lifts_edge h_edge with ⟨u_mid, h_step, hu_mid⟩
      rcases bisimulation_lifts_paths π q_rest u_mid hu_mid with ⟨v_end, p_rest, hv_end, hlen⟩
      refine ⟨v_end, .cons h_step p_rest, hv_end, ?_⟩
      simp only [Path.len, hlen]

/-- **Theorem 5B (Exact Fiber Distance Equivalence under Bisimulation):**
    Under a bisimilar motif promotion `π : D^k -> D^{k+1}`, a target motif `m_target` is
    reachable in `≤ k` steps in `D^{k+1}` from `π(u0)` IF AND ONLY IF some concrete microstate
    `v` in the fiber `π(v) = m_target` is reachable in `≤ k` steps in `D^k` from `u0`.
    (No phantom/delusional shortcuts can exist under bisimilar promotion!) -/
theorem bisimulation_exact_fiber_reachability {V W : Type u} {G : DynSystem V} {H : DynSystem W}
    (π : BisimilarPromotion G H) (u0 : V) (m_target : W) (k : Nat) :
    ReachableWithin H k (π.proj u0) m_target ↔
      ∃ v : V, π.proj v = m_target ∧ ReachableWithin G k u0 v := by
  constructor
  · rintro ⟨q, hq⟩
    rcases bisimulation_lifts_paths π q u0 rfl with ⟨v, p, hv, hlen⟩
    exact ⟨v, hv, ⟨p, hlen ▸ hq⟩⟩
  · rintro ⟨v, hv, ⟨p, hp⟩⟩
    subst hv
    rcases promotion_nonexpanding π.toMotifPromotion p with ⟨q, hq⟩
    exact ⟨q, Nat.le_trans hq hp⟩

/- ============================================================================
   5. FUNCTORIAL CLOSURE OF THE ITERATED MOTIF-PROMOTION TOWER (D^k -> D^{k+1} -> D^{k+2})
   ============================================================================ -/

/-- Composition of motif promotions `D^k -> D^{k+1} -> D^{k+2}`. -/
def MotifPromotion.comp {V W Z : Type u} {G : DynSystem V} {H : DynSystem W} {K : DynSystem Z}
    (π2 : MotifPromotion H K) (π1 : MotifPromotion G H) : MotifPromotion G K where
  proj := fun v => π2.proj (π1.proj v)
  preserves_edge := fun h => by
    rcases π1.preserves_edge h with h1 | h1
    · exact Or.inl (congrArg π2.proj h1)
    · exact π2.preserves_edge h1

/-- **Theorem 6 (Tower Functoriality for Bisimilar Promotions):**
    If `π1 : D^k -> D^{k+1}` and `π2 : D^{k+1} -> D^{k+2}` are both bisimilar motif promotions,
    then their composition `π2 ∘ π1 : D^k -> D^{k+2}` is also a bisimilar motif promotion. -/
def BisimilarPromotion.comp {V W Z : Type u} {G : DynSystem V} {H : DynSystem W} {K : DynSystem Z}
    (π2 : BisimilarPromotion H K) (π1 : BisimilarPromotion G H) : BisimilarPromotion G K where
  toMotifPromotion := MotifPromotion.comp π2.toMotifPromotion π1.toMotifPromotion
  lifts_edge := fun h_edge => by
    rcases π2.lifts_edge h_edge with ⟨w, hw_edge, hw_proj⟩
    rcases π1.lifts_edge hw_edge with ⟨v, hv_edge, hv_proj⟩
    refine ⟨v, hv_edge, ?_⟩
    show π2.proj (π1.proj v) = _
    rw [hv_proj, hw_proj]

/- ============================================================================
   6. D^1 HOLONOMY & 2-CELL / DIAMOND REWRITE FLATNESS THEOREM
   ============================================================================ -/

/-- Minimal group structure for link holonomies on D^0 edges (models U(1), SU(2), SU(3)). -/
class HoloGroup (A : Type u) where
  one : A
  mul : A → A → A
  inv : A → A
  mul_assoc : ∀ x y z, mul (mul x y) z = mul x (mul y z)
  one_mul   : ∀ x, mul one x = x
  mul_one   : ∀ x, mul x one = x
  inv_mul   : ∀ x, mul (inv x) x = one
  mul_inv   : ∀ x, mul x (inv x) = one

section Holonomy
variable {V A : Type u} [HoloGroup A] {G : DynSystem V}

local instance : One A := ⟨HoloGroup.one⟩
local instance : Mul A := ⟨HoloGroup.mul⟩

/-- Path holonomy functor W : D^1(G) -> A computed by ordered multiplication along path edges. -/
def pathHolo (conn : ∀ {u v}, G.edge u v → A) : {u v : V} → Path G u v → A
  | _, _, .nil _       => HoloGroup.one
  | _, _, .cons h rest => HoloGroup.mul (conn h) (pathHolo conn rest)

theorem pathHolo_append (conn : ∀ {u v}, G.edge u v → A) :
    {u v w : V} → (p : Path G u v) → (q : Path G v w) →
      pathHolo conn (Path.append p q) = HoloGroup.mul (pathHolo conn p) (pathHolo conn q)
  | _, _, _, .nil _, q => by
      simp [Path.append, pathHolo, HoloGroup.one_mul]
  | _, _, _, .cons h p, q => by
      simp only [Path.append, pathHolo, pathHolo_append conn p q, HoloGroup.mul_assoc]

private theorem holo_left_cancel {x y z : A}
    (h : HoloGroup.mul x y = HoloGroup.mul x z) : y = z := by
  have h1 := congrArg (HoloGroup.mul (HoloGroup.inv x)) h
  rw [← HoloGroup.mul_assoc, ← HoloGroup.mul_assoc, HoloGroup.inv_mul,
      HoloGroup.one_mul, HoloGroup.one_mul] at h1
  exact h1

private theorem holo_right_cancel {x y z : A}
    (h : HoloGroup.mul y x = HoloGroup.mul z x) : y = z := by
  have h1 := congrArg (fun t => HoloGroup.mul t (HoloGroup.inv x)) h
  rw [HoloGroup.mul_assoc, HoloGroup.mul_assoc, HoloGroup.mul_inv,
      HoloGroup.mul_one, HoloGroup.mul_one] at h1
  exact h1

/-- **Theorem 7 (D^1 Holonomy Rewrite-Invariance iff Local 2-Cell Flatness):**
    Replacing a contiguous subpath `α` inside `p_pre · α · p_post` by a co-terminal subpath `β`
    leaves the D^1 path holonomy invariant IF AND ONLY IF the 2-cell (diamond) loop holonomy
    `W(α) * W(β)^{-1} = 1` (zero local curvature on that diamond). -/
theorem holonomy_diamond_invariant_iff_flat (conn : ∀ {u v}, G.edge u v → A)
    {s u v t : V} (p_pre : Path G s u) (α β : Path G u v) (p_post : Path G v t) :
    pathHolo conn (Path.append (Path.append p_pre α) p_post)
      = pathHolo conn (Path.append (Path.append p_pre β) p_post)
    ↔ HoloGroup.mul (pathHolo conn α) (HoloGroup.inv (pathHolo conn β)) = HoloGroup.one := by
  rw [pathHolo_append, pathHolo_append, pathHolo_append, pathHolo_append]
  constructor
  · intro h
    have h1 := holo_right_cancel h
    have h2 := holo_left_cancel h1
    rw [h2, HoloGroup.mul_inv]
  · intro hflat
    have h_eq : pathHolo conn α = pathHolo conn β := by
      have h1 := congrArg (fun x => HoloGroup.mul x (pathHolo conn β)) hflat
      rw [HoloGroup.mul_assoc, HoloGroup.inv_mul, HoloGroup.mul_one, HoloGroup.one_mul] at h1
      exact h1
    rw [h_eq]

end Holonomy

/- ============================================================================
   7. D^2 GOALS (COLLECTIONS OF REALIZED D^1 PATHS): REFINEMENT & COMPOSITION
   ============================================================================ -/

/-- A point in twice-iterated dynamics space D^2 (a DMST `goal`) is a predicate/collection
    of realized paths in D^1. -/
abbrev GoalD2 {V : Type u} (G : DynSystem V) (u v : V) := Path G u v → Prop

/-- A policy / flow realization `Φ` achieves goal `g ∈ D^2` if every path it generates lies in `g`. -/
def Achieves {V : Type u} {G : DynSystem V} {u v : V}
    (Φ : GoalD2 G u v) (g : GoalD2 G u v) : Prop :=
  ∀ p : Path G u v, Φ p → g p

/-- **Theorem 8A (Monotonicity of D^2 Goal Refinement):**
    If goal `g1` refines `g2` (`∀ p, g1 p → g2 p`), every policy achieving `g1` achieves `g2`. -/
theorem goal_refinement_monotone {V : Type u} {G : DynSystem V} {u v : V}
    {g1 g2 Φ : GoalD2 G u v}
    (href : ∀ p, g1 p → g2 p) (hach : Achieves Φ g1) : Achieves Φ g2 :=
  fun p hp => href p (hach p hp)

/-- Sequential composition of two D^2 subgoals `g1` (u -> v) and `g2` (v -> w) via D^1 path composition. -/
def GoalD2.seqComp {V : Type u} {G : DynSystem V} {u v w : V}
    (g1 : GoalD2 G u v) (g2 : GoalD2 G v w) : GoalD2 G u w :=
  fun r => ∃ p : Path G u v, ∃ q : Path G v w, g1 p ∧ g2 q ∧ r = Path.append p q

/-- **Theorem 8B (Compositional Closure of D^2 Goals):**
    If policy `Φ1` achieves subgoal `g1` and `Φ2` achieves subgoal `g2`, then their
    sequential composition `Φ1 ; Φ2` achieves the composite goal `g1 ; g2` in D^2. -/
theorem goal_sequential_composition {V : Type u} {G : DynSystem V} {u v w : V}
    {Φ1 g1 : GoalD2 G u v} {Φ2 g2 : GoalD2 G v w}
    (h1 : Achieves Φ1 g1) (h2 : Achieves Φ2 g2) :
    Achieves (GoalD2.seqComp Φ1 Φ2) (GoalD2.seqComp g1 g2) := by
  rintro r ⟨p, q, hp, hq, rfl⟩
  exact ⟨p, q, h1 p hp, h2 q hq, rfl⟩

end IteratedDynamicsSpace

#print axioms IteratedDynamicsSpace.Path.append_assoc
#print axioms IteratedDynamicsSpace.dag_path_length_bound
#print axioms IteratedDynamicsSpace.dag_no_nontrivial_cycle
#print axioms IteratedDynamicsSpace.RewritesIn.trans
#print axioms IteratedDynamicsSpace.RewritesIn.symm
#print axioms IteratedDynamicsSpace.RewritesIn.zero_iff
#print axioms IteratedDynamicsSpace.promotion_nonexpanding
#print axioms IteratedDynamicsSpace.bisimulation_lifts_paths
#print axioms IteratedDynamicsSpace.bisimulation_exact_fiber_reachability
#print axioms IteratedDynamicsSpace.BisimilarPromotion.comp
#print axioms IteratedDynamicsSpace.holonomy_diamond_invariant_iff_flat
#print axioms IteratedDynamicsSpace.goal_refinement_monotone
#print axioms IteratedDynamicsSpace.goal_sequential_composition
