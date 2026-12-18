/-
  Consciousness hypothesis space (CPB v0.3).

  A theory of consciousness is a point in a space `Θ`. Each benchmark phenomenon
  defines a constraint, a predicate on `Θ`. The admissible theories are those
  satisfying every constraint. The structural lemmas below show which whole
  classes of models a single phenomenon removes from the space.

  Core Lean 4 only: no Mathlib, no `sorry`, no custom axioms.
-/
namespace CPB

/-- A theory is admissible under a list of constraints when it satisfies each one. -/
def Admissible {Θ : Type} (cs : List (Θ → Prop)) (t : Θ) : Prop :=
  ∀ c, c ∈ cs → c t

/-- With no constraints, every theory is admissible. -/
theorem admissible_nil {Θ : Type} (t : Θ) : Admissible [] t := by
  intro c h; cases h

/-- Adding one constraint intersects the space with that constraint. -/
theorem admissible_cons {Θ : Type} (c : Θ → Prop) (cs : List (Θ → Prop)) (t : Θ) :
    Admissible (c :: cs) t ↔ c t ∧ Admissible cs t := by
  constructor
  · intro h
    exact ⟨h c (List.Mem.head _), fun d hd => h d (List.Mem.tail _ hd)⟩
  · intro ⟨h1, h2⟩ d hd
    cases hd with
    | head => exact h1
    | tail _ h => exact h2 d h

/-- More constraints can only shrink the admissible space. -/
theorem admissible_mono {Θ : Type} (cs ds : List (Θ → Prop))
    (hsub : ∀ c, c ∈ cs → c ∈ ds) (t : Θ) :
    Admissible ds t → Admissible cs t :=
  fun hd c hc => hd c (hsub c hc)

/-- One violated constraint removes a theory from the space. -/
theorem violation_excludes {Θ : Type} (cs : List (Θ → Prop)) (c : Θ → Prop)
    (hc : c ∈ cs) (t : Θ) (hv : ¬ c t) : ¬ Admissible cs t :=
  fun h => hv (h c hc)

/-- If two cases agree on `x` but differ on `y`, then `y` is not a function of `x`.
    Instances: rivalry (same input, different percept), anesthetic hysteresis
    (same concentration, different state), unresponsive dreaming (same
    responsiveness, different experience). -/
theorem not_function_of {S X Y : Type} (x : S → X) (y : S → Y) (s₁ s₂ : S)
    (hx : x s₁ = x s₂) (hy : y s₁ ≠ y s₂) :
    ¬ ∃ F : X → Y, ∀ s, y s = F (x s) := by
  intro ⟨F, hF⟩
  exact hy (by rw [hF s₁, hF s₂, hx])

/-- A monotone map on natural-number levels. -/
def Mono (f : Nat → Nat) : Prop := ∀ a b, a ≤ b → f a ≤ f b

/-- A double dissociation rules out every single-factor model in which both
    capacities are monotone functions of one underlying level `s`.
    Instance: overt face recognition versus affective familiarity
    (prosopagnosia versus Capgras). -/
theorem double_dissociation_excludes_single_factor {S : Type}
    (a b : S → Nat) (x y : S) (hax : a y < a x) (hbx : b x < b y)
    (s : S → Nat) (f g : Nat → Nat) (hf : Mono f) (hg : Mono g)
    (ha : ∀ c, a c = f (s c)) (hb : ∀ c, b c = g (s c)) : False := by
  rcases Nat.le_total (s x) (s y) with h | h
  · have hle := hf _ _ h
    rw [← ha x, ← ha y] at hle
    exact Nat.lt_irrefl _ (Nat.lt_of_lt_of_le hax hle)
  · have hle := hg _ _ h
    rw [← hb x, ← hb y] at hle
    exact Nat.lt_irrefl _ (Nat.lt_of_lt_of_le hbx hle)

/-- Postdiction: if the percept at time `t` differs between two runs whose inputs
    agree up to `t`, the percept is not a function of past input alone. -/
theorem postdiction_excludes_causal_filter {T I P : Type} (le : T → T → Prop)
    (u₁ u₂ : T → I) (p₁ p₂ : T → P) (t : T)
    (hpast : ∀ τ, le τ t → u₁ τ = u₂ τ) (hp : p₁ t ≠ p₂ t)
    (F : (T → I) → T → P)
    (hcausal : ∀ v w : T → I, (∀ τ, le τ t → v τ = w τ) → F v t = F w t)
    (h₁ : p₁ t = F u₁ t) (h₂ : p₂ t = F u₂ t) : False :=
  hp (by rw [h₁, h₂]; exact hcausal u₁ u₂ hpast)

end CPB

#print axioms CPB.admissible_cons
#print axioms CPB.not_function_of
#print axioms CPB.double_dissociation_excludes_single_factor
#print axioms CPB.postdiction_excludes_causal_filter
