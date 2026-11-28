import Std

/-!
# The order-three obstruction at the unitary stability boundary

Run `lean Boundary.lean` from this directory. The file uses Lean 4.33.1 and its
standard library. It checks the signed Hall identity on all nine classes of
`U₂(2)`, its integral consequence on a supported copy of those classes, and
the mod-three arithmetic of the difference of the two group averages. The
unitary class parametrization, the integral padding relations and the
group-average formula supplying the inputs are established in the paper.
-/

namespace UnitaryBoundary

/-- The three scalar labels in the eigenvalue group of order three. -/
abbrev Color := Fin 3

/-- The two repeated-eigenvalue cases, and a distinct pair indexed by its
missing color. -/
inductive RankTwoClass where
  | jordan (eigenvalue : Color)
  | scalar (eigenvalue : Color)
  | mixed (missing : Color)
  deriving DecidableEq

private def simpleBlocks (β : RankTwoClass) (a : Color) : Nat :=
  match β with
  | .jordan b => if a = b then 1 else 0
  | .scalar b => if a = b then 2 else 0
  | .mixed b => if a = b then 0 else 1

private def lengthTwoHomDim (β : RankTwoClass) (a : Color) : Nat :=
  match β with
  | .jordan b | .scalar b => if a = b then 2 else 0
  | .mixed b => if a = b then 0 else 1

/-- Signed injection count from a scalar block, by subtracting the zero map. -/
def simpleInj (a : Color) (β : RankTwoClass) : Int :=
  (-2) ^ simpleBlocks β a - 1

/-- Signed injection count from a length-two block. Its noninjective maps
factor through the length-one quotient. -/
def jordanInj (a : Color) (β : RankTwoClass) : Int :=
  (-2) ^ lengthTwoHomDim β a - (-2) ^ simpleBlocks β a

/-- For distinct eigenvalues, the two signed injection counts multiply. -/
def mixedInj (missing : Color) (β : RankTwoClass) : Int :=
  match missing with
  | 0 => simpleInj 1 β * simpleInj 2 β
  | 1 => simpleInj 0 β * simpleInj 2 β
  | 2 => simpleInj 0 β * simpleInj 1 β

private def sumThree (a : Color → Int) : Int := a 0 + a 1 + a 2

private theorem onColors (P : Color → Prop) (h0 : P 0) (h1 : P 1) (h2 : P 2) :
    ∀ a, P a
  | 0 => h0
  | 1 => h1
  | 2 => h2

/-- The rank-two identity giving the upper bound. The proof checks the nine
possibilities in the kernel using decidable integer arithmetic. -/
theorem rankTwoIdentity (β : RankTwoClass) :
    3 = sumThree (fun a => simpleInj a β) + sumThree (fun a => jordanInj a β) +
        sumThree (fun a => mixedInj a β) := by
  cases β with
  | jordan a | scalar a | mixed a =>
    revert a
    apply onColors <;> decide

/-- Integral column span on the set of source classes. -/
inductive Span {ι : Type} (columns : (ι → Int) → Prop) : (ι → Int) → Prop where
  | zero : Span columns (fun _ => 0)
  | generator {v} : columns v → Span columns v
  | add {v w} : Span columns v → Span columns w → Span columns (fun i => v i + w i)
  | scale (k : Int) {v} : Span columns v → Span columns (fun i => k * v i)

private theorem sumThreeMem {ι : Type} {columns : (ι → Int) → Prop}
    {v : Color → ι → Int} (h : ∀ a, Span columns (v a)) :
    Span columns (fun i => sumThree (fun a => v a i)) :=
  Span.add (Span.add (h 0) (h 1)) (h 2)

/-- Extend a function on the rank-two classes by zero, multiplying by the
signed injection count of the fixed disjoint orbit on its support. -/
def onFibre {ι : Type} (which : ι → Option RankTwoClass) (weight : ι → Int)
    (f : RankTwoClass → Int) (i : ι) : Int :=
  match which i with
  | none => 0
  | some β => weight i * f β

/-- If the weight-r-2, weight-r-1 and weight-r injection columns on this
fibre are congruent to 0, x and -x respectively, then 3x is in the
boundary column span. Here congruence is expressed by membership of the
difference in the actual integral span. -/
theorem threeTimesGenerator {ι : Type} (columns : (ι → Int) → Prop)
    (which : ι → Option RankTwoClass) (weight x : ι → Int)
    (low : Span columns (onFibre which weight (fun _ => 1)))
    (middle : ∀ a, Span columns (fun i => onFibre which weight (simpleInj a) i - x i))
    (highJ : ∀ a, Span columns (fun i => onFibre which weight (jordanInj a) i + x i))
    (highM : ∀ a, Span columns (fun i => onFibre which weight (mixedInj a) i + x i)) :
    Span columns (fun i => 3 * x i) := by
  have total := Span.add (Span.scale (-3) low)
    (Span.add (sumThreeMem middle) (Span.add (sumThreeMem highJ) (sumThreeMem highM)))
  refine Eq.mp (congrArg (Span columns) ?_) total
  funext i
  cases h : which i with
  | none => simp [sumThree, onFibre, h]; grind
  | some β =>
    have hβ := rankTwoIdentity β
    simp only [sumThree] at hβ
    simp [sumThree, onFibre, h]
    grind

/-- Alternating prefix of the weighted submodule counts. -/
def averagePrefix (N : Nat → Int) : Nat → Int
  | 0 => N 0
  | k + 1 => averagePrefix N k + (-1 : Int) ^ (k + 1) * N (k + 1)

theorem negTwoPowModThree (e : Nat) : ((-2 : Int) ^ e) % 3 = 1 := by
  induction e with
  | zero => decide
  | succ e ih => rw [Int.pow_succ]; omega

private theorem prefixDifference (N : Nat → Int) (k : Nat) :
    averagePrefix N (k+2) - averagePrefix N k =
        (-1 : Int)^k * (N (k+2) - N (k+1)) := by
  simp only [averagePrefix, Int.pow_succ]
  grind

/-- For a column of target rank 2r-1, submodule duality identifies the last
two counts. The multiplicity factor from the two fixed source dimensions
is a power of -2 and disappears modulo three. Here r = k+2. -/
theorem boundaryAverageModThree (N : Nat → Int) (k e : Nat)
    (duality : N (k+2) = N (k+1)) :
    (averagePrefix N (k+2) - (-2 : Int)^e * averagePrefix N k) % 3 = 0 := by
  have h := prefixDifference N k
  rw [duality, Int.sub_self, Int.mul_zero] at h
  have same : averagePrefix N (k+2) = averagePrefix N k := by omega
  rw [same, Int.sub_emod, Int.mul_emod, negTwoPowModThree]
  omega

/-- For target rank r-1 the last two counts are 0 and 1. The detector
therefore gives a nonzero residue on a generator of the quotient. -/
theorem generatorAverageModThree (N : Nat → Int) (k e : Nat)
    (top : N (k+2) = 0) (full : N (k+1) = 1) :
    (averagePrefix N (k+2) - (-2 : Int)^e * averagePrefix N k) % 3 =
      ((-1 : Int)^(k+1)) % 3 := by
  have h := prefixDifference N k
  rw [top, full] at h
  have sign : averagePrefix N (k+2) - averagePrefix N k = (-1 : Int)^(k+1) := by
    rw [Int.pow_succ]
    grind
  rw [← sign, Int.sub_emod (averagePrefix N (k+2)) ((-2 : Int)^e * averagePrefix N k),
    Int.mul_emod, negTwoPowModThree]
  omega

theorem generatorAverageNonzero (N : Nat → Int) (k e : Nat)
    (top : N (k+2) = 0) (full : N (k+1) = 1) :
    (averagePrefix N (k+2) - (-2 : Int)^e * averagePrefix N k) % 3 ≠ 0 := by
  have signValues (n : Nat) : (-1 : Int)^n = 1 ∨ (-1 : Int)^n = -1 := by
    induction n with
    | zero => decide
    | succ n ih => rw [Int.pow_succ]; rcases ih with h | h <;> rw [h] <;> decide
  rw [generatorAverageModThree N k e top full]
  rcases signValues (k+1) with h | h <;> rw [h] <;> decide

/-- An integer row on the class coordinates. Clearing the denominators of
the two finite group averages produces such a row. -/
structure IntegerRow (ι : Type) where
  eval : (ι → Int) → Int
  zero : eval (fun _ => 0) = 0
  add (v w : ι → Int) : eval (fun i => v i + w i) = eval v + eval w
  scale (k : Int) (v : ι → Int) : eval (fun i => k * v i) = k * eval v

private theorem rowOnSpan {ι : Type} {columns : (ι → Int) → Prop}
    (row : IntegerRow ι) (n : Int)
    (onColumns : ∀ v, columns v → n ∣ row.eval v)
    {v} (h : Span columns v) : n ∣ row.eval v := by
  induction h with
  | zero => rw [row.zero]; exact ⟨0, by grind⟩
  | generator hv => exact onColumns _ hv
  | add _ _ ihv ihw =>
    obtain ⟨a, ha⟩ := ihv
    obtain ⟨b, hb⟩ := ihw
    exact ⟨a+b, by rw [row.add, ha, hb]; grind⟩
  | scale k _ ih =>
    obtain ⟨a, ha⟩ := ih
    exact ⟨k*a, by rw [row.scale, ha]; grind⟩

/-- Combine the upper and lower certificates in the integer lattice.
The row is d times the difference of group averages. Its boundary values
are multiples of 3d and its generator value is d times a unit modulo 3. -/
theorem exactOrderThree {ι : Type} (columns : (ι → Int) → Prop) (x : ι → Int)
    (upper : Span columns (fun i => 3 * x i))
    (row : IntegerRow ι) (d b sign : Int) (hd : d ≠ 0)
    (unitSign : sign = 1 ∨ sign = -1)
    (onColumns : ∀ v, columns v → (3*d) ∣ row.eval v)
    (generatorValue : row.eval x = d * (3*b + sign)) (k : Int) :
    Span columns (fun i => k * x i) ↔ (3 : Int) ∣ k := by
  constructor
  · intro inSpan
    obtain ⟨t, ht⟩ := rowOnSpan row (3*d) onColumns inSpan
    rw [row.scale, generatorValue] at ht
    have cancelled : k * (3*b + sign) = 3*t :=
      Int.eq_of_mul_eq_mul_left hd (by grind)
    rcases unitSign with s | s
    · exact ⟨t-k*b, by grind⟩
    · exact ⟨k*b-t, by grind⟩
  · rintro ⟨t, ht⟩
    have multiple := Span.scale t upper
    refine Eq.mp (congrArg (Span columns) ?_) multiple
    funext i
    grind

end UnitaryBoundary
