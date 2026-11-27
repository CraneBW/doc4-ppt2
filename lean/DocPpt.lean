import Std
import DocPpt.PassTwoData
import DocPpt.TPData

/- Polynomial identities use Gaussian integers. All denominators in concrete
   checks are positive and checked by integer cross multiplication. -/
namespace DocPpt

structure ZC where
  re : Int
  im : Int
deriving DecidableEq, Repr

namespace ZC
def plus (a b : ZC) : ZC := ⟨a.re+b.re, a.im+b.im⟩
def times (a b : ZC) : ZC := ⟨a.re*b.re-a.im*b.im, a.re*b.im+a.im*b.re⟩
def star (a : ZC) : ZC := ⟨a.re,-a.im⟩
def normSq (a : ZC) : Int := a.re*a.re + a.im*a.im
end ZC

local infixl:65 " ⊞ " => ZC.plus
local infixl:70 " ⊗ " => ZC.times
open ZC

private theorem components {a b : ZC} (hr : a.re = b.re) (hi : a.im = b.im) : a=b := by
  cases a; cases b; simp_all

macro "poly_int" : tactic =>
  `(tactic| ((try simp only [Int.sub_eq_add_neg, Int.add_mul, Int.mul_add,
    Int.neg_mul, Int.mul_neg, Int.neg_add, Int.neg_neg, Int.mul_assoc,
    Int.mul_comm, Int.mul_left_comm, Int.mul_one, Int.one_mul, Int.mul_zero,
    Int.zero_mul]) <;> omega))

macro "complex_poly" : tactic =>
  `(tactic| (apply components <;> simp only [plus,times,star] <;> poly_int))

theorem addAssoc (a b c : ZC) : (a⊞b)⊞c = a⊞(b⊞c) := by complex_poly
theorem addComm (a b : ZC) : a⊞b=b⊞a := by complex_poly
theorem multAssoc (a b c : ZC) : (a⊗b)⊗c = a⊗(b⊗c) := by complex_poly
theorem multComm (a b : ZC) : a⊗b=b⊗a := by complex_poly
theorem leftDistrib (a b c : ZC) : a⊗(b⊞c)=(a⊗b)⊞(a⊗c) := by complex_poly
theorem rightDistrib (a b c : ZC) : (a⊞b)⊗c=(a⊗c)⊞(b⊗c) := by complex_poly
theorem starTimes (a b : ZC) : star (a⊗b)=star a⊗star b := by complex_poly
theorem starStar (a : ZC) : star (star a)=a := by complex_poly
theorem normTimes (a b : ZC) : normSq (a⊗b)=normSq a*normSq b := by
  simp only [normSq,times]; poly_int

def sector (b c x y : ZC) := (b⊗x)⊞(c⊗y)
def direct (b c e f : ZC) := (b⊗e)⊞(c⊗star f)
def flipped (b c e f : ZC) := (b⊗f)⊞(c⊗star e)

theorem composeOff (b c e f x y : ZC) :
    sector b c (sector e f x y) (sector (star f) (star e) x y) =
    sector (direct b c e f) (flipped b c e f) x y := by
  simp only [sector,direct,flipped]
  complex_poly

/-- The off-diagonal composition proof only uses these scalar laws. Fields
    are arguments of the theorem and introduce no global axioms. -/
structure CoefficientOps (α : Type u) where
  add : α → α → α
  mul : α → α → α
  conj : α → α
  assocAdd : ∀ a b c, add (add a b) c = add a (add b c)
  commAdd : ∀ a b, add a b = add b a
  assocMul : ∀ a b c, mul (mul a b) c = mul a (mul b c)
  distribLeft : ∀ a b c, mul a (add b c) = add (mul a b) (mul a c)
  distribRight : ∀ a b c, mul (add a b) c = add (mul a c) (mul b c)

def gaussianOps : CoefficientOps ZC :=
  ⟨plus,times,star,addAssoc,addComm,multAssoc,leftDistrib,rightDistrib⟩

theorem coefficientComposition (s : CoefficientOps α) (b c e f x y : α) :
    s.add (s.mul b (s.add (s.mul e x) (s.mul f y)))
      (s.mul c (s.add (s.mul (s.conj f) x) (s.mul (s.conj e) y))) =
    s.add (s.mul (s.add (s.mul b e) (s.mul c (s.conj f))) x)
      (s.mul (s.add (s.mul b f) (s.mul c (s.conj e))) y) := by
  have middle (u v w : α) : s.add u (s.add v w)=s.add v (s.add u w) := by
    rw [←s.assocAdd, s.commAdd u v, s.assocAdd]
  simp only [s.distribLeft,s.distribRight,s.assocMul,s.assocAdd]
  rw [middle (s.mul b (s.mul f y)) (s.mul c (s.mul (s.conj f) x))]

theorem coefficientGauge (s : CoefficientOps α) (x y z w one : α)
    (hinv : s.mul z w=one) (hid : s.mul one y=y) :
    s.mul (s.mul x z) (s.mul w y)=s.mul x y := by
  rw [s.assocMul, ←s.assocMul z w, hinv, hid]

def isum (idx : List ι) (f : ι → Int) : Int :=
  match idx with
  | [] => 0
  | i::is => f i + isum is f

private theorem sumAdd (idx : List ι) (f g : ι → Int) :
    isum idx (fun i => f i + g i) = isum idx f + isum idx g := by
  induction idx with
  | nil => rfl
  | cons _ _ ih => simp only [isum,ih]; omega

private theorem sumLeft (idx : List ι) (a : Int) (f : ι → Int) :
    a*isum idx f = isum idx (fun i => a*f i) := by
  induction idx with
  | nil => simp [isum]
  | cons _ _ ih => simp only [isum,Int.mul_add,ih]

private theorem sumRight (idx : List ι) (a : Int) (f : ι → Int) :
    isum idx f*a = isum idx (fun i => f i*a) := by
  induction idx with
  | nil => simp [isum]
  | cons _ _ ih => simp only [isum,Int.add_mul,ih]

private theorem sumZero (ys : List κ) : isum ys (fun _ => 0) = 0 := by
  induction ys with
  | nil => rfl
  | cons _ _ ih => simp only [isum, ih, Int.add_zero]

private theorem sumSwap (xs : List ι) (ys : List κ) (f : ι → κ → Int) :
    isum xs (fun i => isum ys (f i)) = isum ys (fun j => isum xs (fun i => f i j)) := by
  induction xs with
  | nil => exact (sumZero ys).symm
  | cons i xs ih => simp only [isum, sumAdd, ih]

def pop (idx : List ι) (a : ι → ι → Int) (x : ι → Int) (i : ι) :=
  isum idx (fun j => a i j * x j)
def populationProduct (idx : List ι) (a d : ι → ι → Int) (i j : ι) :=
  isum idx (fun k => a i k*d k j)

theorem composeDiag (idx : List ι) (a d : ι → ι → Int) (x : ι → Int) (i : ι) :
    pop idx a (pop idx d x) i = pop idx (populationProduct idx a d) x i := by
  simp only [pop,populationProduct,sumLeft,sumRight,Int.mul_assoc]
  exact sumSwap idx idx _

theorem filterOff (l r b c x y : ZC) :
    l⊗sector b c (r⊗x) (star r⊗y) = sector ((l⊗r)⊗b) ((l⊗star r)⊗c) x y := by
  simp only [sector,leftDistrib,multAssoc]
  rw [show b⊗(r⊗x)=r⊗(b⊗x) by rw [←multAssoc,multComm b r,multAssoc],
      show c⊗(star r⊗y)=star r⊗(c⊗y) by rw [←multAssoc,multComm c (star r),multAssoc]]

theorem middleGauge (x y z w : ZC) (inv : z⊗w=⟨1,0⟩) :
    (x⊗z)⊗(w⊗y)=x⊗y ∧ (x⊗star z)⊗(star w⊗y)=x⊗y := by
  have one (v : ZC) : (⟨1,0⟩ : ZC)⊗v=v := by complex_poly
  constructor
  · rw [multAssoc, ←multAssoc z w, inv, one]
  · rw [multAssoc, ←multAssoc (star z) (star w), ←starTimes, inv]
    exact congrArg (fun v => x⊗v) (one y)

theorem popGauge (idx : List ι) (a d : ι → ι → Int) (l r s t : ι → Int)
    (inv : ∀ k, s k*t k=1) (i j : ι) :
    populationProduct idx (fun u v => l u*a u v*s v) (fun u v => t u*d u v*r v) i j =
    l i * populationProduct idx a d i j * r j := by
  simp only [populationProduct,sumLeft,sumRight]
  apply congrArg (isum idx)
  funext k
  rw [show l i*a i k*s k*(t k*d k j*r j) =
    (s k*t k)*(l i*(a i k*d k j)*r j) by poly_int, inv, Int.one_mul]

/-- Cleared-denominator form. The middle population filters may be any
    positive rational reciprocals, represented over a common denominator. -/
theorem popGaugeScaled (idx : List ι) (a d : ι → ι → Int) (s t : ι → Int)
    (den : Int) (inv : ∀ k, s k*t k=den) (i j : ι) :
    populationProduct idx (fun u v => a u v*s v) (fun u v => t u*d u v) i j =
      den * populationProduct idx a d i j := by
  simp only [populationProduct,sumLeft]
  apply congrArg (isum idx)
  funext k
  rw [show a i k*s k*(t k*d k j)=(s k*t k)*(a i k*d k j) by poly_int, inv]

theorem middleGaugeScaled (x y z w : ZC) (den : Int) (inv : z⊗w=⟨den,0⟩) :
    (x⊗z)⊗(w⊗y)=x⊗(⟨den,0⟩⊗y) ∧
    (x⊗star z)⊗(star w⊗y)=x⊗(⟨den,0⟩⊗y) := by
  constructor
  · rw [multAssoc, ←multAssoc z w, inv]
  · rw [multAssoc, ←multAssoc (star z) (star w), ←starTimes, inv]
    rfl

theorem filteredDeterminant (l m r s a b z : Int) :
    (l*a*s)*(m*b*r)-(l*r*m*s)*z=(l*m*r*s)*(a*b-z) := by poly_int

theorem signCoherence (b c x y : ZC) (q : Int) :
    sector b c (⟨q,0⟩⊗x) (⟨q,0⟩⊗y)=⟨q,0⟩⊗sector b c x y := by
  simp only [sector]; complex_poly

theorem attenuationNumerator (n r p s : Int) (hn : 0 ≤ n) (hr : s ≤ r) (hp : s ≤ p) :
    (n+1)*s ≤ n*r+p := by
  have h := Int.mul_le_mul_of_nonneg_left hr hn
  rw [Int.add_mul, Int.one_mul]
  omega

theorem modulusDifference (b c e f : ZC) :
    normSq (direct b c e f) - normSq (flipped b c e f) =
    (normSq b - normSq c)*(normSq e - normSq f) := by
  simp only [direct,flipped,normSq,plus,times,star]; poly_int

theorem matchedModulus (b c e f : ZC) (h : normSq b=normSq c ∨ normSq e=normSq f) :
    normSq (direct b c e f)=normSq (flipped b c e f) := by
  have hd := modulusDifference b c e f
  rcases h with h | h <;> rw [h] at hd <;> simp at hd <;> omega

theorem returnProduct (aij aji dij dji : Int) :
    (aij*dji)*(aji*dij)=(aij*aji)*(dij*dji) := by poly_int

/-- Cauchy–Schwarz after all square roots have been named. This is the
    determinant surplus in the weighted edge budget. -/
theorem edgeBudgetSquare (a b c d : Int) :
    (a*a+c*c)*(b*b+d*d)-(a*b+c*d)*(a*b+c*d)=(a*d-b*c)*(a*d-b*c) := by poly_int

theorem edgeBudgetNonnegative (a b c d : Int) :
    (a*b+c*d)*(a*b+c*d) ≤ (a*a+c*c)*(b*b+d*d) := by
  have he := edgeBudgetSquare a b c d
  have hn : 0 ≤ (a*d-b*c)*(a*d-b*c) := by
    rcases Int.le_total 0 (a*d-b*c) with h|h
    · exact Int.mul_nonneg h h
    · exact Int.mul_nonneg_of_nonpos_of_nonpos h h
  omega

theorem squaredSlack (s : Int) :
    (1+s)*(1+s)-4*s=(1-s)*(1-s) := by poly_int

theorem slackNonnegative (s : Int) : 0 ≤ (1+s)*(1+s)-4*s := by
  rw [squaredSlack]
  rcases Int.le_total 0 (1-s) with h|h
  · exact Int.mul_nonneg h h
  · exact Int.mul_nonneg_of_nonpos_of_nonpos h h

theorem rearrangement (b c e f : Int) (h : c ≤ b) (k : f ≤ e) :
    b*f+c*e ≤ b*e+c*f := by
  have hp := Int.mul_nonneg (Int.sub_nonneg.mpr h) (Int.sub_nonneg.mpr k)
  have he : (b-c)*(e-f)=b*e+c*f-(b*f+c*e) := by poly_int
  rw [he] at hp
  omega

/-- The two phase vectors of a TCP atom under a diagonal output/input filter. -/
theorem atomFilter (s t u v : ZC) :
    (s⊗u)⊗(t⊗v)=(s⊗t)⊗(u⊗v) ∧
    (s⊗u)⊗star (t⊗v)=(s⊗star t)⊗(u⊗star v) := by
  constructor <;> complex_poly

theorem atomNorms (u v : ZC) :
    normSq (u⊗v)=normSq u*normSq v ∧ normSq (u⊗star v)=normSq u*normSq v := by
  rw [normTimes,normTimes]
  have hh : normSq (star v)=normSq v := by simp only [normSq,star]; poly_int
  rw [hh]; exact ⟨rfl,rfl⟩

/-- Entry of the output-first Choi matrix from its action on a matrix unit. -/
def matrixUnit (r s i j : Nat) : ZC := if i=r ∧ j=s then ⟨1,0⟩ else ⟨0,0⟩

theorem choiCoherence (i j : Nat) (hij : i ≠ j) (b c : ZC) :
    sector b c (matrixUnit i j i j) (matrixUnit i j j i)=b ∧
    sector b c (matrixUnit j i i j) (matrixUnit j i j i)=c := by
  have hji : j ≠ i := Ne.symm hij
  simp only [matrixUnit,hij,hji,and_self, ↓reduceIte]
  constructor <;> (apply components <;> simp [sector,times,plus])

/-- The swapped Choi edge gives the Gram form in u times conjugate(v). -/
theorem flippedProductWitness (ui uj vi vj coeff : ZC) :
    (star (ui⊗vj)⊗coeff)⊗(uj⊗vi) =
    (star (ui⊗star vi)⊗coeff)⊗(uj⊗star vj) := by
  have mid (a b c : ZC) : a⊗(b⊗c)=b⊗(a⊗c) := by
    rw [←multAssoc,multComm a b,multAssoc]
  simp only [starTimes,starStar,multComm,mid]

/-- Elimination of the mixed Fourier coefficient in two coupled Gram frames. -/
theorem coupledElimination (a m b c : Int) :
    (a-b)*(a-c)=a*(a+m-b-c)-(a*m-b*c) := by poly_int

/-- A complex sign sampler has the covariance of a real two-column Gram frame. -/
theorem realPlanePhases (x y z w : Int) :
    (⟨x,y⟩⊗star ⟨z,w⟩) ⊞ (⟨x,-y⟩⊗star ⟨z,-w⟩) = ⟨2*(x*z+y*w),0⟩ := by
  rw [Int.two_mul]
  complex_poly

/-- Expansion of the constant-vector test after pairing vertices 01 and 23. -/
theorem fourVertexBudget (g x y z w p q r s a b c d : Int) :
    g-2*(x+y+z+w)-2*(a*(1-p)+b*(1-q)+c*(1-r)+d*(1-s)) =
    g-2*(a+b+c+d)-2*(x+y-2*p)-2*(z+w-2*q)+
      2*(a-2)*p+2*(b-2)*q+2*c*r+2*d*s := by
  simp only [Int.two_mul]; poly_int

/-- The three samples at phases 1, -1 and i recover the constant and both
    components of the mixed coefficient, with no division. -/
theorem threePhaseProbe (d x y : Int) (hp : d+2*x=0) (hn : d-2*x=0)
    (hi : d-2*y=0) : d=0 ∧ x=0 ∧ y=0 := by
  have cancelTwo (v : Int) (h : 2*v=0) : v=0 :=
    (Int.mul_eq_zero.mp h).resolve_left (by decide)
  have hd := Int.eq_of_sub_eq_zero hn
  rw [hd, ←Int.two_mul] at hp
  have hx := cancelTwo (2*x) hp
  have hzero := hd.trans hx
  exact ⟨hzero,cancelTwo x hx,
    cancelTwo y ((Int.eq_of_sub_eq_zero hi).symm.trans hzero)⟩

theorem qubitFlatObstruction (a b : ZC) (h : normSq a=normSq b)
    (hr : (a⊗star b).re=0) (hi : (a⊗star b).im=0) : normSq a=0 := by
  have zero : normSq (a⊗star b)=0 := by simp only [normSq,hr,hi]; decide
  have conjNorm : normSq (star b)=normSq b := by simp only [normSq,star]; poly_int
  rw [normTimes,conjNorm,←h] at zero
  exact (Int.mul_eq_zero.mp zero).elim id id

/-- For rank-one normalized outer sectors both scalar norms are one.
    This identity then gives the phase-conjugate lift of a PCP decomposition. -/
theorem rankOneOuterSectors (b c e f : ZC) :
    (b⊗c)⊗star (direct b c e f) =
    ((⟨normSq b,0⟩⊗c)⊗star e) ⊞ ((⟨normSq c,0⟩⊗b)⊗f) := by
  apply components <;> simp only [direct,plus,times,star,normSq] <;> poly_int

namespace Kernel

private def labels := [0,1,2,3]
private def signs : List Int := [-1,1]
private def realZ (n : Int) : ZC := ⟨n,0⟩
private def zi (i : Nat) : ZC := if i=0 then ⟨5,0⟩ else if i=1 then ⟨0,0⟩ else ⟨3,0⟩
private def zj (i : Nat) : ZC := if i=0 then ⟨0,0⟩ else if i=1 then ⟨5,0⟩
  else if i=2 then ⟨4,0⟩ else ⟨0,4⟩
private def gram (i j : Nat) := zi i⊗star (zi j) ⊞ zj i⊗star (zj j)
private def sample (u v sc sf : Int) (i : Nat) : ZC × ZC :=
  let c := realZ sc ⊗ (zi i ⊞ zj i ⊗ ⟨0,u⟩)
  let f := realZ sf ⊗ (zi i ⊞ zj i ⊗ realZ v)
  (realZ 25 ⊞ c⊗star f, realZ 5⊗(f⊞c))

private def seeds := signs.flatMap fun u => signs.flatMap fun v =>
  signs.flatMap fun sc => signs.map fun sf => (u,v,sc,sf)

private def moments (i j : Nat) :=
  seeds.foldl (fun acc (u,v,sc,sf) =>
    let (hi,ki) := sample u v sc sf i
    let (hj,kj) := sample u v sc sf j
    (acc.1 ⊞ hi⊗star hj, acc.2 ⊞ ki⊗star kj))
    ((⟨0,0⟩,⟨0,0⟩) : ZC × ZC)

theorem atomKernel : seeds.all (fun (u,v,sc,sf) => labels.all (fun i =>
    let (h,k) := sample u v sc sf i
    decide (normSq h = normSq k))) = true := by rfl

theorem momentKernel : labels.all (fun i => labels.all (fun j =>
    let (h,k) := moments i j
    let z := gram i j
    h == realZ (16*(625+normSq z)) && k == realZ 800 ⊗ z)) = true := by rfl

private def a2 : List (List Int) := [[2,2,2,2],[2,2,4,1],[2,1,2,4],[2,4,1,2]]
private def d4 : List (List Int) := [[4,16,16,16],[1,4,8,2],[1,2,4,8],[1,8,2,4]]
private def g8 : List (List Int) := [[14,60,60,60],[15,56,66,72],[15,72,56,66],[15,66,72,56]]
private def atIJ (m : List (List Int)) (i j : Nat) : Int := (m.getD i []).getD j 0

theorem populationKernel : labels.all (fun i => labels.all (fun j =>
    decide (populationProduct labels (atIJ a2) (atIJ d4) i j = atIJ g8 i j))) = true := by rfl

-- Seven times the coherent row amplitude and the external diagonal gauge.
private def lam (i : Nat) : Int := if i=0 then 6 else 7
private def gauge (i : Nat) : Int := if i=0 then 2 else 1

-- Directed populations of all three edge certificates, with denominator 28.
private def edge28 (i j : Nat) : Int :=
  if i=0 then (if j=0 then 3 else 16) else (if j=0 then 4 else if i=j then 64 else 0)

theorem classicalKernel : labels.all (fun i => labels.all (fun j =>
    decide (8*(56*lam i*lam j*gauge i + 49*gauge j*edge28 i j) ≤
      atIJ g8 i j *49*gauge j*28))) = true := by rfl

-- Residual coherences at (0,j) are (1/7)*(1+|z/25|², 2z/25).
-- Both 2-by-2 products are (2/7)²: (1/28)(16/7)=(4/7)(1/7).
theorem edgeKernel : ([1,2,3] : List Nat).all (fun j =>
    let z := gram 0 j
    decide ((625+normSq z)^2 ≤ (2*625 : Int)^2) &&
    decide (2500*normSq z ≤ (2*625 : Int)^2)) = true ∧
    (1*64 = 8*8 ∧ 16*4 = 8*8) := by decide +kernel

/-- The rank-two inputs are Gram matrices by construction. The complementary
    2-by-2 PPT minors are checked after clearing positive denominators. -/
theorem pptKernel : labels.all (fun i => labels.all (fun j =>
    let n := normSq (gram i j)
    decide (625 ≤ atIJ a2 i j * atIJ a2 j i * 625 / 4) &&
    decide (625 ≤ atIJ d4 i j * atIJ d4 j i * 625 / 16) &&
    decide (n ≤ 625))) = true := by rfl

private def five := List.range 5
private def cycleEdge (i j : Nat) := ((i+1)%5 == j || (j+1)%5 == i)
private def fiveX (i j : Nat) : Int := if i=j then 5 else if cycleEdge i j then 3 else 0
private def fiveHorn (i j : Nat) : Int := if cycleEdge i j then -1 else 1

private def laplace (a : Nat → Nat → Int) : List Nat → List Nat → Int
  | [], _ => 1
  | i::is, js => isum js.zipIdx (fun (j,k) =>
      (if k%2=0 then 1 else -1)*a i j*laplace a is (js.erase j))

theorem hornKernel : isum five (fun i => isum five (fun j => fiveX i j*fiveHorn i j)) = -5 ∧
    ([1,2,3,4,5] : List Nat).map (fun k => laplace fiveX (List.range k) (List.range k)) =
      ([5,16,35,31,11] : List Int) := by constructor <;> rfl

open PassTwoData

private def zEntry (v : List (Int × Int)) (j : Nat) : ZC :=
  let p := v.getD j (0,0)
  ⟨p.1,p.2⟩

private def zMat (m : List (List (Int × Int))) (i j : Nat) := zEntry (m.getD i []) j
private def foldZ (xs : List α) (f : α → ZC) : ZC :=
  xs.foldl (fun a x => a ⊞ f x) ⟨0,0⟩

private def gapG (i j : Nat) := populationProduct labels (atIJ gapA) (atIJ gapA) i j
private def gapH (i j : Nat) : ZC :=
  if i=j then realZ (gapG i j) else
    direct (zMat gapB i j) (zMat gapC i j) (zMat gapB i j) (zMat gapC i j)
private def gapK (i j : Nat) : ZC :=
  if i=j then realZ (gapG i j) else
    flipped (zMat gapB i j) (zMat gapC i j) (zMat gapB i j) (zMat gapC i j)

private def checkFrame (frame : List (List (Int × Int))) (m : List (List (Int × Int)))
    (i j : Nat) : Bool :=
  (foldZ [0,1] (fun k => zMat frame i k ⊗ star (zMat frame j k))) ==
    (realZ gapUnit ⊗ zMat m i j)

theorem gapPptKernel : labels.all (fun i => labels.all (fun j =>
    checkFrame gapFrameB gapB i j && checkFrame gapFrameC gapC i j &&
    decide (0 ≤ atIJ gapA i j) &&
    decide (atIJ gapA i j * atIJ gapA j i = normSq (zMat gapB i j)) &&
    decide (normSq (zMat gapB i j) = normSq (zMat gapC i j)) &&
    (if i=j then zMat gapB i i == realZ gapUnit && zMat gapC i i == realZ gapUnit &&
      decide (atIJ gapA i i = gapUnit) else true))) = true := by rfl

private def measureEntry (i j : Nat) (which : Nat) : ZC :=
  foldZ gapProducts fun (weight, left, right) =>
    let li := zEntry left i
    let lj := zEntry left j
    let ri := zEntry right i
    let rj := zEntry right j
    realZ weight ⊗ (if which=0 then realZ (normSq li*normSq rj)
      else if which=1 then (li⊗ri)⊗star (lj⊗rj) else (li⊗star ri)⊗star (lj⊗star rj))

theorem gapProductKernel : gapProducts.length = 16 ∧
    gapProducts.all (fun t => decide (0<t.1)) = true ∧
    labels.all (fun i => labels.all (fun j => ([0,1,2] : List Nat).all (fun k =>
      let pop := atIJ gapClassical i j
      let left := measureEntry i j k ⊞ realZ (if k=0 ∨ i=j then pop*gapUnit^4 else 0)
      let target := if k=0 then realZ (gapG i j) else if k=1 then gapH i j else gapK i j
      decide (13*gapUnit < 1000000*pop) && (left == realZ (gapUnit^3) ⊗ target)))) = true := by
  exact ⟨rfl,rfl,rfl⟩

private def gapDen := gapUnit*gapUnit
private def epsNum := gapDen/1000000
private def popHi (i j : Nat) := 200000*(gapG i j + epsNum)
private def magLo (i j : Nat) := 199999*max 0 (gapUnit*atIJ gapLower i j-epsNum)

theorem gapObstructionKernel :
    decide (0 < gapUnit ∧ 1000000*epsNum = gapDen) &&
    labels.all (fun i => labels.all (fun j =>
      let m := atIJ gapLower i j * gapUnit
      decide (0≤m ∧ m≤2*gapDen ∧ m*m≤max (normSq (gapH i j)) (normSq (gapK i j))) &&
      decide (atIJ gapLower i j=atIJ gapLower j i))) &&
    decide (atIJ gapLower 0 2=0 ∧ atIJ gapLower 1 2=0) &&
    labels.all (fun i => decide (atIJ gapLower i i=0)) &&
    decide (199999*gapDen ≤ 100000*(gapUnit*atIJ gapLower 0 1-epsNum)) &&
    ([0,1] : List Nat).all (fun i =>
      decide (64*popHi i 2*popHi 2 i < (199999*gapDen)^2) &&
      decide (100*popHi i i*(popHi 2 2+popHi 3 3-2*magLo 2 3) < 9*(199999*gapDen)^2)) &&
    decide (40*(isum labels (fun i => popHi i i) -
              isum labels (fun i => isum labels (fun j => magLo i j))) +
              17*(magLo 0 3+magLo 1 3)<0) = true := by rfl

/-- Four unit qubit rows perform Hermitian tomography. The other determinant
    independently fixes a constant and its two real Fourier coefficients. -/
theorem tomographyKernel :
    laplace (atIJ [[25,0,0,0],[0,25,0,0],[9,16,24,0],[9,16,0,-24]]) labels labels =
      -360000 ∧
    laplace (atIJ [[1,2,0],[1,-2,0],[1,0,-2]]) [0,1,2] [0,1,2] = 8 := by
  exact ⟨rfl,rfl⟩

-- Ascending integer coefficient lists, evaluated at y = n-6. This tests
-- a polynomial identity in the coefficient ring, rather than sampled values.
private def coeffAdd : List Int → List Int → List Int
  | [], b => b
  | a, [] => a
  | u::a, v::b => (u+v)::coeffAdd a b
private def coeffScale (k : Int) (a : List Int) := a.map (fun v => k*v)
private def coeffSub (a b : List Int) := coeffAdd a (coeffScale (-1) b)
private def coeffMul : List Int → List Int → List Int
  | [], _ => []
  | [c], b => coeffScale c b
  | c::d::a, b => coeffAdd (coeffScale c b) (0::coeffMul (d::a) b)
private def coeffPow (a : List Int) : Nat → List Int
  | 0 => [1]
  | n+1 => coeffMul a (coeffPow a n)

private def familyPoly : List Int := Id.run do
  let n : List Int := [6,1]
  let den := coeffAdd (coeffPow n 2) [1]
  let t := coeffScale 2 n
  let s := coeffSub (coeffPow n 2) [1]
  let d4 := coeffPow den 4
  let mixed := coeffSub (coeffScale 2 d4) (coeffMul t (coeffPow s 3))
  let rest := coeffMul (coeffPow t 2) (coeffAdd (coeffScale 2 (coeffPow den 2)) (coeffPow t 2))
  return coeffSub (coeffSub (coeffPow mixed 2) (coeffScale 2 (coeffPow d4 2)))
    (coeffScale 4 (coeffMul rest d4))

theorem familyPolynomialKernel : familyPoly.length=17 ∧ familyPoly.head?=some 321478586690 ∧
    familyPoly.all (fun a => decide (0<a))=true := by exact ⟨rfl,rfl,rfl⟩

/-- The two Gram codimensions and the tomography norm yield the rational
    denominator in the robust diagonal obstruction. -/
theorem coreGapDenominator : (2*24-5-4 : Nat)=39 ∧ 2*25^2<9*12^2 ∧
    (40^4*39*144^3 : Nat)=298120642560000 := by decide +kernel

open TPData
private def filtAt (v : List Int) (i : Nat) := v.getD i 0

private def checkTPSector (src outer inner sq : List (List (Int × Int))) (i j : Nat) :=
  let rij := filtAt tpR i * filtAt tpR j
  let zij := filtAt tpZ i * filtAt tpZ j
  let h := zMat src i j
  (realZ (gapUnit*tpUnit) ⊗ zMat outer i j == realZ rij ⊗ h) &&
  (realZ (gapUnit*rij) ⊗ zMat inner i j == realZ (tpUnit*zij) ⊗ h) &&
  (realZ gapUnit ⊗ zMat sq i j == realZ tpAlpha ⊗ h)

private def tpMaps := [(tpOuterA,tpOuterB,tpOuterC),(tpInnerA,tpInnerB,tpInnerC),
                        (tpSquareA,tpSquareB,tpSquareC)]

theorem rationalTPKernel : decide (0<tpUnit ∧ 0<tpAlpha) &&
    labels.all (fun i => decide (0<filtAt tpR i ∧ 0<filtAt tpZ i ∧ 0<filtAt tpL i)) &&
    tpMaps.all (fun (a,b,c) => labels.all (fun j =>
      decide (isum labels (fun i => atIJ a i j) = tpUnit) &&
      labels.all (fun i => decide (0 ≤ atIJ a i j ∧
        max (normSq (zMat b i j)) (normSq (zMat c i j)) ≤ atIJ a i j*atIJ a j i)))) &&
    labels.all (fun i => labels.all (fun j =>
      checkTPSector gapB tpOuterB tpInnerB tpSquareB i j &&
      checkTPSector gapC tpOuterC tpInnerC tpSquareC i j)) = true := by rfl

private def inGap (num den : Int) (i j : Nat) : Bool :=
  let delta := num*gapDen - gapG i j*den
  decide (0 ≤ delta ∧ 1000000*delta < gapDen*den)

theorem rationalTPPopulationKernel : labels.all (fun i => labels.all (fun j =>
    let mix := populationProduct labels (atIJ tpOuterA) (atIJ tpInnerA) i j
    let sq := populationProduct labels (atIJ tpSquareA) (atIJ tpSquareA) i j
    inGap mix ((filtAt tpZ j)^2) i j &&
    inGap (sq*(filtAt tpL j)^2) ((filtAt tpL i)^2*tpAlpha^2) i j &&
    (if i≠2 ∧ j≠2 then
      decide (atIJ tpOuterA i j*gapUnit*tpUnit = atIJ gapA i j*(filtAt tpR j)^2) &&
      decide (atIJ tpInnerA i j*gapUnit*(filtAt tpR i)^2 =
        atIJ gapA i j*(filtAt tpZ j)^2*tpUnit) &&
      decide (atIJ tpSquareA i j*gapUnit*(filtAt tpL j)^2 =
        tpAlpha*atIJ gapA i j*(filtAt tpL i)^2)
    else true))) = true := by rfl

end Kernel
end DocPpt
