import Init

/-!
# Algebra behind the tetrahedral Gaussian partition

Coordinates are scaled by sqrt 8, and the second circle intersection by
an additional factor three.  Trigonometric statements here are encoded
by their exact cosine and polynomial certificates. No operator on a
space of functions is defined in this file.
-/
namespace MilmanG3Q5

structure V where
  x : Int
  y : Int
  z : Int
deriving DecidableEq, BEq, Repr

def add (a b : V) : V := ⟨a.x+b.x,a.y+b.y,a.z+b.z⟩
def sub (a b : V) : V := ⟨a.x-b.x,a.y-b.y,a.z-b.z⟩
def sc (k : Int) (a : V) : V := ⟨k*a.x,k*a.y,k*a.z⟩
def dot (a b : V) : Int := a.x*b.x + a.y*b.y + a.z*b.z
def cross (a b : V) : V :=
  ⟨a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x⟩

def ps : List V := [⟨1,1,1⟩,⟨1,-1,-1⟩,⟨-1,1,-1⟩,⟨-1,-1,1⟩]

def seedTest : Bool := ps.all fun p => ps.all fun q =>
  dot p q == (if p == q then 3 else -1)

theorem seedGram : seedTest = true := by decide

def cornerTest : Bool := ps.all fun p => ps.all fun j =>
  ps.all fun k => ps.all fun l =>
    if p == j || p == k || p == l || j == k || j == l || k == l then true else
    let a := sub p j
    let b := sub p k
    let n := sub p l
    let h := sub (sc 2 (add a b)) (sc 3 n)
    let g := sub (sc 2 a) n
    let f := sub (sc 2 b) n
    dot h h == 72 && dot h a == 12 && dot h b == 12 && dot h n == -8 &&
    dot g g == 24 && dot f f == 24 && 3 * dot f g == 24 &&
    dot (sub n (sc 2 a)) p == dot p n - 8

/-- Unit second pole; supplementary angle has cosine -1/3; Robin identity. -/
theorem cornerAndPole : cornerTest = true := by decide

theorem robinGap : (9 : Int)*9-64=17 ∧ 64*9=576 ∧ (0:Int)<17 := by decide

/-- On ascending oriented edges 01,02,03,12,13,23 the free circulations
are the values on 01,02,12. This is an integral three-parameter chart. -/
theorem incidenceChart (a b c d e f : Int) :
    (-a-b-c=0 ∧ a-d-e=0 ∧ b+d-f=0 ∧ c+e+f=0) ↔
    (c= -a-b ∧ e=a-d ∧ f=b+d) := by omega

/-- Endpoint amplitudes at k alpha = pi obey unsigned incidence.
There are exactly two free integer parameters. -/
theorem endpointChart (a b c d e f : Int) :
    (a+b+c=0 ∧ a+d+e=0 ∧ b+d+f=0 ∧ c+e+f=0) ↔
    (c= -a-b ∧ d= -a-b ∧ e=b ∧ f=a) := by omega

def p (i : Nat) : V := ps[i]?.getD ⟨0,0,0⟩

def orientations : List (Nat × Nat × Nat × Nat) :=
  [(0,1,2,3),(0,2,3,1),(0,3,1,2),(1,2,0,3),(1,3,2,0),(2,3,0,1)]

def rotationTest : Bool := orientations.all fun (i,j,k,l) =>
  let m := sub (p i) (p j)
  let u := sc (-1) (p k)
  let v := sc (-1) (p l)
  cross (add (sc 3 v) u) m == sc 8 u &&
  cross (sub (sc (-1) v) (sc 3 u)) m == sc 8 v

/-- All three generator rows simultaneously satisfy the common oriented
angular derivative condition at both ends of every wall. -/
theorem angularRotationTrace : rotationTest = true := by decide

theorem rotationsIndependent (x y z : Int)
    (a : -4*x-2*y+2*z=0) (b : 4*x-2*y+2*z=0)
    (c : 2*x-4*y-2*z=0) : x=0 ∧ y=0 ∧ z=0 := by omega

def rowTest : Bool :=
  let m := sub (p 0) (p 1)
  let n := sub (p 0) (p 2)
  cross (sc (-1) (p 2)) m == ⟨-4,-2,2⟩ &&
  cross (sc (-1) (p 3)) m == ⟨4,-2,2⟩ &&
  cross (sc (-1) (p 3)) n == ⟨2,-4,-2⟩

theorem independentRowsAreGeometric : rowTest = true := by decide

/-- ODE coefficients on t^j in the conjugated Laguerre operator:
the first component is the diagonal, the second the t^(j-1) term.
Integers suffice for the polynomial identity; no completeness assertion. -/
theorem laguerreMonomial (k j : Int) :
    (k-2*(-j),-2*(j*(j-1)+(k+1)*j)) = (k+2*j,-2*j*(k+j)) := by
  congr 1 <;> grind

theorem gapOrdering : (5:Int)*2 < 3*4 ∧ (-1:Int)*3 < (-1)*2 ∧ (-1:Int)<0 := by decide

/-- Numerator of 4x^2+2x-1 at one third, and strict cosine ordering. -/
theorem polygonCertificate : (4:Int)+2*3-9=1 ∧ (1:Int)*2<1*3 := by decide

theorem noSideCount (n : Nat) : ¬ (5<n ∧ n<6) := by omega

/-- Euler equation for h/r^a=1+q, q=(eps/r)^(2a), after clearing r.
The second identity is the drift-loss numerator. -/
theorem reflectedEuler (a q : Int) :
    (a*(a-1)+a*(a+1)*q)+a*(1-q)=a*a*(1+q) ∧
    a*(1+q)-a*(1-q)=2*a*q := by constructor <;> grind

theorem artificialNeumann (a : Int) : a*(1-1)=0 := by simp

/-- Cleared polynomial for 1-(1+t)^(-2) <= 2t, t>=0. -/
theorem varianceRemainder (t : Int) :
    2*t*(1+t)*(1+t)-((1+t)*(1+t)-1)=t*t*(3+2*t) := by grind

end MilmanG3Q5
#print axioms MilmanG3Q5.seedGram
#print axioms MilmanG3Q5.cornerAndPole
#print axioms MilmanG3Q5.robinGap
#print axioms MilmanG3Q5.incidenceChart
#print axioms MilmanG3Q5.endpointChart
#print axioms MilmanG3Q5.angularRotationTrace
#print axioms MilmanG3Q5.rotationsIndependent
#print axioms MilmanG3Q5.independentRowsAreGeometric
#print axioms MilmanG3Q5.laguerreMonomial
#print axioms MilmanG3Q5.gapOrdering
#print axioms MilmanG3Q5.polygonCertificate
#print axioms MilmanG3Q5.noSideCount
#print axioms MilmanG3Q5.reflectedEuler
#print axioms MilmanG3Q5.artificialNeumann
#print axioms MilmanG3Q5.varianceRemainder
