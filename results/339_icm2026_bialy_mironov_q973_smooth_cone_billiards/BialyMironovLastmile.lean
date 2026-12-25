import Init

/- Algebraic cores only. No real analysis or infinite billiard is postulated here. -/
namespace ConeLastMile

-- Positive definiteness of a 2x2 form controls monotonicity of its directional
-- normal momentum. This is the numerator after differentiating at slope m.
theorem angularGram (A B C m : Int) :
    C*(A + 2*B*m + C*m*m) - (B + C*m)*(B + C*m) = A*C - B*B := by
  grind

-- For endpoint chord slopes H,L and metric speed weights nh,nl, the
-- signed weighted slope equals the tangent residual after clearing norms.
theorem bisectorNumerator (H L nh nl s : Int) :
    (s-L)*nh - (H-s)*nl = s*(nh+nl) - (L*nh+H*nl) := by
  grind

-- Sign of both derivatives persists for *all* choices of neighboring phases.
theorem facePropagation (g : Nat → Nat → Int)
    (lo hi p r : Nat) (hp : lo ≤ p) (hq : p ≤ hi) (hr : lo ≤ r) (hs : r ≤ hi)
    (co : ∀ a b c d, a ≤ c → b ≤ d → g a b ≤ g c d) :
    g lo lo ≤ g p r ∧ g p r ≤ g hi hi := by
  exact ⟨co _ _ _ _ hp hr, co _ _ _ _ hq hs⟩

-- All-length telescope for one-sided losses: no O(N) error is allowed.
theorem lossTelescope (h budget : Nat → Int)
    (step : ∀ k, h (k+1) - h k ≥ budget (k+1) - budget k) :
    ∀ n, h n - h 0 ≥ budget n - budget 0 := by
  intro n
  induction n with
  | zero => omega
  | succ k ih =>
    have hs := step k
    omega

-- Positivity certificates at a=1/8, d=a^3/12=1/6144.
-- Clearance in G'' after using 2*pi<7, scaled by 64*6144.
theorem curvatureMargin : (6144-1: Int) - 112 - 49*64 = 2895 := by decide
-- 2*pi*d >= 6*d; sinh(a)-a <= a^3/[6(1-a^2)].
-- Multiply lower phase margin by 512*378.
theorem phaseMargin : (189: Int) - 64 = 125 := by decide
-- Strict sign in a signed free-vs-constrained leading coefficient.
theorem opposed (c n d : Int) (hn : 0 < n) (hd : 0 < d)
    (h : c*d = -n) : c < 0 := by
  by_cases hc : 0 ≤ c
  · have hh := Int.mul_nonneg hc (Int.le_of_lt hd)
    omega
  · omega

end ConeLastMile
