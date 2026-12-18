import Mathlib.Data.Real.Basic

/-! Normalized coordinates of `four-cost/PROOF.md` §1 and the polynomial (P). -/

noncomputable section
namespace BellamK.P4

/-- Normalized coordinates: `p = F₁`, `W, C, D` and the normalized mean cost `m`. -/
def pp (a b g : ℝ) : ℝ := (1-a)*(1-b)*(1-g)
def WW (x : ℝ) : ℝ := 1 - x
def CC (a x : ℝ) : ℝ := 1 - x + a*x
def DD (a b x : ℝ) : ℝ := 1 - x + a*x + b*x
def mm (a b g x : ℝ) : ℝ := 1 - pp a b g - pp a b g * x * (a+b+g)

/-- The polynomial (P). -/
def Ppoly (a b g x : ℝ) : ℝ :=
  81*(WW x*CC a x*DD a b x + mm a b g x*(a*x*CC a x*(DD a b x+b*g*x) + b*x*WW x*DD a b x
    + g*x*WW x*CC a x))
  - 419*pp a b g*x*((a+b+g)*DD a b x + a*b*g*x)*WW x*CC a x

end BellamK.P4
