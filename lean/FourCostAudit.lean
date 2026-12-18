import Bellam4Witness
import Bellam4Rho

/-! Statements and axioms of the four-cost formalization: the counterexample
(`guarantee 4 ≤ ρw < 419/500`) and the Appendix B family lower bound
(`419/500 ≤ famValue`). -/

#check @BellamK.Seller
#check @BellamK.BestResponse
#print BellamK.guarantee
#check @BellamK.W4.witness_upper
#check @BellamK.guarantee_four_le
#check @BellamK.ρw_lt

#print BellamK.Fam.Par
#print BellamK.Fam.Par.seller
#print BellamK.Fam.Par.buyer
#print BellamK.Fam.famValue
#check @BellamK.P4.Ppoly_nonneg
#check @BellamK.P4.ineq_one
#check @BellamK.Fam.Par.family_lower
#check @BellamK.Fam.famValue_ge
#check @BellamK.Fam.guarantee_le_famValue
#check @BellamK.Fam.separation
#check @BellamK.Fam.guarantee_lt_famValue
#print BellamK.Fam.Par.eqMass
#print BellamK.Fam.rho4
#check @BellamK.Fam.famValue_le_rhoOf
#check @BellamK.Fam.counterexample_below_rho4
#check @BellamK.Fam.counterexample_below_any_rule
#check @BellamK.Fam.ρw_decimals

#print axioms BellamK.W4.witness_upper
#print axioms BellamK.guarantee_four_le
#print axioms BellamK.ρw_lt
#print axioms BellamK.Fam.Par.family_lower
#print axioms BellamK.Fam.famValue_ge
#print axioms BellamK.Fam.separation
#print axioms BellamK.Fam.guarantee_lt_famValue
#print axioms BellamK.Fam.counterexample_below_rho4
#print axioms BellamK.Fam.counterexample_below_any_rule
#print axioms BellamK.Fam.ρw_decimals
