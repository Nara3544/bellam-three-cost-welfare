import BellamTies

/-! Statements and axioms of the end-to-end three-cost formalization. -/

open MeasureTheory

#check @Bellam3.Seller3
#check @Bellam3.BestResponse
#check @Bellam3.IsBuyer
#check @Bellam3.Wel
#check @Bellam3.Wfb
#print Bellam3.guarantee3
#check @Bellam3.three_cost_lower
#check @Bellam3.three_cost_upper
#check @Bellam3.guarantee3_eq
#check @Bellam3.guarantee3_eq_one_sub_Lstar
#check @Bellam3.advWel_le
#check @Bellam3.advSel_best
#check @Bellam3.measurable_advIdx
#check @Bellam3.measurable_advWel
#check @Bellam3.iInf_Wel_eq
#check @Bellam3.guarantee3_eq_adverse

#print axioms Bellam3.three_cost_lower
#print axioms Bellam3.three_cost_upper
#print axioms Bellam3.guarantee3_eq
#print axioms Bellam3.guarantee3_eq_one_sub_Lstar
#print axioms Bellam3.advWel_le
#print axioms Bellam3.measurable_advIdx
#print axioms Bellam3.measurable_advWel
#print axioms Bellam3.iInf_Wel_eq
#print axioms Bellam3.guarantee3_eq_adverse
