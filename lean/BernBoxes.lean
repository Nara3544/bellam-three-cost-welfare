import BernBase
noncomputable section
namespace Bellam3
set_option synthInstance.maxHeartbeats 8000000
set_option synthInstance.maxSize 4096
set_option maxRecDepth 10000
set_option maxHeartbeats 4800000

set_option maxHeartbeats 50000000
set_option maxRecDepth 50000
theorem leaf0 : Good (Lx (Lb (box0))) (Lx (Lb (box17))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf1 : Good (Lt (La (La (Rx (Lb (box0)))))) (Lt (La (La (Rx (Lb (box17)))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf2 : Good (Lx (Rt (La (La (Rx (Lb (box0))))))) (Lx (Rt (La (La (Rx (Lb (box17))))))) := by
  exact endpoint_leaf (by decide +kernel) (by decide +kernel)

theorem leaf3 : Good (Lx (Lb (Rx (Rt (La (La (Rx (Lb (box0))))))))) (Lx (Lb (Rx (Rt (La (La (Rx (Lb (box17))))))))) := by
  exact endpoint_leaf (by decide +kernel) (by decide +kernel)

theorem leaf4 : Good (Lt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box0)))))))))) (Lt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box17)))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf5 : Good (Lb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box0))))))))))) (Lb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box17))))))))))) := by
  exact endpoint_leaf (by decide +kernel) (by decide +kernel)

theorem leaf6 : Good (Lx (La (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box0))))))))))))) (Lx (La (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box17))))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf7 : Good (Rx (La (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box0))))))))))))) (Rx (La (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box17))))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf8 : Good (Lx (Ra (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box0))))))))))))) (Lx (Ra (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box17))))))))))))) := by
  exact endpoint_leaf (by decide +kernel) (by decide +kernel)

theorem leaf9 : Good (Rx (Ra (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box0))))))))))))) (Rx (Ra (Rb (Rt (Rx (Lb (Rx (Rt (La (La (Rx (Lb (box17))))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf10 : Good (Lt (Rb (Rx (Rt (La (La (Rx (Lb (box0))))))))) (Lt (Rb (Rx (Rt (La (La (Rx (Lb (box17))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf11 : Good (La (Lx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0)))))))))))) (La (Lx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17)))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf12 : Good (Ra (Lx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0)))))))))))) (Ra (Lx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17)))))))))))) := by
  exact endpoint_leaf (by decide +kernel) (by decide +kernel)

theorem leaf13 : Good (Lx (La (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0))))))))))))) (Lx (La (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17))))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf14 : Good (Rx (La (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0))))))))))))) (Rx (La (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17))))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf15 : Good (Lb (Lx (Ra (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0)))))))))))))) (Lb (Lx (Ra (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17)))))))))))))) := by
  exact endpoint_leaf (by decide +kernel) (by decide +kernel)

theorem leaf16 : Good (Rb (Lx (Ra (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0)))))))))))))) (Rb (Lx (Ra (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17)))))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf17 : Good (Rx (Ra (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0))))))))))))) (Rx (Ra (Rx (Lb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17))))))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf18 : Good (Rb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box0)))))))))) (Rb (Rt (Rb (Rx (Rt (La (La (Rx (Lb (box17)))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf19 : Good (Lb (Lx (Ra (La (Rx (Lb (box0))))))) (Lb (Lx (Ra (La (Rx (Lb (box17))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf20 : Good (Rb (Lx (Ra (La (Rx (Lb (box0))))))) (Rb (Lx (Ra (La (Rx (Lb (box17))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf21 : Good (Lt (Rx (Ra (La (Rx (Lb (box0))))))) (Lt (Rx (Ra (La (Rx (Lb (box17))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf22 : Good (Lt (Lb (Rt (Rx (Ra (La (Rx (Lb (box0))))))))) (Lt (Lb (Rt (Rx (Ra (La (Rx (Lb (box17))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf23 : Good (Rt (Lb (Rt (Rx (Ra (La (Rx (Lb (box0))))))))) (Rt (Lb (Rt (Rx (Ra (La (Rx (Lb (box17))))))))) := by
  exact endpoint_leaf (by decide +kernel) (by decide +kernel)

theorem leaf24 : Good (Lx (Rb (Rt (Rx (Ra (La (Rx (Lb (box0))))))))) (Lx (Rb (Rt (Rx (Ra (La (Rx (Lb (box17))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf25 : Good (Rx (Rb (Rt (Rx (Ra (La (Rx (Lb (box0))))))))) (Rx (Rb (Rt (Rx (Ra (La (Rx (Lb (box17))))))))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf26 : Good (Ra (Rx (Lb (box0)))) (Ra (Rx (Lb (box17)))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf27 : Good (Lx (Rb (box0))) (Lx (Rb (box17))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf28 : Good (Lt (Rx (Rb (box0)))) (Lt (Rx (Rb (box17)))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem leaf29 : Good (Rt (Rx (Rb (box0)))) (Rt (Rx (Rb (box17)))) := by
  exact positive_leaf (by decide +kernel) (by decide +kernel)

theorem all_boxes : Good box0 box17 :=
  (split_b (split_x leaf0 (split_a (split_a (split_t leaf1 (split_x leaf2 (split_b (split_x leaf3 (split_t leaf4 (split_b leaf5 (split_a (split_x leaf6 leaf7) (split_x leaf8 leaf9))))) (split_t leaf10 (split_b (split_x (split_a leaf11 leaf12) (split_a (split_x leaf13 leaf14) (split_x (split_b leaf15 leaf16) leaf17))) leaf18))))) (split_x (split_b leaf19 leaf20) (split_t leaf21 (split_b (split_t leaf22 leaf23) (split_x leaf24 leaf25))))) leaf26)) (split_x leaf27 (split_t leaf28 leaf29)))

#print axioms all_boxes

end Bellam3

