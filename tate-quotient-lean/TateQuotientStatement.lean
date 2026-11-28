import TateQuotient

open scoped BigOperators
open TateQuotient

section

variable {M : Type*} [AddCommGroup M]
variable (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D)

example : D.ker ⊓ Q.range = (D.comp Q).ker.map Q :=
  ker_inf_range_eq_map_ker_comp D Q

example : Q.ker ⊓ D.range = (D.comp Q).ker.map D :=
  ker_inf_range_swap_eq_map_ker_comp D Q comm

example (γ : AddMonoid.End M) (k gap : ℕ) :
    let D : AddMonoid.End M := γ ^ (3 ^ k) - 1
    let Q : AddMonoid.End M := ∑ j ∈ Finset.range (3 ^ gap), (γ ^ (3 ^ k)) ^ j
    let upper : AddMonoid.End M := γ ^ (3 ^ (k + gap)) - 1
    D.comp Q = upper ∧ Q.comp D = upper :=
  cyclicDifference_comp_cyclicNorm γ k gap

example (x : M) :
    (traceToFixed D Q comm (QuotientAddGroup.mk' D.range x) : M ⧸ (D.comp Q).range) =
      QuotientAddGroup.mk' (D.comp Q).range (Q x) :=
  rfl

example : (traceToFixed D Q comm).ker = Q.ker.map (QuotientAddGroup.mk' D.range) :=
  ker_traceToFixed D Q comm

noncomputable example :
    Q.ker ⧸ ((D.comp Q).ker.map D).comap Q.ker.subtype ≃+ (traceToFixed D Q comm).ker :=
  traceKernelEquiv D Q comm

example (x : Q.ker) :
    (traceKernelEquiv D Q comm (QuotientAddGroup.mk' _ x) : M ⧸ D.range) =
      QuotientAddGroup.mk' D.range (x : M) :=
  rfl

noncomputable example :
    D.ker ⧸ ((D.comp Q).ker.map Q).comap D.ker.subtype ≃+
      ((descendedDifference D Q comm).ker ⧸ (traceToFixed D Q comm).range) :=
  traceCokernelEquiv D Q comm

example (x : D.ker) :
    traceCokernelEquiv D Q comm (QuotientAddGroup.mk' _ x) =
      QuotientAddGroup.mk' (traceToFixed D Q comm).range (fixedClassHom D Q comm x) :=
  rfl

end

#print axioms TateQuotient.ker_inf_range_eq_map_ker_comp
#print axioms TateQuotient.ker_inf_range_swap_eq_map_ker_comp
#print axioms TateQuotient.cyclicDifference
#print axioms TateQuotient.cyclicNorm
#print axioms TateQuotient.cyclicDifference_comp_cyclicNorm
#print axioms TateQuotient.range_le_comap_comp
#print axioms TateQuotient.traceMap
#print axioms TateQuotient.ker_traceMap
#print axioms TateQuotient.descendedDifference
#print axioms TateQuotient.traceMap_mem_fixed
#print axioms TateQuotient.traceToFixed
#print axioms TateQuotient.ker_traceToFixed
#print axioms TateQuotient.kernelClassHom
#print axioms TateQuotient.kernelClassHom_surjective
#print axioms TateQuotient.ker_kernelClassHom
#print axioms TateQuotient.traceKernelEquiv
#print axioms TateQuotient.fixedClassHom
#print axioms TateQuotient.fixedClass_adjust
#print axioms TateQuotient.cokernelClassHom
#print axioms TateQuotient.cokernelClassHom_surjective
#print axioms TateQuotient.ker_cokernelClassHom
#print axioms TateQuotient.traceCokernelEquiv
