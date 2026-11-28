import Mathlib.Algebra.Group.Hom.End
import Mathlib.Algebra.Ring.GeomSum
import Mathlib.GroupTheory.QuotientGroup.Basic

/-! # A kernel and cokernel calculation for a commuting difference and norm -/

namespace TateQuotient

open scoped BigOperators

variable {M : Type*} [AddCommGroup M]

/-- The intersection of the kernel of a map with the image of a second map. -/
theorem ker_inf_range_eq_map_ker_comp (D Q : AddMonoid.End M) :
    D.ker ⊓ Q.range = (D.comp Q).ker.map Q := by
  apply AddSubgroup.ext
  intro x
  constructor
  · rintro ⟨hx, y, hy⟩
    exact ⟨y, show D (Q y) = 0 from (congrArg D hy).trans hx, hy⟩
  · rintro ⟨y, hy, hxy⟩
    exact ⟨show D x = 0 from (congrArg D hxy).symm.trans hy, y, hxy⟩

/-- The reversed intersection uses the same composite when the two maps commute. -/
theorem ker_inf_range_swap_eq_map_ker_comp (D Q : AddMonoid.End M)
    (comm : D.comp Q = Q.comp D) :
    Q.ker ⊓ D.range = (D.comp Q).ker.map D :=
  (ker_inf_range_eq_map_ker_comp Q D).trans (congrArg (fun f ↦ f.ker.map D) comm.symm)

/-- The difference for the base layer `k` of a 3-power tower. -/
def cyclicDifference (γ : AddMonoid.End M) (k : ℕ) : AddMonoid.End M :=
  γ ^ (3 ^ k) - 1

/-- The norm counts all `3 ^ gap` summands, including repetitions in a finite module. -/
def cyclicNorm (γ : AddMonoid.End M) (k gap : ℕ) : AddMonoid.End M :=
  ∑ j ∈ Finset.range (3 ^ gap), (γ ^ (3 ^ k)) ^ j

/-- The difference and norm commute, and their composite is the upper difference. -/
theorem cyclicDifference_comp_cyclicNorm (γ : AddMonoid.End M) (k gap : ℕ) :
    (cyclicDifference γ k).comp (cyclicNorm γ k gap) = cyclicDifference γ (k + gap) ∧
    (cyclicNorm γ k gap).comp (cyclicDifference γ k) = cyclicDifference γ (k + gap) := by
  have hp : (γ ^ (3 ^ k)) ^ (3 ^ gap) = γ ^ (3 ^ (k + gap)) := by
    rw [← pow_mul, ← pow_add]
  exact ⟨(mul_geom_sum _ _).trans (congrArg (fun f ↦ f - 1) hp),
    (geom_sum_mul _ _).trans (congrArg (fun f ↦ f - 1) hp)⟩

/-- A commuting map `Q` sends the image of `D` into the image of their composite. -/
theorem range_le_comap_comp (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    D.range ≤ (D.comp Q).range.comap Q := by
  rintro _ ⟨x, rfl⟩
  exact ⟨x, DFunLike.congr_fun comm x⟩

/-- The quotient homomorphism induced by the norm. -/
def traceMap (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    M ⧸ D.range →+ M ⧸ (D.comp Q).range :=
  QuotientAddGroup.map D.range (D.comp Q).range Q (range_le_comap_comp D Q comm)

/-- The kernel on the lower quotient is the image of the ambient norm kernel. -/
theorem ker_traceMap (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    (traceMap D Q comm).ker = Q.ker.map (QuotientAddGroup.mk' D.range) := by
  refine (QuotientAddGroup.ker_map D.range (D.comp Q).range Q
    (range_le_comap_comp D Q comm)).trans ?_
  apply AddSubgroup.ext
  intro z
  constructor
  · rintro ⟨x, hx, rfl⟩
    change Q x ∈ (D.comp Q).range at hx
    obtain ⟨y, hy⟩ := hx
    have hq : Q (D y) = Q x := (DFunLike.congr_fun comm y).symm.trans hy
    have hd : QuotientAddGroup.mk' D.range (D y) = 0 :=
      (QuotientAddGroup.eq_zero_iff _).2 ⟨y, rfl⟩
    exact ⟨x - D y, show Q (x - D y) = 0 by rw [map_sub, hq, sub_self],
      by rw [map_sub, hd, sub_zero]⟩
  · rintro ⟨x, hx, rfl⟩
    change Q x = 0 at hx
    exact ⟨x, ⟨0, (map_zero (D.comp Q)).trans hx.symm⟩, rfl⟩

/-- The difference induces an endomorphism on the upper quotient. -/
def descendedDifference (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    AddMonoid.End (M ⧸ (D.comp Q).range) :=
  QuotientAddGroup.map (D.comp Q).range (D.comp Q).range D (by
    rintro _ ⟨x, rfl⟩
    exact ⟨D x, (congrArg D (DFunLike.congr_fun comm x)).symm⟩)

/-- The image of the trace consists of fixed classes. -/
theorem traceMap_mem_fixed (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D)
    (x : M ⧸ D.range) :
    traceMap D Q comm x ∈ (descendedDifference D Q comm).ker := by
  obtain ⟨y, rfl⟩ := QuotientAddGroup.mk'_surjective D.range x
  exact (QuotientAddGroup.eq_zero_iff _).2 ⟨y, rfl⟩

/-- The norm map with codomain restricted to the actual fixed subgroup. -/
def traceToFixed (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    M ⧸ D.range →+ (descendedDifference D Q comm).ker :=
  (traceMap D Q comm).codRestrict _ (traceMap_mem_fixed D Q comm)

/-- Restricting the trace's codomain does not affect its kernel. -/
theorem ker_traceToFixed (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    (traceToFixed D Q comm).ker = Q.ker.map (QuotientAddGroup.mk' D.range) := by
  refine Eq.trans ?_ (ker_traceMap D Q comm)
  apply AddSubgroup.ext
  intro z
  change traceToFixed D Q comm z = 0 ↔ traceMap D Q comm z = 0
  exact ⟨fun h ↦ congrArg Subtype.val h, fun h ↦ Subtype.ext h⟩

/-- Ambient norm-kernel elements give classes in the kernel of the quotient trace. -/
def kernelClassHom (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    Q.ker →+ (traceToFixed D Q comm).ker :=
  ((QuotientAddGroup.mk' D.range).comp Q.ker.subtype).codRestrict _ (fun x ↦
    (ker_traceToFixed D Q comm).symm ▸
      (show QuotientAddGroup.mk' D.range (x : M) ∈ Q.ker.map (QuotientAddGroup.mk' D.range)
        from ⟨x, x.property, rfl⟩))

/-- Every quotient trace-kernel class has a representative in the ambient norm kernel. -/
theorem kernelClassHom_surjective (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    Function.Surjective (kernelClassHom D Q comm) := by
  intro z
  have hz := (ker_traceToFixed D Q comm).le z.property
  obtain ⟨y, hy, h⟩ := hz
  exact ⟨⟨y, hy⟩, Subtype.ext h⟩

/-- The representative map loses exactly the difference of the upper kernel. -/
theorem ker_kernelClassHom (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    (kernelClassHom D Q comm).ker = ((D.comp Q).ker.map D).comap Q.ker.subtype := by
  apply AddSubgroup.ext
  intro x
  change kernelClassHom D Q comm x = 0 ↔ (x : M) ∈ (D.comp Q).ker.map D
  calc
    _ ↔ QuotientAddGroup.mk' D.range (x : M) = 0 :=
      ⟨fun h ↦ congrArg Subtype.val h, fun h ↦ Subtype.ext h⟩
    _ ↔ (x : M) ∈ D.range := QuotientAddGroup.eq_zero_iff _
    _ ↔ (x : M) ∈ Q.ker ⊓ D.range := ⟨fun h ↦ ⟨x.property, h⟩, fun h ↦ h.2⟩
    _ ↔ _ := (ker_inf_range_swap_eq_map_ker_comp D Q comm) ▸ Iff.rfl

/-- The quotient description of the kernel of the trace into fixed classes. -/
noncomputable def traceKernelEquiv (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    Q.ker ⧸ ((D.comp Q).ker.map D).comap Q.ker.subtype ≃+ (traceToFixed D Q comm).ker :=
  QuotientAddGroup.liftEquiv _ (kernelClassHom_surjective D Q comm)
    (ker_kernelClassHom D Q comm).symm

/-- Ambient difference-kernel elements define fixed classes on the upper quotient. -/
def fixedClassHom (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    D.ker →+ (descendedDifference D Q comm).ker :=
  ((QuotientAddGroup.mk' (D.comp Q).range).comp D.ker.subtype).codRestrict _ (fun x ↦
    show QuotientAddGroup.mk' (D.comp Q).range (D x) = 0 from
      (congrArg (QuotientAddGroup.mk' (D.comp Q).range) x.property).trans (map_zero _))

/-- Every fixed class has an ambient difference-kernel representative modulo the trace. -/
theorem fixedClass_adjust (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D)
    (z : (descendedDifference D Q comm).ker) :
    ∃ (x : D.ker) (w : M ⧸ D.range), fixedClassHom D Q comm x + traceToFixed D Q comm w = z := by
  let projection := QuotientAddGroup.mk' (D.comp Q).range
  obtain ⟨y, hy⟩ := QuotientAddGroup.mk'_surjective (D.comp Q).range (z : M ⧸ (D.comp Q).range)
  have hyD : projection (D y) = 0 :=
    (congrArg (descendedDifference D Q comm) hy).trans z.property
  obtain ⟨v, hv⟩ := (QuotientAddGroup.eq_zero_iff _).1 hyD
  have hfix : D (y - Q v) = 0 := (map_sub D _ _).trans (sub_eq_zero.mpr hv.symm)
  refine ⟨⟨y - Q v, hfix⟩, QuotientAddGroup.mk' D.range v, Subtype.ext ?_⟩
  change projection (y - Q v) + projection (Q v) = (z : M ⧸ (D.comp Q).range)
  exact (map_add projection _ _).symm.trans
    ((congrArg projection (sub_add_cancel y (Q v))).trans hy)

/-- The representative map into fixed classes modulo the quotient trace. -/
def cokernelClassHom (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    D.ker →+ ((descendedDifference D Q comm).ker ⧸ (traceToFixed D Q comm).range) :=
  (QuotientAddGroup.mk' _).comp (fixedClassHom D Q comm)

/-- Every class in the fixed subgroup modulo norms has an ambient fixed representative. -/
theorem cokernelClassHom_surjective (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    Function.Surjective (cokernelClassHom D Q comm) := by
  let projection := QuotientAddGroup.mk' (traceToFixed D Q comm).range
  intro z
  obtain ⟨y, rfl⟩ := QuotientAddGroup.mk'_surjective (traceToFixed D Q comm).range z
  obtain ⟨x, w, h⟩ := fixedClass_adjust D Q comm y
  have hw : projection (traceToFixed D Q comm w) = 0 :=
    (QuotientAddGroup.eq_zero_iff _).2 ⟨w, rfl⟩
  refine ⟨x, ?_⟩
  change projection (fixedClassHom D Q comm x) = projection y
  simpa only [map_add, hw, add_zero] using congrArg projection h

/-- The fixed-class representative map loses exactly the norm of the upper kernel. -/
theorem ker_cokernelClassHom (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    (cokernelClassHom D Q comm).ker = ((D.comp Q).ker.map Q).comap D.ker.subtype := by
  let projection := QuotientAddGroup.mk' (D.comp Q).range
  have range_le : (D.comp Q).range ≤ Q.range := by
    rintro _ ⟨y, rfl⟩
    exact ⟨D y, (DFunLike.congr_fun comm y).symm⟩
  apply AddSubgroup.ext
  intro x
  change (cokernelClassHom D Q comm x = 0) ↔ (x : M) ∈ (D.comp Q).ker.map Q
  constructor
  · intro hx
    have hx' : fixedClassHom D Q comm x ∈ (traceToFixed D Q comm).range :=
      (QuotientAddGroup.eq_zero_iff _).1 hx
    obtain ⟨w, hw⟩ := hx'
    obtain ⟨y, rfl⟩ := QuotientAddGroup.mk'_surjective D.range w
    have heq : projection (Q y) = projection (x : M) := congrArg Subtype.val hw
    have hsub : (x : M) - Q y ∈ (D.comp Q).range :=
      QuotientAddGroup.eq_iff_sub_mem.mp heq.symm
    have hxQ : (x : M) ∈ Q.range := (sub_add_cancel (x : M) (Q y)) ▸
      Q.range.add_mem (range_le hsub) (show Q y ∈ Q.range from ⟨y, rfl⟩)
    exact (ker_inf_range_eq_map_ker_comp D Q).le ⟨x.property, hxQ⟩
  · rintro ⟨y, _, hy⟩
    have hy' : traceToFixed D Q comm (QuotientAddGroup.mk' D.range y) =
        fixedClassHom D Q comm x := Subtype.ext (congrArg projection hy)
    exact (QuotientAddGroup.eq_zero_iff _).2 ⟨QuotientAddGroup.mk' D.range y, hy'⟩

/-- The quotient description of the cokernel of the trace into fixed classes. -/
noncomputable def traceCokernelEquiv (D Q : AddMonoid.End M) (comm : D.comp Q = Q.comp D) :
    D.ker ⧸ ((D.comp Q).ker.map Q).comap D.ker.subtype ≃+
      ((descendedDifference D Q comm).ker ⧸ (traceToFixed D Q comm).range) :=
  QuotientAddGroup.liftEquiv _ (cokernelClassHom_surjective D Q comm)
    (ker_cokernelClassHom D Q comm).symm

end TateQuotient
