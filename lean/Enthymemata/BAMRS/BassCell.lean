import Enthymemata.BassIntegrals
import Enthymemata.BAMRS.SurfaceCarrier

/-!
# BASS's expansion is a cell expansion (S89)

Statement S89 of `issues/lean/barcode-stability-and-spline-bridge-statements-brief.md`:
`BASS.tensorExpansion` is `BAMRS.cellExpansion` with the Legendre factors on every axis
(`tensorExpansion_eq_cellExpansion`), so a BASS draw is the `BoxSurface` with no breaks and one
cell (`bassSurface`). `BassIntegrals.lean` is imported as it stands.
-/

namespace BAMRS

variable {d : ℕ}

/-- **S89.** BASS's tensor expansion is the cell expansion over the Legendre factors. -/
theorem tensorExpansion_eq_cellExpansion (S : Finset (Fin d → ℕ)) (a : (Fin d → ℕ) → ℝ)
    (x : Fin d → ℝ) :
    BASS.tensorExpansion S a x = cellExpansion (fun _ => BASS.legendreReal) S a x := rfl

/-- A BASS draw as a surface of the carrier: no breaks, one cell, the Legendre factors. -/
noncomputable def bassSurface (S : Finset (Fin d → ℕ)) (a : (Fin d → ℕ) → ℝ) :
    BoxSurface d ℕ where
  breaks _ := ∅
  factor _ := BASS.legendreReal
  cell _ := (S, a)
  cell_eq _ _ _ := rfl

theorem bassSurface_eval (S : Finset (Fin d → ℕ)) (a : (Fin d → ℕ) → ℝ) (x : Fin d → ℝ) :
    (bassSurface S a).eval x = BASS.tensorExpansion S a x := rfl

end BAMRS
