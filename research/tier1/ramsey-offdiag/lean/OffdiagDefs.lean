/- Off-diagonal record vs CFW: definitions only, CORE LEAN (no Mathlib; Rat is in Lean core). 12 Dec 2026, split out of
   OffdiagCore.lean (same definitions, `ℚ`/`ℕ` written as `Rat`/`Nat`). Data and kernel checks import only this file;
   the soundness theorem (OffdiagSound.lean) is the only Mathlib-using part. -/
namespace QVOffdiag

/-- Affine piece `x ↦ c * x + d` on `[U ia, U ib]` (indices into a knot list `U`). -/
structure Pc where
  ia : Nat
  ib : Nat
  c : Rat
  d : Rat

def ev (P : Pc) (x : Rat) : Rat := P.c * x + P.d

/-- Our line `l` used on the subinterval `[U j, U (j+1)]`. -/
structure Rec where
  j : Nat
  l : Pc

def chkMono (U S T : Nat → Rat) (N : Nat) : Bool :=
  decide (0 < U 0) && (List.range N).all (fun j => decide (U j < U (j+1) ∧ S j ≤ S (j+1) ∧ T (j+1) ≤ T j))

def chkPiece (U S T : Nat → Rat) (N : Nat) (P : Pc) : Bool :=
  decide (P.ia < P.ib ∧ P.ib ≤ N) &&
    (List.range' P.ia (P.ib + 1 - P.ia)).all (fun i => decide (S i ≤ ev P (U i) ∧ T i * U i ≤ ev P (U i)))

def chkRec (U S T : Nat → Rat) (N : Nat) (CF : List Pc) (r : Rec) : Bool :=
  decide (r.l.ia ≤ r.j ∧ r.j < r.l.ib ∧ r.l.ib ≤ N ∧
      ev r.l (U r.j) < S (r.j+1) ∧ ev r.l (U (r.j+1)) < S (r.j+1) ∧
      ev r.l (U r.j) < U r.j * T r.j ∧ ev r.l (U (r.j+1)) < U (r.j+1) * T r.j) &&
    CF.all (fun P => decide (P.ia ≤ r.j ∧ r.j < P.ib →
      ev r.l (U r.j) < ev P (U r.j) ∧ ev r.l (U (r.j+1)) < ev P (U (r.j+1)) ∧
      ev r.l (U r.j) < ev P (U (r.j+1)) ∧ U r.j * ev r.l (U (r.j+1)) < U (r.j+1) * ev P (U r.j)))

def chkCov (N J0 : Nat) (R : List Rec) : Bool :=
  (List.range' J0 (N - J0)).all (fun j => R.any (fun r => r.j == j))

end QVOffdiag
