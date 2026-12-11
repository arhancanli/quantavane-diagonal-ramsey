# Theorem O against Chen, Fan and Wang, checked in Lean 4 on the whole interval l/k ∈ [0.201, 1]

Added 12 December 2026. Not yet peer reviewed.

## The theorem (`OffdiagM.lean`, `QVOffdiagW.offdiag_record_wide`)

Units as in Theorem O: x = l/k ≤ 1 and Φ(x) = ln R(k, xk)/k.

```lean
theorem offdiag_record_wide : ∀ x : ℚ, 201/1000 ≤ x → x ≤ 1 →
    ∃ r ∈ recs, U r.l.ia ≤ x ∧ x ≤ U r.l.ib ∧
      ∀ P ∈ CFW, ∀ y : ℚ, U P.ia ≤ y → y ≤ U P.ib →
        (x ≤ y → ev r.l x < ev P y) ∧ (y ≤ x → ev r.l x * y < x * ev P y)
```

- `ev P x = P.c * x + P.d` is an affine line, used on the interval [U P.ia, U P.ib] of an increasing list U of 559
  rational knots (U 0 = 1/80, U 39 = 201/1000, U 286 = 109/400, U 558 = 1).
- `CFW` is a list of 816 lines. 815 are the entries of Chen, Fan and Wang's certificate (arXiv:2612.04894v1, the
  certificate file in the arXiv source), each read as a line on its cell: directly for cells with r = l/k ≤ 1, and
  through the colour swap Φ(x) = x·G(1/x) for cells with r ∈ [1, 5]. The last is the constant 1.236948 (their diagonal
  theorem) on [1/80, 1].
- `recs` is a list of 519 lines of ours: 247 from the cells of Theorem O's certificate `../cert/offdiag_cd3_v1.json`
  (used on [201/1000, 109/400]) and 272 from a later certificate of ours (used on [109/400, 1]; see the next section).

In words: for every rational x in [0.201, 1], some line of ours that applies at x lies strictly below every bound on
Φ(x) that can be read off any line of Chen, Fan and Wang at any point y of its cell: for y ≥ x through monotonicity in l
(Φ(x) ≤ Φ(y)), and for y ≤ x through the scaling Φ(x) ≤ (x/y)·Φ(y). This is the most generous reading of their
certificate we know, and it includes their diagonal bound at every x.

- Axioms: `#print axioms offdiag_record_wide` gives `[propext, Classical.choice, Quot.sound]`. No `sorry`, no
  `native_decide`.
- The finite checks are `decide +kernel` over exact rationals in core Lean, without Mathlib (`OffdiagDefs`,
  `OffdiagM_Data`, `OffdiagM_C0`–`C2`, `OffdiagM_Cm`). The step from the finite checks to every rational x and y is
  `QVOffdiag.sound` in `OffdiagSound.lean`, which imports three Mathlib files.
- Red control: `OffdiagM_red.lean` lowers by 1/100 the line of Chen, Fan and Wang that is closest to ours at x = 40/147.
  It must fail to build, and it does.
- Smallest margins, in exact arithmetic: 5.338·10⁻⁴ on [0.201, 0.2725] and 3.88·10⁻⁵ above 0.2725.

## Where this gives a record, and where it does not

- **[0.201, 0.2725]: record.** Here the lines are Theorem O's own. Together with Theorem O (statement in the main
  README, proof in `../PROOF.md`, two checkers), the theorem shows that Theorem O's exponent is strictly below Chen, Fan
  and Wang's at every l/k in [0.201, 0.2725], over the whole interval. Before this check it was known only at the grid
  points j/4800. Theorem O was already below the earlier literature on this range. So on [0.201, 0.2725] Theorem O is,
  as far as we know, the lowest published bound.
- **(0.2725, 1]: no claim here.** Chen, Fan and Wang's bound is lower than Theorem O on this range, by 1.7·10⁻⁵ to
  1.1·10⁻² in the exponent (for example at l/k = 1/2: 0.852888 against 0.857470; at l/k = 1: 1.236948, that is
  3.4451, against 1.247787). The lines used above 0.2725 come from our later certificate, the one behind
  R(k,k) ≤ C·3.44345ᵏ, which is not released in this repository. The theorem shows that those lines are below Chen,
  Fan and Wang's. It does not show that they are valid Ramsey bounds. Until that certificate is released with its
  checks, the published best on (0.2725, 1] is Chen, Fan and Wang's.
- **Below 0.201: not covered.** At l/k = 1/5, Lu and Wang (arXiv:2609.14525) are lower than Theorem O by 1.1·10⁻⁵.
  At and below 1/8, Lu and Wang's bound is lower than every bound of ours (exact comparisons at 1/8, 1/10 and 1/12).

## What is not in Lean

1. That `CFW` and `recs` are exactly the certificate entries. `gen_lean_wideM.py` reads `data/*.json` and
   `../cert/offdiag_cd3_v1.json` and writes `OffdiagM_Data.lean` and the check modules. Re-run it and compare the
   output with the files here. On 12 December 2026 all seven generated files came out byte-identical.
2. That `data/tableA_cfw.json` is Chen, Fan and Wang's certificate. It is our replay of their certificate file with
   their own replay code: for each entry, the stage, the cell index, and the values at the two ends of the cell, on the
   ratio grid `ratios`. We do not redistribute their file. It is in the arXiv source of 2612.04894v1.
3. That any line is a valid upper bound on Φ. For our lines on [0.201, 0.2725] this is Theorem O's proof
   (`../PROOF.md`, two independent checkers, not in Lean). For Chen, Fan and Wang's lines it is their paper. For our
   lines above 0.2725 it is the later certificate, which is not released here.

## Re-run

Python (exact rationals, the same predicates as the Lean checks):

```
python3 -I gen_lean_wideM.py data/tableA_cfw.json data/tableA_m4.json ../cert/offdiag_cd3_v1.json /tmp/regen
for f in /tmp/regen/*.lean; do cmp $f $(basename $f) && echo same $(basename $f); done
```

It prints `RESULT gen_lean_wide N=558 J0=39 JM=286 CF=816 recs19=247 recsM4=272 bad=[] mono=True pieces=True
minmargin19=5.338e-04 minmarginM4=3.878e-05`.

Lean: `zsh build.sh` uses Lean v4.35.0 and Mathlib v4.35.0 through lake. `OffdiagM_C1` and `OffdiagM_Cm` each need
about 5 GB of memory. Every module should give rc=0, `OffdiagM` should list only the three standard axioms, and
`OffdiagM_red` should fail. Our recorded run of these exact files (hashes in `SHA256SUMS`) is in `RESULTS.txt`.
`build.sh` packages the commands of that run, but it has not yet been run from this folder.

Licence: data CC BY 4.0 (`LICENSE`), code MIT (`LICENSE-CODE`), as for the rest of this repository.
