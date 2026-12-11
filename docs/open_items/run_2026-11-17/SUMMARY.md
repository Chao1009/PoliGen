<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Run 2026-11-17 — summary (one page)

Supervisor, 2026-12-07, on `claude/run-2026-10-26` from `f104682` (the end of
run 2026-11-10) to `bfedb61` plus this file's own commit, the last of the run.
The author's answer to the three items run 2026-11-10 left, verbatim: "1. go
with your recommendation, is it physics-based? 2. OK. 3. sounds good. Any
gaps need to be closed? If so, continue working on them". So **K1 is the
author's decision** (the digitized deuteron b₁ tables read as the ratio b₁/F₁
at a reference scale); **its details (a)–(g), K2–K4 and every dated note and
ruling (2026-11-19, 2026-11-23, 2026-12-07) are the SUPERVISOR's
readings and choices**, recorded with their reasons in `DECISIONS.md` and
never to be quoted as the author's words. Commits: A `a1f2b4d` · P1
`b2ade77` (board `0102085`) · P2 `714dd06` · P3 `45fee62` · V/F `bfedb61` · S this
file's commit. Phase records `phase_P*.md`, `phase_V_verification.md`; the
board `STATUS.md`.

**"Is it physics-based?"** — answered under K1 in `DECISIONS.md`: yes in
what it removes (a b₁ that stands still while F₁ evolves leaves the
positivity domain for that reason alone); an approximation in what it puts
in its place; not a derivation, and the tree says so wherever the knob is
read. *Corrected after verification (the supervisor's note of 2026-12-07):*
the answer called the approximation "the literature's own"; it is modelled
on the literature and carried further than either source. Kumano's fit is a
weight function at one scale with its own antiquark constant; Cosyn, Dong,
Kumano and Sargsian fold F₁ᴺ at the running Q² and have no weight function.
And "A_zz does not depend on Q²" holds for the ratio b₁/F₁ only (item 1 at
the end).

## What moved, and what it measured

| decision | what moved | measured consequence |
|---|---|---|
| K1 (P1), the author's; details the supervisor's | on the run surface b₁(x, Q²) = b₁_table(x) · F₁(x, Q²)/F₁(x, 2.5 GeV²) with the kernel's own F₁, b₂ in step, before the deuteron's confinement; one knob `--b1-ref-q2` (default 2.5, 0 = the frozen table); class level and factories keep 0 | b₁/F₁ independent of Q² at fixed x to 2.2e−16; the deuteron's confinement share 3.87e−7 → 1.66e−9 (config 1; 59 → 24 cells, x = 0.955 only); ⁶Li cells outside the spin-1 domain 3 → 0 (K2); window tensor asymmetry ×0.984 / ×1.005 / ×1.035 (configs 0 / 1 / 2) while single cells move by ×0.078–2.37; HERMES χ²(b₁) 5.26 → 6.24, FAIL → FAIL; `--b1-ref-q2 0` byte-identical to the run's base on 48 runs |
| K1 (d) note, K4 notes (P2), the supervisor's | the Python helper `shipped_inclusive_kernel` follows the run surface on spin-1 ions; one new report row, `t5_b1_spin1_domain`, for what K1 asserts (its rule declared before it was built; part (ii) after P1's values were seen, as its label says); stale rank-2 numbers in the documents re-taken with dated clauses | the row PASSES: identity at 2.2e−16 against 1e−12, 0 of 16,997 default-window cells of d and ⁶Li outside the domain; two report rows moved with their statuses kept; the report 15 / 8 / 0 → **16 pass / 8 fail / 0 blocked** |
| K1 (c) notes of 2026-11-19 and 2026-11-23 (P3), the supervisor's | the opt-in `li6-convolution` backend reads its embedded deuteron's digitized column as b₁ᵈ/F₁ᵈ at 2.5 GeV² under the integral, zero on z ≥ 1 (`Li6ConvolutionOptions::deuteron_b1_reference_q2`, default 0; the run surface hands `--b1-ref-q2` to it) | C++ = an independent Python fold to 2.2e−16; top cell b₁/F₁ 42.85 → 3.60; window tensor asymmetry ×0.87–0.93 at band 1; the band's ×2 row on `--b1-unpol ct18nlo` builds at `--x-max` 0.95 (was refused); at Q² = 2.5 GeV² the strip of the column above z = 1 is dropped: −5.1e−3 of b₁ at x = 0.871, −5.4e−2 at 0.955, below 2e−6 for x ≤ 0.7 (no default cell is there: every default cell at x ≥ 0.8 has Q² ≥ 52.4 GeV²); `--b1-ref-q2 0` byte-identical to the pre-phase build; a run of this model builds ×1.80 slower (38.6 → 69.5 s, once per run) |

⁷Li, the coherent channel and the tagged channels without `--inclusive-b1`:
byte-identical in arrays and HepMC3 through the whole run (the A/B list of
76 runs); one knob-row sentence moved on 17 of them in P3 (it lists where
the knob is read) and on all 69 npz runs in F (item 1 below). No verdict rule, tolerance or reference number moved; the
HERMES row's headline was re-pointed to the run-surface kernel by
convention 8 (P1), its rule untouched.

Gates at the end: C++ 443 cases / 17,247,342 assertions; pytest 1597 passed /
162 skipped; benchmark report 16 pass / 8 fail / 0 blocked (`--compare`
against P3: 0 changes; `--check` OK); bench subset 382 / 1; LHAPDF-off build
0 warnings, 424 cases; citations 1243 strict and 1432 in records, 0 broken;
209 ranges, 0 refused; `docs/HEPMC3_CONVENTION.md` unchanged. The benchmark
report gained one row and one figure in P2 (`t5_b1_spin1_domain`); no other
phase had a new plot to add.

## Verification (V) and fixes (F)
Two read-only Opus lenses over `f104682..45fee62` (physics and honesty; code
and regression) filed 8 + 4 findings; one skeptic per lens, told to refute
them, left all 12 standing (two in part) and added 8. **None is a wrong
number or a wrong default run.** All are statements false or overstated — in
the documents, the help, three runtime texts, two phase records and the
supervisor's own notes — and phase F (`bfedb61`) corrected each as the
supervisor disposed (`phase_V_verification.md` has the table; `DECISIONS.md`,
the notes of 2026-12-07, the corrections to the supervisor's own text):
* **"A_zz does not depend on Q² at fixed x" holds for b₁/F₁, not for the
  generated asymmetry** (item 1 below). The documents, the help and every
  run's knob table now say both halves.
* **The answer to "is it physics-based?" overstated its sources** (above).
* **Two explanations in the records were wrong, their numbers right**: why
  the HERMES bins below the grid floor have a factor below 1 (CT18NLO's F₂
  between the floor and 2.5 GeV², not R), and why the ruling's "below 1e−6"
  became "below 2e−6" (a four-decimal print misread, not a quadrature).
* **A check claimed wider than it was run.** P3 said the sampler refuses
  `li6-convolution` above `--x-max` 0.95 "at bands 1 and 2"; it had run the
  shipped grids only. On `--unpol-sf toy` the sampler now builds there, and
  the CLI still refuses with a reason that was false for those runs. The
  message now says where the reason holds; the refusal is unchanged (item 3).
* Stale wording: the toy pair's "bit for bit" (true only at `--b1-ref-q2 0`,
  seven places); a refusal message naming two cures for one model; the build
  time; the example program; one docstring.
* **Not applied, the reason recorded:** the two spellings of the zero rule
  differ on a NaN F₁ (unreachable on the shipped backends); the zero on
  z ≥ 1 under a fixed trapezoid costs up to 2.4e−4 of one term at x = 0.955
  (the grid is the ruling's); `validate()` alone accepts a reference scale
  outside a grid not yet attached (the pipeline refuses it; D7's rule).

F moved no behaviour, default, pin or reference number: all 3192 arrays of
the 69 npz files and all 75 HepMC3 files of the A/B list equal P3's (checked
by the worker and again by the supervisor); only the knob row's reason moved.

## What went differently from the plan
The run spanned three weeks (2026-11-17 to 2026-12-07). A restart of the
machine on 2026-11-19 wiped the session scratch and killed the P2 worker in
its last gates; the supervisor rebuilt the tools and ran the remaining gates
(the P2 record says who ran what). The supervisor's note of 2026-11-19 on
the convolution contradicted itself; P2 stopped on it as briefed, and the
ruling of 2026-11-23 — made after both readings were measured, and saying
so — moved the work to its own phase, P3. The usage limit stopped the P3
worker twice and both V lenses once; each was resumed with its context. A
background run was stopped by the machine for low memory on 2026-11-23 and
not restarted; the P3 worker took that matrix instead. One bench timing case
failed under load in P3's pass and passed alone; nothing was loosened.

## For the author — exposed by the run, not decided
1. **The generated A_zz still moves with Q² through R.** K1 made b₁/F₁
   independent of Q² (to 2.2e−16), but the kernel's b₂ = 2x·b₁ stands
   against F₂ = 2xF₁(1 + R), so a run's tensor asymmetry is
   −(2/3)(b₁/F₁)/(1 + R) at small y: ×1.15 between Q² = 10 and 1897 GeV² at
   every x with the default (toy) R, against ×2.68 on the frozen table at
   x = 0.7. *Recommendation:* let b₂ follow F₂ (b₂ = 2x(1 + R)·b₁) — it
   finishes what K1 was chosen for, treats both halves of the ratio alike,
   and is the relation the HERMES comparison already forms A_zz with — as
   its own decision: it raises every rank-2 rate by up to 1 + R (15 % at
   Q² = 10 GeV²).
2. **The leading-order evaluation of the NLO sets** (K4 item 1, unchanged)
   is still the largest gap the report shows: CT18NLO read with
   leading-order formulas sits 8.6 % above the NMC F₂ᵈ and the Bjorken
   integral of the shipped pair is 12 % high. *Recommended as the first
   item of the next run;* it replaces D7's shipped evaluations, so it is
   the author's.
3. **The supervisor's rulings of this run, each reversible.** (i) K1 inside
   `li6-convolution` drops the column's strength above z = 1 on the run
   surface (−0.5 % of b₁ at x = 0.871, −5.4 % at 0.955 at 2.5 GeV²; no
   default cell is there); `--b1-ref-q2 0` restores it; the remedy that
   keeps both is a deuteron F₁ with Fermi motion inside the convolution, a
   new model input. It costs ×1.80 in that model's build time (a
   cross-cell cache would remove about half of it; not built). (ii) The CLI
   refuses `cdks` and `li6-convolution` above `--x-max` 0.95 on the model
   alone, also where the sampler would now build (`--unpol-sf toy`; any
   model at band 0): should it give way to the sampler's own computed
   refusal? *Recommendation:* yes, in a later run — the sampler's check is
   the exact one. (iii) The Python helper follows the run surface; the new
   report row; Q₀² = 2.5 GeV² (between the grid floor and 4.69 GeV² the
   choice is ±10 % on the window asymmetry, −26 % / +50 % on b₁/F₁ at
   x = 0.955).
4. **Smaller, each recorded:** a HepMC3 file does not say which reading
   made it (the key is in the npz `meta`; amending the convention document
   is the author's); on the deuteron's top row (x = 0.955) the Miller table
   is above the positivity bound at 2.5 GeV² itself, so the confinement
   still binds on 15 / 24 / 24 cells and K1 changes nothing there; the
   convolution's top row stays outside the spin-1 domain (b₁/F₁ 3.6 on
   CT18NLO), and its b₁/F₁ is not Q²-independent; the HERMES row still
   FAILS under its rule (χ²(b₁) 6.24 / 6, three of six bins within;
   recorded, not tuned); the example program keeps the frozen table;
   `price_defaults.png` was not re-drawn; Miller's factor-2 normalisation
   and b₁(⁶Li) beyond α–d stand as K4 left them.
