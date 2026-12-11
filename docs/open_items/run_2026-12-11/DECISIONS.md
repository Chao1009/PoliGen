<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Decisions of 2026-12-11

Taken on the three decisions run 2026-11-17 left for the author
(`../run_2026-11-17/SUMMARY.md` "For the author", items 1, 2 and 3 (ii); the
same list on `../run_2026-11-17/STATUS.md`). On 2026-12-11 the author asked
"commit and push, any open items?"; the supervisor listed the three with one
recommendation each and the order it would take them in ("item 2, then
item 1, then item 3"). The author's answer, in full:

> go with your recommendations

So: **L1, L2 and L3 are the author's decisions** — each recommendation taken
as it stood. **Every detail under them, and L4, are the SUPERVISOR's
readings and choices** under those words — to be labelled so wherever they
are quoted, never as the author's words. The numbering follows the order of
work: L1 is the summary's item 2, L2 its item 1, L3 its item 3 (ii). Each
entry gives the choice (bold), why, what changes in the tree and what does
not. The phases that implement them, their records and gate tallies are on
the board, `STATUS.md`.

Ground rules carried over from the previous runs: a default moves only under
an entry below; every number that depends on a moved default is re-taken with
a dated comment naming the entry (`L<n> (2026-12-11)`), or the test passes
the old value explicitly where its purpose is to pin the old physics;
tolerances and model choices are declared before verdicts (where one is
chosen after the values were seen, the record says so); a benchmark that
disagrees is recorded, never tuned; `validation/reference/*.json` are not
touched; `docs/HEPMC3_CONVENTION.md` is not edited; the hashed design blocks
of `t4_djangoh_rad_noRad.py` and `t2_boeglin_nk.py` and the first 160 lines
of `t2_hermes_b1_table2.py` are never edited; the four author decisions of
2026-10-27 (D4–D7), the seventeen entries of 2026-11-03 (A1–A17), the nine
of 2026-11-10 (J1–J9) and the four of 2026-11-17 (K1–K4), with their dated
notes, are not re-opened — L1 and L2 change what D7 and K1 (f) left as it
was, by the author's words above, and say so; the sibling repository
`PolarizedLithiumSim` is read-only; nothing is published or sent.

**L1 — the shipped NLO sets are evaluated at their own order: CT18NLO and
NNPDFpol1.1 with the next-to-leading-order coefficient functions, in place
of D7's leading-order parton formulas.** *The author's decision, on the
recommendation of `../run_2026-11-17/SUMMARY.md` item 2, which read: "The
leading-order evaluation of the NLO sets (K4 item 1, unchanged) is still
the largest gap the report shows: CT18NLO read with leading-order formulas
sits 8.6 % above the NMC F₂ᵈ and the Bjorken integral of the shipped pair
is 12 % high. Recommended as the first item of the next run; it replaces
D7's shipped evaluations, so it is the author's." Why: D7 named the two
sets and filed their leading-order evaluation as the development item; an
NLO fit is a fit of the product (coefficient function ⊗ density) to data,
so the densities alone are not the structure function the fit describes.
The leading-order set of the tree (`--unpol-sf mstw`, MSTW2008 LO, at
leading order) is at 416.5 / 155 on the same NMC points where CT18NLO at
leading order is at 3401.8 / 146.*

*What the recommendation left open is HOW the gap is closed. The
SUPERVISOR's choice: by the coefficient functions, on the sets D7 named —
not by leading-order sets, which would replace D7's sets (NNPDFpol1.1 has
no leading-order member). The details, all the supervisor's, declared here
before any number is taken on the new evaluation:*

- **(a) Order and scheme.** O(α_s), MS-bar, μ_F = μ_R = Q: the massless
  quark and gluon coefficient functions of F₂ and of g₁, each formula
  taken from a primary source read for the phase and checked against a
  second (the record cites both, with the equation numbers). α_s(Q²) is
  each set's own, from its LHAPDF α_s object — no α_s is typed.
- **(b) Flavours: the sums D7 ported, unchanged.** F₂ over d u s c b as the
  set carries them, g₁ over d u s. The gluon term carries Σ e_q² over the
  flavours of that sum that are active at Q² by the set's own thresholds,
  read from the set (zero-mass variable flavour number): on NNPDFpol1.1,
  d u s at every Q². To be confirmed in each set's `.info` and paper; if a
  set's own fit counts the flavours of its gluon term differently, the
  phase records the size of the difference and the supervisor rules. The
  neutron is the isospin swap of the quark terms; the gluon term is the
  same for both.
- **(c) What does not change.** R stays `r_sigma_lt` (F_L is not taken
  from QCD: `--r-source` and the R row are not part of L1); no target-mass
  and no higher-twist term; the free-nucleon combination; D7's freeze at
  the grid edges — below a set's floor the function is its value AT the
  floor, as today, so α_s is never read below the floor; A3's clip
  |g₁| ≤ F₁; K1's ratio (it divides the same F₁ at two scales); the J1
  note's confinement. `--unpol-sf mstw` is a leading-order set and stays
  at leading order, its own; `toy` is not a parton set. The EPPS21 hook of
  the validation harnesses is not touched.
- **(d) On the run surface only, one knob.** The order is an option of
  `LhapdfSF` / `LhapdfG1`, and at class level and in the constructors it
  defaults to leading order — D7's numbers bit for bit, so the port gates
  and the reference tables do not move, as D6, D7, the J1 note and K1 (d)
  did. The run surface (`PipelineConfig`, `lipolgen.make_config`, the CLI)
  defaults to NLO, with one knob for the pair, `--sf-order nlo|lo`: `lo` is
  D7's evaluation, byte for byte, and stays selectable. Read where at
  least one slot of the run (`--unpol-sf`, `--pol-sf`, `--b1-unpol`) names
  an NLO grid; elsewhere labelled not-read and any value but the default
  refused, under A17's rules. In `meta`, the banner and the knob table.
- **(e) Numerics, declared now.** (i) The C++ convolution against an
  independent Python one (scipy quadrature on the LHAPDF Python binding,
  written from the formulas separately): |difference| ≤ 1e−6 of the value
  plus 1e−9. (ii) If the run-time value is tabulated or interpolated for
  speed, against the direct convolution: ≤ 1e−4 of F₂ on F₂ and ≤ 1e−4 of
  F₂/(2x) on g₁, on at least 10⁴ points covering every default window and
  the frozen region below the floors. (iii) Cost: the throughput of J9's
  recipe on the three examples not below 0.8 of the leading-order build's,
  measured back to back; a `Pipeline`'s construction not more than 5 s
  longer per process. (iv) F₂ > 0 on every cell of every default window.
  If any of (ii)–(iv) cannot be met the phase stops and reports its
  measurements; nothing is loosened.
- **(f) The formulas are verified before any benchmark is looked at.** By
  their moments: the first moment of the F₂ quark coefficient vanishes
  (the Adler sum rule has no correction); the first moment of the g₁ quark
  coefficient gives the Bjorken factor 1 − α_s/π and that of the g₁ gluon
  coefficient vanishes in MS-bar (the supervisor's statement of textbook
  results, to be confirmed in the sources); the second moments against
  the sources' closed forms. And by (e) (i). A public code's numbers
  (APFEL, QCDNUM, yadism), if one can be run in the session scratch
  without touching the dependency prefix, are a third check, optional.
- **(g) The report.** By the report's convention (A5: the shipped model is
  the headline) the rows whose headline is the shipped evaluation —
  `t1_nmc_f2d`, `t1_hermes_f2d`, `t1_nmc_f2d_over_f2p`, `t1_g1d_world`, the
  Bjorken part of `t5_sum_rules` — carry the NLO evaluation as headline and
  D7's as a sub-row. Rules, tolerances, data and cuts are not touched;
  whatever the verdicts become is recorded. One new figure: the ratio
  NLO / leading order of F₂ and of g₁ over the default windows.

*What it is not.* Not CT18's own scheme: the fit used S-ACOT-χ, whose mass
terms the massless coefficient functions do not have, so near the charm
and bottom thresholds the evaluation is not the fit's (and F₂ steps at a
threshold by the new flavour's gluon term — measured in the phase). Not
NNLO, not resummed: at x → 1 the O(α_s) logarithms are large and the phase
records the ratio there. What changes: every structure function of the
default run, so every rate, asymmetry and pinned default number of the run
surface — re-taken with dated comments; the documents' numbers; the four
report rows. What does not: (c); the class level; every run at
`--sf-order lo`; `toy` and `mstw` runs.

**L2 — where the kernel is given no b₂ it takes b₂ = b₁ F₂/F₁, in place of
the tensor Callan–Gross b₂ = 2x b₁, so that the generated tensor asymmetry
is −(2/3) b₁/F₁ at every y and Q².** *The author's decision, on the
recommendation of `../run_2026-11-17/SUMMARY.md` item 1, which read: "let
b₂ follow F₂ (b₂ = 2x(1 + R)·b₁) — it finishes what K1 was chosen for,
treats both halves of the ratio alike, and is the relation the HERMES
comparison already forms A_zz with — as its own decision: it raises every
rank-2 rate by up to 1 + R (15 % at Q² = 10 GeV²)." Why: the kernel's F₁ is
F₂/(2x(1 + R)), so with b₂ = 2x b₁ the rank-2 term stands against a
different F₂/F₁ than the unpolarised one and the generated asymmetry is
−(2/3)(b₁/F₁)/(1 + R) at small y — it moved ×1.15 between Q² = 10 and
1897 GeV² after K1 (`../run_2026-11-17/DECISIONS.md`, the K1 notes of
2026-12-07, item 1). With b₂/b₁ = F₂/F₁ the rank-2 term is the unpolarised
bracket times (2/3) a_m b₁/F₁, exactly. It is the assumption HERMES made to
extract b₁ from A_zz (b₁ = −(3/2) A_zz F₁): the same R for the tensor
structure functions as for the unpolarised ones. An assumption, not a
measurement: nothing is known about a tensor R.* The details, the
supervisor's, declared before any number is taken:

- **(a)** b₂ = b₁ × F₂/F₁ with the kernel's own per-nucleon F₂ and F₁ at
  the same (x, Q²), from the b₁ the kernel uses — after K1's factor and
  after the J1 note's confinement, so b₂ stays in step (K1 (f)). Zero
  where F₁ ≤ 0.
- **(b)** Only where no b₂ function is supplied; a kernel given its own b₂
  keeps it. The run surface supplies none today (to be confirmed).
- **(c)** On the run surface only: a kernel option, off at class level and
  in the factories — the tensor Callan–Gross point, the port gates and the
  reference tables bit for bit, as K1 (d).
- **(d)** One knob, `--b2-relation f2|callan-gross` (default `f2`;
  `callan-gross` is the reading shipped until now, byte for byte), read
  where the rank-2 sector is: the inclusive ⁶Li and deuteron kernels and
  the opt-in `--inclusive-b1` slot. ⁷Li's rank-2 sector is empty on the
  run surface, so there it is not read. A17's rules.
- **(e)** The J1 note's confinement bound and the report row
  `t5_b1_spin1_domain` are written in b₁/F₁ and are not changed; whether
  the bound is still the positivity domain of the density under (a) is
  checked in the phase (it should be exactly so, since the density
  factorises), and if the code's bound was tied to b₂ = 2x b₁ the phase
  stops and reports.

*What changes: every rank-2 number of the run surface, by up to the factor
1 + R; the sentences run 2026-11-17's phase F wrote on this ("the generated
tensor asymmetry still moves with Q² through R") get a dated clause; the
band's ×2 rows and every positivity refusal that depends on the rank-2 term
are re-measured. What does not: the class level; runs at `--b2-relation
callan-gross`; ⁷Li; the vector sector; b₁ itself.*

**L3 — the CLI's pre-flight refusal of `--b1-model cdks` and
`li6-convolution` above `--x-max` 0.95 gives way to the sampler's own
computed refusal.** *The author's decision, on the recommendation of
`../run_2026-11-17/SUMMARY.md` item 3 (ii), which read: "The CLI refuses
`cdks` and `li6-convolution` above `--x-max` 0.95 on the model alone, also
where the sampler would now build (`--unpol-sf toy`; any model at band 0):
should it give way to the sampler's own computed refusal? Recommendation:
yes, in a later run — the sampler's check is the exact one." Why: the
pre-flight refuses on the model and the window alone and gives a reason
that is false where the sampler builds; the sampler computes the density,
names the cell and the cure.* The details, the supervisor's:

- **(a)** The pre-flight no longer refuses. A run the sampler refuses
  still exits 1 as a configuration error with the sampler's message, not a
  traceback; a run the sampler builds runs.
- **(b)** The price, said in the help: the refusal comes after the
  sampler's build (seconds; about a minute on `li6-convolution`) instead
  of at once.
- **(c)** The tests that pin the pre-flight's text are re-pointed to the
  behaviour decided here, with dated comments; none is loosened. The
  numbers the help and the sampler's message quote (the top cell's b₁/F₁,
  the `--x-max` each band row needs) are re-measured after L1 and L2,
  which move them — the reason L3 is taken last.

**L4 — what else the run touches: what L1–L3 make stale, and nothing
more.** *The supervisor's reading. The smaller items of
`../run_2026-11-17/SUMMARY.md` item 4 stay as recorded (the HepMC3
provenance gap, which now also covers the two new knobs; the deuteron's and
the convolution's top rows; the HERMES b₁ row, whose A_zz and R follow the
run surface by its own rule; the example program; `price_defaults.png`;
Miller's normalisation; b₁(⁶Li) beyond α–d), and so do the reversible
rulings of its item 3 (i) and (iii). The documents' numbers that L1 and L2
move are re-taken with dated clauses on their lines.*

## Dated notes

**L1 (e) note (2026-12-11) — the independent convolution reads the same
grid values.** *The supervisor's, written before phase P1 starts and before
any number is taken. (e) (i) names "the LHAPDF Python binding"; it is not
installed in the dependency prefix (checked 2026-12-11), and the `parton`
package that is installed interpolates the grids with its own scheme, so a
convolution on it could not agree to 1e−6 for a reason that has nothing to
do with the formulas. The Python convolution therefore reads the per-flavour
x f(x, Q²) and α_s(Q²) of the C++ grid object, exposed to Python for the
purpose, and is independent in what is being checked — the coefficient
functions, the plus prescriptions, the flavour sums and the quadrature,
written separately from the C++. The tolerance of (e) (i) is unchanged.*
