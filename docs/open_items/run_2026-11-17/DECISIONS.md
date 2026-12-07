<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Decisions of 2026-11-17

Taken on the three items run 2026-11-10 left for the author
(`../run_2026-11-10/SUMMARY.md` "For the author"; the same list on
`../run_2026-11-10/STATUS.md`). The author's words, in full:

> 1. go with your recommendation, is it physics-based? 2. OK. 3. sounds
> good. Any gaps need to be closed? If so, continue working on them

So: **K1 is the author's decision** — on item 1 the author took the
recommendation as it stood in the summary, and asked a question that is
answered under K1. **Every detail under K1, and K2–K4, are the SUPERVISOR's
readings and choices** under those words — to be labelled so wherever they
are quoted, never as the author's words. The numbering follows the summary's
list (K1 is its item 1, …); K4 is the author's closing question. Each entry
gives the choice (bold), why, what changes in the tree and what does not.
The phases that implement them, their records and gate tallies are on the
board, `STATUS.md`.

Ground rules carried over from the previous runs: a default moves only under
an entry below; every number that depends on a moved default is re-taken with
a dated comment naming the entry (`K<n> (2026-11-17)`), or the test passes
the old value explicitly where its purpose is to pin the old physics;
tolerances and model choices are declared before verdicts (where one is
chosen after the values were seen, the record says so); a benchmark that
disagrees is recorded, never tuned; `validation/reference/*.json` are not
touched; `docs/HEPMC3_CONVENTION.md` is not edited; the hashed design blocks
of `t4_djangoh_rad_noRad.py` and `t2_boeglin_nk.py` and the first 160 lines
of `t2_hermes_b1_table2.py` are never edited; the four author decisions of
2026-10-27 (D4–D7), the seventeen entries of 2026-11-03 (A1–A17) and the
nine of 2026-11-10 (J1–J9, with their dated notes) are not re-opened; the
sibling repository `PolarizedLithiumSim` is read-only; nothing is published
or sent.

**K1 — the digitized deuteron b₁ tables are read as the ratio b₁/F₁ at a
reference scale: b₁(x, Q²) = b₁ᵗᵃᵇˡᵉ(x) × F₁(x, Q²) / F₁(x, Q₀²) with
Q₀² = 2.5 GeV², so that A_zz ∝ b₁/F₁ does not depend on Q² at fixed x.**
*The author's decision, on the recommendation of
`../run_2026-11-10/SUMMARY.md` item 1, which read: "read the toy as the
ratio b₁/F₁ at a reference scale (a scale-independent A_zz) — as its own
decision: it moves every rank-2 number of ⁶Li at every Q²." Why: `MillerB1`
is a Q²-independent table used against an evolving F₁, so b₁/F₁ grows with
Q² at fixed x (0.54 → 6.99 at x = 0.955 from Q² = 2.5 to 1897 GeV² on the
deuteron, against the pure-state bound 3) — the cause of every high-x rank-2
violation run 2026-11-10 met.*

*The author's question, "is it physics-based?" — the supervisor's answer.
Yes in what it removes; an approximation, the literature's own, in what it
puts in its place.*

1. *What it removes is unphysical.* At leading order b₁ is a charge-weighted
   combination of the same quark densities F₁ averages — the densities of
   the target in its helicity states, the ones the J1 note's positivity
   domain is written in. Their Q² evolution does not depend on the state of
   the target, and it keeps each of them non-negative. A b₁ that stands
   still while F₁ falls by a factor 13 therefore leaves the domain for no
   reason but the table's missing scale (the supervisor's statement of the
   textbook argument, not re-read in a source for this entry).
2. *What it puts in its place is what both published deuteron descriptions
   do.* In the standard convolution (Cosyn, Dong, Kumano, Sargsian, PRD 95,
   074036, Eq. (16), as read in
   `../run_2026-09-03/phase_A_miller_normalisation.md`) b₁(x, Q²) =
   ∫ dy/y δ_T f(y) F₁ᴺ(x/y, Q²): all of the Q² dependence enters through F₁.
   Kumano's parametrisation of the HERMES data (PRD 82, 017501; the text of
   arXiv:1005.4524 read for this entry) writes the tensor-polarised
   distributions as one weight function times the unpolarised ones,
   δ_T q(x) = δ_T w(x) q(x), "ignoring the scaling violation", with "Q² =
   2.5 GeV², which is about the average Q² of the HERMES measurements".
   CDKS show their curve "at Q² = 2.5 GeV² for comparison with the HERMES
   data". K1 is that weight-function form applied to the structure
   functions themselves.
3. *It is the assumption polarised DIS makes for A₁* (g₁ = A₁ F₁ with A₁
   taken independent of Q²), here for A_zz.

*What it is not: a derivation.* b₁/F₁ is exactly scale-independent only if
b₁ and F₁ evolve alike in shape, which QCD does not promise (b₁ changes
sign, and a tensor-polarised gluon mixes in). The exact treatment is the
evolution of tensor-polarised parton densities, which needs a parton
decomposition neither digitized curve provides: Miller's (PRC 89, 045203;
the text of arXiv:1311.4561 read for this entry) is a pion-exchange term
computed with pion distributions "at Q² = 1.17 GeV²" plus a hidden-colour
term whose strength is chosen to reproduce the HERMES point at x = 0.452
(⟨Q²⟩ = 4.69 GeV²) — the curve has no single scale of its own. The
reference scale is therefore a choice, and its price is measured (below).

*The details the recommendation left open — the SUPERVISOR's choices, all
declared here before any number was taken on the new reading:*

- **(a) Q₀² = 2.5 GeV².** The scale at which both descriptions above meet
  the HERMES data; inside the shipped CT18NLO grid (floor 1.677 GeV²);
  between Miller's 1.17 and 4.69. One named constant.
- **(b) The F₁ is the kernel's own, per nucleon, at both scales** — the
  number the kernel divides by in A_zz is the number it multiplied by. At
  Q² = Q₀² every rank-2 number is exactly what it is today.
- **(c) Scope: every place a digitized deuteron table is the rank-2 input**
  — `MillerB1` (the default) and `CdksB1` (`--b1-model cdks`; its table is
  the Q² = 2.5 GeV² curve by name) on the inclusive ⁶Li and deuteron
  kernels the run surface builds, and the opt-in `--inclusive-b1` slot of
  tagged ⁶Li α. Not `li6-convolution`, which convolves F₁ᴺ at the running
  scale already (to be confirmed in the code; if it is not so, recorded, not
  changed here).
- **(d) On the run surface only.** A kernel built at class level and the
  factories keep the frozen table unless asked, as D6, D7 and the J1 note
  did — so the polligen port gates and `b1_default_li6.json` are untouched
  bit for bit.
- **(e) One knob, `--b1-ref-q2`** (default 2.5; `0` selects the frozen
  table, the pre-K1 reading, which stays constructible and selectable),
  labelled in `meta`, the banner and the knob table under A17's rules; no
  accepted value is silently read as another.
- **(f) b₂ follows b₁** by the same factor. The J1 note's confinement of
  the deuteron stays and acts on the final b₁.
- **(g) Where F₁(x, Q₀²) ≤ 0 the scaled b₁ is zero** (the only point of the
  domain there); whether a run ever reaches it is measured.

*What changes:* every rank-2 number of the default inclusive ⁶Li and
deuteron runs away from Q² = 2.5 GeV² (b₁, b₂, A_zz, the tensor weights) —
measured, with the price of the reference scale (Q₀² at the grid floor
and at 4.69 GeV²) beside it; the share of the deuteron's confinement; the
HERMES row, whose headline is by convention 8 the b₁ a default deuteron run
carries at each bin's ⟨Q²⟩, with the frozen table recorded as a sub-row and
the status whatever its declared rule gives; the pins and documents that
state the old reading, each re-taken with `K1 (2026-11-17)`. *What does
not:* ⁷Li, the coherent channel, the tagged channels at their defaults, the
vector sector, every unpolarised number; the class-level kernel, the
reference tables and their gates; `li6-convolution`.

**K2 — ⁶Li is left as K1 leaves it; its three joint-domain cells are
re-measured after K1.** *The supervisor's reading of the author's "OK" on
item 2, which read: "Item 1 would settle both; otherwise extend the
confinement to ⁶Li." If the measurement after K1 finds no ⁶Li cell of a
default window outside the spin-1 domain, the item is closed by K1. If it
finds one, extending the J1 note's confinement to ⁶Li is the fallback this
"OK" covers; it would be its own phase with its own measurement, labelled
the supervisor's choice.*

**K3 — the smaller items of the summary's item 3 stay as they are
recorded.** *The supervisor's reading of the author's "sounds good":
`--b1-model cdks` on the deuteron stays refused; `pol_sf` keeps its
configuration-level rule; the empty-map corner of `set_run_attributes`
stands; the T6 row's 30 s ceiling is not moved (a re-run settles a loaded
machine, and a looser ceiling would hide a real slow-down). None is
scheduled.*

**K4 — the gaps: what K1 itself opens is closed in this run; the rest is
recorded with the reason it is not.** *The supervisor's assessment, under
the author's "Any gaps need to be closed? If so, continue working on
them". Closed here, because K1 opens them or makes them stale:* the same
reading on the second digitized table and on the opt-in tagged slot
(K1 (c)); the HERMES row re-pointed by its own rule; the rank-2 numbers
the documents quote (the A_zz price of the channel ranking, USAGE,
PHYSICS_CHANNELS), re-taken with a date; the throughput, if K1 costs an F₁
evaluation per call (J9's recipe). *Not closed — none blocks a default run,
and each needs the author or an input that does not exist:*

1. *The leading-order evaluation of the NLO sets (J8)* — the largest
   physics gap the report still shows: the shipped CT18NLO, evaluated with
   leading-order formulas, sits 8.6 % above the NMC F₂ᵈ (the two absolute
   F₂ᵈ rows FAIL), and the Bjorken integral of the shipped pair is 12 %
   high. Closing it replaces D7's shipped pair of evaluations, which is the
   author's decision; recommended as the first item of the next run.
2. *Miller's normalisation* (per deuteron or per nucleon, a factor 2 on the
   default A_zz; `docs/OPEN_ITEMS_SOLUTIONS.md` §10) — the author's
   recorded decision; only a numerical reproduction of his Eq. (20) closes
   it.
3. *b₁(⁶Li) beyond the α–d picture* — no calculation exists for any A > 2.
4. *The recorded disagreements with data on shipped defaults* (BONuS,
   Deeps, the ⁶Li charge form factor's first zero) — recorded, not tuned.

## Dated notes

**K1 (c) note (2026-11-19) — `li6-convolution` is only partly at the running
scale; K1 is extended to the digitized column inside it.** *The supervisor's
ruling after phase P1 (`phase_P1_b1_ratio.md` §5 item 1), declared before
any number is taken on it. (c) left the convolution out on a premise it
marked "to be confirmed in the code", and the code does not confirm it: of
the four terms only the two α–d D-wave terms fold F₁ at the running Q²; the
embedded-deuteron S term and the CG D-wave term fold the digitized CDKS
Q² = 2.5 GeV² column, which has no Q² dependence — and that part is the
larger one ((s + cg)/total = 1.68 / −0.83 / 1.15 / 0.72 / 0.91 at (x, Q²) =
(0.1, 2.5) / (0.1, 100) / (0.3, 10) / (0.5, 100) / (0.7, 1000) on the
default object, P1's measurement). It is a digitized deuteron table used as
a rank-2 input, which is what the author's K1 is about, so it gets the same
reading rather than a second convention inside one backend. P1 changed
nothing there, as (c) said; phase P2 does, under these details:*

- *Under the integral the embedded deuteron's column is read as
  b₁ᵈ(z, Q²) = b₁ᵈ,ᵗᵃᵇˡᵉ(z) × F₁ᵈ(z, Q²)/F₁ᵈ(z, Q₀²) at the folded argument
  z, with the convolution's OWN per-nucleon deuteron F₁ — the one its α–d
  D-wave term folds (the `--b1-unpol` backend) — at both scales. Not the
  kernel's F₁ at x as in (b): the factor belongs under the integral, where
  the only deuteron F₁ is the convolution's, and all four terms then take
  their Q² dependence from one F₁. Zero where F₁ᵈ(z, Q₀²) ≤ 0, as (g).*
- *An option of the convolution object, default 0 = the frozen column: the
  class level, the factories at their defaults, the reference tables and
  their gates stay bit for bit, as (d). At Q² = Q₀² every number is the
  frozen one — the published band tables are at Q² = 2.5 GeV² and do not
  move.*
- *The run surface hands `--b1-ref-q2` to it, so the knob is READ on
  `--b1-model li6-convolution` (0 = the frozen column), with (e)'s rule
  against the Q² range of the `--b1-unpol` grid. The kernel-level factor of
  (b) is not applied on this model as well: one reading, once.*
- *This does not make b₁/F₁ of this backend independent of Q² (the folded F₁
  and the kernel's F₁ at x differ), and is not meant to.*
- *Measured in P2: the four terms and the total before → after; the band
  rows on runs; which `--x-max` builds; `--b1-ref-q2 0` against P1's tree
  byte for byte.*

*The backend stays opt-in under its mandatory 100 % band; the ruling is
listed for the author in the summary, and `--b1-ref-q2 0` undoes it.*

**K1 (d) note (2026-11-19) — `lipolgen.shipped_inclusive_kernel` is the run
surface, so its default follows it.** *The supervisor's ruling. P1 read
(d)'s "the factories" as covering this Python helper and left its new
keyword at 0. But the helper is by its own definition (D7) "the inclusive
kernel a default run builds", and after P1 it is that only when asked.
Phase P2 makes its `b1_reference_q2` default `B1_REFERENCE_Q2` (0 still
selects the frozen table); `default_inclusive_kernel`, the class-level
factory the port gates and `b1_default_li6.json` stand on, keeps 0.
Benchmark rows built on the helper then carry the run's b₁, as convention 8
asks; a row that moves is re-taken by its own rule and listed, and a test
that pins the frozen reading passes 0 explicitly.*

**K2 note (2026-11-19) — closed by K1.** *Phase P1's measurement M6: over
the three default windows ⁶Li has no cell outside the spin-1 domain (3 → 0;
max b₁/F₁ 2.290 → 0.178, the joint maximum 1.046 → 0.342). By K2's own
wording the item is closed; the confinement is not extended to ⁶Li.*

**K4 note (2026-11-19) — one more gap, recorded and not closed.** *5. The
HepMC3 provenance of K1: the new `b1_reference_q2` key is in the npz `meta`
only, because `docs/HEPMC3_CONVENTION.md` lists the `lipolgen.*` run
attributes and is not edited; a HepMC3 file therefore does not say which
reading made it (`lipolgen.b1_model` is `miller` under both). Amending the
convention is the author's.*

**K4 note (2026-11-19, the second) — one report row for what K1 asserts.**
*The supervisor's choice, under the author's standing instruction that each
step ends with a benchmarking plot where one applies, concisely. Row
`t5_b1_spin1_domain` (tier T5: internal consistency, no external data).
PASS iff (i) on the run-surface kernels of d and ⁶Li the unconfined b₁/F₁
at x = 0.1, 0.3, 0.5, 0.7, 0.871, 0.955 is the same at Q² = 10, 100, 733.6
and 1897 GeV² as at 2.5 GeV² to 1e−12 relative (the tolerance phase P1's
brief declared before its values), and (ii) on every cell of the three
default windows, for both ions, the run kernel's b₁ lies inside
−(3/2) F₁ ≤ b₁ ≤ 3 (F₁ − |g₁|) — the domain itself, no tolerance. Part (ii)
is declared AFTER P1's M5 and M6 were seen (no ⁶Li cell outside; the
deuteron inside by its confinement), and the row's label says so. Recorded
beside it, not in the verdict: the frozen table on the same cells (the
three ⁶Li cells of run 2026-11-10), where the deuteron's confinement still
binds and on what share of the rate, and the price of the reference scale.
One figure: b₁/F₁ against Q² at high x, frozen and K1, with the bound.*

**K1 (c) note (2026-11-23) — two clauses of the note of 2026-11-19 cannot
both hold; the zero rule stands, the sentence about Q₀² is corrected.** *The
supervisor's ruling, on phase P2's stop (`phase_P2_after_k1.md` §1 "A1" and
§5 item 1). The note of 2026-11-19 gave a rule — the embedded deuteron's
column is zero where F₁ᵈ(z, Q₀²) ≤ 0, as (g) — and a statement, "at
Q² = Q₀² every number is the frozen one". P2 found before its first edit
there that the two contradict each other: the digitized CDKS column has
support up to z = 1.59 (the deuteron's Fermi motion), while the
convolution's own F₁ᵈ — CDKS Eq. (22) on the free-nucleon F₂, with no
smearing — is exactly zero for z ≥ 1 at every Q². On 1 ≤ z ≤ 1.59 the rule
therefore removes strength the frozen column has, at Q₀² as well. P2 stopped,
as its brief told it to, changed nothing, and measured both readings on the
unchanged library.*

*The ruling: **the rule stands as written; the statement was wrong and is
corrected.** With the option on, the embedded column is zero on z ≥ 1 at
every Q². At Q² = Q₀² the numbers are then the frozen ones where the fold
does not reach z ≥ 1, and smaller by that strip's share where it does —
P2's measurement on the default object, Q² = 2.5 GeV²: below 1e−6 of the
total b₁ for x ≤ 0.7, 3e−4 at x = 0.8, 5.1e−3 at 0.871, 1.4e−2 at 0.9,
5.4e−2 at 0.955. The other half of the sentence holds under either reading:
the published band tables and the reference gates are class-level objects
(the option off) and do not move.*

*Why this reading, and not the other one P2 measured (the frozen column kept
where F₁ᵈ(z, Q₀²) ≤ 0, which keeps Q₀² exact):*

1. *It is what (g) and the note wrote as the rule, before any number was
   taken; the sentence it contradicts was a claimed consequence of the rule,
   not a second rule, and it was a mistake of the supervisor's.*
2. *Where the object's own F₁ᵈ is zero, the positivity domain leaves
   b₁ᵈ = 0 as its only point, at every Q² — (g)'s own argument.*
3. *The other reading leaves one strip of the column standing still while
   the rest scales, which is the thing K1 removes — and on the cells where
   it weighs most. In the three default windows of both ions every cell at
   x ≥ 0.8 (the rows x = 0.871 and 0.955) has Q² ≥ 52.4 GeV² and
   W² ≥ 8.6 GeV² (measured 2026-11-23 on the samplers' own cells), where
   P2 finds the other reading up to a factor 2 above this one (x = 0.955,
   Q² = 100 – 1000 GeV²); the place where this reading departs from the
   frozen column, Q² = 2.5 GeV² at x ≥ 0.8, is W² ≤ 1.5 GeV², which no
   deep-inelastic window reaches. A deuteron F₁ with Fermi motion, which
   this object does not have, would carry the factor across z = 1, where
   it is already small at large Q² (0.078 at x = 0.955 on the kernel,
   P1's M2) — the supervisor's expectation, not computed.*

***Declared after P2's table of both readings was seen.*** *Reasons 1 and 2
do not depend on the values; reason 3 uses them.*

*What it costs, stated plainly: with the option on this backend no longer
reproduces its own frozen numbers at Q² = 2.5 GeV² above x ≈ 0.8 (−0.5 % at
x = 0.871, −5.4 % at 0.955), and the strength the column has above z = 1 —
which the design of the convolution kept on purpose — is dropped on the run
surface. `--b1-ref-q2 0` restores both. The remedy that keeps both, a
deuteron F₁ with Fermi motion inside the convolution, is a new model input
and not this run's; it is listed for the author with the ruling.*

*Implementation: phase P3, with the mechanics of the note of 2026-11-19
otherwise unchanged (an option of the object, default 0; the run surface
hands `--b1-ref-q2` to it; the kernel-level factor not applied as well; the
same quadrature grid, the factor under the integrand).*

**K1 (c) note (2026-12-07) — what phase P3 measured against the ruling of
2026-11-23: one number of the ruling corrected, two things the ruling did not
foresee decided.** *The supervisor's, under the author's K1, like the two
notes above. Written after P3's numbers were seen; none of the three changes
the reading.*

1. *A number corrected. The ruling quotes the cost at Q² = 2.5 GeV² as
   "below 1e−6 of the total b₁ for x ≤ 0.7". On the reading as ruled and
   implemented — the 1.59 quadrature grid kept, the zero in the integrand —
   P3 measures −1.3e−6 at x = 0.7 (−1.2e−6 on the CT18NLO-fed object) and
   −4.9e−8 at x = 0.5; from x = 0.8 up the ruling's numbers stand (−2.7e−4,
   −5.1e−3, −1.4e−2, −5.4e−2 at 0.8, 0.871, 0.9, 0.955). The ruling's
   figure came from P2's script, which removes the strip by cutting the grid
   at z = 1, another quadrature of the same integral; the difference is the
   one trapezoid interval that straddles z = 1. The sentence should read
   "below 2e−6 for x ≤ 0.7". Nothing in the three reasons uses it.*
2. *The time price is accepted as measured. A run on `li6-convolution`
   builds ×1.80 slower with the option on (38.6 s → 69.5 s for the sampler's
   tables, once per run, not per event; ×2.70 before the memo within one
   evaluation that P3's brief allowed; `--b1-ref-q2 0` costs what it did).
   The brief asked for a report above ×1.5 and P3 reported. Not built
   further: what would bring it down is a cache of F₁ᵈ(z, Q₀²) shared across
   cells, new mutable state on a const object, for about fifteen seconds of
   a run on an opt-in backend. It can be asked for.*
3. *One label moved on runs that do not read the knob. The knob row's reason
   on the 17 not-read runs of the A/B list ends with the list of places
   where `--b1-ref-q2` is read; that list now names `li6-convolution`. The
   brief expected those runs byte-identical and they are, in every array and
   every event file; the sentence moved because it would otherwise be
   false.*

**K1 notes (2026-12-07, after verification) — what the two reviews of the
implemented tree found false or overstated in this file, corrected; and the
supervisor's disposition of what they found elsewhere.** *The supervisor's,
like every note above; K1 itself is the author's and is not changed by any
line here. Two read-only lenses reviewed `f104682..45fee62`, one skeptic per
lens re-derived each finding (twelve findings and eight additions; none a
wrong number or a wrong default run; `phase_V_verification.md` carries the
table). The text above is left as it was written; these are its
corrections.*

1. *K1's headline, "so that A_zz ∝ b₁/F₁ does not depend on Q² at fixed x",
   is true of the ratio b₁/F₁ — the leading-order A_zz — to 2.2e−16. It is
   not true of the asymmetry a run generates. The kernel's b₂ is 2x·b₁ (the
   tensor Callan–Gross point, the default since before this run and what
   detail (f) kept), while its F₂ is 2xF₁(1 + R): at small y the generated
   tensor asymmetry is −(2/3)(b₁/F₁)/(1 + R(Q²)), and R is by default the
   toy R = 0.18/(1 + Q²/50), the same at every x. Measured in verification
   on the default deuteron kernel at x = 0.7 (configuration 1): −2.177e−2
   at Q² = 10 GeV², −2.497e−2 at 1897 GeV² — ×1.147, at every x tried, on
   both ions; the frozen table moves ×2.68 over the same range; the
   dependence on y is below 1 %. So K1 removes the table's missing scale
   and leaves R's. The recommendation the author accepted said "a
   scale-independent A_zz" without this qualifier: the supervisor's
   omission. Phase F says it wherever the knob is read. A b₂ that follows
   F₂ (b₂ = 2x(1 + R) b₁, i.e. b₂/b₁ = F₂/F₁) would make the generated
   asymmetry −(2/3) b₁/F₁ at every y and Q²; it is a new default that raises
   every rank-2 rate by up to the factor 1 + R (15 % at Q² = 10 GeV² with
   the default R), and it is the author's to decide.*
2. *The answer to "is it physics-based?", point 2, overstated its sources.
   "What both published deuteron descriptions do" should read "modelled on
   the two published descriptions, and carried further than either". Kumano
   (arXiv:1005.4524, Eq. (4)) writes δ_T q_v = δ_T w(x) q_v and δ_T q̄ =
   α_q̄ δ_T w(x) q̄ — the antiquarks carry their own constant (3.20 in his
   second set), which the quotation above dropped — at ONE scale: "ignoring
   the scaling violation" means his curve at 2.5 GeV² is compared with every
   HERMES bin, which over that range is the frozen reading, not a ratio held
   fixed while F₁ evolves. Cosyn, Dong, Kumano and Sargsian's Eq. (16) folds
   F₁ᴺ at the running Q² with a Q²-independent δ_T f(y): b₁ takes its Q²
   dependence from F₁ᴺ, as said, but b₁/F₁ is not constant there, and there
   is no weight function in it. K1 is Kumano's form with α_q̄ = 1, applied
   to the structure functions and carried across scales — an extension
   neither paper makes. The one-line answer stands as given: yes in what it
   removes, an approximation in what it puts in its place, not a
   derivation; "the literature's own" should read "modelled on the
   literature's".*
3. *K1's "Why" calls the frozen table "the cause of every high-x rank-2
   violation run 2026-11-10 met". On the deuteron's top row it is not the
   whole cause: at x = 0.955 the Miller table is above the bound at Q₀²
   itself (unconfined b₁/F₁ 0.544 against 0.2592), so the confinement still
   binds on 15 / 24 / 24 cells under K1 (40 / 59 / 59 before), and there K1
   changes no generated number. Phase P1's record says so in its open
   points; the sentence here did not.*
4. *"What changes" says the HERMES headline is "the b₁ a default deuteron
   run carries at each bin's ⟨Q²⟩". It is the default run's kernel
   evaluated at each bin's ⟨Q²⟩: the first bin (0.51 GeV²) is below every
   default window (lowest cell 1.054 GeV²). And the three bins below the
   grid floor (1.677 GeV²) take their factor from CT18NLO's F₂ between the
   floor and 2.5 GeV² (0.853, 0.909, 0.955) times a small factor from R
   (0.994, 0.996, 0.998) — not "through R(Q²)", as phase P1's record has
   it; nothing evolves below the floor. The row's numbers and its status are
   as recorded.*
5. *The cause given in the K1 (c) note of 2026-12-07, item 1, is wrong. The
   ruling's "below 1e−6 for x ≤ 0.7" was not another quadrature: the script
   it was read from prints four decimals, and "0.0000" was read as "below
   1e−6". Cutting the grid at z = 1 gives −1.38e−6 at x = 0.7, more than the
   implemented reading's −1.32e−6, not less. The corrected bound, below
   2e−6, stands; so does everything else in that note.*
6. *The CLI's pre-flight for `cdks` and `li6-convolution` above `--x-max`
   0.95 (CODE-1). It refuses on the model and the window alone, and says
   the sampler would refuse the run. Since phase P3 that reason is false
   for `li6-convolution` on `--unpol-sf toy` (the toy pair at band 1; toy
   with `--b1-unpol ct18nlo` at bands 1 and 2), where the sampler builds at
   `--x-max` 1.0; phase P3's record claimed the check for "bands 1 and 2"
   after running it on the shipped grids only. Ruled: the pre-flight's
   behaviour stays (a refusal, no number), its message and the documents
   say for which backends the reason holds, and the record is corrected.
   Whether the pre-flight should give way to the sampler's own computed
   refusal is listed for the author.*
7. *Applied in phase F as wording: the toy pair's "bit for bit" in five
   places (true only with `--b1-ref-q2 0`; seven in the end — the worker's
   sweep found the Python docstring of `toy_config` and row 14 of
   `docs/OPEN_ITEMS_SOLUTIONS.md` carrying the same sentence, accepted); the
   build time on
   `li6-convolution` said where the knob is described; the sampler's
   refusal message, which named 0.85 and 0.95 for one model in one
   sentence; the example program's kernel and the helper's docstring. Not
   applied, with the reason: the two spellings of rule (g) differ on a NaN
   F₁ (zero in the kernel, NaN in the convolution) — unreachable on every
   shipped backend, 24,000 points tried, a comment only; the step that the
   zero on z ≥ 1 puts under a fixed trapezoid costs up to 2.4e−4 of the
   embedded-S term at x = 0.955 (0.4 % of the cut's own effect) — recorded,
   the grid unchanged, as the ruling of 2026-11-23 wrote; `validate()`
   alone accepts a reference scale outside a grid that is not attached yet,
   and the pipeline then refuses it — the rule D7 set for every grid
   check.*
