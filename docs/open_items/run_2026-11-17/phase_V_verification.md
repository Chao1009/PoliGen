<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Run 2026-11-17 — phase V (verification) and phase F (fixes)

Written by the F implementer (an Opus worker under the supervising session)
on 2026-12-07, on base commit `45fee62` (the tree clean but for the
supervisor's dated note in `DECISIONS.md`, "K1 notes (2026-12-07, after
verification)", which F did not touch). V reviewed the run's implementation
of **K1, the author's decision**, and of what the supervisor set under it —
the details (a)–(g), K2–K4 and the dated notes of 2026-11-19, 2026-11-23 and
2026-12-07; F applied the **supervisor's disposition** of each finding
(2026-12-07). Nothing here re-opens a decision. The findings and verdict
files are in the session scratch only, so this record carries the table.

## 0. What V was, and what F did, in one paragraph

Two read-only Opus lenses reviewed `f104682..45fee62` on 2026-12-07: lens 1
(physics and honesty) filed PHYSICS-1 … 8, lens 2 (code and regression)
CODE-1 … 4; one skeptic per lens re-derived each finding and named what the
lens missed (physics: M-1 … M-3; code: M1 … M5). No BLOCKER, and no wrong
number, wrong default or wrong default run: the findings are false or
overstated sentences — in the user-facing documents, the help, three
runtime texts and two phase records. Of the twelve, ten stand and two stand
in part (PHYSICS-4, whose sub-claim about P2's printed digits was refuted;
CODE-2); the skeptics lowered PHYSICS-3 and -4 to minor and PHYSICS-6, -7,
CODE-2, -3, -4 to notes, and widened CODE-1. F applied every disposition
as wording: same-line dated clauses (`K1 (2026-11-17) V/F (2026-12-07)`, on
the convolution `K1 (c) note V/F (2026-12-07)`) in documents, comments,
docstrings and help strings; dated correction clauses in two phase records
(P1's M8; P3's N1b, N1d, the N2 paragraph, §1 "Labels", §2, §4, §5); and
three runtime texts — the knob row `b1_reference_q2`'s reason (PHYSICS-2),
the sampler's refusal cure (PHYSICS-8) and the CLI pre-flight's sentence
(CODE-1), each before → after in §2. No behaviour, default, constant,
tolerance, verdict rule, registry label or reference-JSON number moved; b₂
is unchanged; no test pin needed re-taking; nothing was loosened. On the
76-run A/B list every npz array, every other `meta` key and every HepMC3 file is
identical to phase P3's; the one moved field is that knob row's reason, on
all 69 npz runs, by exactly PHYSICS-2's words (§2). F went beyond the named
places in three small ways, each listed in §5 item 3.

## 1. Every finding

The lens's severity, the skeptic's verdict and severity, the supervisor's
disposition (2026-12-07) and what F did. "Same-line clause" = a dated clause
appended to, or a rewrite inside, the existing line, labelled
`K1 (2026-11-17) V/F (2026-12-07)` (on the convolution
`K1 (c) note V/F (2026-12-07)`) and the finding's id.

| id | lens | skeptic: verdict, severity | disposition | what F did |
|---|---|---|---|---|
| PHYSICS-1 | MAJOR | STANDS, MAJOR | APPLY: USAGE §2b's clause at the five places | the clause "with `--b1-ref-q2 0` only — ToyF₂'s F₁ evolves, so K1 moves the toy pair's rank-2 numbers too" (P1's M9) on the "bit for bit" of the toy pair in `docs/PHYSICS_CHANNELS.md` (§3's intro; the `--unpol-sf` row), `docs/USAGE.md` §10 (also: the c52c164 comparison's inclusive rank-2 columns no longer match, the skeptic's extra), `include/lipolgen/pipeline.hpp` (`toy_config()`), `python/lipolgen/__init__.py` (the comment above the `unpol_sf` choices). F's sweep found two more carriers and gave them the same clause: `python/bindings.cpp` (`toy_config`'s Python docstring, the twin of the header's doc) and `docs/OPEN_ITEMS_SOLUTIONS.md` row 14 (§5 item 3) |
| PHYSICS-2 (+ the physics skeptic's M-1) | MAJOR | STANDS, attribution sharpened (the default toy R = 0.18/(1 + Q²/50), the unset b₂ = 2x·b₁), MAJOR | APPLY, wording only; b₂ not changed | "A_zz ∝ / ~ b₁/F₁ does not depend on Q² at fixed x" → "b₁/F₁ (the leading-order A_zz) does not depend on Q² at fixed x; the generated tensor asymmetry still moves with Q² through R, because b₂ = 2x·b₁ stands against F₂ = 2xF₁(1 + R) (×1.15 between Q² = 10 and 1897 GeV² with the default toy R, at every x; the frozen table ×2.68 at x = 0.7 on the deuteron; below 1 % through y)" in `docs/USAGE.md` (the K1 paragraph), `docs/PHYSICS_CHANNELS.md` (the `Inclusive` row, M-1), `include/lipolgen/constants.hpp` (`B1_REFERENCE_Q2`, M-1), `python/lipolgen/cli.py` (`--b1-ref-q2`) and the RUNTIME LABEL of `b1_reference_q2_report` (`src/core/pipeline.cpp`, §2) |
| PHYSICS-3 | MAJOR | STANDS, but no γ² is involved, MINOR | APPLY in records and one comment | a dated correction clause on P1's M8 sentence (`phase_P1_b1_ratio.md`): not "through R(Q²)" — nothing evolves below the floor; the factor is CT18NLO's F₂ between the grid floor 1.677 and 2.5 GeV², 0.853 / 0.909 / 0.955, times 0.994 / 0.996 / 0.998 from R; one clause in the harness's K1 NOTE (`t2_hermes_b1_table2.py`, after its first 160 lines). The report row's text is not changed |
| PHYSICS-4 | MAJOR | STANDS IN PART (the stated cause is false and the "1e−6" has no script behind it: stand; "P3 does not reproduce P2's printed digits": REFUTED), MINOR | APPLY in the P3 record | dated correction clauses on `phase_P3_convolution.md` N1b's paragraph and §5 item 2: `zge1.py` printed four decimals and its "0.0000" was read as "below 1e−6"; the grid cut at z = 1 gives −1.38e−6 at x = 0.7, more than the implemented −1.32e−6; P2's "1 − 1.4e−6" and "1 − 1e−6" are ratios of 7-digit prints and support nothing; the bound "below 2e−6" stands. The refuted sub-claim is not recorded as a defect |
| PHYSICS-5 (+ M-2) | MINOR | STANDS (one more place, `xsec.hpp`; Kumano's α_q̄ = 3.20 in his set 2, so K1 is his form with α_q̄ = 1), MINOR | APPLY, wording | "the literature's own weight-function form" / "the weight-function form of Kumano / CDKS" → modelled on Kumano's weight-function form at one scale (his antiquarks carry their own constant; K1 is that form with the constant 1, carried across scales, which neither paper does); CDKS fold F₁ᴺ at the running Q² and have no weight function — in `docs/USAGE.md` (the K1 paragraph), `cli.py` (`--b1-ref-q2`), `__init__.py` (`make_config`'s docstring), `include/lipolgen/xsec.hpp` (`Options::b1_reference_q2`) |
| PHYSICS-6 | MINOR | STANDS, NOTE | APPLY one clause | the harness's K1 NOTE: the headline is the default run's kernel evaluated at each bin's ⟨Q²⟩; bin 1 (0.51 GeV²) is below every default window (lowest cell 1.054 GeV²) |
| PHYSICS-7 | MINOR | STANDS, NOTE | APPLY | one clause in USAGE's `li6-convolution` row and one in the `--b1-ref-q2` help: on `li6-convolution` the sampler's build takes about ×1.8 longer with the option on (about 39 s → 69 s, once per run, measured 2026-12-07; `--b1-ref-q2 0` restores the old time) |
| PHYSICS-8 (+ the code skeptic's M2) | MINOR | STANDS, worse for the frozen run (the run refused at 0.95 at `--b1-ref-q2 0` was told "0.95 on li6-convolution too"), MINOR | APPLY | the sampler's RUNTIME MESSAGE rewritten in place (§2), one number per model and reading: about 0.95 on `cdks` and on `li6-convolution --b1-unpol ct18nlo` at the default `--b1-ref-q2`, about 0.85 on either at `--b1-ref-q2 0`; the dated history in the adjacent comment. The same in the `--b1-band-scale` help and in the `--x-max` help, whose clause is the one the lens and the skeptic quoted |
| physics skeptic's M-3 | — | NOTE (K1's "Why" not qualified for the deuteron's top row: unconfined b₁/F₁ 0.544 against 0.2592 at Q₀² itself; 15 / 24 / 24 confined cells under K1, 40 / 59 / 59 before) | nothing for F in the tree (`DECISIONS.md`, the K1 notes of 2026-12-07, item 3, is the supervisor's) | listed here only |
| CODE-1 (+ the code skeptic's M1) | MAJOR | STANDS, and wider: every `--unpol-sf toy` `li6-convolution` run tried builds at 1.0 at band 1, toy with `--b1-unpol ct18nlo` at band 2 too; USAGE carries the claim as well; MAJOR | APPLY, wording only; the pre-flight still refuses on the model and the window alone | (i) `B1_TOP_CELL_NOTE` (the pre-flight's RUNTIME MESSAGE, §2): for which backends its reason holds, and 3.60 named as the ct18nlo number, the pinned substrings kept; (ii) `docs/USAGE.md`, the ×2-row recipe's "at 1.0 both models are still refused": the same scope; (iii) `phase_P3_convolution.md`: dated correction clauses on N1d, the paragraph after the N2 table, §1 "Labels", §2, §5 item 4 and also §4's range paragraph (the same claim; the skeptic listed it); the skeptic's table in §2 below, two rows re-taken by F; (iv) §5 item 1, for the author |
| CODE-2 | MINOR | STANDS IN PART (the difference is real; the convolution's is a documented choice; NaN unreachable, 24 000 points on ToyF₂ / CT18NLO / MSTW), NOTE | COMMENT ONLY | one clause in the comment of `Li6ConvolutionB1::b1_d_folded` (`src/core/b1_nuclear.cpp`) and one in `InclusiveKernel::b1_reference_factor`'s (`src/core/xsec.cpp`): the two spellings of rule (g) differ on a NaN F₁ at Q₀² (0 in the kernel, NaN in the convolution), unreachable on the shipped backends; no code change |
| CODE-3 | MINOR | STANDS (unstated, deliberate per K1 (d) and P1's scope table), NOTE | APPLY | a same-line clause on `make_kernel`'s comment (`examples/generate_inclusive.cpp`) and on USAGE §8's "Each prints σ per spin category": the example's ⁶Li kernel keeps the frozen table (K1 (d), class level) — the tensor sector of `lipolgen-run --b1-ref-q2 0`, not of a default run |
| CODE-4 | MINOR | STANDS (the code is right: 2.5 / 2.5 / 0 on ⁶Li / d / ⁷Li), NOTE | APPLY | `shipped_inclusive_kernel`'s docstring: its first clause reworded on its line — 0 is the kernel option's and the factories' default; this helper's default is None, the run surface's value on spin-1 ions (the K1 (d) note) |
| code skeptic's M3 | — | NOTE | RECORD ONLY | §2 below and a dated clause on P3 §5 item 6; the grid not changed (the ruling of 2026-11-23) |
| code skeptic's M4 | — | NOTE | RECORD ONLY | §2 below |
| code skeptic's M5 | — | NOTE | NOT APPLIED | a line that states the old reading and corrects it further along the same line is this run's rule for line-cited files (a dated clause appended), not a defect |

## 2. What moved in F, and the evidence

**Three runtime texts, before → after** (the changed part; the rest of each
string unchanged).

1. *The knob row `b1_reference_q2`'s reason* (`b1_reference_q2_report`,
   `src/core/pipeline.cpp`; PHYSICS-2) — written into the knob table of
   every run (`meta["knob_provenance"]`, the CLI's KNOB PROVENANCE block),
   read or not-read, except the read row of an inclusive `li6-convolution`
   run, which has its own reason (unchanged); also inside `validate()`'s
   refusal of a moved value where the knob is not read. Its status, label
   and `meta["b1_reference_q2"]` are unchanged.
   - before: "…, b2 in step, so A_zz ~ b1/F1 does not depend on Q2 at fixed x (InclusiveKernel::Options::b1_reference_q2; an approximation, not a derivation); …"
   - after: "…, b2 in step, so b1/F1 (the leading-order A_zz) does not depend on Q2 at fixed x -- the generated tensor asymmetry still moves with Q2 through R, because b2 = 2x b1 stands against F2 = 2x F1 (1 + R): x1.15 between Q2 = 10 and 1897 GeV2 with the default toy R, at every x (the frozen table: x2.68 at x = 0.7 on the deuteron), below 1 % through y (InclusiveKernel::Options::b1_reference_q2; an approximation, not a derivation); …"
2. *The sampler's positivity refusal* (`InclusiveSampler`,
   `src/core/sampler.cpp`; PHYSICS-8), printed on a refusal only; the
   cure's clause:
   - before: "…, and the mandatory b1 band's x2 row needs about 0.85 on li6-convolution with --b1-unpol ct18nlo and 0.95 on cdks since K1, 2026-11-17 -- and 0.95 on li6-convolution too since the K1 (c) note, 2026-11-19, ruled 2026-11-23), or reduce …"
   - after: "…, and the mandatory b1 band's x2 row needs about 0.95 on cdks and on li6-convolution with --b1-unpol ct18nlo at the default --b1-ref-q2, about 0.85 on either with --b1-ref-q2 0), or reduce …"
   - measured on this tree: ⁶Li config 1, `cdks`, band 2, `x_max` 0.95,
     `b1_reference_q2 = 0` → refused at x = 0.871, Q² = 150.6, 1 + w_avg =
     −0.01927, 25 cells; the message is 1209 bytes (its buffer 2048).
3. *The CLI pre-flight* (`B1_TOP_CELL_NOTE`, `python/lipolgen/cli.py`;
   CODE-1), printed when `--b1-model cdks|li6-convolution` meets an
   `--x-max` above 0.95:
   - before: "… and 3.60 for li6-convolution, which reads its embedded deuteron's column so under the integral since the K1 (c) note (2026-11-19, ruled 2026-11-23), still -- past where the phi-averaged density 1 + w_avg stays positive, so InclusiveSampler refuses the run"
   - after: "… and 3.60 for li6-convolution on --b1-unpol ct18nlo (the shipped F1), which reads its embedded deuteron's column so under the integral since the K1 (c) note (2026-11-19, ruled 2026-11-23), still -- past where the phi-averaged density 1 + w_avg stays positive, so InclusiveSampler refuses the run on the shipped --unpol-sf (ct18nlo) at bands 1 and 2, on mstw, on cdks and on any run at --b1-ref-q2 0; on --unpol-sf toy, li6-convolution builds at --x-max 1.0 since the K1 (c) note (the toy pair at band 1; toy with --b1-unpol ct18nlo at bands 1 and 2), and this check refuses it all the same, on the model and the window alone"
   - measured on this tree: `lipolgen-run --channel inclusive --isotope 6Li
     --config 1 --plan tensor-thirds --events 10 --seed 11 --b1-model
     li6-convolution --unpol-sf toy --pol-sf toy --b1-unpol toy
     --b1-band-scale 1` → exit 1 with this sentence (the behaviour as
     before).

**Help strings and docstrings** (printed on no run): `--b1-ref-q2`
(PHYSICS-2, -5, -7), `--b1-band-scale` and `--x-max` (PHYSICS-8),
`lipolgen._lipolgen.toy_config` (PHYSICS-1), `make_config` (PHYSICS-5),
`shipped_inclusive_kernel` (CODE-4); where the text is code, the old wording
is quoted in a same-line comment. `lipolgen-run --help` formats (52 121
bytes; no `%` was added to an argparse help).

**Pins: none re-taken.** Every substring a test pins in the three runtime
texts is kept: "7.99 for cdks on the run surface" and "and 3.60 for
li6-convolution" (`test_b1_model.py::test_k1_the_top_cell_on_the_run_surface`),
"51.87" and "42.85" (`::test_the_top_cell_note_is_the_measured_one`),
"--x-max 0.95" (`::test_cli_says_which_flag_fixes_the_top_x_cell`), "from
the RANK-2 term" and the absence of "--x-max 0.95 on the"
(`::test_d7_the_band_x2_row_needs_x_max_085_on_the_default`), "--x-max"
(`test_sf_backend.py::test_the_cli_reports_it_as_a_configuration_error_not_a_traceback`),
the knob reason's ending "-- here b1_model = … on 6Li" and the absence of
"K1 (c) note" in it (`test_k1_b1_ratio.py`). No C++ case asserts these
texts (the assertion count is unchanged, §4). Nothing was loosened and
nothing added to `ASOF_READ_BY_HAND`.

**CODE-1 — what the sampler does at `x_max` 1.0** (inclusive ⁶Li,
`li6-convolution`, `tensor-thirds`, config 1 unless said; the `Pipeline`
built directly from Python, so the CLI pre-flight is bypassed). Measured in
verification on 2026-12-07 by the code skeptic, the rows marked *lens* by
the code lens the same day; the two rows marked **F** re-taken by phase F on
this tree (2026-12-07, the skeptic's script):

| `--unpol-sf` / `--pol-sf` / `--b1-unpol` | band | `--b1-ref-q2` | at `x_max` 1.0 |
|---|---|---|---|
| toy / toy / toy (the toy pair) | 1 | 2.5 (default) | **builds** (13 s) — **F: builds** (12 s) |
| the toy pair, configs 0 and 2 | 1 | 2.5 | builds (7 s / 12 s) |
| the toy pair | 1 | 0 | refused, 1 + w_avg = −0.8916 at x = 0.955, Q² = 167.3 (rank-2 term −1.892), 24 cells — **F: the same digits** |
| the toy pair | 2 | 2.5 | refused, −0.898 (rank-2 −1.898), 24 cells |
| ct18nlo / nnpdfpol / ct18nlo (the shipped run surface) | 1 | 2.5 | refused, −0.1517 (rank-2 −1.152), 24 cells (= P3's N1d) |
| toy / toy / ct18nlo | 1 | 2.5 | **builds** (61 s) |
| toy / toy / ct18nlo | 2 | 2.5 | **builds** (64 s) |
| toy / toy / ct18nlo | 1 | 0 | refused, −0.8373 |
| mstw / nnpdfpol / mstw | 1 | 2.5 | refused, −1.826 (rank-2 −2.826), 24 cells |
| ct18nlo / nnpdfpol / mstw (*lens*) | 1 | 2.5 | refused, −2.086 |
| `cdks`, the shipped pair (*lens*) | 1 | 2.5 | refused, −1.559 |
| `cdks`, the toy pair (*lens*) | 1 | 2.5 | refused, −1.502 |
| the toy pair on the `0102085` build (before P3) | 1 | its default | refused, −0.8916 |

At band 0 every model builds (b₁ ≡ 0; P3 §5 item 4). In the top cell
(x = 0.954993, Q² = 167.34) b₁/F₁ at 2.5 / 0 is 2.9649 / 5.9098 on the toy
pair, 0.4820 / 5.7399 on toy with `--b1-unpol ct18nlo`, 3.5981 / 42.8473 on
the shipped pair; the rank-2 term there is −0.320 × (b₁/F₁) × band on both
pairs, so the sampler refuses where (b₁/F₁) × band exceeds about 3.12 (the
skeptic's arithmetic). The CLI pre-flight refuses every row above, as before.

**The code skeptic's M3 (record only).** The zero on z ≥ 1 is a step in
the S / CG integrand at y = x, under the fixed 4001-point trapezoid of
`LightConeDensities::convolve`. The S fold at n = 4001 against n = 64001,
relative: −2.36e−4 at x = 0.955, Q² = 2.5 (both objects); −1.00e−4
(CT18NLO-fed) / −2.20e−4 (ToyF₂) at Q² = 167.3; +1.38e−5 at x = 0.871,
Q² = 2.5; about 1e−8 at x = 0.7; the frozen column −1.75e−8 / +1.86e−8 at
x = 0.871 / 0.955. That is about 0.4 % of the cut's own effect (−5.4e−2 at
0.955), far inside the 100 % band; T19's "bit for bit the column cut to
z < 1" holds because both sides use the same quadrature. The grid is not
changed (the ruling of 2026-11-23).

**The code skeptic's M4 (record only).** `PipelineConfig.validate()` alone —
which `make_config(..., events > 0)` calls — accepts a reference scale
outside a grid that is not attached yet (`fill_grid_sf_backends` attaches
the grids in the `Pipeline` constructor); the `Pipeline` then refuses it,
naming the grid (verification: tagged-6Li-alpha with `inclusive_b1` at
`b1_reference_q2 = 1.0`, "outside the unpolarised grid's own Q2 range
[1.67702, 1e+10] GeV2 (ct18nlo …)"). This is D7's rule for every grid check;
nothing reads the value without a `Pipeline`.

**A/B, the run list.** `ab_runs.sh` (22 CLI runs over every channel and the
RC / cluster-wave / FSI knobs, six examples, 24 inclusive-d and 24
inclusive-⁶Li plan × config runs at `--x-max` 0.85; 300 events, seed 11) on
the final tree and build, against phase P3's set on `45fee62`'s final tree
(`run_1117/p3/ab/post`, the session scratch). Exits identical (all 0 but
`inc6_hul`, 1, the A17 refusal). `ab_compare.py`: **all 69 npz array sets
and every `meta` key but `knob_provenance` identical, all 75 HepMC3 files
identical**; in `knob_provenance` every row is identical except `b1_reference_q2`, whose `reason`
moved on **all 69** — 52 runs where the knob is read (`inc6`, `inc6_rc`,
`inc6_vmc`, `incd` and the 48 plan × config runs) and 17 where it is not
(`coh`, `coh_rc`, `coh_rc_dlx`, `coh_rc_fq`, `coh_vmc`, `inc7`, `t6`,
`t6_fsic`, `t6_fsin`, `t6_rc`, `t6_rc_tm`, `t7`, `t7_fsic`, `t7_fsin`,
`tdp`, `tdp_fsic`, `tdp_fsin`) — and a check run pair by pair shows the new
reason is the old one with exactly PHYSICS-2's segment replaced (status,
label, value and `at_default` unchanged). Moved by PHYSICS-2's disposition,
as the brief predicted. The run logs differ in their timing lines only. No
run of the list refuses through the sampler, so PHYSICS-8's message and
CODE-1's sentence appear on none; they are measured above.

## 3. Files

Every pre-existing file was edited inside existing lines (`git diff
--numstat` +n / −n on each; §4).

| file | what |
|---|---|
| `docs/USAGE.md` | the K1 paragraph (PHYSICS-2, -5); the `li6-convolution` row (PHYSICS-7); the ×2-row recipe (CODE-1); §8 (CODE-3); §10 (PHYSICS-1) |
| `docs/PHYSICS_CHANNELS.md` | the `Inclusive` row (PHYSICS-2); §3's intro and the `--unpol-sf` row (PHYSICS-1) |
| `docs/OPEN_ITEMS_SOLUTIONS.md` | row 14 (PHYSICS-1, F's widening) |
| `include/lipolgen/constants.hpp` | `B1_REFERENCE_Q2`'s doc (PHYSICS-2) |
| `include/lipolgen/xsec.hpp` | `Options::b1_reference_q2`'s doc (PHYSICS-5) |
| `include/lipolgen/pipeline.hpp` | `toy_config()`'s doc (PHYSICS-1) |
| `src/core/pipeline.cpp` | `b1_reference_q2_report`: the knob row's reason (PHYSICS-2; a runtime label, §2) |
| `src/core/sampler.cpp` | the positivity refusal's cure (PHYSICS-8; a runtime message, §2) and its comment |
| `src/core/b1_nuclear.cpp`, `src/core/xsec.cpp` | one comment clause each (CODE-2) |
| `python/bindings.cpp` | `toy_config`'s docstring (PHYSICS-1, F's widening) |
| `python/lipolgen/cli.py` | `B1_TOP_CELL_NOTE` (CODE-1; the pre-flight's runtime message, §2); the `--b1-ref-q2` (PHYSICS-2, -5, -7), `--b1-band-scale` and `--x-max` (PHYSICS-8) help |
| `python/lipolgen/__init__.py` | the comment above the `unpol_sf` choices (PHYSICS-1); `make_config`'s docstring (PHYSICS-5); `shipped_inclusive_kernel`'s docstring (CODE-4) |
| `examples/generate_inclusive.cpp` | `make_kernel`'s comment (CODE-3) |
| `validation/benchmarks/t2_hermes_b1_table2.py` | the K1 NOTE comment, after its first 160 lines (PHYSICS-3, -6) |
| `validation/physics_channels_ranges.json` | the fingerprint of `docs/USAGE.md` 163–533 re-recorded (§4) |
| `docs/open_items/run_2026-11-17/phase_P1_b1_ratio.md` | M8's sentence: a dated correction clause (PHYSICS-3) |
| `docs/open_items/run_2026-11-17/phase_P3_convolution.md` | dated correction clauses: N1b and §5 item 2 (PHYSICS-4); N1d, the paragraph after the N2 table, §1 "Labels", §2, §4's range paragraph, §5 item 4 (CODE-1); §5 item 6 (the code skeptic's M3) |
| `docs/open_items/run_2026-11-17/phase_V_verification.md` | this record (new) |
| `docs/open_items/run_2026-11-17/STATUS.md` | the V and F rows |

Not touched by F: `DECISIONS.md` of any run (the supervisor's; this run's
carries the supervisor's note of 2026-12-07, uncommitted when F started),
`docs/HEPMC3_CONVENTION.md`, `docs/theory/SPIN32_FINITE_GAMMA.md`,
`validation/reference/*.json`, the hashed design blocks, the first 160
lines of `t2_hermes_b1_table2.py`, any test, the report and its figures
(regenerated and restored, §4).

## 4. Gates (final tree, 2026-12-07, in the brief's order)

All run by F on the final tree, one long job at a time, in the foreground
(`free -g` before each: 12 GB available throughout; machine load 1.0–2.7,
shared with other sessions). Gate pass 16:40–17:45; the record and the
board rows were written after it, and the gates that read them re-run
(last rows).

| gate | result | wall | at `45fee62` (P3) |
|---|---|---|---|
| build `cmake --build build -j2` | **0 warnings** — the compiles after the header edits (167 s) and after the binding's docstring (99 s); on the final tree up to date | 167 + 99 s; 0 s | 0 warnings |
| quick checks, before the pass | the C++ case "K1: the b1 slot read as b1/F1 at a reference scale" (690 assertions) passed; the 39 Python tests that assert the moved texts (`test_k1_b1_ratio.py` whole, the four named in §2) passed | 1 s; 111 s | — |
| `lipolgen_tests` (full, no arguments) | **443 / 443 cases, 17 247 342 assertions**, 0 failed — unchanged: no case asserts a moved text | 584 s | 443 / 17 247 342 |
| pytest A / B / C / D / E / F | 362 + 4 skipped / 138 + 1 / 188 / 256 + 93 / 285 + 64 / 368 | 222 / 118 / 93 / 587 / 299 / 314 s | the same |
| pytest, sum | **1597 passed / 162 skipped / 0 failed** — unchanged | 1633 s | 1597 / 162 |
| report `--all --plots --compare` (`REPORT.pre.json` = the committed `REPORT.json`, copied before the first edit) | **0 changes**; 16 pass / 8 fail / 0 blocked | 132 s | 16 / 8 / 0 |
| report `--check` | OK | 117 s | OK |
| report files and figures | `REPORT.json` differed in `generated` (date, revision) and 24 `runtime_s` only, `REPORT.md` in its date and revision lines and 24 runtime cells only; the 20 regenerated PNGs differ from the committed ones in their footer rows only (pixel diff: first differing row at ≥ 0.972 of the height) — all restored with `git checkout`, as the rules allow | — | — |
| bench subset (`LIPOLGEN_BENCH=1 … -k bench`), after the report | **382 passed, 1 skipped** (the timing case `test_t6_measured_row_is_pinned` passed in the run) | 493 s | 382 / 1 |
| A/B (§2) against P3's set | exits identical; 69 npz arrays and every other `meta` key identical; 75 HepMC3 identical; the knob row `b1_reference_q2`'s reason moved on 69 / 69 by exactly PHYSICS-2's segment | 81 s | — |
| LHAPDF-off build (`build_off.sh`, out of tree) | configure 1 s; build **0 warnings**; **424 cases / 17 245 053 assertions**, 0 failed | 1 + 165 + 446 s | 424 / 17 245 053 |
| citations, strict | **1243 / 95 / 7 / 0 broken / 24** after re-recording one range (below); `SPIN32_FINITE_GAMMA.md` 19 / 115, 0 broken; `PYTHIA_BRIDGE.md` 8 external, 0 broken | < 5 s | the same |
| citations `--audit-ranges` | 209 on 179 blocks, **0 REFUSED** | < 5 s | 209, 0 |
| SPDX | 137 files, all carry it | < 1 s | 137 |
| doc-link (`test_doc_link_gate.py`) | **112 passed** | 34 s | 112 |
| `git diff --check` | clean | — | — |
| `git diff --numstat` | +n / −n on every pre-existing file: `docs/USAGE.md` 5 / 5, `docs/PHYSICS_CHANNELS.md` 3 / 3, `docs/OPEN_ITEMS_SOLUTIONS.md` 1 / 1, `phase_P1_b1_ratio.md` 1 / 1, `phase_P3_convolution.md` 9 / 9, `python/lipolgen/cli.py` 6 / 6, `python/lipolgen/__init__.py` 3 / 3, `include/lipolgen/constants.hpp`, `src/core/pipeline.cpp`, `src/core/sampler.cpp`, `validation/benchmarks/t2_hermes_b1_table2.py` 2 / 2 each, the other six sources and `validation/physics_channels_ranges.json` 1 / 1 each (`DECISIONS.md`'s 92 / 0 is the supervisor's note, not F's); `STATUS.md` 2 / 2 | — | — |
| `sha256sum docs/HEPMC3_CONVENTION.md` | `2727952ae5a24ec59ca5f6eaf81a159d65517ab2ab0fd3a8c230f36634964eb8` (unchanged) | — | the same |
| after this record and the board rows: citations `--records-only`, SPDX, doc-link, `git diff --check` | records: 1432 citations in 106 records (this one added; it cites no `path:line`), **0 broken**; strict unchanged (1243 / 0 broken); SPDX 137; doc-link **112 passed**; `git diff --check` clean, and no trailing blank in this new file | < 5 s; 34 s | 1432 in 105, 0 broken |

**The one range re-recorded.** The first strict pass (a quick check,
before the gate pass) reported one block EDITED: `docs/USAGE.md` 163–533,
cited by `docs/PHYSICS_CHANNELS.md`'s row "The mandatory 100 % band, the
term knobs and the `--b1-model` wiring" for §2a. F's clauses in it are on
the `li6-convolution` row (PHYSICS-7) and in the K1 paragraph (PHYSICS-2,
-5). The row was re-read against the block: the band multiplies the whole
b₁; both camps need `--x-max 0.95` because the top cell violates
positivity on the default structure functions (§5 item 4); the knob rows;
"an approximation (the weight-function form), not a derivation" — all still
true of the block. Re-recorded (`--record-ranges`: 218 written, 0 new,
1 changed, 0 dropped; one line of `validation/physics_channels_ranges.json`).

## 5. Open points (for the summary)

1. **For the author — the CLI pre-flight and the sampler (CODE-1 (iv);
   `DECISIONS.md`, the K1 notes of 2026-12-07, item 6).** The pre-flight
   for `cdks` / `li6-convolution` above `--x-max` 0.95 refuses on the model
   and the window alone. Since phase P3 it also refuses `li6-convolution`
   runs on `--unpol-sf toy` that the sampler would build at 1.0 (the toy
   pair at band 1; toy with `--b1-unpol ct18nlo` at bands 1 and 2), as it
   always refused band 0 on both models. Should the pre-flight give way to
   the sampler's own computed refusal? A behaviour change; not made — its
   message now says for which backends its reason holds.
2. **For the author — a b₂ that follows F₂ (`DECISIONS.md`, the K1 notes of
   2026-12-07, item 1, the supervisor's).** With b₂ = 2x(1 + R)·b₁
   (b₂/b₁ = F₂/F₁) the generated tensor asymmetry would be −(2/3) b₁/F₁ at
   every y and Q²; it is a new default that raises every rank-2 rate by up to
   the factor 1 + R (15 % at Q² = 10 GeV² with the default R; the supervisor's
   correction of F's "1/(1 + R)", 2026-12-07). Not made; F said instead, wherever the knob is described,
   that the generated asymmetry still moves with Q² through R (PHYSICS-2).
3. **Where F went beyond the five / two places the dispositions name.**
   PHYSICS-1: two more carriers of the toy pair's unqualified "bit for bit",
   found by F's sweep (`python/bindings.cpp`, `toy_config`'s Python
   docstring; `docs/OPEN_ITEMS_SOLUTIONS.md` row 14) — the same clause.
   PHYSICS-8: the `--x-max` help carried the same two-number clause as the
   `--b1-band-scale` help (it is the text the lens and the skeptic quoted,
   naming the `--b1-band-scale` help) — both rewritten; and the message says
   "about 0.85 on either with `--b1-ref-q2 0`", not on `li6-convolution`
   alone: the frozen `cdks` ×2 row is refused at 0.95 and 0.9 and builds at
   0.85 too (pinned by
   `test_b1_model.py::test_d7_the_band_x2_row_needs_x_max_085_on_the_default`;
   P3's N3). CODE-1 (iii): P3 §4's range paragraph carried the same claim
   and got the same clause.
4. **Re-read, not changed.** `docs/PHYSICS_CHANNELS.md`'s row "The
   mandatory 100 % band, the term knobs and the `--b1-model` wiring"
   ("both camps also need `--x-max 0.95`: the CDKS b₁ᵈ column makes the
   topmost default cell (x = 0.955) violate the b₁/F₁ positivity check") is
   true of the default (shipped) structure functions, and the CLI still asks
   0.95 of both camps; it cites `docs/USAGE.md` 163–533, whose fingerprint
   F re-recorded (§4). The `--x-max` help's "(the frozen table; 7.99 for
   cdks on the run surface since K1) -- past the point where 1 + w_avg stays
   positive and the sampler refuses the run" speaks of the frozen table and
   of `cdks`, true as written.
5. **Not in F's remit** (each the supervisor's or already filed): K1's
   "Why" for the deuteron's top row (the physics skeptic's M-3; the K1
   notes of 2026-12-07, item 3); the deuteron F₁ with Fermi motion inside
   the convolution (the ruling of 2026-11-23; P3 §5 item 6); a cross-cell
   memo for the ×1.80 build time (the K1 (c) note of 2026-12-07, item 2;
   P3 §5 item 1).
