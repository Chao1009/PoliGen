<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Run 2026-11-17 — phase P2: what K1 leaves to re-take

Worker P2 (Opus, under the supervising session), on `claude/run-2026-10-26`
at base `0102085` (tree clean at start; code identical to phase P1's
`b2ade77`; this phase uncommitted, the supervisor commits), 2026-11-19 (the
date of every measurement below). What it implements: the supervisor's dated
rulings of 2026-11-19 in `DECISIONS.md` under **K1** (the author's decision)
and K4 — the **K1 (d) note** (the Python helper follows the run surface) and
the **second K4 note** (the report row `t5_b1_spin1_domain`) — and the
re-takes K1 itself makes stale (`K1 (2026-11-17)`). **The K1 (c) note
(K1 inside `li6-convolution`) is NOT implemented**: two of its clauses
cannot both hold in the code (§5 item 1, with both readings measured), and
the brief says to stop there and say why. **pre** = the build of `0102085`,
snapshotted before the first edit (A/B set, the N2 runs, `REPORT.json` copy,
libraries and Python package); **post** = this tree. Scripts and raw logs
are in the session scratch `run_1117/p2/` (volatile; every number a reader
needs is here).

## 0. What changed, in one paragraph

`lipolgen.shipped_inclusive_kernel(ion)` now defaults to the run surface's
reading (`b1_reference_q2=None` → `B1_REFERENCE_Q2` on a spin-1 ion, 0
elsewhere; 0 passed explicitly is still the frozen table;
`default_inclusive_kernel` keeps 0). Two report rows that build their kernel
through it moved (`t5_weighted_unweighted`, and the helicity-positivity
sub-row of `t5_delta_moment_bound`), both still PASS; the HERMES harness's
two helper kernels are now one, and none of its numbers moved. One new
report row, `t5_b1_spin1_domain` (T5), with the second K4 note's rule
verbatim: **PASS** (the identity at 2.2e−16 against 1e−12; 0 of 16 997 cells
outside the spin-1 domain), its recorded sub-rows, one figure and a bench
test; the report goes from 15 pass / 8 fail / 0 blocked to 16 / 8 / 0. The
HERMES figure's legend fits inside its axes. Stale statements of today's
default (USAGE, the benchmark README and plan, the channel ranking, the CLI
help and refusal note, the sampler's refusal message) carry dated clauses
with today's numbers. `li6-convolution` is unchanged (A1 stopped); the N2
table is the pre build's and was not re-taken on this tree (§2).

## 1. Every number or label that moved, before → after

### A1 — the K1 (c) note: stopped (what it would move, measured without a code change)

The note asks for b₁ᵈ(z, Q²) = b₁ᵈ,ᵗᵃᵇˡᵉ(z) F₁ᵈ(z, Q²)/F₁ᵈ(z, Q₀²) under the
integral, the convolution's own F₁ᵈ at both scales, "zero where
F₁ᵈ(z, Q₀²) ≤ 0, as (g)", and states "at Q² = Q₀² every number is the frozen
one". In `Li6ConvolutionB1` the default deuteron column (`RawCdksB1`, the
digitized CDKS Q² = 2.5 curve) is folded over its own support up to
z = 1.59 (`b1_d_x_max_` = `kB1CdksQ2p5().x_max()`), while the convolution's
F₁ᵈ (`f1_d_`, CDKS Eq. (22) on the free-nucleon F₂) returns exactly 0 for
z ≥ 1 at every Q². On z ∈ [1, 1.59] the two clauses contradict each other:
(a) the zero rule drops that strip at every Q², Q₀² included, so the Q₀²
numbers are NOT the frozen ones; (b) keeping the frozen column there keeps
Q₀² exact but leaves that strip un-scaled at every other Q². Which one is
the note's is the supervisor's to rule; nothing was changed.

What the strip is worth (`scripts/zge1.py`, the default object, Q² = 2.5,
the share of the total b₁ from z ≥ 1): below 1e−6 relative for x ≤ 0.7,
3e−4 at x = 0.8, 5.1e−3 at 0.871, 1.40e−2 at 0.9, 5.41e−2 at 0.955 (the
bindings' own `deuteron_b1_x_max` docstring: "cutting at x/y = 1 drops 5 %
of term (1) at x = 0.95").

N1 under both readings, computed in Python on the unchanged library with
`LightConeDensities.convolve` (the same quadrature `terms()` calls; the
Python replication of the frozen embedded-S and CG terms equals the C++ ones
to 0.0 relative at all 64 points), total b₁ as a factor of the frozen total
(dd_d and dd_a unchanged by construction). CT18NLO-fed object
(`Li6ConvolutionOptions.unpol` = the shipped CT18NLO):

| x | Q² = 2.5 (a) / (b) | 10 | 100 | 1000 |
|---|---|---|---|---|
| 0.05 | 1 / 1 | ×1.0460 / ×1.0460 | ×1.0518 / ×1.0518 | ×1.0480 / ×1.0480 |
| 0.1 | 1 / 1 | ×1.0442 / same | ×0.7430 / same | ×0.8882 / same |
| 0.2 | 1 / 1 | ×0.8984 / same | ×0.8236 / same | ×0.7316 / same |
| 0.3 | 1 / 1 | ×0.7880 / same | ×0.6230 / same | ×0.4903 / same |
| 0.5 | 1 − 1e−6 / 1 | ×0.7321 / same | ×0.6275 / same | ×0.5695 / same |
| 0.7 | 1 − 1.4e−6 / 1 | ×0.5131 / same | ×0.3173 / same | ×0.2360 / same |
| 0.871 | ×0.9951 / 1 | ×0.3770 / ×0.3823 | ×0.1740 / ×0.1794 | ×0.1089 / ×0.1144 |
| 0.955 | ×0.9464 / 1 | ×0.2728 / ×0.3294 | ×0.0978 / ×0.1555 | ×0.0527 / ×0.1106 |

("same" = (b) equals (a) to the printed digits.) On the default object
(ToyF2) the same pattern, milder: x = 0.7 ×0.7282 / ×0.6907 / ×0.7130 at
Q² = 10 / 100 / 1000; x = 0.955 at Q² = 2.5 ×0.9457 (a) / 1 (b), at 100
×0.4990 (a) / ×0.5551 (b). The four terms per point are in the scratch
(`n1_readings.json`, `n1_readings_hix.json`); e.g. CT18NLO, x = 0.3,
Q² = 100: s −1.4989e−4 → −1.0199e−4, cg −2.9447e−7 → −2.0024e−7, dd_d
+1.5340e−5, dd_a +7.5569e−6, total −1.272866e−4 → −7.929690e−5. So the note
is a large move of every `li6-convolution` number away from 2.5 GeV² (the
embedded-S term dominates, as P1 found), and the two readings differ only
at x ≳ 0.8 — but there by up to a factor 2 at x = 0.955.

N3–N5 test the implementation and were not taken (no code changed). N2 was
taken pre and post on the unchanged backend; it is the table Part C states
today's `--x-max` from:

### N2 — the band rows on runs (`--channel inclusive --isotope 6Li --plan tensor-thirds --config 1`, 300 events, seed 11)

`scripts/n2_runs.sh`; the toy column is the pre-D7 pair (`--unpol-sf toy
--pol-sf toy --b1-unpol toy`), because `--b1-unpol toy` under the shipped
CT18NLO is refused by `validate()` (it would mislabel the shared object).
Window-level tensor asymmetry (σ_last − σ_first)/(σ_last + σ_first), measured
on the pre build (not re-taken on this tree: §2):

| model | band | x_max 1.0 | 0.95 | 0.9 | 0.85 |
|---|---|---|---|---|---|
| `li6-convolution --b1-unpol ct18nlo` | 0 / 1 / 2 | refused (CLI pre-flight, all three) | 5.9e−17 / 1.025835e−5 / **refused** (x = 0.871) | 5.9e−17 / 1.025835e−5 / **refused** (x = 0.871) | 5.9e−17 / 1.012450e−5 / 2.024894e−5 |
| `li6-convolution`, toy pair | 0 / 1 / 2 | refused (pre-flight) | 9.8e−17 / 1.064777e−5 / 2.129546e−5 | same | 0 / 1.053172e−5 / 2.106336e−5 |
| `cdks` (run surface, K1) | 0 / 1 / 2 | refused (pre-flight; the sampler too: 1 + w_avg = −1.559 at band 1, −4.118 at band 2, x = 0.955) | 5.9e−17 / 7.060243e−6 / 1.412045e−5 | same | 5.9e−17 / 7.014594e−6 / 1.402916e−5 |

So the band's ×2 row needs `--x-max 0.85` on `li6-convolution --b1-unpol
ct18nlo` and builds at 0.95 on `cdks` (K1, as P1's M10 found) and on the
toy pair; nothing builds at 1.0.

### A2 — the K1 (d) note: the helper's default, and the rows that moved

`lipolgen.shipped_inclusive_kernel(ion, b1_transfer=None,
b1_reference_q2=None)`: None → `B1_REFERENCE_Q2` = 2.5 where `ion.spin` is 1
(the `kernel_fills_rank2` test: 6Li, d), 0 elsewhere (7Li: the kernel
refuses a positive value off spin 1); an explicit value is passed as given.
Asserted: the helper's kernel equals the default `Pipeline`'s own in f₁, g₁,
b₁, b₂ bit for bit at the new row's 30 (x, Q²) points on d and ⁶Li
(`test_bench_t5_b1_spin1_domain.py::test_the_helper_builds_the_run_kernel`).

Every caller in `validation/`, `examples/`, `python/` (grep of
`shipped_inclusive_kernel`):

| caller | carries the run's b₁ now? | moved? |
|---|---|---|
| `validation/benchmarks/t2_hermes_b1_table2.py` `measure()` | yes; `shipped` and `run_k` are now ONE kernel (`run_k = shipped`, dated clause; after line 160 only) | no: its `shipped` was read for F₂ / F₁ only, which K1 does not touch; the report row unchanged |
| `validation/benchmarks/t5_weighted_unweighted.py` `physics_point()` | yes | **yes** (below) |
| `validation/benchmarks/t5_delta_moment_bound.py` (the shipped kernel) | yes | the M₂ headline (Δ only) no; the `helicity_positivity[shipped kernel]` sub-row **yes** (below) |
| `examples/`, `python/lipolgen/` | no caller | — |
| tests: `test_d7_shipped_kernel.py` fixture | the six-point pins are the frozen table's: `b1_reference_q2=0.0` passed explicitly | no |
| `test_k1_b1_ratio.py` | `test_the_constant_and_the_default` re-taken (2.5 on 6Li, 0 on 7Li, `default_inclusive_kernel` 0); `test_zero_is_the_frozen_table_bit_for_bit` passes 0 explicitly for its frozen caller kernel | — |
| `test_bench_t5_delta_bound.py` `test_s2_…`, `test_toy_moment_…` | read Δ only | no |
| `test_j1_deuteron_b1.py` | calls only (the transfer refusal) | no |

Moved (report `--compare`, 2 rows; statuses unchanged):

| row | quantity | before → after |
|---|---|---|
| `t5_weighted_unweighted` (PASS) | N unweighted | 2714846 → 2714807 |
| | σ_U [pb] | 79.848412 → 79.847265 |
| | σ_W [pb] | 79.823731 → 79.822596 |
| | err_W | 0.0488548 → 0.0488541 |
| | pull | +0.3586 → +0.3585 (printed +0.359 → +0.358) |
| | exact σ_cat [pb] | 79.823529 → 79.822384 |
| | rate shift / null pull | 1.65641e−2 → 1.65495e−2 / 19.42 → 19.4077 |
| | σ_unpol | 78.522871 (unchanged) |
| `t5_delta_moment_bound`, sub-row `helicity_positivity[shipped kernel]` (PASS, in the verdict) | min W | 0.9078057355 → 0.9521144328 (still at x = 0.9, Q² = 10, y = 0.95, θ_S = 90°, φ′ = 90°, m = 0) |
| | A_T range | [−0.1843884338, 0.09219426454] → [−0.09577103909, 0.04788556716] (inside [−2, 1]) |

The A_T range halves because the sub-row's top x rows read b₁ where K1's
factor is 0.08–0.34 (P1's M2).

### Part B — the row `t5_b1_spin1_domain` (new; T5)

The rule, the second K4 note's (quoted from `DECISIONS.md`, the supervisor's
choice): "PASS iff (i) on the run-surface kernels of d and ⁶Li the
unconfined b₁/F₁ at x = 0.1, 0.3, 0.5, 0.7, 0.871, 0.955 is the same at
Q² = 10, 100, 733.6 and 1897 GeV² as at 2.5 GeV² to 1e−12 relative (the
tolerance phase P1's brief declared before its values), and (ii) on every
cell of the three default windows, for both ions, the run kernel's b₁ lies
inside −(3/2) F₁ ≤ b₁ ≤ 3 (F₁ − |g₁|) — the domain itself, no tolerance.
Part (ii) is declared AFTER P1's M5 and M6 were seen …, and the row's label
says so." The harness takes the run kernel as the default `Pipeline`'s own
and the bound in the confinement's own spelling (`3.0 * (f1 - |g1|)`), so a
confined cell sits exactly on it.

| part | result |
|---|---|
| (i) identity, 48 points | max relative deviation **2.2e−16** on d and on ⁶Li (≤ 1e−12) |
| (ii) d, configs 0 / 1 / 2 | 0 of 1950 / 3053 / 3498 cells outside; max b₁/F₁ 0.2592 (the bound), max \|g₁\|/F₁ + b₁/(3F₁) = 1.0 (on the bound) |
| (ii) ⁶Li | 0 of 1947 / 3051 / 3498; max b₁/F₁ 0.17824, min −0.004739, max joint 0.34208 |
| **status** | **PASS** |

Recorded beside it (in_verdict false): the frozen table on the same cells —
⁶Li 0 / 3 / 3 cells outside (x = 0.955; 2.372e−11 / 2.712e−11 of the rate),
max b₁/F₁ 1.776 / 2.290 / 2.290; the deuteron's unconfined max 5.422 /
6.993 / 6.993 (x = 0.955), 40 / 59 / 59 cells outside before its
confinement (x = 0.871 and 0.955), 0 after; the deuteron's confinement under
K1: `b1_clipped_rate_fraction` 1.6772930437472272e−9 / 1.658098263036864e−9
/ 1.563173218263271e−9 on 15 / 24 / 24 cells (x = 0.955, all upper), my
recount equal to 1e−15, max unconfined b₁/F₁ 0.5442; the reference-scale
price at x = 0.955: b₁/F₁ = 0.4023 / 0.5442 / 0.8189 (d) and 0.1318 /
0.1782 / 0.2682 (⁶Li) for Q₀² = 1.677025 (the grid floor) / 2.5 / 4.69, i.e.
×0.7393 / 1 / ×1.5047. Every number reproduces P1's M1, M5, M6, M7. Runtime
≈ 14 s, so not opt-in. Figure `docs/benchmarking/figures/t5_b1_spin1_domain.png`:
b₁/F₁ (unconfined) against Q² at x = 0.871 and 0.955, d | ⁶Li, K1 solid,
the frozen table dashed, the bound 3(1 − |g₁|/F₁) dotted; the legend in the
deuteron panel's empty lower right (looked at). Test
`python/tests/test_bench_t5_b1_spin1_domain.py` (9 cases: the rule's
constants, (i), (ii), the verdict from the rule, the recorded sub-rows
pinned, the helper = the run kernel, the figure). Registered by its file
name (make_report discovers `t[1-6]_*.py`); a row appended to
`validation/benchmarks/README.md`'s tier table. No census count pins the
number of rows, so none was re-pinned.

The HERMES figure (`t2_hermes_b1_table2.py::plot`, after line 160): legend
entries shortened ("Miller x0.5, shipped (K1)", "b1 = 0 (null)", "<Q2> <
grid floor …", "Miller x0.5, frozen (until K1)", the "in" suffix dropped —
the legend's title says "bins within tolerance") and its font 7 → 6.6; it
now sits inside the axes and no longer covers the y label or the lowest tick
(looked at). No number moved.

### Part C — the stale statements

Changed (each a dated clause on the same line, the old number kept as was;
line-neutral):

| file | what | before → after |
|---|---|---|
| `docs/USAGE.md` §2 (the J1-note paragraph) | the deuteron's confinement share | 4.792e−7 / 3.871e−7 / 3.536e−7, 40 / 59 / 59 cells, unconfined 5.42 → 1.677e−9 / 1.658e−9 / 1.563e−9, 15 / 24 / 24 cells at x = 0.955, 0.5442 (P1 M5; the new row); the J5 brackets and V's 0.558 … 0.2592 said to be the frozen table's |
| USAGE §2a (the K1 paragraph) | the helper "keeps the frozen table" | the K1 (d) note clause: default 2.5 on spin 1 |
| USAGE §2a "The top x cell" | "no Q² evolution", 51.87 | cdks on the run surface 7.994 (still refused at 1.0, 1 + w_avg −1.559); Miller 1.156 → 0.1782 on the run surface |
| USAGE §2b (backends) | the toy pair is the pre-D7 default bit for bit | with `--b1-ref-q2 0` only (P1 M9) |
| USAGE §7c | 69 knobs; 65 bare | 70 (`lipolgen-run` and `lg.run()`), 66 bare; the banner example's note: 70 knobs, read (17), the new banner line (measured on its own command) |
| USAGE §8 (throughput, J9) | — | the clause below |
| USAGE "Three more recipes change at the default" | the band's ×2 row needs 0.85; `--inclusive-b1` needs 0.95 | N2: 0.95 on cdks, 0.85 on li6-convolution ct18nlo; `--inclusive-b1` builds at 1.0 (P1) |
| `python/lipolgen/cli.py` | `B1_TOP_CELL_NOTE` (the cdks / li6-convolution refusal) | + "7.99 for cdks on the run surface … since K1"; new constant `B1_TOP_CELL_B1_OVER_F1_K1` = {cdks 7.994, miller 0.1782}, pinned by a new test `test_b1_model.py::test_k1_the_top_cell_on_the_run_surface` |
| cli.py `--x-max` help | 51.87 / 42.85, Miller 1.156, `--inclusive-b1` needs 0.95, ×2 row needs 0.85 | + the run-surface 7.99 and 0.1782, `--inclusive-b1` builds at 1.0, ×2 row 0.95 on cdks |
| cli.py `--b1-band-scale` help | "×2 at --x-max 0.85, D7" | + 0.95 on cdks, 0.85 on li6-convolution ct18nlo |
| cli.py header comment of the top-cell constants | 51.87 / 42.85 / 1.156 | said to be the frozen table's |
| `src/core/sampler.cpp` refusal message | "the mandatory b1 band's x2 row needs about 0.85" | "… about 0.85 on li6-convolution with --b1-unpol ct18nlo and 0.95 on cdks since K1"; the comment above it likewise (no test pins the sentence) |
| `validation/benchmarks/README.md` | HERMES headline 5.26 / 7.31; WU numbers; helicity min W 0.9078 | 6.24 (3/6) / 8.19 (2/6), J4 2.230 / 1.491 (P1 M8); WU 79.8473 / 79.8226, +0.358; 0.9521, A_T [−0.0958, 0.0479]; the new row |
| `docs/benchmarking/BENCHMARK_PLAN.md` row 3 | measured 5.262 headline | 6.242 / 8.191 (P1 M8) |
| `docs/benchmarking/08_channel_priority.md` §3.4 | "Miller ×0.5 at 5.26 is the closest"; the A_zz price | 6.24, Miller ×1 at 5.30 now the closest; the run-level A_zz −6.599826e−4 → −6.630289e−4, toy −5.534748e−4 → −5.581584e−4, mstw / toy ratios 1.0570277 → 1.0630107, 0.8386202 → 0.8418312 (P1 §1, `test_price_defaults.py`) |
| `t5_weighted_unweighted.py` header | +1.66 % shift | + 1.65 % since the K1 (d) note |

USAGE §8: the sampler evaluates `InclusiveKernel::tables` once per grid cell
when it is built (`InclusiveSampler`'s constructor, `tables_`), never in the
event loop, so K1's one extra `NuclearF2::f1a` per `tables()` call has no
per-event cost; the §8 numbers are of the examples, which build class-level
kernels and do not read K1; P1's M11 (2 M events through `lipolgen-run`,
medians 6.38 s → 6.36 s) is quoted with its recipe. Nothing re-measured.

Left as they are, with the reason: every run record and dated note (history);
`docs/OPEN_ITEMS_SOLUTIONS.md` §10's "5.26 for shipped Miller ×0.5" (a dated
2026-09-23 measurement) and §14's J1 entry (no K1-stale number: "every
default deuteron run builds" still holds); USAGE's V-dated "today … 40 / 59
cells" clauses (dated 2026-11-17 by V; the new clause on the J1 paragraph
gives today's); `docs/PHYSICS_CHANNELS.md` (P1 updated the two rows; "both
camps need `--x-max 0.95`" still holds); the ⁶Li joint-domain sentence the
P1 record mentions — not found in a document of today's default (only in
run records); the J5 brackets (pre-K1, labelled so, not re-measured);
README.md's "`toy` the pre-D7 default" (no bit-for-bit claim).

## 2. What was verified and how

*Completed by the supervisor on 2026-11-23.* The worker was stopped by a
machine restart while it regenerated the report, its C++ suite and its
pytest already done on this tree (2026-11-19; its logs went with the session
scratch, its tallies in §4 are from its session log). Everything else below
was run by the supervisor on 2026-11-23 on the same tree, plus two edits of
the supervisor's own, named here: the bound lines of the new figure are
drawn above the solid ones (on the deuteron panel the x = 0.955 bound,
0.2592, lay hidden under the x = 0.871 K1 line at 0.255; `plot()` only, no
number moves), and the board and `DECISIONS.md` carry the ruling of
2026-11-23 on §5 item 1.

- **The helper is the run kernel.** `test_the_helper_builds_the_run_kernel`
  (f₁, g₁, b₁, b₂ bit for bit at the row's 30 points, d and ⁶Li); by hand:
  `shipped_inclusive_kernel(li6()).b1_reference_q2` = 2.5, on `li7()` 0.0,
  `default_inclusive_kernel(li6())` 0.0.
- **The report.** `make_report.py --all --plots --compare` against the
  committed `REPORT.json` of `0102085`: 3 changes, the ones §1 lists —
  NEW `t5_b1_spin1_domain` PASS; `t5_weighted_unweighted` (79.8484 →
  79.8473 pb, pull +0.359 → +0.358); `t5_delta_moment_bound` through its
  sub-row `helicity_positivity[shipped kernel]` (w_min 0.907806 → 0.952114,
  a_t_min −0.184388 → −0.095771, a_t_max 0.0921943 → 0.0478856). No other
  row moved, the HERMES row included. 16 pass / 8 fail / 0 blocked;
  `--check` OK.
- **A/B on the run list** (`ab_runs.sh`: 22 CLI runs over every channel, six
  examples, 24 inclusive-d and 24 inclusive-⁶Li plan × config runs). Pre = an
  out-of-tree build of `git archive 0102085` (0 warnings), post = this tree:
  exit codes identical (only `inc6_hul` exits 1, the A17 refusal), 69 npz
  (arrays, `meta`, knob rows) and 75 HepMC3 files identical.
- **The N2 matrix** (36 runs, §1) on the same two builds: NOT re-run on this tree. The worker took it on the pre
  build only (2026-11-19). The supervisor's run of it on both builds
  (2026-11-23) was stopped by the system for low memory — other sessions'
  jobs share the machine — after 25 of the 36 pre runs and before any post
  run, and was not restarted. That this tree gives §1's table is therefore
  an inference, not a measurement: no code those runs execute changed (the
  C++ diff is the sampler's refusal message and a comment; the Python diff
  is help text, one clause of the CLI's refusal sentence and the helper,
  which a run does not call), and the 76 runs of the A/B list are identical.
  Phase P3 takes the matrix on its base before its first edit and says
  whether any entry differs from §1's.
- **Figures.** The new one and the HERMES one looked at (legends inside the
  axes, over no data, tick label or axis label). 18 other figures differed
  from the committed ones in the footer stamp alone (pixel diff outside the
  last 30 rows: none) and were restored.
- **Line-neutrality.** `git diff --numstat`: +n/−n on every pre-existing
  file except `python/tests/test_b1_model.py` (+18, one test at its end)
  and `validation/benchmarks/README.md` (+4/−3: the new row after the last
  row of its table, below every cited line). The HERMES harness's hunks
  start at its line 244; `docs/HEPMC3_CONVENTION.md` sha256 `2727952a…`
  unchanged; `validation/reference/` untouched. One cited range block
  re-recorded by the worker (USAGE's 163–533, which gained same-line
  clauses); `--audit-ranges` 0 REFUSED.

## 3. Files

`python/lipolgen/__init__.py` (the helper), `cli.py` (help, note, one
constant); `src/core/sampler.cpp` (the message and a comment);
`validation/benchmarks/t5_b1_spin1_domain.py` (new),
`t2_hermes_b1_table2.py` (after line 160: one kernel; the legend),
`t5_weighted_unweighted.py` (header), `README.md`;
`validation/physics_channels_ranges.json` (USAGE §2a's fingerprint);
`python/tests/test_bench_t5_b1_spin1_domain.py` (new), `test_b1_model.py`
(one test appended), `test_bench_t5_closures.py`,
`test_bench_t5_delta_bound.py`, `test_d7_shipped_kernel.py`,
`test_k1_b1_ratio.py`; `docs/USAGE.md`, `docs/benchmarking/BENCHMARK_PLAN.md`,
`08_channel_priority.md`, `REPORT.json`, `REPORT.md`,
`figures/t2_hermes_b1_table2.png`, `figures/t5_b1_spin1_domain.png` (new);
this record; the P2 row of `STATUS.md`. No C++ header, no core source but
the sampler's string, no binding changed. By the supervisor on 2026-11-23:
`plot()` of the new harness (the bound lines above the solid ones) and its
figure, §2 and §4 of this record and the dated clauses in §0, §1 and §5,
`DECISIONS.md` (the K1 (c) note of 2026-11-23) and the board (P1's commit,
the P2 row, a P3 row).

## 4. Gates (final tree)

| gate | result | by, when |
|---|---|---|
| build | `cmake --build build -j2` exit 0; up to date on 2026-11-23. The one C++ change (a message and a comment in `sampler.cpp`) compiled without a warning in the out-of-tree LHAPDF-off build below | worker 2026-11-19; supervisor |
| `./build/lipolgen_tests` | 442 cases / 17 245 521 assertions, 0 failed, 587 s | worker, 2026-11-19 |
| pytest, six parts | A 362 passed / 4 skipped (223 s); B 138 / 1 (126 s); C 188 (98 s); D 256 / 90 (437 s); E 284 / 61 (315 s); F 356 (341 s); sum **1584 passed / 156 skipped**, 0 failed (1574 at `b2ade77`: + the new row's 9 and one in `test_b1_model.py`) | worker, 2026-11-19 |
| report | `--compare`: 3 changes, all listed in §1 and §2; 16 pass / 8 fail / 0 blocked (165 s); `--check` OK | supervisor, 2026-11-23 |
| bench subset | 382 passed / 1 skipped (570 s; 373 at `b2ade77`: + the new row's 9) | supervisor |
| A/B, the run list | 76 runs: exits identical; 69 npz and 75 HepMC3 identical | supervisor |
| A/B, the N2 matrix | not run on this tree (§2: stopped by the system for low memory; not restarted) | supervisor |
| LHAPDF-off build, out of tree | 0 warnings (build 165 s); 423 cases / 17 244 124 assertions, 0 failed (425 s) | supervisor |
| citations | strict 1243 references / 95 ranges / 7 external / 0 broken / 24 allow-listed; `--records-only` 1432 citations in 104 records, 0 broken; `--audit-ranges` 209, 0 REFUSED | supervisor |
| SPDX; doc-link; `git diff --check` | 137 files (136 + the new harness); 112 passed; clean | supervisor |
| `docs/HEPMC3_CONVENTION.md` | sha256 `2727952ae5a24ec59ca5f6eaf81a159d65517ab2ab0fd3a8c230f36634964eb8`, unchanged | supervisor |

Not re-run after the restart: the C++ suite and the six pytest parts (the
tree's sources and tests are as the worker ran them; what the supervisor
changed afterwards is `plot()` of the new harness, this record, the board
and `DECISIONS.md`, after which the new row's test file, the report check,
the doc-link gate and the citation gates were run again). Phase P3 runs the
full set on its final tree.

## 5. Open points

1. **The K1 (c) note cannot be implemented as written** (§1 A1): its zero
   rule and its "at Q₀² every number is the frozen one" contradict each
   other on z ∈ [1, 1.59], where the digitized column has support and the
   convolution's own F₁ᵈ is 0. Reading (a), the zero rule, moves the Q₀²
   numbers by up to −5.4 % (x = 0.955; below 2e−6 for x ≤ 0.7) and is the
   positivity-consistent one (with F₁ᵈ = 0 the domain forces b₁ᵈ = 0 at every
   Q²); reading (b) keeps Q₀² and the published band tables' scale exact but
   leaves the z ≥ 1 strip frozen, which at x = 0.955 is a factor up to 2 on
   the K1 total. Recommendation, if asked: (a), with the "at Q₀²" sentence
   read as holding for z < 1 — it is the same rule (g) applies to the
   kernel, and the class level (option off) and the published tables are
   untouched either way. The ruling is the supervisor's; the implementation
   is then the brief's A1 as written (N1–N5 to be taken; N2's pre table
   above is already measured). *Supervisor, 2026-11-23: ruled — reading
   (a), the rule as written, with the sentence about Q₀² corrected
   (`DECISIONS.md`, the K1 (c) note of 2026-11-23, declared after the table
   above was seen, as it says); implemented in phase P3.*
2. With A1 stopped, `li6-convolution` still folds the frozen CDKS column in
   its embedded-S and CG terms (P1 §5 item 1 unchanged), and
   `b1_reference_q2_is_read` stays false there.
3. HepMC3 provenance of K1 (the first K4 note's item 5): unchanged.
4. The `t5_weighted_unweighted` header and README describe its point as "the
   shipped defaults" — true again since the helper follows the run surface.
