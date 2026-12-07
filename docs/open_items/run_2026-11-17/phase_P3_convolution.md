<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Run 2026-11-17 — phase P3: K1 inside `li6-convolution`

Worker P3 (Opus, under the supervising session), on `claude/run-2026-10-26`
at base `714dd06` (tree clean at start; this phase uncommitted, the
supervisor commits). Started 2026-11-23 (the N2 matrix on the base), stopped
by the usage limit, resumed 2026-11-24 (the implementation, N1–N4, N5 runs 1
and 2, N6: that date unless a number says otherwise), stopped again by the
usage limit, resumed and finished 2026-12-07 (N5 run 3, the gates of §4). What it implements: the supervisor's dated rulings under
**K1** (the author's decision) in `DECISIONS.md` — the **K1 (c) note
(2026-11-19)** as ruled by the **K1 (c) note (2026-11-23)**: on the run
surface the opt-in `li6-convolution` backend reads its embedded deuteron's
digitized CDKS column as b₁ᵈ(z, Q₀²) · F₁ᵈ(z, Q²)/F₁ᵈ(z, Q₀²) under the
integral, zero where F₁ᵈ(z, Q₀²) ≤ 0 (all z ≥ 1). Both notes are the
SUPERVISOR's; they are implemented as written. Dated comments of this phase:
`K1 (c) note (2026-11-19, ruled 2026-11-23)`. **pre** = the base build
(`714dd06`, the N2 matrix and the Python replication taken on it before the
first edit) and `run_1117/pre_build` (an out-of-tree build of `0102085`,
byte-identical to the base on the A/B list) for runs after the first edit;
**post** = this tree. Scripts and raw logs are in the session scratch
`run_1117/p3/` (volatile; every number a reader needs is here).

## 0. What changed, in one paragraph

`Li6ConvolutionB1` gained one option, `Li6ConvolutionOptions::
deuteron_b1_reference_q2` (default 0 = the frozen column: every class-level
object, the report rows and the band tables are bit for bit as they were);
with Q₀² > 0 every fold of the embedded deuteron's column — the embedded-S
term, the CG D-wave term and its two remainders — uses b₁ᵈ(z, Q₀²) ·
F₁ᵈ(z, Q²)/F₁ᵈ(z, Q₀²) with the object's own F₁ᵈ, zero where F₁ᵈ(z, Q₀²) ≤ 0
(all z ≥ 1), on the same quadrature grid. The run surface hands
`--b1-ref-q2` (default 2.5) to it on `--b1-model li6-convolution` and keeps
the kernel's own K1 option at 0 there; the knob is now read on that model
(`meta`, knob row, banner, `rank2_input`; `validate()` checks the value
against the grid of the F₁ the convolution folds). Measured: the C++ object
agrees with an independent Python replication to 2.2e−16; at Q₀² it costs
−4.9e−3 of b₁ at x = 0.871 and −5.4e−2 at 0.955 (the strip above z = 1);
the CLI's top cell b₁/F₁ 42.85 → 3.60; on runs the window tensor asymmetry
moves ×0.87–0.93 at band 1 and the band's ×2 row on `--b1-unpol ct18nlo` now
builds at `--x-max` 0.95 (was refused there); `--b1-ref-q2 0` reproduces the
pre-phase runs byte for byte; the 76-run A/B list is unchanged except one
knob-row reason on 17 not-read runs; the price table's r1998 ratio on this
path ×0.96803 → ×0.94627. A run of this model builds ×1.80 slower (×2.70
before the within-call memo the brief allows) — above the brief's 1.5,
reported, nothing more built. Four Python and one C++ pin re-taken, two
tests given the frozen reading explicitly, T19, 12 Python cases and one
knob-provenance cell added; gates green (§4).

## 1. Every number or label that moved, before → after

Recipes (session scratch `run_1117/p3/scripts/`): `n1.py` + `n1_compare.py`
(N1, N1b), `n1c.py`, `n1d.py`, `n2_runs.sh` + `n2_table.py` (N2, N3),
`ab_runs.sh` + `ab_compare.py` (N4), `n5/n5.sh` and `n5/n5b.sh` (N5),
`validation/price_defaults.py --families li6-incl-r` (N6).

### N1 — the four terms and the total, frozen → K1 (`Li6ConvolutionB1`, option off → `deuteron_b1_reference_q2 = 2.5`)

C++ on this tree; the Python replication of reading (a) (the K1 (c) note as
ruled: `densities().convolve` of b₁ᵈ(z, Q₀²)·F₁ᵈ(z, Q²)/F₁ᵈ(z, Q₀²), zero
where F₁ᵈ(z, Q₀²) ≤ 0, on the 1.59 grid — the same recipe as P2's
`n1_readings_python.py`, extended to x = 0.8 … 0.955) run on the **pre**
library's class-level objects. **Largest |C++ / Python − 1| over the S, CG
and total entries: 2.2e−16** on both objects (the S and CG entries agree
exactly; the total differs by the order of the four-term sum). The frozen
terms of this tree (option off) equal the pre library's bit for bit at all
80 points, and **`b1_alpha_d_dwave_d`, `b1_alpha_d_dwave_alpha` are bit for
bit unchanged** by the option at all 80 points, both objects. Total b₁,
frozen → K1 (× the factor); the S term carries the move (CG is 1/10 of a
D-wave fold of the same column and moves alike):

CT18NLO-fed object (`Li6ConvolutionOptions.unpol` = the shipped CT18NLO, the
run surface's `--b1-unpol ct18nlo`):

| x | Q² = 2.5 | 10 | 100 | 1000 |
|---|---|---|---|---|
| 0.05 | 3.149518e−5 (×1.0000) | 1.096954e−4 → 1.147463e−4 (×1.0460) | 2.401588e−4 → 2.526090e−4 (×1.0518) | 3.504216e−4 → 3.672382e−4 (×1.0480) |
| 0.1 | −6.212120e−5 (×1.0000) | −2.832756e−5 → −2.957897e−5 (×1.0442) | 1.850521e−5 → 1.374890e−5 (×0.7430) | 5.365729e−5 → 4.765670e−5 (×0.8882) |
| 0.2 | −1.401582e−4 (×1.0000) | −1.232626e−4 → −1.107342e−4 (×0.8984) | −1.021333e−4 → −8.411421e−5 (×0.8236) | −8.709869e−5 → −6.372450e−5 (×0.7316) |
| 0.3 | −1.723319e−4 (×1.0000) | −1.475737e−4 → −1.162944e−4 (×0.7880) | −1.272866e−4 → −7.929690e−5 (×0.6230) | −1.159447e−4 → −5.684270e−5 (×0.4903) |
| 0.5 | 1.082253e−4 → 1.082252e−4 | 1.276240e−4 → 9.343934e−5 (×0.7321) | 1.331078e−4 → 8.352821e−5 (×0.6275) | 1.323294e−4 → 7.536452e−5 (×0.5695) |
| 0.7 | 4.387934e−4 → 4.387928e−4 | 4.207128e−4 → 2.158730e−4 (×0.5131) | 4.096084e−4 → 1.299838e−4 (×0.3173) | 4.032698e−4 → 9.515340e−5 (×0.2360) |
| 0.8 | 4.071053e−4 → 4.069996e−4 (×0.9997) | 3.799596e−4 → 1.659575e−4 (×0.4368) | 3.683458e−4 → 8.532970e−5 (×0.2317) | 3.633401e−4 → 5.720026e−5 (×0.1574) |
| 0.871 | 3.166404e−4 → 3.150903e−4 (×0.9951) | 2.927782e−4 → 1.103810e−4 (×0.3770) | 2.842401e−4 → 4.945532e−5 (×0.1740) | 2.811176e−4 → 3.060014e−5 (×0.1089) |
| 0.9 | 2.716127e−4 → 2.679045e−4 (×0.9863) | 2.516398e−4 → 8.735173e−5 (×0.3471) | 2.449663e−4 → 3.656182e−5 (×0.1493) | 2.426801e−4 → 2.171533e−5 (×0.0895) |
| 0.955 | 1.862239e−4 → 1.762467e−4 (×0.9464) | 1.761154e−4 → 4.803618e−5 (×0.2728) | 1.731332e−4 → 1.693653e−5 (×0.0978) | 1.722273e−4 → 9.069210e−6 (×0.0527) |

The four terms at two points (CT18NLO): x = 0.3, Q² = 100: S −1.498888e−4 →
−1.019934e−4, CG −2.944736e−7 → −2.002371e−7, dd_d +1.533980e−5 and dd_a
+7.556925e−6 (unchanged); x = 0.955, Q² = 100: S 1.705034e−4 → 1.461371e−5,
CG 3.361293e−7 → 2.906713e−8, dd_d 1.647530e−6, dd_a 6.462213e−7. The
default object (ToyF₂), the same pattern, milder: ×1.0342 / ×1.0567 /
×1.0559 at x = 0.05 (Q² = 10 / 100 / 1000); ×0.9303 / ×1.0057 / ×1.0945 at
0.3; ×0.7282 / ×0.6907 / ×0.7130 at 0.7; ×0.6492 / ×0.5782 / ×0.5928 at
0.871; ×0.5802 / ×0.4990 / ×0.5098 at 0.955 (the whole table in the scratch,
`n1_compare.txt`). These reproduce P2's A1 table, reading (a), to its
printed digits wherever P2 printed one.

### N1b — at Q² = Q₀² = 2.5 GeV²: K1/frozen − 1 of the total

| x | 0.5 | 0.7 | 0.8 | 0.871 | 0.9 | 0.955 |
|---|---|---|---|---|---|---|
| default object (ToyF₂) | −4.9e−8 | −1.32e−6 | −2.74e−4 | −5.09e−3 | −1.41e−2 | −5.43e−2 |
| CT18NLO-fed | −4.7e−8 | −1.24e−6 | −2.60e−4 | −4.90e−3 | −1.37e−2 | −5.36e−2 |
| the ruling of 2026-11-23 (P2's `zge1.py`, default object) | < 1e−6 (x ≤ 0.7) | < 1e−6 | 3e−4 | 5.1e−3 | 1.4e−2 | 5.4e−2 |

They agree from x = 0.8 up. At **x = 0.7 the drop is 1.3e−6 / 1.2e−6, not
below 1e−6**: the ruling's numbers come from `zge1.py`, which removes the
strip by cutting the quadrature at z = 1 (`deuteron_b1_x_max = 1.0`, another
grid), while the ruling's reading keeps the 1.59 grid and puts the zero in
the integrand, so the trapezoid's interval that straddles z = 1 loses its
upper half as well (P2's own N1 table has "1 − 1.4e−6" there on the CT18NLO
object). A 1e−6 effect either way; the documents quote this table. *K1 (c) note V/F (2026-12-07), PHYSICS-4, a correction: the cause given in this paragraph is wrong. `zge1.py` printed its shares to four decimals, and its "0.0000" at x ≤ 0.7 was read as "below 1e−6"; cutting the grid at z = 1 gives −1.38e−6 at x = 0.7 on ToyF₂, more than the implemented reading's −1.32e−6, not less; P2's "1 − 1.4e−6" and "1 − 1e−6" are ratios of 7-digit prints and support nothing. The bound "below 2e−6 for x ≤ 0.7" and this table stand (`DECISIONS.md`, the K1 notes of 2026-12-07, item 5).*

### N1c — the factor F₁ᵈ(z, Q²)/F₁ᵈ(z, 2.5) itself near the edge

| object | Q² | z = 0.9 | 0.99 | 0.999 | 0.9999 | 0.99999 |
|---|---|---|---|---|---|---|
| ToyF₂ | 1.054 (the lowest default-window cell) | 1.724 | 1.788 | 1.794 | 1.795 | 1.795 |
| | 1.677025 (the CT18NLO floor) | 1.259 | 1.282 | 1.284 | 1.284 | 1.284 |
| | 10 | 0.6115 | 0.5756 | 0.5722 | 0.5719 | 0.5718 |
| | 100 | 0.5309 | 0.4802 | 0.4755 | 0.4750 | 0.4750 |
| | 1897 | 0.5454 | 0.4907 | 0.4856 | 0.4851 | 0.4850 |
| CT18NLO | 1.054 | 2.202 | 2.709 | 2.789 | 2.733 | 2.729 |
| | 1.677025 | 1.607 | 1.942 | 1.996 | 1.955 | 1.952 |
| | 10 | 0.3118 | 0.1847 | 0.1716 | 0.1818 | 0.1826 |
| | 100 | 0.1234 | 0.04154 | 0.03563 | 0.04059 | 0.04094 |
| | 1897 | 0.06134 | 0.01276 | 0.01023 | 0.01252 | 0.01268 |

Finite everywhere; bounded by 2.79 (CT18NLO below its floor, where D7
freezes F₂ at the edge; the non-monotone last digits near z → 1 are the
grid's interpolation). Over the quadrature `convolve` actually runs (the z
values it calls, captured; S fold, n = 4001, `x_max_g` 1.59) for the cells
x = 0.871 and 0.955 at Q² = 52.4 and 1897: of 4001 points 895 (x = 0.871) /
1019 (x = 0.955) have z ≥ 1 and are zero, the largest z < 1 met is
0.99985 / 0.99969, and the largest |factor| met at Q² = 52.4 / 1897 is
0.863 / 0.928 (x = 0.871) and 0.828 / 0.887 (x = 0.955) on ToyF₂, 0.531 /
0.393 and 0.485 / 0.346 on CT18NLO (at Q² = 1897 the smallest is exactly 0,
CT18NLO's F₁ vanishing there near z = 1); **no
integrand value is non-finite** (0 of 3 × 4001 per cell). Nothing absurd, so
no guard was considered.

### N1d — b₁/F₁ of the run-surface kernel (a measurement, not a gate)

`default_inclusive_kernel(li6(), Li6Convolution, 1, 1, b1_unpol = U,
unpol_sf = U, pol_sf = P, b1_reference_q2 = 2.5 | 0)` with U, P the shipped
CT18NLO / NNPDFpol1.1 (what `--b1-model li6-convolution --b1-unpol ct18nlo`
builds); the kernel's F₁ is the same in both (checked equal), its option 0
in both (the value goes to the convolution). b₁/F₁ frozen → K1:

| x | Q² = 2.5 | 10 | 100 | 733.6 | 1897 |
|---|---|---|---|---|---|
| 0.1 | −3.737e−5 → −3.737e−5 | −1.64e−5 → −1.713e−5 | 9.947e−6 → 7.39e−6 | 2.609e−5 → 2.291e−5 | 3.208e−5 → 2.905e−5 |
| 0.3 | −4.438e−4 → −4.438e−4 | −4.389e−4 → −3.459e−4 | −4.28e−4 → −2.666e−4 | −4.328e−4 → −2.202e−4 | −4.441e−4 → −2.011e−4 |
| 0.5 | 1.087e−3 → 1.087e−3 | 1.688e−3 → 1.236e−3 | 2.305e−3 → 1.446e−3 | 2.771e−3 → 1.6e−3 | 3.007e−3 → 1.665e−3 |
| 0.7 | 0.02939 → 0.02939 | 0.04266 → 0.02189 | 0.06371 → 0.02022 | 0.08393 → 0.02057 | 0.0952 → 0.0208 |
| 0.871 | 0.3881 → 0.3862 | 0.6551 → 0.247 | 1.209 → 0.2104 | 1.838 → 0.212 | 2.212 → 0.2143 |
| 0.955 | 7.118 → 6.736 | 15.26 → 4.162 | 36.58 → 3.579 | 65.62 → 3.727 | 84.52 → 3.829 |

So the frozen column's growth with Q² at high x (×12 from 2.5 to 1897 at
x = 0.955) becomes a near-plateau (×0.57), but b₁/F₁ is **not**
Q²-independent (×0.53 at x = 0.955 from 2.5 to 100, ×1.07 from 100 to 1897;
at low x it still moves through the D-wave terms) — as the note says it is
not meant to be. **The CLI's top cell** (x = 0.954993, Q² = 167.34413006):
b₁/F₁ **42.8473 → 3.5981** (`cli.B1_TOP_CELL_B1_OVER_F1_K1["li6-convolution"]`
= 3.598).

Over every cell of the three default inclusive-⁶Li windows (the default
sampler's own cells at x_max 1.0, configs 0 / 1 / 2: 1947 / 3051 / 3498),
band 1 and band 2 (×2; the band multiplies the whole b₁):

| | config 0 | config 1 | config 2 |
|---|---|---|---|
| max b₁/F₁, frozen → K1 | 65.59 → 3.726 (x 0.955, Q² 733.6) | 84.47 → 3.828 (x 0.955, Q² 1897) | 84.47 → 3.828 |
| min b₁/F₁, frozen → K1 | −5.03e−4 → −4.44e−4 | −5.20e−4 → −4.07e−4 | −5.29e−4 → −3.46e−4 |
| max(\|g₁\|/F₁ + b₁/(3F₁)), band 1 | 22.15 → 1.525 | 28.44 → 1.559 | 28.44 → 1.559 |
| same, band 2 | 44.01 → 2.766 | 56.59 → 2.834 | 56.59 → 2.834 |
| cells outside −(3/2)F₁ ≤ b₁ ≤ 3(F₁ − \|g₁\|), band 1 | 15 → 15 (x = 0.955) | 24 → 24 (x = 0.955) | 24 → 24 (x = 0.955) |
| same, band 2 | 38 → 15 (x = 0.871 and 0.955 → 0.955) | 57 → 24 | 57 → 24 |

K1 removes the x = 0.871 row from the band-2 count and lowers b₁/F₁ at the
top row by ×18–22, but the x = 0.955 row stays outside the spin-1 domain at
both bands (this backend is not confined, and nothing asks it to be: the
note sets no domain rule and the row `t5_b1_spin1_domain` reads the default
`miller` kernel).

**The sampler at `--x-max` 1.0** (`Pipeline` built directly from Python,
the CLI pre-flight bypassed; `--b1-unpol ct18nlo`, config 1,
`tensor-thirds`; `scripts/x10.py`): K1 band 1 **refused**, 1 + w_avg =
**−0.1517** at x = 0.955, Q² = 167.3 (the rank-2 term −1.152), 24 cells;
band 2 refused, **−1.303** (rank-2 −2.303), 24 cells. Frozen (`--b1-ref-q2
0`): band 1 −12.71 at the same cell; band 2 refused from x = 0.871 (Q² =
315.3, −0.005282), 42 cells. So the CLI pre-flight's refusal of
`li6-convolution` at x_max > 0.95 is still true of the run surface at bands
1 and 2; its sentence now carries the run-surface number (3.60) beside the
frozen 42.85 (§1 "Labels"). *K1 (c) note V/F (2026-12-07), CODE-1, a correction: this check was run on `--b1-unpol ct18nlo` only, so "the run surface at bands 1 and 2" holds on the shipped `--unpol-sf` (ct18nlo), on mstw, on `cdks` and at `--b1-ref-q2 0`; on `--unpol-sf toy` the sampler builds at 1.0 — the toy pair at band 1 (configs 0, 1, 2), toy with `--b1-unpol ct18nlo` at bands 1 and 2 — measured in verification on 2026-12-07 (the table in `phase_V_verification.md` §2, two of its rows re-taken by phase F); the pre-flight refuses them all the same (`DECISIONS.md`, the K1 notes of 2026-12-07, item 6).*

### N2 — the band rows on runs, pre → post

`n2_runs.sh` (inclusive ⁶Li, `tensor-thirds`, config 1, 300 events, seed 11;
`--b1-band-scale` 0 / 1 / 2 × `--x-max` 1.0 / 0.95 / 0.9 / 0.85; the toy
column is `--unpol-sf toy --pol-sf toy --b1-unpol toy`) + `n2_table.py`.
**Pre** on the untouched base build, before the first edit (2026-11-23):
every one of the 36 entries equals phase P2's §1 N2 table (measured there on
the `0102085` build) — exits, refusal cells and asymmetries to the printed
digits. **Post** on this tree (2026-11-24, default `--b1-ref-q2`, i.e. 2.5).
Window-level tensor asymmetry (σ_last − σ_first)/(σ_last + σ_first):

| model | band | x_max 1.0 | 0.95 | 0.9 | 0.85 |
|---|---|---|---|---|---|
| `li6-convolution --b1-unpol ct18nlo` | 0 | refused (pre-flight), pre and post | 5.9e−17 (unchanged) | same | 5.9e−17 (unchanged) |
| | 1 | refused (pre-flight) | 1.025835e−5 → **8.953926e−6** (×0.8728) | same | 1.012450e−5 → **8.930978e−6** (×0.8821) |
| | 2 | refused (pre-flight) | **refused (x = 0.871) → builds, 1.790780e−5** | same | 2.024894e−5 → **1.786190e−5** (×0.8821) |
| `li6-convolution`, toy pair | 0 | refused (pre-flight) | 9.8e−17 (unchanged) | same | 0 (unchanged) |
| | 1 | refused | 1.064777e−5 → **9.867471e−6** (×0.9267) | same | 1.053172e−5 → **9.800150e−6** (×0.9306) |
| | 2 | refused | 2.129546e−5 → **1.973488e−5** | same | 2.106336e−5 → **1.960024e−5** |
| `cdks` (run surface) | 0 / 1 / 2 | refused (pre-flight) | 5.9e−17 / 7.060243e−6 / 1.412045e−5, unchanged | same | 5.9e−17 / 7.014594e−6 / 1.402916e−5, unchanged |

So **the band's ×2 row on `li6-convolution --b1-unpol ct18nlo` now builds
at `--x-max` 0.95 (and 0.9)**, as `cdks` does since K1 and the toy pair
always did; nothing builds at 1.0 — the CLI pre-flight refuses all nine, and
for bands 1 and 2 the sampler would too (N1d: 1 + w_avg = −0.1517 / −1.303
at x = 0.955; at band 0 the sampler would build, as before this phase) *(K1 (c) note V/F (2026-12-07), CODE-1, a correction: "for bands 1 and 2 the sampler would too" is true of the `--b1-unpol ct18nlo` rows only — of the toy-pair rows the sampler builds band 1 at 1.0 since this phase and refuses band 2 (1 + w_avg = −0.898), measured in verification on 2026-12-07; N1d's dated clause)*. The
spin-blind σ_pb is unchanged in every run. File by file (`ab_compare.py
n2/pre n2/post`): the **9 `cdks` npz and HepMC3 files byte-identical** (arrays
and meta); on the 16 `li6-convolution` runs that built before and after, the
**npz arrays identical** (at 300 events no event changed cell), the meta
moved in `b1_reference_q2` (label → 2.5), `rank2_input` (+ the note's
clause), the knob rows `b1_reference_q2` (not-read → read) and `b1_model`
(its reason IS the `rank2_input` string) and, at bands 1 and 2,
`sigma_per_category_pb`; the HepMC3 files differ in their `GenCrossSection`
lines only (0 other lines differ; the 6 band-0 files identical).

### N3 — post with `--b1-ref-q2 0` against pre

`n2_runs.sh n2/post0 --b1-ref-q2 0` (the flag on all 36 runs) against
`n2/pre`. **On the 18 `li6-convolution` rows the exits are identical** (the
nine at 1.0 refused by the pre-flight; the CT18NLO ×2 row refused again at
0.95 and 0.9 at x = 0.871 — the frozen column's refusal); **on the 16 that
build, the npz arrays are identical and the 16 HepMC3 files byte-identical**;
the `meta` differs in exactly `b1_reference_q2` ("not read at b1_model =
li6-convolution" → 0.0), `rank2_input` (+ "; K1 (c) note (2026-11-19, ruled
2026-11-23): --b1-ref-q2 0, the frozen embedded-deuteron column (the reading
shipped until the note)") and the knob rows `b1_reference_q2` (not-read →
read at 0) and `b1_model` (its reason is that string). The `cdks` rows, which
read the knob since P1, become the frozen table at 0, as P1's M4 / M10
recorded (their ×2 row refused at 0.95 and 0.9; their window asymmetry back
to the pre-K1 one) — not this phase's.

### N4 — the whole A/B list

`ab_runs.sh` on this tree (76 runs: 22 CLI over every channel, 6 examples,
24 inclusive-d and 24 inclusive-⁶Li plan × config runs; none names
`li6-convolution`) against `run_1117/sup2/ab/post/` (the base's set, not
re-taken): **exits identical (only `inc6_hul` exits 1, A17); all 69 npz
array sets identical; all 75 HepMC3 files byte-identical; no `meta` key
moved.** The one difference: on the **17 runs where the knob is not read**
(`coh`, `coh_rc`, `coh_rc_dlx`, `coh_rc_fq`, `coh_vmc`, `inc7`, `t6`,
`t6_fsic`, `t6_fsin`, `t6_rc`, `t6_rc_tm`, `t7`, `t7_fsic`, `t7_fsin`, `tdp`,
`tdp_fsic`, `tdp_fsin`) the knob row `b1_reference_q2` changed in its
`reason` alone — the closing enumeration of where the knob is read gained
`li6-convolution` (§1 "Labels"); its label, status and `meta` value are
unchanged. The brief expected byte-identity throughout; this one field was
changed on purpose because the enumeration would otherwise be false.

### N5 — the price in time

`lipolgen-run --channel inclusive --isotope 6Li --b1-model li6-convolution
--b1-unpol ct18nlo --x-max 0.85 --b1-band-scale 1 --events 300 --seed 11
--quiet --npz …`, pre (`pre_build`) / post / post `--b1-ref-q2 0`
alternating, three each, on four cores shared with two other sessions'
jobs. The run's time is the build (the sampler's grid tables, one
`terms()` per cell); 300 events cost nothing beside it.

| build | runs [s] | median |
|---|---|---|
| run 1 (2026-11-24, `n5/n5.sh`, load 1.6–2.7): pre | 38.59 / 38.59 / 39.89 | 38.59 |
| post, the scaled column evaluated directly (no memo) | 104.13 / 102.61 / 108.36 | 104.13 (**×2.70**) |
| post `--b1-ref-q2 0` | 41.03 / 42.27 / 40.84 | 41.03 |
| run 2 (2026-11-24, with the within-call memo; load rose 2 → 6 during it, not used): pre / post / post 0 | 37.33, 56.06, 65.03 / 61.78, 100.34, 107.70 / 39.33, 53.78, 56.60 | pairwise post/pre 1.66 / 1.79 / 1.66 |
| **run 3 (2026-12-07, this tree, the memo; `n5/n5b.sh`, wall and CPU time, load 3.0–4.1 — the other sessions on two of the four cores): pre** | wall 39.20 / 35.96 / 38.56, CPU 39.20 / 35.52 / 38.50 | **38.56** (CPU 38.50) |
| post (K1 at 2.5, the memo) | wall 69.53 / 69.47 / 69.47, CPU 69.20 / 69.05 / 69.34 | **69.47 (×1.80)** (CPU 69.20, ×1.80) |
| post `--b1-ref-q2 0` | wall 37.70 / 38.46 / 39.43, CPU 37.50 / 38.39 / 39.32 | **38.46 (×0.997)** (CPU 38.39) |

**The price is ×1.80 with the memo (×2.70 without), above the brief's 1.5,
and nothing more was built**: the memo is what the brief allows (within one
`terms()` call, the S and CG folds sharing the z grid; bit for bit, T19),
and what is left is the two `f1_d_` evaluations per quadrature point of the
S fold, of which F₁ᵈ(z, Q₀²) depends on z alone and would be shared across
cells by a memo beyond one call — reported (§5), not built. `--b1-ref-q2 0`
costs what pre costs (the option-off path has no memo and no F₁ call). CPU
(user + sys) tracks the wall time to ≤ 1.3 %, so the ratios are not the
load's.

### N6 — the default-input price table

`validation/price_defaults.py` builds every row through `lipolgen.run`
(`lg.run(events, seed, **kw)`, its `_run`): **the run surface**, so a number
on the `li6-convolution` path moves. Which numbers are on that path: the
family `li6-incl-r` only (`--b1-model li6-convolution --b1-unpol ct18nlo`,
x_max 0.95, the r_source probes); the family `li6-incl` — the source of
`08_channel_priority.md` §3.4's ×1.2524 (CT18NLO) / ×1.2604 (MSTW) and of
every pin of `python/tests/test_price_defaults.py` — runs the shipped
`miller` b₁, which this phase does not touch: **no pin moves** (the test runs
`--families li6-incl` only; `li6-incl-r` has no pin). ×1.2524 / ×1.2604 are
in any case pre-D7 toy → CT18NLO / MSTW ratios (the test's own comment).
×0.9555 is the 2026-10-26 (pre-D7, toy) number of `phase_A_baseline.md` §4.
Recipe: `python3 validation/price_defaults.py --events 2000 --families
li6-incl-r --json …`, pre on the pre library (`PYTHONPATH` → `pre_build`,
2026-11-24, 381.1 s), post on this tree (2026-11-24, 678.6 s; both logs
complete, `n6/{pre,post}.{log,json}`):

| quantity (li6-incl-r, N = 2000, seed 20261026) | pre | post |
|---|---|---|
| A_zz, r_source unset (band 1, x_max 0.95) | −2.279640e−5 | **−1.989767e−5** (×0.8728) |
| A_zz, r1998 | −2.206754e−5 | **−1.882857e−5** |
| ratio r1998 / unset | ×0.96803 | **×0.94627** |
| band 2 (x_max 0.85): unset / r1998, ratio | −4.4997939e−5 / −4.3535723e−5, 0.967505 | −3.9693353e−5 / −3.7547300e−5, **0.945934** |
| `--b1-unpol mstw`: unset / r1998, ratio | −2.3895870e−5 / −2.2984322e−5, 0.961853 | −2.1086923e−5 / −1.9782957e−5, **0.938162** |
| σ [pb] unset / r1998 | 496334.1551 / 493361.1624 (×0.99401) | unchanged |
| A₂(S1…S4), unset | −6.521829e−4 / −5.317998e−4 / −7.146791e−4 / −6.634887e−4 | −6.521830e−4 / −5.318002e−4 / −7.146791e−4 / −6.634885e−4 (≤ 8e−7 relative: through the cell weights 1 + w_avg) |
| A₂ ratios r1998 / unset | ×0.85337 / 0.84835 / 0.92240 / 1.04225 | unchanged |
| A₂ li6-convolution / miller (x_max 0.95) | 1.000141 / 1.000100 / 1.000220 / 1.000200 | 1.000141 / 1.000101 / 1.000220 / 1.000199 |
| band 0; the function-level points (USAGE, README) | zero on both; reproduced | unchanged |

The window-level A_zz ratio post/pre (×0.8728) is N2's band-1 ratio at
0.95 to its digits. `08_channel_priority.md` §3.4 carries the dated clause
(×0.96803 → ×0.94627, with the band-2 and MSTW ratios). The committed figure
`docs/benchmarking/figures/price_defaults.png` (drawn at D7, 2026-11-03, not
re-drawn by P1, P2 or this phase; the brief: no new figure) plots the
r1998 marker from this family: it is the D7 drawing, not re-drawn (§5).

### The uses of `b1_d_` / `deuteron_b1()`, one by one

| use | what it does now | why |
|---|---|---|
| `Li6ConvolutionB1::terms` — the embedded-S fold and the CG fold | read the column through `b1_d_folded(z, Q²)`: off → `b1_d_->b1(z, Q², 0)` (bit for bit the old lambda), on → the note's scaled column | the two terms the note names |
| `b1_cg_dwave_p2_remainder`, `b1_cg_dwave_p4_remainder` | through `b1_d_folded` too (one fold each, no memo) | "scaled alike": they are the same CG D-wave fold with the P₂ / P₄ density, reported beside term (3) (T14); a remainder of a different column than the term it is the remainder of would not be one |
| `b1_alpha_d_dwave_d / _alpha`, `b1_alpha_d_sd / _dd` | unchanged — they fold `f1_d_` / `f1_alpha_` at the running Q², never `b1_d_` | the note: already at the running scale |
| `deuteron_b1()` (C++ accessor, the binding) | unchanged: returns the column itself, unscaled, whatever the option (T19 checks it equals the option-off object's) | it names the CAMP the object convolves (T5b reads its support); the reading is the new accessor `deuteron_b1_reference_q2()` (bound) |
| `close_kumano_integral` | follows the option through `b1()`: on the option-on default object ∫₀.₀₁¹·² b₁ dx at Q² = 2.5 is 1.458804e−4 → 1.346712e−4 (×0.9232: the strip above z = 1 feeds b₁(⁶Li) at x ≳ 0.8 and all of x > 1); its one caller, `validation/b1_li6_table.py`, builds class-level objects (option off) and is unchanged | it is a REPORTED integral of this object's own b₁ |
| `banded()` | copies the whole object, `opt_` included, so the option is kept (T19: `banded(2)` = 2 × b₁ bit for bit and reports 2.5) | the band multiplies the whole b₁ of the same reading |
| the constructor | refuses a negative or non-finite value (T19: −1, NaN, +inf); `b1_d_x_max_` (1.59 for the raw column) unchanged — the zero is in the integrand, not in the limits | "the same quadrature grid" |
| `default_inclusive_kernel`, `Li6Convolution` branch | `o.deuteron_b1_reference_q2 = b1_reference_q2`, then `opt.b1_reference_q2 = 0` on the kernel; the throw of P1 on a positive value removed; the factory default stays 0 (class level) | one reading, once (T19 and `test_k1_note_the_factory_hands_it_to_the_object`: the kernel's b₁ equals the option-on object's bit for bit, its option is 0) |
| `python/bindings.cpp` | `Li6ConvolutionOptions.deuteron_b1_reference_q2` (read-write), `Li6ConvolutionB1.deuteron_b1_reference_q2()` | where the options are bound |

**The within-call memo (N5).** In `terms()` the S fold records each (z,
column) it evaluates and the CG fold — same densities, x, `b1_d_x_max_` and
n, hence the same z grid — replays them; a z that does not match is
evaluated directly; with the option off there is no memo at all. The values
are `b1_d_folded`'s: T19 checks S and CG equal, bit for bit, a direct
`densities().convolve` of the formula at 60 (x, Q²) points on each object.

### Labels, refusals, the knob row (run surface, `--b1-model li6-convolution`)

- `b1_reference_q2_is_read`: true on inclusive ⁶Li at `li6-convolution`
  (was false). `meta["b1_reference_q2"]`: "not read at b1_model =
  li6-convolution" → **2.5** (0.0 at `--b1-ref-q2 0`).
- Knob row `b1_reference_q2`: not-read → **read**, its reason "the reference
  scale Q0^2 [GeV2] at which the li6-convolution backend reads its EMBEDDED
  deuteron's digitized CDKS b1 column (K1 (c) note, 2026-11-19, ruled
  2026-11-23; …): under the integral, at the folded argument z, b1_d(z, Q2) =
  b1_d(z, Q0^2) F1_d(z, Q2) / F1_d(z, Q0^2) with the convolution's OWN
  per-nucleon F1_d (the --b1-unpol backend's …) at both scales, ZERO on z >= 1
  … NOT Q2-independent …; 0 = the frozen column -- here b1_model =
  li6-convolution on 6Li". On `miller` / `cdks` the read reason is unchanged.
  **Where the knob is not read** (coherent, ⁷Li, the tags without
  `--inclusive-b1`, a caller-supplied kernel) the reason's closing
  enumeration "(b1_model = miller or cdks on the inclusive 6Li / deuteron
  kernel, --inclusive-b1 on tagged-6Li-alpha)" became false and gained "the
  embedded deuteron's column of li6-convolution on 6Li since the K1 (c) note
  of 2026-11-19 (ruled 2026-11-23)"; the LABEL (the scope clause, what `meta`
  carries) is unchanged — so those runs' knob-row reasons move (N4), nothing
  else.
- `rank2_input` on `li6-convolution`: + "; K1 (c) note (2026-11-19, ruled
  2026-11-23): the embedded deuteron's digitized CDKS b1 column is read under
  the integral as b1_d(z, Q0^2) F1_d(z, Q2)/F1_d(z, Q0^2) at Q0^2 = 2.5 GeV2,
  with the convolution's own F1_d (the --b1-unpol backend's) at both scales,
  zero on z >= 1; the alpha-d D-wave terms fold F1 at the running Q2 as before
  (--b1-ref-q2; meta b1_reference_q2)", or at 0 "…: --b1-ref-q2 0, the frozen
  embedded-deuteron column (the reading shipped until the note)".
- Banner (`lipolgen-run`): "b1 reference scale (K1 2026-11-17, --b1-ref-q2):
  li6-convolution's embedded deuteron column read under the integral at Q0^2
  = 2.5 GeV2, b1_d(z, Q0^2) F1_d(z, Q2)/F1_d(z, Q0^2) with the --b1-unpol
  F1_d, zero on z >= 1 (K1 (c) note 2026-11-19, ruled 2026-11-23)" (at 0: "0
  -- the frozen embedded-deuteron column of li6-convolution (the reading
  shipped until the K1 (c) note)"); none was printed on this model before.
- `validate()` on this model: negative / non-finite refused (as on every
  model); a positive value outside the Q² range of the grid the
  convolution folds is refused — the `--b1-unpol` object's (`[1.67702,
  1e+10] GeV2 (--b1-unpol ct18nlo, the F1 li6-convolution folds, …)`), the
  kernel's own object where `--b1-unpol` is unset; a backend with no grid
  (ToyF₂; MSTW, which reports none) accepts any positive value. Measured:
  `--unpol-sf toy --pol-sf toy --b1-unpol ct18nlo --b1-ref-q2 1.0` is now
  refused (on `miller` the toy pair accepts 1.0: its F₁ has no grid).
- `default_inclusive_kernel(li6(), Li6Convolution, …, b1_reference_q2 =
  2.5)`: refused ("li6-convolution is refused") → **accepted**, kernel option
  0, the object's option 2.5; a negative value is refused by the object's
  constructor.
- CLI: `B1_TOP_CELL_B1_OVER_F1_K1` gains `"li6-convolution": 3.598` (N1d);
  `B1_TOP_CELL_NOTE` gains "and 3.60 for li6-convolution, which reads its
  embedded deuteron's column so under the integral since the K1 (c) note
  (2026-11-19, ruled 2026-11-23)" — the pre-flight still refuses
  `li6-convolution` (and `cdks`) at x_max > 0.95, and for bands 1 and 2 that
  is true of the run surface (N1d's sampler check) *(K1 (c) note V/F (2026-12-07), CODE-1, a correction: on the shipped `--unpol-sf`, mstw, `cdks` and `--b1-ref-q2 0` only; on `--unpol-sf toy` `li6-convolution` builds at 1.0 — N1d's dated clause; the note now says so, the check unchanged)*. At band 0 the sampler
  would build at 1.0 (b₁ ≡ 0), and the pre-flight refuses it on both models,
  as it did before this phase — unchanged and recorded (§5).
- The sampler's refusal message: "the mandatory b1 band's x2 row needs about
  0.85 on li6-convolution with --b1-unpol ct18nlo and 0.95 on cdks since K1,
  2026-11-17" + " -- and 0.95 on li6-convolution too since the K1 (c) note,
  2026-11-19, ruled 2026-11-23" (N2 made the first half untrue).

### Tests: new, re-taken (each with `K1 (c) note (2026-11-19, ruled 2026-11-23)`), or the frozen reading passed explicitly

New:
- C++ `tests/test_b1_nuclear.cpp` **T19** "K1 (c) note (2026-11-19, ruled
  2026-11-23) -- the embedded column read as b1/F1 at Q0^2" (1820
  assertions): the option's default 0 and the accessor; `RawCdksB1` ignores
  Q² and `f1_deuteron` is 0 on z ≥ 1; on ToyF₂ and (LHAPDF builds) on the
  CT18NLO-fed object, at x = 0.05 … 0.955 × Q² = 2.5, 1.054, 10, 100, 1000,
  1897: OFF = today's S and CG folds of the raw column, bit for bit; ON = a
  direct fold of the formula, bit for bit (the memo); ON = the fold of an
  injected `TensorSF` implementing the formula (option off, 1.59 support) to
  1e−12 for S, CG and both remainders (declared before the values); ON at
  Q₀² = the fold of the raw column cut to z < 1 bit for bit (S, CG, both
  remainders); the two α–d D-wave terms and the SD / DD split bit for bit
  unchanged; the total finite and the sum of the four terms; the
  constructor's refusals (−1, NaN, +inf); `banded(2)` keeps the option
  (2 × b₁ bit for bit); the factory hands the value to the object (the
  kernel's b₁ = the option-on object's bit for bit, kernel option 0, the
  default factory frozen) and refuses −1; finiteness at Q² = 1.054, 52.4,
  1897 on the rows x = 0.871, 0.955.
- Python `python/tests/test_k1_b1_ratio.py`, 12 cases appended
  (`test_k1_note_*`): the knob READ on `li6-convolution` (`meta` 2.5, the
  `rank2_input` clause, the knob row's reason; the run kernel's b₁ = the
  option-on object's bit for bit; kernel option 0); `--b1-ref-q2 0` = the
  arrays of a run on the class-level factory's kernel (the frozen column)
  handed over as a caller-supplied kernel, bit for bit, and 2.5 moves the
  tensor σ; every refusal of `validate()` on the model (−1, NaN, inf; 1.0
  and 2e10 outside the `--b1-unpol ct18nlo` grid, named, beside the toy
  kernel); accepted values (the CT18NLO floor, 4.69; 1.0 and 0 on the toy
  `--b1-unpol`); the factory; `miller` / `cdks` unchanged (their read reason
  and `rank2_input` carry no note clause, kernel option 2.5); the CLI banner
  at 2.5 and at 0.
- `python/tests/test_knob_provenance.py`: one cell, `b1_reference_q2` "2.5 →
  0 on li6-convolution (x_max .95)" (base and variant on `--b1-unpol
  ct18nlo`): the hash moves, so the row must say read.

Re-taken to the note (the purpose is today's run surface):
- `tests/test_pipeline.cpp` "K1: the b1 slot read as b1/F1 at a reference
  scale": the factory on `Li6Convolution` with `B1_REFERENCE_Q2` was
  `CHECK_THROWS … "li6-convolution is refused"` → returns a kernel with
  option 0; `validate()` at `b1_model = Li6Convolution`, `b1_reference_q2 =
  0` was refused "not read at b1_model = li6-convolution" → accepted and
  read.
- `test_k1_b1_ratio.py::test_every_refusal`: its `li6-convolution` entry
  (0.0 refused as not-read) → 1.0 refused as outside the `--b1-unpol
  ct18nlo` grid; `::test_the_not_read_label_where_it_is_not_read`: its
  `li6-convolution` entry → `tagged-d-p` (the knob is read on the model now).
- `test_b1_model.py::test_k1_the_top_cell_on_the_run_surface`: the dict it
  iterates gained `li6-convolution` (3.598, built with `b1_unpol = U`), and
  the note must carry "and 3.60 for li6-convolution".
- `test_li6_unpol_band.py::test_unpol_sf_axis_is_flat_on_b1[ct18nlo, mstw]`:
  "the pipeline's b₁ is bit-identical to the direct `Li6ConvolutionB1`'s" —
  the direct object now carries `deuteron_b1_reference_q2 =
  B1_REFERENCE_Q2`, what the run surface hands it (it failed at x = 0.5,
  Q² = 2.5 by 6e−8 relative: the strip). Its own claim (`--unpol-sf` flat on
  b₁) holds unchanged.

The frozen reading passed explicitly (the purpose is the pre-note physics):
- `test_k1_b1_ratio.py::test_the_li6_convolution_path_is_untouched`: runs
  at `--b1-ref-q2 0` and checks the frozen-column clause and kernel option
  0; its factory assertion re-taken (accepts 2.5, kernel option 0).
- `test_b1_model.py::test_end_to_end_the_tensor_observable_moves_and_the_rate_does_not`:
  `b1_reference_q2 = 0.0` passed to both runs — its pins (2.4281032e−5,
  2.0423864e−5, ratio 0.841145) are the 2026-09-04 measurement of
  `--b1-unpol`'s scope.

Nothing was loosened; nothing added to `ASOF_READ_BY_HAND`. No pin of
`test_price_defaults.py` moves (N6).

## 2. What was verified, and how

- **The formula, independently.** The C++ object against the Python
  replication of reading (a) run on the pre library's class-level objects
  (N1): 2.2e−16 at 80 points × 2 objects; the replication was written
  before this phase (P2's `n1_readings_python.py`, extended in x only).
- **Option off is today's object.** Frozen terms of this tree = the pre
  library's, bit for bit, at the 80 points × 2 objects (N1) and in T19 at
  60 points × 2 objects; `close_kumano_integral`, `banded()` and the
  factory's default (0) leave every class-level number as it was — the
  report rows and the band tables read class-level objects (§4: the report
  `--compare` moved no row).
- **Option on, by construction.** T19: at Q₀² the S and CG folds and both
  remainders equal, bit for bit, the folds of the raw column cut to z < 1;
  away from Q₀² they equal the fold of an injected `TensorSF` that
  implements the formula, to 1e−12 relative (declared in the test before
  the values); the α–d D-wave terms bit for bit unchanged; the memo bit for
  bit the direct evaluation.
- **The edge (N1c).** The factor is finite and ≤ 2.79 at every z < 1
  tried; over the quadrature actually run at the top two rows, 0 non-finite
  integrand values.
- **The run surface (A/B).** N2: the 9 `cdks` runs byte-identical (npz and
  HepMC3); the 16 `li6-convolution` runs that built before and after have
  identical event arrays and move only in `meta` (`b1_reference_q2`,
  `rank2_input`, two knob rows, the per-category σ) and the HepMC3
  `GenCrossSection` lines. N3: `--b1-ref-q2 0` reproduces pre on every
  `li6-convolution` run — exits, arrays, 16 / 16 HepMC3 files byte-identical
  — with `meta` differing only in the fields named. N4: the 76-run A/B list
  byte-identical in exits, 69 npz array sets and 75 HepMC3 files; 17
  not-read runs move in one knob-row `reason` (the enumeration).
- **The sampler at x_max 1.0** with the pre-flight bypassed (N1d): the
  pre-flight's refusal at bands 1 and 2 is still true of the run surface *(K1 (c) note V/F (2026-12-07), CODE-1, a correction: checked on `--b1-unpol ct18nlo` only; on `--unpol-sf toy` the sampler builds at 1.0 — N1d's dated clause)*.
- **The CLI.** `lipolgen-run --help` exit 0 after the help edits; the banner
  at 2.5 and at 0 pinned (`test_k1_note_the_cli_banner_on_li6_convolution`).

## 3. Files

| file | what |
|---|---|
| `include/lipolgen/b1_nuclear.hpp` | `Li6ConvolutionOptions::deuteron_b1_reference_q2` (end of the `quad` line, with its dated doc), the accessor `deuteron_b1_reference_q2()`, the private `b1_d_folded(z, q2)` (ends of existing lines) |
| `src/core/b1_nuclear.cpp` | the constructor's refusal; `terms()`'s column lambda with the within-call memo; the two CG remainders through `b1_d_folded`; `b1_d_folded` and the accessor at the end of the file |
| `include/lipolgen/pipeline.hpp` | three dated clauses (the field doc of `PipelineConfig::b1_reference_q2`, `default_inclusive_kernel`, the K1 block) |
| `src/core/pipeline.cpp` | `default_inclusive_kernel` (the value to the object, kernel option 0, P1's throw removed); `b1_reference_q2_is_read`; `b1_reference_q2_report` (the model's reason; the not-read enumeration); `validate_b1_reference_q2` (the `--b1-unpol` grid); `rank2_input_report`; the `Pipeline` comment — all line-neutral |
| `src/core/sampler.cpp` | the refusal message and its comment (0.95 on `li6-convolution` too) |
| `python/bindings.cpp` | the option and the accessor bound; three doc clauses |
| `python/lipolgen/cli.py` | the banner line; `B1_TOP_CELL_B1_OVER_F1_K1["li6-convolution"]` = 3.598 and `B1_TOP_CELL_NOTE`; the `--b1-ref-q2`, `--b1-band-scale`, `--x-max` help; the constants' comment |
| `python/lipolgen/__init__.py` | `make_config`'s docstring clause |
| `docs/USAGE.md` | the `li6-convolution` row of the b₁ models; the K1 paragraph; "The top x cell"; the ×2-row recipe (N2) — each a dated clause on its line |
| `docs/PHYSICS_CHANNELS.md` | the knob row (`--b1-model` wiring row), a dated clause |
| `docs/benchmarking/08_channel_priority.md` | §3.4, the price table's r1998 ratio (N6) |
| `tests/test_b1_nuclear.cpp` | T19, at the end |
| `tests/test_pipeline.cpp` | three lines of the K1 case re-taken |
| `python/tests/test_k1_b1_ratio.py` | three re-takes; 12 `test_k1_note_*` cases at the end |
| `python/tests/test_b1_model.py`, `test_li6_unpol_band.py`, `test_knob_provenance.py` | the re-takes and the knob cell of §1 "Tests" |
| `validation/physics_channels_ranges.json` | the fingerprint of `docs/USAGE.md` 163–533 re-recorded (§4) |
| `docs/open_items/run_2026-11-17/phase_P3_convolution.md` | this record (new) |
| `docs/open_items/run_2026-11-17/STATUS.md` | the P3 row only |

## 4. Gates (final tree, 2026-12-07, in the brief's order)

One long job at a time, `free -m` before each (available 10.6–13.0 GB
throughout); the machine shared with two other sessions (load 2–5).

| gate | result | wall time | at the base `714dd06` |
|---|---|---|---|
| build `cmake --build build -j2` | 0 warnings; up to date (a full rebuild of 63 objects after the machine's restart of 2026-12-06 took 199.9 s, 0 warnings, sources unchanged since 2026-11-24) | 0 s | 0 warnings |
| `lipolgen_tests` (full) | **443 cases / 17 247 342 assertions**, 0 failed (+1 case T19, +1820 assertions; +1 in the re-taken `test_pipeline.cpp` K1 case) | 658.2 s | 442 / 17 245 521 |
| pytest A / B / C / D / E / F | 362 + 4 skipped / 138 + 1 / 188 (second pass, below) / 256 + 93 / 285 + 64 / 368 | 258 / 128 / 104 / 661 / 369 / 375 s | 362/4, 138/1, 188, 256/90, 284/61, 356 |
| pytest, sum | **1597 passed / 162 skipped / 0 failed** (+12 `test_k1_note_*` in F; the new knob cell is 7 node ids, 1 run (inclusive ⁶Li) and 6 skipped off the model, as every `li6-convolution` cell of the matrix) | 1895 s | 1584 / 156 |
| report `--compare` (`REPORT.pre.json` taken before the first edit) | **0 changes**, 16 pass / 8 fail / 0 blocked | 158 s | 16 / 8 / 0 |
| report `--check` | OK | 141 s | — |
| bench subset | 381 passed / 1 skipped / **1 failed: `test_bench_t4_t6.py::test_t6_measured_row_is_pinned`, runtime 30.078 s against its 30 s ceiling** (load 4.0); re-run alone: **passed** (28 s, load 3.3) — so 382 / 1 | 631 s + 28 s | 382 / 1 |
| A/B N4 re-taken on the final tree (`ab_runs.sh`, 76 runs) | against the base's set: the 2026-11-24 N4 result line for line (exits identical; 69 npz array sets and 75 HepMC3 files identical; the 17 not-read runs' knob-row reason); against the 2026-11-24 post set: all 144 entries identical | 95 s | — |
| A/B N3 re-taken on the final tree (`n2_runs.sh … --b1-ref-q2 0`, 36 runs) | against the 2026-11-24 `--b1-ref-q2 0` set: exits, `n2_table.py` and all 46 npz / HepMC3 entries identical; against pre: the 2026-11-24 N3 comparison in content (the comparison script prints its dicts in hash order) | 475 s | — |
| LHAPDF-off build (`build_off.sh`, out of tree) | configure 1 s; build **0 warnings**; **424 cases / 17 245 053 assertions**, 0 failed (T19 without its CT18NLO half) | 1 + 189 + 537 s | 0 warnings, 423 / 17 244 124 |
| citations, strict | **1243 / 95 / 7 / 0 broken / 24** — after re-recording one range (below) | 4 s | 1243 / 95 / 7 / 0 / 24 |
| citations `--records-only` | 1432 citations in 105 records (this one added; it cites no `path:line`), **0 broken** | 1 s | 1432 in 104, 0 |
| citations `--audit-ranges` | 209 on 179 blocks, **0 REFUSED** | 3 s | 209, 0 |
| SPDX | 137 files, all carry it (the globs do not cover the run records; this record's first line is the SPDX comment) | < 1 s | 137 |
| doc-link (`test_doc_link_gate.py`) | **112 passed** | 37 s | 112 |
| `git diff --check` | clean | — | — |
| `git diff --numstat` | +n / −n on every pre-existing file except those that gained lines at their end only: `src/core/b1_nuclear.cpp` 36 / 5 (5 lines edited in place, 31 appended at the end), `tests/test_b1_nuclear.cpp` 171 / 0 (appended), `python/tests/test_k1_b1_ratio.py` 140 / 10 (10 edited in place, line numbers kept; 130 appended; not a line-cited file) | — | — |
| `sha256sum docs/HEPMC3_CONVENTION.md` | `2727952ae5a24ec59ca5f6eaf81a159d65517ab2ab0fd3a8c230f36634964eb8` (unchanged) | — | the same |

**The one range re-recorded.** The first pass of pytest part C failed 6
cases of `test_doc_link_gate.py` (182 passed, 95 s), all for one reason:
the block `docs/USAGE.md` 163–533, cited by `docs/PHYSICS_CHANNELS.md`'s row
"The mandatory 100 % band, the term knobs and the `--b1-model` wiring" for
§2a's band rules, was edited in place (this phase's clauses on the
`li6-convolution` row and the K1 paragraph). The row was re-read against the
block: the band multiplies the whole b₁ (still so — `banded()` keeps the
option, T19), the scale-2 row is bit for bit 2× the scale-1 row (still so),
both camps need `--x-max` 0.95 because the top cell x = 0.955 violates the
positivity check (still so on the run surface at bands 1 and 2, N1d *— K1 (c) note V/F (2026-12-07), CODE-1: on the shipped `--unpol-sf`; not on `--unpol-sf toy`, N1d's dated clause*) — so
the fingerprint was re-recorded (`--record-ranges`: 218 written, 0 new,
1 changed, 0 dropped; `validation/physics_channels_ranges.json` one line)
and part C re-run: 188 passed.

**Why the A/B was re-taken.** The CLI's help strings were edited while the
2026-11-24 N3 runs were in progress, and the build was redone after the
machine's restart; nothing in the code changed after 2026-11-24, and the
re-take shows it.

**The report files and figures.** The regeneration rewrote `REPORT.json`,
`REPORT.md` and 20 figures; `REPORT.json` differs from the committed one in
`generated` (date, revision) and 24 `runtime_s` only, `REPORT.md` likewise
(the date and revision lines and the runtime cells), and the 20 figures are
pixel-identical to the committed ones (the difference is not in the
pixels) — all restored with `git checkout`, as RULES.md allows.

## 5. Open points, and what the notes do not cover

1. **The time price is ×1.80, above the brief's 1.5** (N5: 38.56 s →
   69.47 s for the 300-event `li6-convolution` run; ×2.70 before the
   within-call memo). What remains is two `f1_d_` calls per quadrature
   point of the S fold; F₁ᵈ(z, Q₀²) depends on z alone and a memo across
   cells (or a tabulated reference curve) would remove about half of it.
   Not built: the brief allows a memo within one `terms()` call only. The
   cost is the sampler's build, once per run, not per event.
2. **N1b at x = 0.7**: the drop at Q₀² is 1.3e−6 (ToyF₂) / 1.2e−6
   (CT18NLO), not "below 1e−6" as the ruling quotes from `zge1.py`: that
   script cuts the grid at z = 1, the ruling's reading keeps the 1.59 grid
   with the zero in the integrand (the straddling trapezoid interval). The
   documents quote this record's table. *K1 (c) note V/F (2026-12-07), PHYSICS-4: the cause is wrong — "0.0000" in `zge1.py`'s four-decimal print was read as "below 1e−6", and the grid cut gives −1.38e−6 at x = 0.7, more than the implemented −1.32e−6; the bound "below 2e−6" stands (N1b's dated clause).*
3. **N4's one difference**: the knob row `b1_reference_q2`'s `reason` on
   the 17 not-read A/B runs (the closing enumeration of where the knob is
   read now names `li6-convolution`); the brief expected byte-identity.
4. **The CLI pre-flight at `--x-max` 1.0, band 0** refuses `li6-convolution`
   and `cdks` runs the sampler would build (b₁ ≡ 0) — as before this phase,
   unchanged; at bands 1 and 2 its refusal is true (N1d) *(K1 (c) note V/F (2026-12-07), CODE-1, a correction: on the shipped `--unpol-sf`, mstw, `cdks` and `--b1-ref-q2 0`; on `--unpol-sf toy` the sampler builds `li6-convolution` at 1.0 — the toy pair at band 1, toy with `--b1-unpol ct18nlo` at bands 1 and 2 — and the pre-flight refuses it; whether the pre-flight should give way to the sampler's own computed refusal is listed for the author in `phase_V_verification.md` §5)*.
5. **This backend's top row stays outside the spin-1 domain** at x = 0.955
   (15 / 24 / 24 cells of the three windows at band 1 and at band 2, N1d):
   no rule asks it to be inside (the note sets none; `t5_b1_spin1_domain`
   reads the default `miller` kernel). Its b₁/F₁ is not Q²-independent (the
   note says so; ×0.53 / ×1.07 at x = 0.955 between 2.5, 100 and 1897).
6. **The strip above z = 1** (the deuteron's Fermi motion in the digitized
   column) is dropped on the run surface at every Q², Q₀² included (−0.5 %
   of b₁ at x = 0.871, −5.4 % at 0.955); `--b1-ref-q2 0` restores it. The
   remedy that keeps both, a deuteron F₁ with Fermi motion inside the
   convolution, is the author's (the ruling of 2026-11-23 lists it). *K1 (c) note V/F (2026-12-07), from the verification (the code skeptic's M3): the zero on z ≥ 1 is a step under the fixed 4001-point trapezoid — the S fold at n = 4001 against 64001 differs by −2.36e−4 at x = 0.955, Q² = 2.5, by −1.0e−4 (ct18nlo) / −2.2e−4 (toy) at Q² = 167.3, +1.4e−5 at x = 0.871 and about 1e−8 at 0.7 (the frozen column about 2e−8); recorded, the grid not changed (the ruling of 2026-11-23).*
7. **Provenance in HepMC3**: a run at `--b1-ref-q2 0` and one at 2.5 that
   draw the same events write HepMC3 files that differ only in
   `GenCrossSection` (N2, N3) — the reading is in `meta` and the banner,
   not in the event file, as for `cdks` since P1. Not changed.
8. **`docs/benchmarking/figures/price_defaults.png`** is the D7 drawing; its
   r1998 marker on the ⁶Li A_zz is not re-drawn (P1 and P2 did not re-draw
   it either; the brief: no new figure).
