# Benchmarking LiPolGen — the plan

*Written 2026-09-06 from the survey in `00_in_tree_checks.md` … `06_critic.md`
(201 resources, 16 high-priority ones adversarially verified, 4 refuted). The
survey files are the evidence; this file is the plan. Re-read `06_critic.md`
§5 before wiring any data row — the per-nucleon / per-nucleus / per-deuteron
trap is where this project has failed repeatedly.*

## 1. Why this is structured by decomposition

There is no polarized e + ⁶Li or ⁷Li DIS data, and no other Monte Carlo does a
tensor-polarized target of any nucleus (`01_generators.md` §1 — verified as a
negative by INSPIRE full-text search, `06_critic.md` §4.2). **Nothing in this
tree validates, end to end, the observable the generator exists to produce.**
That sentence goes into every release note until data exists.

What CAN be validated is every layer the observable is built from:

- the nucleon inputs (F₂, R, g₁) against world data and the PDF fits;
- the deuteron machinery (b₁ᵈ, A_zzᵈ, tagged spin-1 structure, the wave
  function) against HERMES, JLab, and the CDKS / Miller / Cosyn–Weiss
  calculations — this is where the tensor physics is actually anchored;
- the nuclear inputs (radii, moments, form factors, EMC ratio, cluster
  momentum distributions) against their measurements;
- overlapping channels against well-tested generators (PYTHIA 8 ep, DJANGOH
  RC, STEG/BeAGLE tagged e+d, eSTARlight exclusive VM);
- MC-internal closures; and the ePIC chain.

And what cannot, listed in §6 with the closest proxy and its distance.

## 2. The tiers

| tier | what is compared | reference kind | owns the reference's own validation |
|---|---|---|---|
| **T1 nucleon** | F₂ᵖ, F₂ᵈ, F₂ⁿ/F₂ᵖ, R, g₁ᵖ/ᵈ at EIC (x, Q²) | HEPData: NMC, BCDMS, HERMES, SLAC E143/E155, COMPASS, H1 F_L, R1990/R1998 | the experiments; the PDF fits |
| **T2 deuteron** | b₁ᵈ/A_zzᵈ (HERMES Table II), tagged spin-1 structure (Cosyn–Weiss Table II), b₁ᵈ shape and magnitude (CDKS Fig. 4, Miller Fig. 5), the wave function (CD-Bonn/AV18 A(Q²), t₂₀, (e,e′p) momentum distributions) | data + published calculations | the A = 2 gate in-tree; HERMES is the ONLY tensor-DIS datum in the world |
| **T3 nuclear inputs** | ⁶Li/⁷Li ⟨r²⟩, μ, Q; elastic F_C, F_M (Suelzle–Yearian–Crannell, Li–Sick–Whitney–Yearian, the UVa Fourier–Bessel density, Rand–Frosch–Yearian magnetization); NMC F₂(⁶Li)/F₂(D) (HEPData ins394050); ⁶Li(e,e′d)α and (e,e′α)d cluster-knockout spectra (Ent, Mitchell); ⁶Li QE (e,e′) (QES archive, 133 points); ANL VMC/GFMC overlaps, momentum distributions, densities | data + ab initio | TUNL/Stone; the (e,e′) groups; ANL |
| **T4 generator-vs-generator** | unpolarized inclusive closure (PYTHIA 8 ep, the official ePIC EVGEN samples); RC (DJANGOH paired Rad/noRad tables; POLRAD ADGH compiled numbers; PEPSI+RADGEN); tagged e+d spectra (STEG; BeAGLE eH2 official samples); exclusive VM rates/slopes (eSTARlight) — **as a rate scale, NOT the coherent continuum channel** | each generator's published validation vs HERA/E665/NMC | MCnet-style: cite their validation pages |
| **T5 MC closures** | estimator errors, weighted/unweighted, conservation, spin-density trace/positivity, sum rules, determinism, the knob-provenance matrix | analytic | this repository |
| **T6 chain** | HepMC3 → abconv → npsim → **EICrecon (never run)**; Rivet with the 46 HERA DIS analyses on the PYTHIA-tier output; NuHepMC validator conventions; ion-spin attribute convention | ePIC software | ePIC MC/software groups |

## 3. Milestones, and what is re-run at each

The project's hard date is the PLB letter / INT window, **22 March – 2 April
2027** (`../../PolarizedLithiumSim/plans/07`). Phase 1 (this generator) is
in progress; Phase 2 (full simulation, `plans/03`) has not started.

| milestone | when | trigger | tiers | pass rule |
|---|---|---|---|---|
| **M1 kernel closure** | now — the 2026-09-06 run's close-out. **EXECUTED 2026-09-23** (run `../open_items/run_2026-09-23/`, phases A, B1–B3): the §4 top ten wired or recorded (§4 status column), §5 items 1–5 applied (§5), every in-tree gate green, no row tuned. **NOT re-run at M1** (2026-09-23): no T1 harness existed (T1 was covered only by the in-tree suites); T2's wave-function data (A(Q²), t₂₀, (e,e′p)) unwired; rows 6, 7, 10 BLOCKED on a document or a run; T4 beyond row 7 and T6 not run; no `REPORT.md` generator. **The M1 remainder, 2026-09-26** (run `../open_items/run_2026-09-26/`): T1 wired — NMC F₂ᵈ, F₂ᵈ/F₂ᵖ and world g₁ᵈ, vendored from the PyPI nnpdf-data 4.1.5 wheel, all three FAIL recorded for the shipped toys; T2 η_d / Q_d; T3 ⁶Li r_ch; T4 PYTHIA 8 ep closure; T5 sum rules and weighted/unweighted; T6 HepMC3 convention; `REPORT.md` generated. **Still not run:** T2's wave-function data (not reachable offline); R / F_L data (not in the wheel); rows 6, 7, 10 BLOCKED; T6's chain legs (abconv, npsim, EICrecon, Rivet); every LHAPDF configuration — the machine that ran 2026-09-26 has no LHAPDF set, so those rows and sub-rows read blocked (environment) and `REPORT.md` is to be regenerated where the sets are installed. **Status note, 2026-10-26** (run `../open_items/run_2026-10-26/`, `STATUS.md` there; a machine with the three LHAPDF sets, PYTHIA 8.317 and the institution's APS licence): `REPORT.md` / `REPORT.json` (the M2 baseline) regenerated with every row run and one figure per row that draws one (`make_report.py --all --plots`, 19 of 23; a figure is a view of `REPORT.json`, not compared by `--check`) — **23 harnesses: 13 pass, 10 fail (recorded), 0 blocked** (2026-09-27: 18 — 6 pass, 8 fail, 3 blocked, 1 blocked (environment)); the LHAPDF sub-rows measured for the first time — `t1_nmc_f2d[ct18nlo]` FAIL 3401.8/146, `t1_nmc_f2d_over_f2p[ct18nlo]` PASS 215.5/189 (p = 0.090), `t1_g1d_world[ct18nlo]` and `[nnpdfpol]` FAIL, `t5_sum_rules[bjorken[nnpdfpol11]]` FAIL — and row 4 PASS again (4.6269/4); rows 6, 7, 10 unblocked: 6 PASS (Rand–Frosch–Yearian's ⁶Li F_M² points, χ² 13.35/6 with one free scale), 7 PASS (a private DJANGOH 4.6.21 run with the elastic radiative tail isolated; `polrad-full` R = 1.020 / 1.026 / 1.022 / 1.010; 22–26 s, still not opt-in), 10 FAIL recorded (BONuS R_D/S against `GlauberFsiWeight`: 4/12 and 0/16 DIS blocks inside the declared band); five rows added, §4 rows 12–16 (R, the Δ moment bound, HERMES F₂ᵈ, Wiringa–Schiavilla, Boeglin: four PASS, one FAIL recorded); T4 on the pinned PYTHIA 8.317, worst 0.076, PASS; `08_channel_priority.md` §5.1's default-input price table of ranks 1–4 exists — `validation/price_defaults.py`, recorded in `../open_items/run_2026-10-26/phase_A_baseline.md` §4 — a price, not a benchmark row; phase D (`../open_items/run_2026-10-26/phase_D_inputs.md`) read the T1/T2 references against their papers: the g₁ᵈ D-state convention held (all four sets per nucleon, uncorrected; the verdict column stands); E143 = hep-ph/9802357, SMC = PRD 58 (1998) 112001; NMC's 2.5 % normalisation is outside 'sys'; Q_d corrected to Bishop–Cheung's own 0.2860 ± 0.0015 fm² (the vendored 0.2859(3) was the literature's attribution; Q_d is recorded, no verdict moved); η_d = 0.0256(4) and α_s(M_Z) = 0.1180(9) confirmed. Nothing tuned; no default, tolerance or registry label moved. The proposed M2 clause (`08_channel_priority.md` §5.1) is a registry candidate in `../open_items/run_2026-10-26/DECISIONS_PRICED.md`, not an edit of the M2 pass rule. **Still not run after 2026-10-26:** T6's chain legs (abconv, npsim, EICrecon, Rivet); Abbott's deuteron A(Q²) / t₂₀ (deferred with design: no generation path reads a deuteron elastic form factor) | this plan adopted | T1, T2, T5 in full; T3 for what is in-tree; the §4 top-ten wired | every gate green; every new data comparison recorded with tolerance and **no tuning**; §5's owed corrections applied |
| **M2 numbers frozen** | before the letter's numbers are computed (target Jan 2027) | plans/07 WP freeze | T1–T5 in full; T6 smoke | no benchmark moved beyond its stated tolerance since M1, or the move traces to a registry decision |
| **M3 full-simulation chain** | Phase 2's first end-to-end Li run | fullsim available for Li species | T6 in full incl. EICrecon; T4 tagged/coherent vs fullsim acceptance | chain identities hold; acceptance-folded rates agree with the fastsim to a stated tolerance |
| **M4 letter** | 22 Mar – 2 Apr 2027 | plans/07 | everything, as the release's benchmark report | the report ships with the release; §6's list is in it verbatim |
| **M5 recurring** | every tagged release; any change touching a kernel, wave function, PDF set, RC model, or the chain | CI release job + checklist | the tiers the change touches (§7 map) | as M2 |

**A benchmark that is not automated is not a benchmark.** Each row of the
resource matrix gets `validation/benchmarks/<tier>_<name>.py`, which (i) reads
its reference from a vendored table under `validation/benchmarks/data/` with a
provenance header stating the source, the fetch date, the license, and the
**publishing convention** (per nucleon / per nucleus / per deuteron / ratio;
Cartesian vs spherical for tensor observables), (ii) runs the generator or the
kernel at the reference's kinematics, (iii) writes one row of
`docs/benchmarking/REPORT.md` — value, reference, tolerance, pass/fail, and
the configuration that made it. Cheap rows run in pytest always; expensive
rows (a full generation, a chain leg, a generator-vs-generator sample) behind
a `benchmark` marker that the milestone checklist and the CI release job
enable. The report is regenerated, never hand-edited. (As built 2026-09-23 the harnesses printed and returned their row — `run()` returns a dict, a `REPORT |` line is printed — and no generator existed. **As built 2026-09-26:** `validation/benchmarks/make_report.py --all` regenerates `REPORT.md` and `REPORT.json` (the M2 baseline) from every harness's `run()`, each harness in its own process; `--check` fails on a hand edit or a moved number, `--compare OLD.json` lists every status change and headline move (the M2 rule). The expensive-row switch is the environment variable `LIPOLGEN_BENCH=1` and the pytest marker `bench_expensive`: `python/tests/conftest.py` skips a marked test, naming the variable, unless it is set, and `make_report.py` runs an opt-in row only with it or `--all`. Its users: T4's full PYTHIA sample (9.2–10.2 s — opt-in because the plan counts a generator-vs-generator sample as expensive, not by cost) and the report's own `--check` (≈ 45 s); row 7 (16.2–16.5 s) is not opt-in. Conventions and the harness list: `validation/benchmarks/README.md`.)

## 4. The first ten to wire (most validation per unit effort, `06_critic.md`)

*Status 2026-09-23: five wired (1, 3, 4, 5, 9 — three PASS, two FAIL recorded), one wired but BLOCKED because it cannot be a benchmark as planned (7), two BLOCKED on a document (6, 10), one resolved in code (2), one a relabel (8). Nothing was tuned. Every harness lives in `validation/benchmarks/` (`README.md` there); runtimes measured 2026-09-23.*

*Status 2026-10-26 (run `../open_items/run_2026-10-26/`, `STATUS.md` there): the three BLOCKED rows measured — 6 **PASS** (Rand–Frosch–Yearian's ⁶Li F_M² points, one free scale), 7 **PASS** (a private DJANGOH 4.6.21 run with the elastic radiative tail isolated), 10 **FAIL, recorded** (BONuS R_D/S against the Glauber FSI weight; the rule's premise fails) — and five rows added, 12–16, one harness each: R (12, PASS), the Δ moment bound (13, PASS — a bound under declared assumptions), HERMES F₂ᵈ (14, FAIL recorded), Wiringa–Schiavilla (15, PASS one-sided) and Boeglin (16, PASS under A = 0.20, the upper end of the paper's 10–20 % FSI estimate). Nothing was tuned; every tolerance was declared in its harness header before its number, and where a number was previewed the header says so. Runtimes measured 2026-10-26 on a shared 4-core machine.*

| # | benchmark | tier | effort | what it buys | status (2026-09-23) |
|---|---|---|---|---|---|
| 1 | **EPIOS Table II source modes vs `spin1_populations`** | T5/T1 | hours | the FIRST external anchor on the spin bookkeeping (today only a polligen self-pin). **WIRED 2026-09-23** (`validation/benchmarks/t5_epios_source_modes.py`, pass): all eight modes round-trip with residual 0 at tolerance 1e-12. Measured: the tree's `ladder` (EST) fill reproduces the source's ideal P_zz at mode 0 only, 1 of the 6 modes it computes — at the two \|P_z\| = 1 pure states it throws and only the closed-form limit matches (counted as "3 of 8" until 2026-09-26) — and misses the five partially polarized ones by 0.37 to 1.09 in P_zz (EST − ideal = +0.367, −0.915, +1.085, +0.697, +0.697 at modes 1, 2, 3, 4, 7); EST cannot produce P_zz < 0 at all. An atomic-beam source is not an EST system; which fill an EIC lithium beam has is not measured (no Li source table exists) | **wired — PASS.** Harness `t5_epios_source_modes.py` (0.3 s); pytest `test_bench_spin_deuteron.py::test_epios_report_row_passes` (+4 `test_epios_*`), doctest *"bench row 1: …"* (`tests/test_bench_spin.cpp`). Measured: max round-trip residual **0** over 8 modes, tolerance 1e-12 |
| 2 | **Cosyn–Weiss II Table II — re-derive the A_T∥ ↔ A_zz^wf mapping** | T2 | hours to read, unknown to fix | **blocker — RESOLVED AND FIXED 2026-09-06.** The verification says the tree's −2 factor has no basis, the correct mapping is +1, and on the AV18 control the gate would FAIL by the sign of the S–D interference — the correlation that drives A_zz^tag. See §5. All of it confirmed by `07_cw_sign_investigation.md` and fixed in one line of `src/core/tagged.cpp` `build_amp2`; Eq. (6.12) now holds as an identity (8.88e−16 over 26 880 cells, was 2.74) and ⁶Li A_zz^tag(0.20 GeV) moved +0.8450 → −1.2069 / +0.4518 → −0.5191 | **resolved and fixed 2026-09-06** (not a harness; §5.1). The CW TABLE II gate is `tests/test_tagged.cpp` *"the Cosyn-Weiss deuteron tensor gate"* |
| 3 | **HERMES b₁ᵈ Table II as an assertion** (six rows, transcribed) | T2 | low | converts the only measurement of the target observable from a comment into a gate; forces registry row 2 against data. **WIRED 2026-09-23** (`validation/benchmarks/t2_hermes_b1_table2.py`, fail — a measurement, no tuning): χ²/6 on b₁ᵈ = 22.26 (A = 2 convolution, MSTW; indistinguishable from b₁ = 0 at 21.80; the headline until A5), 5.26 (shipped Miller ×0.5; the headline since A5, 2026-11-03, with A_zz 7.31/6 on the shipped F₁ᵈ and R), 5.30 (Miller ×1). HERMES does not decide registry row 2 (`../open_items/run_2026-09-23/phase_B1_spin_deuteron.md` §3) | **wired — FAIL, recorded.** Harness `t2_hermes_b1_table2.py` (4.0–4.4 s); pytest `test_bench_spin_deuteron.py::test_hermes_report_row` (+6 `test_hermes_*`, 2 `test_r1990_*`). Tolerance: every bin inside its stat ⊕ syst error — no configuration meets it (2/6 … 5/6 bins within). Measured χ²(b₁ᵈ)/6 = 22.264 / 22.669 / **5.262** / **5.297** / 21.782 / 21.799 (conv. MSTW / conv. ToyF2 / Miller ×0.5 shipped / Miller ×1 / CDKS digitized / b₁ = 0); *K1 (2026-11-17), `../open_items/run_2026-11-17/phase_P1_b1_ratio.md` M8: the headline is the run-surface b₁ (MillerB1 read as b₁/F₁ at 2.5 GeV²), χ²(b₁ᵈ)/6 = 6.242 (3/6), A_zz 8.191/6 (2/6); the 5.262 and 7.31 are the frozen table's, a recorded sub-row* |
| 4 | **NMC F₂(⁶Li)/F₂(D), HEPData ins394050** (24 points, CC0) | T3 | ½ day | the only ⁶Li DIS measurement; tests the EPPS21 baseline (χ² = 4.6269/4 on x ≥ 0.30, p = 0.33, and 26.94/15 on all 15 on-grid points, p = 0.029 — wired 2026-09-23, `validation/benchmarks/t3_nmc_li6_over_d.py`, pass). Divide by the isoscalar nucleon — the wrong denominator gives a plausible EMC curve 9× too large | **wired — PASS.** Harness `t3_nmc_li6_over_d.py` (1.3–1.4 s); pytest `test_bench_nuclear.py::test_nmc_chi2_reproduces_the_survey_and_passes` (+3 `test_nmc_*`). Tolerance p(χ², ndf) ≥ 0.01 on both sets, chosen after the survey's number was known and stated in the header. Measured **4.6269/4** (p = 0.328) and **26.941/15** (p = 0.029); 9 of 24 points below the EPPS21 grid, reported not compared |
| 5 | **UVa ⁶Li Fourier–Bessel charge density** (7 coefficients) | T3 | hours | a data-derived C0 form factor; its zero at 2.694 fm⁻¹ and the diffraction minimum at 2.828 both sit below the tree's asserted [2.9, 3.3] window — wired 2026-09-23, `validation/benchmarks/t3_li6_charge_ff_fb.py`: the shipped q₀ = 3.0998 is +0.2713 fm⁻¹ above the band [2.694, 2.828] (recorded FAIL, nothing moved; Q1 priced in `../open_items/run_2026-09-23/phase_B2_nuclear.md` §3.3) | **wired — FAIL, recorded.** Harness `t3_li6_charge_ff_fb.py` (0.3 s); pytest `test_bench_nuclear.py::test_fb_tree_side_and_verdict` (+3 `test_fb_*`; a C0 with no zero is a recorded FAIL since 2026-09-26). Tolerance: q₀ inside the band [2.6944, 2.8284] fm⁻¹ (must not contradict). Measured q₀ = **3.0998** fm⁻¹, **+0.2713 fm⁻¹ (+9.6 %)** above the band; T11's window not moved; the FB row's provenance is still UNVERIFIED |
| 6 | **Rand–Frosch–Yearian ⁶Li/⁷Li magnetic form factors** (planned 2026-09-23 as magnetization densities) | T3 | ½–1 d | the shape of F_M over q = 0.85–1.39 fm⁻¹, where F_mag has its zero (planned: the q → 0 slope; the paper prints no radius); ⁷Li's 24 points vendored, for which `HoSpin1FF` throws; *2026-10-26:* RFY call their ⁶Li data compatible with an α + d (1s) model AND with the L-S shell model, "no way to choose between" them (p. 869) — compatible with α+d clustering, not a discriminating signature of it | **PASS (2026-10-26; BLOCKED until then).** RFY Table I's seven ⁶Li F_M² points vs `HoSpin1FF`'s unfitted F_mag² with one free scale: χ² = 13.35/6, p = 0.0378 against p(χ², 6) ≥ 0.01 declared in a hashed design block (s = 1 recorded: 17.49/7, p = 0.0145); ⁷Li not compared; the radius rule retired (ADNDT 14's lithium 'magnetization radii' are √(5/2)·a₀, RFY's 1p-orbital rms). Harness `t3_li_magnetization_rfy.py` (0.4–0.5 s), pytest `test_bench_rfy.py` (16); `../open_items/run_2026-10-26/phase_B2_rfy.md`. *Cross-check (phase C4, row 15):* Wiringa–Schiavilla's Fig. 1 draws these seven points at 0.7116 × RFY's published normalisation; the free scale here, 1.419 ± 0.206, matches that factor (1/0.7116 = 1.405) within its error |
| 7 | **DJANGOH elastic radiative tail, isolated (a private run); the published Rad/noRad four-bin table kept as history** | T4 | hours | **wired 2026-09-23 as `t4_djangoh_rad_noRad`, BLOCKED until 2026-10-26; re-wired 2026-10-26 on a private DJANGOH 4.6.21 run with the elastic radiative tail ISOLATED** (IEL31+IEL32+IEL33 on, INC and IEL2 off, WMIN 0 → M_p; `github.com/spiesber/DJANGOH` at `e356b84`, gfortran 11, CTEQ6.1M = LHAPDF 10150), in a window matched to LiPolGen's W_l² ≥ 9 GeV² by x_l ≤ 0.1096 / 0.5518 / 0.9249 / 0.95 per Q² bin and y ≤ 0.985 (`../open_items/run_2026-10-26/phase_B3_djangoh.md`). The ePIC Rad/noRad table (elastic tail off, W_h ≥ 3 GeV) stays as recorded history (`../open_items/run_2026-09-23/phase_B3_chain_rc.md` §1). | **wired — PASS (2026-10-26).** Harness `t4_djangoh_rad_noRad.py` (22–26 s, under the 30 s opt-in line); pytest `test_bench_djangoh_eltail.py` (19 since the B3 verification, one opt-in) and `test_bench_chain_rc.py` (4, the history). R = σ_tail(LiPolGen)/σ_tail(DJANGOH) per bin: `polrad-full` 1.0199 / 1.0261 / 1.0219 / 1.0098, within \|R − 1\| ≤ 0.03 + 2δ_b (`polrad-full` is the shipped default since 2026-10-27, decision D5); `t-peak` (the shipped default until then, an option since) 0.6118 / 0.8968 / 1.0112 / 1.0067, within its one-sided ceiling R ≤ 1.03 + 2δ_b only — it is 39 % / 10 % below the exact tail at Q² = 1–10 / 10–100 GeV² (tolerance fixed in the harness header before the runs; an independent verification confirmed the PASS as a measurement, `phase_B3_djangoh.md` §11). Control: the eight ePIC numbers reproduce (\|pull\| ≤ 1.74). Recorded: straight from the quadrature LiPolGen's exact tail is 1.0004 / 1.0010 / 0.9995 / 0.9866 of DJANGOH's; the shipped (x, y) tail table adds +1.9 … +2.5 %. |
| 8 | **George–Knutson η — retitle** | T3 | hours | the verification refuted it AS A BENCHMARK (it is a restricted phase-shift analysis — PRC 59 (1999) 598's own title; the scattering system it analyses is not verified in this tree, the paper is not held — not a direct d+α tensor-analysing-power measurement, and η is exactly linear in the quadrupole dial): relabel "consistency band on a dial" everywhere — **done 2026-09-23 for the code comments** (`../open_items/run_2026-09-23/phase_B2_nuclear.md` §5.2); the doc sites are G-1 … G-17 there. | **recorded, not a harness.** Code comments relabelled 2026-09-23 (`include/lipolgen/cluster_config.hpp`, three `///` blocks); doc sites G-1 … G-16 applied 2026-09-23; the T22 test name now says what it checks; G-17 (the Mäntysaari draft) left to the author, registry row 21 |
| 9 | **EST identity + COMPASS common-spin-temperature citation** | T5 | hours | `spin_temperature_pzz` IS the polarized-target closed form: max deviation 1.14e-14 over 19 999 points (8e-15 was five points; the bisection bound is 2.13e-14), **WIRED 2026-09-23** (`validation/benchmarks/t5_est_identity.py`, pass at 2.31e-14), with the COMPASS ⁶LiD populations, T_S and P(⁶Li), P(⁷Li) reproduced at the printed digit. The honest limitation: no measurement of the tensor polarization of ⁶Li was found by any search this project ran (see 06_critic.md §4.1 N-2) | **wired — PASS.** Harness `t5_est_identity.py` (0.35–0.37 s); pytest `test_bench_spin_deuteron.py::test_est_identity_to_the_bisection_bound` (+5 `test_est_*`), doctest *"bench row 9: …"*. Measured max \|diff\| = **1.138e-14** over 19 999 interior points, tolerance **2.31e-14** (the bisection bound 2.13e-14 plus margin); **the planned 1e-14 does NOT hold** (496 points exceed it) |
| 10 | **CLAS BONuS R_D/S in the DIS blocks, against the Glauber FSI weight** (the 2026-09-23 "BONuS / EG1b database query" row, re-designed 2026-10-26) | T2 | hours | the low-p_s (70–150 MeV/c) angular shape of tagged D(e,e′p_s)X over a PWIA simulation — a direction and size check of the spectator FSI weight on the deuteron control (`08_channel_priority.md` ingredient I) | **wired — FAIL, recorded (2026-10-26; BLOCKED 2026-09-23 … 2026-10-26).** Harness `t2_bonus_spectator_shape.py` (2.3–2.4 s); pytest `test_bench_bonus.py` (26). Reference: the Supplemental Material of Tkachenko *et al.*, PRC 89 (2014) 045206 (`../references/REFERENCES.md` §1 **#59**), fetched 2026-10-26 through the institution's APS licence and vendored as numbers in `bonus2014_tkachenko_supplemental.json`: 100 R_D/S blocks (4 GeV 3 Q² × 5 W* × 4 p_s, 5 GeV 2 × 5 × 4). DIS window W* ≥ 2 GeV, Q² ≥ 1 GeV² declared first (28 blocks with backward bins; the 68 resonance-region and Q² = 0.93 blocks out of model). Tolerance, declared before any number: `GlauberFsiWeight` (Hulthén, σ_XN = 40 mb, a library evaluation — the declared configuration, kept by D6 and recorded since A5, 2026-11-03, whose headline is the shipped AV18 with the weight at its shipped 40 mb: 3/12 and 0/16, FAIL → FAIL) over its backward-window mean inside the data's 1σ flat band (stat) at every cos θ_pq ≤ −0.3 bin of every block — met in **4/12 (4 GeV) and 0/16 (5 GeV)** by the declared Hulthén (3/12, 0/16 by the AV18 headline since A5); the weight varies by 0.034 / 0.055 / 0.085 / 0.141 across the window at p_s = 0.078 / 0.093 / 0.11 / 0.135 GeV/c. The backward data are not flat (χ²_flat 739.4/84) and fall toward 90° as the weight does (χ² against its shape 226.3/84 at 40 mb, 403.3 at 20 mb): the FAIL is the rule's premise, not the weight's direction (`../open_items/run_2026-10-26/phase_B1_bonus.md`) |
| 11 | **CLAS Deeps spectator tail, D(e,e′p_s)X at p_s 0.30–0.53 GeV/c** (added 2026-09-27, `../open_items/run_2026-09-27/DECISIONS.md` D3) | T2 | 1 day | the first data test of the tree's high-momentum deuteron n(k) — where the tagged-channel wave choice matters — and a recorded check of `GlauberFsiWeight`'s direction at transverse angles; a joint test of n(k), the light-cone map and FSI | **wired — FAIL, recorded.** Harness `t2_deeps_spectator_tail.py` (≈ 2 s); pytest `test_bench_deeps.py` (16, one the figure). Reference: the vendored Klimenko PRC 73 (2006) 035212 table, only the 60 blocks at Q² = 1.8 / 2.8. One free scale per (Q², W*, cos θ_pq) group, so F₂ᴺ(x*) cancels (§8 rule 3). Tolerance p(χ², ndf) ≥ 0.01 on the backward (cos θ_pq ≤ −0.3) shape, declared before any χ². Measured **579.12/187** (p = 1e-41) for AV18 (`deuteron_channel(source=VmcAV18)`), the run default since D6 (2026-10-27) and the headline since A5 (2026-11-03: a row's headline is the shipped default, `validation/benchmarks/README.md` convention 8) — with a harness-coded light-cone map (the paper's Eq. 8 flux is not in the tree); the Hulthén deuteron of `deuteron_channel()`, the declared wave and the headline until A5, 627.85 (p = 5e-49), CD-Bonn 278.81 — none passes under either the light-cone or the instant-form reading. Transverse window, recorded: Glauber points the right way in 4 of 5 p_s bins but overshoots 2–6×. Caveats: x* off-shell drift uncorrected; syst taken uncorrelated; model at the bin-average p_s |
| 12 | **R = σ_L/σ_T against the world's R** — NMC R (PRIMARY, HEPData ins424154 Table 33), H1 F_L (EXTRAPOLATION, ins786161), Whitlow's SLAC R and E140 (CLOSURE for `r1998`, its own fit input; ins296980, ins360765) (added 2026-10-26, run 2026-10-26 phase C1) | T1 | 1 day | the first data comparison of the program's default R (`r_sigma_lt`, 0.18/(1 + Q²/50)) and of `r1998`; prices R on the cos 2φ amplitude at the letter's four sweet spots (`08_channel_priority.md` ingredient A, rank 1) — at fixed Δ/F₁, the shipped toy's convention; per unit Δ, R moves a₂ by ≤ 4.4 × 10⁻⁵ and F₂ moves it 1:1 (run 2026-10-26 phase F) | **wired 2026-10-26 — PASS** (`validation/benchmarks/t1_r_world.py`, 1.6–1.8 s; pytest `test_bench_t1_r_world.py`, 51, shared with row 14): `r_sigma_lt` on NMC's R **12.54/10** (p = 0.25), tolerance p(χ², ndf) ≥ 0.01 per data set, stat ⊕ sys diagonal, Q² ≥ 1, W² ≥ 4 GeV², declared before any χ². Recorded: `r1998` 6.20/10; NMC's sys 100 % correlated 60.22/10 (p = 3.3e-9) vs 21.28/10; `r_sigma_lt` FAILS Whitlow 209.76/68 and E140 29.66/9 where `r1998` passes (63.05/68, 12.71/9 — a closure: NMC, Whitlow and E140 are all R1998 fit inputs); H1 F_L consistent with both (8.82/8, 8.18/8). (1 + r1998)/(1 + r_sigma_lt) at the sweet-spot cells x = 0.011 / 0.028 / 0.071 / 0.141: 1.1848 / 1.1780 / 1.0762 / 0.9563; the kernel's cos 2φ amplitude moves ×0.844 / 0.849 / 0.929 / 1.046. The PASS is not evidence that `r_sigma_lt` is right (`../open_items/run_2026-10-26/phase_C1_r_world.md`) |
| 13 | **The gluonic Soffer-type bound on the n = 2 moment of Δ** (Detmold–Shanahan PRD 94 (2016) 014507 Eqs. (13), (32); Cotogno–van Daal–Mulders JHEP 11 (2017) 185 Eq. (36)) on the shipped `toy_delta_gluon` at 10⁻² and the letter's `moment_A` / `moment_B`, ⁶Li per nucleon, with the sourced spin-1 helicity positivity −2 ≤ A_T ≤ 1 (Cosyn *et al.* EPJ A 61 (2025) 83 Eq. (2)) on the kernel's per-state rates (added 2026-10-26, run 2026-10-26 phase C2) | T5 | 1 day | the only bound that exists on the Δ sector (`04_theory.md` T-18); a bound under declared assumptions says a scenario is allowed, never that it is right | **wired 2026-10-26 — PASS** (a bound under declared assumptions; `validation/benchmarks/t5_delta_moment_bound.py`, 2.8–3.1 s; pytest `test_bench_t5_delta_bound.py`, 23 since phase F): the shipped toy's generated amplitude uses \|M₂\|/B = **0.0644 / 0.0803 / 0.0941** of the room at Q² = 2 / 5 / 10 GeV² — since decision D4 (2026-10-27) the kernel's cos 2φ coefficient is Jaffe–Manohar's, the one DS16 Eqs. (3)–(5) and LOI Eq. (6) carry, so the first-pass identification A7, the verdict's central reading declared before the number, is the consistent one (DS16_OVER_TREE = 1, re-derived by the row's tests) — and 0.129 / 0.161 / 0.188 under V6, kept as declared and relabelled: the pre-D4 kernel's and the letter's printed reading, twice the coefficient (the tight edge kept it until A6, 2026-11-03, and is |M₂|/B_tight since, V6's ×2 recorded beside it); margin ≥ −1e-12 required, met under both; min helicity-state rate 0.9494 (0.9493997990 since D4; A_T in [−0.101, 0.051] against [−2, 1]). Recorded beside the verdict: the letter's `moment_A` / `moment_B` at dilution 1/3 use 0.67–0.74 of the room at face value and 1.35–1.48 as printed (V6, beyond the bound) — the factor-2 normalisation, a registry candidate on 2026-10-26 (`../open_items/run_2026-10-26/phase_C2_delta_bound.md`), was settled by D4 (`../open_items/run_2026-10-27/phase_I4_jm_convention.md`) |
| 14 | **HERMES F₂ᵈ and F₂ᵖ, HEPData ins894309** (81 + 81 bins, CC0) (added 2026-10-26, run 2026-10-26 phase C1) | T1 | ½ day | F₂ᵈ per nucleon in the b₁ apparatus; makes "HERMES's b₁ is per nucleon" checkable (`02_data_nucleon_deuteron.md` §10 rank 2) | **wired 2026-10-26 — FAIL, recorded** (`validation/benchmarks/t1_hermes_f2d.py`, 0.5–0.6 s; pytest `test_bench_t1_r_world.py`, shared with row 12): shipped ToyF2 **5303.5/68** on F₂ᵈ (per-bin errors diagonal + HERMES's 7.5 % overall normalisation as one correlated component; tolerance p ≥ 0.01 declared first); MSTW 318.9/68, CT18NLO at LO 1788.2/45. The b₁ inversion: the F₂ᵈ implied by HERMES's Table II over HERMES's own F₂ᵈ = 0.929–1.039 in all six bins → per nucleon (registry row 2's premise, not Miller's normalisation) (`../open_items/run_2026-10-26/phase_C1_r_world.md`) |
| 15 | **Wiringa–Schiavilla ⁶Li elastic form factors, PRL 81 (1998) 4317 Fig. 1 — a theory anchor for the C0 zero** (added 2026-10-26, run 2026-10-26 phase C4) | T3 | 1 day | the first comparison of `HoSpin1FF`'s C0, C2 and M1 sectors with an ab-initio calculation (`04_theory.md` T-20); the figure is vector and was read back from the PDF's drawing operators | **wired 2026-10-26 — PASS (one-sided).** Harness `t3_li6_ff_wiringa_schiavilla.py` (0.4–0.5 s); pytest `test_bench_li6_ff_theory.py` (18). Reference: `validation/benchmarks/data/ws1998_li6_formfactors.csv` (503 digitized objects, plus 68 rows in `data/ff/li6_elastic.csv`'s columns; `data/ff/` not created). The figure draws WS98's IA+MEC C0 non-zero to q_last = 2.9190 fm⁻¹ and does not draw the zero; tolerance (hashed design block) q₀ ≥ q_last − (δ + 0.1) = 2.8143 fm⁻¹: shipped q₀ = **3.0998**, +0.2855 above (vmc-ft: no zero; against the IA line the shipped zero clears its bound by 0.0045 only); the upper side is untested. Recorded: the ho C0 shape ×11 too steep at 2.5 fm⁻¹ after a free scale (vmc-ft within 25 % there); F_M1 against fm χ² 88.9/19 (s = 1.02); WS98's C2 low-q end 5.87× the tree's (its Q −0.23 against the measured −0.0818, times a 3/√2 its figure carries); WS98 drew RFY Table I at 0.712× RFY's normalisation. Row 5's FB zero (2.6944) would fail this bound. The data level stays rows 5 and 6 (`../open_items/run_2026-10-26/phase_C4_wiringa_schiavilla.md`) |
| 16 | **Boeglin d(e,e′p)n reduced cross section, PRL 107 (2011) 262501 Fig. 2, θ_nq = 35–45°** (added 2026-10-26, run 2026-10-26 phase C5) | T2 | 1 day | the first model-against-data test of the deuteron n(k) out to 0.55 GeV/c, in the paper's minimal-FSI window (`02_data_nucleon_deuteron.md` §5.4) | **wired 2026-10-26 — PASS (the design block's verdict wave, the Hulthén — the default until D6, and convention 8's one named exception since A5, 2026-11-03; AV18, the run default since 2026-10-27, passes by the same rule, recorded as `nk[av18]` — at the upper end of the paper's FSI estimate).** Harness `t2_boeglin_nk.py` (0.4–0.5 s); pytest `test_bench_boeglin.py` (13). Reference: `validation/benchmarks/data/boeglin2011_deuteron_pmiss.csv` (35 points with bars, and the four MS curves at each, read back from the vector PDF). One free scale over the 22 points at 35 + 45°, bars ⊕ an allowance A = 20 % for FSI and the CC1 off-shell prescription together — the upper end of the paper's 10–20 % FSI estimate (hashed design block) — p ≥ 0.01: Hulthén (the verdict wave) **21.98/21** (p = 0.40), AV18 11.54 (0.95), CD-Bonn 8.89 (0.99). Without the allowance all three fail (185.9 / 66.5 / 60.3); with the MS FSI factor instead only CD-Bonn passes (24.4/21, p = 0.27). The Hulthén is the worst shape (d/(s n) up to 2.1 at 0.54 GeV/c). Recorded post hoc in phase F: at A = 0.10, the paper's lower end, the Hulthén fails (51.57/21, p = 2.2 × 10⁻⁴; AV18 27.81, CD-Bonn 19.95 pass); a shape test, whose free scale absorbs the Hulthén's ×1.34 magnitude over CD-Bonn in the window (`../open_items/run_2026-10-26/phase_C5_boeglin.md`) |

Then, by tier, everything in `01`–`05` marked high that is `hepdata`,
`table-in-paper` or `runnable-code`; `digitizable-figure` rows only where no
table exists and the digitization error is stated on the row.

*Status 2026-09-26 (run `../open_items/run_2026-09-26/SUMMARY.md`): nine
harnesses added by tier, none tuned, every tolerance stated in its header
(and, where the number was previewed first, said so). **T1** — `t1_nmc_f2d`
(F-1), `t1_nmc_f2d_over_f2p` (F-2), `t1_g1d_world` (D-2, D-1, D-6; SMC
recorded only): the tables vendored from the PyPI nnpdf-data 4.1.5 wheel
(HEPData CC0) by `vendor_nnpdf_commondata.py`; tolerance p(χ², ndf) ≥ 0.01
on Q² ≥ 1, W² ≥ 4 GeV², stat ⊕ sys diagonal; **FAIL recorded** for the
shipped ToyF2 / ToyG1 (8307.9/155; 2161.4/211; 107.8/15, 69.4/15, 54.9/28 — g₁ᵈ pre-A1; 103.3 / 69.7 / 55.3 since A1, 2026-11-03),
with MSTW sub-rows 416.5/155, 247.2/211 (p = 0.044), 53.2 / 47.1 / 50.2 and
the CT18NLO / NNPDFpol11 sub-rows blocked (environment). **T2** —
`t2_deuteron_static`: η_d within 2σ of 0.0256(4) for CD-Bonn (−0.07σ) and
AV18 (−1.39σ) — **PASS** on the shipped AV18 since A5 (2026-11-03), by the rule; the declared all-waves rule **FAIL recorded** for the Hulthén pair the tagged channel (an option since D6)
ships (+17.2σ); Q_d recorded, not asserted (−5.4 / −5.7 / +1.6 %). **T3** —
`t3_li6_rms_devries`: r_ch = 2.57100 fm against de Vries 2.54(5) / 2.56(5) /
2.57(10), **PASS** (the point radius is a tree input derived from
Angeli–Marinova: a consistency check of its folding, not a prediction). **T4** — `t4_pythia_ep_closure`: bridge vs stock
PYTHIA 8.312, worst \|ratio − 1\| = 0.023 against 0.20, **PASS** (opt-in).
**T5** — `t5_sum_rules`: the BC / g₂^WW closure passes (45/45 cells, worst
0.667 of its bound), Bjorken on ToyG1 **FAILS** (g₁ⁿ ~ x^−1.22 is not
integrable), FSI unitarity is not definable in the tree as built — row
**FAIL recorded**; `t5_weighted_unweighted`: pull +0.359 against \|pull\| ≤ 3,
**PASS**. **T6** — `t6_hepmc3_convention`: 21 of 23 clauses of
`docs/HEPMC3_CONVENTION.md` hold; C13 / C14 (four-momentum, charge) fail on
the inclusive records, which leave out the (A−1) remnant by design —
**FAIL recorded**. Numbers, runtimes and tests: `validation/benchmarks/README.md`
and `REPORT.md`.* *Status 2026-10-29 (decision D7, `../open_items/run_2026-10-27/phase_I7_backends.md`): the shipped F₂ / g₁ are CT18NLO / NNPDFpol1.1 at LO, frozen at the grid edges, so the T1 rows' declared rule ("the shipped default carries the verdict") moves each headline to that backend: `t1_nmc_f2d_over_f2p` FAIL → **PASS** (CT18NLO 215.5/189, p = 0.0904), `t1_nmc_f2d` (3401.8/146), `t1_hermes_f2d` and `t1_g1d_world` (NNPDFpol11 45.0 / 52.6 / 51.0) stay **FAIL**; the toys are recorded sub-rows; `t5_sum_rules`' Bjorken sub-row moves to NNPDFpol11 by the same rule. Nothing tuned.*

## 5. Corrections the survey found owed in the tree (apply at M1)

1. **Cosyn–Weiss gate (`tests/test_tagged.cpp:492-548`)** — the mapping
   A_T∥ = −2·A_zz^wf must be re-derived (CW Eq. 6.12 is the ordinary
   (n₊₁ + n₋₁ − 2n₀)/Σ ratio, i.e. +1·A_zz^wf). If the independent
   re-derivation confirms it, `build_amp2` (`src/core/tagged.cpp:388-428`)
   lacks the i^L phase CDKS state explicitly ("φ₂(p) < 0 due to the i^L
   factor"), the S–D interference sign in the tagged sector is inverted, and
   `b1_nuclear.hpp:335` (which writes +U W/√2, the CDKS sign) may carry the
   opposite sign from the tagged sector. **This is being re-derived
   independently before anything is changed.**

   > **RESOLVED AND APPLIED, 2026-09-06** (`07_cw_sign_investigation.md`,
   > `../open_items/run_2026-09-06/phase_CW_numbers.md`). Every clause of this
   > item was confirmed. The mapping is **+1**, exactly and for every θ_k, f₂/f₀
   > and α_p; CW's −2 is the value of their angular factor at θ_k = 0, which
   > `A_zz^wf` already carries. `build_amp2` did lack the i^L phase, the tagged
   > S–D interference sign was inverted, and `b1_nuclear` was the sector in the
   > right. **Fixed with one line** in `src/core/tagged.cpp` `build_amp2` — the
   > phase `(-1)^floor(L/2)`, the observable relative part of φ_L = i^L ψ_L —
   > and `rad_[2]` / `Wave::psi()` were **not** negated, so ψ₂ = +W stays the
   > stored convention and the two tests asserting it still pass. Measured on
   > the fixed library: `max|A_zz^wf − CW Eq. (6.12)| = 8.881784e−16` over all
   > 280 × 96 = 26 880 grid cells on **both** deuteron controls, against
   > **2.740499e+00** before; TABLE II's three rows −1.937124 / +0.999313 /
   > +0.967340 against CW's −2 / +1 / +1 (they read +0.617024 / −0.318307 /
   > −1.656113 before). The shipped observable moved: ⁶Li A_zz^tag at
   > k = 0.20 GeV, acceptance-weighted at the YR high-acceptance optics,
   > **+0.8450 → −1.2069** (Hulthén β = 0.30) and **+0.4518 → −0.5191**
   > (VMC AV18). ⁷Li does not move at all (one L = 1 wave), and neither does
   > the spin-blind rate (≤ 4.0e−16 relative). The gate itself is rewritten on
   > the **AV18** control CW quote TABLE II for, per `07` §8, and carries a
   > regression guard. *(2026-09-23: `tagged.json`'s port gate against
   > `polligen` is restored in every block too — the sibling took the same
   > phase; `../open_items/run_2026-09-23/phase_A_port_gate.md`.)*
2. **George–Knutson** — technique misattributed at every site (see #8).

   > **APPLIED 2026-09-23** (`../open_items/run_2026-09-23/phase_B2_nuclear.md` §5, §8). Code:
   > `include/lipolgen/cluster_config.hpp` (three `///` blocks, line count kept);
   > `tests/test_cluster_config.cpp` T22's name, `MESSAGE` and comment. Docs
   > (G-1 … G-16): `PHYSICS_CHANNELS.md` [GK99] and two further η sites,
   > `00_in_tree_checks.md` (C-1 moved to Table E; E-18; §8; §10),
   > `03_data_nuclear.md`, `04_theory.md`, `02_data_nucleon_deuteron.md`,
   > `01_generators.md`, `../references/{REFERENCES,00_corpus,01_nucleon-deuteron-data,01_li-nuclear-data}.md`,
   > `../OPEN_ITEMS_SOLUTIONS.md` §11.2, `../USAGE.md` §9, and dated notes in three
   > run records. **Not applied:** G-17, the outward-facing Mäntysaari draft —
   > the author's, registry row 21.
3. **eSTARlight** — the claim line "benchmarks `coherent.hpp`'s channel rate"
   is false: eSTARlight is exclusive ρ/φ/J/ψ with 85–97 % of its rate at
   Q² < 0.1 where `coherent.hpp` generates nothing; it is a rate SCALE for
   exclusive VM, not a check on the M_X ≥ 1.2 GeV continuum channel.

   > **APPLIED 2026-09-23** (`../open_items/run_2026-09-23/phase_B3_chain_rc.md` §2, §6.2). The exact
   > sentence exists nowhere; its equivalents were corrected. Measured from
   > `estarlight_li6_q2_floors()`: J/ψ 85.2 %, φ 95.4 %, ρ 97.2 % of the rate is at
   > Q² < 0.1 GeV², and `make_config(channel="coherent").scenario.q2_min` = 0.7.
   > Sites: `include/lipolgen/coherent.hpp` (`EstarlightLi6Row` comment and the
   > ESTARLIGHT SCOPE block), `tests/test_coherent.cpp` (comment),
   > `validation/o5_a2_reach.py` (docstring), `00_in_tree_checks.md` D-4,
   > `01_generators.md` §1 and §2.7, `PHYSICS_CHANNELS.md` (the eSTARlight row and
   > [53]), `OPEN_ITEMS_SOLUTIONS.md` §11.1, `README.md`, `DEVELOPMENT_PLAN.md` (two).
   > **Not applied:** the Mäntysaari draft's line 67 (outward-facing; registry row 21).
4. **POLRAD ADGH entry** — scope overstated in five places, one stale
   number; the three numbers themselves reproduce (re-downloaded, re-driven).

   > **APPLIED 2026-09-23 — with a correction to this item** (`../open_items/run_2026-09-23/phase_B3_chain_rc.md`
   > §3, §6.3). Re-downloaded (sha256 `83703668…1ea7b`; the recorded `curl` now
   > needs a browser user agent) and re-driven with POLRAD's own `ffdeu`/`qunc8`:
   > rows 1 and 3 reproduce to every printed digit, **row 2 does NOT** —
   > σ_u = −1.0303e−03, not −1.001e−03 (+2.93 %), σ_q/σ_u = +0.0623, not +0.0642.
   > So "the three numbers reproduce" held for two. The D-3 row of
   > `00_in_tree_checks.md` now states what is gated (G_M(0) at 1e−7, the sign;
   > magnitudes 20 % only at the two x < 0.1 rows), and row 2 is corrected at
   > every site found by a tree-wide grep: `tests/test_rc.cpp` T8(c′) (value, ratio, comments — su/POLRAD
   > 0.9548, still inside the 20 % gate), `include/lipolgen/rc.hpp` (two comments),
   > `src/core/rc.cpp` (one), `polrad_transcription_check.md` (two), the 2026-09-02 and
   > 2026-09-03 phase records (one each), `run_2026-09-03/SUMMARY.md` (two), `run_2026-09-03/STATUS.md` (one),
   > `OPEN_ITEMS_SOLUTIONS.md` (two), `README.md` (one), the D-3 row of `00_in_tree_checks.md`, and `docs/PHYSICS_CHANNELS.md` (one, the polarised-QE row — plus the second half of `run_2026-09-03/STATUS.md`'s sentence — both missed by the Documents stage and corrected by its fix stage the same day) (+0.062; factors 67 / ≈ 255).
5. **`b1_default_li6.json`** is a self-pin dumped from LiPolGen's own C++ —
   label it so; it is not a reference of any kind.

   > **APPLIED 2026-09-23** (provenance field + README section; numeric blocks
   > byte-identical; sha256 d7bd8ce6… → 8373db8e…; `../open_items/run_2026-09-23/phase_B3_chain_rc.md` §4).
   > Both dump scripts now keep the label on regeneration
   > (`validation/dump_b1_default_li6.py` writes the `provenance` key,
   > `validation/dump_polligen_reference.py` writes the README section) — both
   > re-run into a scratch directory on 2026-09-23 reproduced every reference
   > file and `validation/README.md` byte for byte. *(2026-09-26: the b1 script
   > keeps the file's label only while x, Q², the tables and the kernel are
   > byte-identical; moved numbers are refused without
   > `--accept-changed-numbers`, which writes a dated SELF-PIN label, and
   > `--check` writes nothing. Both scripts now write atomically — the polligen
   > dump the whole set or nothing. No reference number moved.)* Sites that called it a
   > reference now say self-pin: `PHYSICS_CHANNELS.md`, `USAGE.md` (`--b1-model`
   > table), `README.md`, and dated notes in the 2026-09-03 registry prose and
   > phase records.

## 6. What cannot be benchmarked until data exists (`06_critic.md` §2)

| # | observable | closest proxy | distance |
|---|---|---|---|
| U-1 | b₁(⁶Li), b₂(⁶Li) | b₁ᵈ (HERMES; CDKS/Miller) | A = 2 → 6 through `LI6_B1_PER_NUCLEON` = 2/6 — a modelling ASSUMPTION (inert α), not a convention |
| U-2 | tagged tensor asymmetry with an α/t spectator | Cosyn–Weiss A_T∥ with a NUCLEON spectator | different spectator, different wave function; and see §5.1 |
| U-3 | coherent ⁶Li tensor cos 2φ / a₂ | Mäntysaari *et al.* polarized-DEUTERON a₂(\|t\|) | the deuteron's quadrupole is 3.5× ⁶Li's and of the opposite sign; O5 is a closed-form estimate, not a Good–Walker amplitude |
| U-4 | ⁷Li rank-2 sector | Jaffe–Manohar (formalism only); Fu–Sun–Dong GPD forward limits | no number for ⁷Li anywhere; the sector is identically zero in-tree |
| U-5 | b₃, b₄, Δ (double-helicity-flip gluon) | Detmold–Shanahan lattice A₂ for the φ meson | a different hadron |
| U-6 | tensor-sector radiative corrections | Gakh–Shekhovtsova (zero citations, one Q² panel, deuteron) | no calculation for any A > 2 |
| U-7 | cluster-spectator Glauber FSI | Ciofi degli Atti–Kaptari ³He(e,e′d)X | the only cluster-spectator FSI calculation; a d spectator on A = 3 |
| U-8 | the α–d D-wave from data | George–Knutson η | refuted as a benchmark; η is a relabelling of the quadrupole dial |
| U-9 | A_zz(⁶Li) inclusive | the relation A_zz = −(2/3) b₁/F₁ (four sources agree) | a convention gate on the RELATION, not on either side |
| U-10 | ⁶Li elastic FF shape in the RC tail | F_q(0), F_m(0) on measured moments | the C0 SHAPE is a model band (now: the UVa density is a data-derived shape, and it lies OUTSIDE the [ho, vmc-ft] band on every priced tail number — `../open_items/run_2026-09-23/phase_B2_nuclear.md` §3.3) |
| U-11 | the spin bookkeeping | nothing external today | #1 above (wired 2026-09-23): the bookkeeping now has an external anchor, EPIOS Table II, passing at residual 0; the anchor is for an atomic-beam deuteron source, not for lithium |
| U-12 | polarized ⁶Li QE/elastic tails | 133 unpolarized QE points | the tensor QE tail is priced, not computed |

## 7. The change → tier map (what a diff must re-run)

- `sf.hpp`, `lhapdf_sf.cpp`, `mstw_sf.cpp`, any PDF-set version → T1, T2, T3-EMC
- `b1_nuclear.*`, `cluster.*`, `cluster_config.*`, `tagged.*`, `data/vmc/**` → T2, T3
- `breakup.*`, `spectator.*`, `fsi.*`, `triton_sf.*` → T3-cluster, T4-tagged
- `fsi.*` → T2 (rows 10 and 11 evaluate `GlauberFsiWeight` on the deuteron control; added 2026-10-26)
- `coherent.*`, the Pomeron tier, `pythia_bridge.*` → T4-inclusive, T4-VM, T6
- `rc.*` → T4-RC, T2, T3 (HERMES b₁ was RC-corrected — the comparison states what RC it assumes; T3 since 2026-10-26: `HoSpin1FF` lives in `rc.*` and rows 5, 6, 15 and `t3_li6_rms_devries` evaluate it)
- `spin.*`, `bookkeeping.*`, `sampler.*`, `rng.*` → T5 (and T1 #1)
- `hepmc_writer.*`, `cli.py`, `export.py` → T6

As code since 2026-09-26: `validation/benchmarks/tiers.py --since REV` lists
the harnesses a diff re-runs, and `make_report.py --since REV` runs them;
`python/tests/test_bench_report.py` fails if its transcription drifts from
the list above. Two rules are its own, not this section's, and it prints them
as such: a changed harness re-runs itself, and a changed vendored file
re-runs every harness that names it. A changed file no pattern here matches
is printed as UNMAPPED, not guessed.

## 8. The three normalisation rules (`06_critic.md` §5.2), on every harness file

1. Never compare two b₁ values without naming both normalisations AND the
   A-scaling assumption (0.5 per-deuteron→per-nucleon; 2/6 the inert-α
   assumption; CDKS's x-to-2 convention).
2. Nuclear PDF grids are the average nucleon: divide by ½(F₂ᵖ + F₂ⁿ), always,
   and assert it in the test.
3. Cross sections on a nucleus are per nucleus; structure functions on a
   nucleus are per nucleon. Nothing in either convention is written on the
   file — the harness header writes it.
