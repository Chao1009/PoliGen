<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Run 2026-11-17 — status board

The three items run 2026-11-10 left for the author, answered on 2026-11-17
("1. go with your recommendation, is it physics-based? 2. OK. 3. sounds
good. Any gaps need to be closed? If so, continue working on them"): K1 the
author's decision; its details and K2–K4 the supervisor's readings and
choices under those words, each with its reason in `DECISIONS.md`;
implemented by Opus workers under the supervising session. Branch
`claude/run-2026-10-26`, on top of `f104682`.

| phase | items | state | commit | what | record |
|---|---|---|---|---|---|
| A — the decisions recorded | K1–K4 | DONE | `a1f2b4d` | the author's words quoted; the answer to "is it physics-based?"; four entries, each with its reason, what moves and what does not | `DECISIONS.md` |
| P1 — the b₁ ratio reading | K1 | DONE | `b2ade77` | `Options::b1_reference_q2` (class level 0 = frozen), run default 2.5 and `--b1-ref-q2`; b₁/F₁ Q²-independent to 2.2e−16; `--b1-ref-q2 0` byte-identical to `a1f2b4d` on 48 runs; d confinement 3.87e−7 → 1.66e−9 (cfg 1), ⁶Li 3 → 0 cells outside the domain; HERMES χ²(b₁) 5.26 → 6.24, FAIL → FAIL; report 3 changes (HERMES only) | `phase_P1_b1_ratio.md` |
| P2 — what K1 leaves to re-take | K1 notes, K4 | DONE (the K1 (c) note stopped, moved to P3) | `714dd06` | K1 (d) note done (helper default 2.5 on spin 1; 2 report rows moved, statuses kept); new row `t5_b1_spin1_domain` PASS (+ figure), HERMES legend fits; stale documents re-taken with dated clauses; the K1 (c) note NOT implemented — two of its clauses conflict on z ≥ 1 (the CDKS column runs to 1.59, the convolution's F₁ᵈ is 0 there), both readings measured, for the supervisor (ruled 2026-11-23: the zero rule stands, `DECISIONS.md`); the worker was stopped by a machine restart during its last gates, which the supervisor finished on 2026-11-23 | `phase_P2_after_k1.md` |
| P3 — K1 inside `li6-convolution` | K1 (c) notes | DONE | `45fee62` | `Li6ConvolutionOptions::deuteron_b1_reference_q2` (default 0 = frozen, class level bit for bit), the run surface hands `--b1-ref-q2` to it (kernel option 0); C++ = the Python replication to 2.2e−16; at Q₀² −4.9e−3 / −5.4e−2 of b₁ at x = 0.871 / 0.955; top cell b₁/F₁ 42.85 → 3.60; ×2 band row on ct18nlo builds at x_max 0.95; `--b1-ref-q2 0` byte-identical to pre; price r1998 ×0.96803 → ×0.94627; build time ×1.80 (above 1.5, reported); report 0 changes | `phase_P3_convolution.md` |
| V — verification | all | DONE | `bfedb61` | two read-only lenses over `f104682..45fee62` and one skeptic each (2026-12-07): 12 findings (10 stand, 2 in part) and 8 additions, no blocker, no wrong number or default run — false or overstated sentences: the generated A_zz still moves with Q² through R (×1.15, 10 → 1897 GeV²), the toy pair "bit for bit" only at `--b1-ref-q2 0`, the pre-flight's reason false on `--unpol-sf toy` `li6-convolution`, two causes in the P1 / P3 records | `phase_V_verification.md` |
| F — fixes | all | DONE | `bfedb61` | the supervisor's dispositions applied as wording: same-line dated clauses, dated corrections in P1 / P3, three runtime texts (the knob row's reason, the sampler's cure, the pre-flight's sentence); no behaviour, default or pin moved; A/B: every array, `meta` key and HepMC3 file identical, the knob reason moved on 69 / 69 as predicted; gates green (443 / 17 247 342; 1597 / 162; report 0 changes, 16 / 8 / 0; bench 382 / 1; OFF 424) | `phase_V_verification.md` |
| S — summary | | DONE | (this commit) | the one page: K1 the author's, its details, K2–K4 and the dated notes the supervisor's; what moved and what it measured; the report 16 / 8 / 0; V/F; four items for the author | `SUMMARY.md` |

## For the author

Exposed by the run, not decided (the reasons and numbers in `SUMMARY.md`):

1. The generated tensor asymmetry still moves with Q² through R: K1 made b₁/F₁ independent of Q², but b₂ = 2x·b₁ stands against F₂ = 2xF₁(1 + R) — ×1.15 between Q² = 10 and 1897 GeV² with the default R (the frozen table: ×2.68 at x = 0.7). Recommendation: let b₂ follow F₂, as its own decision (it raises every rank-2 rate by up to 1 + R, 15 % at Q² = 10 GeV²).
2. The leading-order evaluation of the NLO sets (K4 item 1) is still the largest gap the report shows. Recommended as the first item of the next run.
3. The supervisor's rulings of this run, each reversible: K1 inside `li6-convolution` with the zero on z ≥ 1 and its ×1.80 build time (`--b1-ref-q2 0` undoes both); the CLI pre-flight that refuses `cdks` / `li6-convolution` above `--x-max` 0.95 also where the sampler would build (recommendation: let it give way to the sampler's computed refusal, in a later run); the helper's default; the new report row; Q₀² = 2.5 GeV².
4. Smaller, each recorded: a HepMC3 file does not say which b₁ reading made it; the deuteron's top row is above the bound at 2.5 GeV² itself; the convolution's top row stays outside the spin-1 domain; the HERMES row still FAILS (χ²(b₁) 6.24 / 6); the example program keeps the frozen table; `price_defaults.png` not re-drawn.
