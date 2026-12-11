<!-- SPDX-License-Identifier: GPL-3.0-or-later -->
# Run 2026-12-11 — status board

The three decisions run 2026-11-17 left for the author, answered on
2026-12-11 ("go with your recommendations"): L1, L2 and L3 the author's
decisions; their details and L4 the supervisor's readings and choices under
those words, each with its reason in `DECISIONS.md`; implemented by Opus
workers under the supervising session. Branch `claude/run-2026-10-26`, on
top of `5c47c33`.

| phase | items | state | commit | what | record |
|---|---|---|---|---|---|
| A — the decisions recorded | L1–L4 | DONE | (this commit) | the author's words quoted; three decisions and one reading, each with its reason, its details declared before any number, what moves and what does not | `DECISIONS.md` |
| P1 — the NLO evaluation, at class level | L1 (a)–(c), (e), (f) | TODO | | the O(α_s) coefficient functions of F₂ and g₁ as an option of `LhapdfSF` / `LhapdfG1` (default leading order, bit for bit); the formulas verified by their moments and an independent Python convolution; accuracy and cost against the declared numbers; nothing on the run surface moves | `phase_P1_nlo_evaluation.md` |
| P2 — the run surface at NLO | L1 (d), (g) | TODO | | the default and `--sf-order`; `lo` byte-identical to before; every default number re-taken with a date; the four report rows and one new figure; the documents' numbers | `phase_P2_run_surface.md` |
| P3 — b₂ follows F₂ | L2 | TODO | | the kernel option and `--b2-relation`; `callan-gross` byte-identical to before; the rank-2 numbers, the band rows and the refusals re-measured | `phase_P3_b2_relation.md` |
| P4 — the pre-flight gives way | L3 | TODO | | the CLI refusal removed, the sampler's kept; tests re-pointed; the quoted numbers re-measured after L1 and L2 | `phase_P4_preflight.md` |
| V — verification | all | TODO | | two adversarial lenses over the implemented tree, one skeptic each | `phase_V_verification.md` |
| F — fixes | all | TODO | | every finding applied or refuted with the reason | `phase_V_verification.md` |
| S — summary | | TODO | | the one page | `SUMMARY.md` |
