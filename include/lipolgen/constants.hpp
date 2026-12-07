// SPDX-License-Identifier: GPL-3.0-or-later
#ifndef LIPOLGEN_CONSTANTS_HPP
#define LIPOLGEN_CONSTANTS_HPP

/// \file constants.hpp
/// Single definition of every physics convention constant of LiPolGen.
///
/// Mirrors `polli_fastsim.asymmetries`, `polli_fastsim.structure`,
/// `polli_fastsim.beams`, `polli_fastsim.polarized`, `polli_fastsim.delta_models`
/// and `polligen.xsec`.  Nothing physical is defined twice anywhere else in
/// the library (docs/CONVENTIONS.md).

namespace lipolgen {

/// Sign of the tensor RATE (b1, b2) sector -- the single place it is set.
///
///   -1  THE CONVENTION OF THIS PROGRAM SINCE 2026-08-29 (author decision,
///       plans/08 D1): the LITERATURE one, as written by Cosyn, Roldan Tomei,
///       Sosa and Zec, EPJ A 61 (2025) 83 (arXiv:2410.12764) Eq. (27) and
///       used by HERMES,
///
///           Azz = -(2/3) b1/F1     (axis along q, Bjorken limit)
///
///       with P_zz = n+ + n- - 2 n0 the tensor polarization, i.e. b1 > 0
///       means the m = 0 state is the one with the LARGER cross section.
///   +1  the repository's own private convention until that date -- the
///       sibling's docs/Discussions.pptx p.5, a transcription of the JLab
///       LOI's Eq. (9) (arXiv:1803.11206) long called Hoodbhoy-Jaffe-
///       Manohar's (R1, 2026-10-27), giving Azz = +(2/3) b1/F1.  Kept
///       reachable by setting this constant back: nothing else knows it.
///
/// The decision was taken on the literature and not on a new derivation.
/// The two differ by the sign of b1 itself, so |Azz| and the whole Delta
/// (cos 2phi) sector are unaffected; what flips is the sign of Azz at fixed
/// b1, of the by-product kappa of the spin-state ratio, and of any b-sector
/// subtraction built on kappa -- including the O(gamma^2) tensor leakage into
/// cos 2phi (`InclusiveKernel::Options::tensor_gamma`), which is why that
/// switch was gated on this decision.  `tests/test_xsec.cpp` pins the
/// identity it controls, in Cosyn's own form.
inline constexpr double TENSOR_LL_SIGN = -1.0;

/// Fine-structure constant, exactly as `polli_fastsim.structure.ALPHA_EM`.
inline constexpr double ALPHA_EM = 1.0 / 137.036;

/// (hbar c)^2 in GeV^2 * pb.
inline constexpr double GEV2_TO_PB = 0.3894e9;

/// hbar c [GeV fm]: THE one conversion between fm^-1 and GeV (0.19733, the
/// value BeAGLE and the Ciofi degli Atti-Simula transcription carry).  Single
/// definition; `coherent.hpp`'s `GEV_PER_FM_INV` is an alias of it and
/// `triton_sf.hpp` converts the CS coefficients with it.
inline constexpr double HBARC_GEV_FM = 0.19733;

/// Per-nucleon target mass used for gamma = 2 M x / Q (`polligen.xsec`).
/// FREE-nucleon mass, because x is per-nucleon; the bound-nucleon mass
/// would move gamma^2 by 1.0 %.
inline constexpr double M_NUCLEON = 0.9383;

/// Proton mass used by the gamma-matching of `polli_fastsim.beams`.
inline constexpr double PROTON_MASS = 0.938272088;

/// Electron mass [GeV], the PDG value.  ONE definition, per
/// docs/CONVENTIONS.md ("no physics number is hard-coded in two places"):
///   * `src/hepmc/hepmc_writer.cpp` stamps it as the GENERATED mass of an
///     electron the core builds massless, so that Geant4/DD4hep does not
///     nudge E by O(10 ppm) to satisfy E^2 - p^2 >= m_e^2;
///   * `rc.hpp`'s `RcOptions::m_lepton` defaults to it and is READ by
///     `RcTailModel::PolradFull` -- implemented since 2026-09-06, so the
///     reservation this bullet used to describe is discharged: it is the m^2
///     of C_{1,2}(tau), of the infrared factor F_IR and of lambda_s, i.e.
///     what regulates the s- and p-peaks (`src/core/rc.cpp`,
///     `polrad_full_sigma_el` / `polrad_full_sigma_qe_u`).  The two t-peak
///     tails read no lepton mass, so `PipelineConfig::validate()` refuses a
///     non-default `m_lepton` on those two, and (D5) on ANY model where no
///     tail is built.  `hepmc_writer` and `PolradFull` are its two consumers.
/// The literal is unchanged from the one it replaces (tests/test_hepmc.cpp
/// and python/tests/test_hepmc.py pin the written value).
inline constexpr double M_ELECTRON = 0.51099895e-3;

/// Ring rigidity cap, expressed as the top proton momentum [GeV].
inline constexpr double PROTON_TOP_MOMENTUM = 275.0;

/// EPIOS synchronisation windows (arXiv:2510.10794 pp. 12-13).
inline constexpr double EPIOS_GAMMA_BYPASS = 43.5;
inline constexpr double EPIOS_GAMMA_SHIFT_LO = 118.0;
inline constexpr double EPIOS_GAMMA_SHIFT_HI = 293.0;

/// b1 NORMALISATION.  Every consumer here pairs b1 with a per-NUCLEON F1, but
/// the two digitized deuteron curves are NOT normalised to the same thing, so
/// since 2026-09-03 they no longer share one applied factor.  The arbiter is
/// docs/open_items/run_2026-09-03/phase_A_miller_normalisation.md, whose
/// pivot is that HERMES's PUBLISHED b1_d -- the data both camps plot against
/// -- is per NUCLEON, because their Eq. (5) divides by an F1_d built from
/// F2_d = (F2_p + F2_n)/2 (confirmed by inverting their own Table II in all
/// six bins).
///
/// 1/A at A = 2: the conversion of a per-DEUTERON b1 into a per-NUCLEON one.
inline constexpr double B1_PER_DEUTERON_TO_PER_NUCLEON = 0.5;

/// Applied to `tables::kB1Miller` by `toy_b1()` (sf.cpp).  Miller (PRC
/// 89:045203) is PER DEUTERON: his Eq. (1) number densities are "in a target
/// hadron", his Eq. (5) is a light-cone correlator in the normalised deuteron
/// state, and Eq. (6)'s 1/2 is fully consumed by the quark-spin average of a
/// SPINLESS pion (q_up = q_down = Delta q / 2), so no 1/A is left anywhere in
/// Eqs. (1)/(5)/(6)/(20).  LIKELY, NOT CERTAIN -- his Table I transcribes
/// HERMES's per-nucleon numbers unrescaled, his Fig. 5 overlays them on this
/// curve and he tunes P_6q to one of them, so the paper is self-inconsistent
/// by exactly this factor and only the author (or a numerical reproduction of
/// his Eq. (20)) can close it.  Keeping 0.5 is the status quo; it is recorded
/// as an AUTHOR DECISION in docs/OPEN_ITEMS_SOLUTIONS.md section 10.
inline constexpr double B1_MILLER_TABLE_TO_PER_NUCLEON =
    B1_PER_DEUTERON_TO_PER_NUCLEON;

/// Applied to `tables::kB1CdksQ2p5` by `b1_convolution()` (sf.cpp).  CDKS
/// (PRD 95:074036) is ALREADY per nucleon -- their Eq. (10) spectral function
/// carries an explicit 1/A, the text under their Eq. (16) says in words "the
/// structure function b1 is defined by the one per nucleon", their f(y) is
/// normalised to ONE nucleon and their F1^N = (F1_p + F1_n)/2 -- so the
/// column is NOT converted.  CERTAIN.  This was 0.5 until 2026-09-03, which
/// made `CdksB1` a factor 2 low; `cdks_b1_raw_per_nucleon()` (b1_nuclear.hpp)
/// existed to route around it and is now merely a second name for the same
/// normalisation.
inline constexpr double B1_CDKS_TABLE_TO_PER_NUCLEON = 1.0;

/// Rank-2 transfer of the embedded deuteron's tensor polarization to 6Li, the
/// quadrature `TaggedModel(li6_alpha_channel(..)).tensor_dilution()`: HULTHEN at P_D_LI6
/// (1 - 0.9 P_D = 0.921970, pinned at 1e-4; 0.9219467 before the 2026-09-06 S-D
/// sign fix) and VMC AV18+UX (0.98257587, pinned to the literal at 5e-7, test_tagged.cpp).
inline constexpr double LI6_B1_RANK2_TRANSFER_HULTHEN = 0.921947;  // pre-A1, polligen's
inline constexpr double LI6_B1_RANK2_TRANSFER_VMC = 0.982576;      // the default wave's
/// A1 (2026-11-03): the inclusive b1 / A_zz read the VMC value, x1.06576 (6Li only since J1, 2026-11-10: the deuteron's slot is MillerB1, unmapped) (the old one
/// via `default_inclusive_kernel(..., b1_transfer)`).  UNQUANTIFIED SYSTEMATIC: the
/// non-cluster depletion taking the vector sector from the cluster 0.887 to the
/// six-body 0.848 (4.4 %) has no rank-2 counterpart, so none is applied here.
inline constexpr double LI6_B1_RANK2_TRANSFER = LI6_B1_RANK2_TRANSFER_VMC;
inline constexpr double LI6_B1_LEGACY_TRANSFER = 0.87;  ///< pre-2026-08-28 VECTOR 1 - 1.5 P_D: wrong rank for b1
inline constexpr double LI6_B1_PER_NUCLEON = 2.0 / 6.0;  ///< 6Li: two polarized nucleons of six

/// Sather-Schmidt bag-model sum-rule coefficient (PRD 42:1424):
/// int_0^1 x Delta dx = C_BAG * alpha_s(Q2).
inline constexpr double C_BAG = -0.012;

/// Normalisation of the double-helicity-flip (gluon transversity) cos 2phi
/// term -- the single place it is set.  0.5 SINCE 2026-10-27 (author decision
/// D4, docs/open_items/run_2026-10-27/DECISIONS.md): the kernel's term is
///
///   a_2 = -DELTA_COS2PHI_NORM (1-y)/y^2 c_eff(m) sin^2(theta_S) Delta/D_phi,
///
/// so Delta is Jaffe and Manohar's double-helicity-flip amplitude A_{+-,-+}
/// normalised like F1 = (1/3) sum_H A_{+H,+H}: Jaffe-Manohar PLB 223 (1989) 218
/// Eq. (16) (preprint CTP#1712 numbering), Sather-Schmidt PRD 42 (1990) 1424
/// Eq. (A7), Detmold-Shanahan PRD 94 (2016) 014507 Eq. (5), Ma-Wang-Zhang
/// arXiv:1306.6693 Eq. (23).  A Delta or a moment quoted in those papers' units
/// enters as printed (`C_BAG` above among them).  1.0 is the JLab LOI's Eq. (9)
/// (arXiv:1803.11206), twice that, carried from the first port to D4; setting
/// it back, with `DELTA_CONVENTION` below, is the whole of the reversal.
/// `tests/test_xsec.cpp` pins the value and closed form (docs/CONVENTIONS.md).
inline constexpr double DELTA_COS2PHI_NORM = 0.5;
/// The provenance label: `meta["delta_convention"]` of `Pipeline.generate()`
/// (so of every .npz the CLI writes; no HepMC3 file carries it) and the CLI run
/// banner.  It names the 1/2: the static_assert makes the two change together.
inline constexpr const char* DELTA_CONVENTION =
    "jaffe-manohar-1989; cos2phi coefficient -(1/2)(1-y)/y^2 (D4, 2026-10-27)";
static_assert(DELTA_COS2PHI_NORM == 0.5, "DELTA_CONVENTION names the 1/2");

/// The valence window over which the two polarized-EMC camps are put on a
/// common 7Li baseline (`polli_fastsim.polarized.POLEMC_VALENCE_WINDOW`).
inline constexpr double POLEMC_VALENCE_WINDOW_LO = 0.35;
inline constexpr double POLEMC_VALENCE_WINDOW_HI = 0.65;

/// pi, spelled once (M_PI is not standard C++).
inline constexpr double kPi = 3.14159265358979323846;

/// K1 (2026-11-17; docs/open_items/run_2026-11-17/DECISIONS.md K1 -- the
/// author's decision; the scale is the supervisor's choice (a) under it): the
/// reference scale Q0^2 [GeV2] at which the run surface reads a digitized
/// deuteron b1 table (MillerB1, CdksB1) as the ratio b1/F1,
/// b1(x, Q2) = b1_table(x) F1(x, Q2) / F1(x, Q0^2), so b1/F1 (the leading-order A_zz) does not
/// depend on Q2 at fixed x (K1 (2026-11-17) V/F (2026-12-07), PHYSICS-2: the generated tensor asymmetry still moves with Q2 through R, because b2 = 2x b1 stands against F2 = 2x F1 (1 + R) -- x1.15 between Q2 = 10 and 1897 GeV2 with the default toy R, at every x (the frozen table: x2.68 at x = 0.7 on the deuteron); below 1 % through y; docs/open_items/run_2026-11-17/DECISIONS.md, the K1 notes of 2026-12-07, item 1).  2.5 GeV2: where Kumano's weight-function fit
/// (PRD 82, 017501: "about the average Q2 of the HERMES measurements") and
/// CDKS's curve meet the HERMES data; inside the shipped CT18NLO grid (floor
/// 1.677 GeV2).  An approximation, not a derivation (b1 and F1 need not evolve
/// alike).  `InclusiveKernel::Options::b1_reference_q2` (0 = the frozen
/// table, the class-level default); `PipelineConfig::b1_reference_q2`, CLI
/// `--b1-ref-q2`.
inline constexpr double B1_REFERENCE_Q2 = 2.5;

}  // namespace lipolgen

#endif  // LIPOLGEN_CONSTANTS_HPP
