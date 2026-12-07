// SPDX-License-Identifier: GPL-3.0-or-later
// Integration layer: the `Pipeline` end-to-end gates (plans/05 step 5.D).
//
// Per-event four-momentum and charge conservation for every channel, the
// spectator spectrum against the TaggedModel marginals, the Roman-Pot tag
// fractions against the published Python numbers, the acceptance-weighted
// A_zz^tag closure (the C++ shape of
// evgen/tests/test_tagged.py::test_tagged_rate_asymmetry_matches_analytic plus
// evgen/scripts/money_tagged_azz.py's folded closure), the 7Li
// <P2(cos theta_k)> = -T/5 polarimeter, the coherent <|t|> and tag acceptance,
// bit-identity of the inclusive path with InclusiveGenerator::run_n, thread
// determinism and a HepMC3 round trip.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include "check_close.hpp"
#include "lipolgen/asymmetries.hpp"
#include "sf_test_support.hpp"  // D7: pipeline.hpp and the toy_config() rule

#ifdef LIPOLGEN_HAVE_HEPMC3  // the tier's macro: headers present != writer built
#define LIPOLGEN_TEST_HEPMC 1
#include <HepMC3/GenEvent.h>
#include <HepMC3/GenParticle.h>
#include <HepMC3/ReaderAscii.h>
#include "lipolgen/hepmc_writer.hpp"
#endif

using namespace lipolgen;

namespace {

constexpr double kPZ = 0.7, kPZZ = 0.6;
constexpr ClusterWaveSource kHulthen = ClusterWaveSource::Hulthen;   // D6 pins

/// One built pipeline per (channel, config, optics, n_events, plan, wave) key:
/// the tagged model's tables and the sampler grids cost more than the events.
struct Key {
  PipelineChannel ch;
  int config;
  OpticsChoice optics;
  std::uint64_t n;
  int plan_id;
  ClusterWaveSource wave;
  bool operator<(const Key& o) const {
    return std::tie(ch, config, optics, n, plan_id, wave) <
           std::tie(o.ch, o.config, o.optics, o.n, o.plan_id, o.wave);
  }
};

RunPlan plan_of(int plan_id) {
  switch (plan_id) {
    case 0: return tensor_thirds_plan(kPZ, kPZZ);
    case 1: return helicity_flip_plan(1.5, kPZ, kPZZ);
    case 2: {  // one PURE ion state M = +1, unpolarized electron
      SpinCategory c("pure+1", 1.0, {1.0, 0.0, 0.0}, 0, 0.0, 0.0, 0.0, 1.0);
      return RunPlan({c}, 0.0, 1.0, 1.0);
    }
    default: break;
  }
  throw std::runtime_error("unknown plan id");
}

const Pipeline& pipe(PipelineChannel ch, int config, OpticsChoice optics,
                     std::uint64_t n, int plan_id,
                     ClusterWaveSource wave = PipelineConfig().cluster_wave) {
  static std::map<Key, std::shared_ptr<Pipeline>> cache;
  const Key key{ch, config, optics, n, plan_id, wave};
  const auto it = cache.find(key);
  if (it != cache.end()) return *it->second;
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = ch;
  const std::string iso = channel_isotope(ch);
  cfg.isotope = iso.empty() ? "6Li" : iso;
  cfg.beam_config = config;
  cfg.optics_choice = optics;
  cfg.n_events = n;
  cfg.cluster_wave = wave;   // the run default unless a caller names one
  // A coarser grid than the 100x72 default (the grid is P3's gate, not ours).
  cfg.grid.nx = 40;
  cfg.grid.nq2 = 28;
  auto p = std::make_shared<Pipeline>(cfg, plan_of(plan_id));
  cache.emplace(key, p);
  return *p;
}

/// Worst |residual| / |p_in| over the four components.
double relative_residual(const Event& ev) {
  const Vec4 r = momentum_residual(ev);
  const Vec4 s = momentum_scale(ev);
  const double scale = std::fabs(s.e);
  return std::max(std::max(std::fabs(r.e), std::fabs(r.px)),
                  std::max(std::fabs(r.py), std::fabs(r.pz))) / scale;
}

double p2(double c) { return 0.5 * (3.0 * c * c - 1.0); }

}  // namespace

// ------------------------------------------------- conservation, all channels

TEST_CASE("pipeline: a TILTED fill and a spin-dependent struck-cluster term "
          "are refused together on a tagged channel") {
  // `InclusiveKinematicsSource::plan_for` builds the struck cluster's pure
  // category at theta_S = phi_S = 0 WHATEVER the ion fill's axis is (the
  // Python's `_pure_category` does the same), so the fill's axis reaches a
  // tagged event through the SPECTATOR rotation alone.  That is exact while
  // the struck-cluster DIS kernel is spin-blind and silently wrong when it is
  // not.  MEASURED 2026-09-16 (6Li config 1, seed 1, helicity-flip at
  // P_e = 0.7): the INCLUSIVE channel's asymmetry goes -5.741406e-04 at
  // theta_S = 0 to exactly 0 at theta_S = pi/2, as P2(cos) requires, while
  // tagged-6Li-alpha's `sigma_per_category_pb` came back BIT-IDENTICAL at
  // both tilts -- and `--plan transverse-tensor --inclusive-b1` ran, and
  // recorded `inclusive_b1` as READ, while applying the struck deuteron's b1
  // with P2(cos 0) = +1 on a fill sitting at P2(cos 90 deg) = -1/2.
  //
  // The constructor refuses that combination now.  This case pins BOTH
  // halves: what is refused, and -- the half that matters more -- how little
  // is refused.
  auto tagged_cfg = [](bool inclusive_b1) {
    PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    cfg.channel = PipelineChannel::TaggedLi6Alpha;
    cfg.isotope = "6Li";
    cfg.n_events = 64;
    cfg.grid.nx = 20;
    cfg.grid.nq2 = 14;
    cfg.struck.inclusive_b1 = inclusive_b1;
    return cfg;
  };
  // A tilted fill carrying a polarized electron: no SHIPPED plan is shaped
  // like this (transverse-tensor and tensor-flip are the only two that tilt
  // and both carry P_e = 0), so it is built by hand, which is exactly the
  // route a caller would take.
  const SpinCategory tilted_pe("tilt-pe", 1.0, {1.0, 0.0, 0.0}, +1, 0.7,
                               kPi / 2.0, 0.0, 1.0);
  const SpinCategory tilted_blind("tilt-blind", 1.0, {1.0, 0.0, 0.0}, 0, 0.0,
                                  kPi / 2.0, 0.0, 1.0);
  const SpinCategory upright_pe("up-pe", 1.0, {1.0, 0.0, 0.0}, +1, 0.7,
                                0.0, 0.0, 1.0);

  SUBCASE("P_e != 0 on a tilted fill is refused on every tagged channel") {
    // P_e IS read on all three: measured the same day, `sigma_per_category_pb`
    // moves between P_e = 0 and 0.7 on each (asymmetry -1.72e-03 6Li-alpha,
    // +6.41e-04 7Li-alpha, -5.73e-03 d-p; on the Hulthen waves, the default then).
    CHECK_THROWS_AS(Pipeline(tagged_cfg(false), RunPlan({tilted_pe}, 0.0, 1.0,
                                                        1.0)),
                    std::runtime_error);
  }

  SUBCASE("inclusive_b1 on a tilted fill is refused where it is READ ...") {
    CHECK_THROWS_AS(Pipeline(tagged_cfg(true),
                             RunPlan({tilted_blind}, 0.0, 1.0, 1.0)),
                    std::runtime_error);
  }

  SUBCASE("... and NOT where it is inert") {
    // `inclusive_b1` is read on tagged-6Li-alpha ALONE: the struck clusters
    // of tagged-7Li-alpha and tagged-d-p are spin 1/2 (dis_target = triton
    // resp. free neutron), `InclusiveKernel::tables` opens no rank-2 sector
    // there and the knob is measurably bit-for-bit inert -- which is what
    // `Pipeline::knob_provenance` already reports.  Refusing a tilted fill
    // for a knob that does nothing would be a false refusal with a false
    // reason attached, so it is not refused.
    PipelineConfig dp = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    dp.channel = PipelineChannel::TaggedDeuteronP;
    dp.isotope = "d";
    dp.n_events = 64;
    dp.grid.nx = 20;
    dp.grid.nq2 = 14;
    dp.struck.inclusive_b1 = true;
    CHECK_NOTHROW(Pipeline(dp, RunPlan({tilted_blind}, 0.0, 1.0, 1.0)));
  }

  SUBCASE("NOTHING SPIN-BLIND AND NOTHING UPRIGHT MOVES, bit for bit") {
    // The refusal is a configuration-time test on (sin theta_S, P_e,
    // inclusive_b1) and touches no number.  Every combination below ran
    // before it existed and still runs; the two shipped TILTED plans are
    // built here by name so that a future plan gaining a P_e would fail this
    // case rather than surprise a user.
    const RunPlan tt = transverse_tensor_plan(kPZZ);
    const RunPlan tf = tensor_flip_plan(kPZZ);
    for (const RunPlan* rp : {&tt, &tf}) {
      for (const SpinCategory& c : rp->categories()) {
        CHECK(c.pe == 0.0);              // the reason they are still allowed
        CHECK(std::fabs(std::sin(c.theta_s)) > 1e-12);   // they DO tilt
      }
      CHECK_NOTHROW(Pipeline(tagged_cfg(false), *rp));
    }
    // An UPRIGHT fill with a polarized electron, and an upright fill with
    // inclusive_b1 on the channel that reads it: both untouched.
    CHECK_NOTHROW(Pipeline(tagged_cfg(false),
                           RunPlan({upright_pe}, 0.0, 1.0, 1.0)));
    CHECK_NOTHROW(Pipeline(tagged_cfg(true),
                           RunPlan({upright_pe}, 0.0, 1.0, 1.0)));
    // ... and the rate a tilted spin-blind tagged run computes is EXACTLY the
    // rate the untilted one computes, which is the fact the header states and
    // the reason the refusal is needed at all: the DIS side never saw the
    // tilt.  Bit for bit, not to a tolerance.
    const Pipeline up(tagged_cfg(false),
                      RunPlan({SpinCategory("up-blind", 1.0, {1.0, 0.0, 0.0},
                                            0, 0.0, 0.0, 0.0, 1.0)},
                              0.0, 1.0, 1.0));
    const Pipeline tilt(tagged_cfg(false),
                        RunPlan({tilted_blind}, 0.0, 1.0, 1.0));
    REQUIRE(up.sigma_per_category_pb().size() == 1);
    CHECK(up.sigma_per_category_pb()[0] == tilt.sigma_per_category_pb()[0]);
  }

  SUBCASE("the refusal names the three ways out") {
    try {
      Pipeline(tagged_cfg(true), RunPlan({tilted_blind}, 0.0, 1.0, 1.0));
      FAIL("expected a refusal");
    } catch (const std::runtime_error& e) {
      const std::string msg = e.what();
      CHECK(msg.find("theta_S") != std::string::npos);
      CHECK(msg.find("inclusive_b1 = true") != std::string::npos);
      CHECK(msg.find("SPIN-BLIND") != std::string::npos);
      CHECK(msg.find("UNTILTED") != std::string::npos);
      CHECK(msg.find("inclusive channel") != std::string::npos);
    }
  }
}

TEST_CASE("pipeline: every channel conserves four-momentum and charge") {
  struct Row { PipelineChannel ch; int cfg; const char* what; int plan; };
  const Row rows[] = {
      {PipelineChannel::Inclusive, 1, "inclusive 6Li (per-nucleon balance)", 0},
      {PipelineChannel::TaggedLi6Alpha, 1, "6Li alpha tag", 0},
      {PipelineChannel::TaggedLi7Alpha, 1, "7Li alpha tag", 1},
      {PipelineChannel::TaggedDeuteronP, 1, "d(e,e'p) control", 0},
      {PipelineChannel::CoherentLi6, 1, "coherent 6Li", 0},
  };
  for (const Row& row : rows) {
    const std::string what = row.what;
    CAPTURE(what);
    const Pipeline& p = pipe(row.ch, row.cfg,
                             OpticsChoice::YellowReportHighAcceptance, 20000,
                             row.plan);
    double worst_p = 0.0, worst_q = 0.0;
    std::uint64_t n = 0;
    p.for_each([&](const Event& ev) {
      ++n;
      worst_p = std::max(worst_p, relative_residual(ev));
      worst_q = std::max(worst_q, std::fabs(charge_residual(ev)));
      // structural: the beams are first and the record is self-consistent
      REQUIRE(ev.particles.size() >= 4);
      CHECK(ev.particles[0].role == Role::BeamElectron);
      CHECK(ev.particles[1].role == Role::BeamIon);
      REQUIRE(ev.find(Role::ScatteredElectron) != nullptr);
      REQUIRE(ev.find(Role::HadronicX) != nullptr);
      // C1: X is the whole hadronic final state and must be TIMELIKE on
      // EVERY channel.  `Pipeline::add_hadronic_x` used to clip a spacelike
      // residual to a massless X; it throws now, so this is a second, direct
      // statement of the same invariant.
      const Particle* px = ev.find(Role::HadronicX);
      CHECK(px->p.m2() >= 0.0);
      CHECK(px->mass >= 0.0);
      CHECK_CLOSE_AT(px->mass * px->mass, px->p.m2(), 1e-9, 1e-12);
      CHECK(ev.kin.q2 > 0.0);
      CHECK(ev.kin.y > 0.0);
      CHECK(ev.kin.y < 1.0);
    });
    CHECK(n == 20000);
    MESSAGE(what << ": worst relative |dP| = " << worst_p
                     << ", worst |dQ| = " << worst_q);
    CHECK(worst_p < 1e-9);
    CHECK(worst_q < 1e-12);
  }
}

TEST_CASE("pipeline: a tagged event carries the off-shell struck cluster T2 needs") {
  const Pipeline& p = pipe(PipelineChannel::TaggedLi6Alpha, 1,
                           OpticsChoice::YellowReportHighAcceptance, 5000, 0);
  REQUIRE(p.tagged_channel() != nullptr);
  Event ev = p.event(0);
  const Particle* spec = ev.find(Role::Spectator);
  const Particle* clus = ev.find(Role::StruckCluster);
  REQUIRE(spec != nullptr);
  REQUIRE(clus != nullptr);
  CHECK(spec->pdg == 1000020040);        // alpha
  CHECK(clus->pdg == 1000010020);        // embedded deuteron
  CHECK(clus->status == Status::Intermediate);
  CHECK(spec->status == Status::Final);
  // The spectator is on shell and the struck cluster is not.  The tolerance
  // is 1e-9, not 1e-12: E^2 - p^2 at E = 400 GeV against m^2 = 14 GeV^2 is a
  // cancellation of five orders of magnitude, so double precision leaves
  // ~1e-12 of relative accuracy in m^2 no matter how exactly the boost was
  // done (the boost itself is checked below, on the four-vectors).
  CHECK_CLOSE(spec->p.m2(), spec->mass * spec->mass, 1e-9);

  StruckCluster sc;
  REQUIRE(struck_cluster_of(ev, *p.tagged_channel(), sc));
  CHECK(sc.virtuality < 0.0);            // impulse approximation
  CHECK(sc.alpha_s > 0.0);
  CHECK(sc.alpha_s < 6.0);
  CHECK_CLOSE(sc.alpha_s + sc.alpha_x, 6.0, 1e-12);
  CHECK(sc.p_per_nucleon_eff > 0.0);
  // P_ion - p_spec is the record's own struck cluster, to the last bit
  const Vec4 d = (ev.particles[1].p - spec->p) - clus->p;
  CHECK(std::fabs(d.e) < 1e-9);
  CHECK(std::fabs(d.pz) < 1e-9);
  MESSAGE("6Li alpha tag, event 0: M_X^2 = " << sc.m2 << " GeV^2, virtuality "
          << sc.virtuality << " GeV^2, alpha_s = " << sc.alpha_s
          << ", p_per_nucleon_eff = " << sc.p_per_nucleon_eff << " GeV");
}

// ------------------------------------------------------ spectator spectrum

TEST_CASE("pipeline: the tagged spectator spectrum is the TaggedModel marginal") {
  // ONE PURE ion state and an unpolarized electron, so the per-(M, m_S) rates
  // are pop_M * P(m_S|M) exactly (the struck-cluster DIS cross section carries
  // no m_S dependence without an inclusive b1 and without a helicity term) and
  // the k, cos(theta_k) marginals of the generated sample are the model's own
  // n_M(k, c) k^2 to the last cell.
  const std::size_t n_ev = 200000;
  const Pipeline& p = pipe(PipelineChannel::TaggedLi6Alpha, 1,
                           OpticsChoice::YellowReportHighAcceptance, n_ev, 2);
  const TaggedModel& m = *p.tagged_model();
  const std::vector<double>& n1 = m.n_of_kc(1.0);

  // The sampler draws a (k, c) CELL by inverse CDF and then places the event
  // UNIFORMLY inside it (`TaggedModel::sample_kc_one`: k_[ik] +- dk/2,
  // c_[ic] +- dc/2), so the marginal is exact cell by cell and the histogram
  // bins have to be unions of whole cells or the comparison measures the
  // binning, not the sampler.  280 k cells -> 28 bins of 10, 96 c cells ->
  // 16 bins of 6.
  const int kper = 10, cper = 6;
  const int nkb = static_cast<int>(m.nk()) / kper;
  const int ncb = static_cast<int>(m.nc()) / cper;
  REQUIRE(static_cast<std::size_t>(nkb * kper) == m.nk());
  REQUIRE(static_cast<std::size_t>(ncb * cper) == m.nc());
  const double k_edge0 = m.k()[0] - 0.5 * m.dk();
  const double kbw = kper * m.dk();

  std::vector<double> hk(nkb, 0.0), hc(ncb, 0.0);
  std::uint64_t n = 0;
  p.for_each([&](const Event& ev) {
    ++n;
    // k is folded through fabs at the bottom cell, which is why the lowest
    // bin has to catch everything below its own upper edge.
    int bk = static_cast<int>((ev.kin.k - k_edge0) / kbw);
    if (bk < 0) bk = 0;
    if (bk < nkb) hk[static_cast<std::size_t>(bk)] += 1.0;
    const int bc = static_cast<int>((ev.kin.cos_theta_k + 1.0) * 0.5 * ncb);
    if (bc >= 0 && bc < ncb) hc[static_cast<std::size_t>(bc)] += 1.0;
  });
  REQUIRE(n == n_ev);

  std::vector<double> ek(nkb, 0.0), ec(ncb, 0.0);
  double tot = 0.0;
  for (std::size_t ik = 0; ik < m.nk(); ++ik) {
    const double k2 = m.k()[ik] * m.k()[ik];
    const std::size_t bk = ik / kper;
    for (std::size_t ic = 0; ic < m.nc(); ++ic) {
      const double w = n1[ik * m.nc() + ic] * k2;
      tot += w;
      ek[bk] += w;
      ec[ic / cper] += w;
    }
  }

  auto chi2 = [&](const std::vector<double>& h, const std::vector<double>& e,
                  int& ndf) {
    double c2 = 0.0;
    ndf = 0;
    for (std::size_t i = 0; i < h.size(); ++i) {
      const double mu = static_cast<double>(n_ev) * e[i] / tot;
      if (mu < 20.0) continue;
      const double d = h[i] - mu;
      c2 += d * d / mu;
      ++ndf;
    }
    return c2;
  };
  int ndf_k = 0, ndf_c = 0;
  const double c2k = chi2(hk, ek, ndf_k);
  const double c2c = chi2(hc, ec, ndf_c);
  MESSAGE("spectator marginals vs TaggedModel::n_of_kc over " << n_ev
          << " events: chi2/ndf(k) = " << c2k << "/" << ndf_k
          << " = " << c2k / ndf_k << ", chi2/ndf(cos theta_k) = " << c2c << "/"
          << ndf_c << " = " << c2c / ndf_c);
  REQUIRE(ndf_k > 10);
  REQUIRE(ndf_c > 10);
  CHECK(c2k / ndf_k < 2.0);
  CHECK(c2c / ndf_c < 2.0);
}

// ------------------------------------------------------------ tag fractions

TEST_CASE("pipeline: 6Li alpha Roman-Pot tag fractions reproduce the Python") {
  // The published numbers (evgen/scripts/money_tagged_azz.py, plans/09 B2) at
  // 10 x 99.5 GeV/u: 0.0247 at the YR high-acceptance optics, 0.3061 at the
  // lithium tagging optics with the 18x275 pot levers everywhere (the pricing
  // before 2026-08-29) and 0.2545 with the per-configuration levers, the default
  // since -- both checked: the pair is the whole content of the lever change.
  // D6 (2026-10-29): a port comparison with that HULTHEN prototype, so it runs
  // the `--cluster-wave hulthen` option by name, not the run default (VMC).
  const std::uint64_t n_ev = 400000;
  const Pipeline& p = pipe(PipelineChannel::TaggedLi6Alpha, 1,
                           OpticsChoice::YellowReportHighAcceptance, n_ev, 0, kHulthen);
  const double p_u = p.beam_config().ion_momentum_per_nucleon;
  const Optics ha = optics_for(OpticsChoice::YellowReportHighAcceptance, "6Li", p_u);
  const Optics tg = optics_for(OpticsChoice::Tagging, "6Li", p_u);
  const Optics tl = optics_for(OpticsChoice::TaggingLegacyLevers, "6Li", p_u);
  const std::string pc = p.pot_config();

  std::uint64_t a = 0, b = 0, c = 0, n = 0;
  p.for_each([&](const Event& ev) {
    ++n;
    a += rp_tagged(ev, ha, pc);
    b += rp_tagged(ev, tl, pc);
    c += rp_tagged(ev, tg, pc);
  });
  const double f_ha = static_cast<double>(a) / n;
  const double f_tl = static_cast<double>(b) / n;
  const double f_tg = static_cast<double>(c) / n;
  MESSAGE("6Li alpha tag at 10 x 99.5 over " << n << " events: "
          << "YR high-acceptance " << f_ha << " (Python 0.0247), "
          << "tagging/18x275 levers " << f_tl << " (Python 0.3061), "
          << "tagging/per-config levers " << f_tg << " (Python 0.2545)");
  CHECK_CLOSE(f_ha, 0.0247, 0.10);
  CHECK_CLOSE(f_tl, 0.3061, 0.10);
  CHECK_CLOSE(f_tg, 0.2545, 0.10);
  // the tagging optics buys acceptance with luminosity: a factor 13 at this
  // configuration, which is the programme statement of Report 4
  CHECK(tg.lumi_fraction < 0.09);
  CHECK(ha.lumi_fraction == 1.0);
}

TEST_CASE("pipeline: the 7Li alpha tag is optics-blind") {
  // R = 0.856 puts the 7Li alpha in the MIDDLE of the Roman-Pot momentum
  // window, so it never has to clear the near-beam envelope and its acceptance
  // barely moves with the optics (plans/09 B3).  Python (Hulthen alpha-t, so
  // D6, 2026-10-29: pinned on that option by name), same fills and 2e5 events:
  //     YR   0.9655 / 0.9735 / 0.9788
  //     tag  0.9803 / 0.9929 / 0.9944
  const double py_ha[3] = {0.9655, 0.9735, 0.9788};
  const double py_tg[3] = {0.9803, 0.9929, 0.9944};
  for (int ci = 0; ci < 3; ++ci) {
    CAPTURE(ci);
    const Pipeline& p = pipe(PipelineChannel::TaggedLi7Alpha, ci,
                             OpticsChoice::YellowReportHighAcceptance, 100000, 1, kHulthen);
    const double p_u = p.beam_config().ion_momentum_per_nucleon;
    const Optics ha = optics_for(OpticsChoice::YellowReportHighAcceptance, "7Li", p_u);
    const Optics tg = optics_for(OpticsChoice::Tagging, "7Li", p_u);
    std::uint64_t a = 0, b = 0, n = 0;
    p.for_each([&](const Event& ev) {
      ++n;
      a += rp_tagged(ev, ha, p.pot_config());
      b += rp_tagged(ev, tg, p.pot_config());
    });
    const double f_ha = static_cast<double>(a) / n;
    const double f_tg = static_cast<double>(b) / n;
    MESSAGE("7Li alpha tag, config " << ci << " (" << p.beam_config().label()
            << "): YR " << f_ha << " (Python " << py_ha[ci] << "), tagging "
            << f_tg << " (Python " << py_tg[ci] << ")");
    CHECK_CLOSE(f_ha, py_ha[ci], 0.05);
    CHECK_CLOSE(f_tg, py_tg[ci], 0.05);
    CHECK(f_tg / f_ha < 1.05);   // optics-blind: at most +5 %
  }
}

// -------------------------------------------------------------- A_zz^tag

TEST_CASE("pipeline: A_zz^tag(k) closes on the acceptance-weighted truth") {
  // The C++ shape of money_tagged_azz.py's folded closure.  Tensor-thirds
  // fills, events routed through the far-forward windows, the Roman-Pot
  // (main window + near-beam tail) thirds estimator vs the spectator momentum
  // k, against
  //     A_zz^acc(bin) = sum_{k in bin, c} eps(k,c) [n_+1 + n_-1 - 2 n_0] k^2
  //                   / sum_{k in bin, c} eps(k,c) [n_+1 + n_-1 +   n_0] k^2,
  // i.e. `tagged.azz_tensor_curve_weighted` averaged over the bin the way the
  // marker is, which is the comparison the Python's own 8e6-event run makes.
  //
  // That the thirds estimator returns the WAVE-FUNCTION asymmetry exactly is
  // an identity of the fill pattern: for the three tensor-thirds fills,
  // p^+ + p^- - 2 p^0 = P_zz (1, -2, 1) and p^+ + p^- + p^0 = (1, 1, 1) over
  // m = +1, 0, -1, so the P_zz divides out and only the m-dependence of the
  // spectator density is left (test_tagged.py::test_tagged_rate_asymmetry_
  // matches_analytic pins it k-INTEGRATED).  D6 (2026-10-29): on the HULTHEN
  // option by name -- ndf >= 8 was declared on its spectrum; VMC gives 7 at YR.
  const std::uint64_t n_ev = 1200000;
  const int nb = 12;
  const double klo = 0.0, khi = 0.6, kw = (khi - klo) / nb;

  for (int which = 0; which < 2; ++which) {
    const OpticsChoice oc = which == 0
                                ? OpticsChoice::YellowReportHighAcceptance
                                : OpticsChoice::Tagging;
    const Pipeline& p = pipe(PipelineChannel::TaggedLi6Alpha, 1, oc, n_ev, 0, kHulthen);
    REQUIRE(p.plan().categories().size() == 3);

    std::vector<std::vector<double>> cnt(3, std::vector<double>(nb, 0.0));
    p.for_each([&](const Event& ev) {
      if (!rp_tagged(ev, p.optics(), p.pot_config())) return;
      const int b = static_cast<int>((ev.kin.k - klo) / kw);
      if (b < 0 || b >= nb) return;
      cnt[static_cast<std::size_t>(ev.spin.bunch)][static_cast<std::size_t>(b)] += 1.0;
    });

    const TaggedModel& m = *p.tagged_model();
    const std::vector<double> eps = acceptance_weights(
        m, p.beam_config().ion_momentum_per_nucleon, p.optics(),
        p.pot_config(), 64);
    const std::vector<double>& np1 = m.n_of_kc(1.0);
    const std::vector<double>& n00 = m.n_of_kc(0.0);
    const std::vector<double>& nm1 = m.n_of_kc(-1.0);
    std::vector<double> num(nb, 0.0), den(nb, 0.0);
    for (std::size_t ik = 0; ik < m.nk(); ++ik) {
      const int b = static_cast<int>((m.k()[ik] - klo) / kw);
      if (b < 0 || b >= nb) continue;
      const double k2 = m.k()[ik] * m.k()[ik];
      for (std::size_t ic = 0; ic < m.nc(); ++ic) {
        const std::size_t j = ik * m.nc() + ic;
        const double w = eps[j] * k2;
        num[static_cast<std::size_t>(b)] += w * (np1[j] + nm1[j] - 2.0 * n00[j]);
        den[static_cast<std::size_t>(b)] += w * (np1[j] + nm1[j] + n00[j]);
      }
    }

    double chi2 = 0.0, worst = 0.0;
    int ndf = 0;
    for (int b = 0; b < nb; ++b) {
      const std::size_t i = static_cast<std::size_t>(b);
      const double n = cnt[0][i] + cnt[1][i] + cnt[2][i];
      if (n < 400.0 || !(den[i] > 0.0)) continue;
      const double a = estimators::azz_thirds(cnt[0][i], cnt[1][i], cnt[2][i], kPZZ);
      const double truth = num[i] / den[i];
      const double err = err_azz(n, kPZZ);
      const double pull = (a - truth) / err;
      chi2 += pull * pull;
      worst = std::max(worst, std::fabs(pull));
      ++ndf;
      MESSAGE("  " << p.optics().name << "  k = " << (klo + (b + 0.5) * kw)
              << "  n = " << n << "  A_zz = " << a << " +- " << err
              << "  truth " << truth << "  pull " << pull);
    }
    MESSAGE(p.optics().name << ": chi2/ndf = " << chi2 << "/" << ndf << " = "
            << chi2 / ndf << ", worst |pull| = " << worst);
    REQUIRE(ndf >= 8);
    CHECK(chi2 / ndf < 3.0);
    CHECK(worst < 4.0);
  }
}

TEST_CASE("pipeline: the tagged RATE asymmetry is the diluted inclusive Azz") {
  // The direct port of test_tagged.py::test_tagged_rate_asymmetry_matches_
  // analytic: with an INCLUSIVE b1 in the struck-cluster kernel (the
  // `li6_sampler` fixture's `b1_func=toy_b1`), the per-pure-ion-state accepted
  // cross sections satisfy
  //     (s_+1 + s_-1 - 2 s_0)/(s_+1 + s_-1 + s_0)
  //         = tensor_dilution * <Azz>_{sigma-weighted over the DIS cells}.
  // The wave-function part integrates to zero over 4 pi, so only the DIS-side
  // b1 survives here; the k-RESOLVED asymmetry of the test above is the other
  // half of the same physics and is why the generator's default kernel has no
  // inclusive b1 (money_tagged_azz.py, 2026-08-29).
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = PipelineChannel::TaggedLi6Alpha;
  cfg.isotope = "6Li";
  cfg.beam_config = 1;
  cfg.n_events = 1;
  cfg.struck.inclusive_b1 = true;
  cfg.grid.nx = 24;
  cfg.grid.nq2 = 18;
  cfg.grid.x_min = 1e-3;
  cfg.grid.x_max = 0.5;
  cfg.grid.q2_min = 1.5;
  cfg.grid.q2_max = 100.0;

  std::vector<SpinCategory> cats;
  const std::vector<double> pops[3] = {{1, 0, 0}, {0, 1, 0}, {0, 0, 1}};
  for (int i = 0; i < 3; ++i) {
    cats.push_back(SpinCategory("s" + std::to_string(i), 1.0, pops[i], 0, 0.0,
                                0.0, 0.0, 1.0 / 3.0));
  }
  const Pipeline p(cfg, RunPlan(cats, 0.0, 0.0, 1.0));
  const std::vector<double>& s = p.sigma_per_category_pb();
  const double measured = (s[0] + s[2] - 2.0 * s[1]) / (s[0] + s[2] + s[1]);

  // sigma-weighted <Azz> over the struck cluster's accepted cells
  const InclusiveSampler& inner = p.dis_sampler();
  double wsum = 0.0, asum = 0.0;
  for (std::size_t c = 0; c < inner.n_cells(); ++c) {
    const double x = inner.x_cells()[c], q2 = inner.q2_cells()[c];
    const double y = y_from_xq2(x, q2, inner.s());
    const SFTables& t = inner.tables()[c];
    const double w = inner.cell_xsec_pb()[c];
    wsum += w;
    asum += w * azz(t.b1, t.f1, t.f2, x, y);
  }
  const double expected = p.tagged_model()->tensor_dilution() * (asum / wsum);
  MESSAGE("tagged rate asymmetry " << measured << " vs diluted inclusive "
          << expected << " (tensor dilution "
          << p.tagged_model()->tensor_dilution() << ")");
  CHECK_CLOSE(measured, expected, 2e-2);
}

// ------------------------------------------------------------ 7Li polarimeter

TEST_CASE("pipeline: 7Li generated events give <P2(cos theta_k)> = -T/5") {
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = PipelineChannel::TaggedLi7Alpha;
  cfg.isotope = "7Li";
  cfg.beam_config = 1;
  cfg.n_events = 300000;
  cfg.grid.nx = 40;
  cfg.grid.nq2 = 28;
  for (double t : {-0.6, -0.3, 0.0, 0.3, 0.6}) {
    CAPTURE(t);
    const std::array<double, 4> pops = spin32_populations(0.0, t, 0.0);
    const SpinCategory cat("t", 1.5,
                           {pops[0], pops[1], pops[2], pops[3]}, 0, 0.0, 0.0,
                           0.0, 1.0);
    const Pipeline p(cfg, RunPlan({cat}, 0.0, 0.0, t));
    double sum = 0.0;
    std::uint64_t n = 0;
    p.for_each([&](const Event& ev) {
      ++n;
      sum += p2(ev.kin.cos_theta_k);
    });
    const double got = sum / n;
    // sigma of the mean: P2 on the P-wave density has variance ~ 0.2
    const double err = 0.45 / std::sqrt(static_cast<double>(n));
    MESSAGE("7Li T = " << t << ": <P2> = " << got << " +- " << err
            << ", -T/5 = " << (-t / 5.0));
    CHECK(std::fabs(got + t / 5.0) < 4.0 * err);
  }
}

// --------------------------------------------------------------- coherent

TEST_CASE("pipeline: the coherent channel reproduces <|t|> = 1/B and the tag") {
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = PipelineChannel::CoherentLi6;
  cfg.isotope = "6Li";
  cfg.beam_config = 1;
  cfg.n_events = 300000;
  cfg.grid.nx = 40;
  cfg.grid.nq2 = 28;
  // The lithium TAGGING optics: at the Yellow Report envelope the near-beam
  // cut on the intact 6Li is 1.07 GeV and exp(-B pT_cut^2) is 1e-25, so the
  // coherent recoil is only measurable at the de-squeezed working point.
  cfg.optics_choice = OpticsChoice::Tagging;
  const Pipeline p(cfg, tensor_thirds_plan(kPZ, kPZZ));

  const double p_u = p.beam_config().ion_momentum_per_nucleon;
  const CoherentScenario& sc = cfg.coherent;
  double sum_t = 0.0, t_max_seen = 0.0;
  std::uint64_t n = 0, acc = 0;
  p.for_each([&](const Event& ev) {
    ++n;
    sum_t += ev.kin.t;
    t_max_seen = std::max(t_max_seen, ev.kin.t);
    acc += rp_tagged(ev, p.optics(), p.pot_config());
    CHECK(ev.channel == Channel::CoherentLi6);
    CHECK(ev.find(Role::IntactRecoil) != nullptr);
  });

  // <|t|> of the exponential truncated at t_max
  const double b = sc.slope_b, tm = cfg.coherent_t_max;
  const double e_tm = std::exp(-b * tm);
  const double mean_t = 1.0 / b - tm * e_tm / (1.0 - e_tm);
  const double err_t = (1.0 / b) / std::sqrt(static_cast<double>(n));
  const double got_t = sum_t / n;

  // The tag acceptance.  `CoherentScenario::tag_acceptance_angular` is the
  // ISOTROPIC closed form exp(-B pT_cut^2), i.e. the recoil clearing a CIRCLE
  // of radius n_sigma sigma_h.  The pots are planar and `Optics::clears` is a
  // RECTANGLE -- |theta_x| > env_x OR |theta_y| > env_y -- whose inside
  // strictly contains the inscribed circle, so the true acceptance is lower.
  // The exact rectangle acceptance is a one-dimensional quadrature: at fixed
  // recoil azimuth the event is inside the rectangle iff
  //     |t| <= [pz tan(min(env_x/|cos phi|, env_y/|sin phi|))]^2,
  // and the |t| integral of B exp(-B|t|) truncated at t_max is closed form.
  const Optics& o = p.optics();
  const double pz = 6.0 * p_u;
  const int nphi = 2048;
  double inside = 0.0;
  for (int i = 0; i < nphi; ++i) {
    const double phi = (i + 0.5) * 2.0 * kPi / nphi;
    const double ca = std::fabs(std::cos(phi)), sa = std::fabs(std::sin(phi));
    const double tx = ca > 1e-12 ? std::tan(o.envelope_x() / ca) : 1e300;
    const double ty = sa > 1e-12 ? std::tan(o.envelope_y() / sa) : 1e300;
    const double pt_thresh = pz * std::min(tx, ty);
    const double t_thresh = std::min(pt_thresh * pt_thresh, tm);
    inside += (1.0 - std::exp(-b * t_thresh)) / (1.0 - e_tm);
  }
  const double want_acc = 1.0 - inside / nphi;
  const double got_acc = static_cast<double>(acc) / n;
  const double err_acc =
      std::sqrt(want_acc * (1.0 - want_acc) / static_cast<double>(n));
  const double circle =
      sc.tag_acceptance_angular(o.sigma_theta, p_u, 6, o.n_sigma);
  MESSAGE("coherent: sigma = " << p.sigma_pb() << " pb, <|t|> = " << got_t
          << " +- " << err_t << " (truncated exponential " << mean_t
          << ", 1/B = " << 1.0 / b << "); tag at " << o.name << " = "
          << got_acc << " +- " << err_acc << " (rectangle " << want_acc
          << ", inscribed circle exp(-B pT_cut^2) = " << circle
          << ", pT_cut = " << o.pt_cut_for(pz) << " GeV)");
  CHECK(t_max_seen <= tm);
  CHECK(std::fabs(got_t - mean_t) < 4.0 * err_t);
  CHECK(std::fabs(got_acc - want_acc) < 4.0 * err_acc);
  CHECK(got_acc < circle);           // the rectangle is the tighter cut
  CHECK(p.sigma_pb() > 0.0);
  // ... and at the Yellow Report envelope nothing at all is tagged
  const Optics yr = optics_for(OpticsChoice::YellowReportHighAcceptance, "6Li", p_u);
  std::uint64_t yr_acc = 0;
  p.for_each([&](const Event& ev) { yr_acc += rp_tagged(ev, yr, p.pot_config()); });
  CHECK(yr_acc == 0);
  MESSAGE("coherent tag at " << yr.name << ": " << yr_acc << " / " << n
          << " (analytic exp(-B pT_cut^2) = "
          << sc.tag_acceptance_angular(yr.sigma_theta, p_u, 6, yr.n_sigma) << ")");
}

// ------------------------------------------------- determinism and identity

TEST_CASE("pipeline: the inclusive path is bit-identical to InclusiveGenerator::run_n") {
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = PipelineChannel::Inclusive;
  cfg.isotope = "6Li";
  cfg.beam_config = 1;
  cfg.n_events = 20000;
  cfg.grid.nx = 40;
  cfg.grid.nq2 = 28;
  const RunPlan plan = tensor_thirds_plan(kPZ, kPZZ);
  const Pipeline p(cfg, plan);

  // The generator on the pipeline's own sampler; the aliasing deleter keeps
  // ownership with the pipeline.
  const std::shared_ptr<const InclusiveSampler> shared(
      &p.dis_sampler(), [](const InclusiveSampler*) {});
  const InclusiveGenerator gen(shared);

  std::vector<Event> a, b;
  a.reserve(20000);
  b.reserve(20000);
  p.for_each([&](const Event& ev) { a.push_back(ev); });
  gen.run_n(plan, cfg.n_events, cfg.seed, [&](const Event& ev) { b.push_back(ev); },
            cfg.run);
  REQUIRE(a.size() == b.size());
  REQUIRE(a.size() == 20000);
  for (std::size_t i = 0; i < a.size(); ++i) {
    REQUIRE(a[i].particles.size() == b[i].particles.size());
    CHECK(a[i].number == b[i].number);
    CHECK(a[i].spin.category == b[i].spin.category);
    CHECK(a[i].kin.x == b[i].kin.x);      // bit-identical, not "close"
    CHECK(a[i].kin.q2 == b[i].kin.q2);
    CHECK(a[i].kin.phi == b[i].kin.phi);
    CHECK(a[i].spin.m_ion == b[i].spin.m_ion);
    for (std::size_t j = 0; j < a[i].particles.size(); ++j) {
      CHECK(a[i].particles[j].pdg == b[i].particles[j].pdg);
      CHECK(a[i].particles[j].p.e == b[i].particles[j].p.e);
      CHECK(a[i].particles[j].p.px == b[i].particles[j].p.px);
      CHECK(a[i].particles[j].p.py == b[i].particles[j].p.py);
      CHECK(a[i].particles[j].p.pz == b[i].particles[j].p.pz);
    }
  }
}

TEST_CASE("pipeline: threaded generation is bit-identical to single-threaded") {
  const PipelineChannel chans[3] = {PipelineChannel::Inclusive,
                                    PipelineChannel::TaggedLi6Alpha,
                                    PipelineChannel::CoherentLi6};
  for (PipelineChannel ch : chans) {
    const std::string chname = pipeline_channel_name(ch);
    CAPTURE(chname);
    const Pipeline& p = pipe(ch, 1, OpticsChoice::YellowReportHighAcceptance,
                             30000, 0);
    std::vector<Event> ref;
    ref.reserve(30000);
    p.for_each([&](const Event& ev) { ref.push_back(ev); });
    for (unsigned nt : {2u, 3u, 8u}) {
      std::vector<Event> got;
      got.reserve(30000);
      p.for_each([&](const Event& ev) { got.push_back(ev); }, nt, 777);
      REQUIRE(got.size() == ref.size());
      bool same = true;
      for (std::size_t i = 0; i < ref.size() && same; ++i) {
        if (got[i].number != ref[i].number ||
            got[i].particles.size() != ref[i].particles.size() ||
            got[i].kin.x != ref[i].kin.x || got[i].kin.phi != ref[i].kin.phi ||
            got[i].kin.k != ref[i].kin.k || got[i].kin.t != ref[i].kin.t ||
            got[i].weight != ref[i].weight) {
          same = false;
          break;
        }
        for (std::size_t j = 0; j < ref[i].particles.size(); ++j) {
          const Vec4& u = got[i].particles[j].p;
          const Vec4& v = ref[i].particles[j].p;
          if (u.e != v.e || u.px != v.px || u.py != v.py || u.pz != v.pz) {
            same = false;
            break;
          }
        }
      }
      CHECK(same);
    }
    // ... and so is the pull API, and a direct index lookup
    Pipeline& mut = const_cast<Pipeline&>(p);
    mut.rewind();
    Event ev;
    std::size_t i = 0;
    while (mut.next(ev)) {
      REQUIRE(i < ref.size());
      CHECK(ev.number == ref[i].number);
      CHECK(ev.kin.x == ref[i].kin.x);
      ++i;
    }
    CHECK(i == ref.size());
    const Event mid = p.event(12345);
    CHECK(mid.kin.x == ref[12345].kin.x);
    CHECK(mid.number == ref[12345].number);
  }
}

TEST_CASE("pipeline: cross sections are share-invariant and counts follow shares") {
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = PipelineChannel::TaggedLi6Alpha;
  cfg.isotope = "6Li";
  cfg.beam_config = 1;
  cfg.lumi_pb = 20.0;
  cfg.poisson = false;
  cfg.grid.nx = 40;
  cfg.grid.nq2 = 28;
  const RunPlan plan = tensor_thirds_plan(kPZ, kPZZ);
  const Pipeline p1(cfg, plan);
  // the same plan with the m0-enriched share boosted by 20 %
  const Pipeline p2(cfg, with_offset(plan, "azz0", 0.2));
  REQUIRE(p1.sigma_per_category_pb().size() == 3);
  for (std::size_t k = 0; k < 3; ++k) {
    CHECK_CLOSE(p2.sigma_per_category_pb()[k], p1.sigma_per_category_pb()[k],
                1e-15);
  }
  // ... and a Scenario run_share moves counts, never pb
  PipelineConfig cfg3 = cfg;
  cfg3.scenario.run_share = 0.25;
  const Pipeline p3(cfg3, plan);
  for (std::size_t k = 0; k < 3; ++k) {
    CHECK_CLOSE(p3.sigma_per_category_pb()[k], p1.sigma_per_category_pb()[k],
                1e-15);
  }
  // counts are lumi_fraction * lumi * sigma
  for (std::size_t k = 0; k < 3; ++k) {
    const double mu = p1.lumi_per_category_pb()[k] * p1.sigma_per_category_pb()[k];
    CHECK(p1.counts()[k] == static_cast<std::uint64_t>(std::llround(mu)));
  }
  CHECK(p2.counts()[2] > p1.counts()[2]);
  MESSAGE("tagged 6Li sigma per category [pb]: " << p1.sigma_per_category_pb()[0]
          << ", " << p1.sigma_per_category_pb()[1] << ", "
          << p1.sigma_per_category_pb()[2] << "; mixture " << p1.sigma_pb()
          << " pb, " << p1.size() << " events at 20 pb^-1");
}

// -------------------------------------------------------------- HepMC3 I/O

#ifdef LIPOLGEN_TEST_HEPMC
namespace {

double pdg_charge(int pdg) {
  if (pdg == 11) return -1.0;
  if (pdg == -11) return 1.0;
  if (pdg == 22 || pdg == 2112) return 0.0;
  if (pdg == 2212) return 1.0;
  if (pdg > 1000000000) return static_cast<double>((pdg / 10000) % 1000);
  return 0.0;
}

}  // namespace

TEST_CASE("pipeline: 100 tagged events survive a HepMC3 round trip") {
  const Pipeline& p = pipe(PipelineChannel::TaggedLi6Alpha, 1,
                           OpticsChoice::YellowReportHighAcceptance, 100, 0);
  const std::filesystem::path path =
      std::filesystem::temp_directory_path() / "lipolgen_pipeline_tagged.hepmc";
  {
    HepMC3Writer w(path.string());
    p.for_each([&](const Event& ev) { w.write(ev); });
    w.close();
  }

  std::vector<Event> ref;
  p.for_each([&](const Event& ev) { ref.push_back(ev); });
  REQUIRE(ref.size() == 100);

  HepMC3::ReaderAscii reader(path.string());
  std::size_t n = 0;
  double worst_p = 0.0, worst_q = 0.0;
  for (;; ++n) {
    HepMC3::GenEvent ge(HepMC3::Units::GEV, HepMC3::Units::MM);
    if (!reader.read_event(ge) || reader.failed()) break;
    REQUIRE(n < ref.size());
    CHECK(ge.particles().size() == ref[n].particles.size());

    // conservation checked on what came BACK off disk, from status codes and
    // PDG ids alone -- nothing of the in-memory record is consulted
    // The T0 hadronic system is written as DOCUMENTATION status 3 by the
    // writer's convention (`hepmc_status`, docs/HEPMC3_CONVENTION.md) so it
    // can never be double-counted against real T2 hadrons, so the outgoing
    // side is "status 1, plus the status-3 pdg-92 pseudo-particle".  With the
    // PYTHIA tier attached the pdg-92 X carries no status-1 twin and the same
    // sum still closes.
    HepMC3::FourVector in(0, 0, 0, 0), out(0, 0, 0, 0);
    double q_in = 0.0, q_out = 0.0;
    for (const auto& gp : ge.particles()) {
      const HepMC3::FourVector& v = gp->momentum();
      const bool final_state =
          gp->status() == 1 || (gp->status() == 3 && gp->pid() == 92);
      if (gp->status() == 4) {
        in.set(in.px() + v.px(), in.py() + v.py(), in.pz() + v.pz(),
               in.e() + v.e());
        q_in += pdg_charge(gp->pid());
      } else if (final_state) {
        out.set(out.px() + v.px(), out.py() + v.py(), out.pz() + v.pz(),
                out.e() + v.e());
        // pdg 92 is a container code and carries no charge of its own; the
        // charge it stands for is the struck cluster's, which is what closes
        // the nuclear balance.  Everything else is read from its PDG id.
        q_out += gp->pid() == 92 ? ref[n].find(Role::HadronicX)->charge
                                 : pdg_charge(gp->pid());
      }
    }
    worst_p = std::max(worst_p,
                       std::max(std::fabs(in.e() - out.e()),
                                std::max(std::fabs(in.px() - out.px()),
                                         std::max(std::fabs(in.py() - out.py()),
                                                  std::fabs(in.pz() - out.pz())))) /
                           std::fabs(in.e()));
    worst_q = std::max(worst_q, std::fabs(q_in - q_out));

    // the momenta themselves survived
    for (std::size_t i = 0; i < ge.particles().size(); ++i) {
      CHECK_CLOSE(ge.particles()[i]->momentum().e(), ref[n].particles[i].p.e,
                  1e-9);
      CHECK(ge.particles()[i]->pid() == ref[n].particles[i].pdg);
    }
  }
  reader.close();
  std::filesystem::remove(path);
  CHECK(n == 100);
  MESSAGE("HepMC3 round trip of 100 tagged events: worst relative |dP| = "
          << worst_p << ", worst |dQ| = " << worst_q);
  CHECK(worst_p < 1e-9);
  CHECK(worst_q < 1e-12);
}
#endif  // LIPOLGEN_TEST_HEPMC

// ------------------------------------------------------------- throughput

TEST_CASE("pipeline: single-core throughput per channel") {
  struct Row { PipelineChannel ch; int plan; };
  const Row rows[] = {{PipelineChannel::Inclusive, 0},
                      {PipelineChannel::TaggedLi6Alpha, 0},
                      {PipelineChannel::TaggedLi7Alpha, 1},
                      {PipelineChannel::CoherentLi6, 0}};
  for (const Row& row : rows) {
    const Pipeline& p = pipe(row.ch, 1, OpticsChoice::YellowReportHighAcceptance,
                             200000, row.plan);
    double acc = 0.0;
    const clock_t t0 = std::clock();
    p.for_each([&](const Event& ev) { acc += ev.kin.x; });
    const double secs = static_cast<double>(std::clock() - t0) / CLOCKS_PER_SEC;
    const double rate = static_cast<double>(p.size()) / secs;
    CHECK(acc > 0.0);
    MESSAGE(std::string(pipeline_channel_name(row.ch)) << ": " << rate / 1e3
            << " kevents/s single core (" << 1e9 * secs / p.size()
            << " ns/event)");
    CHECK(rate > 1e5);   // the plans/08 P8 target for the T0 tier
  }
}


// ------------------------------------------------- C1: the pomeron and M_X

// C1.  `PipelineConfig` had no x_P knob and `CoherentSampler::set_x_pom` was
// never called, so x_P was 0 in every event: the recoil was the beam ion
// itself and X = k + P_ion - k' - P_recoil was just the virtual photon,
// M_X^2 = -Q^2 < 0 in 100 % of events, silently clipped to a massless X.
TEST_CASE("pipeline: the coherent channel draws x_P and gives a timelike X") {
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = PipelineChannel::CoherentLi6;
  cfg.isotope = "6Li";
  cfg.beam_config = 1;
  cfg.n_events = 200000;
  cfg.grid.nx = 40;
  cfg.grid.nq2 = 28;
  cfg.optics_choice = OpticsChoice::Tagging;
  const Pipeline p(cfg, tensor_thirds_plan(kPZ, kPZZ));
  const CoherentXpomModel& xm = cfg.coherent_xpom;
  const double m_x_min2 = xm.m_x_min * xm.m_x_min;

  double xp_lo = 1e300, xp_hi = 0.0, mx2_lo = 1e300, beta_hi = 0.0;
  double r_lo = 1e300, r_hi = 0.0, worst_mx = 0.0;
  std::uint64_t n = 0, above_max = 0;
  p.for_each([&](const Event& ev) {
    ++n;
    const Particle* x = ev.find(Role::HadronicX);
    const Particle* rec = ev.find(Role::IntactRecoil);
    REQUIRE(x != nullptr);
    REQUIRE(rec != nullptr);

    // --- X is timelike and carries EXACTLY the drawn diffractive mass
    CHECK(x->p.m2() > 0.0);
    CHECK(ev.kin.m_x2 >= m_x_min2 * (1.0 - 1e-12));
    worst_mx = std::max(worst_mx,
                        std::fabs(x->p.m2() / ev.kin.m_x2 - 1.0));
    mx2_lo = std::min(mx2_lo, ev.kin.m_x2);
    // ... and X is NEUTRAL and carries no charge of the intact nucleus
    CHECK(x->charge == 0.0);

    // --- x_P is inside the model's own window at this event's kinematics
    const double lo = xm.x_pom_min(ev.kin.q2, ev.kin.w2);
    CHECK(ev.kin.x_pom >= lo * (1.0 - 1e-12));
    if (ev.kin.x_pom > xm.x_pom_max * (1.0 + 1e-9)) ++above_max;
    xp_lo = std::min(xp_lo, ev.kin.x_pom);
    xp_hi = std::max(xp_hi, ev.kin.x_pom);

    // --- beta = x/x_P is a momentum fraction.  With the per-nucleon
    // W^2 = Q^2 (1-x)/x + M_N^2 the identity is exact as written below and
    // collapses to the textbook Q^2/(M_X^2 + Q^2) when the nucleon mass is
    // dropped (they differ by the factor 1 + x M_N^2/Q^2, ~1e-3 here).
    CHECK(ev.kin.beta_pom > 0.0);
    CHECK(ev.kin.beta_pom <= 1.0);
    CHECK_CLOSE(ev.kin.beta_pom,
                ev.kin.x * (ev.kin.w2 + ev.kin.q2)
                    / (ev.kin.m_x2 + ev.kin.q2), 1e-12);
    CHECK_CLOSE(ev.kin.beta_pom, ev.kin.q2 / (ev.kin.m_x2 + ev.kin.q2), 0.05);
    beta_hi = std::max(beta_hi, ev.kin.beta_pom);

    // --- the recoil is ON SHELL at the 6Li mass and still near-beam
    CHECK_CLOSE(rec->p.m2(), rec->mass * rec->mass, 1e-9);
    const double pt = rec->p.pt();
    const double rr = std::sqrt(pt * pt + rec->p.pz * rec->p.pz)
                      / (6.0 * p.beam_config().ion_momentum_per_nucleon);
    r_lo = std::min(r_lo, rr);
    r_hi = std::max(r_hi, rr);
    CHECK(std::fabs(rr - 1.0) < NEAR_BEAM_BAND);
    // pT^2 IS the sampled |t|; the exact Mandelstam t adds |t_min|
    CHECK_CLOSE(pt * pt, ev.kin.t, 1e-9);
  });
  MESSAGE("coherent x_P in [" << xp_lo << ", " << xp_hi << "] (x_P,max = "
          << xm.x_pom_max << ", " << above_max << "/" << n
          << " above it from the intra-cell redraw), min M_X^2 = " << mx2_lo
          << " (M_X,min^2 = " << m_x_min2 << "), max beta = " << beta_hi
          << ", recoil R in [" << r_lo << ", " << r_hi
          << "], worst |M_X^2(record)/M_X^2(model) - 1| = " << worst_mx);
  CHECK(n == 200000);
  // the recoil construction is EXACT, not a small-x_P expansion
  CHECK(worst_mx < 1e-9);
  // the window is really scanned, not pinned
  CHECK(xp_lo < 1e-2);
  CHECK(xp_hi > 5e-2);
  // only the intra-cell redraw can leave the window, and only just
  CHECK(above_max * 200 < n);
  CHECK(xp_hi < 1.5 * xm.x_pom_max);
}

// P4.  c2 = -(P_zz/2) eps_B0 B |t| + amp P_zz is linear and UNBOUNDED in |t|,
// so the azimuthal weight 1 + c2 cos 2(phi_t - phi_S) goes negative at large
// |t|.  The default t_max was 0.5, past the |t| = 0.245 zero at P_zz = -2 and
// past the |t| = 0.495 zero at P_zz = +1, and past the |t| <= 0.30 range of
// the Mantysaari input the deformation term is scaled from.
TEST_CASE("coherent: the azimuthal weight is positive over the whole t range") {
  const CoherentScenario sc;
  CHECK(COHERENT_T_MAX_DEFAULT == 0.2);

  // the analytic zeros the new default avoids
  CHECK_CLOSE_AT(sc.positivity_margin(0.495, 1.0), 0.0, 0.0, 1e-3);
  CHECK_CLOSE_AT(sc.positivity_margin(0.245, -2.0), 0.0, 0.0, 1e-3);
  CHECK(sc.positivity_margin(0.5, 1.0) < 0.0);
  CHECK(sc.positivity_margin(0.5, -2.0) < 0.0);
  for (double pzz : {1.0, 0.6, 0.0, -0.6, -2.0}) {
    CHECK(sc.positivity_margin(COHERENT_T_MAX_DEFAULT, pzz) > 0.0);
  }

  // the SAMPLER refuses the range at setup, the way the inclusive kernel does
  const double p_u = default_configs("6Li")[1].ion_momentum_per_nucleon;
  CoherentSampler s(sc, p_u, -2.0, 0.0);
  CHECK(s.t_max() == COHERENT_T_MAX_DEFAULT);
  CHECK_THROWS(s.set_t_max(0.5));
  CHECK(s.t_max() == COHERENT_T_MAX_DEFAULT);   // and leaves it alone
  CHECK_NOTHROW(s.set_t_max(0.24));
  // ... and so does the Pipeline, at every category's own P_zz
  PipelineConfig bad = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  bad.channel = PipelineChannel::CoherentLi6;
  bad.isotope = "6Li";
  bad.beam_config = 1;
  bad.n_events = 100;
  bad.coherent_t_max = 0.5;
  CHECK_THROWS(Pipeline(bad, tensor_thirds_plan(kPZ, kPZZ)));

  // no generated event carries a negative weight
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.channel = PipelineChannel::CoherentLi6;
  cfg.isotope = "6Li";
  cfg.beam_config = 1;
  cfg.n_events = 50000;
  cfg.grid.nx = 30;
  cfg.grid.nq2 = 20;
  // the m0-enriched fill sits at P_zz = -2 kPZZ, the worst case
  const Pipeline p(cfg, tensor_thirds_plan(kPZ, kPZZ));
  double w_lo = 1e300, w_hi = 0.0, t_hi = 0.0;
  p.for_each([&](const Event& ev) {
    w_lo = std::min(w_lo, ev.weight);
    w_hi = std::max(w_hi, ev.weight);
    t_hi = std::max(t_hi, ev.kin.t);
  });
  MESSAGE("coherent event weights in [" << w_lo << ", " << w_hi
          << "] over |t| <= " << t_hi);
  CHECK(w_lo > 0.0);
  CHECK(t_hi <= COHERENT_T_MAX_DEFAULT);
}

// C4, CLOSED 2026-08-30.  `Pipeline::event` calls `cfg_.hadronizer` on EVERY
// channel, coherent included -- and that is now correct: `make_coherent`
// writes the POMERON P_IP = P_ion - P_recoil (`Role::Pomeron`), which is the
// coherent channel's own T2 target, so the bridge no longer falls through to
// its inclusive branch.  The refusal and the `hadronize_coherent` escape
// hatch are gone with the fallback they gated.
TEST_CASE("pipeline: the hadronizer hook fires on every channel, coherent "
          "included (C4 closed)") {
  struct Row { PipelineChannel ch; const char* iso; int plan; bool coherent; };
  const Row rows[] = {
      {PipelineChannel::Inclusive, "6Li", 0, false},
      {PipelineChannel::TaggedLi6Alpha, "6Li", 0, false},
      {PipelineChannel::TaggedDeuteronP, "d", 0, false},
      {PipelineChannel::CoherentLi6, "6Li", 0, true},
  };
  for (const Row& row : rows) {
    const std::string what = pipeline_channel_name(row.ch);
    CAPTURE(what);
    std::uint64_t calls = 0;
    PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    cfg.channel = row.ch;
    cfg.isotope = row.iso;
    cfg.beam_config = 1;
    cfg.n_events = 500;
    cfg.grid.nx = 24;
    cfg.grid.nq2 = 16;
    cfg.hadronizer = [&calls](Event&, Rng&) { ++calls; };

    if (row.coherent) {
      // C4, closed 2026-08-30: the coherent channel names its own T2 target
      // (Role::Pomeron), so a hadronizer on it is an ordinary configuration.
      const Pipeline coh(cfg, tensor_thirds_plan(kPZ, kPZZ));
      coh.for_each([](const Event&) {});
      CHECK(calls == coh.size());
      CHECK(calls > 0);
      // no hook at all is always fine
      PipelineConfig plain = cfg;
      plain.hadronizer = nullptr;
      CHECK_NOTHROW(Pipeline(plain, tensor_thirds_plan(kPZ, kPZZ)));
    } else {
      const Pipeline p(cfg, tensor_thirds_plan(kPZ, kPZZ));
      p.for_each([](const Event&) {});
      CHECK(calls == p.size());
      CHECK(calls > 0);
    }
  }
}

// C6.  `Optics::lumi_fraction` -- the share of the machine luminosity a
// far-forward working point actually delivers -- was computed, carried on
// every `Optics`, and never applied to anything.  The lithium TAGGING optics
// buy their acceptance by de-squeezing beta*_x, and that costs luminosity.
TEST_CASE("pipeline: the optics luminosity fraction reaches the event count") {
  auto counts = [](OpticsChoice oc, bool apply) {
    PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    cfg.channel = PipelineChannel::TaggedLi6Alpha;
    cfg.isotope = "6Li";
    cfg.beam_config = 0;              // 5x41, where the de-squeeze costs most
    cfg.lumi_pb = 20.0;
    cfg.poisson = false;              // the expectation, not a draw
    cfg.optics_choice = oc;
    cfg.apply_optics_lumi_fraction = apply;
    cfg.grid.nx = 24;
    cfg.grid.nq2 = 16;
    return Pipeline(cfg, tensor_thirds_plan(kPZ, kPZZ));
  };
  const Pipeline yr = counts(OpticsChoice::YellowReportHighAcceptance, true);
  const Pipeline tag = counts(OpticsChoice::Tagging, true);
  const Pipeline tag_off = counts(OpticsChoice::Tagging, false);

  const double f = tag.optics().lumi_fraction;
  MESSAGE("6Li 5x41: YR lumi_fraction = " << yr.optics().lumi_fraction
          << ", tagging lumi_fraction = " << f << "; events "
          << yr.size() << " (YR) vs " << tag.size() << " (tagging) vs "
          << tag_off.size() << " (tagging, knob off)");

  CHECK(yr.optics().lumi_fraction == 1.0);
  CHECK(f < 0.2);
  CHECK(yr.optics_lumi_factor() == 1.0);
  CHECK(tag.optics_lumi_factor() == f);
  CHECK(tag_off.optics_lumi_factor() == 1.0);

  // the tagging point delivers lumi_fraction x the events at the same lumi_pb
  REQUIRE(yr.size() > 0);
  CHECK_CLOSE(static_cast<double>(tag.size())
                  / static_cast<double>(yr.size()), f, 2e-3);
  // ... and the knob is what does it
  CHECK_CLOSE(static_cast<double>(tag_off.size())
                  / static_cast<double>(yr.size()), 1.0, 2e-3);
  // THE SHARE RULE: cross sections never see it (bookkeeping.hpp)
  REQUIRE(tag.sigma_per_category_pb().size()
          == tag_off.sigma_per_category_pb().size());
  for (std::size_t k = 0; k < tag.sigma_per_category_pb().size(); ++k) {
    CHECK(tag.sigma_per_category_pb()[k] == tag_off.sigma_per_category_pb()[k]);
  }
  CHECK(tag.sigma_pb() == tag_off.sigma_pb());
  // it is the LUMINOSITY that carries it
  for (std::size_t k = 0; k < tag.lumi_per_category_pb().size(); ++k) {
    CHECK_CLOSE(tag.lumi_per_category_pb()[k],
                f * tag_off.lumi_per_category_pb()[k], 1e-12);
  }
}

// ------------------------------------------------- the VMC cluster backend

namespace {
/// Is the VMC momentum tree on disk?  Read at doctest REGISTRATION time by the
/// decorator below, so an absent `data/vmc` shows in the tally as SKIPPED
/// rather than as a passed case that returned before its first CHECK
/// (tests/test_b1_nuclear.cpp's T1v pattern; phase F, 2026-09-05).
bool vmc_momenta_present() {
  return std::ifstream(data_path("vmc/momenta/li6_ad1.momentum")).good();
}
}  // namespace

TEST_CASE("pipeline: the tagged pipeline runs on the VMC cluster waves" *
          doctest::skip(!vmc_momenta_present())) {
  // `--cluster-wave vmc`, end to end, for BOTH isotopes: the pipeline builds,
  // conserves four-momentum and charge event by event, and moves the tag
  // fractions the way docs/open_items/vmc_reconciliation.md says it does.
  //
  // The VMC tables are only 4x softer than Hulthen in the FAR tail; in the
  // 0.2-0.3 GeV band, which is exactly where the Roman-Pot envelope bites,
  // 6Li alpha+d is HARDER (P(k>0.2) 0.148 -> 0.241), so the 6Li tag fraction
  // GOES UP at the high-acceptance envelope even though <k> barely moves.
  REQUIRE(vmc_momenta_present());   // the decorator already guaranteed it
  struct Row { PipelineChannel ch; const char* iso; int plan; double expect; };
  const Row rows[] = {
      {PipelineChannel::TaggedLi6Alpha, "6Li", 0, 0.0348},
      {PipelineChannel::TaggedLi7Alpha, "7Li", 1, 0.9981},
  };
  for (const Row& row : rows) {
    const std::string iso = row.iso;
    CAPTURE(iso);
    PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    cfg.channel = row.ch;
    cfg.isotope = iso;
    cfg.beam_config = 1;                       // 10 x 99.5 GeV/u
    cfg.optics_choice = OpticsChoice::YellowReportHighAcceptance;
    cfg.n_events = 40000;
    cfg.grid.nx = 40;
    cfg.grid.nq2 = 28;
    cfg.cluster_wave = ClusterWaveSource::VmcAV18;
    const Pipeline p(cfg, plan_of(row.plan));
    REQUIRE(p.tagged_model() != nullptr);
    CHECK(p.tagged_model()->channel().label.find("VMC")
          != std::string::npos);

    const double p_u = p.beam_config().ion_momentum_per_nucleon;
    const Optics ha = optics_for(OpticsChoice::YellowReportHighAcceptance, iso, p_u);
    std::uint64_t tagged = 0, n = 0;
    double worst_p = 0.0, worst_q = 0.0;
    p.for_each([&](const Event& ev) {
      ++n;
      tagged += rp_tagged(ev, ha, p.pot_config());
      worst_p = std::max(worst_p, relative_residual(ev));
      worst_q = std::max(worst_q, std::fabs(charge_residual(ev)));
      // the spectator can never be drawn outside the VMC tables' 5 fm^-1
      CHECK(ev.kin.k <= 5.0 * 0.1973269804 + 1e-9);
    });
    CHECK(n == cfg.n_events);
    CHECK(worst_p < 1e-9);
    CHECK(worst_q < 1e-12);
    const double frac = static_cast<double>(tagged) / n;
    MESSAGE(iso << " alpha tag with VMC waves at YR high-acceptance: " << frac
                << " (reconciliation table " << row.expect << ")");
    CHECK_CLOSE(frac, row.expect, 0.05);
  }
}

// C5.5b.  `cluster_wave` is refused where it is NEVER READ -- since D6
// (2026-10-29 re-take) a value MOVED from the default, VmcAV18.
// The flag selects the CLUSTER RELATIVE wave function, and `Pipeline`'s
// `is_tagged` branch is its only reader.  On `Inclusive` and `CoherentLi6` it
// used to be accepted and silently ignored -- exactly the defect C5.4 named on
// the deuteron control, and the route by which C5.5's 11.61 % inclusive-vs-
// tagged drift reached a user: they asked for a "VMC 6Li" inclusive row,
// nothing refused it, and they got LI6_CLUSTER_POLARIZATION = 0.811228.  The
// same `validate()` already refuses `cluster_vmc_mc_sigma`, a 0.02 % effect.
TEST_CASE("pipeline: cluster_wave is refused on the channels that never read it") {
  struct Row { PipelineChannel ch; const char* iso; bool tagged; };
  const Row rows[] = {
      {PipelineChannel::Inclusive,       "6Li", false},
      {PipelineChannel::CoherentLi6,     "6Li", false},
      {PipelineChannel::TaggedLi6Alpha,  "6Li", true},
      {PipelineChannel::TaggedLi7Alpha,  "7Li", true},
      {PipelineChannel::TaggedDeuteronP, "d",   true},
  };
  for (const Row& row : rows) {
    const std::string iso = row.iso;
    CAPTURE(iso);
    CAPTURE(pipeline_channel_name(row.ch));
    PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    cfg.channel = row.ch;
    cfg.isotope = iso;
    cfg.n_events = 10;
    // The DEFAULT (VmcAV18 since D6) is legal everywhere, on every channel.
    cfg.cluster_wave = CLUSTER_WAVE_DEFAULT;
    CHECK_NOTHROW(cfg.validate());
    cfg.cluster_wave = ClusterWaveSource::Hulthen;   // moved from the default
    if (row.tagged) {
      CHECK_NOTHROW(cfg.validate());
    } else {
      CHECK_THROWS_AS(cfg.validate(), std::runtime_error);
    }
  }
  // It is refused for being UNREAD, not for being VMC: `cluster_vmc_mc_sigma`
  // stays refused on the deuteron control (fdeut.av18 prints no MC errors)
  // even though `cluster_wave` itself is legal there.
  PipelineConfig d = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  d.channel = PipelineChannel::TaggedDeuteronP;
  d.isotope = "d";
  d.n_events = 10;
  d.cluster_wave = ClusterWaveSource::VmcAV18;
  CHECK_NOTHROW(d.validate());
  d.cluster_vmc_mc_sigma = 1.0;
  CHECK_THROWS_AS(d.validate(), std::runtime_error);
}

// ---------------------------------------------------------------- D2: the
// structure-function selectors, on the side of the fence the doctest binary
// can reach: the core library links neither the PYTHIA nor the LHAPDF tier,
// so every backend below is a HAND-BUILT `UnpolSF` / `PolSF`.  The named
// ones (`mstw`, `ct18nlo`, `nnpdfpol`) are exercised from Python, where the
// tiers are visible -- `python/tests/test_sf_backend.py`.

namespace {

/// A deliberately WRONG UnpolSF: `ToyF2` scaled by 2, so any observable that
/// reads it moves by a factor the test can assert exactly.
class ScaledF2 : public UnpolSF {
 public:
  explicit ScaledF2(double k) : k_(k) {}
  double f2p(double x, double q2) const override { return k_ * toy_.f2p(x, q2); }
  double f2n(double x, double q2) const override { return k_ * toy_.f2n(x, q2); }
  double f2n_over_f2p(double x) const override { return toy_.f2n_over_f2p(x); }

 private:
  ToyF2 toy_;
  double k_;
};

/// The same for g1: `ToyG1` scaled, so g1 moves and F1 does not.
class ScaledG1 : public PolSF {
 public:
  explicit ScaledG1(double k) : k_(k) {}
  double g1p(double x, double q2) const override { return k_ * toy_.g1p(x, q2); }
  double g1n(double x, double q2) const override { return k_ * toy_.g1n(x, q2); }

 private:
  ToyG1 toy_;
  double k_;
};

}  // namespace

TEST_CASE("D2: the tagged struck-cluster kernel takes a structure-function "
          "backend, and the null default is bit for bit") {
  const TaggedChannel ch = li6_alpha_channel();

  // (a) THE DEFAULT IS UNCHANGED BY CONSTRUCTION.  Both new fields are null,
  // so `struck_cluster_kernel` hands `InclusiveKernel` two null slots and it
  // takes exactly the branch it always took -- a fresh `ToyF2` and a `ToyG1`
  // built on it.  Asserted bit for bit against a kernel built the way the
  // class itself defaults, which is what the tagged pipeline used before
  // these fields existed.
  StruckClusterOptions plain;
  const auto k_default = struck_cluster_kernel(ch, plain);
  const InclusiveKernel k_class(ch.dis_target, InclusiveKernel::Options{});
  for (double x : {0.05, 0.20, 0.50}) {
    for (double q2 : {2.5, 10.0}) {
      const SFTables a = k_default->tables(x, q2);
      const SFTables b = k_class.tables(x, q2);
      CHECK(a.f2 == b.f2);          // bit for bit, not merely close
      CHECK(a.f1 == b.f1);
      CHECK(a.g1 == b.g1);
      CHECK(a.g2 == b.g2);
    }
  }

  // (b) AND IT ACTUALLY REACHES THE KERNEL.  A x2 UnpolSF doubles F2 and F1;
  // g1 follows it, because the kernel's own default `ToyG1` is built on the
  // kernel's own base -- the non-orthogonality `UnpolSfSource` documents.
  StruckClusterOptions with_f2;
  with_f2.f2_source = std::make_shared<const ScaledF2>(2.0);
  const auto k_f2 = struck_cluster_kernel(ch, with_f2);
  for (double x : {0.05, 0.20, 0.50}) {
    const SFTables a = k_default->tables(x, 10.0);
    const SFTables b = k_f2->tables(x, 10.0);
    CHECK(b.f2 == doctest::Approx(2.0 * a.f2).epsilon(1e-14));
    CHECK(b.f1 == doctest::Approx(2.0 * a.f1).epsilon(1e-14));
    CHECK(b.g1 == doctest::Approx(2.0 * a.g1).epsilon(1e-14));
  }

  // (c) THE POLARISED SLOT MOVES g1 AND NOT F1 -- an EXPLICIT `g1_model`
  // keeps whatever it was built with, so the rate does not move at all.
  StruckClusterOptions with_g1;
  with_g1.g1_model = std::make_shared<const ScaledG1>(1.5);  // A3 (2026-11-03): x3 broke |g1| <= F1 at x = 0.5 (toy A1p 0.616) and is clipped; x1.5 stays inside
  const auto k_g1 = struck_cluster_kernel(ch, with_g1);
  for (double x : {0.05, 0.20, 0.50}) {
    const SFTables a = k_default->tables(x, 10.0);
    const SFTables b = k_g1->tables(x, 10.0);
    CHECK(b.f2 == a.f2);            // bit for bit: the rate is untouched
    CHECK(b.f1 == a.f1);
    CHECK(b.g1 == doctest::Approx(1.5 * a.g1).epsilon(1e-14));  // A3 (2026-11-03): was 3.0
  }
}

TEST_CASE("D2: default_inclusive_kernel's two new arguments are inert when "
          "null and reach the kernel when set") {
  const Ion& ion = LI6();
  const auto base = default_inclusive_kernel(ion);
  // The one-argument overload forwards two nulls; spelling them out must not
  // change a digit (`validation/reference/b1_default_li6.json`, T9).
  const auto same = default_inclusive_kernel(ion, B1Model::Miller, 1.0, 1.0,
                                             nullptr, nullptr, nullptr);
  for (double x : {0.05, 0.20, 0.50}) {
    const SFTables a = base->tables(x, 2.5), b = same->tables(x, 2.5);
    CHECK(a.f1 == b.f1);
    CHECK(a.g1 == b.g1);
    CHECK(a.b1 == b.b1);
    CHECK(a.delta == b.delta);
  }

  const auto scaled = default_inclusive_kernel(
      ion, B1Model::Miller, 1.0, 1.0, nullptr,
      std::make_shared<const ScaledF2>(2.0), nullptr);
  for (double x : {0.05, 0.20, 0.50}) {
    CHECK(scaled->tables(x, 2.5).f1
          == doctest::Approx(2.0 * base->tables(x, 2.5).f1).epsilon(1e-14));
  }

  // The `Li6Convolution` branch shares the kernel's OWN UnpolSF with the
  // convolution when `b1_unpol` is null -- which is exactly why
  // `PipelineConfig::validate()` refuses `b1_unpol = Toy` beside a non-toy
  // `unpol_sf`: the label "toy" would then name something else.
  const auto conv_toy = default_inclusive_kernel(
      ion, B1Model::Li6Convolution, 1.0, 1.0, nullptr, nullptr, nullptr);
  const auto conv_scaled = default_inclusive_kernel(
      ion, B1Model::Li6Convolution, 1.0, 1.0, nullptr,
      std::make_shared<const ScaledF2>(2.0), nullptr);
  CHECK(conv_scaled->tables(0.30, 2.5).b1 != conv_toy->tables(0.30, 2.5).b1);
}

TEST_CASE("D2: validate() refuses every way the selectors could mislabel a "
          "run") {
  // D7 (2026-10-27): re-taken.  The SHIPPED default names ct18nlo / nnpdfpol, grids
  // the core cannot build; with no LHAPDF filler installed (test_lhapdf.cpp's D7
  // cases install one and remove it) it is REFUSED by name, never run on the toy.
  PipelineConfig shipped;
  shipped.n_events = 10;
  CHECK_THROWS_AS(shipped.validate(), std::runtime_error);
  PipelineConfig cfg = toy_config();           // the toy NAMED: the pre-D7 default
  cfg.n_events = 10;
  CHECK_NOTHROW(cfg.validate());
  // named but empty -- never a silent fallback to the toy
  for (UnpolSfSource s : {UnpolSfSource::Mstw, UnpolSfSource::Ct18Nlo,
                          UnpolSfSource::Custom}) {
    PipelineConfig c = cfg;
    c.unpol_sf = s;
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
    c.unpol_sf_obj = std::make_shared<const ScaledF2>(1.0);  // 2026-11-03 (D7 verification): a foreign object under ct18nlo is REFUSED
    if (s == UnpolSfSource::Ct18Nlo) { CHECK_THROWS_AS(c.validate(), std::runtime_error); } else { CHECK_NOTHROW(c.validate()); }
  }
  {
    PipelineConfig c = cfg;
    c.pol_sf = PolSfSource::NnpdfPol;
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
    c.pol_sf_obj = std::make_shared<const ScaledG1>(1.0);
    CHECK_THROWS_AS(c.validate(), std::runtime_error);  // 2026-11-03 (D7 verification): not the shipped NNPDFpol
  }
  // toy WITH an object is the same contradiction the other way
  {
    PipelineConfig c = cfg; c.unpol_sf_obj = std::make_shared<const ScaledF2>(1.0);
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
    c = cfg; c.pol_sf_obj = std::make_shared<const ScaledG1>(1.0);
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
  }
  // D7: a caller-supplied kernel is accepted beside the selectors at their
  // SHIPPED defaults (unread: the kernel wins) and refused beside any other
  // value -- the TOY included, which is no longer the default
  {
    PipelineConfig c = shipped;                // empty slots: not read here
    c.kernel = default_inclusive_kernel(LI6());
    CHECK_NOTHROW(c.validate());
    c.unpol_sf = UnpolSfSource::Toy;
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
    c.unpol_sf = UNPOL_SF_DEFAULT; c.pol_sf = PolSfSource::Toy;
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
    c.pol_sf = POL_SF_DEFAULT; c.unpol_sf = UnpolSfSource::Custom;
    c.unpol_sf_obj = std::make_shared<const ScaledF2>(1.0);
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
  }
  // the b1 collision: `b1_unpol = toy` would name an object that is no
  // longer ToyF2
  {
    PipelineConfig c = cfg;
    c.b1_model = B1Model::Li6Convolution; c.scenario.x_max = 0.95;
    c.unpol_sf = UnpolSfSource::Custom; c.unpol_sf_obj = std::make_shared<const ScaledF2>(1.0);
    CHECK(c.b1_unpol == B1UnpolSource::Toy);
    CHECK_THROWS_AS(c.validate(), std::runtime_error);
    c.b1_unpol = B1UnpolSource::Custom;
    c.b1_unpol_sf = std::make_shared<const ScaledF2>(1.0);
    CHECK_NOTHROW(c.validate());
  }
  // ... and NEITHER selector is channel-restricted (the struck-slot rule, D7,
  // is in test_lhapdf.cpp's D7 cases and the Python suite)
  for (PipelineChannel ch : {PipelineChannel::Inclusive, PipelineChannel::CoherentLi6, PipelineChannel::TaggedLi6Alpha}) {
    PipelineConfig c = cfg; c.channel = ch;
    c.unpol_sf_obj = std::make_shared<const ScaledF2>(1.0); c.unpol_sf = UnpolSfSource::Custom;
    c.pol_sf_obj = std::make_shared<const ScaledG1>(1.0); c.pol_sf = PolSfSource::Custom;
    CHECK_NOTHROW(c.validate());
  }
}

TEST_CASE("D2: the names round-trip") {
  CHECK(std::string(unpol_sf_name(UnpolSfSource::Toy)) == "toy");
  CHECK(std::string(unpol_sf_name(UnpolSfSource::Mstw)) == "mstw");
  CHECK(std::string(unpol_sf_name(UnpolSfSource::Ct18Nlo)) == "ct18nlo");
  CHECK(std::string(unpol_sf_name(UnpolSfSource::Custom)) == "custom");
  CHECK(std::string(pol_sf_name(PolSfSource::Toy)) == "toy");
  CHECK(std::string(pol_sf_name(PolSfSource::NnpdfPol)) == "nnpdfpol");
  CHECK(std::string(pol_sf_name(PolSfSource::Custom)) == "custom");
}

// ============================================================ D1: the 7Li zero

TEST_CASE("D1: the 7Li rank-2 sector is identically zero, and the run says so") {
  // THE DEFECT.  `default_inclusive_kernel` fills the rank-2 slots inside the
  // spin-1 test alone, so at J = 3/2 `b1_32_func / b2_32_func / delta_32_func`
  // stay unset and `InclusiveKernel::tables` returns 0.0 for all three (an
  // unset b2 is 2x*b1 and therefore 0 too).  Until 2026-09-04 that was SILENT
  // and `meta["b1_model"]` said "miller", a backend that did not run
  // (docs/open_items/run_2026-09-03/phase_D_li7_rank2.md).
  const auto k7 = default_inclusive_kernel(ion_by_name("7Li"));
  const auto k6 = default_inclusive_kernel(ion_by_name("6Li"));
  for (double x : {0.05, 0.20, 0.50}) {
    const SFTables t7 = k7->tables(x, 5.0);
    CHECK(t7.b1 == 0.0);
    CHECK(t7.b2 == 0.0);
    CHECK(t7.delta == 0.0);
    // ... and the same call on the spin-1 ion is not zero, so this is a
    // missing INPUT and not a broken kernel.
    const SFTables t6 = k6->tables(x, 5.0);
    CHECK(t6.b1 != 0.0);
    CHECK(t6.delta != 0.0);
  }

  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.isotope = "7Li";
  cfg.channel = PipelineChannel::Inclusive;
  cfg.n_events = 400;
  CHECK(inclusive_rank2_is_empty(cfg));

  // The honest 7Li A_zz contrast: pure |m| = 3/2 (T = +1) against pure
  // |m| = 1/2 (T = -1).  Built by hand because every tensor plan in
  // bookkeeping.cpp hard-codes j = 1.
  std::vector<SpinCategory> cats{
      SpinCategory("T+", 1.5, {0.5, 0.0, 0.0, 0.5}, 0, 0.0, 0.0, 0.0, 0.5),
      SpinCategory("T-", 1.5, {0.0, 0.5, 0.5, 0.0}, 0, 0.0, 0.0, 0.0, 0.5)};
  const RunPlan plan(std::move(cats), 0.0, 0.0, 1.0);
  Pipeline p(cfg, plan);
  const std::vector<double> sig = p.sigma_per_category_pb();
  // NOT "close": the SAME double.  There is no small here.
  CHECK(sig[0] == sig[1]);
  CHECK(sig[0] - sig[1] == 0.0);

  const std::string r = rank2_input_report(cfg, plan);
  CHECK(r.rfind("EMPTY -- 7Li is spin 3/2", 0) == 0);
  CHECK(r.find("IDENTICALLY ZERO, not small") != std::string::npos);
  CHECK(r.find("THIS RUN'S PLAN CARRIES A RANK-2 FILL (T = 1)")
        != std::string::npos);
  CHECK(std::string(rank2_none_label()) == "none (spin 3/2: no rank-2 input)");
}

TEST_CASE("D1: the loud zero fires for 7Li inclusive and for nothing else") {
  PipelineConfig cfg = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cfg.n_events = 100;
  const RunPlan thirds = tensor_thirds_plan(0.0, 0.6);

  // (a) spin 1 -- both isotopes that reach the branch -- names the backend.
  for (const char* iso : {"6Li", "d"}) {
    PipelineConfig c = cfg;
    c.isotope = iso;
    CHECK_FALSE(inclusive_rank2_is_empty(c));
    CHECK(rank2_input_report(c, thirds).rfind("b1_model = miller (spin 1", 0)
          == 0);
  }
  // (b) a caller-supplied kernel is the caller's business.
  {
    PipelineConfig c = cfg;
    c.isotope = "7Li";
    c.kernel = default_inclusive_kernel(ion_by_name("7Li"));
    CHECK_FALSE(inclusive_rank2_is_empty(c));
    CHECK(rank2_input_report(c, thirds) == "caller-supplied kernel");
  }
  // (c) off the inclusive channel the slots do not reach the rate at all --
  // and a TAGGED 7Li run really does carry the alpha-t alignment, in the
  // event weight, so claiming "identically zero" there would be false.
  {
    PipelineConfig c = cfg;
    c.isotope = "7Li";
    c.channel = PipelineChannel::TaggedLi7Alpha;
    CHECK_FALSE(inclusive_rank2_is_empty(c));
    const std::string r = rank2_input_report(c, thirds);
    CHECK(r.rfind("not read on channel tagged-7Li-alpha", 0) == 0);
    CHECK(r.find("EMPTY") == std::string::npos);
  }
  {
    PipelineConfig c = cfg;
    c.isotope = "6Li";
    c.channel = PipelineChannel::CoherentLi6;
    CHECK_FALSE(inclusive_rank2_is_empty(c));
    CHECK(rank2_input_report(c, thirds).find("recoil azimuth")
          != std::string::npos);
  }
  // (d) the plan clause is a property of the FILL, not of the isotope: an
  // unaligned plan does not claim the run asked for the missing sector.
  {
    PipelineConfig c = cfg;
    c.isotope = "7Li";
    HelicityFlipOptions o;
    o.use_explicit_pzz = true;
    o.pzz = 0.0;
    const RunPlan flat = helicity_flip_plan(1.5, 0.0, 0.0, o);
    CHECK(flat.pzz_true() == 0.0);
    CHECK(rank2_input_report(c, flat).find("THIS RUN'S PLAN")
          == std::string::npos);
  }
}

// ------------------------------------------------------------------- D6
// Decision D6 (2026-10-27, implemented 2026-10-29): the VMC AV18+UX cluster
// waves are the shipped RUN default (`CLUSTER_WAVE_DEFAULT`, cluster.hpp);
// the channel factories and `BreakupOptions` keep the analytic family as
// their own argument default (design DD-1), so the polligen port gate
// (`tagged.json`) and every factory-level pin are untouched.

TEST_CASE("D6: the run default is VmcAV18 in ONE place; the factories keep Hulthen") {
  CHECK(CLUSTER_WAVE_DEFAULT == ClusterWaveSource::VmcAV18);
  CHECK(PipelineConfig().cluster_wave == CLUSTER_WAVE_DEFAULT);
  CHECK(std::string(cluster_wave_name(CLUSTER_WAVE_DEFAULT)) == "vmc");
  CHECK(std::string(cluster_wave_name(ClusterWaveSource::Hulthen)) == "hulthen");
  // the enum numbering is unchanged
  CHECK(static_cast<int>(ClusterWaveSource::Hulthen) == 0);
  CHECK(static_cast<int>(ClusterWaveSource::VmcAV18) == 1);
  // DD-1: the building blocks' OWN defaults are still the analytic family --
  // no table on any wave, and the breakup's deuteron is the Hulthen pair.
  for (const TaggedChannel& ch :
       {li6_alpha_channel(), li7_alpha_channel(), deuteron_channel()}) {
    CAPTURE(ch.label);
    for (const Wave& w : ch.waves) CHECK(w.vmc == nullptr);
  }
  CHECK(BreakupOptions().source == ClusterWaveSource::Hulthen);
}

TEST_CASE("D6: a default tagged run reads the VMC waves, and the knob rows say "
          "what it reads" * doctest::skip(!vmc_momenta_present())) {
  auto cfg_of = [](PipelineChannel ch, const char* iso) {
    PipelineConfig c = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    c.channel = ch;
    c.isotope = iso;
    c.n_events = 10;
    c.grid.nx = 20;
    c.grid.nq2 = 14;
    return c;
  };
  auto row = [](const Pipeline& p, const std::string& name) {
    for (const KnobProvenance& r : p.knob_provenance(KnobRunContext())) {
      if (r.name == name) return r;
    }
    throw std::runtime_error("no knob row " + name);
  };
  const RunPlan thirds = tensor_thirds_plan(0.7, 0.6);
  const RunPlan flip = helicity_flip_plan(1.5, 0.7, 0.7);

  // 6Li alpha, the default: the VMC alpha-d, the AV18 embedded deuteron, the
  // AV18 T1 breakup deuteron -- one family end to end.
  const Pipeline li6(cfg_of(PipelineChannel::TaggedLi6Alpha, "6Li"), thirds);
  CHECK(li6.tagged_channel()->label.find("VMC") != std::string::npos);
  CHECK_CLOSE(li6.tagged_channel()->dis_target.eff_pol_p,
              DEUTERON_AV18().eff_pol_p, 1e-15);
  REQUIRE(li6.breakup() != nullptr);
  CHECK(li6.breakup()->options().source == ClusterWaveSource::VmcAV18);
  CHECK(li6.breakup()->deuteron_model().channel().waves[1].prob
        == deuteron_av18_p_d());
  CHECK(row(li6, "cluster_wave").status == KnobStatus::Read);
  CHECK(row(li6, "cluster_wave").value == "vmc");
  CHECK(row(li6, "cluster_wave").at_default);
  CHECK(row(li6, "cluster_vmc_mc_sigma").status == KnobStatus::Read);
  CHECK(row(li6, "cluster_beta").status == KnobStatus::NotRead);
  CHECK(row(li6, "p_d").status == KnobStatus::NotRead);

  // 7Li alpha, the default at T1: --cluster-beta IS read (the triton breakup
  // stays analytic at beta), and is not at T0; p_d is never read on 7Li.
  const Pipeline li7(cfg_of(PipelineChannel::TaggedLi7Alpha, "7Li"), flip);
  CHECK(row(li7, "cluster_wave").value == "vmc");
  CHECK(row(li7, "cluster_vmc_mc_sigma").status == KnobStatus::Read);
  CHECK(row(li7, "cluster_beta").status == KnobStatus::Read);
  CHECK(row(li7, "p_d").status == KnobStatus::NotRead);
  PipelineConfig t0 = cfg_of(PipelineChannel::TaggedLi7Alpha, "7Li");
  t0.tier = Tier::T0;
  CHECK(row(Pipeline(t0, flip), "cluster_beta").status == KnobStatus::NotRead);

  // the d control, the default: the AV18 deuteron; no MC band to read.
  const Pipeline dp(cfg_of(PipelineChannel::TaggedDeuteronP, "d"), thirds);
  CHECK(dp.tagged_channel()->waves[1].prob == deuteron_av18_p_d());
  CHECK(row(dp, "cluster_vmc_mc_sigma").status == KnobStatus::NotRead);   // A17 (2026-11-03): was Refused -- an unread default is labelled
  CHECK(row(dp, "cluster_beta").status == KnobStatus::NotRead);

  // the Hulthen option: beta and p_d are read again on the 6Li alpha tag.
  PipelineConfig hul = cfg_of(PipelineChannel::TaggedLi6Alpha, "6Li");
  hul.cluster_wave = ClusterWaveSource::Hulthen;
  const Pipeline li6h(hul, thirds);
  CHECK(row(li6h, "cluster_wave").value == "hulthen");
  CHECK_FALSE(row(li6h, "cluster_wave").at_default);
  CHECK(row(li6h, "cluster_beta").status == KnobStatus::Read);
  CHECK(row(li6h, "p_d").status == KnobStatus::Read);
  CHECK(row(li6h, "cluster_vmc_mc_sigma").status == KnobStatus::NotRead);   // A17 (2026-11-03): was Refused -- "not read at cluster_wave = hulthen"

  // OFF the tagged channels the row withholds the value: a default inclusive
  // or coherent file must not read as a "VMC 6Li" one (registry row 11).
  for (const PipelineChannel ch :
       {PipelineChannel::Inclusive, PipelineChannel::CoherentLi6}) {
    const Pipeline p(cfg_of(ch, "6Li"), thirds);
    const KnobProvenance r = row(p, "cluster_wave");
    CAPTURE(r.value);
    CHECK(r.status == KnobStatus::NotRead);   // A17 (2026-11-03): was Refused -- the unread default is labelled
    CHECK(r.at_default);
    CHECK(r.value == std::string("not read on channel ") +
                         pipeline_channel_name(ch));
    CHECK(r.meta_value() == r.value);
    CHECK(r.value.find("vmc") == std::string::npos);
  }
}

TEST_CASE("D6: the MC band is accepted where the default reads it, refused elsewhere") {
  auto cfg_of = [](PipelineChannel ch, const char* iso) {
    PipelineConfig c = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    c.channel = ch;
    c.isotope = iso;
    c.n_events = 10;
    c.cluster_vmc_mc_sigma = 1.0;
    return c;
  };
  // READ on the default lithium alpha tags (C5.2's band, now on the default)
  CHECK_NOTHROW(cfg_of(PipelineChannel::TaggedLi6Alpha, "6Li").validate());
  CHECK_NOTHROW(cfg_of(PipelineChannel::TaggedLi7Alpha, "7Li").validate());
  // ... refused on the Hulthen option, on the d control and off the tags
  PipelineConfig hul = cfg_of(PipelineChannel::TaggedLi6Alpha, "6Li");
  hul.cluster_wave = ClusterWaveSource::Hulthen;
  CHECK_THROWS_AS(hul.validate(), std::runtime_error);
  CHECK_THROWS_AS(cfg_of(PipelineChannel::TaggedDeuteronP, "d").validate(),
                  std::runtime_error);
  CHECK_THROWS_AS(cfg_of(PipelineChannel::Inclusive, "6Li").validate(),
                  std::runtime_error);
  // F6 (2026-10-29): a NaN or infinite band is != 0.0, so it was ACCEPTED here
  // and failed only at construction, as "the plan has no rate"; now it is
  // refused by validate() with the knob named, on any channel and either wave.
  for (const double bad : {std::nan(""), HUGE_VAL, -HUGE_VAL}) {
    for (const ClusterWaveSource w :
         {ClusterWaveSource::VmcAV18, ClusterWaveSource::Hulthen}) {
      PipelineConfig c = cfg_of(PipelineChannel::TaggedLi6Alpha, "6Li");
      c.cluster_vmc_mc_sigma = bad;
      c.cluster_wave = w;
      CHECK_THROWS_WITH_AS(c.validate(),
                           doctest::Contains("cluster_vmc_mc_sigma must be finite"),
                           std::runtime_error);
    }
  }
}

// A11 (2026-11-03), the supervisor's choice under the author's delegation
// (docs/open_items/run_2026-11-03/DECISIONS.md): `cluster_vmc_mc_sigma` is "a
// number of the tables' printed 1-sigma", a statistical band, so |sigma| <= 3,
// the widest reading of one; beyond it `validate()` refuses, naming the band
// and the entry.  The edges build; NaN is still refused as non-finite (F6).
TEST_CASE("A11: cluster_vmc_mc_sigma is bounded at |sigma| <= 3") {
  auto cfg_at = [](double s) {
    PipelineConfig c = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
    c.channel = PipelineChannel::TaggedLi6Alpha;
    c.isotope = "6Li";
    c.n_events = 10;
    c.cluster_vmc_mc_sigma = s;
    return c;
  };
  const RunPlan thirds = tensor_thirds_plan(0.7, 0.6);
  for (const double ok : {3.0, -3.0}) {
    CAPTURE(ok);
    CHECK_NOTHROW(cfg_at(ok).validate());
    CHECK_NOTHROW(Pipeline(cfg_at(ok), thirds));
  }
  for (const double bad : {3.0000001, -4.0, 1000.0}) {
    CAPTURE(bad);
    CHECK_THROWS_WITH_AS(cfg_at(bad).validate(),
                         doctest::Contains("|sigma| <= 3"), std::runtime_error);
    CHECK_THROWS_WITH_AS(cfg_at(bad).validate(),
                         doctest::Contains("A11"), std::runtime_error);
  }  CHECK_THROWS_WITH_AS(cfg_at(3.0000001).validate(), doctest::Contains("cluster_vmc_mc_sigma = 3.0000001 is outside"), std::runtime_error);  // V-PHYSICS-8 (2026-11-10): the refused value printed in full
  CHECK_THROWS_WITH_AS(cfg_at(std::nan("")).validate(),
                       doctest::Contains("cluster_vmc_mc_sigma must be finite"),
                       std::runtime_error);
}

// J1 (2026-11-10; decision J1, THE AUTHOR'S, docs/open_items/run_2026-11-10/
// DECISIONS.md; record phase_P2_deuteron_b1.md): the inclusive deuteron's
// rank-2 slot is the deuteron camp itself, MillerB1 per nucleon, unmapped;
// 6Li keeps Li6B1(MillerB1); the Delta slot is the same for both; any other
// spin-1 ion throws; a moved b1_transfer or a non-Miller model on the
// deuteron is refused (the default is accepted, the meta key labelled not
// read, A17); the pre-J1 reading stays constructible through Options::b1_func.
TEST_CASE("J1: the inclusive deuteron's rank-2 slot is MillerB1 itself; 6Li keeps Li6B1(MillerB1)") {
  const MillerB1 miller;
  const Li6B1 li6(std::make_shared<MillerB1>());
  const auto kd = default_inclusive_kernel(DEUTERON());
  const auto k6 = default_inclusive_kernel(LI6());
  for (const double x : {0.005, 0.012, 0.1, 0.5, 0.9, 0.955}) {
    for (const double q2 : {2.5, 100.0, 1897.0}) {
      CAPTURE(x); CAPTURE(q2);
      const SFTables td = kd->tables(x, q2), t6 = k6->tables(x, q2);
      const double u = kd->unconfined_b1(x, q2, td.f1);  // J1 note (2026-11-12): the slot before the spin-1 confinement
      CHECK(u == miller.b1(x, q2, td.f1));
      CHECK(td.b1 == std::min(std::max(u, -1.5 * td.f1), 3.0 * (td.f1 - std::fabs(td.g1))));  // J1 note (2026-11-12): binds here at x = 0.955, Q2 = 2.5 on the toy
      CHECK(td.b2 == 2.0 * x * td.b1);
      CHECK(td.delta == toy_delta_gluon(x, q2, td.f1, 1e-2));
      CHECK(t6.b1 == li6.b1(x, q2, t6.f1));
      CHECK(t6.delta == toy_delta_gluon(x, q2, t6.f1, 1e-2));
      // the factor every inclusive deuteron rank-2 number moved by: 1/0.32753
      CHECK_CLOSE(u / li6.b1(x, q2, td.f1), 1.0 / (LI6_B1_PER_NUCLEON * LI6_B1_RANK2_TRANSFER), 1e-14);  // J1 note (2026-11-12): on the unconfined slot
      CHECK_CLOSE(u / li6.b1(x, q2, td.f1), 3.0531989383, 1e-10);
    }
  }
  // The pre-J1 reading, explicitly: an InclusiveKernel on the deuteron with
  // Li6B1(MillerB1) as its b1 slot (captured by value, nothing dangles).
  InclusiveKernel::Options o;
  const auto old = std::make_shared<const Li6B1>(std::make_shared<MillerB1>());
  o.b1_func = [old](double x, double q2, double f1) { return old->b1(x, q2, f1); };
  o.delta_func = [](double x, double q2, double f1) { return toy_delta_gluon(x, q2, f1, 1e-2); };
  const InclusiveKernel kold(DEUTERON(), o);
  CHECK(kold.tables(0.3, 5.0).b1 == li6.b1(0.3, 5.0, 0.0));
  CHECK(kold.tables(0.3, 5.0).f1 == kd->tables(0.3, 5.0).f1);
  // the default transfer is accepted on the deuteron; a moved one, or an opt-in model, is refused
  CHECK_NOTHROW(default_inclusive_kernel(DEUTERON(), B1Model::Miller, 1.0, 1.0, nullptr, nullptr, nullptr, RSource::Unset, LI6_B1_RANK2_TRANSFER));
  CHECK_THROWS_WITH_AS(default_inclusive_kernel(DEUTERON(), B1Model::Miller, 1.0, 1.0, nullptr, nullptr, nullptr, RSource::Unset, LI6_B1_RANK2_TRANSFER_HULTHEN),
                       doctest::Contains("b1_transfer = 0.92194699999999996 on the deuteron is refused"), std::runtime_error);
  CHECK_THROWS_WITH_AS(default_inclusive_kernel(DEUTERON(), B1Model::Cdks),
                       doctest::Contains("b1_model = cdks on the deuteron is refused"), std::runtime_error);
  CHECK_THROWS_WITH_AS(default_inclusive_kernel(DEUTERON(), B1Model::Li6Convolution),
                       doctest::Contains("b1_model = li6-convolution on the deuteron is refused"), std::runtime_error);
  // 6Li: the polligen gates' explicit 0.921947 still builds, and IS Li6B1 at it
  const auto k6h = default_inclusive_kernel(LI6(), B1Model::Miller, 1.0, 1.0, nullptr, nullptr, nullptr, RSource::Unset, LI6_B1_RANK2_TRANSFER_HULTHEN);
  CHECK(k6h->tables(0.3, 5.0).b1 == Li6B1(std::make_shared<MillerB1>(), LI6_B1_RANK2_TRANSFER_HULTHEN).b1(0.3, 5.0, 0.0));
  // a spin-1 ion with no mapping throws, naming what is missing
  Ion odd = DEUTERON();
  odd.name = "X10"; odd.A = 10; odd.Z = 5;
  CHECK_THROWS_WITH_AS(default_inclusive_kernel(odd), doctest::Contains("has no rank-2 mapping"), std::runtime_error);
  // the run surface: meta label and banner on a deuteron run, the number on 6Li
  PipelineConfig cd = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cd.isotope = "d";
  cd.n_events = 10;
  const Pipeline pd(cd, tensor_thirds_plan(0.7, 0.6));
  const InclusivePolarizationFactors fd = inclusive_polarization_factors(pd);
  CHECK(std::isnan(fd.li6_b1_rank2_transfer));
  CHECK(fd.li6_b1_rank2_transfer_label.rfind("not read on isotope d", 0) == 0);
  CHECK(fd.report.find("the 6Li rank-2 transfer is not read (J1, 2026-11-10") != std::string::npos);
  CHECK(run_provenance(pd).at("li6_b1_rank2_transfer") == fd.li6_b1_rank2_transfer_label);
  CHECK(rank2_input_report(cd, tensor_thirds_plan(0.7, 0.6)).find("on the deuteron b1_func is MillerB1 itself") != std::string::npos);
  PipelineConfig c6 = toy_config();
  c6.isotope = "6Li";
  c6.n_events = 10;
  const Pipeline p6(c6, tensor_thirds_plan(0.7, 0.6));
  const InclusivePolarizationFactors f6 = inclusive_polarization_factors(p6);
  CHECK(f6.li6_b1_rank2_transfer == LI6_B1_RANK2_TRANSFER);
  CHECK(f6.li6_b1_rank2_transfer_label.empty());
  CHECK(run_provenance(p6).at("li6_b1_rank2_transfer") == "0.982576");  // as a pre-J1 6Li HepMC3 file carries it (the A/B of phase P2)
  CHECK(rank2_input_report(c6, tensor_thirds_plan(0.7, 0.6)).find("deuteron") == std::string::npos);
}

// J1 note (2026-11-12; the supervisor's note under J1, docs/open_items/
// run_2026-11-10/DECISIONS.md -- the SUPERVISOR's choice; record
// phase_P2b_spin1_domain.md): the option InclusiveKernel::Options::
// confine_spin1_rank2 -- off by default, on in default_inclusive_kernel's
// deuteron branch only -- confines the final b1 per nucleon to
// [-(3/2) F1, 3 (F1 - |g1|)], b2 in step; the empty window and F1 <= 0 are
// left alone; a non-spin-1 ion refuses it; the run surface reports it.
TEST_CASE("J1 note: the spin-1 positivity confinement of the rank-2 slot") {
  auto make = [](SFFunc3 b1, bool on, SFFunc3 b2 = nullptr) {
    InclusiveKernel::Options o;
    o.b1_func = std::move(b1);
    o.b2_func = std::move(b2);
    o.confine_spin1_rank2 = on;
    return InclusiveKernel(DEUTERON(), o);
  };
  for (const double x : {0.1, 0.5, 0.9}) {
    CAPTURE(x);
    const double q2 = 10.0;
    const SFTables t0 = make(nullptr, false).tables(x, q2);
    const double f1 = t0.f1, hi = 3.0 * (f1 - std::fabs(t0.g1)), lo = -1.5 * f1;
    REQUIRE(f1 > 0.0);
    REQUIRE(hi > lo);
    // inside the window: untouched, bit for bit
    const auto inside = [&](double, double, double ff) { return 0.5 * (lo / f1 + hi / f1) * ff; };
    CHECK(make(inside, true).tables(x, q2).b1 == make(inside, false).tables(x, q2).b1);
    // the upper (joint) half
    const auto big = [](double, double, double ff) { return 10.0 * ff; };
    const SFTables tu = make(big, true).tables(x, q2);
    CHECK(tu.b1 == hi);
    CHECK(tu.b2 == 2.0 * x * tu.b1);                    // an unset b2 stays 2x b1
    CHECK(make(big, false).tables(x, q2).b1 == 10.0 * f1);  // off: unconfined
    CHECK(make(big, true).unconfined_b1(x, q2, f1) == 10.0 * f1);
    // the lower half
    const auto neg = [](double, double, double ff) { return -10.0 * ff; };
    CHECK(make(neg, true).tables(x, q2).b1 == lo);
    // a SET b2 is scaled by the same factor
    const auto b2s = [](double, double, double ff) { return 7.0 * ff; };
    const SFTables ts = make(big, true, b2s).tables(x, q2);
    CHECK_CLOSE(ts.b2, 7.0 * f1 * (hi / (10.0 * f1)), 1e-14);
    // f1, f2, g1, delta untouched by the option
    CHECK(tu.f1 == t0.f1); CHECK(tu.f2 == t0.f2); CHECK(tu.g1 == t0.g1); CHECK(tu.delta == t0.delta);
  }
  // the empty window: |g1| > (3/2) F1 cannot occur after A3 on a nucleus, so it is
  // made with a g1 backend the clip passes through -- a spin-1 ion whose
  // eff_pol exceeds 1.5 per nucleon (4.0 here); b1 is then left alone (the refusal speaks)
  Ion hot = DEUTERON(); hot.eff_pol_p = hot.eff_pol_n = 4.0;
  InclusiveKernel::Options o;
  o.b1_func = [](double, double, double ff) { return 10.0 * ff; };
  o.confine_spin1_rank2 = true;
  const InclusiveKernel kh(hot, o);
  const SFTables th = kh.tables(0.9, 10.0);
  REQUIRE(3.0 * (th.f1 - std::fabs(th.g1)) < -1.5 * th.f1);
  CHECK(th.b1 == 10.0 * th.f1);
  // a non-spin-1 ion refuses the option
  InclusiveKernel::Options o7;
  o7.confine_spin1_rank2 = true;
  CHECK_THROWS_WITH_AS(InclusiveKernel(LI7(), o7), doctest::Contains("confine_spin1_rank2 is the SPIN-1 positivity domain"), std::runtime_error);
  // the factory: on for the deuteron, off for 6Li (6Li untouched)
  CHECK(default_inclusive_kernel(DEUTERON())->confine_spin1_rank2());
  CHECK_FALSE(default_inclusive_kernel(LI6())->confine_spin1_rank2());
  // the run surface: the key's source on a deuteron run, absent elsewhere
  PipelineConfig cd = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  cd.isotope = "d";
  cd.n_events = 10;
  const Pipeline pd(cd, tensor_thirds_plan(0.7, 0.6));
  const B1RankTwoConfinement bd = b1_rank2_confinement(pd);
  CHECK(bd.applied);
  CHECK(bd.fraction >= 0.0);
  CHECK(bd.n_cells == bd.n_upper + bd.n_lower);
  CHECK(bd.report.find("binds on") == 0);
  CHECK(rank2_input_report(cd, tensor_thirds_plan(0.7, 0.6)).find("confined to the spin-1 leading-order positivity domain") != std::string::npos);
  PipelineConfig c6 = toy_config();
  c6.isotope = "6Li";
  c6.n_events = 10;
  const B1RankTwoConfinement b6 = b1_rank2_confinement(Pipeline(c6, tensor_thirds_plan(0.7, 0.6)));
  CHECK_FALSE(b6.applied);
  CHECK(std::isnan(b6.fraction));
  CHECK(rank2_input_report(c6, tensor_thirds_plan(0.7, 0.6)).find("confined") == std::string::npos);
}

// J6 (2026-11-10; docs/open_items/run_2026-11-10/DECISIONS.md J6, the
// SUPERVISOR's choice under the author's delegation): the two
// `*_sf_extrapolation` keys come from `run_provenance` (`sf_extrapolation`),
// with the strings the Python module's `sf_grid_extras` wrote before J6; the
// object answers for itself (`UnpolSF::extrapolation`), the toy SELECTOR
// (no object) is decided by the selector, so a caller's ToyF2 under Custom
// keeps "the backend's own" as before.  Core only: runs in the OFF build.
TEST_CASE("J6: run_provenance carries the two extrapolation keys, strings as before") {
  PipelineConfig c = toy_config();  // D7: the toy NAMED (sf_test_support.hpp)
  c.n_events = 10;
  {
    const Pipeline p(c, tensor_thirds_plan(0.7, 0.6));  // g1 not read
    const auto m = run_provenance(p);
    CHECK(m.at("unpol_sf_extrapolation") == "none (closed-form toy)");
    CHECK(m.at("pol_sf_extrapolation") == m.at("pol_sf"));  // the NotRead label
    CHECK(m.at("pol_sf_extrapolation").rfind("not read", 0) == 0);
  }
  {
    const Pipeline p(c, helicity_flip_plan(1.0, 0.7, 0.7));  // g1 read
    const auto m = run_provenance(p);
    CHECK(m.at("unpol_sf_extrapolation") == "none (closed-form toy)");
    CHECK(m.at("pol_sf_extrapolation") == "none (closed-form toy)");
  }
  {
    PipelineConfig cc = c;
    cc.unpol_sf = UnpolSfSource::Custom;
    cc.unpol_sf_obj = std::make_shared<const ToyF2>();
    cc.pol_sf = PolSfSource::Custom;
    cc.pol_sf_obj = std::make_shared<const ToyG1>();
    const Pipeline p(cc, helicity_flip_plan(1.0, 0.7, 0.7));
    const auto m = run_provenance(p);
    CHECK(m.at("unpol_sf_extrapolation") == "the backend's own (not an LHAPDF grid)");
    CHECK(m.at("pol_sf_extrapolation") == "the backend's own (not an LHAPDF grid)");
    CHECK(ToyF2().extrapolation() == std::string(SF_BACKEND_OWN_EXTRAPOLATION));
    CHECK(ToyG1().extrapolation() == std::string(SF_BACKEND_OWN_EXTRAPOLATION));
  }
}

// K1 (2026-11-17; docs/open_items/run_2026-11-17/DECISIONS.md K1 -- the
// author's decision; the details the supervisor's): the digitized b1 read as
// the ratio b1/F1 at a reference scale, InclusiveKernel::Options::
// b1_reference_q2.  Tolerances declared before any value was seen: the
// identity b1/F1(Q2) == b1/F1(Q0^2) at 1e-12 relative; exact equality at
// Q2 = Q0^2 and with the option off.
TEST_CASE("K1: the b1 slot read as b1/F1 at a reference scale") {
  auto make = [](const Ion& ion, double q0, SFFunc3 b1, SFFunc3 b2 = nullptr, bool confine = false) {
    InclusiveKernel::Options o;
    o.b1_func = std::move(b1);
    o.b2_func = std::move(b2);
    o.confine_spin1_rank2 = confine;
    o.b1_reference_q2 = q0;
    return InclusiveKernel(ion, o);
  };
  const auto miller = [](double x, double q2, double f1) { return toy_b1(x, q2, f1); };
  const auto b2set = [](double x, double q2, double f1) { return 3.0 * x * toy_b1(x, q2, f1); };
  // off (0, the default): bit for bit the pre-K1 kernel, every field
  CHECK(InclusiveKernel::Options().b1_reference_q2 == 0.0);
  for (const Ion& ion : {DEUTERON(), LI6()}) {
    const InclusiveKernel k_old = make(ion, 0.0, miller);
    InclusiveKernel::Options od; od.b1_func = miller;
    const InclusiveKernel k_def(ion, od);
    for (const double x : {0.05, 0.3, 0.7, 0.955})
      for (const double q2 : {1.2, 2.5, 10.0, 1897.0}) {
        const SFTables a = k_old.tables(x, q2), b = k_def.tables(x, q2);
        CHECK(a.f1 == b.f1); CHECK(a.f2 == b.f2); CHECK(a.g1 == b.g1); CHECK(a.g2 == b.g2);
        CHECK(a.b1 == b.b1); CHECK(a.b2 == b.b2); CHECK(a.delta == b.delta);
        CHECK(k_old.b1_reference_factor(x, a.f1) == 1.0);
      }
  }
  CHECK(default_inclusive_kernel(LI6())->b1_reference_q2() == 0.0);       // (d): the class level
  CHECK(default_inclusive_kernel(DEUTERON())->b1_reference_q2() == 0.0);  // keeps the frozen table
  // on: the M1 identity, equality at Q0^2, b2 in step (unset and set)
  for (const Ion& ion : {DEUTERON(), LI6()}) {
    const InclusiveKernel off = make(ion, 0.0, miller), on = make(ion, B1_REFERENCE_Q2, miller);
    const InclusiveKernel off2 = make(ion, 0.0, miller, b2set), on2 = make(ion, B1_REFERENCE_Q2, miller, b2set);
    for (const double x : {0.1, 0.3, 0.5, 0.7, 0.871}) {
      CAPTURE(x);
      const SFTables r = on.tables(x, B1_REFERENCE_Q2), r0 = off.tables(x, B1_REFERENCE_Q2);
      CHECK(r.b1 == r0.b1); CHECK(r.b2 == r0.b2);
      CHECK(on2.tables(x, B1_REFERENCE_Q2).b2 == off2.tables(x, B1_REFERENCE_Q2).b2);
      for (const double q2 : {10.0, 100.0, 733.6, 1897.0}) {
        CAPTURE(q2);
        const SFTables t = on.tables(x, q2), t0 = off.tables(x, q2);
        CHECK_CLOSE(t.b1 / t.f1, r.b1 / r.f1, 1e-12);
        CHECK(t.b2 == 2.0 * x * t.b1);                       // an unset b2 stays 2x b1
        CHECK(t.f1 == t0.f1); CHECK(t.g1 == t0.g1); CHECK(t.delta == t0.delta);
        const double s = on.b1_reference_factor(x, t.f1);
        CHECK(s == t.f1 / r.f1);
        CHECK(t.b1 == t0.b1 * s);
        CHECK(on.unconfined_b1(x, q2, t.f1) == t.b1);        // nothing binds on 6Li / unconfined
        CHECK_CLOSE(on2.tables(x, q2).b2, off2.tables(x, q2).b2 * s, 1e-14);  // a set b2, same factor
      }
    }
  }
  // F1(x, Q0^2) <= 0: the scaled b1 is zero (K1 (g)) -- a backend with no F2 below Q2 = 3
  struct ZeroBelow3 : UnpolSF {
    double f2p(double, double q2) const override { return q2 < 3.0 ? 0.0 : 0.3; }
    double f2n(double, double q2) const override { return q2 < 3.0 ? 0.0 : 0.25; }
    double f2n_over_f2p(double) const override { return 0.25 / 0.3; }
  };
  InclusiveKernel::Options oz;
  oz.f2_source = std::make_shared<const ZeroBelow3>();
  oz.b1_func = [](double, double, double) { return 0.01; };
  oz.b1_reference_q2 = B1_REFERENCE_Q2;
  const InclusiveKernel kz(DEUTERON(), oz);
  const SFTables tz = kz.tables(0.3, 10.0);
  REQUIRE(tz.f1 > 0.0);
  CHECK(kz.b1_reference_factor(0.3, tz.f1) == 0.0);
  CHECK(tz.b1 == 0.0);
  CHECK(tz.b2 == 0.0);
  // the constructor's refusals
  for (const double bad : {-1.0, std::nan(""), HUGE_VAL}) {
    InclusiveKernel::Options ob; ob.b1_reference_q2 = bad;
    CHECK_THROWS_WITH_AS(InclusiveKernel(LI6(), ob), doctest::Contains("must be finite and >= 0"), std::runtime_error);
  }
  InclusiveKernel::Options o7; o7.b1_reference_q2 = B1_REFERENCE_Q2;
  CHECK_THROWS_WITH_AS(InclusiveKernel(LI7(), o7), doctest::Contains("reads the SPIN-1 b1 slot"), std::runtime_error);
  CHECK_NOTHROW(InclusiveKernel(LI7(), InclusiveKernel::Options()));
  // scaling BEFORE the confinement: on the toy deuteron at x = 0.9, Q2 = 100
  // F1 grows by 1.105 from Q0^2, so a slot inside the window when frozen leaves
  // it when scaled and is clamped to the upper bound 3 (F1 - |g1|)
  {
    const double x = 0.9, q2 = 100.0;
    const SFTables t0 = make(DEUTERON(), 0.0, nullptr).tables(x, q2);
    const double hi = 3.0 * (t0.f1 - std::fabs(t0.g1)), c = 0.62 * t0.f1;
    const auto flat = [c](double, double, double) { return c; };
    REQUIRE(c < hi);
    const InclusiveKernel frozen = make(DEUTERON(), 0.0, flat, nullptr, true), k1 = make(DEUTERON(), B1_REFERENCE_Q2, flat, nullptr, true);
    CHECK(frozen.tables(x, q2).b1 == c);                                   // frozen: inside, untouched
    const double scaled = k1.unconfined_b1(x, q2, t0.f1);
    CHECK(scaled == c * k1.b1_reference_factor(x, t0.f1));
    REQUIRE(scaled > hi);
    CHECK(k1.tables(x, q2).b1 == hi);                                      // scaled, then confined
    CHECK(k1.tables(x, q2).b2 == 2.0 * x * hi);
  }
  // the factory: a trailing b1_reference_q2 (0 by default) on Miller / Cdks / d;
  // refused on li6-convolution -- K1 (c) note (2026-11-19, ruled 2026-11-23): re-taken, no longer refused; the value goes to the convolution's embedded column and the kernel option stays 0 (tests/test_b1_nuclear.cpp T19)
  CHECK(default_inclusive_kernel(LI6(), B1Model::Miller, 1.0, 1.0, nullptr, nullptr, nullptr, RSource::Unset, LI6_B1_RANK2_TRANSFER, B1_REFERENCE_Q2)->b1_reference_q2() == B1_REFERENCE_Q2);
  CHECK(default_inclusive_kernel(LI6(), B1Model::Cdks, 1.0, 1.0, nullptr, nullptr, nullptr, RSource::Unset, LI6_B1_RANK2_TRANSFER, B1_REFERENCE_Q2)->b1_reference_q2() == B1_REFERENCE_Q2);
  CHECK(default_inclusive_kernel(DEUTERON(), B1Model::Miller, 1.0, 1.0, nullptr, nullptr, nullptr, RSource::Unset, LI6_B1_RANK2_TRANSFER, B1_REFERENCE_Q2)->b1_reference_q2() == B1_REFERENCE_Q2);
  CHECK(default_inclusive_kernel(LI6(), B1Model::Li6Convolution, 1.0, 1.0, nullptr, nullptr, nullptr, RSource::Unset, LI6_B1_RANK2_TRANSFER, B1_REFERENCE_Q2)->b1_reference_q2() == 0.0);  // K1 (c) note (2026-11-19, ruled 2026-11-23): re-taken (was CHECK_THROWS_WITH_AS ... "li6-convolution is refused")
  // the run surface: the default reads 2.5 on inclusive 6Li / d, 0 on coherent;
  // the frozen table on request; tagged-6Li-alpha with --inclusive-b1
  CHECK(PipelineConfig().b1_reference_q2 == B1_REFERENCE_Q2);
  {
    PipelineConfig c = toy_config(); c.n_events = 10;
    const Pipeline p(c, tensor_thirds_plan(0.7, 0.6));
    CHECK(p.dis_sampler().kernel().b1_reference_q2() == B1_REFERENCE_Q2);
    CHECK(b1_reference_q2_is_read(c));
    c.b1_reference_q2 = 0.0;
    CHECK(Pipeline(c, tensor_thirds_plan(0.7, 0.6)).dis_sampler().kernel().b1_reference_q2() == 0.0);
    PipelineConfig cd = toy_config(); cd.isotope = "d"; cd.n_events = 10;
    CHECK(Pipeline(cd, tensor_thirds_plan(0.7, 0.6)).dis_sampler().kernel().b1_reference_q2() == B1_REFERENCE_Q2);
    PipelineConfig cc = toy_config(); cc.channel = PipelineChannel::CoherentLi6; cc.n_events = 10;
    CHECK_FALSE(b1_reference_q2_is_read(cc));
    CHECK(Pipeline(cc, tensor_thirds_plan(0.7, 0.6)).dis_sampler().kernel().b1_reference_q2() == 0.0);
    PipelineConfig ct = toy_config(); ct.channel = PipelineChannel::TaggedLi6Alpha; ct.n_events = 10;
    CHECK_FALSE(b1_reference_q2_is_read(ct));
    CHECK(Pipeline(ct, tensor_thirds_plan(0.7, 0.6)).dis_sampler().kernel().b1_reference_q2() == 0.0);
    ct.struck.inclusive_b1 = true;
    CHECK(b1_reference_q2_is_read(ct));
    CHECK(Pipeline(ct, tensor_thirds_plan(0.7, 0.6)).dis_sampler().kernel().b1_reference_q2() == B1_REFERENCE_Q2);
  }
  // validate(): refusals, and the A17 default accepted off the read path
  {
    auto refused = [](PipelineConfig c, const char* what) {
      CHECK_THROWS_WITH_AS(c.validate(), doctest::Contains(what), std::runtime_error);
    };
    PipelineConfig c = toy_config(); c.n_events = 10;
    c.b1_reference_q2 = -1.0; refused(c, "must be finite and >= 0");
    c.b1_reference_q2 = std::nan(""); refused(c, "must be finite and >= 0");
    c = toy_config(); c.n_events = 10; c.struck.b1_reference_q2 = 1.0; refused(c, "struck.b1_reference_q2");
    PipelineConfig c7 = toy_config(); c7.n_events = 10; c7.isotope = "7Li";
    CHECK_NOTHROW(c7.validate());                                         // the default, labelled
    c7.b1_reference_q2 = 0.0; refused(c7, "not read on 7Li (no rank-2 input)");
    PipelineConfig cc = toy_config(); cc.n_events = 10; cc.channel = PipelineChannel::CoherentLi6;
    cc.b1_reference_q2 = 10.0; refused(cc, "not read on channel coherent-6Li");
    PipelineConfig cv = toy_config(); cv.n_events = 10; cv.b1_model = B1Model::Li6Convolution;
    CHECK_NOTHROW(cv.validate());
    cv.b1_reference_q2 = 0.0; CHECK_NOTHROW(cv.validate()); CHECK(b1_reference_q2_is_read(cv));  // K1 (c) note (2026-11-19, ruled 2026-11-23): re-taken -- READ on li6-convolution now, 0 = the frozen column (was refused(cv, "not read at b1_model = li6-convolution"))
    PipelineConfig ok = toy_config(); ok.n_events = 10; ok.b1_reference_q2 = 0.0;
    CHECK_NOTHROW(ok.validate());                                         // the frozen table, read
    ok.b1_reference_q2 = 1.0;
    CHECK_NOTHROW(ok.validate());                                         // ToyF2 reports no grid
  }
}
