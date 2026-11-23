# SPDX-License-Identifier: GPL-3.0-or-later
"""Benchmark row t5_b1_spin1_domain (tier T5), run as tests -- K4 note
(2026-11-19, the second; docs/open_items/run_2026-11-17/DECISIONS.md): what K1
(2026-11-17) asserts about the rank-2 slot of the run-surface kernels of d and
6Li.

The rule's two parts are asserted from the harness's own numbers -- (i) the
unconfined b1/F1 at six x is the same at Q2 = 10, 100, 733.6, 1897 as at 2.5
to 1e-12 relative; (ii) on every cell of the three default windows, both
ions, -(3/2) F1 <= b1 <= 3 (F1 - |g1|) on the final b1, no tolerance -- and
the measured numbers are PINNED (phase P2 of run 2026-11-17, 2026-11-19), so
a change to a b1 backend, the kernel or the grids moves a test and is
re-recorded (the M2 rule).  Part (ii) was declared after phase P1's M5 / M6
were seen; the row's tolerance text says so and a test below holds it to it.
"""

import importlib.util
import math
import os

import pytest

import lipolgen as lg
import lipolgen._lipolgen as _l

_ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_BENCH = os.path.join(_ROOT, "validation", "benchmarks")


def _load(name):
    spec = importlib.util.spec_from_file_location(
        "bench_" + name, os.path.join(_BENCH, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


mod = _load("t5_b1_spin1_domain")


@pytest.fixture(scope="module")
def rep():
    return mod.run(verbose=False)


def _sub(rep, name):
    hits = [s for s in rep["subrows"] if s["name"] == name]
    assert len(hits) == 1, name
    return hits[0]


def test_the_rule_is_the_notes():
    assert mod.XS == (0.1, 0.3, 0.5, 0.7, 0.871, 0.955)
    assert mod.Q2S == (10.0, 100.0, 733.6, 1897.0) and mod.Q2_REF == 2.5
    assert mod.REL_TOL == 1e-12
    assert mod.CONFIGS == (0, 1, 2) and mod.IONS == ("d", "6Li")
    assert "declared AFTER phase P1's M5 / M6 were seen" in mod.LABEL_II


def test_part_i_the_identity(rep):
    for iso in ("d", "6Li"):
        s = _sub(rep, "identity[%s]" % iso)
        assert s["in_verdict"] is True and s["n_points"] == 24
        assert s["max_rel_dev"] <= mod.REL_TOL
        assert s["status"] == "pass"
    # pinned 2026-11-19: b1/F1 at 2.5 GeV2 (phase P1's M1 to the printed digits)
    d = _sub(rep, "identity[d]")["b1_over_f1_at_2p5"]
    li = _sub(rep, "identity[6Li]")["b1_over_f1_at_2p5"]
    assert d["0.955"] == pytest.approx(0.5442177130830347, rel=1e-12)
    assert d["0.871"] == pytest.approx(0.2547609691200327, rel=1e-12)
    assert li["0.955"] == pytest.approx(0.1782450878834253, rel=1e-12)
    assert li["0.1"] == pytest.approx(0.002643117203215455, rel=1e-12)


def test_part_ii_the_domain_on_every_cell(rep):
    cells = {("d", 0): 1950, ("d", 1): 3053, ("d", 2): 3498,
             ("6Li", 0): 1947, ("6Li", 1): 3051, ("6Li", 2): 3498}
    for (iso, c), n in cells.items():
        s = _sub(rep, "domain[%s, config %d]" % (iso, c))
        assert s["in_verdict"] is True
        assert (s["n_cells"], s["n_outside"], s["status"]) == (n, 0, "pass")
        assert rep["windows"]["%s|%d" % (iso, c)]["outside"] == []
    # the deuteron's final b1 reaches its bound (the confinement), 6Li's does not
    assert _sub(rep, "domain[d, config 1]")["max_joint"] <= 1.0
    assert _sub(rep, "domain[6Li, config 1]")["max_joint"] == pytest.approx(0.3420795485740395, rel=1e-9)
    assert _sub(rep, "domain[6Li, config 1]")["max_b1_over_f1"] == pytest.approx(0.17823864572211834, rel=1e-9)


def test_the_verdict_follows_the_rule(rep):
    ok_i = all(_sub(rep, "identity[%s]" % i)["max_rel_dev"] <= mod.REL_TOL for i in mod.IONS)
    ok_ii = all(w["n_outside"] == 0 for w in rep["windows"].values())
    assert rep["status"] == ("pass" if ok_i and ok_ii else "fail") == "pass"
    assert "no tolerance" in rep["tolerance"] and "declared AFTER" in rep["tolerance"]
    in_verdict = [s["name"] for s in rep["subrows"] if s["in_verdict"]]
    assert len(in_verdict) == 2 + 6


def test_recorded_frozen_table(rep):
    want = {0: (0, 0.0), 1: (3, 2.3723631774497934e-11), 2: (3, 2.711532394622307e-11)}
    for c, (n, share) in want.items():
        s = _sub(rep, "frozen table[6Li, config %d] (b1_reference_q2 = 0; recorded)" % c)
        assert (s["in_verdict"], s["status"]) == (False, "recorded")
        assert s["n_outside_unconfined"] == n
        assert s["share_outside_unconfined"] == pytest.approx(share, rel=1e-9, abs=1e-300)
    for c, (n, mx) in {0: (40, 5.422066216351947), 1: (59, 6.993139628220917),
                       2: (59, 6.993139628220917)}.items():
        s = _sub(rep, "frozen table[d, config %d] (b1_reference_q2 = 0; recorded)" % c)
        assert (s["n_outside_unconfined"], s["n_outside_final"]) == (n, 0)
        assert s["max_unconfined_b1_over_f1"] == pytest.approx(mx, rel=1e-12)
        assert s["max_at_x"] == pytest.approx(0.955, abs=1e-3)


def test_recorded_confinement_under_k1(rep):
    want = {0: (15, 1.6772930437472272e-09), 1: (24, 1.658098263036864e-09),
            2: (24, 1.563173218263271e-09)}
    for c, (n, frac) in want.items():
        s = _sub(rep, "deuteron confinement under K1[config %d] (recorded)" % c)
        assert (s["n_cells"], s["n_upper"], s["n_lower"], s["my_recount_cells"]) == (n, n, 0, n)
        assert s["b1_clipped_rate_fraction"] == pytest.approx(frac, rel=1e-12)
        assert s["my_recount_share"] == pytest.approx(frac, rel=1e-12)
        assert s["rows"] == "0.955"
        assert s["max_unconfined_b1_over_f1"] == pytest.approx(0.544198043882972, rel=1e-9)


def test_recorded_reference_scale_price(rep):
    for iso, at25 in (("d", 0.5442177130830347), ("6Li", 0.1782450878834253)):
        s = _sub(rep, "reference-scale price[%s, x = 0.955] (recorded)" % iso)
        assert s["q0_floor"] == pytest.approx(1.677025, rel=1e-12)
        r = s["relative_to_2p5"]
        assert r["2.5"] == 1.0
        assert r["1.67702"] == pytest.approx(0.7392596391804613, rel=1e-9)   # phase P1's M7: 0.7393
        assert r["4.69"] == pytest.approx(1.5046587422118305, rel=1e-9)     # phase P1's M7: 1.5047
        assert s["b1_over_f1"]["2.5"] == pytest.approx(at25, rel=1e-12)


def test_the_helper_builds_the_run_kernel():
    """K1 (d) note (2026-11-19): shipped_inclusive_kernel(ion) is the default
    Pipeline's own kernel, bit for bit, at the row's points."""
    for iso in ("d", "6Li"):
        k = lg.shipped_inclusive_kernel(lg.ion_by_name(iso))
        pk = mod._pipeline(lg, iso, 1).dis_sampler.kernel
        assert k.b1_reference_q2 == pk.b1_reference_q2 == _l.B1_REFERENCE_Q2
        for x in mod.XS:
            for q2 in (2.5,) + mod.Q2S:
                a, b = k.tables(x, q2), pk.tables(x, q2)
                for f in ("f1", "g1", "b1", "b2"):
                    assert getattr(a, f) == getattr(b, f), (iso, x, q2, f)


def test_the_plot_writes_a_png(rep, tmp_path):
    pytest.importorskip("matplotlib")
    path = mod.plot(rep, out_dir=str(tmp_path))
    assert os.path.basename(path) == "t5_b1_spin1_domain.png" and os.path.getsize(path) > 0
