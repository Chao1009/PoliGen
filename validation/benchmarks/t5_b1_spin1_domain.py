#!/usr/bin/env python3
# SPDX-License-Identifier: GPL-3.0-or-later
"""T5 internal consistency -- what K1 asserts about the rank-2 slot of the
run-surface inclusive kernels of the deuteron and 6Li (tier T5: no external
data).

THE ROW.  The supervisor's choice, `K4 note (2026-11-19, the second)` of
docs/open_items/run_2026-11-17/DECISIONS.md, under the author's standing
instruction that each step ends with a benchmarking plot where one applies.
K1 (2026-11-17, the AUTHOR's decision; its details the supervisor's) reads the
digitized deuteron b1 tables on the run surface as the ratio b1/F1 at
Q0^2 = B1_REFERENCE_Q2 = 2.5 GeV2:

    b1(x, Q2) = b1_table(x) F1(x, Q2) / F1(x, Q0^2),

the kernel's own per-nucleon F1 at both scales, before the J1 note's
confinement of the deuteron (InclusiveKernel::Options::b1_reference_q2).

THE RULE, the note's, verbatim in substance and declared before this harness
was written (not adjusted to the values):
  PASS iff
  (i)  on the run-surface kernels of d and 6Li the UNCONFINED b1/F1 at
       x = 0.1, 0.3, 0.5, 0.7, 0.871, 0.955 is the same at Q2 = 10, 100, 733.6
       and 1897 GeV2 as at 2.5 GeV2 to 1e-12 relative (the tolerance phase
       P1's brief declared before its values), and
  (ii) on every cell of the three default windows (beam configs 0, 1, 2; the
       cells `b1_rank2_confinement` and phase P1's M6 counted), for both ions,
       the run kernel's FINAL b1 lies inside
           -(3/2) F1 <= b1 <= 3 (F1 - |g1|)
       -- the leading-order spin-1 positivity domain itself, NO tolerance.
       Part (ii) was declared AFTER phase P1's M5 and M6 were seen (no 6Li
       cell outside after K1; the deuteron inside by its confinement), and
       the row's tolerance text says so.
"The run-surface kernel" is the default `Pipeline`'s own
(`Pipeline(make_config(isotope=...)).dis_sampler.kernel`); since the K1 (d)
note (2026-11-19) `lipolgen.shipped_inclusive_kernel(ion)` builds the same
one (asserted bit for bit in python/tests/test_bench_t5_b1_spin1_domain.py).

RECORDED BESIDE IT, NOT IN THE VERDICT (sub-rows with in_verdict = False):
  * the frozen table (`b1_reference_q2 = 0`, the reading shipped until K1) on
    the same cells: the 6Li cells outside the domain and their rate share
    (the three cells of run 2026-11-10 on configs 1 and 2), the deuteron's
    unconfined maximum b1/F1 and its cells outside before the confinement;
  * where the deuteron's confinement still binds under K1 and on what share
    of the rate (`b1_rank2_confinement` of the default run);
  * the price of the reference scale: b1/F1 at x = 0.955 for Q0^2 = the
    shipped CT18NLO grid's floor, 2.5 and 4.69 GeV2 (phase P1's M7).

THE FIGURE.  b1/F1 against Q2 at x = 0.871 and 0.955, d and 6Li side by
side: the frozen table dashed, K1 solid (both unconfined), and the upper
bound 3 (1 - |g1|/F1) dotted.

THE THREE NORMALISATION RULES (BENCHMARK_PLAN.md sec. 8), for THIS row:
  1. b1 normalisation -- the run kernel's own, per nucleon (MillerB1 per
     nucleon on d, Li6B1(MillerB1) on 6Li); the row compares the kernel with
     itself, so no external normalisation enters.
  2. isoscalar denominator -- F1 is the kernel's own per-nucleon F1.
  3. per nucleus / per nucleon -- per nucleon throughout.

Run:  source env.sh && python3 validation/benchmarks/t5_b1_spin1_domain.py [--plot]

Exit status (validation/benchmarks/README.md): 0 when the harness ran and
printed its REPORT row, whatever the verdict; 2 when the harness itself is
broken (a missing LHAPDF set, a missing dependency, any exception).
"""

import math
import os
import sys
import traceback

NAME = "t5_b1_spin1_domain"
HERE = os.path.dirname(os.path.abspath(__file__))

#: (i): the points and the tolerance, declared by the K4 note before this row
XS = (0.1, 0.3, 0.5, 0.7, 0.871, 0.955)
Q2S = (10.0, 100.0, 733.6, 1897.0)
Q2_REF = 2.5
REL_TOL = 1e-12
#: (ii): the three default beam configurations, both ions
CONFIGS = (0, 1, 2)
IONS = ("d", "6Li")
#: recorded: the price of the reference scale (phase P1's M7)
PRICE_X = 0.955
PRICE_Q0 = ("floor", 2.5, 4.69)
PRICE_AT_Q2 = 10.0
#: the figure
FIG_XS = (0.871, 0.955)
LABEL_II = ("part (ii) declared AFTER phase P1's M5 / M6 were seen "
            "(K4 note, 2026-11-19, the second)")


def _ion(_l, name):
    return _l.deuteron() if name == "d" else _l.li6()


def _pipeline(lg, iso, config):
    _l = lg._lipolgen
    cfg = lg.make_config(isotope=iso, config=config, events=10)
    return _l.Pipeline(cfg, lg.make_plan("tensor-thirds", j=1.0))


def _weights(p):
    w = p.cell_rate_weights_pb
    return list(w() if callable(w) else w)


def _domain(t, b1):
    """(lo, hi) of the spin-1 LO positivity domain at a cell, as the kernel's
    own confinement spells it: lo = -1.5 F1, hi = 3 (F1 - |g1|)."""
    return -1.5 * t.f1, 3.0 * (t.f1 - abs(t.g1))


def identity(k, x, q2s=Q2S, q2_ref=Q2_REF):
    """Unconfined b1/F1 at q2_ref and the largest relative deviation at q2s."""
    t0 = k.tables(x, q2_ref)
    r0 = k.unconfined_b1(x, q2_ref, t0.f1) / t0.f1
    dev = 0.0
    vals = []
    for q2 in q2s:
        t = k.tables(x, q2)
        r = k.unconfined_b1(x, q2, t.f1) / t.f1
        vals.append(r)
        dev = max(dev, abs(r / r0 - 1.0))
    return r0, vals, dev


def window(p, k_run, k_frozen):
    """Every cell of the run's window: the run kernel's final b1 against the
    domain (the verdict), and the frozen kernel's (recorded)."""
    s = p.dis_sampler
    xs, qs, ws = list(s.x_cells), list(s.q2_cells), _weights(p)
    wsum = sum(ws)
    out = dict(n_cells=len(xs), n_outside=0, outside=[], max_b1_over_f1=-1e300,
               min_b1_over_f1=1e300, max_joint=-1e300,
               frozen_n_outside_final=0, frozen_n_outside_unconfined=0,
               frozen_share_unconfined=0.0, frozen_max_unconfined_b1_over_f1=-1e300,
               frozen_max_at=None, frozen_outside_rows=set(),
               k1_n_outside_unconfined=0, k1_share_unconfined=0.0,
               k1_outside_rows=set(), k1_max_unconfined_b1_over_f1=-1e300)
    for x, q2, w in zip(xs, qs, ws):
        t = k_run.tables(x, q2)
        lo, hi = _domain(t, t.b1)
        if not (lo <= t.b1 <= hi):
            out["n_outside"] += 1
            out["outside"].append((float(x), float(q2)))
        r = t.b1 / t.f1
        out["max_b1_over_f1"] = max(out["max_b1_over_f1"], r)
        out["min_b1_over_f1"] = min(out["min_b1_over_f1"], r)
        out["max_joint"] = max(out["max_joint"], abs(t.g1) / t.f1 + t.b1 / (3.0 * t.f1))
        u = k_run.unconfined_b1(x, q2, t.f1)
        out["k1_max_unconfined_b1_over_f1"] = max(out["k1_max_unconfined_b1_over_f1"], u / t.f1)
        if not (lo <= u <= hi):
            out["k1_n_outside_unconfined"] += 1
            out["k1_share_unconfined"] += w / wsum
            out["k1_outside_rows"].add(round(x, 4))
        tf = k_frozen.tables(x, q2)
        lof, hif = _domain(tf, tf.b1)
        if not (lof <= tf.b1 <= hif):
            out["frozen_n_outside_final"] += 1
        uf = k_frozen.unconfined_b1(x, q2, tf.f1)
        if uf / tf.f1 > out["frozen_max_unconfined_b1_over_f1"]:
            out["frozen_max_unconfined_b1_over_f1"] = uf / tf.f1
            out["frozen_max_at"] = (x, q2)
        if not (lof <= uf <= hif):
            out["frozen_n_outside_unconfined"] += 1
            out["frozen_share_unconfined"] += w / wsum
            out["frozen_outside_rows"].add(round(x, 4))
    for k in ("frozen_outside_rows", "k1_outside_rows"):
        out[k] = sorted(out[k])
    return out


def curves(lg, n=61):
    """b1/F1 (unconfined) against Q2 at FIG_XS, frozen and K1, and the upper
    bound 3 (1 - |g1|/F1), for the figure."""
    _l = lg._lipolgen
    floor = _l.make_lhapdf_unpol_sf(_l.UNPOL_SF_DEFAULT).q2_min
    q2s = [floor * (2000.0 / floor) ** (i / (n - 1.0)) for i in range(n)]
    out = {}
    for iso in IONS:
        ion = _ion(_l, iso)
        k1 = lg.shipped_inclusive_kernel(ion)
        k0 = lg.shipped_inclusive_kernel(ion, b1_reference_q2=0.0)
        for x in FIG_XS:
            k1v, k0v, bd = [], [], []
            for q2 in q2s:
                t = k1.tables(x, q2)
                k1v.append(k1.unconfined_b1(x, q2, t.f1) / t.f1)
                t0 = k0.tables(x, q2)
                k0v.append(k0.unconfined_b1(x, q2, t0.f1) / t0.f1)
                bd.append(3.0 * (1.0 - abs(t.g1) / t.f1))
            out["%s|%g" % (iso, x)] = dict(q2=q2s, k1=k1v, frozen=k0v, bound=bd)
    return out


def run(verbose=True, with_curves=False):
    import lipolgen as lg
    _l = lg._lipolgen
    subrows = []
    # (i) the identity
    worst_i = 0.0
    ident = {}
    for iso in IONS:
        k = _pipeline(lg, iso, 1).dis_sampler.kernel
        rows, dev_ion = {}, 0.0
        for x in XS:
            r0, vals, dev = identity(k, x)
            rows["%g" % x] = r0
            dev_ion = max(dev_ion, dev)
        worst_i = max(worst_i, dev_ion)
        ident[iso] = dict(dev=dev_ion, rows=rows)
        subrows.append(dict(
            name="identity[%s]" % iso, in_verdict=True,
            status="pass" if dev_ion <= REL_TOL else "fail",
            max_rel_dev=dev_ion, n_points=len(XS) * len(Q2S), tolerance=REL_TOL,
            b1_over_f1_at_2p5=rows,
            q2=", ".join("%g" % q for q in Q2S) + " against %g GeV2" % Q2_REF))
    ok_i = worst_i <= REL_TOL
    # (ii) the domain, every cell of the three default windows
    win = {}
    for iso in IONS:
        ion = _ion(_l, iso)
        k_frozen = lg.shipped_inclusive_kernel(ion, b1_reference_q2=0.0)
        for c in CONFIGS:
            p = _pipeline(lg, iso, c)
            w = window(p, p.dis_sampler.kernel, k_frozen)
            if iso == "d":
                bc = _l.b1_rank2_confinement(p)
                w["confinement"] = dict(fraction=bc["b1_clipped_rate_fraction"],
                                        n_cells=bc["n_cells"], n_upper=bc["n_upper"],
                                        n_lower=bc["n_lower"])
            win[(iso, c)] = w
            subrows.append(dict(
                name="domain[%s, config %d]" % (iso, c), in_verdict=True,
                status="pass" if w["n_outside"] == 0 else "fail",
                n_cells=w["n_cells"], n_outside=w["n_outside"],
                max_b1_over_f1=w["max_b1_over_f1"], min_b1_over_f1=w["min_b1_over_f1"],
                max_joint=w["max_joint"],
                rule="-(3/2) F1 <= b1 <= 3 (F1 - |g1|) on the run kernel's final b1, no tolerance"))
    ok_ii = all(w["n_outside"] == 0 for w in win.values())
    # recorded: the frozen table on the same cells
    for iso in IONS:
        for c in CONFIGS:
            w = win[(iso, c)]
            d = dict(name="frozen table[%s, config %d] (b1_reference_q2 = 0; recorded)" % (iso, c),
                     in_verdict=False, status="recorded", n_cells=w["n_cells"],
                     max_unconfined_b1_over_f1=w["frozen_max_unconfined_b1_over_f1"],
                     max_at_x=float(w["frozen_max_at"][0]), max_at_q2=float(w["frozen_max_at"][1]),
                     n_outside_unconfined=w["frozen_n_outside_unconfined"],
                     share_outside_unconfined=float(w["frozen_share_unconfined"]),
                     rows_outside=", ".join("%g" % r for r in w["frozen_outside_rows"]) or "none")
            if iso == "d":
                d["n_outside_final"] = w["frozen_n_outside_final"]
                d["note"] = "the final b1 is confined (J1 note, 2026-11-12); outside counts the table before it"
            subrows.append(d)
    # recorded: where the deuteron's confinement binds under K1
    for c in CONFIGS:
        w = win[("d", c)]
        subrows.append(dict(
            name="deuteron confinement under K1[config %d] (recorded)" % c,
            in_verdict=False, status="recorded",
            b1_clipped_rate_fraction=w["confinement"]["fraction"],
            n_cells=w["confinement"]["n_cells"], n_upper=w["confinement"]["n_upper"],
            n_lower=w["confinement"]["n_lower"],
            my_recount_cells=w["k1_n_outside_unconfined"], my_recount_share=float(w["k1_share_unconfined"]),
            rows=", ".join("%g" % r for r in w["k1_outside_rows"]) or "none",
            max_unconfined_b1_over_f1=w["k1_max_unconfined_b1_over_f1"]))
    # recorded: the price of the reference scale
    floor = _l.make_lhapdf_unpol_sf(_l.UNPOL_SF_DEFAULT).q2_min
    price = {}
    for iso in IONS:
        ion = _ion(_l, iso)
        vals = {}
        for q0 in PRICE_Q0:
            v = floor if q0 == "floor" else q0
            k = lg.shipped_inclusive_kernel(ion, b1_reference_q2=v)
            t = k.tables(PRICE_X, PRICE_AT_Q2)
            vals["%.6g" % v] = k.unconfined_b1(PRICE_X, PRICE_AT_Q2, t.f1) / t.f1
        price[iso] = vals
        ref = vals["2.5"]
        subrows.append(dict(
            name="reference-scale price[%s, x = %g] (recorded)" % (iso, PRICE_X),
            in_verdict=False, status="recorded", q0_floor=floor,
            b1_over_f1=vals, relative_to_2p5={k: v / ref for k, v in vals.items()}))
    status = "pass" if (ok_i and ok_ii) else "fail"
    nd = "/".join(str(win[("d", c)]["n_outside"]) for c in CONFIGS)
    nl = "/".join(str(win[("6Li", c)]["n_outside"]) for c in CONFIGS)
    cd = "/".join(str(win[("d", c)]["n_cells"]) for c in CONFIGS)
    cl = "/".join(str(win[("6Li", c)]["n_cells"]) for c in CONFIGS)
    fl = "/".join(str(win[("6Li", c)]["frozen_n_outside_unconfined"]) for c in CONFIGS)
    fd = "/".join("%.3f" % win[("d", c)]["frozen_max_unconfined_b1_over_f1"] for c in CONFIGS)
    sh = "/".join("%.3g" % win[("d", c)]["confinement"]["fraction"] for c in CONFIGS)
    report = dict(
        name=NAME, status=status,
        generator=("run-surface kernels (K1, b1/F1 at %g GeV2): (i) max |b1/F1(Q2)/b1/F1(%g) - 1| "
                   "= %.2e over %d points (d %.2e, 6Li %.2e); (ii) cells outside -(3/2)F1 <= b1 <= "
                   "3(F1 - |g1|): d %s of %s, 6Li %s of %s (configs 0/1/2); recorded: frozen table "
                   "6Li cells outside %s, d max unconfined b1/F1 %s; d confinement under K1 binds "
                   "on %s of the rate" % (
                       Q2_REF, Q2_REF, worst_i, len(IONS) * len(XS) * len(Q2S),
                       ident["d"]["dev"], ident["6Li"]["dev"], nd, cd, nl, cl, fl, fd, sh)),
        reference=("internal consistency (no data): K1's identity b1/F1(x, Q2) = b1/F1(x, Q0^2) "
                   "and the leading-order spin-1 positivity domain (J1 note, 2026-11-12)"),
        tolerance=("(i) %g relative (declared by phase P1's brief before its values); (ii) the "
                   "domain itself, no tolerance -- %s" % (REL_TOL, LABEL_II)),
        config=dict(xs=", ".join("%g" % x for x in XS), q2=", ".join("%g" % q for q in Q2S),
                    q2_ref=Q2_REF, b1_reference_q2=_l.B1_REFERENCE_Q2,
                    kernel="Pipeline(make_config(isotope)).dis_sampler.kernel (CT18NLO / "
                           "NNPDFpol1.1; MillerB1 on d, Li6B1(MillerB1) on 6Li)",
                    windows="the three default beam configs, every sampler cell"),
        subrows=subrows,
        identity=ident, price=price,
        windows={"%s|%d" % k: dict(n_cells=v["n_cells"], n_outside=v["n_outside"],
                                   outside=v["outside"]) for k, v in win.items()},
    )
    if with_curves:
        report["curves"] = curves(lg)
    if verbose:
        for s in subrows:
            vals = {k: v for k, v in s.items() if k not in ("name", "status", "in_verdict")}
            print("SUBROW | %s[%s] | %s | %s" % (NAME, s["name"], s["status"], vals))
        print("REPORT | %s | %s | %s | %s | %s" % (NAME, report["generator"], report["reference"],
                                                    report["tolerance"], status.upper()))
    return report


def plot(report, out_dir=None):
    """b1/F1 against Q2 at x = 0.871 and 0.955, d | 6Li: frozen dashed, K1
    solid (both before any confinement), the upper bound 3 (1 - |g1|/F1)
    dotted."""
    sys.path.insert(0, HERE)
    import lipolgen as lg
    from _plots import INK_SECONDARY, MUTED, PALETTE, mpl, save, status_title
    c = report.get("curves") or curves(lg)
    plt = mpl()
    fig, axes = plt.subplots(1, 2, figsize=(6.4, 3.9), sharey=True, layout="constrained")
    fig.get_layout_engine().set(rect=(0.0, 0.03, 1.0, 0.905), wspace=0.02)
    colour = {0.871: PALETTE["default"], 0.955: PALETTE["mstw"]}
    for ax, iso in zip(axes, IONS):
        for x in FIG_XS:
            d = c["%s|%g" % (iso, x)]
            ax.plot(d["q2"], d["k1"], color=colour[x], linewidth=2.0, zorder=3)
            ax.plot(d["q2"], d["frozen"], color=colour[x], linewidth=1.4, linestyle="--", zorder=3)
            ax.plot(d["q2"], d["bound"], color=colour[x], linewidth=1.3, linestyle=":", zorder=4)  # above the solid lines: on the deuteron the x = 0.955 bound (0.2592) lies on the x = 0.871 K1 line (0.255) and was hidden under it (supervisor, 2026-11-23)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xlabel("Q2 [GeV2]")
        ax.set_title("deuteron" if iso == "d" else "6Li", fontsize=9, color=INK_SECONDARY)
    axes[0].set_ylabel("b1/F1 per nucleon (before any confinement)")
    axes[0].set_ylim(0.015, 20.0)
    # the legend: two proxies for x (colour), three for the line style; inside
    # the deuteron panel's lower right, below every curve (the lowest there,
    # x = 0.871 under K1, is 0.255; the frozen ones start at Q2 < 10 only)
    h = [axes[0].plot([], [], color=colour[x], linewidth=2.0, label="x = %g" % x)[0] for x in FIG_XS]
    h += [axes[0].plot([], [], color=MUTED, linewidth=2.0, label="K1: b1/F1 at 2.5 GeV2")[0],
          axes[0].plot([], [], color=MUTED, linewidth=1.4, linestyle="--", label="frozen table (until K1)")[0],
          axes[0].plot([], [], color=MUTED, linewidth=1.3, linestyle=":", label="bound 3(1 - |g1|/F1)")[0]]
    axes[0].legend(handles=h, loc="lower right", fontsize=6.4, ncol=1)
    status_title(fig, NAME, report["status"], "K1 identity (1e-12) and the spin-1 domain on every "
                 "default-window cell; the figure: unconfined b1/F1")
    return save(fig, NAME, out_dir)


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    try:
        rep = run(with_curves="--plot" in argv)
        if "--plot" in argv:
            print("figure: %s" % plot(rep))
    except Exception:  # any exception means the harness itself is broken
        traceback.print_exc()
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
