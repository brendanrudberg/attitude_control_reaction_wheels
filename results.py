"""
Results driver: regenerates every figure and table used in the report.

Run:  python results.py
Writes PDFs to figures/ and LaTeX tables + raw numbers to figures/tables.tex
and figures/numbers.json.
"""
import json
import os
import numpy as np

import config
from sim import run_sim
import plotting

OUT = plotting.FIG_DIR
SETTLE_FRAC = 0.02        # 2% settling band on the slew magnitude
REQ_POINT_DEG = 0.1       # Earth-observation fine-pointing requirement (derived)


def metrics(H, has_est):
    t = H["t"]
    err = np.rad2deg(H["err_angle"])
    cmd_i = int(np.searchsorted(t, H["params"]["t_command"]))
    slew_mag = err[cmd_i]
    band = max(SETTLE_FRAC * slew_mag, 1e-6)
    settle = np.nan
    for i in range(len(t)-1, cmd_i, -1):
        if err[i] > band:
            settle = t[i] - H["params"]["t_command"]
            break
    tail = t > (t[-1] - 5.0)
    ss = float(np.mean(err[tail]))
    m = dict(
        settle_s=float(settle),
        ss_err_deg=ss,
        peak_wheel_rads=float(np.max(np.abs(H["w_rw"]))),
        peak_tau_mNm=float(np.max(np.abs(H["tau_rw"])) * 1e3),
        peak_Hw_mNms=float(np.max(H["Hw_mag"]) * 1e3),
    )
    if has_est:
        est_err = np.rad2deg(np.linalg.norm(H["att_err_est"], axis=1))
        m["est_err_deg"] = float(np.mean(est_err[tail]))
    else:
        m["est_err_deg"] = None
    return m


def base_cfg():
    return dict(controller="baseline", estimator="truth", wheels="cw0017")


def prop_cfg():
    return dict(controller="lqr", estimator="mekf", wheels="cw0017")


def run(cfg, **extra):
    p = config.build_params(**cfg, **extra)
    return run_sim(p), (cfg.get("estimator") == "mekf")


def fmt(x, nd=2):
    if x is None:
        return "--"
    if isinstance(x, float) and np.isnan(x):
        return "n/a"
    return f"{x:.{nd}f}"


def main():
    rows = []           # (scenario, design, metrics)
    scenarios = [
        ("Nominal slew", {}),
        ("Single-wheel failure", dict(failure_enabled=True, t_failure=1.0, failure_duration=1e9)),
        ("+20\\% inertia", dict(inertia_scale=1.2)),
    ]

    figs = {}
    for name, extra in scenarios:
        Hb, _ = run(base_cfg(), **extra)
        Hp, estp = run(prop_cfg(), **extra)
        rows.append((name, "Baseline (cascaded)", metrics(Hb, False)))
        rows.append((name, "Proposed (LQR+MEKF)", metrics(Hp, estp)))
        if name == "Nominal slew":
            figs["overview_baseline"] = plotting.plot_overview(Hb, "overview_baseline.pdf")
            figs["overview_proposed"] = plotting.plot_overview(Hp, "overview_proposed.pdf")
            figs["momentum_baseline"] = plotting.plot_momentum(Hb, "momentum_baseline.pdf")
            figs["pointing_modes"] = plotting.plot_pointing_modes(Hp, "pointing_modes.pdf")
            figs["estimator"] = plotting.plot_estimator(Hp, "estimator.pdf")
        if name == "Single-wheel failure":
            figs["overview_failure"] = plotting.plot_overview(Hp, "overview_failure.pdf")
            nlive = np.array(Hp["n_live"])
            det = np.argmax(nlive < 4) if (nlive < 4).any() else -1
            fdir_info = dict(
                detect_time_s=float(Hp["t"][det] - Hp["params"]["t_failure"]) if det >= 0 else None,
                n_live_end=int(nlive[-1]),
            )

    # truth-fed vs estimate-fed (proposed controller only, nominal)
    Ht, _ = run(dict(controller="lqr", estimator="truth", wheels="cw0017"))
    He, _ = run(prop_cfg())
    tf = metrics(Ht, False)
    ef = metrics(He, True)

    # desaturation (bonus)
    pd = config.build_params(controller="lqr", wheels="cw0017", desat=True)
    pd["roll"] = pd["pitch"] = pd["yaw"] = 0.0
    pd["t_command"] = 0.0
    pd["w_rw0"] = np.array([200., 150., -180., 120.])
    pd["dt"] = 0.25
    pd["t_total"] = 3 * 5671.0
    Hd = run_sim(pd)
    figs["desat"] = plotting.plot_desat(Hd, "desat.pdf")
    desat = dict(
        Hw_start_mNms=float(Hd["Hw_mag"][0]*1e3),
        Hw_end_mNms=float(Hd["Hw_mag"][-1]*1e3),
        drop_pct=float(100*(1 - Hd["Hw_mag"][-1]/Hd["Hw_mag"][0])),
        peak_pt_deg=float(np.rad2deg(Hd["err_angle"]).max()),
        peak_dipole=float(np.abs(Hd["m_dipole"]).max()),
        n_orbits=float(pd["t_total"]/5671.0),
    )

    # ---- write LaTeX tables ----
    lines = []
    lines.append("% main comparison table")
    lines.append("\\begin{tabular}{llrrrrrr}")
    lines.append("\\toprule")
    lines.append("Scenario & Design & $t_s$ [s] & SS err [deg] & peak $\\omega_w$ [rad/s] "
                 "& peak $\\tau_w$ [mN$\\cdot$m] & peak $H_w$ [mN$\\cdot$ms] & est err [deg] \\\\")
    lines.append("\\midrule")
    for name, design, m in rows:
        lines.append(f"{name} & {design} & {fmt(m['settle_s'])} & {fmt(m['ss_err_deg'],3)} & "
                     f"{fmt(m['peak_wheel_rads'],1)} & {fmt(m['peak_tau_mNm'],3)} & "
                     f"{fmt(m['peak_Hw_mNms'],3)} & {fmt(m['est_err_deg'],3)} \\\\")
    lines.append("\\bottomrule")
    lines.append("\\end{tabular}")
    lines.append("")
    lines.append("% truth-fed vs estimate-fed (proposed, nominal)")
    lines.append("\\begin{tabular}{lrrr}")
    lines.append("\\toprule")
    lines.append("Feedback & $t_s$ [s] & SS err [deg] & est err [deg] \\\\")
    lines.append("\\midrule")
    lines.append(f"True state & {fmt(tf['settle_s'])} & {fmt(tf['ss_err_deg'],3)} & -- \\\\")
    lines.append(f"MEKF estimate & {fmt(ef['settle_s'])} & {fmt(ef['ss_err_deg'],3)} & {fmt(ef['est_err_deg'],3)} \\\\")
    lines.append("\\bottomrule")
    lines.append("\\end{tabular}")
    lines.append("")
    lines.append("% desaturation")
    lines.append("\\begin{tabular}{lr}")
    lines.append("\\toprule")
    lines.append("Quantity & Value \\\\ \\midrule")
    lines.append(f"Orbits simulated & {desat['n_orbits']:.1f} \\\\")
    lines.append(f"Wheel momentum start & {desat['Hw_start_mNms']:.3f} mN$\\cdot$ms \\\\")
    lines.append(f"Wheel momentum end & {desat['Hw_end_mNms']:.3f} mN$\\cdot$ms \\\\")
    lines.append(f"Reduction & {desat['drop_pct']:.0f}\\% \\\\")
    lines.append(f"Peak pointing error & {desat['peak_pt_deg']:.4f} deg \\\\")
    lines.append(f"Peak dipole & {desat['peak_dipole']:.3f} A$\\cdot$m$^2$ \\\\")
    lines.append("\\bottomrule")
    lines.append("\\end{tabular}")

    with open(os.path.join(OUT, "tables.tex"), "w") as f:
        f.write("\n".join(lines))

    numbers = dict(
        rows=[(n, d, m) for n, d, m in rows],
        truth_fed=tf, est_fed=ef, desat=desat, figs=figs,
        fdir=fdir_info, req_point_deg=REQ_POINT_DEG,
    )
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(numbers, f, indent=2)

    # ---- console summary ----
    print("\n=== MAIN COMPARISON ===")
    for name, design, m in rows:
        print(f"{name:22s} {design:20s} ts={fmt(m['settle_s']):>6} ssErr={fmt(m['ss_err_deg'],3):>7} "
              f"peakW={fmt(m['peak_wheel_rads'],1):>7} peakTau={fmt(m['peak_tau_mNm'],3):>7} "
              f"estErr={fmt(m['est_err_deg'],3)}")
    print("\n=== TRUTH vs ESTIMATE (proposed, nominal) ===")
    print("truth   ", tf)
    print("estimate", ef)
    print("\n=== DESAT ===")
    print(desat)
    print("\nfigures:", list(figs.values()))


if __name__ == "__main__":
    main()
