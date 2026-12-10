"""
Results driver: regenerates every figure, table and quoted number in the report.

Run:  python results.py
Writes PDFs, tab_*.tex and numbers.json to figures/.
"""
import json
import os
import numpy as np

import config
import plotting
from lqr_controller import TwoModeLQR
from magnetics import orbit_period
from sim import run_sim

OUT = plotting.FIG_DIR
TAIL = 5.0                # steady-state window at the end of a run [s]
N_SEEDS = 20              # noise seeds for the Monte Carlo statistics
FAILURE = dict(failure_enabled=True, t_failure=1.0, failure_duration=1e9)

# Both controllers fly the same corrected plant with aligned CW0017 wheels.
BASELINE = dict(controller="baseline", estimator="truth", wheels="cw0017",
                plant="fixed", align_err=False)
PROPOSED = dict(controller="lqr", estimator="mekf", wheels="cw0017")

# Sensor set needed to close R1, R2 and R4: magnetometer and gyro noise cut by
# three, with a softer fine-pointing gain.
UPGRADE = dict(mag_noise=config.MAG_NOISE / 3, gyro_arw=config.GYRO_ARW / 3,
               rho_fine=100.0)


def run(cfg, **extra):
    settings = dict(cfg)
    settings.update(extra)
    return run_sim(config.build_params(**settings))


def settling_time(H):
    """Time after the command to stay within 2% of the slew angle [s]."""
    t = H["t"]
    err = H["err_angle"]
    i_cmd = int(np.searchsorted(t, H["params"]["t_command"]))
    band = 0.02 * err[i_cmd]
    last_outside = i_cmd
    for i in range(i_cmd, len(t)):
        if err[i] > band:
            last_outside = i
    return float(t[last_outside] - H["params"]["t_command"])


def body_rate_deg(H):
    return np.rad2deg(np.linalg.norm(H["state"][:, 4:], axis=1))


def estimate_error_deg(H):
    return np.rad2deg(np.linalg.norm(H["att_err_est"], axis=1))


def three_sigma_deg(H):
    """Root-sum-square of the three per-axis 3-sigma attitude bounds [deg]."""
    return 3.0 * np.rad2deg(np.sqrt(np.sum(H["P_diag"][:, :3], axis=1)))


def metrics(H):
    tail = H["t"] > H["t"][-1] - TAIL
    m = dict(
        settle_s=settling_time(H),
        ss_err_deg=float(np.mean(np.rad2deg(H["err_angle"])[tail])),
        jitter_deg_s=float(np.mean(body_rate_deg(H)[tail])),
        peak_wheel_rads=float(np.max(np.abs(H["w_rw"]))),
        peak_tau_mNm=float(np.max(np.abs(H["tau_rw"])) * 1e3),
        peak_Hw_mNms=float(np.max(H["Hw_mag"]) * 1e3),
        est_err_deg=None,
    )
    if H["params"]["estimator"] == "mekf":
        m["est_err_deg"] = float(np.mean(estimate_error_deg(H)[tail]))
    return m


def monte_carlo(**extra):
    """Nominal slew over N_SEEDS noise seeds; errors are pooled over the last 5 s."""
    pointing, estimate, jitter, settle, inside = [], [], [], [], []
    for seed in range(N_SEEDS):
        H = run(PROPOSED, seed=seed, **extra)
        tail = H["t"] > H["t"][-1] - TAIL
        pointing.append(np.rad2deg(H["err_angle"])[tail])
        estimate.append(estimate_error_deg(H)[tail])
        jitter.append(np.mean(body_rate_deg(H)[tail]))
        settle.append(settling_time(H))
        bound = 3.0 * np.sqrt(H["P_diag"][:, :3])
        inside.append(np.mean(np.abs(H["att_err_est"]) < bound))
    H = run(PROPOSED, t_total=600.0, **extra)
    return dict(
        pointing_mean_deg=float(np.mean(pointing)),
        pointing_p997_deg=float(np.percentile(pointing, 99.7)),
        estimate_mean_deg=float(np.mean(estimate)),
        estimate_p997_deg=float(np.percentile(estimate, 99.7)),
        jitter_mean_deg_s=float(np.mean(jitter)),
        jitter_worst_deg_s=float(np.max(jitter)),
        settle_min_s=float(np.min(settle)),
        settle_max_s=float(np.max(settle)),
        fraction_inside_3sigma=float(np.mean(inside)),
        filter_3sigma_60s_deg=float(three_sigma_deg(H)[599]),
        filter_3sigma_600s_deg=float(three_sigma_deg(H)[-1]),
    )


def momentum_audit(H):
    """Peak actuator torque imbalance [N.m] and peak total momentum [N.m.s], starting from rest."""
    return dict(peak_tau_sum=float(np.max(np.linalg.norm(H["tau_sum"], axis=1))),
                peak_H=float(np.max(H["H_mag"])))


def filter_errors(H):
    """Estimate errors after the first update and at the end of the run."""
    bias_err = np.rad2deg(np.linalg.norm(H["bias_est"] - H["params"]["gyro_bias0"], axis=1))
    att_err = estimate_error_deg(H)
    return dict(att_start_deg=float(att_err[0]), att_end_deg=float(att_err[-1]),
                bias_start_deg_s=float(bias_err[0]), bias_end_deg_s=float(bias_err[-1]))


def desaturation():
    p = config.build_params(controller="lqr", estimator="truth", wheels="cw0017", desat=True,
                            roll=0.0, pitch=0.0, yaw=0.0, t_command=0.0, dt=0.25,
                            w_rw0=np.array([200.0, 150.0, -180.0, 120.0]))
    p["t_total"] = 3 * orbit_period(p)
    H = run_sim(p)
    start, end = H["Hw_mag"][0], H["Hw_mag"][-1]
    return H, dict(
        n_orbits=3,
        Hw_start_mNms=float(start * 1e3),
        Hw_end_mNms=float(end * 1e3),
        drop_pct=float(100 * (1 - end / start)),
        wheel_speed_end_rads=[float(w) for w in H["w_rw"][-1]],
        peak_pt_deg=float(np.max(np.rad2deg(H["err_angle"]))),
        peak_dipole=float(np.max(np.abs(H["m_dipole"]))),
    )


def fmt(x, nd):
    return "--" if x is None else f"{x:.{nd}f}"


def write_table(name, lines):
    with open(os.path.join(OUT, name), "w") as f:
        f.write("\n".join(lines))


def write_main_table(rows):
    lines = ["\\begin{tabular}{llrrrrrr}", "\\toprule",
             "Scenario & Design & $t_s$ [s] & SS err [deg] & peak $\\omega_w$ [rad/s] "
             "& peak $\\tau_w$ [mN$\\cdot$m] & peak $H_w$ [mN$\\cdot$m$\\cdot$s] "
             "& est err [deg] \\\\", "\\midrule"]
    for name, design, m in rows:
        lines.append(f"{name} & {design} & {fmt(m['settle_s'], 1)} & {fmt(m['ss_err_deg'], 3)} & "
                     f"{fmt(m['peak_wheel_rads'], 1)} & {fmt(m['peak_tau_mNm'], 3)} & "
                     f"{fmt(m['peak_Hw_mNms'], 3)} & {fmt(m['est_err_deg'], 3)} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    write_table("tab_main.tex", lines)


def write_truth_table(rows):
    lines = ["\\begin{tabular}{llrrrr}", "\\toprule",
             "Controller & Feedback & $t_s$ [s] & SS err [deg] & jitter [deg/s] & est err [deg] \\\\",
             "\\midrule"]
    for design, feedback, m in rows:
        lines.append(f"{design} & {feedback} & {fmt(m['settle_s'], 1)} & {fmt(m['ss_err_deg'], 3)} & "
                     f"{fmt(m['jitter_deg_s'], 3)} & {fmt(m['est_err_deg'], 3)} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    write_table("tab_truth.tex", lines)


def write_upgrade_table(assumed, upgraded):
    quantities = [
        ("Pointing error, mean [deg]", "pointing_mean_deg"),
        ("Pointing error, 99.7th percentile [deg] (R1)", "pointing_p997_deg"),
        ("Jitter, mean [deg/s] (R2)", "jitter_mean_deg_s"),
        ("Jitter, worst seed [deg/s]", "jitter_worst_deg_s"),
        ("Estimation error, 99.7th percentile [deg] (R4)", "estimate_p997_deg"),
        ("Filter 3$\\sigma$ after 10 min [deg]", "filter_3sigma_600s_deg"),
    ]
    lines = ["\\begin{tabular}{lrr}", "\\toprule",
             "Quantity & Assumed sensors & Better sensors, softer gain \\\\", "\\midrule"]
    for label, key in quantities:
        lines.append(f"{label} & {assumed[key]:.3f} & {upgraded[key]:.3f} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    write_table("tab_upgrade.tex", lines)


def write_desat_table(d):
    w = ", ".join(f"{abs(x):.0f}" for x in d["wheel_speed_end_rads"])
    write_table("tab_desat.tex", [
        "\\begin{tabular}{lr}", "\\toprule", "Quantity & Value \\\\ \\midrule",
        f"Orbits simulated & {d['n_orbits']} \\\\",
        f"Net wheel momentum, start & \\SI{{{d['Hw_start_mNms']:.3f}}}{{\\milli\\newton\\metre\\second}} \\\\",
        f"Net wheel momentum, end & \\SI{{{d['Hw_end_mNms']:.3f}}}{{\\milli\\newton\\metre\\second}} \\\\",
        f"Reduction & {d['drop_pct']:.0f}\\% \\\\",
        f"Wheel speeds, end (magnitude) & {w} rad/s \\\\",
        f"Peak pointing error (true-state feedback) & \\SI{{{d['peak_pt_deg']:.4f}}}{{\\degree}} \\\\",
        f"Peak dipole & \\SI{{{d['peak_dipole']:.3f}}}{{\\ampere\\metre\\squared}} \\\\",
        "\\bottomrule", "\\end{tabular}"])


def main():
    scenarios = [
        ("Nominal slew", {}),
        ("Single-wheel failure", FAILURE),
        ("+20\\% inertia", dict(inertia_scale=1.2)),
        ("$-$20\\% inertia", dict(inertia_scale=0.8)),
    ]
    rows = []
    runs = {}
    for name, extra in scenarios:
        Hb = run(BASELINE, **extra)
        Hp = run(PROPOSED, **extra)
        runs[name] = (Hb, Hp)
        rows.append((name, "Baseline (cascaded)", metrics(Hb)))
        rows.append((name, "Proposed (LQR+MEKF)", metrics(Hp)))
    # The baseline is fed the true state, so eclipse only affects the proposed design.
    rows.append(("Eclipse from 20 s", "Proposed (LQR+MEKF)",
                 metrics(run(PROPOSED, eclipse_window=(20.0, 60.0)))))

    Hb, Hp = runs["Nominal slew"]
    Hf = runs["Single-wheel failure"][1]
    truth_rows = [
        ("Proposed", "True state", metrics(run(PROPOSED, estimator="truth"))),
        ("Proposed", "MEKF estimate", metrics(Hp)),
        ("Baseline", "True state", metrics(Hb)),
        ("Baseline", "MEKF estimate", metrics(run(BASELINE, estimator="mekf"))),
    ]

    H_shipped = run(dict(controller="baseline", wheels="baseline"))
    H_corrected = run(dict(controller="baseline", wheels="baseline", plant="fixed", align_err=False))

    step_check = {}
    for dt in (0.1, 0.05, 0.025):
        step_check[str(dt)] = dict(
            baseline_settle_s=settling_time(run(BASELINE, dt=dt)),
            proposed_settle_s=settling_time(run(PROPOSED, dt=dt)))

    eclipse_start = 600.0
    H_eclipse = run(PROPOSED, t_total=2700.0, eclipse_window=(eclipse_start, 2700.0))
    in_eclipse = H_eclipse["t"] >= eclipse_start

    H_desat, desat = desaturation()

    plotting.plot_overview(Hp, "overview_proposed.pdf")
    plotting.plot_overview(Hf, "overview_failure.pdf")
    plotting.plot_momentum(H_shipped, "momentum_baseline.pdf")
    plotting.plot_pointing_modes(Hp, "pointing_modes.pdf", baseline=Hb)
    plotting.plot_estimator(Hp, "estimator.pdf")
    plotting.plot_desat(H_desat, "desat.pdf")

    write_main_table(rows)
    write_truth_table(truth_rows)
    write_desat_table(desat)
    assumed = monte_carlo()
    upgraded = monte_carlo(**UPGRADE)
    write_upgrade_table(assumed, upgraded)

    detected = int(np.argmax(Hf["n_live"] < 4))
    numbers = dict(
        main=rows, truth_vs_estimate=truth_rows, desat=desat,
        slew_angle_deg=float(np.max(np.rad2deg(Hb["err_angle"]))),
        fault_detection_s=float(Hf["t"][detected] - Hf["params"]["t_failure"]),
        failure_without_fdir=metrics(run(PROPOSED, fdir=False, **FAILURE)),
        half_torque_settle_s=settling_time(run(PROPOSED, torque_margin=0.5)),
        step_check=step_check,
        audit_shipped=momentum_audit(H_shipped),
        audit_corrected=momentum_audit(H_corrected),
        filter=filter_errors(Hp),
        monte_carlo=assumed,
        monte_carlo_upgraded=upgraded,
        eclipse_35min=dict(filter_3sigma_deg=float(three_sigma_deg(H_eclipse)[-1]),
                           peak_err_deg=float(np.max(estimate_error_deg(H_eclipse)[in_eclipse]))),
        lqr=TwoModeLQR(Hp["params"]).closed_loop_summary(),
    )
    with open(os.path.join(OUT, "numbers.json"), "w") as f:
        json.dump(numbers, f, indent=2)
    print(json.dumps(numbers, indent=1))


if __name__ == "__main__":
    main()
