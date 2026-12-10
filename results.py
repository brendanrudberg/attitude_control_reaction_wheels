"""
Regenerates every figure, table and simulated number in the report.

Run:  python results.py
"""
import json
import os
import numpy as np

import config
import plotting
from lqr_controller import TwoModeLQR
from magnetics import orbit_period
from sim import run_sim

N_SEEDS = 20
N_SLEWS = 30

BASELINE = dict(controller="baseline", estimator="truth")
PROPOSED = dict(controller="lqr", estimator="mekf")

# magnetometer and gyro noise cut by three, softer fine-mode gain
BETTER_SENSORS = dict(mag_noise=config.MAG_NOISE / 3, gyro_arw=config.GYRO_ARW / 3,
                      rho_fine=100.0)


def run(design, **settings):
    return run_sim(config.build_params(**design, **settings))


def settling_time(H):
    """Time after the command at 1 s to stay within 2% of the slew angle [s]."""
    t = H["t"]
    err = H["err_angle"]
    i_command = int(np.searchsorted(t, 1.0))
    band = 0.02 * err[i_command]
    last_outside = i_command
    for i in range(i_command, len(t)):
        if err[i] > band:
            last_outside = i
    return float(t[last_outside] - 1.0)


def last_5_s(H):
    """Pointing error [deg], body rate [deg/s] and estimation error [deg]."""
    tail = H["t"] > H["t"][-1] - 5.0
    pointing = np.rad2deg(H["err_angle"][tail])
    rate = np.rad2deg(np.linalg.norm(H["rate"][tail], axis=1))
    estimation = np.rad2deg(np.linalg.norm(H["att_err_est"][tail], axis=1))
    return pointing, rate, estimation


def metrics(H):
    pointing, rate, estimation = last_5_s(H)
    return dict(
        settle_s=settling_time(H),
        ss_err_deg=float(np.mean(pointing)),
        jitter_deg_s=float(np.mean(rate)),
        est_err_deg=float(np.mean(estimation)),
        peak_wheel_rads=float(np.max(np.abs(H["w_rw"]))),
        peak_Hw_mNms=float(np.max(H["Hw_mag"]) * 1e3),
    )


def monte_carlo(**settings):
    """Nominal slew over N_SEEDS noise seeds, with the last 5 s of all runs pooled."""
    all_pointing, all_estimation, jitter, settle, inside = [], [], [], [], []
    for seed in range(N_SEEDS):
        H = run(PROPOSED, seed=seed, **settings)
        pointing, rate, estimation = last_5_s(H)
        all_pointing.append(pointing)
        all_estimation.append(estimation)
        jitter.append(np.mean(rate))
        settle.append(settling_time(H))
        bound = 3.0 * np.sqrt(H["P_diag"][:, :3])
        inside.append(np.mean(np.abs(H["att_err_est"]) < bound))
    return dict(
        pointing_p997_deg=float(np.percentile(all_pointing, 99.7)),
        estimate_p997_deg=float(np.percentile(all_estimation, 99.7)),
        estimate_max_deg=float(np.max(all_estimation)),
        jitter_mean_deg_s=float(np.mean(jitter)),
        jitter_worst_deg_s=float(np.max(jitter)),
        settle_max_s=float(np.max(settle)),
        fraction_inside_3sigma=float(np.mean(inside)),
    )


def compare_random_slews(**settings):
    """Fly both designs on the same N_SLEWS random slews."""
    rng = np.random.default_rng(123)
    roll = np.deg2rad(rng.uniform(-180, 180, N_SLEWS))
    pitch = np.deg2rad(rng.uniform(-80, 80, N_SLEWS))
    yaw = np.deg2rad(rng.uniform(-180, 180, N_SLEWS))
    settle_base, settle_prop, Hw_base, Hw_prop, wheel_prop = [], [], [], [], []
    faster = 0
    for i in range(N_SLEWS):
        slew = dict(roll=roll[i], pitch=pitch[i], yaw=yaw[i], t_total=30.0, seed=i)
        base = run(BASELINE, **slew, **settings)
        prop = run(PROPOSED, **slew, **settings)
        settle_base.append(settling_time(base))
        settle_prop.append(settling_time(prop))
        Hw_base.append(np.max(base["Hw_mag"]) * 1e3)
        Hw_prop.append(np.max(prop["Hw_mag"]) * 1e3)
        wheel_prop.append(np.max(np.abs(prop["w_rw"])))
        # count only differences of at least one 0.1 s step
        if settle_prop[i] < settle_base[i] - 0.05:
            faster += 1
    return dict(
        settle_base_s=float(np.mean(settle_base)),
        settle_prop_s=float(np.mean(settle_prop)),
        settle_worst_base_s=float(np.max(settle_base)),
        settle_worst_prop_s=float(np.max(settle_prop)),
        proposed_faster=faster,
        peak_Hw_base_mNms=float(np.mean(Hw_base)),
        peak_Hw_prop_mNms=float(np.mean(Hw_prop)),
        peak_wheel_worst_prop_rads=float(np.max(wheel_prop)),
    )


def write_table(name, lines):
    with open(os.path.join(plotting.FIG_DIR, name), "w") as f:
        f.write("\n".join(lines))


def write_main_table(rows):
    lines = ["\\begin{tabular}{llrrrr}", "\\toprule",
             " & & $t_s$ & Pointing error & Peak wheel speed & Peak $H_w$ \\\\",
             "Case & Design & [s] & [deg] & [rad/s] & [mN$\\cdot$m$\\cdot$s] \\\\", "\\midrule"]
    for case, design, m in rows:
        lines.append(f"{case} & {design} & {m['settle_s']:.1f} & {m['ss_err_deg']:.3f} & "
                     f"{m['peak_wheel_rads']:.1f} & {m['peak_Hw_mNms']:.3f} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    write_table("tab_main.tex", lines)


def write_slews_table(rows):
    lines = ["\\begin{tabular}{lrrrrr}", "\\toprule",
             " & \\multicolumn{2}{c}{Mean $t_s$ [s]} & Proposed & "
             "\\multicolumn{2}{c}{Mean peak $H_w$ [mN$\\cdot$m$\\cdot$s]} \\\\",
             "Case & Baseline & Proposed & faster & Baseline & Proposed \\\\", "\\midrule"]
    for case, m in rows:
        lines.append(f"{case} & {m['settle_base_s']:.1f} & {m['settle_prop_s']:.1f} & "
                     f"{m['proposed_faster']} of {N_SLEWS} & {m['peak_Hw_base_mNms']:.3f} & "
                     f"{m['peak_Hw_prop_mNms']:.3f} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    write_table("tab_slews.tex", lines)


def write_truth_table(rows):
    lines = ["\\begin{tabular}{llrrr}", "\\toprule",
             "Design & Feedback & $t_s$ [s] & Pointing error [deg] & Jitter [deg/s] \\\\",
             "\\midrule"]
    for design, feedback, m in rows:
        lines.append(f"{design} & {feedback} & {m['settle_s']:.1f} & {m['ss_err_deg']:.3f} & "
                     f"{m['jitter_deg_s']:.3f} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    write_table("tab_truth.tex", lines)


def write_sensor_table(assumed, better):
    rows = [
        ("R1: pointing error, worst of 20 seeds [deg]", "0.1", "pointing_p997_deg"),
        ("R2: jitter, mean [deg/s]", "0.01", "jitter_mean_deg_s"),
        ("R2: jitter, worst of 20 seeds [deg/s]", "0.01", "jitter_worst_deg_s"),
        ("R4: estimation error, worst of 20 seeds [deg]", "0.1", "estimate_p997_deg"),
    ]
    lines = ["\\begin{tabular}{lrrr}", "\\toprule",
             "Quantity & Limit & Assumed sensors & Better sensors \\\\", "\\midrule"]
    for label, limit, key in rows:
        lines.append(f"{label} & {limit} & {assumed[key]:.3f} & {better[key]:.3f} \\\\")
    lines += ["\\bottomrule", "\\end{tabular}"]
    write_table("tab_sensors.tex", lines)


def main():
    base = run(BASELINE)
    prop = run(PROPOSED)
    base_fail = run(BASELINE, t_failure=1.0)
    prop_fail = run(PROPOSED, t_failure=1.0)
    main_rows = [
        ("Nominal", "Baseline", metrics(base)),
        ("Nominal", "Proposed", metrics(prop)),
        ("Wheel 1 failed", "Baseline", metrics(base_fail)),
        ("Wheel 1 failed", "Proposed", metrics(prop_fail)),
        ("+20\\% inertia", "Baseline", metrics(run(BASELINE, inertia_scale=1.2))),
        ("+20\\% inertia", "Proposed", metrics(run(PROPOSED, inertia_scale=1.2))),
        ("$-$20\\% inertia", "Baseline", metrics(run(BASELINE, inertia_scale=0.8))),
        ("$-$20\\% inertia", "Proposed", metrics(run(PROPOSED, inertia_scale=0.8))),
    ]
    write_main_table(main_rows)

    slew_rows = [
        ("Nominal", compare_random_slews()),
        ("Wheel 1 failed", compare_random_slews(t_failure=1.0)),
        ("+20\\% inertia", compare_random_slews(inertia_scale=1.2)),
        ("$-$20\\% inertia", compare_random_slews(inertia_scale=0.8)),
    ]
    write_slews_table(slew_rows)

    truth_rows = [
        ("Proposed", "True state", metrics(run(dict(controller="lqr", estimator="truth")))),
        ("Proposed", "MEKF estimate", metrics(prop)),
        ("Baseline", "True state", metrics(base)),
        ("Baseline", "MEKF estimate", metrics(run(dict(controller="baseline", estimator="mekf")))),
    ]
    write_truth_table(truth_rows)

    assumed = monte_carlo()
    better = monte_carlo(**BETTER_SENSORS)
    write_sensor_table(assumed, better)

    no_detection = run(PROPOSED, t_failure=1.0, fault_detection=False)
    i_detected = int(np.argmax(prop_fail["n_live"] < 4))

    # slew from rest with the original wheels: total momentum should stay at zero
    momentum_original = run(BASELINE, plant="original", wheels="original", t_total=10.0)
    momentum_corrected = run(BASELINE, plant="corrected", wheels="original", t_total=10.0)

    desat = run(dict(controller="lqr", estimator="truth"), desat=True, dt=0.25,
                t_total=3 * orbit_period(), t_command=0.0, roll=0.0, pitch=0.0, yaw=0.0,
                w_rw0=np.array([200.0, 150.0, -180.0, 120.0]))

    plotting.plot_nominal(base, prop)
    plotting.plot_failure(base_fail, prop_fail)
    plotting.plot_estimator(prop)
    plotting.plot_desat(desat)

    lqr = TwoModeLQR(config.build_params())
    slew_poles, fine_poles = lqr.poles()
    bias_error = np.linalg.norm(prop["bias_est"][-1] - config.GYRO_BIAS0)

    numbers = dict(
        main=main_rows,
        random_slews=slew_rows,
        truth_vs_estimate=truth_rows,
        assumed_sensors=assumed,
        better_sensors=better,
        slew_angle_deg=float(np.rad2deg(np.max(base["err_angle"]))),
        bias_error_end_deg_s=float(np.rad2deg(bias_error)),
        fault_detection_s=float(prop_fail["t"][i_detected] - 1.0),
        settle_without_detection_s=settling_time(no_detection),
        peak_momentum_original_plant_mNms=float(np.max(momentum_original["H_mag"]) * 1e3),
        peak_momentum_corrected_plant_mNms=float(np.max(momentum_corrected["H_mag"]) * 1e3),
        desat_Hw_start_mNms=float(desat["Hw_mag"][0] * 1e3),
        desat_Hw_end_mNms=float(desat["Hw_mag"][-1] * 1e3),
        desat_wheel_speed_end_rads=[float(w) for w in desat["w_rw"][-1]],
        desat_peak_dipole_Am2=float(np.max(np.abs(desat["m_dipole"]))),
        lqr_u_max_Nm=float(lqr.u_max),
        lqr_omega_max_rads=float(lqr.omega_max),
        lqr_slew_poles=[f"{pole:.2f}" for pole in slew_poles],
        lqr_fine_poles=[f"{pole:.2f}" for pole in fine_poles],
    )
    with open(os.path.join(plotting.FIG_DIR, "numbers.json"), "w") as f:
        json.dump(numbers, f, indent=2)


if __name__ == "__main__":
    main()
