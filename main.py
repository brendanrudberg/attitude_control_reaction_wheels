"""
Entry point. Builds params from config flags, runs the headless simulation,
and writes figures to figures/. Run:  python main.py
"""
import numpy as np

import config
from sim import run_sim
import plotting


def summarize(H):
    t = H["t"]
    err = np.rad2deg(H["err_angle"])
    final = err[-1]
    # 2% settling on the error angle after the command
    cmd_i = np.searchsorted(t, H["params"]["t_command"])
    band = 0.02 * err[cmd_i] if err[cmd_i] > 0 else 0
    ts = np.nan
    for i in range(len(t)-1, cmd_i, -1):
        if err[i] > max(band, 0.5):   # at least 0.5 deg band
            ts = t[i] - H["params"]["t_command"]
            break
    return dict(
        settle_s=ts,
        final_err_deg=final,
        peak_wheel_rads=np.max(np.abs(H["w_rw"])),
        peak_tau_Nm=np.max(np.abs(H["tau_rw"])),
        max_tau_sum=np.max(np.linalg.norm(H["tau_sum"], axis=1)),
        dH=H["H_mag"][-1] - H["H_mag"][0],
    )


def main():
    p = config.build_params()
    H = run_sim(p)
    print("flags:", {k: p[k] for k in ("controller", "estimator", "wheels", "desat", "inertia")})
    for k, v in summarize(H).items():
        print(f"  {k:16s} {v}")
    print("figures:")
    print(" ", plotting.plot_overview(H))
    print(" ", plotting.plot_momentum(H))
    if p["controller"] == "lqr":
        print(" ", plotting.plot_pointing_modes(H))
    if p["estimator"] == "mekf":
        print(" ", plotting.plot_estimator(H))
    if p["desat"]:
        print(" ", plotting.plot_desat(H))


if __name__ == "__main__":
    main()
