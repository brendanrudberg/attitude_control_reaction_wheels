"""
Entry point. Builds params from config flags, runs the headless simulation,
and writes figures to figures/. Run:  python main.py
"""
import config
from sim import run_sim
import plotting
from results import metrics


def main():
    p = config.build_params()
    H = run_sim(p)
    print("flags:", {k: p[k] for k in ("controller", "estimator", "wheels", "desat", "inertia")})
    for k, v in metrics(H).items():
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
