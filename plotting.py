"""Report figures, written as PDFs to figures/."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(FIG_DIR, exist_ok=True)

BASELINE_COLOR = "tab:orange"
PROPOSED_COLOR = "tab:blue"
WHEEL_NAMES = ["RW1", "RW2", "RW3", "RW4"]
plt.rcParams.update({"font.size": 11, "legend.fontsize": 9})


def save(fig, name):
    fig.tight_layout()
    fig.savefig(os.path.join(FIG_DIR, name))
    plt.close(fig)


def plot_nominal(H_base, H_prop):
    t = H_prop["t"]
    fig, ax = plt.subplots(figsize=(8, 3.6))
    ax.semilogy(t, np.rad2deg(H_base["err_angle"]), "--", color=BASELINE_COLOR,
                label="baseline (true state)")
    ax.semilogy(t, np.rad2deg(H_prop["err_angle"]), color=PROPOSED_COLOR,
                label="proposed (MEKF estimate)")
    ax.axhline(0.1, color="k", lw=0.8, ls=":", label="0.1 deg")
    ax.fill_between(t, 0, 1, where=(H_prop["mode"] == 1), transform=ax.get_xaxis_transform(),
                    color="green", alpha=0.08, label="fine mode")
    ax.set_xlim(0, 60)
    ax.set_ylim(1e-3, 200)
    ax.set_xlabel("t [s]")
    ax.set_ylabel("true pointing error [deg]")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", ncol=2)
    save(fig, "nominal.pdf")


def plot_failure(H_base, H_prop):
    t = H_prop["t"]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
    ax[0].plot(t, np.rad2deg(H_base["err_angle"]), "--", color=BASELINE_COLOR, label="baseline")
    ax[0].plot(t, np.rad2deg(H_prop["err_angle"]), color=PROPOSED_COLOR, label="proposed")
    ax[0].set_ylabel("true pointing error [deg]")
    ax[1].plot(t, H_prop["w_rw"], label=WHEEL_NAMES)
    ax[1].set_ylabel("wheel speed, proposed [rad/s]")
    for a in ax:
        a.set_xlim(0, 20)
        a.set_xlabel("t [s]")
        a.grid(True, alpha=0.3)
        a.legend(loc="upper right")
    save(fig, "failure.pdf")


def plot_estimator(H):
    t = H["t"]
    err = np.rad2deg(H["att_err_est"])
    bound = 3 * np.rad2deg(np.sqrt(H["P_diag"][:, :3]))
    fig, ax = plt.subplots(3, 1, figsize=(8, 5.4), sharex=True)
    for i, axis in enumerate(["x", "y", "z"]):
        ax[i].plot(t, err[:, i], color=PROPOSED_COLOR, label="estimate error")
        ax[i].plot(t, bound[:, i], "r--", lw=0.8, label="3-sigma bound")
        ax[i].plot(t, -bound[:, i], "r--", lw=0.8)
        ax[i].set_ylim(-1.5, 1.5)
        ax[i].set_ylabel(f"{axis} error [deg]")
        ax[i].grid(True, alpha=0.3)
    ax[0].legend(loc="upper right")
    ax[2].set_xlabel("t [s]")
    save(fig, "estimator.pdf")


def plot_desat(H):
    t = H["t"] / 3600.0
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.4))
    ax[0].plot(t, H["Hw_mag"] * 1e3)
    ax[0].set_ylabel("net wheel momentum [mN m s]")
    ax[1].plot(t, H["w_rw"], label=WHEEL_NAMES)
    ax[1].set_ylabel("wheel speed [rad/s]")
    ax[1].legend(loc="lower right")
    for a in ax:
        a.set_xlabel("t [h]")
        a.grid(True, alpha=0.3)
    save(fig, "desat.pdf")
