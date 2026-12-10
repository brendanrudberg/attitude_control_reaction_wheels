"""
Plotting for the headless simulation. Every function takes a history dict from
run_sim and writes a PDF into figures/. No GUI backend is selected.
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

FIG_DIR = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(FIG_DIR, exist_ok=True)

BASELINE_COLOR = "tab:orange"
PROPOSED_COLOR = "tab:blue"
plt.rcParams.update({"font.size": 11, "legend.fontsize": 9})


def _save(fig, name):
    path = os.path.join(FIG_DIR, name)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def _shade_fine_mode(ax, t, mode):
    ax.fill_between(t, 0, 1, where=(mode == 1), transform=ax.get_xaxis_transform(),
                    color="green", alpha=0.08, label="fine mode")


def _finish(axes):
    for ax in axes:
        ax.set_xlabel("t [s]")
        ax.grid(True, alpha=0.3)


def plot_overview(H, name="overview.pdf"):
    t = H["t"]
    wheels = [f"RW{i+1}" for i in range(4)]
    fig, ax = plt.subplots(2, 2, figsize=(10, 6.5))
    ax[0, 0].plot(t, np.rad2deg(H["err_angle"]), color=PROPOSED_COLOR, label="true error")
    _shade_fine_mode(ax[0, 0], t, H["mode"])
    ax[0, 0].legend()
    ax[0, 0].set_ylabel("pointing error [deg]")
    ax[0, 1].plot(t, H["state"][:, 4:], label=["x", "y", "z"])
    ax[0, 1].legend()
    ax[0, 1].set_ylabel("body rate [rad/s]")
    ax[1, 0].plot(t, H["w_rw"], label=wheels)
    ax[1, 0].legend()
    ax[1, 0].set_ylabel("wheel speed [rad/s]")
    ax[1, 1].plot(t, H["tau_rw"] * 1e3, label=wheels)
    ax[1, 1].legend()
    ax[1, 1].set_ylabel("wheel torque [mN m]")
    _finish(ax.ravel())
    return _save(fig, name)


def plot_momentum(H, name="momentum.pdf"):
    t = H["t"]
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(t, H["H_mag"] * 1e3, label="total $|H|$")
    ax[0].plot(t, H["Hw_mag"] * 1e3, "--", label="wheels $|h_w|$")
    ax[0].set_ylabel("angular momentum [mN m s]")
    ax[0].legend()
    ax[1].plot(t, np.linalg.norm(H["tau_sum"], axis=1) * 1e3)
    ax[1].set_ylabel("net internal torque [mN m]")
    _finish(ax)
    return _save(fig, name)


def plot_pointing_modes(H, name="pointing_modes.pdf", baseline=None):
    t = H["t"]
    fig, ax = plt.subplots(figsize=(8, 4))
    if baseline is not None:
        ax.semilogy(t, np.rad2deg(baseline["err_angle"]), "--", color=BASELINE_COLOR,
                    label="baseline (true state)")
    ax.semilogy(t, np.rad2deg(H["err_angle"]), color=PROPOSED_COLOR, label="proposed")
    ax.axhline(0.1, color="k", lw=0.8, ls=":", label="0.1 deg")
    _shade_fine_mode(ax, t, H["mode"])
    ax.set_ylim(1e-3, 200)
    ax.set_xlim(0, t[-1])
    ax.set_ylabel("true pointing error [deg]")
    ax.legend(loc="upper right", ncol=2)
    _finish([ax])
    return _save(fig, name)


def plot_estimator(H, name="estimator.pdf"):
    t = H["t"]
    err = np.rad2deg(H["att_err_est"])
    bound = 3 * np.rad2deg(np.sqrt(H["P_diag"][:, :3]))
    fig, ax = plt.subplots(3, 1, figsize=(8, 7), sharex=True)
    for i, axis in enumerate(["x", "y", "z"]):
        ax[i].plot(t, err[:, i], color=PROPOSED_COLOR, label="estimate error")
        ax[i].plot(t, bound[:, i], "r--", lw=0.8, label="3-sigma bound")
        ax[i].plot(t, -bound[:, i], "r--", lw=0.8)
        ax[i].set_ylim(-1.5, 1.5)
        ax[i].set_ylabel(f"{axis} error [deg]")
        ax[i].grid(True, alpha=0.3)
    ax[0].legend(loc="upper right")
    ax[-1].set_xlabel("t [s]")
    return _save(fig, name)


def plot_desat(H, name="desat.pdf"):
    t = H["t"] / 3600.0
    fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
    ax[0].plot(t, H["Hw_mag"] * 1e3)
    ax[0].set_ylabel("net wheel momentum [mN m s]")
    ax[1].plot(t, H["w_rw"], label=[f"RW{i+1}" for i in range(4)])
    ax[1].set_ylabel("wheel speed [rad/s]")
    ax[1].legend(loc="lower right")
    for a in ax:
        a.set_xlabel("t [h]")
        a.grid(True, alpha=0.3)
    return _save(fig, name)
