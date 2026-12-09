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


def _save(fig, name):
    path = os.path.join(FIG_DIR, name)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)
    return path


def plot_overview(H, name="overview.pdf"):
    t = H["t"]
    fig, ax = plt.subplots(2, 2, figsize=(11, 7))
    ax[0, 0].plot(t, np.rad2deg(H["err_angle"]))
    ax[0, 0].set_title("Pointing error angle"); ax[0, 0].set_ylabel("deg")
    ax[0, 1].plot(t, H["state"][:, 4:])
    ax[0, 1].legend(["wx", "wy", "wz"]); ax[0, 1].set_title("Body rate"); ax[0, 1].set_ylabel("rad/s")
    ax[1, 0].plot(t, H["w_rw"])
    ax[1, 0].legend([f"RW{i+1}" for i in range(4)]); ax[1, 0].set_title("Wheel speed"); ax[1, 0].set_ylabel("rad/s")
    ax[1, 1].plot(t, H["tau_rw"])
    ax[1, 1].legend([f"RW{i+1}" for i in range(4)]); ax[1, 1].set_title("Wheel torque"); ax[1, 1].set_ylabel("N.m")
    for a in ax.ravel():
        a.set_xlabel("t [s]"); a.grid(True, alpha=0.3)
    return _save(fig, name)


def plot_momentum(H, name="momentum.pdf"):
    t = H["t"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].plot(t, H["H_mag"], label="|H total|")
    ax[0].plot(t, H["Hw_mag"], "--", label="|H wheels|")
    ax[0].set_title("Angular momentum magnitude"); ax[0].set_ylabel("N.m.s"); ax[0].legend()
    ax[1].plot(t, np.linalg.norm(H["tau_sum"], axis=1))
    ax[1].set_title("|tau_sum| = |tau_body + RW_AXES^T tau_wheels|"); ax[1].set_ylabel("N.m")
    for a in ax:
        a.set_xlabel("t [s]"); a.grid(True, alpha=0.3)
    return _save(fig, name)


def _shade_modes(ax, t, mode):
    """Shade fine-pointing mode (mode==1) regions."""
    infine = mode == 1
    if not infine.any():
        return
    start = None
    for i in range(len(t)):
        if infine[i] and start is None:
            start = t[i]
        if (not infine[i] or i == len(t) - 1) and start is not None:
            ax.axvspan(start, t[i], color="green", alpha=0.08)
            start = None


def plot_pointing_modes(H, name="pointing_modes.pdf"):
    t = H["t"]
    fig, ax = plt.subplots(figsize=(9, 4))
    ax.plot(t, np.rad2deg(H["err_angle"]), "b")
    _shade_modes(ax, t, H["mode"])
    ax.set_title("Pointing error (green = fine-pointing mode)")
    ax.set_xlabel("t [s]"); ax.set_ylabel("error [deg]"); ax.grid(True, alpha=0.3)
    return _save(fig, name)


def plot_estimator(H, name="estimator.pdf"):
    t = H["t"]
    err = np.rad2deg(H["att_err_est"])          # N x 3 [deg]
    sig = np.rad2deg(np.sqrt(H["P_diag"][:, :3]))  # 3-sigma later
    fig, ax = plt.subplots(3, 1, figsize=(9, 8), sharex=True)
    labels = ["x", "y", "z"]
    for i in range(3):
        ax[i].plot(t, err[:, i], "b", label="est error")
        ax[i].plot(t, 3*sig[:, i], "r--", lw=0.8, label="±3σ")
        ax[i].plot(t, -3*sig[:, i], "r--", lw=0.8)
        ax[i].set_ylabel(f"θ_{labels[i]} [deg]"); ax[i].grid(True, alpha=0.3)
        ax[i].legend(loc="upper right", fontsize=8)
    ax[0].set_title("MEKF attitude-error estimate vs truth, with 3σ bounds")
    ax[-1].set_xlabel("t [s]")
    return _save(fig, name)


def plot_desat(H, name="desat.pdf"):
    t = H["t"]
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].plot(t, H["Hw_mag"])
    ax[0].set_title("Wheel momentum |h_w|"); ax[0].set_ylabel("N.m.s")
    ax[1].plot(t, H["w_rw"])
    ax[1].legend([f"RW{i+1}" for i in range(4)]); ax[1].set_title("Wheel speeds"); ax[1].set_ylabel("rad/s")
    for a in ax:
        a.set_xlabel("t [s]"); a.grid(True, alpha=0.3)
    return _save(fig, name)
