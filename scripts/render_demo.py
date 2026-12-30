"""Render docs/demo.gif from simulator CSV output.

usage: python scripts/render_demo.py build/simulate docs/demo.gif
"""

import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.animation import FuncAnimation, PillowWriter

BG, GRID, TEXT = "#0f1419", "#2a333d", "#aab6c1"
TRUTH, ESTIMATE, REFERENCE, WIND = "#7db7ff", "#f2a65a", "#6b7a89", "#7fd1ae"


def simulate(binary, *args):
    with tempfile.TemporaryDirectory() as tmp:
        csv = Path(tmp) / "run.csv"
        subprocess.run([binary, *args, "--csv", csv], check=True, stdout=subprocess.DEVNULL)
        return np.genfromtxt(csv, delimiter=",", names=True)


def main(binary, output):
    quad = simulate(binary, "--gust", "12")
    rocket = simulate(binary, "--vehicle", "rocket", "--gust", "12")

    plt.rcParams.update({"font.size": 8, "text.color": TEXT, "axes.labelcolor": TEXT,
                         "xtick.color": TEXT, "ytick.color": TEXT, "axes.edgecolor": GRID,
                         "axes.facecolor": BG, "figure.facecolor": BG})
    fig = plt.figure(figsize=(8.4, 4.4), dpi=100)
    grid = fig.add_gridspec(2, 3, width_ratios=[1.35, 0.75, 1.2], left=0.01, right=0.98,
                            top=0.9, bottom=0.12, wspace=0.32, hspace=0.55)

    ax3 = fig.add_subplot(grid[:, 0], projection="3d")
    ax3.plot(quad["ref_x"], quad["ref_y"], quad["ref_z"], "--", color=REFERENCE, lw=0.8)
    est3, = ax3.plot([], [], [], color=ESTIMATE, lw=0.9)
    path3, = ax3.plot([], [], [], color=TRUTH, lw=1.8)
    body3, = ax3.plot([], [], [], "o", color="white", ms=5)
    ax3.set(xlim=(-3.5, 3.5), ylim=(-3, 3), zlim=(0.8, 3.2), title="Quadcopter, MPC + EKF")
    for axis in (ax3.xaxis, ax3.yaxis, ax3.zaxis):
        axis.set_pane_color((0, 0, 0, 0))
        axis._axinfo["grid"]["color"] = GRID
    ax3.tick_params(labelsize=6)

    axr = fig.add_subplot(grid[:, 1])
    axr.plot(rocket["ref_x"], rocket["ref_z"], "--", color=REFERENCE, lw=0.8)
    axr.axhline(0, color=WIND, lw=2)
    pathr, = axr.plot([], [], color=TRUTH, lw=1.8)
    bodyr, = axr.plot([], [], color="white", lw=4)
    flame, = axr.plot([], [], color=ESTIMATE, lw=3)
    axr.set(xlim=(-40, 110), ylim=(-25, 540), title="Rocket landing", xlabel="x [m]")

    axe = fig.add_subplot(grid[0, 2])
    track, = axe.plot([], [], color=TRUTH, lw=1.2, label="tracking")
    estim, = axe.plot([], [], color=ESTIMATE, lw=1.2, label="EKF")
    axe.axvspan(9, 10, color=GRID, lw=0)
    axe.text(9.5, 1.32, "no fix", ha="center", fontsize=6)
    axe.set(xlim=(0, 16), ylim=(0, 1.5), title="Quadcopter position error [m]")
    axe.legend(frameon=False, fontsize=7, loc="upper right", labelcolor=TEXT)

    axw = fig.add_subplot(grid[1, 2])
    speed = np.sqrt(sum(quad[f"wind_{a}"] ** 2 for a in "xyz"))
    wind, = axw.plot([], [], color=WIND, lw=1.2)
    axw.set(xlim=(0, 16), ylim=(0, speed.max() * 1.1), title="Wind speed [m/s]", xlabel="t [s]")

    def draw(i):
        q = quad[: i + 1]
        r = rocket[: min(i, len(rocket) - 1) + 1]
        path3.set_data_3d(q["x"], q["y"], q["z"])
        est3.set_data_3d(q["est_x"], q["est_y"], q["est_z"])
        body3.set_data_3d(q["x"][-1:], q["y"][-1:], q["z"][-1:])
        pathr.set_data(r["x"], r["z"])
        x, z, pitch = r["x"][-1], r["z"][-1], r["pitch"][-1]
        axis = np.array([np.sin(pitch), np.cos(pitch)])
        bodyr.set_data([x, x + 34 * axis[0]], [z, z + 34 * axis[1]])
        length = 40 * r["thrust"][-1] if i < len(rocket) else 0
        flame.set_data([x, x - length * axis[0]], [z, z - length * axis[1]])
        track.set_data(q["t"], q["tracking_error"])
        estim.set_data(q["t"], q["estimation_error"])
        wind.set_data(q["t"], speed[: i + 1])

    frames = list(range(0, len(quad), 14)) + [len(quad) - 1] * 12
    FuncAnimation(fig, draw, frames=frames).save(output, writer=PillowWriter(fps=14))


if __name__ == "__main__":
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    main(*sys.argv[1:])
