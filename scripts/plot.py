# SPDX-License-Identifier: MPL-2.0
"""Render publication-ready figures from generated synthetic measurements."""

import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from gcf_rcs.demo import FOOT_ANGLE_RAD, FOOT_SIGMA_M, friction
from gcf_rcs.reference import Gaussian2

BLUE = "#175e8c"
TEAL = "#176852"
ORANGE = "#9b441e"
INK = "#203343"


def load(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    return {name: np.array([float(row[name]) for row in rows]) for name in rows[0]}


def contact_figure(data, output):
    fig, (scene, trace) = plt.subplots(1, 2, figsize=(10.8, 4.6), gridspec_kw={"width_ratios": [1.0, 1.13]}, layout="constrained")
    x, y = np.linspace(-0.85, 0.85, 180), np.linspace(-0.5, 0.58, 112)
    z = np.array([[friction((a, b), None) for a in x] for b in y])
    picture = scene.pcolormesh(x, y, z, shading="auto", cmap="cividis", vmin=0.25, vmax=0.85)
    fig.colorbar(picture, ax=scene, pad=0.025, fraction=0.055, label="Local friction coefficient μ")
    scene.plot([-0.8, 0.8], [-0.19, -0.19], color="#f7fbff", linewidth=1.4, linestyle="--")
    kernel = Gaussian2((0.05, -0.19), FOOT_SIGMA_M, FOOT_ANGLE_RAD)
    angles = np.linspace(0, 2*np.pi, 129)
    for n in (1, 2):
        points = np.array([kernel.world_m((n*FOOT_SIGMA_M[0]*np.cos(a), n*FOOT_SIGMA_M[1]*np.sin(a))) for a in angles])
        scene.plot(points[:, 0], points[:, 1], color="white", linewidth=1.45, alpha=1.0 if n == 1 else 0.70)
    scene.text(-0.81, 0.49, "Ground support only", color="black", fontsize=9,
               bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.88, "pad": 3})
    scene.set(xlabel="Along traverse x (m)", ylabel="Across road y (m)", title="A. Local field and oriented tire footprint", aspect="equal")
    traverse = data["x_m"]
    trace.plot(traverse, data["center_mu"], color=ORANGE, linewidth=1.5, linestyle="--", label="Centre only")
    trace.plot(traverse, data["dense_97_mu"], color=INK, linewidth=2.6, label="Dense footprint reference")
    trace.plot(traverse, data["quadrature_13_truncated_mu"], linestyle="none", marker="o", markersize=3.5,
               markeredgewidth=0.7, markeredgecolor=TEAL, markerfacecolor="white", markevery=3, label="13 × 13, with kernel cutoff")
    trace.grid(color="#e2e9ed", linewidth=0.8)
    trace.set(xlabel="Footprint centre x (m)", ylabel="Effective friction coefficient μ", title="B. The same contact along the dashed path")
    trace.legend(frameon=False, loc="lower right", fontsize=8.5)
    fig.suptitle("Footprint integration across a wet seam", fontsize=17, weight="bold", x=0.51)
    fig.savefig(output / "contact.png", dpi=190, metadata={"Software": "gcf-rcs plot.py"})
    plt.close(fig)


def runoff_figure(data, output):
    fig, (volumes, closure) = plt.subplots(1, 2, figsize=(10.8, 4.4), gridspec_kw={"width_ratios": [1.55, 1.0]}, layout="constrained")
    t = data["t_s"]
    volumes.stackplot(
        t, data["road_storage_m3"], data["outlet_pending_m3"], data["receiver_stored_m3"],
        colors=[BLUE, "#e7af7b", TEAL], alpha=0.85,
        labels=["Road storage", "Queued at outlet", "Stored by receiver"],
    )
    volumes.plot(t, data["rainfall_m3"], color=INK, linestyle="--", linewidth=1.4, label="Cumulative rainfall")
    volumes.axvline(15, color="#617988", linewidth=0.9)
    volumes.text(15.5, 0.079, "Rain stops", color=INK, fontsize=9)
    volumes.set(xlabel="Time (s)", ylabel="Volume (m³)", title="A. Ownership of each water volume", ylim=(0, 0.164))
    volumes.legend(frameon=False, loc="lower right", fontsize=8.5)
    volumes.grid(axis="y", color="#e2e9ed", linewidth=0.8)
    closure.plot(t, data["mass_error_m3"]*1e15, color=INK, linewidth=1.1)
    closure.axhline(0, color="#617988", linewidth=0.7)
    closure.grid(color="#e2e9ed", linewidth=0.8)
    closure.set(xlabel="Time (s)", ylabel="Ledger error (10⁻¹⁵ m³)", title="B. Floating-point closure")
    closure.text(0.05, 0.92, "rain − road − queued − received",
                 transform=closure.transAxes, fontsize=8.6, va="top", color=INK)
    fig.suptitle("A bounded road outlet into an owned receiver", fontsize=17, weight="bold", x=0.51)
    fig.savefig(output / "runoff.png", dpi=190, metadata={"Software": "gcf-rcs plot.py"})
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("data"))
    parser.add_argument("--output", type=Path, default=Path("figures"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    matplotlib.rcParams.update({"font.family": "DejaVu Sans", "axes.titleweight": "bold", "text.color": INK,
                                "axes.labelcolor": INK, "axes.spines.top": False, "axes.spines.right": False})
    contact_figure(load(args.data/"contact.csv"), args.output)
    runoff_figure(load(args.data/"runoff.csv"), args.output)


if __name__ == "__main__":
    main()
