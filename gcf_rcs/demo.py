# SPDX-License-Identifier: MPL-2.0
"""Reproduce both experiments without renderer, engine, or third-party dependencies."""

import argparse
import csv
import json
from math import exp, fsum, radians
from pathlib import Path

from .reference import (
    Gaussian2, ResponseCard, SurfacePatch, allocate_extensive, footprint_average, local_friction,
    runoff_step,
)


TRACK = ResponseCard("packed tread", 0.83, 0.42, 1.8)
PATCHES = (
    SurfacePatch("roadbed", Gaussian2((0.12, 0.22), (0.47, 0.12), radians(20), 3.0),
                 ResponseCard("loose shoulder", 0.68, 0.30, 1.2)),
    SurfacePatch("roadbed", Gaussian2((-0.14, -0.12), (0.30, 0.075), radians(-32), 4.0),
                 ResponseCard("slush pocket", 0.63, 0.23, 2.2)),
    SurfacePatch("bridge-deck", Gaussian2((0.0, 0.0), (0.80, 0.30), 0, 12.0),
                 ResponseCard("independent bridge deck", 1.1, 0.75, 1.0)),
)
FOOT_SIGMA_M = (0.19, 0.065)
FOOT_ANGLE_RAD = radians(34)
CUT_SIGMA = 3.5
REFERENCE_SAMPLES = 97


def wetness(x: tuple[float, float]) -> float:
    """Synthetic wet seam with an oblique centreline."""
    shift = (x[1] - 0.44*x[0]) / 0.085
    return 0.06 + 0.89*exp(-0.5*shift*shift)


def friction(x: tuple[float, float], cutoff: float | None) -> float:
    return local_friction(x, "roadbed", wetness(x), TRACK, PATCHES, cutoff)


def contact_trace():
    for i in range(65):
        x = -0.8 + i*0.025
        point = (x, -0.19)
        p = Gaussian2(point, FOOT_SIGMA_M, FOOT_ANGLE_RAD)
        yield {
            "x_m": x,
            "y_m": point[1],
            "center_mu": friction(point, None),
            "quadrature_13_mu": footprint_average(p, lambda y: friction(y, None), 13),
            "quadrature_13_truncated_mu": footprint_average(p, lambda y: friction(y, CUT_SIGMA), 13),
            "dense_97_mu": footprint_average(p, lambda y: friction(y, None), REFERENCE_SAMPLES),
        }


def runoff_trace():
    area = 0.25
    bed = (0.37, 0.31, 0.27, 0.23, 0.18, 0.14, 0.08)
    water = (0.0,) * len(bed)
    queued = accepted = rainfall = 0.0
    capacity = 0.070
    for tick in range(181):
        dt_s = 0.25
        rain_step = 0.0025 if tick < 60 else 0.0
        rainfall += rain_step
        water = (water[0] + rain_step, *water[1:])
        water, leaving = runoff_step(water, bed, area, 0.45, 0.5)
        queued += leaving
        sent = allocate_extensive(queued, (1.0,), (max(0.0, capacity - accepted),))
        queued = sent.remaining
        accepted += sent.received[0]
        stored = fsum(water)
        mass_error = rainfall - accepted - queued - stored
        yield {
            "t_s": (tick + 1) * dt_s,
            "rainfall_m3": rainfall,
            "road_storage_m3": stored,
            "outlet_pending_m3": queued,
            "receiver_stored_m3": accepted,
            "mass_error_m3": mass_error,
        }


def write_csv(path: Path, rows: list[dict]) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data"))
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)
    contact, runoff = list(contact_trace()), list(runoff_trace())
    write_csv(args.output/"contact.csv", contact)
    write_csv(args.output/"runoff.csv", runoff)

    def mean_error(name: str) -> float:
        return fsum(abs(row[name] - row["dense_97_mu"]) for row in contact) / len(contact)

    summary = {
        "contact_positions": len(contact),
        "reference_footprint_nodes": REFERENCE_SAMPLES**2,
        "center_mae_mu": mean_error("center_mu"),
        "quadrature_13_mae_mu": mean_error("quadrature_13_mu"),
        "quadrature_13_truncated_mae_mu": mean_error("quadrature_13_truncated_mu"),
        "runoff_mass_error_max_m3": max(abs(row["mass_error_m3"]) for row in runoff),
        "runoff_final_m3": runoff[-1],
    }
    payload = json.dumps(summary, indent=2, sort_keys=True) + "\n"
    (args.output/"summary.json").write_text(payload, encoding="utf-8")
    print(payload, end="")


if __name__ == "__main__":
    main()
