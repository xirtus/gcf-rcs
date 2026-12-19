# SPDX-License-Identifier: MPL-2.0
"""Typed kernels, passive sliding contact and conservative transfers."""

from dataclasses import dataclass
from functools import cached_property
from math import cos, exp, fsum, hypot, isfinite, pi, sin, sqrt
from typing import Callable, Iterable, Sequence

Vec2 = tuple[float, float]


@dataclass(frozen=True)
class Gaussian2:
    center_m: Vec2
    sigma_m: Vec2
    angle_rad: float = 0.0
    amplitude: float = 1.0

    def __post_init__(self) -> None:
        if not all(isfinite(x) for x in (*self.center_m, self.angle_rad, self.amplitude)) or self.amplitude < 0:
            raise ValueError("invalid Gaussian center, angle or amplitude")
        if not all(1e-6 <= x <= 1e6 for x in self.sigma_m) or max(self.sigma_m) / min(self.sigma_m) > 1e3:
            raise ValueError("scales must be positive and the aspect ratio bounded")

    @cached_property
    def rotation(self) -> Vec2:
        return cos(self.angle_rad), sin(self.angle_rad)

    def local_m(self, point_m: Vec2) -> Vec2:
        x, y = (p - m for p, m in zip(point_m, self.center_m))
        c, s = self.rotation
        return c * x + s * y, -s * x + c * y

    def world_m(self, local_m: Vec2) -> Vec2:
        u, v = local_m
        c, s = self.rotation
        return self.center_m[0] + c * u - s * v, self.center_m[1] + s * u + c * v

    def weight(self, point_m: Vec2, cutoff_sigma: float | None = None) -> float:
        u, v = self.local_m(point_m)
        d2 = (u / self.sigma_m[0]) ** 2 + (v / self.sigma_m[1]) ** 2
        if cutoff_sigma is not None:
            if not isfinite(cutoff_sigma) or cutoff_sigma <= 0:
                raise ValueError("cutoff must be finite and positive")
            if d2 > cutoff_sigma ** 2:
                return 0.0
        return self.amplitude * exp(-0.5 * d2)

    @cached_property
    def precision(self) -> tuple[float, float, float]:
        c, s = self.rotation
        a, b = (1.0 / scale**2 for scale in self.sigma_m)
        return c*c*a+s*s*b, c*s*(a-b), s*s*a+c*c*b


@dataclass(frozen=True)
class ProductMoments:
    mass_m2: float
    center_m: Vec2
    covariance_m2: tuple[float, float, float]  # xx, xy, yy


def product_moments(a: Gaussian2, b: Gaussian2) -> ProductMoments:
    """Exact integral and normalized moments of two full Gaussian amplitudes."""
    xx, xy, yy = (p + q for p, q in zip(a.precision, b.precision))
    det = xx * yy - xy * xy
    covariance = yy / det, -xy / det, xx / det
    # Work relative to a to reduce cancellation at large world coordinates.
    dx, dy = (m - n for m, n in zip(b.center_m, a.center_m))
    bx, bxy, by = b.precision
    hx, hy = bx*dx + bxy*dy, bxy*dx + by*dy
    cx, cxy, cy = covariance
    u, v = cx*hx + cxy*hy, cxy*hx + cy*hy
    ax, axy, ay = a.precision
    penalty = ax*u*u + 2*axy*u*v + ay*v*v
    ru, rv = u-dx, v-dy
    penalty += bx*ru*ru + 2*bxy*ru*rv + by*rv*rv
    mass = a.amplitude * b.amplitude * 2*pi / sqrt(det) * exp(-0.5*penalty)
    return ProductMoments(mass, (a.center_m[0] + u, a.center_m[1] + v), covariance)


def intensive(background: float, background_weight: float, contributions: Iterable[tuple[float, float]]) -> float:
    """Combine an intensive scalar with explicit non-negative weights."""
    terms = [(background, background_weight), *contributions]
    if any(not isfinite(value) or not isfinite(w) or w < 0 for value, w in terms):
        raise ValueError("non-finite value or invalid intensive weight")
    total = fsum(w for _, w in terms)
    return fsum(value*w for value, w in terms) / total if total else background


@dataclass(frozen=True)
class ResponseCard:
    name: str
    dry_mu: float
    wet_mu: float
    transition_power: float

    def __post_init__(self) -> None:
        if not self.name or not all(isfinite(x) and x >= 0 for x in (self.dry_mu, self.wet_mu)):
            raise ValueError("invalid response-card label or friction coefficients")
        if not isfinite(self.transition_power) or self.transition_power <= 0:
            raise ValueError("response powers must be finite and positive")

    def friction(self, wetness: float) -> float:
        if not isfinite(wetness):
            raise ValueError("wetness must be finite")
        w = min(1.0, max(0.0, wetness))
        return self.dry_mu + (self.wet_mu - self.dry_mu) * w**self.transition_power


@dataclass(frozen=True)
class SurfacePatch:
    support_id: str
    kernel: Gaussian2
    card: ResponseCard


def local_friction(
    x_m: Vec2,
    support_id: str,
    wetness: float,
    baseline: ResponseCard,
    patches: Sequence[SurfacePatch],
    cutoff_sigma: float | None = 3.5,
) -> float:
    return intensive(baseline.friction(wetness), 1.0, (
        (p.card.friction(wetness), p.kernel.weight(x_m, cutoff_sigma))
        for p in patches if p.support_id == support_id
    ))


def footprint_average(
    kernel: Gaussian2, evaluate: Callable[[Vec2], float], samples_per_axis: int, radius_sigma: float = 5.0
) -> float:
    """Midpoint quadrature on the footprint's principal axes with unit mass."""
    if not 1 <= samples_per_axis <= 1001 or not 0 < radius_sigma <= 20:
        raise ValueError("invalid quadrature size or radius")
    step = 2 * radius_sigma / samples_per_axis
    offsets = [(-radius_sigma + (i + 0.5)*step) for i in range(samples_per_axis)]
    contributions = []
    weights = []
    for x in offsets:
        for y in offsets:
            w = exp(-0.5*(x*x + y*y))
            point = kernel.world_m((x*kernel.sigma_m[0], y*kernel.sigma_m[1]))
            weights.append(w)
            contributions.append(w * evaluate(point))
    return fsum(contributions) / fsum(weights)


def sliding_force(mu: float, normal_load_n: float, slip_mps: Vec2) -> Vec2:
    """Saturated kinetic branch. Static friction is a separate solver constraint."""
    if not all(isfinite(x) and x >= 0 for x in (mu, normal_load_n)) or not all(isfinite(x) for x in slip_mps):
        raise ValueError("invalid contact")
    speed = hypot(*slip_mps)
    if speed <= 1e-12:
        return 0.0, 0.0
    scale = -mu * normal_load_n / speed
    return scale*slip_mps[0], scale*slip_mps[1]


@dataclass(frozen=True)
class Deposit:
    received: tuple[float, ...]
    remaining: float


def allocate_extensive(amount: float, weights: Sequence[float], capacities: Sequence[float]) -> Deposit:
    """One capacity-limited pass over explicitly eligible receivers."""
    if len(weights) != len(capacities) or not all(isfinite(x) and x >= 0 for x in (amount, *weights, *capacities)):
        raise ValueError("invalid extensive budget, shares, or capacities")
    denominator = fsum(weights)
    received = []
    remaining = amount
    for weight, capacity in zip(weights, capacities):
        share = min(remaining, capacity, amount*(weight/denominator)) if denominator else 0.0
        received.append(share)
        remaining -= share
    return Deposit(tuple(received), remaining)


def runoff_step(
    water_m3: Sequence[float],
    bed_m: Sequence[float],
    area_m2: float,
    flow_fraction: float,
    drain_fraction: float,
) -> tuple[tuple[float, ...], float]:
    """Bounded illustrative one-way reach with an explicit terminal outlet."""
    if len(water_m3) != len(bed_m) or not water_m3 or not isfinite(area_m2) or area_m2 <= 0:
        raise ValueError("invalid reach geometry")
    if not 0 <= flow_fraction <= 0.5 or not 0 <= drain_fraction <= 1:
        raise ValueError("invalid fixed-step transfers")
    if not all(isfinite(x) for x in bed_m) or not all(isfinite(x) and x >= 0 for x in water_m3):
        raise ValueError("invalid geometry or stored volume")
    head = [y + w/area_m2 for y, w in zip(bed_m, water_m3)]
    discharge = [flow_fraction * min(water_m3[i], max(0.0, (head[i]-head[i+1])*area_m2*0.5))
                 for i in range(len(head)-1)]
    outlet = water_m3[-1] * drain_fraction
    discharge.append(outlet)
    incoming = [0.0, *discharge[:-1]]
    return tuple(w - outgoing + arriving for w, outgoing, arriving in zip(water_m3, discharge, incoming)), outlet
