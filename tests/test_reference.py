# SPDX-License-Identifier: MPL-2.0
import math
import unittest

from gcf_rcs import demo
from gcf_rcs.reference import (
    Gaussian2, ResponseCard, SurfacePatch, allocate_extensive, footprint_average, intensive,
    local_friction, product_moments, runoff_step, sliding_force,
)


class GaussianTests(unittest.TestCase):
    def test_product_against_independent_world_grid(self):
        g1 = Gaussian2((-0.11, 0.07), (0.34, 0.18), 0.6, 1.4)
        g2 = Gaussian2((0.14, 0.03), (0.38, 0.12), -0.31, 0.8)
        predicted = product_moments(g1, g2)
        area = 0.015**2
        rows = []
        for i in range(-125, 126):
            for j in range(-125, 126):
                x, y = i*0.015, j*0.015
                rows.append((x, y, g1.weight((x, y))*g2.weight((x, y))*area))
        mass = math.fsum(w for _, _, w in rows)
        self.assertAlmostEqual(predicted.mass_m2, mass, places=9)
        mx = math.fsum(x*w for x, _, w in rows) / mass
        my = math.fsum(y*w for _, y, w in rows) / mass
        self.assertAlmostEqual(predicted.center_m[0], mx, places=9)
        self.assertAlmostEqual(predicted.center_m[1], my, places=9)
        for value, estimate in zip(predicted.covariance_m2, (
            math.fsum((x-mx)**2*w for x, _, w in rows)/mass,
            math.fsum((x-mx)*(y-my)*w for x, y, w in rows)/mass,
            math.fsum((y-my)**2*w for _, y, w in rows)/mass,
        )):
            self.assertAlmostEqual(value, estimate, places=9)

    def test_rotated_footprint_averages_constant_and_affine_fields(self):
        g = Gaussian2((0.21, 0.63), (0.47, 0.10), 1.2)
        self.assertAlmostEqual(footprint_average(g, lambda _: 1.25, 21), 1.25)
        self.assertAlmostEqual(footprint_average(g, lambda p: 2*p[0]-p[1], 21), -0.21)
        self.assertEqual(g.weight(g.world_m((8*g.sigma_m[0], 0)), 3.5), 0.0)
        for bad in ((0, 1), (1, math.inf), (1e-6, 1e6)):
            with self.assertRaises(ValueError):
                Gaussian2((0, 0), bad)


class ResponseTests(unittest.TestCase):
    def test_normalization_and_owner_filter(self):
        self.assertEqual(intensive(12, 0, ()), 12)
        self.assertEqual(intensive(10, 1, ((20, 3),)), 17.5)
        with self.assertRaises(ValueError):
            intensive(10, -1, ())
        road = ResponseCard("road", 0.8, 0.4, 2.0)
        deck = ResponseCard("deck", 1.1, 0.9, 1.0)
        patch = SurfacePatch("deck", Gaussian2((0, 0), (1, 0.3), amplitude=10), deck)
        self.assertEqual(local_friction((0, 0), "road", 0.5, road, [patch]), road.friction(0.5))
        self.assertGreater(local_friction((0, 0), "deck", 0.5, road, [patch]), 0.9)
        self.assertNotEqual(road.friction(0.5), 0.5*(road.friction(0)+road.friction(1)))

    def test_saturated_friction_is_passive(self):
        slip = (4.0, -3.0)
        force = sliding_force(0.63, 2100, slip)
        self.assertAlmostEqual(math.hypot(*force), 0.63*2100)
        self.assertLess(sum(f*v for f, v in zip(force, slip)), 0.0)
        self.assertEqual(sliding_force(0.63, 2100, (0, 0)), (0, 0))


class WaterTests(unittest.TestCase):
    def test_capacity_and_empty_owner_sets(self):
        receipt = allocate_extensive(1.0, (1, 3), (0.10, 0.90))
        self.assertEqual(receipt.received, (0.10, 0.75))
        self.assertAlmostEqual(sum(receipt.received)+receipt.remaining, 1.0)
        self.assertEqual(allocate_extensive(1.0, (), ()).remaining, 1.0)
        self.assertEqual(allocate_extensive(1.0, (1,), (0.0,)).remaining, 1.0)
        with self.assertRaises(ValueError):
            allocate_extensive(1.0, (1,), (-0.1,))

    def test_reach_ledger_and_no_uphill_transfer(self):
        w, exported = runoff_step((0.01, 0), (0, 0.5), 1, 0.45, 0.0)
        self.assertEqual((w, exported), ((0.01, 0), 0))
        trace = list(demo.runoff_trace())
        self.assertGreater(trace[-1]["outlet_pending_m3"], 0)
        self.assertAlmostEqual(trace[-1]["receiver_stored_m3"], 0.070)
        self.assertLess(max(abs(row["mass_error_m3"]) for row in trace), 1e-12)

    def test_contact_fixture_ablation_is_reproducible(self):
        trace = list(demo.contact_trace())
        error = lambda variant: math.fsum(abs(row[variant] - row["dense_97_mu"]) for row in trace)/len(trace)
        self.assertLess(error("quadrature_13_mu"), error("center_mu"))
        self.assertLess(error("quadrature_13_truncated_mu"), 0.002)
