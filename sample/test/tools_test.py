"""Unit tests for the SDAR Python analysis tools (tools/)."""
import collections
import importlib.util
import os
import sys
import unittest

import numpy as np


def _load_sdar_from_repo():
    repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
    tools_dir = os.path.join(repo_root, "tools")
    spec = importlib.util.spec_from_file_location(
        "sdar",
        os.path.join(tools_dir, "__init__.py"),
        submodule_search_locations=[tools_dir],
    )
    mod = importlib.util.module_from_spec(spec)
    sys.modules["sdar"] = mod
    spec.loader.exec_module(mod)
    return mod


sdar = _load_sdar_from_repo()
G = sdar.G_MSUN_PC_MYR
AU = 1.0 / 206264.806


def _make_hermite(mass, pos, vel, ids=None, pot=None):
    p = sdar.HermiteParticle(np.zeros((len(mass), sdar.HermiteParticle().ncols)))
    p.mass = np.asarray(mass, dtype=float)
    p.pos = np.asarray(pos, dtype=float)
    p.vel = np.asarray(vel, dtype=float)
    if ids is not None:
        p.id = np.asarray(ids, dtype=np.int64)
    if pot is not None:
        p.pot = np.asarray(pot, dtype=float)
    return p


class _StatusParticle(sdar.SimpleParticle):
    def __init__(self, _dat=None, _offset=int(0), _append=False, **kwargs):
        sdar.SimpleParticle.__init__(self, _dat, _offset, _append, **kwargs)
        sdar.DictNpArrayMix.__init__(self, [["status", np.int64]], _dat, _offset + self.ncols, True, **kwargs)


class TestSDARTools(unittest.TestCase):
    def test_find_pair_kdtree_no_shared_members(self):
        rng = np.random.default_rng(1)
        n_triples = 400
        masses, positions, velocities = [], [], []
        a_in = 100.0 * AU
        a_out = 2000.0 * AU
        for _ in range(n_triples):
            center = rng.uniform(-50.0, 50.0, 3)

            def circ(mtot, a):
                n1 = rng.normal(size=3)
                n1 /= np.linalg.norm(n1)
                n2 = np.cross(n1, rng.normal(size=3))
                n2 /= np.linalg.norm(n2)
                return a * n1, np.sqrt(G * mtot / a) * n2

            d, w = circ(1.5, a_in)
            D, W = circ(2.0, a_out)
            ci = center - 0.25 * D
            vi = -0.25 * W
            masses.extend([1.0, 0.5, 0.5])
            positions.extend([ci - d / 3.0, ci + 2.0 * d / 3.0, center + 0.75 * D])
            velocities.extend([vi - w / 3.0, vi + 2.0 * w / 3.0, 0.75 * W])

        p = _make_hermite(masses, positions, velocities, ids=np.arange(1, 3 * n_triples + 1))
        _, single, binary = sdar.findPair(p, G, 0.1, use_kdtree=True)
        counts = collections.Counter(np.concatenate([binary.p1.id, binary.p2.id]).tolist())
        self.assertEqual(sum(k > 1 for k in counts.values()), 0)
        self.assertEqual(binary.size, n_triples)
        self.assertEqual(single.size, n_triples)
        self.assertAlmostEqual(single.mass.sum() + binary.mass.sum(), p.mass.sum(), places=10)

    def test_find_pair_status_passes_G_and_simple_mode(self):
        a = 100.0 * AU
        m1, m2 = 1.0, 0.5
        v = np.sqrt(G * (m1 + m2) / a)
        pos = [[a / 3.0, 0.0, 0.0], [-2.0 * a / 3.0, 0.0, 0.0], [5.0, 5.0, 5.0], [9.0, 9.0, 9.0]]
        vel = [[0.0, v / 3.0, 0.0], [0.0, -2.0 * v / 3.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]]
        p = _StatusParticle(np.zeros((4, _StatusParticle().ncols)))
        p.mass = np.array([m1, m2, 1.0, 1.0])
        p.pos = np.array(pos)
        p.vel = np.array(vel)
        p.status = np.array([-7, -7, 0, 0], dtype=np.int64)

        _, binary_simple = sdar.findPair(p, G, 0.1, use_kdtree=False, simple_binary=True)
        self.assertAlmostEqual(binary_simple.semi[0] / AU, 100.0, places=6)
        self.assertAlmostEqual(binary_simple.ecc[0], 0.0, places=6)

        _, binary_full = sdar.findPair(p, G, 0.1, use_kdtree=False, simple_binary=False)
        self.assertTrue(hasattr(binary_full, "ecca"))
        self.assertAlmostEqual(binary_full.semi[0] / AU, 100.0, places=6)


if __name__ == "__main__":
    unittest.main()
