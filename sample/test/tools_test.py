"""Unit tests for the SDAR Python analysis tools (tools/)."""
import collections
import importlib.util
import os
import sys
import tempfile
import types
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


def _make_simple(mass, pos, vel):
    data = np.column_stack([mass, pos, vel])
    return sdar.SimpleParticle(data)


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

    def test_particle_to_binary_full_elements(self):
        def rot(omega_big, inc, omega):
            c, s = np.cos, np.sin
            rz = lambda ang: np.array([[c(ang), -s(ang), 0.0], [s(ang), c(ang), 0.0], [0.0, 0.0, 1.0]])
            rx = lambda ang: np.array([[1.0, 0.0, 0.0], [0.0, c(ang), -s(ang)], [0.0, s(ang), c(ang)]])
            return rz(omega_big) @ rx(inc) @ rz(omega)

        rng = np.random.default_rng(2)
        for e_rng, boost in [((0.0, 0.9), (0.0, 0.0, 0.0)), ((0.0, 0.9), (1.0, 0.0, 0.0)), ((1.1, 3.0), (0.0, 0.0, 0.0))]:
            n = 200
            m1 = np.full(n, 1.0)
            m2 = np.full(n, 0.4)
            M = m1 + m2
            a = np.full(n, 100.0 * AU)
            e = rng.uniform(*e_rng, n)
            O = rng.uniform(-np.pi, np.pi, n)
            inc = np.arccos(rng.uniform(-1.0, 1.0, n))
            w = rng.uniform(-np.pi, np.pi, n)
            if e_rng[0] < 1.0:
                E = rng.uniform(-np.pi, np.pi, n)
                nn = np.sqrt(G * M / np.abs(a) ** 3)
                x = np.column_stack([a * (np.cos(E) - e), a * np.sqrt(1.0 - e * e) * np.sin(E), np.zeros(n)])
                f = nn * a / (1.0 - e * np.cos(E))
                v = np.column_stack([-f * np.sin(E), f * np.sqrt(1.0 - e * e) * np.cos(E), np.zeros(n)])
                l_true = E - e * np.sin(E)
            else:
                a = -a
                E = rng.uniform(-2.0, 2.0, n)
                nn = np.sqrt(G * M / np.abs(a) ** 3)
                A = -a
                x = np.column_stack([A * (e - np.cosh(E)), A * np.sqrt(e * e - 1.0) * np.sinh(E), np.zeros(n)])
                f = nn * A / (e * np.cosh(E) - 1.0)
                v = np.column_stack([-f * np.sinh(E), f * np.sqrt(e * e - 1.0) * np.cosh(E), np.zeros(n)])
                l_true = e * np.sinh(E) - E

            x = np.array([rot(*ang) @ vec for ang, vec in zip(zip(O, inc, w), x)])
            v = np.array([rot(*ang) @ vec for ang, vec in zip(zip(O, inc, w), v)])
            cm = np.array([3.0, 2.0, 1.0])
            V = np.array(boost)
            p1 = _make_simple(m1, cm + x * (m2 / M)[:, None], V + v * (m2 / M)[:, None])
            p2 = _make_simple(m2, cm - x * (m1 / M)[:, None], V - v * (m1 / M)[:, None])
            b = sdar.Binary(p1, p2, G=G, simple_mode=False)

            am_true = np.cross(x, v)
            L_true = (m1 * m2 / M)[:, None] * am_true
            ang_diff = lambda q: np.abs((q + np.pi) % (2.0 * np.pi) - np.pi)

            self.assertTrue(np.allclose(b.am, am_true, rtol=1e-6, atol=1e-12))
            self.assertTrue(np.allclose(b.L, L_true, rtol=1e-6, atol=1e-12))
            self.assertLess(np.max(ang_diff(b.rot_self - w)), 1e-6)
            if e_rng[0] < 1.0:
                self.assertLess(np.max(ang_diff(b.ecca - E)), 1e-6)
            else:
                self.assertTrue(np.allclose(b.ecca, E, rtol=1e-6, atol=1e-6))
            self.assertLess(np.max(np.abs(b.t_peri - l_true / nn) * nn), 1e-6)

        # Orbit in y-z plane: angular momentum along +x (am_y == 0, am_x != 0)
        v_orb = np.sqrt(G * 2.0 / AU) / 2.0
        p1 = _make_simple([1.0], [[0.0, 0.5 * AU, 0.0]], [[0.0, 0.0, v_orb]])
        p2 = _make_simple([1.0], [[0.0, -0.5 * AU, 0.0]], [[0.0, 0.0, -v_orb]])
        b = sdar.Binary(p1, p2, G=G, simple_mode=False)
        self.assertAlmostEqual(b.rot_horizon[0], 0.5 * np.pi, places=10)
        self.assertAlmostEqual(b.ecc[0], 0.0, places=10)

    def test_binary_calc_pot_mass_weights(self):
        pos = np.array([[1.0, 0.0, 0.0], [1.05, 0.0, 0.0]])
        masses = np.array([10.0, 1.0])
        r = np.linalg.norm(pos, axis=1)
        phi_ext = -G * 1000.0 / r
        pot = phi_ext - G * np.array([1.0, 10.0]) / 0.05
        p = _make_hermite(masses, pos, np.zeros((2, 3)), pot=pot)
        b = sdar.Binary(p[0:1], p[1:2], G=G)
        b.calcPot()
        expected = np.sum(masses * phi_ext) / np.sum(masses)
        self.assertAlmostEqual(b.pot[0], expected, places=10)

    def test_binary_generate_bse_input_period(self):
        a = 100.0 * AU
        m1, m2 = 1.0, 0.5
        M = m1 + m2
        v = np.sqrt(G * M / a)
        p1 = _make_simple([m1], [[a / 3.0, 0.0, 0.0]], [[0.0, v / 3.0, 0.0]])
        p2 = _make_simple([m2], [[-2.0 * a / 3.0, 0.0, 0.0]], [[0.0, -2.0 * v / 3.0, 0.0]])
        p1.star = types.SimpleNamespace(type=np.array([1]))
        p2.star = types.SimpleNamespace(type=np.array([1]))
        b = sdar.Binary(p1, p2, G=G)
        with tempfile.TemporaryDirectory() as tmp:
            fpath = os.path.join(tmp, "bse.in")
            b.generateBSEInput(fpath)
            with open(fpath) as fh:
                period = float(fh.read().split()[5])
        expected = 2.0 * np.pi * np.sqrt(a ** 3 / (G * M))
        self.assertAlmostEqual(period, expected, places=10)

    def test_calc_tgw_hyperbolic_returns_nan(self):
        res = sdar.calcTGW(30.0, 30.0, 1e-7, 1.5)
        self.assertTrue(np.isnan(res))


if __name__ == "__main__":
    unittest.main()
