#!/usr/bin/env python3
"""Group-switch test bench of the standalone Hermite driver (reference: docs/h4-group-switch-criterion_notes.md,
section 5).  Units G = 1.  One tool, five subcommands (the former group_switch_ic.py,
group_switch_cluster_ic.py, group_switch_bench.sh and group_switch_analyze.py, merged 2026-12-22).
The membership criterion is unified since 2026-12-23 (no --group-switch option any more):
the legacy arm (the m0 and 'legacy' reps) must run a pre-unification binary built from
the git history (e.g. 4371574) -- pass it as --legacy-binary or HERMITE_BTLOGH_LEGACY.

  gen <suite> <outdir>            write <outdir>/<case>/{input.dat,case.json} for every case of the suite
                                  (ts2 | ts3 | ts3r | ts4 | ts5 | ts6 | all; the isolated tests)
  cluster --out <prefix> [flags]  Plummer cluster with primordial binaries and hierarchies (TS7)
  jobs <outdir> [flags]           print one shell command per run (case x representation x N_s), skip-if-done
  run <suite> [workdir] [flags]   generate the initial conditions and the job list and launch them detached
                                  (ts7 = the cluster suite; resumable, launchers may share the workdir)
  summarize <workdir> [flags]     summaries of a finished bench (grids, knobs, regression, cluster)

Input format of sample/Hermite/hermite.cxx: N, N lines "mass x y z vx vy vz radius", then the group line
"n_group offsets[n_group+1] members" listing the binaries that are tight for r_group (R0); the outer
members are singles, so the criterion has to assemble the hierarchies itself.

Convention of the isolated tests: r_group = 1.25 x outer apocenter, so the distance
rule keeps the whole system as one group (representation "legacy", the pre-unification
binary); a boundary above every tidal strength keeps gated candidates apart ("split")
and the criterion decides ("auto"), all at the same r_group (matched control).

Slowdown in the isolated tests: --slowdown-ref 1e-60 switches the perturbation-based slowdown off, but
the ROOT of an unperturbed multi-member group still gets the factor timescale_max/P_out
(SlowDown::calcSlowDownFactor, pert_out == 0 branch), and with the driver default timescale_max = time-end
that is t_end/P_out: the whole group is dilated and a merged run lives about one outer orbit instead of
ten.  Every case therefore passes --slowdown-timescale-max P_out/2 (root factor 1; an inner slowdown, where
switched on, is capped only at P_out/(2 P_in)).  The AR driver keeps the root factor at 1 by itself
(apo >= r_break_crit branch of applyStableCheckAndSlowDown).

Hermite cap of the isolated tests: by default dt_max is the paper convention P_min/3 (a merged group lands
every third inner orbit; the AR integrator is re-started 10^2-10^4 times more often per outer orbit than in
a cluster run or PeTar).  GS_BLOCK_POUT=<n> selects the long-block convention instead: dt_max = the largest
power of two not exceeding n P_out and the run spans ten such blocks (n = 8: landings every 4-8 outer
orbits, 80 outer orbits).  With it the tolerance should be the driver default (-e 1e-10), not the -e 1e-4
of the paper-cap runs.  Measurements of 2026-12-18: the two conventions disagree (lessons-learned
2026-12-18) -- calibrate in the regime of the target.

Kepler -> Cartesian follows COMM::Binary::orbitToParticle (src/Common/binary_tree.h): the relative
orbit is taken at the eccentric anomaly E, rotated about the x axis by the inclination, and split by
the mass ratios p1 = -(m2/M) r, p2 = +(m1/M) r.

The hermite data table read by summarize has a fixed leading block (time, energies, N_SD) followed by
group, slowdown, profile and particle columns whose number can vary between rows; the fixed block is
always read, the profile columns only from rows as long as the title line.  eps = max |dE/Etot_ref| over
the output rows.  The wall-clock columns (prof_*[s]) are dropped on read.
"""
import argparse
import glob
import hashlib
import json
import math
import os
import random
import re
import struct
import subprocess
import sys
import time

import numpy as np

# ----------------------------------------------------------------------------------------------
# shared constants of the tidal-strength boundary (the defaults of the driver options)
# ----------------------------------------------------------------------------------------------
RC_SB = 3.0e-7      # tidal boundary of single-binary candidates at N_s = 32 (paper; --group-switch-tide-sb)
RC_BB = 1.0e-6      # tidal boundary of binary-binary and higher-order candidates at N_s = 32 (conditional-resolve calibration; --group-switch-tide-bb)
RC_SLOPE = 0.0      # R_c = R_c(32) * (32/N_s)^RC_SLOPE (--group-switch-tide-slope; default 0: the boundary does not depend on N_s); no eccentricity factor, no K_enc


def rc_sb(ns, e_o=0.0):
    """single-binary boundary at N_s (the eccentricity of the outer orbit does not enter)"""
    return RC_SB * (32.0 / float(ns)) ** RC_SLOPE


def rc_bb(ns, e_o=0.0):
    """binary-binary (and higher-order) boundary at N_s"""
    return RC_BB * (32.0 / float(ns)) ** RC_SLOPE


# ----------------------------------------------------------------------------------------------
# isolated-test initial conditions (suites) and run commands  (former group_switch_ic.py)
# ----------------------------------------------------------------------------------------------
TWO_PI = 2.0 * math.pi
R_APO_BASE = 1.9e-3      # base inner binary: a = 1e-3, e = 0.9
GRID_R = [9.0e-10, 2.7e-9, 9.0e-9, 2.7e-8, 9.0e-8, 2.7e-7, 9.0e-7, 2.7e-6,
          9.0e-6, 2.7e-5, 9.0e-5, 2.7e-4, 9.0e-4, 2.7e-3, 9.0e-3, 2.7e-2]


def period(a, m):
    return TWO_PI * math.sqrt(a ** 3 / m)


def dt_max_power(p_min):
    """largest power of two not exceeding p_min/3 (paper convention) -> its power index"""
    return int(math.ceil(math.log2(3.0 / p_min)))


def block_pout():
    """GS_BLOCK_POUT: Hermite cap in units of the outer period for the long-block convention (0: paper cap P_min/3).

    The paper cap lands a merged group every third inner orbit; a cluster run (and PeTar) lands it every Hermite
    dt_max, i.e. every few outer orbits.  With the variable set the run spans ten such blocks."""
    return float(os.environ.get("GS_BLOCK_POUT", "0") or 0.0)


def out_power(t_end, n_out=200):
    """output interval 0.5^o giving about n_out outputs over t_end"""
    return int(round(math.log2(float(n_out) / t_end)))


def expected(kind, r_min, ns_list, e_o=0.0):
    """auto decision of the tidal gate: 'merge' iff R_min > R_c (every candidate with a bound component and a bound
    outer orbit, hierarchical or penetrating)"""
    out = {}
    for ns in ns_list:
        rc = rc_sb(ns) if kind == "SB" else rc_bb(ns)
        out[str(ns)] = "merge" if r_min > rc else "split"
    return out


class Sys(object):
    """a few-body system assembled from Kepler orbits"""

    def __init__(self):
        self.m = []
        self.x = []
        self.v = []

    def add_body(self, mass, pos, vel):
        self.m.append(float(mass))
        self.x.append([float(p) for p in pos])
        self.v.append([float(p) for p in vel])
        return len(self.m) - 1

    def mass(self, idx):
        return sum(self.m[i] for i in idx)

    @staticmethod
    def _rot(vec, inc):
        c, s = math.cos(inc), math.sin(inc)
        return [vec[0], vec[1] * c - vec[2] * s, vec[1] * s + vec[2] * c]

    def add_orbit(self, left, right, a, e, ecca, inc=0.0):
        """put the two member groups on a Kepler orbit (prograde, rotated about x by inc)"""
        ml, mr = self.mass(left), self.mass(right)
        cu, su = math.cos(ecca), math.sin(ecca)
        eccfac = math.sqrt(1.0 - e * e)
        r = [a * (cu - e), a * eccfac * su, 0.0]
        afac = math.sqrt((ml + mr) / a)
        fac = afac / (1.0 - e * cu)
        vv = [-fac * su, fac * eccfac * cu, 0.0]
        r = self._rot(r, inc)
        vv = self._rot(vv, inc)
        mt = ml + mr
        for i in left:
            for k in range(3):
                self.x[i][k] -= mr / mt * r[k]
                self.v[i][k] -= mr / mt * vv[k]
        for i in right:
            for k in range(3):
                self.x[i][k] += ml / mt * r[k]
                self.v[i][k] += ml / mt * vv[k]

    def add_binary(self, m1, m2, a, e, ecca=math.pi, inc=0.0):
        i1 = self.add_body(m1, [0.0] * 3, [0.0] * 3)
        i2 = self.add_body(m2, [0.0] * 3, [0.0] * 3)
        self.add_orbit([i1], [i2], a, e, ecca, inc)
        return i1, i2

    def r_crit(self, r_group):
        """largest mass-scaled group radius among the particles (Particle::setRGroupAndNeighbor)"""
        m_ave = sum(self.m) / len(self.m)
        return r_group * max(1.0, max(m / m_ave for m in self.m)) ** (1.0 / 3.0)

    def write(self, path, groups):
        n = len(self.m)
        with open(path, "w") as f:
            f.write("%d\n" % n)
            for i in range(n):
                f.write("%.20e %.20e %.20e %.20e %.20e %.20e %.20e 0.0\n" % (self.m[i], self.x[i][0], self.x[i][1], self.x[i][2],
                                                                           self.v[i][0], self.v[i][1], self.v[i][2]))
            if groups:
                offsets = [0]
                members = []
                for g in groups:
                    members += list(g)
                    offsets.append(len(members))
                f.write("%d %s %s\n" % (len(groups), " ".join(str(o) for o in offsets), " ".join(str(m) for m in members)))
            else:
                f.write("0\n")


def case_dir(outdir, case):
    d = os.path.join(outdir, case)
    if not os.path.isdir(d):
        os.makedirs(d)
    return d


def finish(outdir, case, suite, kind, r_min, sys_, groups, r_group, t_end, p_min, reps=("legacy", "split", "auto"),
           ns_list=(32, 64, 128), extra=(), r_nb=100.0, note="", e_o=0.0, **more):
    d = case_dir(outdir, case)
    sys_.write(os.path.join(d, "input.dat"), groups)
    block = block_pout()
    dt_power = dt_max_power(p_min)
    if block > 0.0:
        p_out = float(more.get("p_out", t_end / 10.0))
        t_end = t_end * block
        dt_power = int(math.floor(math.log2(block * p_out)))
    info = dict(case=case, suite=suite, kind=kind, R=r_min, reps=list(reps), ns=list(ns_list), e_o=e_o,
                r_group=r_group, r_neighbor_over_group=r_nb, t_end=t_end, dt_max_power=dt_power,
                out_power=out_power(t_end), extra=list(extra), note=note, block_pout=block)
    if kind in ("SB", "BB"):
        info["expect"] = expected(kind, r_min, ns_list, e_o)
    info.update(more)
    with open(os.path.join(d, "case.json"), "w") as f:
        json.dump(info, f, indent=1)
    return info


def q_from_r(r, r_apo=R_APO_BASE, m_other=1.0, m_comp=1.0):
    """outer pericenter giving the tidal strength r: r = (m_other/m_comp)(r_apo/q)^3"""
    return r_apo * (m_other / (m_comp * r)) ** (1.0 / 3.0)


def sb_system(q, e_o=0.0, m3=1.0, m1=0.9, m2=0.1, a_in=1.0e-3, e_in=0.9, ecca=math.pi, ecca_in=math.pi):
    """hierarchical triple: inner binary (m1, m2; a_in, e_in) and a third body m3 with pericenter q"""
    s = Sys()
    a, b = s.add_binary(m1, m2, a_in, e_in, ecca_in)
    c = s.add_body(m3, [0.0] * 3, [0.0] * 3)
    s.add_orbit([a, b], [c], q / (1.0 - e_o), e_o, ecca)
    return s, [[a, b]], c


def bb_system(q, e_o=0.0, m1=0.9, m2=0.1, a_in=1.0e-3, e_in=0.9, ecca=math.pi, inc2=0.0, ecca1=math.pi, ecca2=math.pi):
    """binary-binary quadruple: two binaries (m1, m2; a_in, e_in) with pericenter q between their centres"""
    s = Sys()
    a, b = s.add_binary(m1, m2, a_in, e_in, ecca1)
    c, d = s.add_binary(m1, m2, a_in, e_in, ecca2, inc=inc2)
    s.add_orbit([a, b], [c, d], q / (1.0 - e_o), e_o, ecca)
    return s, [[a, b], [c, d]]


# ----------------------------------------------------------------------------------------------
# suites
# ----------------------------------------------------------------------------------------------
def suite_ts2(outdir):
    """single-binary tidal grid (paper section 4.4, first column)"""
    for i, r in enumerate(GRID_R):
        q = q_from_r(r)
        s, g, _ = sb_system(q)
        apo_o = q
        finish(outdir, "ts2_%02d_R%.1e" % (i, r), "ts2", "SB", (R_APO_BASE / q) ** 3, s, g, 1.25 * apo_o,
               10.0 * period(apo_o, 2.0), period(1.0e-3, 1.0), q=q, p_out=period(apo_o, 2.0))


def suite_ts3(outdir):
    """binary-binary tidal grid (paper section 4.4)"""
    for i, r in enumerate(GRID_R):
        q = q_from_r(r)
        s, g = bb_system(q)
        apo_o = q
        finish(outdir, "ts3_%02d_R%.1e" % (i, r), "ts3", "BB", (R_APO_BASE / q) ** 3, s, g, 1.25 * apo_o,
               10.0 * period(apo_o, 2.0), period(1.0e-3, 1.0), q=q, p_out=period(apo_o, 2.0))


def suite_ts3r(outdir):
    """binary-binary tidal grid at N_s = 64, three replicates per cell: the single-realization grid (ts3) was
    non-monotropic there (merged and split errors within a factor of a few from 9e-5 to 2.7e-4); random inner
    eccentric anomalies and a random inclination of the second binary tell noise from a shifted crossing"""
    p_in = period(1.0e-3, 1.0)
    for rep in (1, 2, 3):
        rng = random.Random(1000 + rep)
        for i, r in enumerate((9.0e-6, 2.7e-5, 9.0e-5, 2.7e-4, 9.0e-4)):
            q = q_from_r(r)
            s, g = bb_system(q, ecca1=rng.uniform(0.0, TWO_PI), ecca2=rng.uniform(0.0, TWO_PI),
                             inc2=math.acos(1.0 - 2.0 * rng.random()))
            finish(outdir, "ts3r_%d_R%.1e" % (rep, r), "ts3r", "BB", (R_APO_BASE / q) ** 3, s, g, 1.25 * q,
                   10.0 * period(q, 2.0), p_in, reps=("legacy", "split", "auto"), ns_list=(64,), q=q,
                   p_out=period(q, 2.0), note="binary-binary grid, replicate %d at N_s = 64" % rep)


def suite_ts4(outdir):
    """secondary knobs (paper section 4.4, columns 2-3; sections 4.2.1, 4.2.2, slowdown test)"""
    r_fix = 9.0e-6
    p_in = period(1.0e-3, 1.0)
    # (a) perturber mass at fixed R
    for m3 in (0.1, 10.0, 100.0):
        q = q_from_r(r_fix, m_other=m3)
        s, g, _ = sb_system(q, m3=m3)
        finish(outdir, "ts4a_m3_%g" % m3, "ts4", "SB", r_fix, s, g, 1.25 * q, 10.0 * period(q, 1.0 + m3), p_in, q=q,
               p_out=period(q, 1.0 + m3), note="perturber mass m3 = %g at R = %.1e" % (m3, r_fix))
    # (b) inner mass ratio at fixed R
    for m1, m2 in ((0.8, 0.2), (0.5, 0.5)):
        q = q_from_r(r_fix)
        s, g, _ = sb_system(q, m1=m1, m2=m2)
        finish(outdir, "ts4b_ratio_%g_%g" % (m1, m2), "ts4", "SB", r_fix, s, g, 1.25 * q, 10.0 * period(q, 2.0), p_in, q=q,
               p_out=period(q, 2.0), note="inner mass ratio %g:%g at R = %.1e" % (m1, m2, r_fix))
    # (c) outer eccentricity at fixed pericenter
    q0 = q_from_r(r_fix)
    for e_o in (0.3, 0.6, 0.9):
        s, g, _ = sb_system(q0, e_o=e_o)
        apo = q0 / (1.0 - e_o)
        finish(outdir, "ts4c_eo_%g" % e_o, "ts4", "SB", r_fix, s, g, 1.25 * apo, 10.0 * period(apo, 2.0), p_in, q=q0,
               p_out=period(apo, 2.0), e_o=e_o, note="outer eccentricity e_o = %g at fixed pericenter" % e_o)
    # (j) outer eccentricity grid: (c) showed the merged representation behind at N_s = 32 for e_o >= 0.3 at
    #     R = 9e-6 (30x the single-binary boundary), and in front again from 2.7e-5; e_o in 0.2 ... 0.9 and six R
    #     values bracket the crossing for each e_o (R in the case name)
    for e_o in (0.2, 0.3, 0.5, 0.6, 0.9):
        for r in (2.7e-6, 9.0e-6, 2.7e-5, 9.0e-5, 2.7e-4, 9.0e-4):
            q = q_from_r(r)
            s, g, _ = sb_system(q, e_o=e_o)
            apo = q / (1.0 - e_o)
            finish(outdir, "ts4j_eo_%g_R%.0e" % (e_o, r), "ts4", "SB", r, s, g, 1.25 * apo, 10.0 * period(apo, 2.0), p_in,
                   q=q, p_out=period(apo, 2.0), ns_list=(32, 64), e_o=e_o, note="outer eccentricity grid e_o = %g" % e_o)
    # (k) the same grid at N_s = 128 for two eccentricities (the eccentricity factor at the third resolution)
    for e_o in (0.2, 0.5):
        for r in (2.7e-6, 9.0e-6, 2.7e-5, 9.0e-5, 2.7e-4, 9.0e-4):
            q = q_from_r(r)
            s, g, _ = sb_system(q, e_o=e_o)
            apo = q / (1.0 - e_o)
            finish(outdir, "ts4k_eo128_%g_R%.0e" % (e_o, r), "ts4", "SB", r, s, g, 1.25 * apo, 10.0 * period(apo, 2.0), p_in,
                   q=q, p_out=period(apo, 2.0), ns_list=(128,), e_o=e_o, note="outer eccentricity grid at N_s = 128, e_o = %g" % e_o)
    # (l) binary-binary with an eccentric outer orbit at fixed pericenter (N_s = 32): the B–B chatter case ts6c
    #     (R = 6.2e-4, e_o = 0.9) is 10x worse split than with the legacy pericenter chatter, the opposite sign of
    #     the single-binary eccentricity dependence; first result: e_o = 0.2 unchanged, e_o >= 0.5 crossing beyond
    #     9e-3 -> two more cells there, e_o = 0.3 / 0.4 for the rise, and (m) N_s = 64 / 128 at e_o = 0.5
    def bb_eo_case(name, e_o, r, ns_list):
        q = q_from_r(r)
        s, g = bb_system(q, e_o=e_o)
        apo = q / (1.0 - e_o)
        finish(outdir, name, "ts4", "BB", r, s, g, 1.25 * apo, 10.0 * period(apo, 2.0), p_in, q=q,
               p_out=period(apo, 2.0), ns_list=ns_list, e_o=e_o, note="binary-binary with an eccentric outer orbit, e_o = %g" % e_o)
    for e_o in (0.2, 0.5, 0.9):
        for r in (2.7e-5, 9.0e-5, 2.7e-4, 9.0e-4, 2.7e-3, 9.0e-3):
            bb_eo_case("ts4l_bbeo_%g_R%.0e" % (e_o, r), e_o, r, (32,))
    for e_o in (0.3, 0.4):
        for r in (9.0e-4, 2.7e-3, 9.0e-3, 2.7e-2, 9.0e-2):
            bb_eo_case("ts4l_bbeo_%g_R%.0e" % (e_o, r), e_o, r, (32,))
    for e_o in (0.5, 0.9):
        for r in (2.7e-2, 9.0e-2):
            bb_eo_case("ts4l_bbeo_%g_R%.0e" % (e_o, r), e_o, r, (32,))
    for r in (9.0e-5, 9.0e-4, 2.7e-3, 9.0e-3, 2.7e-2, 9.0e-2):
        bb_eo_case("ts4m_bbeo_0.5_R%.0e" % r, 0.5, r, (64, 128))
    #     the crossing at e_o = 0.5 lies between 9e-5 and 2.7e-3 at N_s = 64 and below 9e-5 at N_s = 128: the cells between
    for r in (2.7e-6, 9.0e-6, 2.7e-5, 2.7e-4):
        bb_eo_case("ts4n_bbeo_0.5_R%.0e" % r, 0.5, r, (64, 128))
    # (d) inner eccentricity at fixed R
    for e_in in (0.0, 0.99):
        r_apo = 1.0e-3 * (1.0 + e_in)
        q = q_from_r(r_fix, r_apo=r_apo)
        s, g, _ = sb_system(q, e_in=e_in)
        finish(outdir, "ts4d_ei_%g" % e_in, "ts4", "SB", r_fix, s, g, 1.25 * q, 10.0 * period(q, 2.0), p_in, q=q,
               p_out=period(q, 2.0), note="inner eccentricity e_in = %g" % e_in)
    # (e) strongly coupled binary-binary (paper section 4.2.1): a_o = 9e-3, e_o = 0.3
    s, g = bb_system(6.3e-3, e_o=0.3)
    apo = 9.0e-3 * 1.3
    finish(outdir, "ts4e_coupled_bb", "ts4", "BB", (R_APO_BASE / 6.3e-3) ** 3, s, g, 1.25 * apo, 10.0 * period(9.0e-3, 2.0), p_in,
           p_out=period(9.0e-3, 2.0), e_o=0.3, note="strongly coupled binary-binary, r_peri = 3.3 r_apo,in, e_o = 0.3")
    # (f) Kozai-Lidov quadruple (paper section 4.2.2): light (0.01, 0.09; 1e-3, 0.9), heavy (3, 7; 0.01, 0.9),
    #     outer (masses 0.1, 10; a = 0.5, e = 0.5), both inner binaries at 90 degrees
    s = Sys()
    a, b = s.add_binary(0.01, 0.09, 1.0e-3, 0.9, inc=0.5 * math.pi)
    c, d = s.add_binary(3.0, 7.0, 0.01, 0.9, inc=0.5 * math.pi)
    s.add_orbit([a, b], [c, d], 0.5, 0.5, math.pi)
    p_o, pi1, pi2 = period(0.5, 10.1), period(1.0e-3, 0.1), period(0.01, 10.0)
    tkl1 = 8.0 / (15.0 * math.pi) * p_o ** 2 / pi1 * (0.1 + 10.0) / 10.0 * (1 - 0.25) ** 1.5
    tkl2 = 8.0 / (15.0 * math.pi) * p_o ** 2 / pi2 * (10.0 + 10.0) / 10.0 * (1 - 0.25) ** 1.5
    t_kl = min(tkl1, tkl2)
    # R_min of the gate: the tide on each component's innermost binary in the paper's normalisation; the heavy
    # binary (a = 0.01) has R_2 = R_1/10 (M_other/M_k = 0.01 against r_apo^3 x 1000), so R_min = R_2
    r1 = (10.0 / 0.1) * (R_APO_BASE / 0.25) ** 3
    r2 = (0.1 / 10.0) * (1.9e-2 / 0.25) ** 3
    finish(outdir, "ts4f_kl_quad", "ts4", "BB", min(r1, r2), s, [[a, b], [c, d]], 1.25 * 0.75, 2.0 * t_kl, pi1, ns_list=(128,),
           p_out=p_o, e_o=0.5, note="Kozai-Lidov quadruple, 2 t_KL = %.3f, R_1 = %.2e, R_min = %.2e" % (2.0 * t_kl, r1, min(r1, r2)),
           t_kl=t_kl, R_light=r1)
    # (g) slowdown test system (paper section 4.4): inner semi-major axes /10, outer a = 0.5, e = 0.1.  Only the
    #     slowdown-on representations are run: the slowdown-off reference at one t_KL needs ~1e9+ AR steps per run
    #     in the Hermite driver (the slowdown-off KL evolution is covered by case f), and in the AR driver the
    #     paper's comparison is slowdown-on as well (BTLogH-SD6 against H4-SD6).  N_s = 128 is left out: one run
    #     needs about 3 h at N_s = 32 and four times that per doubling in the Hermite driver.
    s = Sys()
    a, b = s.add_binary(0.01, 0.09, 1.0e-4, 0.9, inc=0.5 * math.pi)
    c, d = s.add_binary(3.0, 7.0, 1.0e-3, 0.9, inc=0.5 * math.pi)
    s.add_orbit([a, b], [c, d], 0.5, 0.1, math.pi)
    p_o, pi1, pi2 = period(0.5, 10.1), period(1.0e-4, 0.1), period(1.0e-3, 10.0)
    tkl1 = 8.0 / (15.0 * math.pi) * p_o ** 2 / pi1 * 10.1 / 10.0 * (1 - 0.01) ** 1.5
    tkl2 = 8.0 / (15.0 * math.pi) * p_o ** 2 / pi2 * 20.0 / 10.0 * (1 - 0.01) ** 1.5
    t_kl = min(tkl1, tkl2)
    r1 = (10.0 / 0.1) * (1.9e-4 / 0.45) ** 3
    r2 = (0.1 / 10.0) * (1.9e-3 / 0.45) ** 3
    finish(outdir, "ts4g_slowdown", "ts4", "BB", min(r1, r2), s, [[a, b], [c, d]], 1.25 * 0.55, t_kl, pi1, ns_list=(32, 64),
           p_out=p_o, e_o=0.1, extra=("--slowdown-ref 1e-6",),
           note="slowdown test system, one t_KL = %.3f, R_1 = %.2e, R_min = %.2e" % (t_kl, r1, min(r1, r2)), t_kl=t_kl, R_light=r1)
    # (h) the two tidal grids with slowdown on (the paper scanned kappa = 1): SD6 and the PeTar production reference
    for tag, sref in (("sd6", "1e-6"), ("sd4", "1e-4")):
        for i, r in enumerate(GRID_R):
            q = q_from_r(r)
            s, g, _ = sb_system(q)
            finish(outdir, "ts4h_%s_sb_%02d" % (tag, i), "ts4", "SB", r, s, g, 1.25 * q, 10.0 * period(q, 2.0), p_in,
                   p_out=period(q, 2.0), ns_list=(32, 128), extra=("--slowdown-ref " + sref,), note="single-binary grid with slowdown on (%s)" % sref)
            s, g = bb_system(q)
            finish(outdir, "ts4h_%s_bb_%02d" % (tag, i), "ts4", "BB", r, s, g, 1.25 * q, 10.0 * period(q, 2.0), p_in,
                   p_out=period(q, 2.0), ns_list=(32, 128), extra=("--slowdown-ref " + sref,), note="binary-binary grid with slowdown on (%s)" % sref)
    # (i) the two tidal grids without a Hermite step cap (x = infinity: only the time-step criterion limits)
    for i, r in enumerate(GRID_R):
        q = q_from_r(r)
        s, g, _ = sb_system(q)
        finish(outdir, "ts4i_capfree_sb_%02d" % i, "ts4", "SB", r, s, g, 1.25 * q, 10.0 * period(q, 2.0), p_in,
               p_out=period(q, 2.0), ns_list=(32, 128), extra=("--dt-max-power 0",), note="single-binary grid, Hermite cap removed")
        s, g = bb_system(q)
        finish(outdir, "ts4i_capfree_bb_%02d" % i, "ts4", "BB", r, s, g, 1.25 * q, 10.0 * period(q, 2.0), p_in,
               p_out=period(q, 2.0), ns_list=(32, 128), extra=("--dt-max-power 0",), note="binary-binary grid, Hermite cap removed")


def suite_ts5(outdir):
    """regime boundary (penetration threshold) and regression systems (paper section 4.5)"""
    p_in = period(1.0e-3, 1.0)
    # (a) pericenter / inner apocenter from 1 to 6: penetrating (f <= 1) and hierarchical candidates are both gated
    for f in (1.0, 1.5, 2.0, 2.5, 3.5, 4.0, 5.0, 6.0):
        q = f * R_APO_BASE
        s, g, _ = sb_system(q, e_o=0.9, ecca=0.0)       # eccentric outer orbit started at its pericenter
        apo = q / 0.1
        finish(outdir, "ts5a_kenc_%g" % f, "ts5", "SB", (1.0 / f) ** 3, s, g, 1.25 * apo, 10.0 * period(apo, 2.0), p_in,
               p_out=period(apo, 2.0), reps=("legacy", "split", "auto"), q=q, f_peri=f, e_o=0.9,
               note="r_peri,o = %g r_apo,in: %s" % (f, "penetration" if f <= 1.0 else "hierarchical"))
    # (b) unstable triple (paper section 4.5.1): exchange of the binary members; r_group = 2 a_in
    s, g, _ = sb_system(5.0e-4, e_o=0.95)
    t_end = 5.0 * period(0.01, 2.0)
    finish(outdir, "ts5b_unstable_tri", "ts5", None, None, s, g, 2.0e-3, t_end, p_in, reps=("legacy", "mode1"),
           p_out=period(0.01, 2.0), note="unstable triple: binary exchange, t_end = 5 P_out")
    # (c) unstable quintuple (paper section 4.5.2): binary 1 (0.1, 0.9; 1e-3, 0.9), binary 2 (1, 1; 4e-3, 0.5, 90 deg),
    #     intermediate (a = 0.06, e = 0.6), outer (a = 0.15, e = 0.85); r_group = 5e-3, N_s = 128, slowdown off
    s = Sys()
    a, b = s.add_binary(0.1, 0.9, 1.0e-3, 0.9)
    c, d = s.add_binary(1.0, 1.0, 4.0e-3, 0.5, inc=0.5 * math.pi)
    s.add_orbit([a, b], [c, d], 0.06, 0.6, math.pi)
    e = s.add_body(1.0, [0.0] * 3, [0.0] * 3)
    s.add_orbit([a, b, c, d], [e], 0.15, 0.85, math.pi)
    t_end = 5.0 * period(0.15, 4.0)
    finish(outdir, "ts5c_unstable_quin", "ts5", None, None, s, [[a, b]], 5.0e-3, t_end, p_in, reps=("legacy", "mode1"),
           ns_list=(128,), p_out=period(0.15, 4.0), extra=("--slowdown-ref 1e-20", "-o 14"), note="unstable quintuple, t_end = 5 P_out")


def suite_ts6(outdir):
    """chatter systems: pericenter inside r_crit, apocenter outside (two transitions per outer orbit).
    The tidal strength per pericenter passage is weak (R <= 9e-6), so the outer orbit stays periodic."""
    r_crit_over_q = 1.31
    # (a) single-binary chatter: q = 9.13e-2 (R = 9e-6), e_o = 0.9, r_crit = 1.31 q.  The eccentric-orbit boundary is
    #     1.5e-5 at N_s = 32 (gate vetoes: no formation) and 4.8e-6 from N_s = 64 on (legacy chatter stays)
    q = q_from_r(9.0e-6)
    s, g, _ = sb_system(q, e_o=0.9)
    r_crit = r_crit_over_q * q
    r_group = r_crit / s.r_crit(1.0)
    apo = q / 0.1
    finish(outdir, "ts6a_sb_above", "ts6", "SB", (R_APO_BASE / q) ** 3, s, g, r_group, 10.0 * period(apo, 2.0),
           period(1.0e-3, 1.0), p_out=period(apo, 2.0), reps=("legacy", "mode1"), q=q, r_crit=r_crit, e_o=0.9,
           note="single-binary chatter, R = 9e-6: above the eccentric-orbit boundary at N_s >= 64 (4.8e-6), below it at 32 (1.5e-5)",
           premise=dict(legacy_min_form=10, mode1_form={"32": 0, "64": 10, "128": 10}))
    # (b) chatter removed by the gate: single-binary with a_in = 1e-5 and q = 4e-3 (R = 1.1e-7 < 3e-7) and a
    #     binary-binary with a_in = 9e-5 and q = 2e-3 (R = 6.2e-4: below 1.6e-3 at N_s = 32, above 5e-6 at 128)
    s, g, _ = sb_system(4.0e-3, e_o=0.9, a_in=1.0e-5)
    r_crit = r_crit_over_q * 4.0e-3
    r_group = r_crit / s.r_crit(1.0)
    finish(outdir, "ts6b_sb_below", "ts6", "SB", (1.9e-5 / 4.0e-3) ** 3, s, g, r_group, 10.0 * period(4.0e-2, 2.0),
           period(1.0e-5, 1.0), p_out=period(4.0e-2, 2.0), reps=("legacy", "mode1", "split"), q=4.0e-3, r_crit=r_crit, e_o=0.9,
           note="single-binary chatter, R = 1.1e-7 below every single-binary boundary", premise=dict(legacy_min_form=10, mode1_form=0))
    q = 2.0e-3
    a_in = 9.0e-5
    s, g = bb_system(q, e_o=0.9, a_in=a_in)
    r_crit = r_crit_over_q * q
    r_group = r_crit / s.r_crit(1.0)
    apo = q / 0.1
    finish(outdir, "ts6c_bb_below", "ts6", "BB", ((1.0 + 0.9) * a_in / q) ** 3, s, g, r_group, 10.0 * period(apo, 2.0),
           period(a_in, 1.0), p_out=period(apo, 2.0), reps=("legacy", "mode1", "split"), ns_list=(32, 128), q=q, r_crit=r_crit, e_o=0.9,
           note="binary-binary chatter: R = 6.2e-4 below 1.6e-3 at N_s = 32, above 5e-6 at 128",
           premise=dict(legacy_min_form=10, mode1_form={"32": 0, "128": None}))


SUITES = {"ts2": suite_ts2, "ts3": suite_ts3, "ts3r": suite_ts3r, "ts4": suite_ts4, "ts5": suite_ts5, "ts6": suite_ts6}


# ----------------------------------------------------------------------------------------------
# run commands
# ----------------------------------------------------------------------------------------------
# forced representations (matched controls, seed 1): the boundary is shared by the gate and the
# root rule with opposite comparisons (gate merges above it, root rule below it), so a boundary
# above every tidal strength vetoes every GATED merge but lets the root rule accept every
# out-of-scope pair, and vice versa -- the controls force the gate branch only, they are no
# longer complete merge-everything / split-everything representations (unified 2026-12-23)
FORCE_SPLIT = "--group-switch-tide-sb 1e30 --group-switch-tide-bb 1e30"
REP_FLAGS = {
    "split": "--g-func 1 " + FORCE_SPLIT,
    "auto": "--g-func 1",
    "legacy": "--g-func 1",     # the legacy slowdown rule: pre-unification binary (see --legacy-binary)
    "mode1": "--g-func 1",
    "merge_eas": "--g-func 1 --ecc-auto-step 8",
}
# options appended after the case extras (they override the extras where the names repeat)
REP_EXTRA = {}   # per-representation overrides appended after the case extras
# cases with an e-auto-step variant of the MERGED representation (auto decides "split" there, so the option only
# acts in a forced merge)
EAS_CASES = ("ts4f_kl_quad", "ts4g_slowdown")


def jobs(outdir, binary, extra_global=(), legacy_binary=None):
    """return (name, command) pairs, one per run; the caller prints them or consumes them (run)
    A later option overrides an earlier one of the same name (getopt processes in order), so the case extras
    (slowdown reference, cap, output interval) replace the defaults of the base command.
    The 'legacy' representation runs the pre-unification binary (legacy_binary; default: the same binary,
    which is wrong for it -- see the module docstring)."""
    if legacy_binary is None: legacy_binary = binary
    rows = []
    for case in sorted(os.listdir(outdir)):
        info_path = os.path.join(outdir, case, "case.json")
        if not os.path.isfile(info_path):
            continue
        with open(info_path) as f:
            info = json.load(f)
        reps = list(info["reps"])
        if info["suite"] == "ts6":
            reps += ["pal_" + r for r in reps]
        if case in EAS_CASES:
            reps.append("merge_eas")
        for rep in reps:
            for ns in info["ns"]:
                name = "%s__%s__s%d" % (case, rep, ns)
                extra = list(info["extra"])
                if rep.startswith("pal_"):
                    # palindrome: negate all velocities in memory on the output boundary nearest to t_end/2; output times
                    # are multiples of dt_max, so every particle (and group c.m.) is synchronized there
                    extra += ["--reverse-at %.17g" % (0.5 * info["t_end"])]
                base = rep[4:] if rep.startswith("pal_") else rep
                flags = REP_FLAGS[base]
                cmd = [legacy_binary if base == "legacy" else binary, "-t %.17g" % info["t_end"], "--r-group %.17g" % info["r_group"],
                       "--r-neighbor-over-group %g" % info["r_neighbor_over_group"],
                       "--dt-max-power %d" % info["dt_max_power"], "-o %d" % info["out_power"],
                       "--ds-scale %.10g" % (32.0 / ns), "--slowdown-ref 1e-60", "-e 1e-4", "-G 1", "--print-width 28"]
                if "p_out" in info:   # root slowdown factor 1 for unperturbed multi-member groups (see module docstring)
                    cmd.append("--slowdown-timescale-max %.17g" % (0.5 * info["p_out"]))
                cmd += extra + list(extra_global) + list(REP_EXTRA.get(base, [])) + [flags]
                rows.append((name, " ".join(cmd)))
    return rows


# ----------------------------------------------------------------------------------------------
# cluster initial conditions (TS7)  (former group_switch_cluster_ic.py)
# ----------------------------------------------------------------------------------------------
def random_rotation(rng):
    """rotation matrix of an orbit plane with isotropic orientation: Rz(phi) Rx(inc)"""
    inc = math.acos(1.0 - 2.0 * rng.random_sample())
    phi = 2.0 * math.pi * rng.random_sample()
    ci, si, cp, sp = math.cos(inc), math.sin(inc), math.cos(phi), math.sin(phi)
    return np.array([[cp, -sp * ci, sp * si], [sp, cp * ci, -cp * si], [0.0, si, ci]])


def kepler_state(a, e, mtot, rot, mean_anomaly):
    """relative position and velocity at a mean anomaly (orbit in the xy plane, then rotated)"""
    ecca = mean_anomaly
    for _ in range(60):
        f = ecca - e * math.sin(ecca) - mean_anomaly
        ecca -= f / (1.0 - e * math.cos(ecca))
    cu, su = math.cos(ecca), math.sin(ecca)
    eccfac = math.sqrt(1.0 - e * e)
    r = np.array([a * (cu - e), a * eccfac * su, 0.0])
    afac = math.sqrt(mtot / a)
    fac = afac / (1.0 - e * cu)
    v = np.array([-fac * su, fac * eccfac * cu, 0.0])
    return rot.dot(r), rot.dot(v)


def plummer(rng, n, mass):
    """positions and velocities of a Plummer sphere (scale radius 1), total mass 1"""
    u = rng.random_sample(n)
    r = (u ** (-2.0 / 3.0) - 1.0) ** -0.5
    pos = rng.normal(size=(n, 3))
    pos /= np.sqrt((pos ** 2).sum(axis=1))[:, None]
    pos *= r[:, None]
    v_esc = np.sqrt(2.0 / np.sqrt(r ** 2 + 1.0))      # specific potential -1/sqrt(r^2+1)
    x = np.empty(n)
    left = np.ones(n, dtype=bool)
    while left.any():
        cand = rng.random_sample(left.sum())
        accept = rng.random_sample(left.sum()) < cand ** 2 * (1.0 - cand ** 2) ** 3.5 / 0.0921
        idx = np.where(left)[0]
        x[idx[accept]] = cand[accept]
        left[idx[accept]] = False
    vel = rng.normal(size=(n, 3))
    vel /= np.sqrt((vel ** 2).sum(axis=1))[:, None]
    vel *= (x * v_esc)[:, None]
    return pos, vel


def energies(pos, vel, mass):
    n = len(mass)
    ke = 0.5 * (mass * (vel ** 2).sum(axis=1)).sum()
    dx = pos[:, None, :] - pos[None, :, :]
    d = np.sqrt((dx ** 2).sum(axis=2))
    iu = np.triu_indices(n, 1)
    pe = -((mass[:, None] * mass[None, :])[iu] / d[iu]).sum()
    return float(ke), float(pe)


CLUSTER_DOC = """Plummer cluster with primordial binaries and hierarchies for the group-switch benchmark (plan TS7).

Usage: group_switch_cluster_ic.py --out <prefix> [--n 500] [--seed 1] [--f-bin 0.1] [--f-hier 0.4]
                                  [--r-group 1e-3] [--mass-range 0.2 10 --imf-slope -2.3] [--hier-ain 2e-6 1e-4]
                                  [--q-outer-frac 0.3 0.5] [--f-outer-sb 20 45] [--f-outer-bb 3.5 14]
                                  [--e-out-sb-min 0.2] [--sb-every 3] [--e-out-max 0.5]

Writes <prefix>.dat, the input of sample/Hermite/hermite.cxx (N, particle lines, group line with every
binary tighter than r_group as a two-member group), and <prefix>.json, a census of the hierarchies.

Units: G = 1, M = 1, E = -1/4 (crossing time ~2.8).
- Plummer sphere in exact virial equilibrium (positions from the mass profile, speeds by rejection from
  the Plummer distribution function f ~ (-E)^(7/2), then 2K = -W and the energy scaling).
- Primordial binaries for a fraction f_bin of the stars: thermal eccentricities truncated at 0.9,
  semi-major axes log-uniform over a_h/10 ... 3 a_h with a_h = 2<m>/(3 sigma_1D^2) the hard/soft boundary,
  isotropic orientation, random phase.
- Hierarchies around a fraction f_hier of the binaries: every --sb-every-th is single-binary (a star joins
  the binary), the others binary-binary.  They are CANDIDATES of the group criterion by construction: the
  outer pericenter is q_o = (0.3 ... 0.5) r_group (log-uniform), so the pair reaches d <= r_crit at every
  pericenter passage while the apocenter stays inside r_crit for e_o <= 0.5 (no distance-rule churn), and
  the ratio f = q_o / r_apo,in of the widest bound component is drawn log-uniform around the tidal boundary
  of the type (R = (m3/M12) f^-3 for single-binary, f^-3 for binary-binary with equal masses): --f-outer-sb
  gives R = 6.3e-5 ... 5.5e-6 (a window chosen around the former eccentric-orbit boundary 1.5e-5 of the
  table version; the outer eccentricity of single-binary systems starts at --e-out-sb-min); with the paper
  boundary 3e-7 the whole window lies above it, so these candidates all merge, --f-outer-bb gives R = 3.5e-2 ... 1e-3 around the binary-binary boundary 1.6e-3 (the two
  inner binaries share the eccentricity and are 0.7 ... 1 times as wide as each other; R is the tide on the
  tightest one).  The
  inner semi-major axes follow from f (a_in = q_o / (f (1 + e_in)), clamped to --hier-ain): single-binary
  systems with weak tides carry tight inner binaries (a ~ 1e-5), which set the cost of a cluster run.
  The first design (a_in log-uniform 3e-5 ... 1e-4, f = 2.5 ... 60) left only candidates with R >= 2.7e-4,
  all far above the single-binary boundary (2026-12-17).
"""


# ----------------------------------------------------------------------------------------------
# summaries  (former group_switch_analyze.py)
# ----------------------------------------------------------------------------------------------
FIXED = ['Time', 'Time_offset', 'dE', 'Etot_ref', 'Ekin', 'Epot', 'Epert', 'dE_cum', 'dE_intr', 'dE_mod',
         'dE_SD', 'Etot_SD_ref', 'Ekin_SD', 'Epot_SD', 'Epert_SD', 'dE_SD_cum', 'dE_SD_intr', 'dE_SD_mod', 'N_SD']
PROFILE = ['H4_step_single', 'H4_step_group', 'H4_force_single', 'H4_force_group', 'AR_step', 'AR_step_tsyn',
           'break_group', 'new_group', 'merge_group', 'prof_tot[s]', 'prof_H4_single[s]', 'prof_H4_group[s]',
           'prof_adjust[s]', 'prof_init[s]', 'prof_modify[s]', 'prof_select[s]', 'prof_AR[s]']


PAPER = {  # anchors of the paper (section 4.4) for the reproduction check; a bracket is the pair of grid
    "ts2": dict(top=2.7e-2, bottom=9.0e-10, split_top=5.8e-5, merge_top_s32=6.0e-9, split_bottom=1.4e-10,   # cells between which
                bracket={32: (2.7e-7, 9.0e-7), 64: (2.7e-7, 9.0e-7), 128: (2.7e-7, 9.0e-7)}),         # the crossing lies
    "ts3": dict(top=2.7e-2, bottom=9.0e-10, split_top=6.1e-4, merge_floor_s128=(2.0e-9, 3.0e-9), merge_floor_from=2.7e-3,
                split_bottom=1.1e-11,
                bracket={32: (9.0e-4, 2.7e-3), 64: (9.0e-6, 2.7e-5), 128: (2.7e-6, 9.0e-6)}),
}
RE_GS = re.compile(r"^GS: (\S+) time: (\S+) n_member: (\S+) (\S+) type: (\S+) d: (\S+) R_min: (\S+) Rc: (\S+) Ns: (\S+) gate: (\S+)")
RE_GSA = re.compile(r"^GSA: time: (\S+) E0: (\S+) dE_pre: (\S+) dE_post: (\S+) n_group_ge3: (\S+) n_break_tot: (\S+) n_new_tot: (\S+)")
RE_FORM = re.compile(r"^Group formation: time: (\S+) event: (\S+) i_group: (\S+) N_member: (\d+)")
RE_BREAK = re.compile(r"^Group break: time: (\S+) event: (\S+) i_group: (\S+) N_member: (\d+)")
RE_REVERSE = re.compile(r"^REVERSE at t= (\S+)")
LAST_MAGIC = 0x48434B50
LAST_REC = struct.Struct('<d3d3ddqddqdd3d3dddd')   # H4Particle records: 184 B; used here: mass, pos, vel, id (index 8)
CLUSTER_REPS = ("m0", "m1", "force_merge", "force_split")


# ----------------------------------------------------------------------------------------------
# readers
# ----------------------------------------------------------------------------------------------
def parse_table(path):
    """title tokens, fixed block of every data row, full-length rows without the wall-clock columns, last full row"""
    hdr, fixed, full, last = None, [], [], None
    if not os.path.isfile(path):
        return hdr, np.zeros((0, len(FIXED))), full, last
    with open(path) as f:
        for line in f:
            t = line.split()
            if not t:
                continue
            if t[0] == 'Time':
                if hdr is None:
                    hdr = t
                continue
            if hdr is None or len(t) < len(FIXED):
                continue
            try:
                vals = [float(x) for x in t]
            except ValueError:
                continue
            fixed.append(vals[:len(FIXED)])
            if len(t) == len(hdr):
                full.append([v for i, v in enumerate(t) if not hdr[i].endswith('[s]')])
                last = t
    return hdr, (np.array(fixed) if fixed else np.zeros((0, len(FIXED)))), full, last


def read_run(path):
    r = dict(rows=np.zeros((0, len(FIXED))), full=[], prof={}, gs=[], gsa=[], ev=[], t_reverse=None, n_large=0, n_warn=0,
             abort=False, exit=None, error="")
    ep = os.path.join(path, 'exit')
    if os.path.isfile(ep):
        with open(ep) as f:
            try:
                r['exit'] = int(f.read().split()[0])
            except (ValueError, IndexError):
                pass
    hdr, rows, full, last = parse_table(os.path.join(path, 'out.log'))
    r['rows'], r['full'] = rows, full
    if hdr is not None and last is not None:
        r['prof'] = dict(zip(hdr, last))
    err = os.path.join(path, 'out.err')
    if os.path.isfile(err):
        with open(err, errors='replace') as f:
            for line in f:
                if line.startswith('GS:'):
                    m = RE_GS.match(line)
                    if m:
                        r['gs'].append(dict(tag=m.group(1), time=float(m.group(2)), n_a=int(m.group(3)), n_b=int(m.group(4)),
                                            type=m.group(5), d=float(m.group(6)), r_min=float(m.group(7)), rc=float(m.group(8)),
                                            ns=float(m.group(9)), gate=int(m.group(10))))
                    continue
                if line.startswith('GSA:'):
                    m = RE_GSA.match(line)
                    if m:
                        r['gsa'].append(dict(time=float(m.group(1)), e0=float(m.group(2)), pre=float(m.group(3)),
                                             post=float(m.group(4)), n_ge3=int(m.group(5)), n_break=int(m.group(6)),
                                             n_new=int(m.group(7))))
                    continue
                if line.startswith('Group formation:'):
                    m = RE_FORM.match(line)
                    if m:
                        r['ev'].append(dict(tag='form', time=float(m.group(1)), n=int(m.group(4))))
                    continue
                if line.startswith('Group break:'):
                    m = RE_BREAK.match(line)
                    if m:
                        r['ev'].append(dict(tag='break', time=float(m.group(1)), n=int(m.group(4))))
                    continue
                if line.startswith('REVERSE at'):
                    m = RE_REVERSE.match(line)
                    if m:
                        r['t_reverse'] = float(m.group(1))
                    continue
                if line.startswith('Error!') and not r['error']:
                    r['error'] = line.strip()[:200]
                    continue
                if line.startswith('Large_energy_error_total'):
                    try:
                        r['n_large'] = max(r['n_large'], int(line.split()[1]))
                    except (ValueError, IndexError):
                        pass
                    continue
                if 'Large_energy_error' in line:
                    r['n_large'] += 1
                elif 'Warning' in line:
                    r['n_warn'] += 1
                elif 'Assertion' in line:
                    r['abort'] = True
    return r


def read_input(path):
    with open(path) as f:
        L = [l.split() for l in f if l.strip()]
    n = int(L[0][0])
    m = np.array([float(l[0]) for l in L[1:1 + n]])
    x = np.array([[float(v) for v in l[1:4]] for l in L[1:1 + n]])
    v = np.array([[float(q) for q in l[4:7]] for l in L[1:1 + n]])
    return m, x, v


def read_last(path):
    """final checkpoint of the driver: magic, n_p, n_p records of 184 B, then the group bookkeeping"""
    with open(path, 'rb') as f:
        data = f.read()
    magic, n = struct.unpack_from('<II', data, 0)
    if magic != LAST_MAGIC or n == 0 or len(data) < 8 + n * LAST_REC.size:
        raise ValueError('unexpected checkpoint layout')
    x, v, ids = np.zeros((n, 3)), np.zeros((n, 3)), np.zeros(n, dtype=np.int64)
    for i in range(n):
        rec = LAST_REC.unpack_from(data, 8 + i * LAST_REC.size)
        x[i], v[i], ids[i] = rec[1:4], rec[4:7], rec[8]
    return ids, x, v


def palindrome_error(rundir):
    """mirror error of a --reverse-at run: final state against the initial state with negated velocities.
    The driver starts in the centre-of-mass frame; the comparison is made in that frame (id = index + 1)."""
    ids, x, v = read_last(os.path.join(rundir, 'input.dat.last'))
    m, x0, v0 = read_input(os.path.join(rundir, 'input.dat'))
    if len(ids) != len(m) or not np.array_equal(np.sort(ids), np.arange(1, len(m) + 1)):
        return float('nan'), float('nan')
    order = np.argsort(ids)                      # checkpoint order -> input order
    x, v = x[order], v[order]
    x0 = x0 - (m[:, None] * x0).sum(0) / m.sum()
    v0 = v0 - (m[:, None] * v0).sum(0) / m.sum()
    dx = np.sqrt(((x - x0) ** 2).sum(1))
    dv = np.sqrt(((v + v0) ** 2).sum(1))
    return float(dx.max()), float(dv.max())


# ----------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------
def fmt(x, nd=2):
    if x is None:
        return "-"
    x = float(x)
    if math.isnan(x):
        return "nan"
    if math.isinf(x):
        return "inf"
    if x == 0.0:
        return "0"
    e = int(math.floor(math.log10(abs(x))))
    m = x / 10.0 ** e
    return ("%.*fe%d" % (nd - 1, m, e)) if nd > 1 else ("%de%d" % (int(round(m)), e))


def read_par(rundir):
    """options the driver stored next to its input (input.dat.par: 'F|D|S <key> <value>', floats in hex)"""
    par = {}
    p = os.path.join(rundir, 'input.dat.par')
    if not os.path.isfile(p):
        return par
    with open(p) as f:
        for line in f:
            t = line.split()
            if len(t) != 3:
                continue
            try:
                par[t[1]] = float.fromhex(t[2]) if t[0] == 'F' else (int(t[2]) if t[0] == 'D' else t[2])
            except ValueError:
                par[t[1]] = t[2]
    return par


def load_runs(wd, prefix=None):
    runs = {}
    for d in sorted(glob.glob(os.path.join(wd, 'runs', '*'))):
        if not os.path.isdir(d):
            continue
        name = os.path.basename(d)
        parts = name.split('__')
        if len(parts) != 3:
            continue
        case, rep, tail = parts
        if prefix and not case.startswith(prefix):
            continue
        ns = int(tail[1:]) if tail.startswith('s') and tail[1:].isdigit() else 32
        info = dict(case=case, rep=rep, ns=ns, tail=tail, name=name, dir=d, json=None, par=read_par(d))
        cj = os.path.join(wd, 'ic', case, 'case.json')
        if os.path.isfile(cj):
            with open(cj) as f:
                info['json'] = json.load(f)
        info['r'] = read_run(d)
        info['t_end'] = float(info['par'].get('t', (info['json'] or {}).get('t_end', float('nan'))))
        runs[name] = info
    # output integrity: records in time order at one output cadence (two processes writing one out.log give
    # repeated or decreasing times and garbled lines; the final record may sit elsewhere on the Hermite block grid),
    # and a finished run reaches t_end
    for k in runs.values():
        t = t_of(k['r'])
        d = np.diff(t)
        k['intact'] = bool(t.size >= 2 and np.all(d > 0) and (d.size < 2 or np.all(np.abs(d[:-1] - d[0]) <= 1e-9 * d[0])))
        finished = k['r']['exit'] == 0 and os.path.isfile(os.path.join(k['dir'], 'done'))
        k['short'] = bool(finished and not complete(k['r'], k['t_end']))
    return runs


def key(case, rep, ns=32, tail=None):
    return "%s__%s__%s" % (case, rep, tail if tail else "s%d" % ns)


def get(runs, case, rep, ns=32, tail=None):
    return runs.get(key(case, rep, ns, tail))


def t_of(r):
    return r['rows'][:, 0] + r['rows'][:, 1] if r['rows'].shape[0] else np.zeros(0)


def eps_max(r):
    t = t_of(r)
    if t.size < 2 or not (t > 0).any():
        return float('nan')
    sel = t > 0
    return float(np.max(np.abs(r['rows'][sel, 2]) / np.abs(r['rows'][sel, 3])))


def eps_final(r):
    return float(abs(r['rows'][-1, 2]) / abs(r['rows'][-1, 3])) if r['rows'].shape[0] else float('nan')


def last_value(r, name):
    return float(r['rows'][-1, FIXED.index(name)]) if r['rows'].shape[0] else float('nan')


def complete(r, t_end):
    """the last output row reaches t_end up to one output interval (outputs sit on the Hermite block grid, so the
    final row of a finished run can precede t_end by up to one interval)"""
    t = t_of(r)
    if t.size < 2 or not (t > 0).any():
        return False
    dt_out = t[-1] - t[-2]
    return bool(t[-1] >= t_end - 1.01 * dt_out - 1.0e-9 * abs(t_end))


def decision(r):
    """auto decision on the first hierarchical candidate: 'merge' (form), 'split' (form-reject), 'break', None"""
    for g in r['gs']:
        if g['tag'] == 'form':
            return 'merge', g
        if g['tag'] == 'form-reject':
            return 'split', g
        if g['tag'] == 'break':
            return 'break', g
    return None, None


def compare_tables(a, b):
    """bitwise comparison of two data tables without the wall-clock columns"""
    fa, fb = a['full'], b['full']
    if len(fa) != len(fb):
        return "row counts %d vs %d" % (len(fa), len(fb))
    for i, (ra, rb) in enumerate(zip(fa, fb)):
        if len(ra) != len(rb) or ra != rb:
            j = next((k for k in range(min(len(ra), len(rb))) if ra[k] != rb[k]), min(len(ra), len(rb)))
            return "differ from row %d (t = %s), column %d" % (i, ra[0], j)
    return "identical (%d rows)" % len(fa)


def stats(a):
    a = np.asarray(a, dtype=float)
    if a.size == 0:
        return dict(n=0, med=float('nan'), p90=float('nan'), mx=float('nan'))
    return dict(n=int(a.size), med=float(np.median(a)), p90=float(np.percentile(a, 90)), mx=float(a.max()))


def prof(r, name):
    try:
        return float(r['prof'][name])
    except (KeyError, ValueError):
        return float('nan')


def ratio(x, y):
    """y / x, nan when undefined (x == 0 or either not a number)"""
    try:
        return y / x if x else float('nan')
    except (TypeError, ValueError, ZeroDivisionError):
        return float('nan')


# ----------------------------------------------------------------------------------------------
# suite summaries
# ----------------------------------------------------------------------------------------------
def grid_summary(runs, cases, ns_list, title, out, kind, paper=None):
    """tidal grid: merge / split / auto errors per cell and resolution, decision, crossing and paper anchors"""
    out.append("\n### %s\n" % title)

    def R_of(c):
        for k in runs.values():
            if k['case'] == c and k['json']:
                return k['json'].get('R', float('nan'))
        return float('nan')

    cases = sorted(cases, key=lambda c: (math.isnan(R_of(c)), R_of(c)))
    cells_all = {}
    for ns in ns_list:
        out.append("N_s = %d  (eps = max |dE/E0|; acc: eps_auto <= 2 min(eps_merge, eps_split); dec / exp: auto decision / table; "
                   "wall: prof_tot of split / merge — the split representation pays O(N) force per outer-orbit step in a cluster)\n" % ns)
        out.append("| R | merge | split | auto | split/merge | wall s/m | R_min (GS) | R_c | dec | exp | acc |")
        out.append("|---|---|---|---|---|---|---|---|---|---|---|")
        cells = []
        for c in cases:
            km, ks, ka = get(runs, c, 'merge', ns), get(runs, c, 'split', ns), get(runs, c, 'auto', ns)
            if km is None:
                continue
            info = km['json'] or {}
            R = info.get('R', float('nan'))
            em = eps_max(km['r'])
            es = eps_max(ks['r']) if ks else float('nan')
            ea = eps_max(ka['r']) if ka else float('nan')
            dec, g = decision(ka['r']) if ka else (None, None)
            if ka and dec is None:
                # no trace lines (runs of the builds without the diagnostics): the auto run reproduces bitwise the
                # representation it decided on
                if compare_tables(ka['r'], km['r']).startswith("identical"): dec = 'merge'
                elif ks and compare_tables(ka['r'], ks['r']).startswith("identical"): dec = 'split'
            exp = (info.get('expect') or {}).get(str(ns), '-')
            acc = (not math.isnan(ea)) and (not math.isnan(es)) and (ea <= 2.0 * min(em, es))
            cells.append(dict(R=R, em=em, es=es, ea=ea, dec=dec, exp=exp, acc=acc, e_o=info.get('e_o', 0.0)))
            wm, ws = prof(km['r'], 'prof_tot[s]'), (prof(ks['r'], 'prof_tot[s]') if ks else float('nan'))
            out.append("| %.1e | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                R, fmt(em), fmt(es), fmt(ea), fmt(es / em) if (em and not math.isnan(es)) else "-",
                fmt(ratio(wm, ws), 2) if not math.isnan(ratio(wm, ws)) else "-",
                fmt(g['r_min'], 3) if g else "-", fmt(g['rc'], 3) if g else "-", dec or "-", exp, "yes" if acc else "NO"))
        cells_all[ns] = cells
        # a cell counts for a representation only when it is clearly better (factor 2); equal errors within
        # 1.5x (both representations limited by the same slowdown approximation, or noise near the crossing) do not move the crossing
        split_better = [c['R'] for c in cells if c['es'] < c['em'] / 2.0]
        merge_better = [c['R'] for c in cells if c['em'] < c['es'] / 2.0]
        n_equal = sum(1 for c in cells if min(c['em'], c['es']) * 2.0 > max(c['em'], c['es']))
        lo = max(split_better) if split_better else 0.0
        hi = min(merge_better) if merge_better else float('inf')
        e_o = cells[0]['e_o'] if cells else 0.0   # the eccentricity of the grid's outer orbit (one value per grid)
        rc = rc_sb(ns, e_o) if kind == "SB" else rc_bb(ns, e_o)
        nonmono = sum(1 for c in cells if (c['R'] <= lo and c['em'] < c['es'] / 2.0) or (c['R'] >= hi and c['es'] < c['em'] / 2.0))
        bad_dec = [c for c in cells if c['dec'] in ('merge', 'split') and c['dec'] != c['exp']]   # '-': no hierarchical decision traced (nothing to decide)
        bad_acc = [c for c in cells if not c['acc']]
        out.append("\ncrossing at N_s = %d: split better up to R = %s, merge better from R = %s; table R_c = %s -> %s; "
                   "cells on the wrong side of the crossing: %d; equal within 2x: %d; decision failures: %d%s; accuracy failures: %d%s\n" % (
                       ns, fmt(lo) if split_better else "(no cell)", fmt(hi) if merge_better else "(no cell)", fmt(rc),
                       "**inside**" if lo <= rc <= hi else "**OUTSIDE**", nonmono, n_equal, len(bad_dec),
                       "" if not bad_dec else " (" + ", ".join("%.1e" % c['R'] for c in bad_dec) + ")", len(bad_acc),
                       "" if not bad_acc else " (" + ", ".join("%.1e" % c['R'] for c in bad_acc) + ")"))
        if paper and ns in paper['bracket']:
            pb = paper['bracket'][ns]
            inside = pb[0] * (1.0 - 1e-6) <= lo and hi <= pb[1] * (1.0 + 1e-6)
            out.append("paper crossing at N_s = %d lies between %s and %s: %s\n" % (
                ns, fmt(pb[0]), fmt(pb[1]), "**consistent**" if inside else "shifted (measured %s .. %s)" % (fmt(lo), fmt(hi))))
    if paper and cells_all:
        def cell(ns, R):
            return next((c for c in cells_all.get(ns, []) if abs(c['R'] / R - 1.0) < 1e-6), None)
        top, bot = paper['top'], paper['bottom']
        c = cell(32, top)
        out.append("paper anchors: top cell (R = %.1e) eps_split = %s (paper %.0e, ratio %s); eps_merge(N_s = 32) = %s (paper <= %s); " % (
            top, fmt(c['es']) if c else "-", paper['split_top'], fmt(c['es'] / paper['split_top']) if c else "-",
            fmt(c['em']) if c else "-", fmt(paper.get('merge_top_s32', float('nan')))))
        c = cell(32, bot)
        out.append("bottom cell (R = %.0e) eps_split = %s (paper %.0e)" % (bot, fmt(c['es']) if c else "-", paper['split_bottom']))
        if 'merge_floor_s128' in paper:
            fl = [x['em'] for x in cells_all.get(128, []) if x['R'] >= paper['merge_floor_from']]
            out.append("; binary-binary merged floor at N_s = 128 for R >= %.1e: max eps_merge = %s (paper %.0e ... %.0e)" % (
                paper['merge_floor_from'], fmt(max(fl)) if fl else "-", paper['merge_floor_s128'][0], paper['merge_floor_s128'][1]))
        out.append("")
    return cells_all


def replicate_grid_summary(runs, cases, ns, title, out, table=None):
    """tidal grid with several realizations per cell: every realization, then the geometric means of the errors
    and the winners per cell (factor 2); crossing and table verdict from the geometric means"""
    out.append("\n### %s\n" % title)
    cells = {}
    for c in sorted(cases):
        km, ks, ka = get(runs, c, 'merge', ns), get(runs, c, 'split', ns), get(runs, c, 'auto', ns)
        if not (km and ks):
            continue
        info = km['json'] or {}
        cells.setdefault(info.get('R', float('nan')), []).append(dict(
            case=c, em=eps_max(km['r']), es=eps_max(ks['r']), ea=eps_max(ka['r']) if ka else float('nan'),
            dec=decision(ka['r'])[0] if ka else None))
    out.append("N_s = %d  (eps = max |dE/E0| per realization)\n" % ns)
    out.append("| R | realization | merge | split | auto | split/merge | dec |\n|---|---|---|---|---|---|---|")
    for R in sorted(cells):
        for x in cells[R]:
            out.append("| %.1e | %s | %s | %s | %s | %s | %s |" % (
                R, x['case'].split('_')[1], fmt(x['em']), fmt(x['es']), fmt(x['ea']), fmt(x['es'] / x['em']), x['dec'] or "-"))
    out.append("\n| R | realizations | eps_merge (geo. mean) | eps_split | split/merge | split wins | merge wins | equal | table R_c | verdict |\n"
               "|---|---|---|---|---|---|---|---|---|---|")
    rows = []
    for R in sorted(cells):
        v = cells[R]
        em = math.exp(sum(math.log(x['em']) for x in v) / len(v))
        es = math.exp(sum(math.log(x['es']) for x in v) / len(v))
        sw = sum(1 for x in v if x['es'] < x['em'] / 2.0)
        mw = sum(1 for x in v if x['em'] < x['es'] / 2.0)
        rows.append((R, len(v), em, es, sw, mw))
        out.append("| %.1e | %d | %s | %s | %s | %d | %d | %d | %s | %s |" % (
            R, len(v), fmt(em), fmt(es), fmt(es / em), sw, mw, len(v) - sw - mw, fmt(table) if table else "-",
            "split" if es < em / 2.0 else ("merge" if em < es / 2.0 else "equal")))
    lo = max([r[0] for r in rows if r[3] < r[2] / 2.0] or [0.0])
    hi = min([r[0] for r in rows if r[2] < r[3] / 2.0] or [float('inf')])
    out.append("\ncrossing at N_s = %d (geometric means): split better up to R = %s, merge better from R = %s; table R_c = %s -> %s\n" % (
        ns, fmt(lo) if lo else "(no cell)", fmt(hi) if hi < float('inf') else "(no cell)", fmt(table) if table else "-",
        "**inside**" if lo <= (table or 0.0) <= hi else "**OUTSIDE**"))


def knobs_summary(runs, cases, out, reps=("merge", "split", "auto", "merge_eas")):
    out.append("\n### Secondary knobs (ts4 a-g)\n")
    out.append("(merge_eas: forced merge with --ecc-auto-step 8; auto decides split for both KL-type cases, so the "
               "option is only active in the forced merge)\n")
    out.append("| case | N_s | " + " | ".join(reps) + " | split/merge | dec | exp | note |")
    out.append("|---|---|" + "---|" * len(reps) + "---|---|---|---|")
    for c in sorted(cases):
        ns_set = sorted(set(k['ns'] for k in runs.values() if k['case'] == c))
        for ns in ns_set:
            km, ks, ka = get(runs, c, 'merge', ns), get(runs, c, 'split', ns), get(runs, c, 'auto', ns)
            if km is None:
                continue
            vals = []
            for rep in reps:
                k = get(runs, c, rep, ns)
                vals.append(fmt(eps_max(k['r'])) if k else "-")
            dec, _ = decision(ka['r']) if ka else (None, None)
            info = km['json'] or {}
            ratio = fmt(eps_max(ks['r']) / eps_max(km['r'])) if (ks and eps_max(km['r'])) else "-"
            out.append("| %s | %d | %s | %s | %s | %s | %s |" % (
                c, ns, " | ".join(vals), ratio, dec or "-", (info.get('expect') or {}).get(str(ns), '-'), info.get('note', '')))


def boundary_summary(runs, cases, out):
    out.append("\n### Regime boundary (ts5 a): pericenter / inner apocenter\n")
    out.append("Every gated candidate (hierarchical or penetrating) follows its tidal strength: with R = (1/f)^3 far above "
               "the boundary in every row, the auto run forms the triple like the legacy run, while the forced split keeps "
               "it apart.  (The suite was executed with the K_enc exemption of the first version, since removed.)\n")
    out.append("| f | regime | auto vs legacy | split vs legacy | group formations legacy / split / auto | eps_max legacy | ok |")
    out.append("|---|---|---|---|---|---|---|")
    fails = 0
    for c in sorted(cases):
        for ns in sorted(set(k['ns'] for k in runs.values() if k['case'] == c)):
            kl, ks, ka = get(runs, c, 'legacy', ns), get(runs, c, 'split', ns), get(runs, c, 'auto', ns)
            if not (kl and ks and ka):
                continue
            f = (kl['json'] or {}).get('f_peri', float('nan'))
            same_al = compare_tables(kl['r'], ka['r']).startswith('identical')
            same_sl = compare_tables(kl['r'], ks['r']).startswith('identical')
            n_new = [prof(k['r'], 'new_group') for k in (kl, ks, ka)]   # formations of the run (table column; context only: the counter does not tell the group size)
            ok = same_al and (not same_sl)
            fails += 0 if ok else 1
            out.append("| %g | %s | %s | %s | %s / %s / %s | %s | %s |" % (
                f, "penetration" if f <= 1.0 else "hierarchical", "identical" if same_al else "DIFFER", "identical" if same_sl else "differ",
                fmt(n_new[0], 0), fmt(n_new[1], 0), fmt(n_new[2], 0), fmt(eps_max(kl['r'])), "yes" if ok else "NO"))
    out.append("\nrows consistent with the gate on both regimes: %s\n" % ("yes" if fails == 0 else "NO (%d rows)" % fails))


def regression_summary(runs, cases, out):
    out.append("\n### Regression systems (ts5 b, c and ts6): legacy against mode 1\n")
    out.append("The isolated triple must be bitwise identical in both modes; the other systems are reported (first differing row).\n")
    out.append("| case | N_s | tables | eps_max legacy | eps_max mode 1 | N_SD end legacy / mode 1 | break | new |")
    out.append("|---|---|---|---|---|---|---|---|")
    for c in sorted(cases):
        for ns in sorted(set(k['ns'] for k in runs.values() if k['case'] == c)):
            kl, km = get(runs, c, 'legacy', ns), get(runs, c, 'mode1', ns)
            if not (kl and km):
                continue
            msg = compare_tables(kl['r'], km['r'])
            out.append("| %s | %d | %s | %s | %s | %d / %d | %s | %s |" % (
                c, ns, msg, fmt(eps_max(kl['r'])), fmt(eps_max(km['r'])),
                last_value(kl['r'], 'N_SD'), last_value(km['r'], 'N_SD'), fmt(prof(kl['r'], 'break_group'), 3),
                fmt(prof(kl['r'], 'new_group'), 3)))


def crossing_stats(r, t_end, n_member=3):
    """transitions of groups with >= n_member members in a chatter system (all orbits start at their apocenter):
    counts, time spent merged / split, and the asymmetry of the inward and outward crossing times around the
    pericenter passages at (k + 1/2) P_o (zero for a time-symmetric switching rule)"""
    ev = [e for e in r['ev'] if e['n'] >= n_member and (r['t_reverse'] is None or e['time'] < r['t_reverse'])]
    ev.sort(key=lambda e: e['time'])
    p_o = t_end / 10.0
    inside, outside, asym = [], [], []
    for a, b in zip(ev, ev[1:]):
        if a['tag'] == 'form' and b['tag'] == 'break':
            inside.append(b['time'] - a['time'])
            asym.append(a['time'] + b['time'] - 2.0 * (math.floor(a['time'] / p_o) + 0.5) * p_o)
        elif a['tag'] == 'break' and b['tag'] == 'form':
            outside.append(b['time'] - a['time'])
    return dict(n_form=sum(1 for e in ev if e['tag'] == 'form'), n_break=sum(1 for e in ev if e['tag'] == 'break'),
                n_form_all=sum(1 for e in r['ev'] if e['n'] >= n_member and e['tag'] == 'form'),
                n_break_all=sum(1 for e in r['ev'] if e['n'] >= n_member and e['tag'] == 'break'),
                inside=stats(inside), outside=stats(outside), asym=stats([abs(x) for x in asym]))


def mirror_stats(r, t_end, n_member=3):
    """palindrome run: each transition before the reversal must have, after it, a transition of the other kind
    (merge <-> split) at the mirrored time 2 t_r - t; error of the nearest one, for the events whose mirror lies
    inside the second half of the run"""
    if r['t_reverse'] is None:
        return None
    tr = r['t_reverse']
    span = t_end - tr
    ev = sorted((e for e in r['ev'] if e['n'] >= n_member), key=lambda e: e['time'])
    pre = [e for e in ev if tr - span < e['time'] < tr]
    post = [e for e in ev if e['time'] >= tr]
    errs, unmatched = [], 0
    for e in pre:
        want = 'break' if e['tag'] == 'form' else 'form'
        d = [abs(p['time'] - (2.0 * tr - e['time'])) for p in post if p['tag'] == want]
        if d:
            errs.append(min(d))
        else:
            unmatched += 1
    return dict(err=stats(errs), n_pre=len(pre), unmatched=unmatched, t_reverse=tr)


def chatter_summary(runs, cases, out):
    out.append("\n### Chatter systems (ts6): transitions and time symmetry\n")
    info0 = next((k['json'] for k in runs.values() if k['case'] in cases and k['json']), {})
    out.append("form/break: transitions of the 3+-member group over the whole run; inside/outside: time merged / split "
               "(median); asym: |t_form + t_break - 2 t_peri| (median / max; 0 for a time-symmetric rule; events before "
               "the reversal only); P_o = %.6g, Hermite dt_max = 2^-%d.\n" % (
                   info0.get('t_end', 0.0) / 10.0, info0.get('dt_max_power', 0)))
    out.append("| case | N_s | rep | complete | eps_max | form | break | inside | outside | asym median | asym max | mode1 vs split | break cnt | new cnt | AR_step |")
    out.append("|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for c in sorted(cases):
        info = None
        for ns in sorted(set(k['ns'] for k in runs.values() if k['case'] == c)):
            for rep in ("legacy", "mode1", "split"):
                k = get(runs, c, rep, ns)
                if not k:
                    continue
                info = info or k['json'] or {}
                r = k['r']
                t_end = info.get('t_end', 0.0)
                cs = crossing_stats(r, t_end)
                ks = get(runs, c, 'split', ns)
                same = (compare_tables(r, ks['r']).startswith('identical') if ks else False) if rep == 'mode1' else None
                out.append("| %s | %d | %s | %s | %s | %d | %d | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                    c, ns, rep, "yes" if complete(r, t_end) else "no", fmt(eps_max(r)), cs['n_form_all'], cs['n_break_all'],
                    fmt(cs['inside']['med'], 3), fmt(cs['outside']['med'], 3), fmt(cs['asym']['med'], 3), fmt(cs['asym']['mx'], 3),
                    {None: "-", True: "identical", False: "differ"}[same], fmt(prof(r, 'break_group'), 3),
                    fmt(prof(r, 'new_group'), 3), fmt(prof(r, 'AR_step'), 3)))
    # premise check: a chatter system must show its transitions in mode 0, and mode 1 the transitions its gate allows
    for c in sorted(cases):
        info = next((k['json'] for k in runs.values() if k['case'] == c and k['json']), {})
        prem = info.get('premise')
        if not prem:
            continue
        for ns in sorted(set(k['ns'] for k in runs.values() if k['case'] == c)):
            kl, km = get(runs, c, 'legacy', ns), get(runs, c, 'mode1', ns)
            if not (kl and km):
                continue
            nf_l = crossing_stats(kl['r'], info['t_end'])['n_form_all']
            nf_m = crossing_stats(km['r'], info['t_end'])['n_form_all']
            want = prem['mode1_form'].get(str(ns)) if isinstance(prem['mode1_form'], dict) else prem['mode1_form']
            ok = nf_l >= prem['legacy_min_form'] and (nf_m == 0 if want == 0 else nf_m >= prem['legacy_min_form'])
            out.append("premise %s: %s — formations of the 3+-member group: legacy %d (>= %d), mode 1 %d (%s)" % (
                "ok" if ok else "FAIL", "%s N_s = %d" % (c, ns), nf_l, prem['legacy_min_form'], nf_m,
                "none" if want == 0 else ">= %d" % prem['legacy_min_form']))
    out.append("\nPalindrome (`--reverse-at`, reversed on the output boundary nearest to t_end/2): endpoint residual of the "
               "final checkpoint against the mirrored initial state (max over particles) and the mirror error of the "
               "transition times (median / max, in units of the outer period).\n")
    out.append("| case | N_s | rep | t_reverse / P_o | events before | unmatched | mirror err median | max | dx_rt | dv_rt |")
    out.append("|---|---|---|---|---|---|---|---|---|---|")
    for c in sorted(cases):
        info = None
        for ns in sorted(set(k['ns'] for k in runs.values() if k['case'] == c)):
            for rep in ("pal_legacy", "pal_mode1", "pal_split"):
                k = get(runs, c, rep, ns)
                if not k:
                    continue
                info = info or k['json'] or {}
                r = k['r']
                t_end = info.get('t_end', 0.0)
                p_o = t_end / 10.0
                ms = mirror_stats(r, t_end)
                dx = dv = float('nan')
                try:
                    dx, dv = palindrome_error(k['dir'])
                except (ValueError, OSError, struct.error):
                    pass
                if ms is None:
                    out.append("| %s | %d | %s | no reversal marker | | | | | %s | %s |" % (c, ns, rep, fmt(dx, 3), fmt(dv, 3)))
                    continue
                out.append("| %s | %d | %s | %.3f | %d | %d | %s | %s | %s | %s |" % (
                    c, ns, rep, ms['t_reverse'] / p_o, ms['n_pre'], ms['unmatched'],
                    fmt(ms['err']['med'] / p_o, 3) if ms['err']['n'] else "-", fmt(ms['err']['mx'] / p_o, 3) if ms['err']['n'] else "-",
                    fmt(dx, 3), fmt(dv, 3)))
    out.append("")


def cluster_summary(runs, wd, out, t_end=100.0):
    seeds = sorted(set(k['case'].split('_s')[-1] for k in runs.values() if k['case'].startswith('c500_s')))
    tails = sorted(set(k['tail'] for k in runs.values() if k['case'].startswith('c500_s')))   # plain, audit, e8, ...
    plain_tails = [t for t in tails if not t.endswith('audit')]          # plain, e8, ... (one per AR energy limit)
    audit_of = {'plain': 'audit'}                                           # accuracy variant of each cost variant
    for t in plain_tails:
        audit_of.setdefault(t, t + '_audit')
    out.append("\n### N = 500 cluster (ts7)\n")
    out.append("eps_pre: relative energy error before each change of a group with >= 3 members (GSA lines, audit variants); "
               "jump: |dE_post - dE_pre| of that change.  Variants: plain = cost run (stderr discarded), audit = accuracy run, "
               "e<N> = matched pair with the AR energy limit 1e-<N> (recovery of a crashed seed).\n")
    out.append("| seed | rep | variant | AR -e | complete | t reached | exit | error | eps_max (output times) | eps_final | events | "
               "eps_pre median | p90 | max | jump median | p90 | max | break | new | AR_step | wall [s] |")
    out.append("|" + "---|" * 21)
    table = {}
    for s in seeds:
        for rep in CLUSTER_REPS:
            for var in tails:
                k = get(runs, "c500_s%s" % s, rep, tail=var)
                if not k:
                    continue
                r = k['r']
                pre = stats([g['pre'] for g in r['gsa']])
                jump = stats([abs(g['post'] - g['pre']) for g in r['gsa']])
                t = t_of(r)
                wall = prof(r, 'prof_tot[s]')
                t_end_run = k['par'].get('t', t_end)
                table[(s, rep, var)] = dict(eps=eps_max(r), pre=pre, jump=jump, wall=wall, prof=r['prof'],
                                           done=complete(r, t_end_run),
                                           crashed=(r['exit'] not in (None, 0)), t_reached=float(t[-1]) if t.size else float('nan'))
                out.append("| %s | %s | %s | %s | %s | %s | %s | %s | %s | %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s | %s |" % (
                    s, rep, var, fmt(k['par'].get('e', float('nan'))), "yes" if table[(s, rep, var)]['done'] else "no",
                    fmt(table[(s, rep, var)]['t_reached'], 4), "-" if r['exit'] is None else r['exit'], r['error'] or "-",
                    fmt(eps_max(r)), fmt(eps_final(r)), pre['n'],
                    fmt(pre['med']), fmt(pre['p90']), fmt(pre['mx']), fmt(jump['med']), fmt(jump['p90']), fmt(jump['mx']),
                    fmt(prof(r, 'break_group'), 3), fmt(prof(r, 'new_group'), 3), fmt(prof(r, 'AR_step'), 3),
                    "%.0f" % wall if not math.isnan(wall) else "-"))
    # --- accuracy at the decision times: paired per seed on the audit variants; complete pairs enter the medians
    out.append("\nAccuracy at the decision times, paired per seed and variant (audit variants; ratios of mode 1 / mode 0, "
               "complete pairs only):\n")
    out.append("| variant | seed | complete m0 / m1 | eps_pre median m0 | m1 | m1/m0 | eps_pre p90 m0 | m1 | m1/m0 | eps_pre max m0 | m1 | m1/m0 | "
               "jump max m0 | m1 | eps_max (output times) m0 | m1 |")
    out.append("|" + "---|" * 15)
    ratios = {}
    n_pairs = {}
    for pt in plain_tails:
        at = audit_of[pt]
        for s in seeds:
            a, b = table.get((s, 'm0', at)), table.get((s, 'm1', at))
            if not (a and b):
                continue
            ok = a['done'] and b['done']
            rr = ratios.setdefault(pt, dict(med=[], p90=[], mx=[], jump=[], eps=[]))
            n_pairs[pt] = n_pairs.get(pt, 0) + ok
            row = [pt, s, "%s / %s" % ("yes" if a['done'] else "no", "yes" if b['done'] else "no")]
            for stat in ('med', 'p90', 'mx'):
                x, y = a['pre'][stat], b['pre'][stat]
                row += [fmt(x), fmt(y), "%.2f" % ratio(x, y)]
                if ok:
                    rr[stat].append(ratio(x, y))
            xj, yj = a['jump']['mx'], b['jump']['mx']
            row += [fmt(xj), fmt(yj), fmt(a['eps']), fmt(b['eps'])]
            if ok:
                rr['jump'].append(ratio(xj, yj))
                rr['eps'].append(ratio(a['eps'], b['eps']))
            out.append("| " + " | ".join(str(v) for v in row) + " |")
    for pt, rr in ratios.items():
        out.append("\n%s: complete pairs %d; medians of the mode 1 / mode 0 ratios: %s" % (
            pt, n_pairs.get(pt, 0), ", ".join("%s %.3f" % (k, float(np.median(v))) for k, v in rr.items() if v) or "-"))
    out.append("")

    # --- cost: paired per seed and plain variant
    out.append("Cost, paired per seed and variant (wall time of the cost runs; complete pairs only enter the medians):\n")
    out.append("| variant | seed | wall m0 | m1 | m1/m0 | prof_AR m0 | m1 | H4 single m0 | m1 | H4 group m0 | m1 | AR_step m0 | m1 | "
               "AR_tsyn m0 | m1 | break m0 | m1 | new m0 | m1 | eps_max m0 | m1 |")
    out.append("|" + "---|" * 20)
    wall_ratios = {}
    for var in plain_tails:
        for s in seeds:
            pa, pb = table.get((s, 'm0', var)), table.get((s, 'm1', var))
            if not (pa and pb):
                continue
            ok = pa['done'] and pb['done']
            wr = ratio(pa['wall'], pb['wall'])
            if ok:
                wall_ratios.setdefault(var, []).append(wr)
            row = [var, s, "%.0f" % pa['wall'], "%.0f" % pb['wall'], "%.3f" % wr]
            for name in ('prof_AR[s]', 'prof_H4_single[s]', 'prof_H4_group[s]', 'AR_step', 'AR_step_tsyn', 'break_group', 'new_group'):
                row += [fmt(pa['prof'].get(name, float('nan')), 3), fmt(pb['prof'].get(name, float('nan')), 3)]
            row += [fmt(pa['eps']), fmt(pb['eps'])]
            out.append("| " + " | ".join(str(v) for v in row) + " |")
    for var, v in wall_ratios.items():
        out.append("\n%s: median wall ratio m1/m0 = %.3f over %d complete pairs (criterion <= 1.1: %s)" % (
            var, float(np.median(v)), len(v), "**pass**" if float(np.median(v)) <= 1.1 else "**FAIL**"))
    out.append("")

    # --- trajectory level: identical runs until the first differing transition (audit variants carry the event log)
    out.append("Trajectory-level check over the first crossing times (audit variants):\n")
    out.append("| seed | transitions m0 / m1 | first differing transition time / t_cr | first output time with |dE_m1 - dE_m0| > 1e-12 |E0| | AR warnings m0 / m1 |")
    out.append("|---|---|---|---|---|")
    for s in seeds:
        a, b = get(runs, "c500_s%s" % s, 'm0', tail='audit'), get(runs, "c500_s%s" % s, 'm1', tail='audit')
        if not (a and b):
            continue
        ea = [(e['time'], e['tag'], e['n']) for e in sorted(a['r']['ev'], key=lambda e: e['time'])]
        eb = [(e['time'], e['tag'], e['n']) for e in sorted(b['r']['ev'], key=lambda e: e['time'])]
        first = next((x[0] for x, y in zip(ea, eb) if x != y), float('nan'))
        ra, rb = a['r']['rows'], b['r']['rows']
        n = min(ra.shape[0], rb.shape[0])
        d = np.abs(ra[:n, 2] - rb[:n, 2]) if n else np.zeros(0)
        sel = d > 1.0e-12 * abs(ra[0, 3]) if n else np.zeros(0, dtype=bool)
        t_first = float(t_of(a['r'])[np.argmax(sel)]) if sel.any() else float('nan')
        out.append("| %s | %d / %d | %s | %s | %d / %d |" % (
            s, len(ea), len(eb), fmt(first / 2.8, 3), fmt(t_first, 3), a['r']['n_large'], b['r']['n_large']))
    out.append("")
    out.append("Census of the hierarchies in the initial conditions (candidate: outer pericenter inside r_group):\n")
    for s in seeds:
        cj = os.path.join(wd, 'ic', 'c500_s%s.json' % s)
        if not os.path.isfile(cj):
            continue
        with open(cj) as f:
            c = json.load(f)
        out.append("- seed %s: %d binaries in %d initial groups; %d single-binary and %d binary-binary hierarchies; %d candidates: "
                   "%d above / %d below the N_s = 32 boundary; the decision changes between N_s = 32 and 128 for %d of them" % (
                       s, c['n_binaries'], c['n_groups_init'], c['n_sb'], c['n_bb'], c['n_candidate'], c['n_above_32'],
                       c['n_below_32'], sum(1 for h in c['hierarchies'] if h['candidate'] and h['expect']['32'] != h['expect']['128'])))
    out.append("")
    for rep in ("m0", "m1"):
        v = [table[(s, rep, 'audit')] for s in seeds if (s, rep, 'audit') in table]
        if v:
            out.append("- mode %s: complete %d/%d; eps_pre: median of the seed medians %s, largest of the seed maxima %s" % (
                rep[-1], sum(1 for t in v if t['done']), len(v), fmt(np.median([t['pre']['med'] for t in v])),
                fmt(np.max([t['pre']['mx'] for t in v]))))
        for s in seeds:
            k = get(runs, "c500_s%s" % s, rep, tail='audit')
            if k:
                cnt = {}
                for g in k['r']['gs']:
                    cnt[(g['tag'], g['type'])] = cnt.get((g['tag'], g['type']), 0) + 1
                out.append("  - seed %s, mode %s trace: %s" % (
                    s, rep[-1], ", ".join("%s %s: %d" % (t, y, n) for (t, y), n in sorted(cnt.items())) or "no lines"))
    # per-transition jump by kind: the kind comes from the hierarchical trace line of the same time (trace times
    # carry 6 digits, audit times 12; transitions of one adjust share one audit line)
    out.append("\nPer-transition jump |dE_post - dE_pre| by kind (audit variants; 'other': transitions without a "
               "hierarchical trace line, i.e. distance-rule merges of pairs and distance breaks):\n")
    out.append("| seed | rep | kind | n | eps_pre median | p90 | jump median | p90 | max |")
    out.append("|---|---|---|---|---|---|---|---|---|")
    for s in seeds:
        for rep in ("m0", "m1"):
            k = get(runs, "c500_s%s" % s, rep, tail='audit')
            if not k:
                continue
            gs = [g for g in k['r']['gs'] if g['tag'] in ('form', 'break')]
            buckets = {}
            for e in k['r']['gsa']:
                kinds = sorted(set("%s %s" % (g['tag'], g['type']) for g in gs if abs(g['time'] - e['time']) <= 1.0e-5 * max(e['time'], 1.0e-4)))
                buckets.setdefault(" + ".join(kinds) if kinds else "other", []).append((e['pre'], abs(e['post'] - e['pre'])))
            for kind in sorted(buckets):
                pre = stats([b[0] for b in buckets[kind]])
                jump = stats([b[1] for b in buckets[kind]])
                out.append("| %s | %s | %s | %d | %s | %s | %s | %s | %s |" % (
                    s, rep, kind, pre['n'], fmt(pre['med']), fmt(pre['p90']), fmt(jump['med']), fmt(jump['p90']), fmt(jump['mx'])))
    out.append("")


# ----------------------------------------------------------------------------------------------

# ----------------------------------------------------------------------------------------------
# bench runner  (former group_switch_bench.sh)
# ----------------------------------------------------------------------------------------------
CLUSTER_DEFAULTS = dict(n=500, seed=1, f_bin=0.1, f_hier=0.4, r_group=1.0e-3, mass_range=None, imf_slope=-2.3,
                        hier_ain=(2.0e-6, 1.0e-4), q_outer_frac=(0.3, 0.5), f_outer_sb=(20.0, 45.0), f_outer_bb=(3.05, 7.0),
                        e_out_sb_min=0.2, sb_every=3, e_out_max=0.5)   # keep in sync with the cluster subparser

# the self-contained launcher written to <workdir>/jobs.sh: skip-if-done, one directory per run, claim by
# mkdir, take-over of an abandoned directory after CLAIM_WAIT.  Cluster runs (CLUSTER = 1) print tens of
# millions of AR warning lines, so their stderr is discarded: the pipe cost must not enter their wall time
# (the flag set of the default sample build defines AR_COLLECT_DS_MODIFY_INFO, see the plan section 6).
JOBS_SH_TEMPLATE = r"""#!/bin/bash
# generated by group_switch_bench.py run; lines of jobs.tsv: name <TAB> input <TAB> command <TAB> input argument
WD="@@WD@@"
# a run directory without a done marker is awaited this long before it is taken over (a crashed launcher)
CLAIM_WAIT=@@CLAIM_WAIT@@
export CLAIM_WAIT
run_one() {
    IFS=$'\t' read -r name input cmd inputarg <<< "$1"
    dir="$WD/runs/$name"
    [ -f "$dir/done" ] && return 0
    # claim the run by creating its directory; an existing directory without "done" is a run in progress
    # (this launcher's earlier attempt or another launcher sharing the workdir): wait for it, do not repeat it
    # (--skip-inprogress: leave it to its owner)
    if ! mkdir "$dir" 2>/dev/null; then
        [ @@SKIP@@ = 1 ] && return 0
        waited=0
        while [ ! -f "$dir/done" ] && [ $waited -lt ${CLAIM_WAIT:-22500} ]; do sleep 15; waited=$((waited+15)); done
        [ -f "$dir/done" ] && return 0
        echo "$(date '+%F %T') run directory without done marker after ${waited}s taken over: $name" >> "$WD/claims.log"
    fi
    cp "$input" "$dir/$inputarg"
    if [ @@CLUSTER@@ = 1 ]; then
        ( cd "$dir" && timeout @@TIMEOUT@@ bash -c 'eval "$0 $1"' "$cmd" "$inputarg" > out.log 2> /dev/null )
    else
        ( cd "$dir" && timeout @@TIMEOUT@@ bash -c 'eval "$0 $1"' "$cmd" "$inputarg" > out.log 2> out.err )
    fi
    echo $? > "$dir/exit"
    date +%s > "$dir/done"
}
export -f run_one
export WD
if [ @@REVERSE@@ = 1 ]; then tac "@@WD@@/jobs.tsv" > "@@WD@@/jobs.rev.tsv"; JOBFILE="@@WD@@/jobs.rev.tsv"; else JOBFILE="@@WD@@/jobs.tsv"; fi
xargs -d '\n' -P @@NPROC@@ -I{} bash -c 'run_one "$1"' _ {} < "$JOBFILE"
echo "all runs finished: $(date)" >> "$WD/jobs.out"
"""


def gen_suites(suites, outdir):
    """generate the cases of the given suites (prints the per-suite counts)"""
    n = 0
    for s in suites:
        before = len(os.listdir(outdir)) if os.path.isdir(outdir) else 0
        SUITES[s](outdir)
        after = len(os.listdir(outdir)) if os.path.isdir(outdir) else 0
        print("%s: %d cases in %s" % (s, after - before, outdir))
        n += after - before
    print("total %d cases" % n)


def ts7_job_rows(wd, binary, legacy_binary=None):
    """cluster job rows (seed x representation); m0 = the legacy slowdown rule, run with the
    pre-unification binary (legacy_binary; default: the same binary, which is wrong for it)"""
    legacy = binary if legacy_binary is None else legacy_binary
    ic_dir = os.path.join(wd, "ic")
    seeds = [int(s) for s in os.environ.get("TS7_SEEDS", "1 2 3 4 5").split()]
    recover = [int(s) for s in os.environ.get("TS7_RECOVER", "").split()]
    recover_e = os.environ.get("TS7_RECOVER_E", "1e-8")
    only_recover = bool(os.environ.get("TS7_ONLY_RECOVER", ""))
    for s in seeds + recover:
        prefix = os.path.join(ic_dir, "c500_s%d" % s)
        if not os.path.isfile(prefix + ".dat"):
            cmd_cluster(argparse.Namespace(out=prefix, **dict(CLUSTER_DEFAULTS, seed=s)))
    t_end = os.environ.get("TS7_T_END", "100")
    # -e stays at the driver default (AR relative energy limit 1e-10, the production value); TS7_E overrides it
    ts7_e = os.environ.get("TS7_E", "")
    common = "-t %s --r-group 1e-3 --r-neighbor-over-group 40 --dt-max-power 7 --slowdown-ref 1e-6 --slowdown-timescale-max 0.03125 -o 0 -G 1 %s --print-width 28" % (
        t_end, ("-e " + ts7_e) if ts7_e else "")
    rows = []
    if not only_recover:
        for s in seeds:
            rows.append("c500_s%d__m0__plain\t%s\t%s --g-func 1\tinput.dat" % (s, os.path.join(ic_dir, "c500_s%d.dat" % s), legacy + " " + common))
            rows.append("c500_s%d__m1__plain\t%s\t%s --g-func 1\tinput.dat" % (s, os.path.join(ic_dir, "c500_s%d.dat" % s), binary + " " + common))
    # TS7_RECOVER: repeat seeds as a matched pair with the looser AR energy limit, for a seed whose default run crashed
    tag = "e" + (recover_e[len("1e-"):] if recover_e.startswith("1e-") else recover_e)
    for s in recover:
        rows.append("c500_s%d__m0__%s\t%s\t%s -e %s --g-func 1\tinput.dat" % (s, tag, os.path.join(ic_dir, "c500_s%d.dat" % s), legacy + " " + common, recover_e))
        rows.append("c500_s%d__m1__%s\t%s\t%s -e %s --g-func 1\tinput.dat" % (s, tag, os.path.join(ic_dir, "c500_s%d.dat" % s), binary + " " + common, recover_e))
    # matched controls on seed 1: a boundary below / above every tidal strength forces the
    # gate branch to merge / split every gated candidate (see the FORCE_SPLIT note above: the
    # controls force the gate branch only)
    if not only_recover and 1 in seeds:
        rows.append("c500_s1__force_merge__plain\t%s\t%s --g-func 1 --group-switch-tide-sb 1e-30 --group-switch-tide-bb 1e-30\tinput.dat" % (os.path.join(ic_dir, "c500_s1.dat"), binary + " " + common))
        rows.append("c500_s1__force_split__plain\t%s\t%s --g-func 1 --group-switch-tide-sb 1e30 --group-switch-tide-bb 1e30\tinput.dat" % (os.path.join(ic_dir, "c500_s1.dat"), binary + " " + common))
    return rows


def resolve_legacy_binary(a):
    """the pre-unification binary for the legacy arm (m0 / 'legacy' reps); --legacy-binary or
    HERMITE_BTLOGH_LEGACY, falling back to the main binary with a warning"""
    lb = getattr(a, "legacy_binary", None) or os.environ.get("HERMITE_BTLOGH_LEGACY") or None
    if lb is None:
        lb = a.binary
        print("warning: no --legacy-binary: the legacy arm (m0/'legacy' reps) will run the unified "
              "criterion too; build the pre-unification binary (e.g. git 4371574) and pass it", file=sys.stderr)
    return lb

def cmd_run(a):
    suite, wd, binary = a.suite, a.workdir, a.binary
    if not (os.path.isfile(binary) and os.access(binary, os.X_OK)):
        sys.exit("binary not executable: %s (set HERMITE_BTLOGH or --binary)" % binary)
    legacy_binary = resolve_legacy_binary(a)
    timeout = a.timeout if a.timeout is not None else (43200 if suite == "ts7" else 21600)
    os.makedirs(os.path.join(wd, "runs"), exist_ok=True)
    ic_dir = os.path.join(wd, "ic")
    os.makedirs(ic_dir, exist_ok=True)
    if suite == "ts7":
        rows = ts7_job_rows(wd, binary, legacy_binary)
    else:
        gen_suites(list(SUITES) if suite == "isolated" else [suite], ic_dir)
        rows = []
        for name, cmd in jobs(ic_dir, binary, legacy_binary=legacy_binary):
            i = name.index("__")
            rows.append("%s\t%s/%s/input.dat\t%s\tinput.dat" % (name, ic_dir, name[:i], cmd))
        if a.filter:
            cre = re.compile("^(" + a.filter + ")")
            rows = [r for r in rows if cre.search(r)]
    with open(os.path.join(wd, "jobs.tsv"), "w") as f:
        for r in rows:
            f.write(r + "\n")
    # human-readable command log (name and input path, as the former bench.sh awk)
    with open(os.path.join(wd, "commands.log"), "w") as f:
        for r in rows:
            fl = r.split("\t")
            f.write("# %s\n%s\n\n" % (fl[0], fl[1]))
    # self-contained launcher
    jobs_sh = os.path.join(wd, "jobs.sh")
    with open(jobs_sh, "w") as f:
        f.write(JOBS_SH_TEMPLATE
                .replace("@@WD@@", wd)
                .replace("@@CLAIM_WAIT@@", str(timeout + 900))
                .replace("@@SKIP@@", "1" if a.skip_inprogress else "0")
                .replace("@@CLUSTER@@", "1" if suite == "ts7" else "0")
                .replace("@@REVERSE@@", "1" if a.reverse else "0")
                .replace("@@TIMEOUT@@", str(timeout))
                .replace("@@NPROC@@", str(a.nproc)))
    os.chmod(jobs_sh, 0o755)
    n = len(rows)
    print("suite %s: %d runs in %s/jobs.tsv (%d in parallel), binary %s" % (suite, n, wd, a.nproc, binary))
    if a.plan_only:
        print("plan only: nothing launched")
        return
    md5 = hashlib.md5(open(binary, "rb").read()).hexdigest()
    with open(os.path.join(wd, "launch.log"), "a") as f:
        f.write("# %s launch: %d runs, %d parallel, %s md5 %s\n" % (time.strftime("%F %T"), n, a.nproc, binary, md5))
        if legacy_binary != binary:
            f.write("# %s legacy arm binary %s md5 %s\n" % (time.strftime("%F %T"), legacy_binary,
                                                              hashlib.md5(open(legacy_binary, "rb").read()).hexdigest()))
    out = open(os.path.join(wd, "jobs.out"), "w")
    p = subprocess.Popen(["nohup", "bash", jobs_sh], stdout=out, stderr=subprocess.STDOUT, start_new_session=True)
    print("launched detached (pid %d). progress: ls %s/runs/*/done | wc -l ; summary: python3 %s summarize %s" % (
        p.pid, wd, os.path.abspath(__file__), wd))


def cmd_gen(a):
    gen_suites(list(SUITES) if a.suite == "all" else [a.suite], a.outdir)


def cmd_jobs(a):
    for name, cmd in jobs(a.outdir, a.binary, extra_global=a.extra.split(), legacy_binary=resolve_legacy_binary(a)):
        print("%s\t%s" % (name, cmd))


def cmd_cluster(a):
    rng = np.random.RandomState(a.seed)
    n = a.n
    if a.mass_range is None:
        mass = np.full(n, 1.0 / n)
    else:
        lo, hi = a.mass_range
        p = 1.0 + a.imf_slope
        u = rng.random_sample(n)
        m = (lo ** p + u * (hi ** p - lo ** p)) ** (1.0 / p)
        mass = m / m.sum()
    pos, vel = plummer(rng, n, mass)
    ke, pe = energies(pos, vel, mass)
    vel *= math.sqrt(-pe / (2.0 * ke))                # virial equilibrium: 2K = -W
    ke, pe = energies(pos, vel, mass)
    lam = (ke + pe) / (-0.25)                          # r -> lam r, v -> v/sqrt(lam): E -> E/lam
    pos *= lam
    vel /= math.sqrt(lam)
    ke, pe = energies(pos, vel, mass)
    e_smooth = ke + pe
    sigma1d = math.sqrt(2.0 * ke / 3.0)                # unit total mass: <v^2> = 2K, sigma_1D^2 = <v^2>/3
    m_ave = float(mass.mean())
    a_hard = 2.0 * m_ave / (3.0 * sigma1d ** 2)

    # primordial binaries
    n_bin = int(round(a.f_bin * n / 2.0))
    order = rng.permutation(n)
    binaries = []                                       # [i1, i2, a, e, r_apo, rot]
    for k in range(n_bin):
        i1, i2 = int(order[2 * k]), int(order[2 * k + 1])
        a_sm = 10.0 ** rng.uniform(math.log10(a_hard / 10.0), math.log10(3.0 * a_hard))
        e = 0.9 * math.sqrt(rng.random_sample())
        rot = random_rotation(rng)
        binaries.append([i1, i2, a_sm, e, None, rot])
    in_binary = sorted(int(i) for b in binaries for i in b[:2])
    singles = [i for i in range(n) if i not in set(in_binary)]

    def bind(i1, i2, a_sm, e, rot, ma):
        """put the two bodies on the orbit (a, e, plane rot) about their centre of mass"""
        m1, m2 = mass[i1], mass[i2]
        r, v = kepler_state(a_sm, e, m1 + m2, rot, ma)
        rc = (mass[i1] * pos[i1] + mass[i2] * pos[i2]) / (m1 + m2)
        vc = (mass[i1] * vel[i1] + mass[i2] * vel[i2]) / (m1 + m2)
        pos[i1], pos[i2] = rc - m2 / (m1 + m2) * r, rc + m1 / (m1 + m2) * r
        vel[i1], vel[i2] = vc - m2 / (m1 + m2) * v, vc + m1 / (m1 + m2) * v

    for b in binaries:
        bind(b[0], b[1], b[2], b[3], b[5], 2.0 * math.pi * rng.random_sample())
        b[4] = b[2] * (1.0 + b[3])

    # hierarchies
    n_hier = int(round(a.f_hier * n_bin))
    hier = []
    sel = rng.permutation(n_bin)[:n_hier]
    used = set()
    def clamp_ain(x):
        return min(max(x, a.hier_ain[0]), a.hier_ain[1])

    for kk, kb in enumerate(sel):
        kb = int(kb)
        if kb in used:
            continue
        q_target = a.r_group * 10.0 ** rng.uniform(math.log10(a.q_outer_frac[0]), math.log10(a.q_outer_frac[1]))
        if kk % a.sb_every == 1:
            # single-binary: a single star joins the binary on an outer orbit
            if not singles:
                continue
            j = int(rng.randint(len(singles)))
            it = singles.pop(j)
            e_in = 0.9 * math.sqrt(rng.random_sample())
            f = 10.0 ** rng.uniform(math.log10(a.f_outer_sb[0]), math.log10(a.f_outer_sb[1]))
            a_in = clamp_ain(q_target / (f * (1.0 + e_in)))
            rot = binaries[kb][5]
            bind(binaries[kb][0], binaries[kb][1], a_in, e_in, rot, 2.0 * math.pi * rng.random_sample())
            binaries[kb][2], binaries[kb][3], binaries[kb][4] = a_in, e_in, a_in * (1.0 + e_in)
            e_o = a.e_out_sb_min + (a.e_out_max - a.e_out_sb_min) * rng.random_sample()
            q_o = f * binaries[kb][4]
            m12 = mass[binaries[kb][0]] + mass[binaries[kb][1]]
            m3 = mass[it]
            # centre of mass of the binary as a temporary body: shift the binary so that its c.m. follows the outer orbit
            r, v = kepler_state(q_o / (1.0 - e_o), e_o, m12 + m3, rot, 2.0 * math.pi * rng.random_sample())
            rc = (mass[binaries[kb][0]] * pos[binaries[kb][0]] + mass[binaries[kb][1]] * pos[binaries[kb][1]]) / m12
            vc = (mass[binaries[kb][0]] * vel[binaries[kb][0]] + mass[binaries[kb][1]] * vel[binaries[kb][1]]) / m12
            for i in binaries[kb][:2]:
                pos[i] += -m3 / (m12 + m3) * r
                vel[i] += -m3 / (m12 + m3) * v
            pos[it] = rc + m12 / (m12 + m3) * r
            vel[it] = vc + m12 / (m12 + m3) * v
            r_min = (m3 / m12) * (binaries[kb][4] / q_o) ** 3
            hier.append(dict(type="SB", ids=[int(binaries[kb][0]), int(binaries[kb][1]), int(it)], a_in=a_in, e_in=e_in,
                             r_apo_in=binaries[kb][4], q_o=q_o, e_o=e_o, f=f, R=r_min))
            used.add(kb)
        else:
            # binary-binary: two binaries on an outer orbit between their centres of mass; the widest one sets f
            others = [j for j in range(n_bin) if j not in used and j != kb]
            if not others:
                continue
            kb2 = int(others[rng.randint(len(others))])
            pair = (kb, kb2)
            e_in = [0.9 * math.sqrt(rng.random_sample())] * 2
            f = 10.0 ** rng.uniform(math.log10(a.f_outer_bb[0]), math.log10(a.f_outer_bb[1]))
            a_in = [clamp_ain(q_target / (f * (1.0 + e_in[0]))), None]
            # the second binary has the same eccentricity and is 0.7 ... 1 times as wide: the tide on the TIGHTEST
            # binary sets R_min, so a much tighter second binary (first attempt, 2026-12-17: up to 10x, independent e)
            # put almost every candidate below the boundary
            a_in[1] = clamp_ain(a_in[0] * 10.0 ** rng.uniform(-0.155, 0.0))
            for n_jb, jb in enumerate(pair):
                bind(binaries[jb][0], binaries[jb][1], a_in[n_jb], e_in[n_jb], binaries[jb][5], 2.0 * math.pi * rng.random_sample())
                binaries[jb][2], binaries[jb][3], binaries[jb][4] = a_in[n_jb], e_in[n_jb], a_in[n_jb] * (1.0 + e_in[n_jb])
            m1 = mass[binaries[kb][0]] + mass[binaries[kb][1]]
            m2 = mass[binaries[kb2][0]] + mass[binaries[kb2][1]]
            e_o = a.e_out_max * rng.random_sample()
            q_o = f * max(binaries[kb][4], binaries[kb2][4])
            rot = binaries[kb][5]
            r, v = kepler_state(q_o / (1.0 - e_o), e_o, m1 + m2, rot, 2.0 * math.pi * rng.random_sample())
            def cm(jb):
                return ((mass[binaries[jb][0]] * pos[binaries[jb][0]] + mass[binaries[jb][1]] * pos[binaries[jb][1]]) / m1,
                        (mass[binaries[jb][0]] * vel[binaries[jb][0]] + mass[binaries[jb][1]] * vel[binaries[jb][1]]) / m1)
            rc1, vc1 = cm(kb)
            rc2, vc2 = cm(kb2)
            # the total centre of mass stays at the c.m. of binary 1: c.m.1 -> rc1 - m2/M r, c.m.2 -> rc1 + m1/M r
            for i in binaries[kb][:2]:
                pos[i] += -m2 / (m1 + m2) * r
                vel[i] += -m2 / (m1 + m2) * v
            for i in binaries[kb2][:2]:
                pos[i] += rc1 + m1 / (m1 + m2) * r - rc2
                vel[i] += vc1 + m1 / (m1 + m2) * v - vc2
            r1 = (m2 / m1) * (binaries[kb][4] / q_o) ** 3
            r2 = (m1 / m2) * (binaries[kb2][4] / q_o) ** 3
            hier.append(dict(type="BB", ids=[int(binaries[kb][0]), int(binaries[kb][1]), int(binaries[kb2][0]), int(binaries[kb2][1])],
                             a_in=binaries[kb][2], e_in=binaries[kb][3], r_apo_in=binaries[kb][4], a_in2=binaries[kb2][2],
                             e_in2=binaries[kb2][3], r_apo_in2=binaries[kb2][4], q_o=q_o, e_o=e_o, R=r1, R2=r2, R_min=min(r1, r2)))
            used.add(kb)
            used.add(kb2)

    # census: hierarchical?, candidate (pericenter inside r_crit), expected auto decision
    for h in hier:
        r_apo_out = max(h["r_apo_in"], h.get("r_apo_in2", 0.0))
        h["hierarchical"] = bool(h["q_o"] > r_apo_out)   # pericenter beyond the apocenter of the widest inner system (not crossing); informational, the gate does not depend on it
        h["r_min"] = h.get("R_min", h["R"])
        h["candidate"] = bool(h["q_o"] <= a.r_group)
        h["expect"] = {str(ns): ("merge" if (h["r_min"] > (rc_sb(ns, h["e_o"]) if h["type"] == "SB" else rc_bb(ns, h["e_o"]))) else "split")
                       for ns in (32, 64, 128)}

    # output
    groups = [sorted(b[:2]) for b in binaries if b[4] <= a.r_group]
    with open(a.out + ".dat", "w") as f:
        f.write("%d\n" % n)
        for i in range(n):
            f.write("%.20e %.20e %.20e %.20e %.20e %.20e %.20e 0.0\n" % (mass[i], pos[i][0], pos[i][1], pos[i][2], vel[i][0], vel[i][1], vel[i][2]))
        offsets = [0]
        members = []
        for g in groups:
            members += g
            offsets.append(len(members))
        f.write("%d %s %s\n" % (len(groups), " ".join(str(o) for o in offsets), " ".join(str(m) for m in members)))
    ke, pe = energies(pos, vel, mass)
    census = dict(out=a.out, n=n, seed=a.seed, f_bin=a.f_bin, f_hier=a.f_hier, r_group=a.r_group, n_binaries=n_bin,
                  n_groups_init=len(groups), hierarchies=hier, sigma1d=sigma1d, a_hard=a_hard, ekin=float(ke), epot=float(pe),
                  etot=float(ke + pe), e_smooth=float(e_smooth), n_sb=sum(1 for h in hier if h["type"] == "SB"), n_bb=sum(1 for h in hier if h["type"] == "BB"),
                  n_candidate=sum(1 for h in hier if h["candidate"]),
                  n_above_32=sum(1 for h in hier if h["candidate"] and h["expect"]["32"] == "merge"),
                  n_below_32=sum(1 for h in hier if h["candidate"] and h["expect"]["32"] == "split"))
    with open(a.out + ".json", "w") as f:
        json.dump(census, f, indent=1)
    print("wrote %s.dat and .json: N = %d, %d binaries, %d initial groups, sigma_1D = %.4f, a_hard = %.4e, E = %.5f" %
          (a.out, n, n_bin, len(groups), sigma1d, a_hard, ke + pe))
    print("hierarchies: %d single-binary, %d binary-binary; %d with pericenter inside r_group (%d above / %d below the boundary at N_s = 32)" %
          (census["n_sb"], census["n_bb"], census["n_candidate"], census["n_above_32"], census["n_below_32"]))


def cmd_summarize(a):
    runs = load_runs(a.workdir, a.prefix)
    out = ["# group-switch bench summary: %s" % a.workdir]
    out.append("runs found: %d; finished (done marker): %d; exit != 0: %d; assertion text: %d" % (
        len(runs), sum(1 for k in runs.values() if os.path.isfile(os.path.join(k['dir'], 'done'))),
        sum(1 for k in runs.values() if k['r']['exit'] not in (None, 0)), sum(1 for k in runs.values() if k['r']['abort'])))
    bad = [k['name'] for k in runs.values()
           if os.path.isfile(os.path.join(k['dir'], 'done')) and (not k['intact'] or k['short'])]
    if bad:
        out.append("OUTPUT INTEGRITY: %d finished runs with records out of time order or a truncated table: %s" % (
            len(bad), " ".join(bad[:12]) + (" ..." if len(bad) > 12 else "")))
    cases = sorted(set(k['case'] for k in runs.values()))

    grids = [(lambda c: c.startswith('ts2_'), (32, 64, 128), "Single-binary tidal grid (ts2)", "SB", PAPER["ts2"]),
             (lambda c: c.startswith('ts3_'), (32, 64, 128), "Binary-binary tidal grid (ts3)", "BB", PAPER["ts3"])]
    for tag in ("ts4h_sd6_sb", "ts4h_sd6_bb", "ts4h_sd4_sb", "ts4h_sd4_bb", "ts4i_capfree_sb", "ts4i_capfree_bb"):
        grids.append((lambda c, tag=tag: c.startswith(tag + '_'), (32, 128), "Grid %s" % tag, "SB" if "_sb" in tag else "BB", None))
    for tag in ("0.2", "0.3", "0.5", "0.6", "0.9"):
        grids.append((lambda c, tag=tag: c.startswith('ts4j_eo_%s_' % tag), (32, 64), "Grid eccentric outer orbit e_o = %s (ts4j)" % tag, "SB", None))
    for tag in ("0.2", "0.5"):
        grids.append((lambda c, tag=tag: c.startswith('ts4k_eo128_%s_' % tag), (128,), "Grid eccentric outer orbit e_o = %s at N_s = 128 (ts4k)" % tag, "SB", None))
    for tag in ("0.2", "0.3", "0.4", "0.5", "0.9"):
        grids.append((lambda c, tag=tag: c.startswith('ts4l_bbeo_%s_' % tag), (32,), "Grid binary-binary, eccentric outer orbit e_o = %s at N_s = 32 (ts4l)" % tag, "BB", None))
    grids.append((lambda c: c.startswith('ts4m_bbeo_') or c.startswith('ts4n_bbeo_'), (64, 128), "Grid binary-binary, eccentric outer orbit e_o = 0.5 (ts4m, ts4n)", "BB", None))
    for pred, ns_list, title, kind, paper in grids:
        cl = [c for c in cases if pred(c)]
        if cl:
            grid_summary(runs, cl, ns_list, title, out, kind, paper)
    cl = [c for c in cases if c.startswith('ts3r_')]
    if cl:
        replicate_grid_summary(runs, cl, 64, "Binary-binary tidal grid replicates at N_s = 64 (ts3r)", out, rc_bb(64))
    cl = [c for c in cases if c.startswith('ts4') and not (c.startswith('ts4h_') or c.startswith('ts4i_') or c.startswith('ts4j_')
                                                          or c.startswith('ts4k_') or c.startswith('ts4l_') or c.startswith('ts4m_')
                                                          or c.startswith('ts4n_'))]
    if cl:
        knobs_summary(runs, cl, out)
    cl = [c for c in cases if c.startswith('ts5a_')]
    if cl:
        boundary_summary(runs, cl, out)
    cl = [c for c in cases if c.startswith(('ts5b_', 'ts5c_', 'ts6'))]
    if cl:
        regression_summary(runs, cl, out)
    cl = [c for c in cases if c.startswith('ts6')]
    if cl:
        chatter_summary(runs, cl, out)
    if any(c.startswith('c500') for c in cases):
        cluster_summary(runs, a.workdir, out)
    text = "\n".join(out) + "\n"
    sys.stdout.write(text)
    if a.md:
        with open(a.md, "w") as f:
            f.write(text)

def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd")
    g = sub.add_parser("gen", help="isolated-test initial conditions")
    g.add_argument("suite", choices=sorted(SUITES) + ["all"])
    g.add_argument("outdir")
    c = sub.add_parser("cluster", help="Plummer cluster with primordial binaries and hierarchies (TS7)",
                       description=CLUSTER_DOC, formatter_class=argparse.RawDescriptionHelpFormatter)
    c.add_argument("--out", required=True, help="output prefix (<out>.dat, <out>.json)")
    c.add_argument("--n", type=int, default=500)
    c.add_argument("--seed", type=int, default=1)
    c.add_argument("--f-bin", type=float, default=0.1, help="fraction of stars in primordial binaries")
    c.add_argument("--f-hier", type=float, default=0.4, help="fraction of the binaries that host a hierarchy")
    c.add_argument("--r-group", type=float, default=1.0e-3)
    c.add_argument("--mass-range", type=float, nargs=2, default=None, help="power-law mass function (min, max); default equal masses")
    c.add_argument("--imf-slope", type=float, default=-2.3, help="dN/dm ~ m^slope")
    c.add_argument("--hier-ain", type=float, nargs=2, default=(2.0e-6, 1.0e-4), help="allowed range of the inner semi-major axes of hierarchies")
    c.add_argument("--q-outer-frac", type=float, nargs=2, default=(0.3, 0.5),
                    help="outer pericenter as a fraction of r_group (log-uniform): candidates without distance-rule churn for e_o <= 0.5")
    c.add_argument("--f-outer-sb", type=float, nargs=2, default=(20.0, 45.0),
                    help="single-binary: outer pericenter / inner apocenter (R = 0.5 f^-3; the default window lies entirely above the paper boundary 3e-7 at N_s = 32)")
    c.add_argument("--f-outer-bb", type=float, nargs=2, default=(3.05, 7.0),
                    help="binary-binary: outer pericenter / widest inner apocenter (R = f^-3 x (a_in2/a_in1)^3 = 3.5e-2 ... 1e-3 around the boundary 1.6e-3 at N_s = 32)")
    c.add_argument("--e-out-sb-min", type=float, default=0.2, help="single-binary outer eccentricity uniform in [this, --e-out-max]")
    c.add_argument("--sb-every", type=int, default=3, help="every k-th hierarchy (k = 1, 1 + k, ...) is single-binary, the others binary-binary")
    c.add_argument("--e-out-max", type=float, default=0.5)
    j = sub.add_parser("jobs", help="print one shell command per run")
    j.add_argument("outdir")
    j.add_argument("--binary", default=os.environ.get("HERMITE_BTLOGH") or os.path.expanduser("~/bin/hermite.btlogh"))
    j.add_argument("--legacy-binary", default=os.environ.get("HERMITE_BTLOGH_LEGACY") or "",
                   help="binary that still provides the legacy slowdown rule (pre-unification, e.g. git 4371574); default: the main binary (wrong for the legacy arm)")
    j.add_argument("--extra", default="", help="extra flags appended to every command")
    r = sub.add_parser("run", help="generate and launch a bench suite (detached, resumable)")
    r.add_argument("suite", choices=["ts2", "ts3", "ts3r", "ts4", "ts5", "ts6", "isolated", "ts7"])
    r.add_argument("workdir", nargs="?", default=None, help="default /tmp/gs_bench_<suite>")
    r.add_argument("--nproc", type=int, default=8)
    r.add_argument("--binary", default=os.environ.get("HERMITE_BTLOGH") or os.path.expanduser("~/bin/hermite.btlogh"))
    r.add_argument("--legacy-binary", default=os.environ.get("HERMITE_BTLOGH_LEGACY") or "",
                   help="binary that still provides the legacy slowdown rule (pre-unification, e.g. git 4371574); default: the main binary (wrong for the legacy arm)")
    r.add_argument("--plan-only", action="store_true", help="write the initial conditions and the job list, launch nothing")
    r.add_argument("--timeout", type=int, default=None, help="default 21600 s, ts7 43200 s; a run exceeding it keeps exit 124")
    r.add_argument("--filter", default="", help="only the isolated cases whose name starts with this extended regular expression (pilot runs)")
    r.add_argument("--reverse", action="store_true", help="take the runs from the end of the list (a supplementary launcher on a workdir that is already running)")
    r.add_argument("--skip-inprogress", action="store_true", help="leave the directories of runs in progress to the launcher that owns them (with --reverse)")
    s = sub.add_parser("summarize", help="summaries of a finished bench")
    s.add_argument("workdir")
    s.add_argument("--md", default=None, help="also write the summary to this file")
    s.add_argument("--prefix", default=None, help="only cases starting with this prefix")
    a = ap.parse_args()
    if a.cmd == "gen":
        cmd_gen(a)
    elif a.cmd == "cluster":
        cmd_cluster(a)
    elif a.cmd == "jobs":
        cmd_jobs(a)
    elif a.cmd == "run":
        if a.workdir is None:
            a.workdir = "/tmp/gs_bench_%s" % a.suite
        cmd_run(a)
    elif a.cmd == "summarize":
        cmd_summarize(a)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
