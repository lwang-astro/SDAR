//! driver-level tests of the tidal-strength group switching
/*! Builds the standalone Hermite integrator with the types of sample/Hermite/hermite.cxx,
    places hierarchical systems and checks the membership decision of adjustGroups:
      - tidal gate: a candidate merges above the boundary R_c and splits below it (single-binary
        triple and binary-binary quadruple, N_s dependence);
      - formation and break are complementary: the same membership from either start;
      - the distance rule is unchanged; penetrating (orbit-crossing) candidates are gated as
        well; LogH groups keep the legacy rule;
      - the decision is even under velocity reversal;
      - a partner that did not step in the current block is represented by its predicted state;
      - the tidal gate alone decides hierarchical candidates; the slowdown (kappa) rule keeps
        governing pair formation and plain binaries (out of the gate's scope);
      - the gate is evaluated per tree node: the root tide uses each side's own (root) orbit, and
        inner levels are checked against their own perturbers on the break side;
      - the boundary and its step-scale factor;
      - (S12) the round-off floor of the AR step controller: a near-parabolic triple that makes the unmodified
        controller abort with "adaptive ds below time resolution" completes, the pericentre amplification
        8 eps |x|/r_p exceeds the tolerance, the floor matches its definition with the slowdown off
        and on, and stays far below the tolerance for a wide hierarchy.
    The section numbers are those of the test campaign; S6 (transition audit) and S11 (duplicate of S3)
    were removed together with the diagnostics.
 */
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cstdio>
#include <cassert>
#include <vector>
#include <algorithm>
#include <cmath>
#define ASSERT(expr) assert(expr)
#define DATADUMP(x) abort()

#include "Common/io.h"
#include "AR/symplectic_integrator.h"
#include "Hermite/hermite_integrator.h"
#include "../Hermite/particle.h"
#include "../Hermite/hermite_perturber.h"
#include "../Hermite/ar_interaction.h"
#include "../Hermite/hermite_interaction.h"
#include "../Hermite/hermite_information.h"

using namespace H4;

typedef HermiteIntegrator<Particle, Particle, HermitePerturber, Neighbor<Particle>, HermiteInteraction, ARInteraction, HermiteInformation> H4Int;

//! magnitude of a Float and relative closeness (std::abs / std::cos have no mpfr::mpreal overload)
static Float mag(const Float& _x) { return (_x<Float(0.0)) ? -_x : _x; }
static bool closeTo(const Float& _a, const Float& _b, const Float& _rtol) { return mag(_a-_b) < _rtol*mag(_b); }

static int n_pass = 0;
static int n_fail = 0;
#define CHECK(cond, msg) do { if (cond) n_pass++; else { n_fail++; std::cerr<<"FAIL: "<<msg<<"  ("<<#cond<<")  line "<<__LINE__<<std::endl; } } while (0)

//! one standalone Hermite system with the managers, as in sample/Hermite/hermite.cxx
struct H4System {
    HermiteManager<HermiteInteraction> manager;
    AR::TimeTransformedSymplecticManager<ARInteraction> ar_manager;
    H4Int h4;

    H4System() {
        h4.manager = &manager;
        h4.ar_manager = &ar_manager;
    }

    //! build the system: particles, group radius, initial groups (flat member list with offsets)
    /*! mode 0: legacy rule; mode 1: tidal gate on. ns: substeps per orbit.
        slowdown_timescale_max: cap of the slowdown timescale; it must be set before the groups are built (they take their slowdown state here). */
    void init(const std::vector<Particle>& ptcl, const Float r_group,
              const std::vector<int>& members, const std::vector<int>& offsets,
              const int mode, const Float ns, const int g_func,
              const Float slowdown_timescale_max=1.0e10) {
        const int n = ptcl.size();
        manager.step.eta_4th = 0.1;
        manager.step.eta_2nd = 0.001;
        manager.step.setDtRange(0.25, 38);
        manager.interaction.eps_sq = 0.0;
        manager.interaction.gravitational_constant = 1.0;
        ar_manager.interaction.eps_sq = 0.0;
        ar_manager.interaction.gravitational_constant = 1.0;
        ar_manager.time_step_min = manager.step.getDtMin();
        ar_manager.time_error_max = 0.25*ar_manager.time_step_min;
        ar_manager.energy_error_relative_max = 1e-10;
        ar_manager.slowdown_pert_ratio_ref = 1e-6;
        ar_manager.slowdown_timescale_max = slowdown_timescale_max;
        ar_manager.step_count_max = 1000000;
        ar_manager.step.initialSymplecticCofficients(-6);
        ar_manager.ds_scale = 32.0/ns;
#ifdef AR_G_FUNC
        ar_manager.g_func = g_func;
        manager.group_switch_mode = mode;
#else
        (void)mode; (void)g_func;
#endif
        h4.particles.setMode(COMM::ListMode::local);
        h4.particles.reserveMem(n);
        for (int i=0; i<n; i++) h4.particles.addMember(ptcl[i]);
        for (int i=0; i<n; i++) h4.particles[i].id = i+1;   // group c.m. carry negative ids; equal ids are skipped as self-interaction
        Float m_ave = 0.0;
        for (int i=0; i<n; i++) m_ave += ptcl[i].mass;
        m_ave /= n;
        Float r_neighbor_ave = 0.0;
        for (int i=0; i<n; i++) {
            h4.particles[i].setRGroupAndNeighbor(r_group, 2.0, m_ave);
            r_neighbor_ave += h4.particles[i].getRNeighbor();
        }
        manager.step.calcAcc0OffsetSq(m_ave, r_neighbor_ave/n, 1.0);
        h4.step = manager.step;
        h4.groups.setMode(COMM::ListMode::local);
        h4.groups.reserveMem(n);
        h4.reserveIntegratorMem();
        h4.initialSystemSingle(0.0);
        if (!offsets.empty()) h4.addGroups(members.data(), offsets.data(), int(offsets.size())-1);
        h4.initialIntegration();
        h4.calcEnergySlowDown(true);
    }

    //! one group adjustment followed by the re-initialization (as the driver does)
    void adjust(const bool start_flag) {
        h4.adjustGroups(start_flag);
        h4.initialIntegration();
    }

    //! sorted member numbers of the active groups
    std::vector<int> sizes() const {
        std::vector<int> s;
        for (int i=0; i<h4.getNGroup(); i++) s.push_back(h4.groups[h4.getGroupIndexSorted(i)].particles.getSize());
        std::sort(s.begin(), s.end());
        return s;
    }

    //! largest distance criterion among the particles (the r_crit of a pair)
    Float rCrit() const {
        Float rc = 0.0;
        for (int i=0; i<h4.particles.getSize(); i++) rc = std::max(rc, h4.particles[i].getRGroup());
        return rc;
    }
};

static void setOrbit(COMM::Binary& _bin, const Float m1, const Float m2, const Float a, const Float e) {
    _bin.semi = a;
    _bin.ecc = e;
    _bin.incline = 0.0;
    _bin.rot_horizon = 0.0;
    _bin.rot_self = 0.0;
    _bin.m1 = m1;
    _bin.m2 = m2;
}

//! hierarchical triple: inner binary (m1, m2; a_in, e_in) and a third body m3 on (a_out, e_out); coplanar, prograde
static std::vector<Particle> makeTriple(const Float m1, const Float m2, const Float a_in, const Float e_in,
                                        const Float m3, const Float a_out, const Float e_out,
                                        const Float ecca_out, const Float ecca_in = COMM::PI) {
    Particle b1, b2, c12, c3;
    COMM::Binary bin;
    setOrbit(bin, m1, m2, a_in, e_in);
    COMM::Binary::orbitToParticle(b1, b2, bin, ecca_in, 1.0);
    setOrbit(bin, m1+m2, m3, a_out, e_out);
    COMM::Binary::orbitToParticle(c12, c3, bin, ecca_out, 1.0);
    for (int k=0; k<3; k++) {
        b1.pos[k] += c12.pos[k];
        b2.pos[k] += c12.pos[k];
        b1.vel[k] += c12.vel[k];
        b2.vel[k] += c12.vel[k];
    }
    std::vector<Particle> p(3);
    p[0] = b1;
    p[1] = b2;
    p[2] = c3;
    return p;
}

//! binary-binary quadruple: two copies of the binary (0.9, 0.1; a_in, e_in) on (a_out, e_out); coplanar, prograde
static std::vector<Particle> makeQuad(const Float a_in, const Float e_in, const Float a_out, const Float e_out, const Float ecca_out) {
    Particle a1, a2, b1, b2, c12, c34;
    COMM::Binary bin;
    setOrbit(bin, 0.9, 0.1, a_in, e_in);
    COMM::Binary::orbitToParticle(a1, a2, bin, COMM::PI, 1.0);
    COMM::Binary::orbitToParticle(b1, b2, bin, COMM::PI, 1.0);
    setOrbit(bin, 1.0, 1.0, a_out, e_out);
    COMM::Binary::orbitToParticle(c12, c34, bin, ecca_out, 1.0);
    for (int k=0; k<3; k++) {
        a1.pos[k] += c12.pos[k];
        a2.pos[k] += c12.pos[k];
        a1.vel[k] += c12.vel[k];
        a2.vel[k] += c12.vel[k];
        b1.pos[k] += c34.pos[k];
        b2.pos[k] += c34.pos[k];
        b1.vel[k] += c34.vel[k];
        b2.vel[k] += c34.vel[k];
    }
    std::vector<Particle> p(4);
    p[0] = a1;
    p[1] = a2;
    p[2] = b1;
    p[3] = b2;
    return p;
}

static std::vector<Particle> reversed(const std::vector<Particle>& p) {
    std::vector<Particle> q(p);
    for (size_t i=0; i<q.size(); i++)
        for (int k=0; k<3; k++) q[i].vel[k] = -q[i].vel[k];
    return q;
}

static std::string str(const std::vector<int>& v) {
    std::ostringstream s;
    for (size_t i=0; i<v.size(); i++) s<<v[i]<<(i+1<v.size()?"+":"");
    return s.str();
}

static bool same(const std::vector<int>& a, const std::vector<int>& b) { return a==b; }

//! membership after one adjustment of the triple (0.5, 0.5; a_in, e_in) + 1.0 on a circular orbit a_out
static std::vector<int> runTriple(const std::vector<Particle>& p, const Float r_group, const bool one_group,
                                  const int mode, const Float ns, const int g_func=1) {
    H4System sys;
    std::vector<int> members, offsets;
    if (one_group) { members = {0,1,2}; offsets = {0,3}; }
    else { members = {0,1}; offsets = {0,2}; }
    sys.init(p, r_group, members, offsets, mode, ns, g_func);
    sys.adjust(true);
    return sys.sizes();
}

static std::vector<int> runQuad(const std::vector<Particle>& p, const Float r_group, const bool one_group,
                                const int mode, const Float ns, const int g_func=1) {
    H4System sys;
    std::vector<int> members, offsets;
    if (one_group) { members = {0,1,2,3}; offsets = {0,4}; }
    else { members = {0,1,2,3}; offsets = {0,2,4}; }
    sys.init(p, r_group, members, offsets, mode, ns, g_func);
    sys.adjust(true);
    return sys.sizes();
}
//! put an inner system and an outer body on a Kepler orbit about their common centre of mass (coplanar, prograde); appends the outer body
static void addOrbit(std::vector<Particle>& inner, const Float m_outer, const Float a, const Float e, const Float ecca) {
    Particle cin, cout;
    Float m_in = 0.0;
    for (size_t i=0; i<inner.size(); i++) m_in += inner[i].mass;
    COMM::Binary bin;
    setOrbit(bin, m_in, m_outer, a, e);
    COMM::Binary::orbitToParticle(cin, cout, bin, ecca, 1.0);
    for (size_t i=0; i<inner.size(); i++)
        for (int k=0; k<3; k++) {
            inner[i].pos[k] += cin.pos[k];
            inner[i].vel[k] += cin.vel[k];
        }
    inner.push_back(cout);
}

//! membership after one start adjustment of a system given as initial groups (flat member list with offsets)
static std::vector<int> runGroups(const std::vector<Particle>& p, const Float r_group,
                                  const std::vector<int>& members, const std::vector<int>& offsets,
                                  const int mode, const Float ns) {
    H4System sys;
    sys.init(p, r_group, members, offsets, mode, ns, 1);
    sys.adjust(true);
    return sys.sizes();
}

int main() {
#ifdef USE_MPFRC
    setMPFRPrec(30);   // as the hermite.mpfrc driver does by default
#endif
#ifdef AR_G_FUNC
#if defined(AR_G_FUNC_BTLOGH)
    std::cout<<"group_switch_test: BTLogH build (AR_G_FUNC_BTLOGH)\n";
#else
    std::cout<<"group_switch_test: AR_G_FUNC build\n";
#endif
#else
    std::cout<<"group_switch_test: plain build (no AR_G_FUNC): the tidal gate is inert, the mode-1 checks below are not meaningful\n";
#endif
    const Float a_in = 1.0e-3;
    const Float e_in = 0.9;             // r_apo,in = 1.9e-3

    // ---------- S1: single-binary triple fully inside r_crit (legacy groups it regardless of perturbation) ----------
    {
        // R = (r_apo/a_out)^3: a_out = 0.04 -> 1.07e-4 (above R_c = 3e-7); a_out = 0.30 -> 2.5e-7 (just below)
        std::vector<Particle> p_hi = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.04, 0.0, COMM::PI);
        std::vector<Particle> p_lo = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.30, 0.0, COMM::PI);
        const std::vector<int> merged = {3}, split = {2};
        CHECK(same(runTriple(p_hi, 0.05, true,  0, 32), merged), "S1 hi R, mode 0, triple start: legacy keeps the triple");
        CHECK(same(runTriple(p_hi, 0.05, false, 0, 32), merged), "S1 hi R, mode 0, binary+single start: legacy merges");
        CHECK(same(runTriple(p_hi, 0.05, true,  1, 32), merged), "S1 hi R, mode 1, triple start: above R_c stays merged");
        CHECK(same(runTriple(p_hi, 0.05, false, 1, 32), merged), "S1 hi R, mode 1, binary+single start: above R_c merges");
        CHECK(same(runTriple(p_lo, 0.30, true,  0, 32), merged), "S1 lo R, mode 0, triple start: legacy keeps the triple");
        CHECK(same(runTriple(p_lo, 0.30, false, 0, 32), merged), "S1 lo R, mode 0, binary+single start: legacy merges");
        CHECK(same(runTriple(p_lo, 0.30, true,  1, 32), split),   "S1 lo R, mode 1, triple start: below R_c splits");
        CHECK(same(runTriple(p_lo, 0.30, false, 1, 32), split),   "S1 lo R, mode 1, binary+single start: below R_c stays apart");
        // bracket of the single-binary boundary: R_c = 3e-7 <-> a_out = 0.284 (m3 = M12)
        std::vector<Particle> p_b1 = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.25, 0.0, COMM::PI);  // R = 4.4e-7
        std::vector<Particle> p_b2 = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.32, 0.0, COMM::PI);  // R = 2.1e-7
        CHECK(same(runTriple(p_b1, 0.25, true,  1, 32), merged), "S1 bracket: R = 4.4e-7 merges");
        CHECK(same(runTriple(p_b1, 0.25, false, 1, 32), merged), "S1 bracket: R = 4.4e-7 merges (formation side)");
        CHECK(same(runTriple(p_b2, 0.32, true,  1, 32), split),   "S1 bracket: R = 2.1e-7 splits");
        CHECK(same(runTriple(p_b2, 0.32, false, 1, 32), split),   "S1 bracket: R = 2.1e-7 stays apart (formation side)");
        // the boundary falls with N_s by one scale factor, (32/128)^4 = 1/256 of the base (the BTLogH error
        // is set by the substep number while the H4 error is not): at N_s = 128 the bracket R = 2.1e-7
        // merges, and only a deep-sub-boundary R = 2.5e-10 (a ten times tighter inner binary) still splits
        std::vector<Particle> p_deep = makeTriple(0.5, 0.5, 1.0e-4, e_in, 1.0, 0.30, 0.0, COMM::PI);  // R = (1.9e-4/0.30)^3 = 2.5e-10
        CHECK(same(runTriple(p_b2, 0.32, true,  1, 128), merged), "S1 N_s = 128: R = 2.1e-7 merges (boundary 3e-7*(32/128)^4)");
        CHECK(same(runTriple(p_b2, 0.32, false, 1, 128), merged), "S1 N_s = 128: R = 2.1e-7 merges (formation side)");
        CHECK(same(runTriple(p_deep, 0.30, true,  1, 128), split),  "S1 N_s = 128: R = 2.5e-10 still splits");
        CHECK(same(runTriple(p_deep, 0.30, true,  1, 32),  split),  "S1 N_s = 32: R = 2.5e-10 splits");
        // LogH groups keep the legacy rule
        CHECK(same(runTriple(p_lo, 0.30, true,  1, 32, 0), merged), "S1 LogH groups (g_func 0): mode 1 is inert, legacy keeps the triple");
    }

    // ---------- S2: binary-binary quadruple, typing and N_s dependence ----------
    {
        // R = (r_apo/a_out)^3 with M34 = M12: the boundary is the production scan value 3e-6 at N_s = 32
        // (the paper value 1.6e-3 belongs to the paper-cap regime); the scaled boundaries are
        // 1.9e-7 at N_s = 64 and 1.2e-8 at 128. Cells: 0.010 -> 6.9e-3, 0.088 -> 1.0e-5,
        // 0.190 -> 1.0e-6, 0.410 -> 1.0e-7
        const std::vector<int> merged = {4}, split = {2,2};
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.010, 0.0, COMM::PI), 0.010, true,  1, 32), merged), "S2 B-B R = 6.9e-3, N_s 32: merges");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.010, 0.0, COMM::PI), 0.010, false, 1, 32), merged), "S2 B-B R = 6.9e-3, N_s 32: merges (two binaries start)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.088, 0.0, COMM::PI), 0.088, true,  1, 32), merged), "S2 B-B R = 1.0e-5, N_s 32: merges (above 3e-6)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, true,  1, 32), split),   "S2 B-B R = 1.0e-6, N_s 32: splits (below 3e-6)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, false, 1, 32), split),   "S2 B-B R = 1.0e-6, N_s 32: stays apart (two binaries start)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, true,  1, 64),  merged), "S2 B-B R = 1.0e-6, N_s 64: merges (above 1.9e-7)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.410, 0.0, COMM::PI), 0.410, true,  1, 32),  split),  "S2 B-B R = 1.0e-7, N_s 32: splits");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.410, 0.0, COMM::PI), 0.410, true,  1, 64),  split),  "S2 B-B R = 1.0e-7, N_s 64: splits (below 1.9e-7)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.410, 0.0, COMM::PI), 0.410, true,  1, 128), merged), "S2 B-B R = 1.0e-7, N_s 128: merges (above 1.2e-8)");
        // same geometry as a single-binary triple at N_s = 32: merges (typing)
        CHECK(same(runTriple(makeTriple(0.9, 0.1, a_in, e_in, 1.0, 0.030, 0.0, COMM::PI), 0.030, true, 1, 32), std::vector<int>{3}), "S2 same tide as a triple at N_s 32: merges (single-binary boundary)");
        // legacy merges all of them
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, true, 0, 32), merged), "S2 B-B R = 1.0e-6, N_s 32, mode 0: legacy merges");
    }

    // ---------- S3: penetrating (orbit-crossing) candidates are gated as well ----------
    {
        // e_out = 0.9, r_peri = 4e-3 = 2.1 r_apo (orbit crossing): R = (1.9e-3/4e-3)^3 = 0.107, far above R_c
        std::vector<Particle> p_pen = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.04, 0.9, 0.0);
        CHECK(same(runTriple(p_pen, 0.05, true,  1, 32), std::vector<int>{3}), "S3 crossing, auto: R = 0.107 merges");
        CHECK(same(runTriple(p_pen, 0.05, false, 1, 32), std::vector<int>{3}), "S3 crossing, auto: merges (formation side)");
        CHECK(same(runTriple(p_pen, 0.05, true,  0, 32), std::vector<int>{3}), "S3 crossing, mode 0: legacy keeps the triple");
        // the gate is evaluated on the crossing candidate: with a boundary above its R the merge is vetoed
        {
            H4System sys;
            std::vector<int> members = {0,1,2}, offsets = {0,3};
            sys.init(p_pen, 0.05, members, offsets, 1, 32, 1);
            sys.manager.group_switch_rc_sb = 1.0;
            sys.adjust(true);
            CHECK(same(sys.sizes(), std::vector<int>{2}), "S3 crossing with R_c above its R: the gate vetoes the merge, the triple splits");
        }
        // a light perturber (m3 = 1e-7) on the same crossing orbit: R = 1.1e-8 below R_c: stays split
        std::vector<Particle> p_light = makeTriple(0.5, 0.5, a_in, e_in, 1.0e-7, 0.04, 0.9, 0.0);
        CHECK(same(runTriple(p_light, 0.05, true,  1, 32), std::vector<int>{2}), "S3 crossing with a light perturber (R = 1.1e-8): splits");
        CHECK(same(runTriple(p_light, 0.05, false, 1, 32), std::vector<int>{2}), "S3 crossing with a light perturber: stays apart (formation side)");
        CHECK(same(runTriple(p_light, 0.05, true,  0, 32), std::vector<int>{3}), "S3 crossing with a light perturber, mode 0: legacy keeps the triple");
        // r_peri = 1e-2 = 5.3 r_apo: hierarchical
        std::vector<Particle> p_hier = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.10, 0.9, 0.0);
        CHECK(same(runTriple(p_hier, 0.05, true,  1, 32), std::vector<int>{3}), "S3 hierarchical (r_peri = 5.3 r_apo), auto: R = 6.9e-3 merges");
    }

    // ---------- S4: distance rule unchanged, formation and break complementary over the outer orbit ----------
    {
        // e_out = 0.9, r_peri = 2e-2 (hierarchical), r_apo = 0.38; r_crit = 1.145 x 0.05 = 0.0572 (mass-scaled r_group of m3)
        const Float a_out = 0.2;
        const Float e_out = 0.9;
        const Float r_group = 0.05;
        const Float EList[] = {0.0, 0.3, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0};
        for (int i=0; i<8; i++) {
            const Float E = EList[i];
            std::vector<Particle> p = makeTriple(0.5, 0.5, a_in, e_in, 1.0, a_out, e_out, E);
            // reference r_crit from the system itself
            Float rc = 0.0;
            {
                H4System sys;
                std::vector<int> members, offsets;
                sys.init(p, r_group, members, offsets, 0, 32, 1);
                rc = sys.rCrit();
            }
            const Float d = a_out*(1.0-e_out*cos(E));
            const bool inside = (d < rc);
            const std::vector<int> expect = inside ? std::vector<int>{3} : std::vector<int>{2};
            std::vector<int> s_break = runTriple(p, r_group, true,  1, 32);   // triple start: break side
            std::vector<int> s_form  = runTriple(p, r_group, false, 1, 32);   // binary+single start: formation side
            std::vector<int> s_leg   = runTriple(p, r_group, true,  0, 32);   // legacy
            std::ostringstream msg;
            msg<<"S4 E = "<<E<<" d = "<<d<<" r_crit = "<<rc<<" (R = 8.6e-4, above the boundary)";
            CHECK(same(s_break, expect), msg.str()+": break side "+str(s_break));
            CHECK(same(s_form, expect),  msg.str()+": formation side "+str(s_form));
            CHECK(same(s_leg, expect),   msg.str()+": legacy "+str(s_leg));
            // below the boundary (a_out = 3: R = 2.5e-10): mode 1 never merges, from either start, wherever the pair is
            std::vector<Particle> q = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 3.0, e_out, E);
            const Float rg2 = 0.5;
            Float rc2 = 0.0;
            {
                H4System sys;
                std::vector<int> members, offsets;
                sys.init(q, rg2, members, offsets, 0, 32, 1);
                rc2 = sys.rCrit();
            }
            const Float d2 = 3.0*(1.0-e_out*cos(E));
            std::ostringstream msg2;
            msg2<<"S4 below the boundary, E = "<<E<<" d = "<<d2<<" r_crit = "<<rc2;
            CHECK(same(runTriple(q, rg2, true,  1, 32), std::vector<int>{2}), msg2.str()+": triple start splits "+str(runTriple(q, rg2, true, 1, 32)));
            CHECK(same(runTriple(q, rg2, false, 1, 32), std::vector<int>{2}), msg2.str()+": binary+single stays apart");
            CHECK(same(runTriple(q, rg2, true,  0, 32), (d2<rc2 ? std::vector<int>{3} : std::vector<int>{2})), msg2.str()+": legacy merges inside r_crit");
        }
    }

    // ---------- S5: the decision is even under velocity reversal ----------
    {
        const Float EList[] = {0.6, 0.8};
        for (int i=0; i<2; i++) {
            std::vector<Particle> p = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.2, 0.9, EList[i]);
            std::vector<Particle> q = reversed(p);
            std::ostringstream msg;
            msg<<"S5 E = "<<EList[i];
            CHECK(same(runTriple(p, 0.05, true, 1, 32), runTriple(q, 0.05, true, 1, 32)), msg.str()+": break side, velocities reversed");
            CHECK(same(runTriple(p, 0.05, false, 1, 32), runTriple(q, 0.05, false, 1, 32)), msg.str()+": formation side, velocities reversed");
        }
        std::vector<Particle> p = makeQuad(a_in, e_in, 0.017, 0.0, COMM::PI);
        CHECK(same(runQuad(p, 0.017, true, 1, 32), runQuad(reversed(p), 0.017, true, 1, 32)), "S5 quadruple, velocities reversed");
    }

    // ---------- S7: a partner that did not step in this block is represented by its predicted state ----------
    {
        // binary + single inside r_crit, above (a_out = 0.04) and below (a_out = 0.3) the boundary; the binary group's
        // c.m. time is set before the current time, as for a group that was not corrected in this block step
        std::vector<Particle> p_hi = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.04, 0.0, COMM::PI);
        std::vector<Particle> p_lo = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.30, 0.0, COMM::PI);
        const std::vector<std::pair<std::vector<Particle>,Float> > cases = {std::make_pair(p_hi, 0.05), std::make_pair(p_lo, 0.30)};
        const std::vector<int> expect[] = {std::vector<int>{3}, std::vector<int>{2}};
        for (int c=0; c<2; c++) {
            H4System sys;
            std::vector<int> members = {0,1}, offsets = {0,2};
            sys.init(cases[c].first, cases[c].second, members, offsets, 1, 32, 1);
            sys.h4.groups[0].particles.cm.time = -1.0;
            sys.adjust(true);
            std::ostringstream msg;
            msg<<"S7 inactive group partner, case "<<c<<": "<<str(sys.sizes());
            CHECK(same(sys.sizes(), expect[c]), msg.str());
        }
        // the same with the single as the partner that did not step (binary group active, single not)
        {
            H4System sys;
            std::vector<int> members = {0,1}, offsets = {0,2};
            sys.init(p_hi, 0.05, members, offsets, 1, 32, 1);
            sys.h4.particles[2].time = -1.0;
            sys.adjust(true);
            CHECK(same(sys.sizes(), std::vector<int>{3}), "S7 inactive single partner: above the boundary merges");
        }
    }

    // ---------- S8: the gate alone decides hierarchical roots; the slowdown rule governs pairing ----------
    {
        // triple with a wide eccentric outer orbit (pericenter 0.02 inside r_crit, apocenter outside) and a distant
        // perturber; Pi_in of the root pair at pericenter = 1.25e5, Pi_out = M/0.5^3 = 32 (kappa fails) or 2 (passes).
        // The root is in the gate's scope (bound inner binary, bound outer orbit, R = 8.6e-4 far above R_c): mode 1
        // keeps the triple in both cases -- the kappa rule is not consulted there.
        std::vector<Particle> p0 = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.2, 0.9, 0.0);
        for (int c=0; c<2; c++) {
            std::vector<Particle> p = p0;
            Particle pert;
            pert.mass = (c==0 ? 4.0 : 0.25);
            pert.pos[0] = 0.5;
            p.push_back(pert);
            std::vector<int> s0, s1, f0, f1;
            {
                H4System sys;
                std::vector<int> members = {0,1,2}, offsets = {0,3};
                sys.init(p, 0.05, members, offsets, 0, 32, 1);
                sys.adjust(true);
                sys.adjust(false);
                s0 = sys.sizes();
            }
            {
                H4System sys;
                std::vector<int> members = {0,1,2}, offsets = {0,3};
                sys.init(p, 0.05, members, offsets, 1, 32, 1);
                sys.adjust(true);
                sys.adjust(false);
                s1 = sys.sizes();
            }
            f0 = runGroups(p, 0.05, std::vector<int>{0,1}, std::vector<int>{0,2}, 0, 32);
            f1 = runGroups(p, 0.05, std::vector<int>{0,1}, std::vector<int>{0,2}, 1, 32);
            std::ostringstream msg;
            msg<<"S8 hierarchical root, perturber case "<<c<<" (0: kappa fails, 1: passes)";
            CHECK(same(s0, std::vector<int>{3}), msg.str()+": legacy keeps the triple on distance alone "+str(s0));
            CHECK(same(s1, std::vector<int>{3}), msg.str()+": mode 1 keeps it, the gate decides its scope "+str(s1));
            CHECK(same(f0, (c==0 ? std::vector<int>{2} : std::vector<int>{3})), msg.str()+": legacy formation "+str(f0));
            CHECK(same(f1, std::vector<int>{3}), msg.str()+": mode 1 formation, the gate decides "+str(f1));
        }
        // two singles on the same wide orbit (no bound side: out of the gate's scope): the kappa rule governs
        // the pairing in both modes -- the strong perturber (case 0) vetoes it, the weak one (case 1) allows it
        for (int c=0; c<2; c++) {
            Particle q1, q2;
            COMM::Binary bin;
            setOrbit(bin, 1.0, 1.0, 0.2, 0.9);
            COMM::Binary::orbitToParticle(q1, q2, bin, 0.0, 1.0);   // at pericenter: dr = 0.02 inside r_crit
            Particle pert;
            pert.mass = (c==0 ? 4.0 : 0.25);
            pert.pos[0] = 0.5;
            std::vector<Particle> p;
            p.push_back(q1);
            p.push_back(q2);
            p.push_back(pert);
            const std::vector<int> expect = (c==0) ? std::vector<int>() : std::vector<int>{2};
            std::ostringstream msg;
            msg<<"S8 pairing of singles, perturber case "<<c<<" (kappa "<<(c==0?"fails":"passes")<<")";
            CHECK(same(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 0, 32), expect), msg.str()+": legacy "+str(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 0, 32)));
            CHECK(same(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 1, 32), expect), msg.str()+": mode 1, same decision (out of the gate's scope)");
        }
    }

    // ---------- S9: per-level evaluation -- the root tide uses the subtree's own orbit; inner levels are checked on their own ----------
    {
        std::vector<Particle> p;
        COMM::Binary bin;
        setOrbit(bin, 0.5, 0.5, a_in, e_in);
        Particle a1, a2;
        COMM::Binary::orbitToParticle(a1, a2, bin, COMM::PI, 1.0);
        p.push_back(a1);
        p.push_back(a2);
        addOrbit(p, 0.5, 0.02, 0.0, COMM::PI);   // ((a,b),c): outer apocentre 0.02
        addOrbit(p, 2.0, 0.10, 0.0, COMM::PI);   // ((a,b),c)+d: r_peri = 0.1 > 3 x 0.02
        // root tide on the subtree's own (outer) orbit: R = (2/1.5)(0.02/0.1)^3 = 1.1e-2, far above the
        // higher-order (binary-binary) boundary 3e-6; the inner level holds on its own:
        // R = (0.5/1.0)(1.9e-3/0.02)^3 = 4.3e-4 above the single-binary boundary 3e-7 -- merges at every N_s
        const std::vector<int> merged = {4}, apart = {3};
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2,3}, std::vector<int>{0,4}, 1, 32), merged), "S9 ((a,b),c)+d at N_s 32: the root tide on the subtree's own orbit merges");
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2,3}, std::vector<int>{0,4}, 1, 128), merged), "S9 ((a,b),c)+d at N_s 128: merges");
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 1, 128), merged), "S9 triple + single start at N_s 128: merges");
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 1, 32), merged), "S9 triple + single start at N_s 32: the subtree's own orbit (not its innermost) sets the tide");
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 0, 32), merged), "S9 triple + single start at N_s 32, legacy: merges");
        // an inner level that fails on its own: a light companion (0.02) at 0.095 around the inner binary
        // gives R = (0.02/1.0)(1.9e-3/0.09025)^3 = 1.9e-7, below the single-binary boundary, while the
        // root tide (0.005/1.02)(0.09975/0.070)^3 = 0.014 is far above the higher-order boundary -- the
        // root alone would keep the group. The per-node check fires on the middle level; the break peels
        // one tree level per adjust (the surviving branch stays a group): first d leaves, then c, and
        // the binary survives. Nothing re-merges (the tides of c and d on the binary are 1.9e-7 and
        // 1.0e-7, both below the boundary)
        std::vector<Particle> q;
        Particle b1, b2;
        COMM::Binary::orbitToParticle(b1, b2, bin, COMM::PI, 1.0);
        q.push_back(b1);
        q.push_back(b2);
        addOrbit(q, 0.02, 0.095, 0.05, COMM::PI);   // c: apocentre 0.09975, pericentre 0.09025
        addOrbit(q, 0.005, 0.07, 0.0, 0.0);         // d: circular at 0.07 (the root pair pericentre)
        {
            H4System sys;
            sys.init(q, 0.1, std::vector<int>{0,1,2,3}, std::vector<int>{0,4}, 1, 32, 1);
            sys.adjust(true);
            CHECK(same(sys.sizes(), std::vector<int>{3}), "S9 inner level below its own boundary: the group peels one level per adjust (d leaves although the root tide holds)");
            sys.adjust(false);
            CHECK(same(sys.sizes(), std::vector<int>{2}), "S9 second adjust: the middle level peels (c leaves), the binary survives");
        }
    }

    // ---------- S10: the boundary and its step-scale factor ----------
    {
        H4System sys;
#ifdef AR_G_FUNC
        const Float tol = 1.0e-6;
        Float rc;
        rc = sys.manager.groupSwitchRc(0, 32);    CHECK(closeTo(rc, 3.0e-7, tol), "S10 single-binary base at N_s 32 (paper)");
        rc = sys.manager.groupSwitchRc(0, 64);    CHECK(closeTo(rc, 1.875e-8, tol), "S10 single-binary at 64: R_c scales by (32/64)^4");
        rc = sys.manager.groupSwitchRc(0, 128);   CHECK(closeTo(rc, 1.171875e-9, tol), "S10 single-binary at 128: R_c scales by (32/128)^4");
        rc = sys.manager.groupSwitchRc(0, 16);    CHECK(closeTo(rc, 4.8e-6, tol), "S10 single-binary at 16: coarser steps raise R_c");
        rc = sys.manager.groupSwitchRc(0, 48);    CHECK(closeTo(rc, 5.9259e-8, 1.0e-3), "S10 single-binary at 48: continuous in N_s");
        rc = sys.manager.groupSwitchRc(1, 32);    CHECK(closeTo(rc, 3.0e-6, tol), "S10 binary-binary base at N_s 32 (production scan)");
        rc = sys.manager.groupSwitchRc(1, 64);    CHECK(closeTo(rc, 1.875e-7, tol), "S10 binary-binary at 64: R_c scales by (32/64)^4");
        rc = sys.manager.groupSwitchRc(1, 128);   CHECK(closeTo(rc, 1.171875e-8, tol), "S10 binary-binary at 128: R_c scales by (32/128)^4");
        rc = sys.manager.groupSwitchRc(1, 16);    CHECK(closeTo(rc, 4.8e-5, tol), "S10 binary-binary at 16: coarser steps raise R_c");
        rc = sys.manager.groupSwitchRc(1, 96);    CHECK(closeTo(rc, 3.7037e-8, 1.0e-3), "S10 binary-binary at 96: continuous in N_s");
        rc = sys.manager.groupSwitchRc(2, 32);    CHECK(closeTo(rc, 3.0e-6, tol), "S10 higher-order uses the binary-binary boundary");
        CHECK(closeTo(sys.manager.groupSwitchRc(1, Float(32.0)), 3.0e-6, tol), "S10 at the production N_s (ds_scale 1) the boundary is exactly the base");
        // a zero slope removes the resolution dependence
        sys.manager.group_switch_rc_slope = 0.0;
        CHECK(closeTo(sys.manager.groupSwitchRc(1, 128), 3.0e-6, tol), "S10 slope 0: binary-binary resolution independent");
        CHECK(closeTo(sys.manager.groupSwitchRc(0, 128), 3.0e-7, tol), "S10 slope 0: single-binary resolution independent");
        sys.manager.group_switch_rc_slope = 4.0;
#else
        (void)sys;
#endif
    }

    // ---------- S12: round-off floor of the AR step controller ----------
    {
        // near-parabolic inner binary (a = 3.31e-5, e = 0.999982, r_p = 6e-10, P = 1.9e-5) with a 0.004 companion
        // on (7.7e-4, 0.5): the pair sits 4e-4 ... 1e-3 from the group origin, so its separation carries
        // eps*|x|/r ~ 1e-10 ... 4e-10 of rounding -- the cluster "adaptive ds below time resolution" signature.
        // slowdown disabled (kappa_root = 1): the mechanism does not involve the slowdown.
        const Float a_np = 3.3137e-5;
        const Float e_np = 0.999982;
        const Float t_end = 1.0e-4;          // ~5 inner periods
        int n_done = 0;
        Float err_max = 0.0;
        // companion phases pi/2 and 3pi/4 (k = 2, 3): the unmodified controller aborts here with
        // "adaptive ds below time resolution" within this call; k = 0, 1 are controls
        for (int k=0; k<4; k++) {
            H4System sys;
            const Float ecca_out = 0.5*COMM::PI*k;
            const Float ecca_in  = COMM::PI;
            std::vector<Particle> p = makeTriple(0.002, 0.002, a_np, e_np, 0.004, 7.7e-4, 0.5, ecca_out, ecca_in);
            sys.init(p, 1.0e-2, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 0, 32, 1, 1.0e-6);
            auto& g = sys.h4.groups[0];
            const Float e_ref = mag(g.getEtotSlowDownRef());
            g.integrateToTime(t_end);
            const Float err = mag(g.getEnergyErrorSlowDown())/e_ref;
            std::ostringstream msg;
            msg<<"S12 near-parabolic triple, phase "<<k;
            CHECK(mag(g.getTime()-t_end)<1.0e-12, msg.str()+": reaches the end time");
            CHECK(err<1.0e-5, msg.str()+": sd-energy error "+std::to_string(double(err))+" < 1e-5");
            if (mag(g.getTime()-t_end)<1.0e-12) n_done++;
            if (err>err_max) err_max = err;

            // the floor against an independent evaluation of its definition
            const Float escale = std::max(mag(g.getEtotSlowDownRef()), mag(g.getEpotSlowDown()));
            const Float sd_scale = (g.getEpot()!=Float(0.0)) ? g.getEpotSlowDown()/g.getEpot() : Float(1.0);
            Float amp = 0.0;
            for (int i=0; i<3; i++)
                for (int j=i+1; j<3; j++) {
                    Float r2 = 0.0, xi2 = 0.0, xj2 = 0.0;
                    for (int c=0; c<3; c++) {
                        const Float d = g.particles[j].pos[c]-g.particles[i].pos[c];
                        r2 += d*d; xi2 += g.particles[i].pos[c]*g.particles[i].pos[c]; xj2 += g.particles[j].pos[c]*g.particles[j].pos[c];
                    }
                    const Float u_sd = g.particles[i].mass*g.particles[j].mass/sqrt(r2)*sd_scale;
                    amp = std::max(amp, (u_sd/escale)*(sqrt(xi2)+sqrt(xj2))/sqrt(r2));
                }
            const Float floor_expect = Float(8.0)*std::numeric_limits<Float>::epsilon()*amp;
            CHECK(closeTo(g.calcEnergyRoundoffFloor(), floor_expect, 1.0e-9), msg.str()+": floor = 8 eps max[(U/E)(|x_i|+|x_j|)/r]");
        }
        CHECK(n_done==4, "S12 all four phases complete");
        // The pericentre passage is a razor-thin window (r < 1e-8 only for |mean anomaly| < 2.4e-6), so
        // the floor cannot be sampled at a fixed time; assert the amplification the pair reaches at
        // r_p = a(1-e) instead (evaluated on the initial state)
        {
            H4System sys;
            std::vector<Particle> p = makeTriple(0.002, 0.002, a_np, e_np, 0.004, 7.7e-4, 0.5, COMM::PI, COMM::PI);
            sys.init(p, 1.0e-2, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 0, 32, 1, 1.0e-6);
            auto& g = sys.h4.groups[0];
            Float xsum = 0.0;
            for (int i=0; i<3; i++) { Float x2=0.0; for (int c=0;c<3;c++) x2 += g.particles[i].pos[c]*g.particles[i].pos[c]; xsum += sqrt(x2); }
            const Float amp = Float(8.0)*std::numeric_limits<Float>::epsilon()*xsum/(a_np*(1.0-e_np));
#ifdef USE_MPFRC
            CHECK(amp<1.0e-10, "S12 MPFR: the pericentre amplification stays below the tolerance");
#else
            CHECK(amp>1.0e-10, "S12 double: the pericentre amplification 8 eps |x|/r_p exceeds the tolerance");
#endif
        }
        // slowdown on (cap 0.03125: an isolated group takes the empty-neighbour fallback, kappa_root = 20.8):
        // the floor is kappa-invariant (pair terms and energy scale both in the slowdown frame) and the
        // integration completes; steps ~21 times longer sample the pericenter noise too rarely to reach the tolerance
        {
            H4System sys;
            std::vector<Particle> p = makeTriple(0.002, 0.002, a_np, e_np, 0.004, 7.7e-4, 0.5, COMM::PI, COMM::PI);
            sys.init(p, 1.0e-2, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 0, 32, 1, 0.03125);
            auto& g = sys.h4.groups[0];
            const Float kappa_inv = g.getEpotSlowDown()/g.getEpot();
            const Float e_ref = mag(g.getEtotSlowDownRef());
            g.integrateToTime(t_end);
            const Float err = mag(g.getEnergyErrorSlowDown())/e_ref;
            CHECK(kappa_inv<0.1, "S12 slowdown on: the root is slowed (kappa_root > 10)");
            CHECK(mag(g.getTime()-t_end)<1.0e-12, "S12 slowdown on: reaches the end time");
            CHECK(err<1.0e-5, "S12 slowdown on: sd-energy error < 1e-5");
            const Float escale = std::max(mag(g.getEtotSlowDownRef()), mag(g.getEpotSlowDown()));
            const Float sd_scale = (g.getEpot()!=Float(0.0)) ? g.getEpotSlowDown()/g.getEpot() : Float(1.0);
            Float amp = 0.0;
            for (int i=0; i<3; i++)
                for (int j=i+1; j<3; j++) {
                    Float r2 = 0.0, xi2 = 0.0, xj2 = 0.0;
                    for (int c=0; c<3; c++) {
                        const Float d = g.particles[j].pos[c]-g.particles[i].pos[c];
                        r2 += d*d; xi2 += g.particles[i].pos[c]*g.particles[i].pos[c]; xj2 += g.particles[j].pos[c]*g.particles[j].pos[c];
                    }
                    const Float u_sd = g.particles[i].mass*g.particles[j].mass/sqrt(r2)*sd_scale;
                    amp = std::max(amp, (u_sd/escale)*(sqrt(xi2)+sqrt(xj2))/sqrt(r2));
                }
            CHECK(closeTo(g.calcEnergyRoundoffFloor(), Float(8.0)*std::numeric_limits<Float>::epsilon()*amp, 1.0e-9),
                  "S12 slowdown on: floor with a slowed root matches its definition");
        }
        // a wide hierarchy has no amplified pair (|x|/r ~ 20): the floor stays far below any tolerance in use
        {
            H4System sys;
            std::vector<Particle> p = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.04, 0.0, COMM::PI);
            sys.init(p, 0.05, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 0, 32, 1);
            CHECK(sys.h4.groups[0].calcEnergyRoundoffFloor()<1.0e-13, "S12 wide hierarchy: floor < 1e-13");
        }
    }

    std::cout<<"group_switch_test: "<<n_pass<<" passed, "<<n_fail<<" failed"<<std::endl;
    return (n_fail>0) ? 1 : 0;
}
