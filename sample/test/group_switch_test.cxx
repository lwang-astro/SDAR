//! driver-level tests of the tidal-strength group switching
/*! Builds the standalone Hermite integrator with the types of sample/Hermite/hermite.cxx,
    places hierarchical systems and checks the membership decision of adjustGroups
    (criterion unified 2026-12-23: the legacy distance + slowdown rule and the mode switch
    are retired; the legacy decisions are reproduced from the git history, e.g. 4371574):
      - tidal gate: a candidate merges above the boundary R_c and splits below it (single-binary
        triple and binary-binary quadruple, N_s dependence);
      - formation and break are complementary: the same membership from either start;
      - the distance rule is unchanged; penetrating (orbit-crossing) candidates are gated as
        well; LogH groups keep the root rule (the gate is out of scope there);
      - the decision is even under velocity reversal;
      - a partner that did not step in the current block is represented by its predicted state;
      - the tidal gate alone decides hierarchical candidates; the root rule (R_env against the
        single-binary boundary) governs pair formation and plain binaries (out of the gate's
        scope), one rule for bound and unbound pairs;
      - the gate is evaluated at the candidate's root pair (each side's own root orbit; the
        break side judges the group's root pair only, 2026-12-24 -- the binding-sorted tree
        migrates weakening members outward to the root);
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
//! boundary slope used by the membership tests: the N_s-formula checks pin 4 explicitly; the default check sets 0
static Float g_tide_slope = 4.0;

struct H4System {
    HermiteManager<HermiteInteraction> manager;
    AR::TimeTransformedSymplecticManager<ARInteraction> ar_manager;
    H4Int h4;

    H4System() {
        h4.manager = &manager;
        h4.ar_manager = &ar_manager;
    }

    //! build the system: particles, group radius, initial groups (flat member list with offsets)
    /*! ns: substeps per orbit. slowdown_timescale_max: cap of the slowdown timescale; it must be set before the groups are built (they take their slowdown state here).
        dt_min: minimum Hermite step (the membership tests use the coarse 0.25; the resolve condition
        reads predicted states, so its tests need a step small enough for the prediction to be faithful). */
    void init(const std::vector<Particle>& ptcl, const Float r_group,
              const std::vector<int>& members, const std::vector<int>& offsets,
              const Float ns, const int g_func,
              const Float slowdown_timescale_max=1.0e10, const Float dt_min=0.25) {
        const int n = ptcl.size();
        manager.step.eta_4th = 0.1;
        manager.step.eta_2nd = 0.001;
        manager.group_switch_tide_slope = g_tide_slope;
        manager.step.setDtRange(dt_min, 38);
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
#else
        (void)g_func;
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
                                  const Float ns, const int g_func=1) {
    H4System sys;
    std::vector<int> members, offsets;
    if (one_group) { members = {0,1,2}; offsets = {0,3}; }
    else { members = {0,1}; offsets = {0,2}; }
    sys.init(p, r_group, members, offsets, ns, g_func);
    sys.adjust(true);
    return sys.sizes();
}

static std::vector<int> runQuad(const std::vector<Particle>& p, const Float r_group, const bool one_group,
                                const Float ns, const int g_func=1) {
    H4System sys;
    std::vector<int> members, offsets;
    if (one_group) { members = {0,1,2,3}; offsets = {0,4}; }
    else { members = {0,1,2,3}; offsets = {0,2,4}; }
    sys.init(p, r_group, members, offsets, ns, g_func);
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
                                  const Float ns) {
    H4System sys;
    sys.init(p, r_group, members, offsets, ns, 1);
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
    std::cout<<"group_switch_test: plain build (no AR_G_FUNC): the tidal gate is inert (the root rule still applies), the gate checks below are not meaningful\n";
#endif
    const Float a_in = 1.0e-3;
    const Float e_in = 0.9;             // r_apo,in = 1.9e-3

    // ---------- S1: single-binary triple fully inside r_crit ----------
    {
        // R = (r_apo/a_out)^3: a_out = 0.04 -> 1.07e-4 (above R_c = 3e-7); a_out = 0.30 -> 2.5e-7 (just below)
        std::vector<Particle> p_hi = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.04, 0.0, COMM::PI);
        std::vector<Particle> p_lo = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.30, 0.0, COMM::PI);
        const std::vector<int> merged = {3}, split = {2};
        CHECK(same(runTriple(p_hi, 0.05, true,  32), merged), "S1 hi R, triple start: above R_c stays merged");
        CHECK(same(runTriple(p_hi, 0.05, false, 32), merged), "S1 hi R, binary+single start: above R_c merges");
        CHECK(same(runTriple(p_lo, 0.30, true,  32), split),   "S1 lo R, triple start: below R_c splits");
        CHECK(same(runTriple(p_lo, 0.30, false, 32), split),   "S1 lo R, binary+single start: below R_c stays apart");
        // bracket of the single-binary boundary: R_c = 3e-7 <-> a_out = 0.284 (m3 = M12)
        std::vector<Particle> p_b1 = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.25, 0.0, COMM::PI);  // R = 4.4e-7
        std::vector<Particle> p_b2 = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.32, 0.0, COMM::PI);  // R = 2.1e-7
        CHECK(same(runTriple(p_b1, 0.25, true,  32), merged), "S1 bracket: R = 4.4e-7 merges");
        CHECK(same(runTriple(p_b1, 0.25, false, 32), merged), "S1 bracket: R = 4.4e-7 merges (formation side)");
        CHECK(same(runTriple(p_b2, 0.32, true,  32), split),   "S1 bracket: R = 2.1e-7 splits");
        CHECK(same(runTriple(p_b2, 0.32, false, 32), split),   "S1 bracket: R = 2.1e-7 stays apart (formation side)");
        // the boundary falls with N_s by one scale factor, (32/128)^4 = 1/256 of the base (the BTLogH error
        // is set by the substep number while the H4 error is not): at N_s = 128 the bracket R = 2.1e-7
        // merges, and only a deep-sub-boundary R = 2.5e-10 (a ten times tighter inner binary) still splits
        std::vector<Particle> p_deep = makeTriple(0.5, 0.5, 1.0e-4, e_in, 1.0, 0.30, 0.0, COMM::PI);  // R = (1.9e-4/0.30)^3 = 2.5e-10
        CHECK(same(runTriple(p_b2, 0.32, true,  128), merged), "S1 N_s = 128: R = 2.1e-7 merges (boundary 3e-7*(32/128)^4)");
        CHECK(same(runTriple(p_b2, 0.32, false, 128), merged), "S1 N_s = 128: R = 2.1e-7 merges (formation side)");
        CHECK(same(runTriple(p_deep, 0.30, true,  128), split),  "S1 N_s = 128: R = 2.5e-10 still splits");
        CHECK(same(runTriple(p_deep, 0.30, true,  32),  split),  "S1 N_s = 32: R = 2.5e-10 splits");
        // the default slope 0: the boundary does not depend on N_s, so the bracket cell splits at every resolution
        g_tide_slope = 0.0;
        CHECK(same(runTriple(p_b2, 0.32, true,  128), split), "S1 default slope 0, N_s = 128: R = 2.1e-7 still splits (boundary stays 3e-7)");
        g_tide_slope = 4.0;
        // LogH groups: the gate is out of scope there, the root rule applies; this triple is tight
        // (apo 0.30 <= r_crit 0.33), so the distance rule keeps it merged
        CHECK(same(runTriple(p_lo, 0.30, true,  32, 0), merged), "S1 LogH groups (g_func 0): the tight-pair rule keeps the triple");
    }

    // ---------- S2: binary-binary quadruple, typing and N_s dependence ----------
    {
        // R = (r_apo/a_out)^3 with M34 = M12: the boundary is the production scan value 3e-6 at N_s = 32
        // (the paper value 1.6e-3 belongs to the paper-cap regime); the scaled boundaries are
        // 1.9e-7 at N_s = 64 and 1.2e-8 at 128. Cells: 0.010 -> 6.9e-3, 0.088 -> 1.0e-5,
        // 0.190 -> 1.0e-6, 0.410 -> 1.0e-7
        const std::vector<int> merged = {4}, split = {2,2};
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.010, 0.0, COMM::PI), 0.010, true,  32), merged), "S2 B-B R = 6.9e-3, N_s 32: merges");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.010, 0.0, COMM::PI), 0.010, false, 32), merged), "S2 B-B R = 6.9e-3, N_s 32: merges (two binaries start)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.088, 0.0, COMM::PI), 0.088, true,  32), merged), "S2 B-B R = 1.0e-5, N_s 32: merges (above 3e-6)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, true,  32), split),   "S2 B-B R = 1.0e-6, N_s 32: splits (below 3e-6)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, false, 32), split),   "S2 B-B R = 1.0e-6, N_s 32: stays apart (two binaries start)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, true,  64),  merged), "S2 B-B R = 1.0e-6, N_s 64: merges (above 1.9e-7)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.410, 0.0, COMM::PI), 0.410, true,  32),  split),  "S2 B-B R = 1.0e-7, N_s 32: splits");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.410, 0.0, COMM::PI), 0.410, true,  64),  split),  "S2 B-B R = 1.0e-7, N_s 64: splits (below 1.9e-7)");
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.410, 0.0, COMM::PI), 0.410, true,  128), merged), "S2 B-B R = 1.0e-7, N_s 128: merges (above 1.2e-8)");
        // the default slope 0: the B-B boundary stays 3e-6 at every N_s
        g_tide_slope = 0.0;
        CHECK(same(runQuad(makeQuad(a_in, e_in, 0.190, 0.0, COMM::PI), 0.190, true,  64), split), "S2 default slope 0, N_s 64: R = 1.0e-6 splits (boundary stays 3e-6)");
        g_tide_slope = 4.0;
        // same geometry as a single-binary triple at N_s = 32: merges (typing)
        CHECK(same(runTriple(makeTriple(0.9, 0.1, a_in, e_in, 1.0, 0.030, 0.0, COMM::PI), 0.030, true, 32), std::vector<int>{3}), "S2 same tide as a triple at N_s 32: merges (single-binary boundary)");
    }

    // ---------- S3: penetrating (orbit-crossing) candidates are gated as well ----------
    {
        // e_out = 0.9, r_peri = 4e-3 = 2.1 r_apo (orbit crossing): R = (1.9e-3/4e-3)^3 = 0.107, far above R_c
        std::vector<Particle> p_pen = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.04, 0.9, 0.0);
        CHECK(same(runTriple(p_pen, 0.05, true,  32), std::vector<int>{3}), "S3 crossing, auto: R = 0.107 merges");
        CHECK(same(runTriple(p_pen, 0.05, false, 32), std::vector<int>{3}), "S3 crossing, auto: merges (formation side)");
        // the gate is evaluated on the crossing candidate: with a boundary above its R the merge is vetoed
        {
            H4System sys;
            std::vector<int> members = {0,1,2}, offsets = {0,3};
            sys.init(p_pen, 0.05, members, offsets, 32, 1);
            sys.manager.group_switch_tide_sb = 1.0;
            sys.adjust(true);
            CHECK(same(sys.sizes(), std::vector<int>{2}), "S3 crossing with R_c above its R: the gate vetoes the merge, the triple splits");
        }
        // a light perturber (m3 = 1e-7) on the same crossing orbit: R = 1.1e-8 below R_c: stays split
        std::vector<Particle> p_light = makeTriple(0.5, 0.5, a_in, e_in, 1.0e-7, 0.04, 0.9, 0.0);
        CHECK(same(runTriple(p_light, 0.05, true,  32), std::vector<int>{2}), "S3 crossing with a light perturber (R = 1.1e-8): splits");
        CHECK(same(runTriple(p_light, 0.05, false, 32), std::vector<int>{2}), "S3 crossing with a light perturber: stays apart (formation side)");
        // retained limitation, pinned (2026-12-23): the decision is discontinuous at e = 1 for a
        // penetrating candidate with a bound side. Bound crossing orbit (the case above): the
        // gate is in scope and the light perturber's tide R = 1.1e-8 is below R_c -- split.
        // Hyperbolic pair orbit (the star's velocity scaled by 1.1 about the binary c.m.;
        // v_rel 24 > v_esc 22.4 at r = 4e-3): the gate needs a bound pair orbit, so the root
        // rule applies and the empty environment (R_env ~ 0) merges the encounter
        {
            std::vector<Particle> p = makeTriple(0.5, 0.5, a_in, e_in, 1.0e-7, 0.04, 0.9, 0.0);
            Float vcm[3] = {Float(0.0), Float(0.0), Float(0.0)};
            for (int k=0; k<3; k++) vcm[k] = Float(0.5)*(p[0].vel[k] + p[1].vel[k]);
            for (int k=0; k<3; k++) p[2].vel[k] = vcm[k] + Float(1.1)*(p[2].vel[k] - vcm[k]);
            CHECK(same(runTriple(p, 0.05, true,  32), std::vector<int>{3}), "S3 hyperbolic crossing with a light perturber: the root rule merges it (e = 1 discontinuity, pinned)");
            CHECK(same(runTriple(p, 0.05, false, 32), std::vector<int>{3}), "S3 hyperbolic crossing with a light perturber: the formation side merges it");
        }
        // r_peri = 1e-2 = 5.3 r_apo: hierarchical
        std::vector<Particle> p_hier = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.10, 0.9, 0.0);
        CHECK(same(runTriple(p_hier, 0.05, true,  32), std::vector<int>{3}), "S3 hierarchical (r_peri = 5.3 r_apo), auto: R = 6.9e-3 merges");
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
                sys.init(p, r_group, members, offsets, 32, 1);
                rc = sys.rCrit();
            }
            const Float d = a_out*(1.0-e_out*cos(E));
            const bool inside = (d < rc);
            const std::vector<int> expect = inside ? std::vector<int>{3} : std::vector<int>{2};
            std::vector<int> s_break = runTriple(p, r_group, true,  32);   // triple start: break side
            std::vector<int> s_form  = runTriple(p, r_group, false, 32);   // binary+single start: formation side
            std::ostringstream msg;
            msg<<"S4 E = "<<E<<" d = "<<d<<" r_crit = "<<rc<<" (R = 8.6e-4, above the boundary)";
            CHECK(same(s_break, expect), msg.str()+": break side "+str(s_break));
            CHECK(same(s_form, expect),  msg.str()+": formation side "+str(s_form));
            // below the boundary (a_out = 3: R = 2.5e-10): never merges, from either start, wherever the pair is
            std::vector<Particle> q = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 3.0, e_out, E);
            const Float rg2 = 0.5;
            Float rc2 = 0.0;
            {
                H4System sys;
                std::vector<int> members, offsets;
                sys.init(q, rg2, members, offsets, 32, 1);
                rc2 = sys.rCrit();
            }
            const Float d2 = 3.0*(1.0-e_out*cos(E));
            std::ostringstream msg2;
            msg2<<"S4 below the boundary, E = "<<E<<" d = "<<d2<<" r_crit = "<<rc2;
            CHECK(same(runTriple(q, rg2, true,  32), std::vector<int>{2}), msg2.str()+": triple start splits "+str(runTriple(q, rg2, true, 32)));
            CHECK(same(runTriple(q, rg2, false, 32), std::vector<int>{2}), msg2.str()+": binary+single stays apart");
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
            CHECK(same(runTriple(p, 0.05, true, 32), runTriple(q, 0.05, true, 32)), msg.str()+": break side, velocities reversed");
            CHECK(same(runTriple(p, 0.05, false, 32), runTriple(q, 0.05, false, 32)), msg.str()+": formation side, velocities reversed");
        }
        std::vector<Particle> p = makeQuad(a_in, e_in, 0.017, 0.0, COMM::PI);
        CHECK(same(runQuad(p, 0.017, true, 32), runQuad(reversed(p), 0.017, true, 32)), "S5 quadruple, velocities reversed");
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
            sys.init(cases[c].first, cases[c].second, members, offsets, 32, 1);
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
            sys.init(p_hi, 0.05, members, offsets, 32, 1);
            sys.h4.particles[2].time = -1.0;
            sys.adjust(true);
            CHECK(same(sys.sizes(), std::vector<int>{3}), "S7 inactive single partner: above the boundary merges");
        }
    }

    // ---------- S8: the gate alone decides hierarchical roots; the root rule governs pairing ----------
    {
        // triple with a wide eccentric outer orbit (pericenter 0.02 inside r_crit, apocenter outside) and a distant
        // perturber; Pi_in of the root pair at pericenter = 1.25e5, Pi_out = M/0.5^3 = 32 (kappa fails) or 2 (passes).
        // The root is in the gate's scope (bound inner binary, bound outer orbit, R = 8.6e-4 far above R_c): the
        // gate keeps the triple in both cases -- no other rule is consulted there.
        std::vector<Particle> p0 = makeTriple(0.5, 0.5, a_in, e_in, 1.0, 0.2, 0.9, 0.0);
        for (int c=0; c<2; c++) {
            std::vector<Particle> p = p0;
            Particle pert;
            pert.mass = (c==0 ? 4.0 : 0.25);
            pert.pos[0] = 0.5;
            p.push_back(pert);
            std::vector<int> s1, f1;
            {
                H4System sys;
                std::vector<int> members = {0,1,2}, offsets = {0,3};
                sys.init(p, 0.05, members, offsets, 32, 1);
                sys.adjust(true);
                sys.adjust(false);
                s1 = sys.sizes();
            }
            f1 = runGroups(p, 0.05, std::vector<int>{0,1}, std::vector<int>{0,2}, 32);
            std::ostringstream msg;
            msg<<"S8 hierarchical root, perturber case "<<c<<" (0: strong, 1: moderate)";
            CHECK(same(s1, std::vector<int>{3}), msg.str()+": the gate keeps the triple regardless of the perturber "+str(s1));
            CHECK(same(f1, std::vector<int>{3}), msg.str()+": formation, the gate decides "+str(f1));
        }
        // two singles on the same wide orbit (no bound side: out of the gate's scope): the root rule
        // (plan section 3.5) applies, R_env = pert_out r^3/(m1+m2) against the single-binary boundary 3e-7 --
        // the strong perturber (case 0, R_env = 1.3e-4) and the moderate one (case 1, 8e-6) are both above it and
        // the pair waits for the perturber's S-B approach; the weak one (case 2, 3.2e-8) merges. The retired
        // slowdown ratio (kappa_org >= 1e-2 <=> R_env <= 1e-4 m1 m2/(m1+m2) = 5e-5 here, m = 1) merged cases 1 and 2.
        for (int c=0; c<3; c++) {
            Particle q1, q2;
            COMM::Binary bin;
            setOrbit(bin, 1.0, 1.0, 0.2, 0.9);
            COMM::Binary::orbitToParticle(q1, q2, bin, 0.0, 1.0);   // at pericenter: dr = 0.02 inside r_crit
            Particle pert;
            pert.mass = (c==0 ? 4.0 : (c==1 ? 0.25 : 1.0e-3));
            pert.pos[0] = 0.5;
            std::vector<Particle> p;
            p.push_back(q1);
            p.push_back(q2);
            p.push_back(pert);
            const std::vector<int> expect = (c==2) ? std::vector<int>{2} : std::vector<int>();
            std::ostringstream msg;
            msg<<"S8 pairing of singles, perturber case "<<c<<" (0: strong, 1: moderate, 2: weak)";
            CHECK(same(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 32), expect), msg.str()+": the root rule "+str(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 32)));
        }
        // the unbound (penetrating) branch follows the same root rule as the bound one: a hyperbolic flyby
        // inside r_crit merges only in a quiet environment. R_env = pert_out r^3/(m1+m2) = 3.2e-5 (m_pert/1):
        // strong (case 0, 1.3e-4) and moderate (case 1, 8e-6) wait, weak (case 2, 3.2e-8) merges -- the same
        // decisions as the bound pairing above with the same perturbers. The retired slowdown ratio passed
        // case 1 (kappa = 1e-6 (m1 m2/r^3)/pert_out = 0.0156/m_pert >= 1e-2 for m_pert <= 1.56).
        for (int c=0; c<3; c++) {
            std::vector<Particle> p;
            Particle q1, q2, pert;
            q1.mass = q2.mass = 1.0;
            q1.pos[0] = -0.01;  q2.pos[0] = 0.01;
            q1.vel[0] = -10.0;  q2.vel[0] = 10.0;   // relative speed 20, above the escape speed 14 at dr = 0.02
            pert.mass = (c==0 ? 4.0 : (c==1 ? 0.25 : 1.0e-3));
            pert.pos[0] = 0.5;
            p.push_back(q1);
            p.push_back(q2);
            p.push_back(pert);
            const std::vector<int> expect = (c==2) ? std::vector<int>{2} : std::vector<int>();
            std::ostringstream msg;
            msg<<"S8 hyperbolic flyby, perturber case "<<c<<" (0: strong, 1: moderate, 2: weak)";
            CHECK(same(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 32), expect), msg.str()+": one rule with the bound branch "+str(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 32)));
        }
        // the break side is the exact inverse: the same flyby started as a group (the perturber
        // outside r_crit) survives the start-flag adjust and dissolves on the second adjust in
        // the strong and moderate environments, survives in the weak one; and the root-rule
        // boundary falls with N_s like the gate's: at N_s = 128 it is 3e-7*(32/128)^4 = 1.2e-9,
        // so the weak case (R_env = 3.2e-8) waits as well
        for (int c=0; c<3; c++) {
            std::vector<Particle> p;
            Particle q1, q2, pert;
            q1.mass = q2.mass = 1.0;
            q1.pos[0] = -0.01;  q2.pos[0] = 0.01;
            q1.vel[0] = -10.0;  q2.vel[0] = 10.0;
            pert.mass = (c==0 ? 4.0 : (c==1 ? 0.25 : 1.0e-3));
            pert.pos[0] = 0.5;
            p.push_back(q1);
            p.push_back(q2);
            p.push_back(pert);
            H4System sys;
            sys.init(p, 0.05, std::vector<int>{0,1}, std::vector<int>{0,2}, 32, 1);
            sys.adjust(true);
            sys.adjust(false);
            const std::vector<int> expect = (c==2) ? std::vector<int>{2} : std::vector<int>();
            std::ostringstream msg;
            msg<<"S8 hyperbolic flyby break side, perturber case "<<c;
            CHECK(same(sys.sizes(), expect), msg.str()+" (start as a group, second adjust): "+str(sys.sizes()));
            if (c==2)
                CHECK(same(runGroups(p, 0.05, std::vector<int>(), std::vector<int>(), 128), std::vector<int>()), "S8 weak perturber at N_s 128: the scaled boundary 1.2e-9 vetoes the merge");
        }
    }

    // ---------- S9: the root tide uses the subtree's own orbit; the break judges the root pair only ----------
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
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2,3}, std::vector<int>{0,4}, 32), merged), "S9 ((a,b),c)+d at N_s 32: the root tide on the subtree's own orbit merges");
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2,3}, std::vector<int>{0,4}, 128), merged), "S9 ((a,b),c)+d at N_s 128: merges");
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 128), merged), "S9 triple + single start at N_s 128: merges");
        CHECK(same(runGroups(p, 0.1, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 32), merged), "S9 triple + single start at N_s 32: the subtree's own orbit (not its innermost) sets the tide");
        // an inner level that fails on its own: a light companion (0.02) at 0.095 around the inner binary
        // gives R = (0.02/1.0)(1.9e-3/0.09025)^3 = 1.9e-7, below the single-binary boundary, while the
        // root tide (0.005/1.02)(0.09975/0.070)^3 = 0.014 is far above the higher-order boundary -- the
        // root alone keeps the group. The per-node break walk was removed 2026-12-24 (footprint nil on
        // the validation population, bitwise): the group stays merged -- the weak inner members are
        // over-grouped (a representation cost, not a correctness issue) until their binding weakens
        // enough that the binding-sorted tree demotes them to the root pair and the root criterion
        // or the distance rule dissolves the group
        std::vector<Particle> q;
        Particle b1, b2;
        COMM::Binary::orbitToParticle(b1, b2, bin, COMM::PI, 1.0);
        q.push_back(b1);
        q.push_back(b2);
        addOrbit(q, 0.02, 0.095, 0.05, COMM::PI);   // c: apocentre 0.09975, pericentre 0.09025
        addOrbit(q, 0.005, 0.07, 0.0, 0.0);         // d: circular at 0.07 (the root pair pericentre)
        {
            H4System sys;
            sys.init(q, 0.1, std::vector<int>{0,1,2,3}, std::vector<int>{0,4}, 32, 1);
            sys.adjust(true);
            CHECK(same(sys.sizes(), std::vector<int>{4}), "S9 inner level below its own boundary: with the root-only break the group stays (the root tide holds; no per-node check)");
            sys.adjust(false);
            CHECK(same(sys.sizes(), std::vector<int>{4}), "S9 second adjust: still merged (the light members are over-grouped until the tree demotes them to the root)");
        }
    }

    // ---------- S10: the boundary and its step-scale factor ----------
    {
        H4System sys;
        sys.manager.group_switch_tide_slope = 4.0;   // the formula checks pin slope 4; the default (0) is checked below
        const Float tol = 1.0e-6;
        Float rc;
        rc = sys.manager.groupSwitchTide(0, 32);    CHECK(closeTo(rc, 3.0e-7, tol), "S10 single-binary base at N_s 32 (paper)");
        rc = sys.manager.groupSwitchTide(0, 64);    CHECK(closeTo(rc, 1.875e-8, tol), "S10 single-binary at 64: R_c scales by (32/64)^4");
        rc = sys.manager.groupSwitchTide(0, 128);   CHECK(closeTo(rc, 1.171875e-9, tol), "S10 single-binary at 128: R_c scales by (32/128)^4");
        rc = sys.manager.groupSwitchTide(0, 16);    CHECK(closeTo(rc, 4.8e-6, tol), "S10 single-binary at 16: coarser steps raise R_c");
        rc = sys.manager.groupSwitchTide(0, 48);    CHECK(closeTo(rc, 5.9259e-8, 1.0e-3), "S10 single-binary at 48: continuous in N_s");
        rc = sys.manager.groupSwitchTide(1, 32);    CHECK(closeTo(rc, 3.0e-6, tol), "S10 binary-binary base at N_s 32 (production scan)");
        rc = sys.manager.groupSwitchTide(1, 64);    CHECK(closeTo(rc, 1.875e-7, tol), "S10 binary-binary at 64: R_c scales by (32/64)^4");
        rc = sys.manager.groupSwitchTide(1, 128);   CHECK(closeTo(rc, 1.171875e-8, tol), "S10 binary-binary at 128: R_c scales by (32/128)^4");
        rc = sys.manager.groupSwitchTide(1, 16);    CHECK(closeTo(rc, 4.8e-5, tol), "S10 binary-binary at 16: coarser steps raise R_c");
        rc = sys.manager.groupSwitchTide(1, 96);    CHECK(closeTo(rc, 3.7037e-8, 1.0e-3), "S10 binary-binary at 96: continuous in N_s");
        rc = sys.manager.groupSwitchTide(2, 32);    CHECK(closeTo(rc, 3.0e-6, tol), "S10 higher-order uses the binary-binary boundary");
        CHECK(closeTo(sys.manager.groupSwitchTide(1, Float(32.0)), 3.0e-6, tol), "S10 at the production N_s (ds_scale 1) the boundary is exactly the base");
        // a zero slope removes the resolution dependence
        sys.manager.group_switch_tide_slope = 0.0;
        CHECK(closeTo(sys.manager.groupSwitchTide(1, 128), 3.0e-6, tol), "S10 slope 0: binary-binary resolution independent");
        CHECK(closeTo(sys.manager.groupSwitchTide(0, 128), 3.0e-7, tol), "S10 slope 0: single-binary resolution independent");
        sys.manager.group_switch_tide_slope = 4.0;
        H4System sys_default;
        CHECK(closeTo(sys_default.manager.groupSwitchTide(1, 128), 3.0e-6, tol), "S10 the manager default slope is 0: the boundary is N_s-independent");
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
            sys.init(p, 1.0e-2, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 32, 1, 1.0e-6);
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
            sys.init(p, 1.0e-2, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 32, 1, 1.0e-6);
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
            sys.init(p, 1.0e-2, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 32, 1, 0.03125);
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
            sys.init(p, 0.05, std::vector<int>{0,1,2}, std::vector<int>{0,3}, 32, 1);
            CHECK(sys.h4.groups[0].calcEnergyRoundoffFloor()<1.0e-13, "S12 wide hierarchy: floor < 1e-13");
        }
    }

    // ---------- S13: the resolve condition -- the strongest tide on the group's orbit (plan item 12, attempt 2) ----------
    {
        // a binary group (0.5, 0.5; a_in, e_in: apo 1.9e-3), r_group rg, and one perturber on the x axis
        // at d. Its tide at apo is (m_p/1)(1.9e-3/d)^3: m_p = 0.5 at 0.017 -> 7.0e-4 (2.3e3 x R_c = 3e-7),
        // 1e-3 -> 1.4e-6 (4.7 x), 1e-5 -> 1.4e-8 (0.05 x). The flag is read once the group has
        // stepped -- each block step applies predictAll -> checkGroupResolve -> forces
        const Float rg = 0.01;
        auto makeSystem = [&](const Float m_p, const Float d) {
            std::vector<Particle> p;
            COMM::Binary bin;
            setOrbit(bin, 0.5, 0.5, a_in, e_in);
            Particle q1, q2, pert;
            COMM::Binary::orbitToParticle(q1, q2, bin, 0.0, 1.0);   // pericenter
            pert.mass = m_p;
            pert.pos[0] = d;
            p.push_back(q1); p.push_back(q2); p.push_back(pert);
            return p;
        };
        const std::vector<int> m2 = {0,1}, o2 = {0,2};
        // block steps of the driver loop (without group adjustments) until the group has stepped
        // once -- the condition is evaluated when the group is active, and until then the perturber
        // has barely moved. The check itself is private, so it is reached through the step, which
        // also exercises the wiring.
        auto resolvedOnceStepped = [&](const std::vector<Particle>& p, const Float r_group, const Float ns,
                                       const std::vector<int>& members, const std::vector<int>& offsets, const int igroup) {
            H4System sys;
            sys.init(p, r_group, members, offsets, ns, 1, 1.0e10, 1.0e-6);
            const Float t0 = sys.h4.groups[igroup].particles.cm.time;
            for (int s=0; s<200 && !(sys.h4.groups[igroup].particles.cm.time>t0); s++) {
                sys.h4.sortDtAndSelectActParticle();
                sys.h4.integrateSingleOneStepAct();
            }
            CHECK(sys.h4.groups[igroup].particles.cm.time>t0, "S13 harness: the group stepped within 200 block steps");
            return sys.h4.groups[igroup].perturber.need_resolve_flag;
        };
        {
            // at formation the condition is already applied (on the stored states)
            H4System sys;
            sys.init(makeSystem(0.5, 0.017), rg, m2, o2, 32, 1);
            CHECK(sys.h4.groups[0].perturber.need_resolve_flag, "S13 at formation the condition is applied (strong: resolved immediately)");
        }
        CHECK(!resolvedOnceStepped(makeSystem(1.0e-5, 0.017), rg, 32, m2, o2, 0), "S13 weak perturber (0.05 x the boundary): the group stays a point mass");
        CHECK(resolvedOnceStepped(makeSystem(0.5, 0.017), rg, 32, m2, o2, 0), "S13 strong perturber (2.3e3 x): the group resolves");
        CHECK(resolvedOnceStepped(makeSystem(0.5, 0.008), rg, 32, m2, o2, 0), "S13 strong perturber inside r_crit: resolved as well (the pre-merge stretch uses the exact force)");
        CHECK(resolvedOnceStepped(makeSystem(1.0e-3, 0.017), rg, 32, m2, o2, 0), "S13 N_s 32: tide 1.4e-6 resolves");
        CHECK(!resolvedOnceStepped(makeSystem(1.0e-3, 0.017), rg, 16, m2, o2, 0), "S13 N_s 16: the same tide stays unresolved (boundary 4.8e-6)");
        // typing: r_group 0.1, perturber at 0.176 (tide 1.27e-6): a single resolves the group (R_c = 3e-7);
        // a tight binary group of the same total mass does not (R_c = 3e-6) and stays unresolved itself
        // (the first binary's tide on it at its apo 3.8e-5 is 1.0e-8)
        {
            const Float rg2 = 0.1, d2 = 0.176;
            CHECK(resolvedOnceStepped(makeSystem(0.5, d2), rg2, 32, m2, o2, 0), "S13 a single perturber, tide 1.3e-6: resolves (single-binary boundary)");
            std::vector<Particle> p;
            COMM::Binary bin;
            setOrbit(bin, 0.5, 0.5, a_in, e_in);
            Particle q1, q2, b1, b2;
            COMM::Binary::orbitToParticle(q1, q2, bin, 0.0, 1.0);
            setOrbit(bin, 0.5, 0.5, 2.0e-5, e_in);
            COMM::Binary::orbitToParticle(b1, b2, bin, COMM::PI, 1.0);   // at apo: separation 3.8e-5
            b1.pos[0] += d2;  b2.pos[0] += d2;
            p.push_back(q1); p.push_back(q2); p.push_back(b1); p.push_back(b2);
            const std::vector<int> m4 = {0,1,2,3}, o4 = {0,2,4};
            CHECK(!resolvedOnceStepped(p, rg2, 32, m4, o4, 0), "S13 a binary perturber, the same tide: unresolved (binary-binary boundary)");
            CHECK(!resolvedOnceStepped(p, rg2, 32, m4, o4, 1), "S13 the perturber binary itself: unresolved (the tide on it is 1.0e-8)");
        }
        // flip bookkeeping: a flip re-initializes the step, a repeated value does not
        {
            Neighbor<Particle> nb;
            nb.checkGroupResolve(true);
            CHECK(nb.need_resolve_flag && nb.initial_step_flag, "S13 flip to resolved sets the step re-initialization flag");
            nb.initial_step_flag = false;
            nb.checkGroupResolve(true);
            CHECK(nb.need_resolve_flag && !nb.initial_step_flag, "S13 staying resolved leaves the step alone");
            nb.checkGroupResolve(false);
            CHECK(!nb.need_resolve_flag && nb.initial_step_flag, "S13 flip back to the point mass sets the step re-initialization flag");
        }
    }

    std::cout<<"group_switch_test: "<<n_pass<<" passed, "<<n_fail<<" failed"<<std::endl;
    return (n_fail>0) ? 1 : 0;
}
