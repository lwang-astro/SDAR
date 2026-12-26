#pragma once

#include "Common/Float.h"
#include "Common/list.h"
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
#include "Common/particle_kdtree.h"
#endif
#include "AR/symplectic_integrator.h"
#include "Hermite/ar_information.h"
#include "Hermite/hermite_particle.h"
#include "Hermite/block_time_step.h"
#include "Hermite/neighbor.h"
#include "Hermite/profile.h"
#include <iostream>
#include <fstream>
#include <iomanip>
#include <cstdio>
#include <string>

namespace H4{

    //! print features
    void printFeatures(std::ostream & fout) {
#ifdef ADJUST_GROUP_PRINT
        fout<<"Print adjust group information\n";
#endif
    }

    //! print features
    void printDebugFeatures(std::ostream & fout) {
#ifdef HERMITE_DEBUG
        fout<<"Debug mode: HERMITE\n";
#endif
    }    

    //! Hermite manager class
    template <class Tmethod>
    class HermiteManager{
    public:
        //Float r_break_crit; ///> the distance criterion to break the groups
        //Float r_neighbor_crit; ///> the distance for neighbor search
        Float reinitialize_step_dm_criterion; ///> criterion of mass change rate for reinitializing step size
        Float reinitialize_step_de_criterion; ///> criterion of energy change rate for reinitializing step size
        int n_neighbor_max; ///> initial capacity hint of the group neighbor address list; lists grow on demand (Neighbor::checkAndGrowNeighborAddress), kept for input/restart compatibility
        Tmethod interaction; ///> class contain interaction function
        BlockTimeStep4th step; ///> time step calculator
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
        int kdtree_n_particles_min; ///> minimum number of particles to build KDTree for neighbor search
        Float kdtree_r_ratio_limit; ///> maximum r_search / box_size ratio to build KDTree for neighbor search
#endif
#ifdef ADJUST_GROUP_PRINT
        AR::GroupInfoOutput group_info_output; ///> new/end group information output control and file pool
#endif
        // tidal-strength group-membership criterion (groupedCriterion); unified 2026-12-23:
        // the legacy distance + slowdown (kappa) rule and the mode switch are retired
        // (reproduce the legacy rule from the git history, e.g. 4371574)
        Float group_switch_tide_sb; ///> tidal-strength boundary of single-binary candidates at the reference substep count N_s = 32 (BTLogH paper)
        Float group_switch_tide_bb; ///> tidal-strength boundary of binary-binary and higher-order candidates at N_s = 32 (production-regime scan 2026-12-22; the paper value 1.6e-3 holds in the paper-cap regime, see docs/h4-group-switch-tidal-criterion-plan.md)
        Float group_switch_tide_slope; ///> log-log slope of the boundary in N_s (groupSwitchTide)

        HermiteManager(): reinitialize_step_dm_criterion(0.0), reinitialize_step_de_criterion(0.0), n_neighbor_max(300), interaction(), step()
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
                        , kdtree_n_particles_min(32), kdtree_r_ratio_limit(0.3)
#endif                          
#ifdef ADJUST_GROUP_PRINT
                        , group_info_output()
#endif
                        , group_switch_tide_sb(3.0e-7), group_switch_tide_bb(3.0e-6), group_switch_tide_slope(4.0)
                        {}

        //! check whether parameters values are correct
        /*! \return true: all correct
         */
        bool checkParams() {
            //ASSERT(r_break_crit>=0.0);
            //ASSERT(r_neighbor_crit>=0.0);
            ASSERT(reinitialize_step_dm_criterion>=0.0);
            ASSERT(reinitialize_step_de_criterion>=0.0);
            ASSERT(n_neighbor_max>0);
            ASSERT(group_switch_tide_sb>0.0 && group_switch_tide_bb>0.0 && group_switch_tide_slope>=0.0);
            ASSERT(interaction.checkParams());
            ASSERT(step.checkParams());
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            ASSERT(kdtree_n_particles_min>0);
            ASSERT(kdtree_r_ratio_limit>=0.0&&kdtree_r_ratio_limit<=1.0);
#endif
#ifdef ADJUST_GROUP_PRINT
            ASSERT(group_info_output.checkParams());
#endif
            return true;
        }

        //! print parameters
        void print(std::ostream & _fout) const{
            //_fout<<"r_break_crit    : "<<r_break_crit<<std::endl
            //<<"r_neighbor_crit : "<<r_neighbor_crit<<std::endl;
            _fout<<"reinitialize_step_dm_criterion : "<<reinitialize_step_dm_criterion<<std::endl
                 <<"reinitialize_step_de_criterion  : "<<reinitialize_step_de_criterion<<std::endl;
            _fout<<"group_switch_tide_sb           : "<<group_switch_tide_sb<<std::endl
                 <<"group_switch_tide_bb           : "<<group_switch_tide_bb<<std::endl
                 <<"group_switch_tide_slope        : "<<group_switch_tide_slope<<std::endl;
            interaction.print(_fout);
            step.print(_fout);
        }

        //! tidal-strength boundary of a candidate type at a substep number N_s
        /*! boundary = boundary(32) * (N_s/32)^(-group_switch_tide_slope). The substep number per effective
            orbit is N_s = 32/ds_scale, so the production default ds_scale = 1 gives the base
            value. Type 0 (single-binary) uses group_switch_tide_sb; types 1 (binary-binary) and
            2 (higher-order) use group_switch_tide_bb. Computed in double: the boundary is an
            order-of-magnitude quantity and std::pow has no mpfr::mpreal overload.
            N_s below 1 is clamped to 1 (ds_scale above 32): coarser than one
            substep per orbit keeps raising the boundary along the same power law.
            @param[in] _type: 0 single-binary, 1 binary-binary, 2 higher-order
            @param[in] _ns: substep number per effective orbit
            \return the boundary value
         */
        Float groupSwitchTide(const int _type, const Float _ns) const {
            const double base = static_cast<double>(_type==0 ? group_switch_tide_sb : group_switch_tide_bb);
            const double slope = static_cast<double>(group_switch_tide_slope);
            return Float(base*std::pow(32.0/std::max(1.0, static_cast<double>(_ns)), slope));
        }



        //! print titles of class members using column style
        /*! print titles of class members in one line for column style
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width (defaulted 20)
        */
        void printColumnTitleAscii(std::ostream & _fout, const int _width=20) {
            _fout<<std::setw(_width)<<"reinit_dm_crit"
                 <<std::setw(_width)<<"reinit_de_crit";
            interaction.printColumnTitleAscii(_fout, _width);
            step.printColumnTitleAscii(_fout, _width);
        }

        //! print data of class members using column style
        /*! print data of class members in one line for column style. Notice no newline is printed at the end
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width (defaulted 20)
        */
        void printColumnAscii(std::ostream & _fout, const int _width=20){
            _fout<<std::setw(_width)<<reinitialize_step_dm_criterion
                 <<std::setw(_width)<<reinitialize_step_de_criterion;
            interaction.printColumnAscii(_fout, _width);
            step.printColumnAscii(_fout, _width);
        }

        //! write class data to file with binary format
        /*! @param[in] _fp: FILE type file for output
         */
        void writeBinary(FILE *_fp) const {
            fwrite(&reinitialize_step_dm_criterion, sizeof(reinitialize_step_dm_criterion), 1, _fp);
            fwrite(&reinitialize_step_de_criterion, sizeof(reinitialize_step_de_criterion), 1, _fp);
            fwrite(&n_neighbor_max, sizeof(n_neighbor_max), 1, _fp);
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            fwrite(&kdtree_n_particles_min, sizeof(kdtree_n_particles_min), 1, _fp);
            fwrite(&kdtree_r_ratio_limit, sizeof(kdtree_r_ratio_limit), 1, _fp);
#endif
            interaction.writeBinary(_fp);
            step.writeBinary(_fp);
#ifdef ADJUST_GROUP_PRINT
            const bool write_flag = group_info_output.isWriteEnabled();
            const bool binary_flag = group_info_output.isBinary();
            fwrite(&write_flag, sizeof(bool),1,_fp);
            fwrite(&binary_flag, sizeof(bool),1,_fp);
#endif
        }

        void printColumnBinary(std::ostream& _fout) const {
            _fout.write(reinterpret_cast<const char*>(&reinitialize_step_dm_criterion), sizeof(reinitialize_step_dm_criterion));
            _fout.write(reinterpret_cast<const char*>(&reinitialize_step_de_criterion), sizeof(reinitialize_step_de_criterion));
            _fout.write(reinterpret_cast<const char*>(&n_neighbor_max), sizeof(n_neighbor_max));
    #ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            _fout.write(reinterpret_cast<const char*>(&kdtree_n_particles_min), sizeof(kdtree_n_particles_min));
            _fout.write(reinterpret_cast<const char*>(&kdtree_r_ratio_limit), sizeof(kdtree_r_ratio_limit));
    #endif
            interaction.printColumnBinary(_fout);
            step.printColumnBinary(_fout);
    #ifdef ADJUST_GROUP_PRINT
            const bool write_flag = group_info_output.isWriteEnabled();
            const bool binary_flag = group_info_output.isBinary();
            _fout.write(reinterpret_cast<const char*>(&write_flag), sizeof(bool));
            _fout.write(reinterpret_cast<const char*>(&binary_flag), sizeof(bool));
    #endif
        }

        //! read class data to file with binary format
        /*! @param[in] _fin: FILE type file for reading
         */
        void readBinary(FILE *_fin) {
            size_t rcount = fread(&reinitialize_step_dm_criterion, sizeof(reinitialize_step_dm_criterion), 1, _fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
            rcount = fread(&reinitialize_step_de_criterion, sizeof(reinitialize_step_de_criterion), 1, _fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
            rcount = fread(&n_neighbor_max, sizeof(n_neighbor_max), 1, _fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            rcount = fread(&kdtree_n_particles_min, sizeof(kdtree_n_particles_min), 1, _fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
            rcount = fread(&kdtree_r_ratio_limit, sizeof(kdtree_r_ratio_limit), 1, _fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
#endif
            interaction.readBinary(_fin);
            step.readBinary(_fin);
#ifdef ADJUST_GROUP_PRINT
            bool write_flag;
            bool binary_flag;
            rcount = fread(&write_flag, sizeof(bool),1,_fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
            rcount = fread(&binary_flag, sizeof(bool),1,_fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
            group_info_output.close();
            group_info_output.setWriteEnabled(write_flag);
            group_info_output.setBinaryFlag(binary_flag);
#endif
        }

        void readBinary(std::istream& _fin) {
            _fin.read(reinterpret_cast<char*>(&reinitialize_step_dm_criterion), sizeof(reinitialize_step_dm_criterion));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
            _fin.read(reinterpret_cast<char*>(&reinitialize_step_de_criterion), sizeof(reinitialize_step_de_criterion));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
            _fin.read(reinterpret_cast<char*>(&n_neighbor_max), sizeof(n_neighbor_max));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            _fin.read(reinterpret_cast<char*>(&kdtree_n_particles_min), sizeof(kdtree_n_particles_min));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
            _fin.read(reinterpret_cast<char*>(&kdtree_r_ratio_limit), sizeof(kdtree_r_ratio_limit));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
#endif
            interaction.readBinary(_fin);
            step.readBinary(_fin);
#ifdef ADJUST_GROUP_PRINT
            bool write_flag;
            bool binary_flag;
            _fin.read(reinterpret_cast<char*>(&write_flag), sizeof(bool));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
            _fin.read(reinterpret_cast<char*>(&binary_flag), sizeof(bool));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
            group_info_output.close();
            group_info_output.setWriteEnabled(write_flag);
            group_info_output.setBinaryFlag(binary_flag);
#endif
        }

    };

    //! Hermite energy 
    struct HermiteEnergy{
    public:
        Float etot_ref;  ///< total energy for reference
        Float ekin;  ///< kinetic energy
        Float epot;  ///< potential energy
        Float epert; ///< perturbation extra energy
        Float de_cum; ///< cumulative energy change 
        Float de_binary_interrupt; ///< energy change due to interruption
        Float de_modify_single;    ///< energy change due to modify function

        HermiteEnergy(): etot_ref(0.0), ekin(0.0), epot(0.0), epert(0.0), de_cum(0.0), de_binary_interrupt(0.0), de_modify_single(0.0) {}

        //! clear function
        void clear() {
            etot_ref = ekin = epot = epert = 0.0;
            de_cum = de_binary_interrupt = de_modify_single = 0.0;
        }

        //! calc energy error 
        Float getEnergyError() const {
            return ekin + epot + epert - etot_ref;
        }

        //! calc total energy
        Float getEtot() const {
            return ekin + epot + epert;
        }

        //! print titles of class members using column style
        /*! print titles of class members in one line for column style
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width (defaulted 20)
        */
        void printColumnTitleAscii(std::ostream & _fout, const int _width=20) {
            _fout<<std::setw(_width)<<"dE"
                 <<std::setw(_width)<<"Etot_ref"
                 <<std::setw(_width)<<"Ekin"
                 <<std::setw(_width)<<"Epot"
                 <<std::setw(_width)<<"Epert"
                 <<std::setw(_width)<<"dE_cum"
                 <<std::setw(_width)<<"dE_intr"
                 <<std::setw(_width)<<"dE_mod";
        }

        //! print data of class members using column style
        /*! print data of class members in one line for column style. Notice no newline is printed at the end
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width (defaulted 20)
        */
        void printColumnAscii(std::ostream & _fout, const int _width=20){
            _fout<<std::setw(_width)<<getEnergyError()
                 <<std::setw(_width)<<etot_ref
                 <<std::setw(_width)<<ekin
                 <<std::setw(_width)<<epot
                 <<std::setw(_width)<<epert
                 <<std::setw(_width)<<de_cum
                 <<std::setw(_width)<<de_binary_interrupt
                 <<std::setw(_width)<<de_modify_single;
        }
    };

    //!Hermite integrator class
    template <class Tparticle, class Tpcm, class Tpert, class TARpert, class Tacc, class TARacc, class Tinfo>
    class HermiteIntegrator{
    private:
        typedef ParticleH4<Tparticle> H4Ptcl;
        typedef AR::TimeTransformedSymplecticIntegrator<Tparticle, H4Ptcl, TARpert, TARacc, ARInformation<Tparticle>> ARSym;

        //! strongest tide on a group's orbit from the other objects, in units of the boundary
        /*! The resolve condition (plan item 12, attempt 2). The tide of every other single and
          group on the group's orbit at its apoapsis,
            R_p = (M_p/M_group)(apo/r_p)^3,
          the gate's R_k normalization, divided by the boundary of the group+perturber
          configuration, R_c(type, N_s): type 0 a single on a two-member group, 1 a binary on
          a two-member group, 2 otherwise. In the block step (_use_pred true) all positions and
          masses are the predicted states pred_, so the scan sees one instant -- the block time
          of the coming force calculation; at formation (_use_pred false) the stored states are
          read, because the initial addGroups runs before the first prediction. The group's own
          objects are skipped (by particle index for the members being grouped, by group index
          in the block step), so are massless entries. Fields are accessed by index: the particle
          type differs between the SDAR driver (Float[3]) and PeTar (F64vec).
          @param[in] _pos_cm[3]: group c.m. position
          @param[in] _mass_cm: group total mass
          @param[in] _apo: apoapsis of the group's root orbit (its extent)
          @param[in] _n_group: member count of the group (2 for a binary)
          @param[in] _skip_single_idx,_n_skip_single: particle indices to skip (the members being grouped; formation)
          @param[in] _skip_group_idx: group index to skip (the block step)
          @param[in] _use_pred: true read the predicted states, false the stored ones
          \return max_p R_p/R_c (0 when none)
         */
        Float calcFarPertTideRatio(const Float* _pos_cm, const Float _mass_cm, const Float _apo,
                                   const int _n_group, const int* _skip_single_idx, const int _n_skip_single,
                                   const int _skip_group_idx, const bool _use_pred) const {
            if (!(_mass_cm>0.0) || !(_apo>0.0)) return Float(0.0);
            Float ratio_max = Float(0.0);
            const Float apo3 = _apo*_apo*_apo;
            const Float ns = Float(32.0)/ar_manager->ds_scale;
            const int type_single = (_n_group==2) ? 0 : 2;
            // singles
            const int n_single = index_dt_sorted_single_.getSize();
            const int* single_list = index_dt_sorted_single_.getDataAddress();
            const auto* ptcl = particles.getDataAddress();
            for (int k=0; k<n_single; k++) {
                const int j = single_list[k];
                bool skip = false;
                for (int q=0; q<_n_skip_single; q++) if (j==_skip_single_idx[q]) { skip = true; break; }
                if (skip) continue;
                Float mp, xp[3];
                if (_use_pred) {
                    const auto& pj = pred_[j];
                    mp = pj.mass;
                    for (int d=0; d<3; d++) xp[d] = pj.pos[d];
                }
                else {
                    mp = ptcl[j].mass;
                    for (int d=0; d<3; d++) xp[d] = ptcl[j].pos[d];
                }
                if (!(mp>0.0)) continue;
                Float r2 = Float(0.0);
                for (int d=0; d<3; d++) { const Float dx = xp[d]-_pos_cm[d]; r2 += dx*dx; }
                const Float ratio = (mp/_mass_cm)*apo3/(r2*sqrt(r2))/manager->groupSwitchTide(type_single, ns);
                if (ratio>ratio_max) ratio_max = ratio;
            }
            // groups
            const int n_group = index_dt_sorted_group_.getSize();
            const int* group_list = index_dt_sorted_group_.getDataAddress();
            const auto* group_ptr = groups.getDataAddress();
            for (int k=0; k<n_group; k++) {
                const int jg = group_list[k];
                if (jg==_skip_group_idx) continue;
                Float mp, xp[3];
                if (_use_pred) {
                    const auto& pj = pred_[jg+index_offset_group_];
                    mp = pj.mass;
                    for (int d=0; d<3; d++) xp[d] = pj.pos[d];
                }
                else {
                    const auto& cmj = group_ptr[jg].particles.cm;
                    mp = cmj.mass;
                    for (int d=0; d<3; d++) xp[d] = cmj.pos[d];
                }
                if (!(mp>0.0)) continue;
                Float r2 = Float(0.0);
                for (int d=0; d<3; d++) { const Float dx = xp[d]-_pos_cm[d]; r2 += dx*dx; }
                const int type = (_n_group==2 && group_ptr[jg].particles.getSize()==2) ? 1 : 2;
                const Float ratio = (mp/_mass_cm)*apo3/(r2*sqrt(r2))/manager->groupSwitchTide(type, ns);
                if (ratio>ratio_max) ratio_max = ratio;
            }
            return ratio_max;
        }

        //! unified group-membership criterion (pure state function, time-even)
        /*! decides whether a configuration belongs in one AR group; used by BOTH
            checkNewGroup (form when true) and the break check (dissolve when false),
            so form/break are exact inverses by construction. One entry point, two tests,
            chosen by the candidate itself (never by the calling side), both a
            dimensionless tide-to-binding ratio against R_c(type, N_s):
              1. tidal gate (the inline block below): the tide of each side's own orbit
                 against THIS pair orbit, R_k = (M_other/M_k)(r_apo,k/r_peri,o)^3
                 (BTLogH paper, Eq. 37), merged iff min_k R_k > R_c -- a strongly
                 perturbed hierarchy must stay one group; a penetrating (orbit-crossing)
                 candidate has a large R by construction, so it merges, and only a light
                 perturber (R below R_c) stays split. Scope: BTLogH groups
                 (g_func 1) with at least one side with a bound own orbit and a bound,
                 non-degenerate pair orbit; out of scope (two singles, unbound or
                 degenerate pair orbit, LogH groups) the gate is inert and test 2 applies.
              2. root rule: grouped = (d < r_crit) && (apo <= r_crit || R_env < R_c(S-B)),
                 R_env = pert_out d^3/(m1+m2): the environment's tide on the pair (plan
                 section 3.5, unified 2026-12-23; one rule for bound and unbound pairs
                 alike: R_env is the tide/binding ratio of the relative orbit, which the
                 pair's total mass sets, so no own orbit is needed; the retired slowdown
                 ratio kappa_org >= 1e-2 was mass-scale dependent --
                 R_env <= 1e-4 m1 m2/(m1+m2) -- R_env is not). Tight configurations
                 (apo <= r_crit) stay grouped regardless of the environment; wide ones
                 merge only when the environment is quiet, otherwise the pair waits for
                 the perturber's S-B/B-B approach (the normal cascade).
            The environment estimate lives here, not at the call sites, so both sides
            necessarily use one recipe in the group-c.m. convention (specific external
            acc/pot; formation passes the two-particle mass-weighted average of the
            external field, break passes the group c.m. fields, residual difference
            O(d/L)). On the break side the criterion is evaluated at the group's ROOT
            pair only: the binary tree is re-sorted by binding at every adjust (the
            least-bound pair becomes the root, generateBinaryTree), so a weakening
            member migrates outward until the root criterion or the distance rule
            dissolves the group -- one tree level per break. The former per-node walk
            was removed 2026-12-24: its behavioral footprint on the validation
            population was nil (bitwise), and the residual case it covered (a weak-tide
            inner member below a less-bound outer member) is over-grouping, a
            representation cost, not a correctness issue.
            @param[in] _dr: current separation
            @param[in] _semi,_ecc: pair orbit elements (hyperbolic: _semi < 0)
            @param[in] _r_crit: distance criterion (max of member group radii)
            @param[in] _m1,_m2: pair member masses
            @param[in] _acc_cm[3]: c.m. external acceleration (specific)
            @param[in] _pot_cm: c.m. external potential (specific)
            @param[in] _sub_a,_sub_b: own (root) orbit of each side for the gate; nullptr
            when the side is a single particle (no orbit of its own)
            @param[in] _test_enable: false skips the environment test (grouped if d < r_crit;
            the first adjust after a transition)
            @param[out] _r_env: environment tide in the gate's normalization for logging
            (-1 when the root branch was not reached)
         */
        bool groupedCriterion(const Float _dr, const Float _semi, const Float _ecc, const Float _r_crit,
                              const Float _m1, const Float _m2, const Float* _acc_cm, const Float _pot_cm,
                              const AR::BinaryTree<Tparticle>* _sub_a, const AR::BinaryTree<Tparticle>* _sub_b,
                              const bool _test_enable = true, Float* _r_env = nullptr) const {
            if (_r_env) *_r_env = Float(-1.0);
            if (_dr > _r_crit) return false;
#if defined(AR_G_FUNC) && defined(AR_G_FUNC_BTLOGH)
            // test 1, the tidal gate: in its scope it alone decides. Scope: BTLogH groups
            // (g_func 1) with at least one side with a bound own orbit and a bound,
            // non-degenerate pair orbit; out of scope (or non-BTLogH builds) fall through
            // to the root rule. The boundary was measured for BTLogH groups only.
            if (ar_manager->g_func==1) {
                Float mass_a = _m1, mass_b = _m2;
                // c.m. mass (zero-mass members after an interrupt do not enter); tree root as fallback
                if (_sub_a!=nullptr && !(mass_a>0.0)) mass_a = _sub_a->m1+_sub_a->m2;
                if (_sub_b!=nullptr && !(mass_b>0.0)) mass_b = _sub_b->m1+_sub_b->m2;
                const bool a_bound = _sub_a!=nullptr && _sub_a->semi>0.0 && _sub_a->ecc<1.0 && mass_a>0.0;
                const bool b_bound = _sub_b!=nullptr && _sub_b->semi>0.0 && _sub_b->ecc<1.0 && mass_b>0.0;
                const Float r_peri = _semi*(1.0-_ecc);
                if ((a_bound || b_bound) && _semi>0.0 && r_peri>0.0) {
                    // the tide of each side's own orbit against this pair orbit,
                    // R_k = (M_other/M_k)(r_apo,k/r_peri,o)^3, against R_c(type, N_s)
                    Float r_min = NUMERIC_FLOAT_MAX;
                    if (a_bound) {
                        const Float x = _sub_a->semi*(1.0+_sub_a->ecc)/r_peri;
                        r_min = std::min(r_min, (mass_b/mass_a)*x*x*x);
                    }
                    if (b_bound) {
                        const Float x = _sub_b->semi*(1.0+_sub_b->ecc)/r_peri;
                        r_min = std::min(r_min, (mass_a/mass_b)*x*x*x);
                    }
                    // type 0: single-binary, 1: binary-binary, 2: higher-order (a single side has one member)
                    const int n_a = (_sub_a!=nullptr) ? _sub_a->getMemberN() : 1;
                    const int n_b = (_sub_b!=nullptr) ? _sub_b->getMemberN() : 1;
                    int type;
                    if (a_bound && b_bound) type = (n_a==2 && n_b==2) ? 1 : 2;
                    else type = ((a_bound ? n_a : n_b)==2) ? 0 : 2;
                    return (r_min > manager->groupSwitchTide(type, Float(32.0)/ar_manager->ds_scale));
                }
            }
#else
            (void)_sub_a; (void)_sub_b;
#endif
            const Float apo = (_semi > 0.0) ? _semi*(1.0+_ecc) : NUMERIC_FLOAT_MAX;
            // tight pair, or the first adjust after a transition: keep it grouped
            if (apo <= _r_crit || !_test_enable) return true;
            // no usable c.m. field: keep the pair together (the distance rule decides the rest)
            if (_pot_cm == 0.0) return true;
            // root rule: one environment test for bound and unbound (penetrating) pairs alike
            const Float pert_out = COMM::Binary::calcPertFromForcePot(ar_manager->interaction.gravitational_constant, _acc_cm, _pot_cm);
            const Float r_env = pert_out*_dr*_dr*_dr/(_m1+_m2);
            if (_r_env) *_r_env = r_env;
            return (r_env < manager->groupSwitchTide(0, Float(32.0)/ar_manager->ds_scale));
        }

        //! membership decision for a candidate pair on the formation side
        /*! Input adapter for groupedCriterion: synthesizes the pair orbit, the c.m.-convention
            external field and the gate's side orbits from two scattered Hermite-layer
            objects, with the partner on its one-time state (plan section 3.3: the predicted
            state when it stepped within this block step, otherwise its stored state).
            @param[in] _i: single index or group c.m. index (slot + index_offset_group_), corrected in this step
            @param[in] _j: partner index (single index or group c.m. index)
            @param[in] _pi: state of _i
            @param[in] _pj: stored state of the partner (mass, force and potential source)
            @param[in] _r_crit: distance criterion
            @param[out] _r_env: environment tide in the gate's normalization for logging (-1 when the root branch was not reached)
            \return true: group them
         */
        bool groupSwitchFormCriterion(const int _i, const int _j, const H4Ptcl& _pi, const H4Ptcl* _pj,
                                      const Float _r_crit, Float* _r_env) const {
            // the partner on its one-time state: _j is the Hermite-layer index in both
            // cases -- single index, or group slot + offset
            H4Ptcl pj_buf;
            const H4Ptcl* pj_eval;
            const bool j_single = (_j<index_offset_group_);
            const Float t_j = j_single ? particles[_j].time : groups[_j-index_offset_group_].particles.cm.time;
            if (t_j<time_) { pj_buf = pred_[_j]; pj_eval = &pj_buf; }
            else pj_eval = j_single ? &particles[_j] : &(groups[_j-index_offset_group_].particles.cm);
            Float semi_ij, ecc_ij, dr_ij, drdv_ij;
            AR::BinaryTree<H4Ptcl>::particleToSemiEcc(semi_ij, ecc_ij, dr_ij, drdv_ij, _pi, *pj_eval, ar_manager->interaction.gravitational_constant);
            // c.m.-convention external field (specific; mutual terms cancel
            // in acc and are removed from pot) so the environment estimate inside
            // groupedCriterion matches the break-side group c.m. fields
            const Float mcm_ij = _pi.mass + _pj->mass;
            Float acc_cm[3] = {(_pi.mass*_pi.acc0[0] + _pj->mass*_pj->acc0[0])/mcm_ij,
                               (_pi.mass*_pi.acc0[1] + _pj->mass*_pj->acc0[1])/mcm_ij,
                               (_pi.mass*_pi.acc0[2] + _pj->mass*_pj->acc0[2])/mcm_ij};
            const Float pot_cm = (_pi.mass*_pi.pot + _pj->mass*_pj->pot
                                  + 2.0*ar_manager->interaction.gravitational_constant*_pi.mass*_pj->mass/dr_ij)/mcm_ij;
            // the side orbits are the gate's sides; a single particle has none
            const AR::BinaryTree<Tparticle>* sub_i = nullptr;
            const AR::BinaryTree<Tparticle>* sub_j = nullptr;
            if (_i>=index_offset_group_) sub_i = &(groups[_i-index_offset_group_].info.getBinaryTreeRoot());
            if (_j>=index_offset_group_) sub_j = &(groups[_j-index_offset_group_].info.getBinaryTreeRoot());
            return groupedCriterion(dr_ij, semi_ij, ecc_ij, _r_crit, _pi.mass, _pj->mass, acc_cm, pot_cm,
                                    sub_i, sub_j, true, _r_env);
        }

        // time 
        Float time_;   ///< integrated time 
        Float time_offset_; ///< offset to obtain the real time (real time = time_ + time_offset_)
        Float time_next_min_; ///< the next minimum time 
        Float dt_limit_;  // maximum step size allown for next integration step calculation

        // Energy
        Float energy_init_ref_; // initial energy reference
        HermiteEnergy energy_; // true energy
        HermiteEnergy energy_sd_;  // slowdown energy

        // active particle number
        int n_act_single_;    /// active particle number of singles
        int n_act_group_;    /// active particle number of groups

        // initial particle number
        int n_init_single_;  /// number of singles need to initial
        int n_init_group_;   /// number of groups need to initial

        // group offset
        int index_offset_group_; /// offset of group index in pred_, force_ and time_next_

        // interrupt group 
        //int interrupt_group_dt_sorted_group_index_; /// interrupt group position in index_dt_sorted_group_
        //AR::InterruptBinary<Tparticle> interrupt_binary_; /// interrupt binary tree address
        COMM::List<int> index_group_merger_; /// merger group index
        COMM::List<AR::InterruptBinary<Tparticle>> interrupt_binary_info_list_; /// interrupt binary information list
        // flags
        bool initial_system_flag_; /// flag to indicate whether the system is initialized with all array size defined (reest in initialSystem)
        bool modify_system_flag_;  /// flag to indicate whether the system (group/single) is added/removed (reset in adjustSystemAfterModify)

        // arrays
        // sorted time index list for select active particles
        COMM::List<int> index_dt_sorted_single_; // index of particles with time next sorted order (small to large)
        COMM::List<int> index_dt_sorted_group_; // index list of active groups

        // index list to store the groups with members resolved/only cm in Hermite integration 
        COMM::List<int> index_group_resolve_;   // index of resolved group for integration
        COMM::List<int> index_group_cm_;        // index of group with cm for integration

        // particle prediction, force, time array
        COMM::List<Tparticle> pred_; // predictor
        COMM::List<ForceH4> force_;  // force
        COMM::List<Float> time_next_; // next integrated time of particles
        // per-particle dt-limit radius, indexed like time_next_ (single: k, group c.m.:
        // k+index_offset_group_); application-set geometric datum (<0: none). Consumed
        // only inside calcBlockDt2nd/4th when the acceleration criterion degenerates
        // (zero acceleration or zero jerk): the step is then capped at eta times the
        // flying time ACROSS this radius from the CURRENT particle velocity, so the
        // application (e.g. PeTar changeover) constrains the degenerate case without
        // touching the criterion for particles with a well-defined force scale
        COMM::List<Float> r_dt_limit_;

        // table of mask to show which particles are removed from the integration
        COMM::List<int> index_group_mask_;   // index list to record the masked groups
        COMM::List<bool> table_group_mask_; // bool mask to indicate whether the particle of index (group) (same index of table) is masked (true) or used (false)
        COMM::List<bool> table_single_mask_; // bool mask to indicate whether the particle of index (single) (same index of table) is masked (true) or used (false)

#ifdef ADJUST_GROUP_DEBUG
        //! injection-decomposition instrumentation (SDAR lessons-learned 2026-10-03; design record: git d474412), stderr trace only
        int geid_event_count_;
        struct GEIDForceStash {
            bool valid;
            Float acc0[3], acc1[3], pot, time, dt;
            GEIDForceStash(): valid(false), acc0{0,0,0}, acc1{0,0,0}, pot(0.0), time(0.0), dt(0.0) {}
        };
        COMM::List<GEIDForceStash> geid_force_stash_; // single-indexed force snapshot at group formation (audit #7)

        void geidPrepareStash(const int _nmax) {
            if (geid_force_stash_.getSize()>=_nmax) return;
            if (geid_force_stash_.getMode()==COMM::ListMode::none) {
                geid_force_stash_.setMode(COMM::ListMode::local);
                geid_force_stash_.reserveMem(std::max(_nmax, particles.getSizeMax()));
            }
            // entries beyond the old size are default-constructed (valid=false) by the allocation
            geid_force_stash_.resizeNoInitialize(_nmax);
        }
#endif

    public:
        BlockTimeStep4th step; ///> time step calculator
        HermiteManager<Tacc>* manager; ///< integration manager
        AR::TimeTransformedSymplecticManager<TARacc>* ar_manager; ///< integration manager
        COMM::ParticleGroup<H4Ptcl, Tpcm> particles; // particles
        COMM::List<ARSym> groups; // integrator for sub-groups
        COMM::List<Neighbor<Tparticle>> neighbors; // neighbor information of particles
        Tpert perturber; // external perturber
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
        COMM::ParticleKDTree kdtree; // particle KDTree for neighbor search
#endif
        Tinfo info; ///< information of the system
        Profile profile; // profile to measure the status

        //! check whether parameters values are correct
        /*! \return true: all correct
         */
        bool checkParams() {
            ASSERT(step.checkParams());
            ASSERT(manager!=NULL);
            ASSERT(manager->checkParams());
            ASSERT(ar_manager!=NULL);
            ASSERT(ar_manager->checkParams());
            // defensive constraint: the AR time synchronization tolerance must stay a small
            // fraction of the minimum block step. If it approached or exceeded dt_min, an AR
            // group could finish more than half a block step away from the requested grid
            // time and break the correctTimeRoundOff grid consistency (sample default is
            // 0.25*dt_min; 0.5*dt_min is the hard limit before this can happen).
            ASSERT(ar_manager->time_error_max <= 0.5*step.getDtMin());
            ASSERT(perturber.checkParams());
            ASSERT(info.checkParams());
            return true;
        }

        //! constructor
        HermiteIntegrator(): time_(0.0), time_offset_(0.0), time_next_min_(0.0), dt_limit_(0.0),
                             energy_init_ref_(0.0),
                             energy_(), energy_sd_(),
                             n_act_single_(0), n_act_group_(0), 
                             n_init_single_(0), n_init_group_(0), 
                             index_offset_group_(0), 
                             //interrupt_group_dt_sorted_group_index_(-1), interrupt_binary_(), 
                             index_group_merger_(),
                             interrupt_binary_info_list_(),
                             initial_system_flag_(false), modify_system_flag_(false),
                             index_dt_sorted_single_(), index_dt_sorted_group_(), 
                             index_group_resolve_(), index_group_cm_(), 
                             pred_(), force_(), time_next_(), r_dt_limit_(), 
                             index_group_mask_(), table_group_mask_(), table_single_mask_(),
#ifdef ADJUST_GROUP_DEBUG
                             geid_event_count_(0), geid_force_stash_(),
#endif
                             step(),
                             manager(NULL), ar_manager(NULL), particles(), groups(), neighbors(), perturber(), 
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
                             kdtree(),
#endif
                             info(), profile() {}

        //! clear function
        void clear() {
            time_ = 0.0;
            time_offset_ = 0.0;
            time_next_min_ = 0.0;
            dt_limit_ = 0.0;
            energy_init_ref_ = 0.0;
            energy_.clear();
            energy_sd_.clear();
            n_act_single_ = n_act_group_ = n_init_single_ = n_init_group_ = 0;
            index_offset_group_ = 0;
            //interrupt_group_dt_sorted_group_index_ = -1;
            //interrupt_binary_.clear();
            index_group_merger_.clear();
            interrupt_binary_info_list_.clear();
            initial_system_flag_ = false;
            modify_system_flag_ = false;

            particles.clear();
            groups.clear();
            index_dt_sorted_single_.clear();
            index_dt_sorted_group_.clear();
            index_group_resolve_.clear();
            index_group_cm_.clear();
            index_group_mask_.clear();
            table_group_mask_.clear();
            table_single_mask_.clear();
            pred_.clear();
            force_.clear();
            time_next_.clear();
            r_dt_limit_.clear();
            neighbors.clear();
            perturber.clear();
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            kdtree.clear();
#endif            
            info.clear();
            profile.clear();
        }

        //! reserve memory for system
        /*! The memory size depends in the particles and groups memory sizes, thus particles and groups are reserved first
         */
        void reserveIntegratorMem() {
            // reserve memory
            const int nmax = particles.getSizeMax();
            const int nmax_group = groups.getSizeMax();
            const int nmax_tot = nmax + nmax_group;
            ASSERT(nmax>0);

            index_dt_sorted_single_.setMode(COMM::ListMode::local);
            index_dt_sorted_group_.setMode(COMM::ListMode::local);
            index_group_merger_.setMode(COMM::ListMode::local);
            index_group_resolve_.setMode(COMM::ListMode::local);
            index_group_cm_.setMode(COMM::ListMode::local);
            index_group_mask_.setMode(COMM::ListMode::local);
            table_group_mask_.setMode(COMM::ListMode::local);
            table_single_mask_.setMode(COMM::ListMode::local);
            pred_.setMode(COMM::ListMode::local);
            force_.setMode(COMM::ListMode::local);
            time_next_.setMode(COMM::ListMode::local);
            r_dt_limit_.setMode(COMM::ListMode::local);
            neighbors.setMode(COMM::ListMode::local);

            index_group_merger_.reserveMem(nmax_group);
            interrupt_binary_info_list_.setMode(COMM::ListMode::local);
            interrupt_binary_info_list_.reserveMem(nmax_group);
            
            index_dt_sorted_single_.reserveMem(nmax);
            index_dt_sorted_group_.reserveMem(nmax_group);

            index_group_resolve_.reserveMem(nmax_group);
            index_group_cm_.reserveMem(nmax_group);

            index_group_mask_.reserveMem(nmax_group);
            table_group_mask_.reserveMem(nmax_group);
            table_single_mask_.reserveMem(nmax);

            // total allocation size includes both single and group c.m. size
            index_offset_group_ = nmax;
            pred_.reserveMem(nmax_tot);
            force_.reserveMem(nmax_tot);
            time_next_.reserveMem(nmax_tot);
            r_dt_limit_.reserveMem(nmax_tot);

            // reserve for neighbor list
            neighbors.reserveMem(nmax);
            /* Single objects do not need neighbor list            
            auto* nb_ptr = neighbors.getDataAddress();
            for (int i=0; i<nmax; i++) {
                nb_ptr[i].neighbor_address.setMode(COMM::ListMode::local);
                nb_ptr[i].neighbor_address.reserveMem(nmax_tot);
            }
            */    
        }

    private:
        //! Calculate 2nd order time step for lists particles 
        /*! Calculate 2nd order time step 
          @param[in] _index_single: active particle index for singles
          @param[in] _n_single: number of active singles
          @param[in] _index_group: active particle index for groups
          @param[in] _n_group: number of active groups
          @param[in] _dt_limit: time step limit
        */
        void calcDt2ndList(const int* _index_single,
                           const int _n_single,
                           const int* _index_group,
                           const int _n_group,
                           const Float _dt_limit) {
            ASSERT(manager!=NULL);
            // for single
            for (int i=0; i<_n_single; i++){
                const int k = _index_single[i];
                const Float* acc0 = force_[k].acc0;
                const Float* acc1 = force_[k].acc1;
                const Float dt = step.calcBlockDt2nd(acc0, acc1, _dt_limit, particles[k].vel, r_dt_limit_[k]);
                particles[k].dt = dt;
                neighbors[k].initial_step_flag = false;
            }
            // for group
            for (int i=0; i<_n_group; i++) {
                const int k = _index_group[i];
                const int kf = k + index_offset_group_;
                const Float* acc0 = force_[kf].acc0;
                const Float* acc1 = force_[kf].acc1;
                const Float dt = step.calcBlockDt2nd(acc0, acc1, std::min(_dt_limit, groups[k].info.dt_limit), groups[k].particles.cm.vel, r_dt_limit_[kf]);
                groups[k].particles.cm.dt = dt;
                groups[k].perturber.initial_step_flag = false;
            }
        }



        //! predict particles to the time
        /*! @param[in] _time_pred: time for prediction
         */
        void predictAll(const Float _time_pred) {
            static thread_local const Float inv3 = 1.0 / 3.0;
            // single
            const int n_single = index_dt_sorted_single_.getSize();
            ASSERT(n_single <= particles.getSize());
            const auto* ptcl = particles.getDataAddress();
            auto* pred = pred_.getDataAddress();
            for (int k=0; k<n_single; k++){
                const int i = index_dt_sorted_single_[k];
                const Float dt = _time_pred - ptcl[i].time;
                ASSERT(i<particles.getSize());
                ASSERT(i>=0);
                pred[i].pos[0] = ptcl[i].pos[0] + dt*(ptcl[i].vel[0]  + 0.5*dt*(ptcl[i].acc0[0] + inv3*dt*ptcl[i].acc1[0]));
                pred[i].pos[1] = ptcl[i].pos[1] + dt*(ptcl[i].vel[1]  + 0.5*dt*(ptcl[i].acc0[1] + inv3*dt*ptcl[i].acc1[1]));
                pred[i].pos[2] = ptcl[i].pos[2] + dt*(ptcl[i].vel[2]  + 0.5*dt*(ptcl[i].acc0[2] + inv3*dt*ptcl[i].acc1[2]));

                pred[i].vel[0] = ptcl[i].vel[0] + dt*(ptcl[i].acc0[0] + 0.5*dt*ptcl[i].acc1[0]);
                pred[i].vel[1] = ptcl[i].vel[1] + dt*(ptcl[i].acc0[1] + 0.5*dt*ptcl[i].acc1[1]);
                pred[i].vel[2] = ptcl[i].vel[2] + dt*(ptcl[i].acc0[2] + 0.5*dt*ptcl[i].acc1[2]);

                pred[i].mass = ptcl[i].mass;
            }
            // group
            const int n_group = index_dt_sorted_group_.getSize();
            ASSERT(n_group <= groups.getSize());
            auto* group_ptr = groups.getDataAddress();
            for (int k=0; k<n_group; k++) {
                const int i = index_dt_sorted_group_[k];
                ASSERT(i<groups.getSize());
                ASSERT(i>=0);
                const auto& pcm = group_ptr[i].particles.cm;
                const Float dt = _time_pred - pcm.time;
                ASSERT(dt>=0.0);
                // group predictor is after single predictor with offset n_single
                auto& predcm = pred[i+index_offset_group_];
                predcm.pos[0] = pcm.pos[0] + dt*(pcm.vel[0]  + 0.5*dt*(pcm.acc0[0] + inv3*dt*pcm.acc1[0]));
                predcm.pos[1] = pcm.pos[1] + dt*(pcm.vel[1]  + 0.5*dt*(pcm.acc0[1] + inv3*dt*pcm.acc1[1]));
                predcm.pos[2] = pcm.pos[2] + dt*(pcm.vel[2]  + 0.5*dt*(pcm.acc0[2] + inv3*dt*pcm.acc1[2]));

                predcm.vel[0] = pcm.vel[0] + dt*(pcm.acc0[0] + 0.5*dt*pcm.acc1[0]);
                predcm.vel[1] = pcm.vel[1] + dt*(pcm.acc0[1] + 0.5*dt*pcm.acc1[1]);
                predcm.vel[2] = pcm.vel[2] + dt*(pcm.acc0[2] + 0.5*dt*pcm.acc1[2]);

                predcm.mass = pcm.mass;
            }

#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            if (kdtree.isParticleTreeBuilt() || kdtree.isGroupTreeBuilt() || (n_single + n_group > manager->kdtree_n_particles_min)) {
                kdtree.clear();
                // gather particle and group pointers
                kdtree.addParticles(pred_, &index_dt_sorted_single_);
                kdtree.addGroups(&(pred[index_offset_group_]), &index_dt_sorted_group_);
            }
#endif
        }

        //! correct particle and calculate step 
        /*! Correct particle and calculate next time step
          @param[in] _pi: particle to corect
          @param[in] _fi: force for correction
          @param[in] _dt_limit: maximum step size allown
          @param[in] _vel: particle velocity for the degenerate-branch crossing bound
          @param[in] _r_dt_limit: dt-limit radius for the degenerate-branch crossing bound
          @param[in] _inti_step_flag: true: only calculate dt 2nd instead of 4th
         */
        template <class Tvec>
        void correctAndCalcDt4thOne(H4Ptcl& _pi, ForceH4& _fi, const Float _dt_limit, const Tvec& _vel, const Float _r_dt_limit, const bool _init_step_flag) {
            static thread_local const Float inv3 = 1.0 / 3.0;
            const Float dt = _pi.dt;
            const Float h = 0.5 * dt;
            const Float hinv = 2.0 / dt;
            const Float A0p[3] = {_fi.acc0[0] + _pi.acc0[0], _fi.acc0[1] + _pi.acc0[1], _fi.acc0[2] + _pi.acc0[2]};
            const Float A0m[3] = {_fi.acc0[0] - _pi.acc0[0], _fi.acc0[1] - _pi.acc0[1], _fi.acc0[2] - _pi.acc0[2]};
            const Float A1p[3] = {(_fi.acc1[0] + _pi.acc1[0])*h, (_fi.acc1[1] + _pi.acc1[1])*h, (_fi.acc1[2] + _pi.acc1[2])*h};
            const Float A1m[3] = {(_fi.acc1[0] - _pi.acc1[0])*h, (_fi.acc1[1] - _pi.acc1[1])*h, (_fi.acc1[2] - _pi.acc1[2])*h};

            const Float vel_new[3] = {_pi.vel[0] + h*( A0p[0] - inv3*A1m[0] ), 
                                      _pi.vel[1] + h*( A0p[1] - inv3*A1m[1] ), 
                                      _pi.vel[2] + h*( A0p[2] - inv3*A1m[2] )};
            _pi.pos[0] += h*( (_pi.vel[0] + vel_new[0]) + h*(-inv3*A0m[0]));
            _pi.pos[1] += h*( (_pi.vel[1] + vel_new[1]) + h*(-inv3*A0m[1]));
            _pi.pos[2] += h*( (_pi.vel[2] + vel_new[2]) + h*(-inv3*A0m[2]));

            _pi.vel[0] = vel_new[0];
            _pi.vel[1] = vel_new[1];
            _pi.vel[2] = vel_new[2];

            _pi.acc0[0] = _fi.acc0[0];
            _pi.acc0[1] = _fi.acc0[1];
            _pi.acc0[2] = _fi.acc0[2];

            _pi.acc1[0] = _fi.acc1[0];
            _pi.acc1[1] = _fi.acc1[1];
            _pi.acc1[2] = _fi.acc1[2];

            _pi.time += dt;

            const Float acc3[3] = {(1.5*hinv*hinv*hinv) * (A1p[0] - A0m[0]),
                                   (1.5*hinv*hinv*hinv) * (A1p[1] - A0m[1]),
                                   (1.5*hinv*hinv*hinv) * (A1p[2] - A0m[2])};
            const Float acc2[3] = {(0.5*hinv*hinv) * A1m[0] + h*acc3[0], 
                                   (0.5*hinv*hinv) * A1m[1] + h*acc3[1], 
                                   (0.5*hinv*hinv) * A1m[2] + h*acc3[2]};

#ifdef HERMITE_DEBUG_ACC
            _pi.acc2[0] = acc2[0];
            _pi.acc2[1] = acc2[1];
            _pi.acc2[2] = acc2[2];

            _pi.acc3[0] = acc3[0];
            _pi.acc3[1] = acc3[1];
            _pi.acc3[2] = acc3[2];
#endif

            _pi.pot = _fi.pot;

            const Float dt_old = _pi.dt;
            if(_init_step_flag) {
                _pi.dt = step.calcBlockDt2nd(_pi.acc0, _pi.acc1, _dt_limit, _vel, _r_dt_limit);
#ifdef HERMITE_DEBUG
                std::cerr<<"Initial step flag on: pi.id: "<<_pi.id<<" step size: "<<_pi.dt<<" time: "<<_pi.time<<std::endl;
#endif                
            }
            else _pi.dt = step.calcBlockDt4th(_pi.acc0, _pi.acc1, acc2, acc3, _dt_limit, _vel, _r_dt_limit);

            ASSERT((dt_old > 0.0 && _pi.dt >0.0));
            (void)dt_old;
        }

        //! correct particle and calculate step 
        /*! Correct particle and calculate next time step
          @param[in] _index_single: active particle index for singles
          @param[in] _n_single: number of active singles
          @param[in] _index_group: active particle index for groups
          @param[in] _n_group: number of active groups
          @param[in] _dt_limit: time step maximum
        */
        void correctAndCalcDt4thList(const int* _index_single,
                                     const int _n_single,
                                     const int* _index_group,
                                     const int _n_group,
                                     const Float _dt_limit) {
            ASSERT(_n_single<=index_dt_sorted_single_.getSize());
            ASSERT(_n_group<=index_dt_sorted_group_.getSize());

            // single
            auto* ptcl = particles.getDataAddress();
            ForceH4* force = force_.getDataAddress();
            for(int i=0; i<_n_single; i++){
                const int k = _index_single[i];
                correctAndCalcDt4thOne(ptcl[k], force[k], _dt_limit, ptcl[k].vel, r_dt_limit_[k], neighbors[k].initial_step_flag);
                neighbors[k].initial_step_flag = false;
            }
            // group
            auto* group_ptr = groups.getDataAddress();
            for(int i=0; i<_n_group; i++) {
                const int k = _index_group[i];
                auto& groupi = group_ptr[k];
                correctAndCalcDt4thOne(groupi.particles.cm, force[k+index_offset_group_], std::min(_dt_limit, groupi.info.dt_limit), groupi.particles.cm.vel, r_dt_limit_[k+index_offset_group_], groupi.perturber.initial_step_flag);
                groupi.perturber.initial_step_flag = false;
                //groupi.correctCenterOfMassDrift();
            }
        }

        //! check whether group need to resolve
        /*! Resolve condition (plan item 12, attempt 2, 2026-12-25): a group's members are
          resolved -- the cross-group forces use the member-sum c.m. force and the member pair
          kernels -- while the strongest tide the other objects exert on the group's orbit at
          its apoapsis reaches the boundary, calcFarPertTideRatio >= 1; below it the group is
          a point mass at its predicted c.m. (the monopole truncation is then at most the
          boundary scale, ~R_c^(2/3) in relative force). The group keeps its AR representation
          in both states, so nothing toggles membership (the attempt-1 formation gate did,
          and its form/break chatter failed validation). Evaluated once per block step for
          the active groups, after predictAll: the scan sees one instant. The root orbit is
          the one from the last tree generation (at most one adjust stale); an unbound root
          (a group that is dissolving) uses its current separation as the extent. The flip
          bookkeeping is in Neighbor::checkGroupResolve.
          @param[in] _n_group: number of groups in index_dt_sorted_group_ to check
         */
        void checkGroupResolve(const int _n_group) {
            if(_n_group==0) return;
            ASSERT(_n_group<=index_dt_sorted_group_.getSize());
            for (int i=0; i<_n_group; i++) {
                const int k = index_dt_sorted_group_[i];
                auto& groupk = groups[k];
                const auto& bin_root = groupk.info.getBinaryTreeRoot();
                const int n_a = bin_root.isMemberTree(0) ? bin_root.getMemberAsTree(0)->getMemberN() : 1;
                const int n_b = bin_root.isMemberTree(1) ? bin_root.getMemberAsTree(1)->getMemberN() : 1;
                const Float apo = (bin_root.semi>0.0) ? bin_root.semi*(1.0+bin_root.ecc) : bin_root.r;
                const auto& pcm = pred_[k+index_offset_group_];
                Float pos_cm[3];
                for (int d=0; d<3; d++) pos_cm[d] = pcm.pos[d];
                const Float ratio = calcFarPertTideRatio(pos_cm, pcm.mass, apo, n_a+n_b, nullptr, 0, k, true);
                groupk.perturber.checkGroupResolve(ratio >= 1.0);
            }
        }

        //! Generate j particle list from groups for force calculation
        /*! check group status, if the components are need to resolve, writeback the data with slowdown velocity, save the index to _index_group_resolve list, otherwisde save to _index_group_cm list
          @param[in]: _write_back_flag: if true, write back slowdown particles from groups, otherwise only record group index
         */
        void writeBackResolvedGroupAndCreateJParticleList(const bool _write_back_flag) {
            index_group_resolve_.resizeNoInitialize(0);
            index_group_cm_.resizeNoInitialize(0);
            const int n_group_org = index_dt_sorted_group_.getSize();
            auto* group_ptr = groups.getDataAddress();
            auto* ptcl = pred_.getDataAddress();
            for (int i=0; i<n_group_org; i++) {
                int k = index_dt_sorted_group_[i];
                ASSERT(k<groups.getSize());
                ASSERT(k>=0);
                auto& group_k = group_ptr[k];
                if (group_k.perturber.need_resolve_flag) {
                    if (_write_back_flag) group_k.writeBackSlowDownParticles(ptcl[k+index_offset_group_]);
                    index_group_resolve_.addMember(k);
                }
                else index_group_cm_.addMember(k);
            }
        }

        //! Insert particle index in an existed or new group
        /*! Used for checkNewGroup, if particle _i, _j are already in new groups found before, insert _i or _j into this group, otherwise make new group
          @param[in] _i: particle index _i
          @param[in] _j: particle index _j
          @param[in,out] _used_mask: mask table recored whether index is used in which group
          @param[in,out] _new_group_particle_index_origin: particle index (for hermite particle data) of new group members
          @param[in,out] _new_n_group_offset:  group member boundary, first value is defined already 
          @param[in,out] _new_n_particle: total number of new member particles 
          @param[in,out] _new_n_group: number of new group
          @param[in,out] _break_group_index_with_offset:   break group index in groups
          @param[out] _n_break_no_add: number of break groups without adding new particles
          @param[in] _n_break:   number of break groups
         */
        void insertParticleIndexToGroup(const int _i, 
                                        const int _j, 
                                        int* _used_mask, 
                                        int* _new_group_particle_index_origin,
                                        int* _new_n_group_offset, 
                                        int& _new_n_particle,
                                        int& _new_n_group,
                                        int* _break_group_index_with_offset,
                                        int& _n_break_no_add,
                                        const int _n_break) {
            int insert_group=-1, insert_index=-1;
            if(_used_mask[_i]>=0) {
                insert_group = _used_mask[_i];
                insert_index = _j;
            }
            else if(_used_mask[_j]>=0) {
                insert_group = _used_mask[_j];
                insert_index = _i;
            }
            // the case of merging group
            if(insert_group>=0) {
                // check insert particle number
                int insert_n = 1;
                if (insert_index>=index_offset_group_) insert_n = groups[insert_index-index_offset_group_].particles.getSize();
                
                // shift the first insert_n index in last group to last 
                int last_group_offset = _new_n_group_offset[_new_n_group-1];
                for (int j=0; j<insert_n; j++) 
                    _new_group_particle_index_origin[_new_n_particle++] = _new_group_particle_index_origin[last_group_offset+j];

                // in the case insert_group is not the last group, shift the offset and also the first insert_n index of each group into right group.
                if(insert_group<_new_n_group-1) {
                    for (int k=_new_n_group-1; k>insert_group; k--) {
                        int k0_group_offset = _new_n_group_offset[k-1];
                        for (int j=0; j<insert_n; j++) 
                            _new_group_particle_index_origin[_new_n_group_offset[k]++] = _new_group_particle_index_origin[k0_group_offset+j];
                    }
                }
                // replace the first position of insert_group with insert ptcl
                int insert_group_offset=_new_n_group_offset[insert_group];
                if(insert_n>1) {
                    auto& group = groups[insert_index-index_offset_group_];
                    for (int j=0; j<insert_n; j++) 
                        _new_group_particle_index_origin[insert_group_offset++] = group.info.particle_index[j];
                    // add group index to break list
                    _break_group_index_with_offset[_n_break+_n_break_no_add] = insert_index;
                    _n_break_no_add++;
                }
                else _new_group_particle_index_origin[insert_group_offset] = insert_index;
                _used_mask[insert_index] = insert_group;
            }
            else {   // new group case
                _new_n_group_offset[_new_n_group] = _new_n_particle;
                if (_i>=index_offset_group_) {
                    auto& group = groups[_i-index_offset_group_];
                    int insert_n = group.particles.getSize();
                    for (int j=0; j<insert_n; j++)
                        _new_group_particle_index_origin[_new_n_particle++] = group.info.particle_index[j];
                    // add group index to break list
                    _break_group_index_with_offset[_n_break+_n_break_no_add] = _i;
                    _n_break_no_add++;
                }
                else _new_group_particle_index_origin[_new_n_particle++] = _i;
                // used mask regist the current staying group of particle _i
                _used_mask[_i] = _new_n_group;

                if (_j>=index_offset_group_) {
                    auto& group = groups[_j-index_offset_group_];
                    int insert_n = group.particles.getSize();
                    for (int j=0; j<insert_n; j++)
                        _new_group_particle_index_origin[_new_n_particle++] = group.info.particle_index[j];
                    // add group index to break list
                    _break_group_index_with_offset[_n_break+_n_break_no_add] = _j;
                    _n_break_no_add++;
                }
                else _new_group_particle_index_origin[_new_n_particle++] = _j;
                // used mask regist the current staying group of particle _j
                _used_mask[_j] = _new_n_group;
  
                _new_n_group++;
            }
        }

        //! calculate one particle interaction from all singles and groups
        /*! Neighbor information is also updated
          @param[out] _fi: acc and jerk of particle i
          @param[out] _nbi: neighbor information of i
          @param[in] _pi: i particle
          @param[in] _pid: i particle id
        */
        template <class Tpi>
        inline void calcOneSingleAccJerkNB(ForceH4 &_fi, 
                                           Neighbor<Tparticle> &_nbi,
                                           const Tpi &_pi,
                                           const int _pid) {
            // clear force
            _fi.clear();
            _nbi.resetNeighbor();

            // Pointers for direct access inside lambda
            auto* ptcl = pred_.getDataAddress();
            auto* group_ptr = groups.getDataAddress();

#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            // Flag to determine if we need to fallback to list-based loop (for non-KDTree cases)
            bool use_list_search_single = true, use_list_search_group = true;
            // 1. Search Particles and Calculate Force Immediately
            if (kdtree.isParticleTreeBuilt()) {
                use_list_search_single = false;
                kdtree.searchNeighborParticlesApply(_pi, [&](int j) {
                    // Lambda for Particle Interaction
                    // Note: KDTree might return self, so we check ID
                    const auto& pj = ptcl[j];
                    if (_pid == pj.id) return; 
                    if (pj.mass == 0) return;

                    Float r2 = manager->interaction.calcAccJerkPairSingleSingle(_fi, _pi, pj);
                    ASSERT(r2 > 0.0);
                    _nbi.checkAndAddNeighborSingle(r2, particles[j], neighbors[j], j);
                    profile.hermite_single_interact_count++;
                });
            }

            // 2. Search Groups and Calculate Force Immediately
            if (kdtree.isGroupTreeBuilt()) {
                use_list_search_group = false;
                kdtree.searchNeighborGroupsApply(_pi, [&](int j) {
                    // Lambda for Group Interaction
                    auto& groupj = group_ptr[j];
                    if (_pid == groupj.particles.cm.id) return;
                    if (groupj.particles.cm.mass == 0) return;

                    if (groupj.perturber.need_resolve_flag) {
                        // Resolved Group Logic
                        Float r2 = manager->interaction.calcAccJerkPairSingleGroupMember(_fi, _pi, groupj);
                        ASSERT(r2 > 0.0);
                        _nbi.checkAndAddNeighborGroup(r2, groupj, j + index_offset_group_);
                    } else {
                        // CM Group Logic
                        const auto& pj = ptcl[j + index_offset_group_];
                        Float r2 = manager->interaction.calcAccJerkPairSingleGroupCM(_fi, _pi, groupj, pj);
                        ASSERT(r2 > 0.0);
                        _nbi.checkAndAddNeighborGroup(r2, groupj, j + index_offset_group_);
                    }
                    profile.hermite_group_interact_count++;
                });
            }

            if (use_list_search_single) {
#endif
                // ... existing list-based logic (Brute Force) ...
                int* single_list = index_dt_sorted_single_.getDataAddress();
                int n_single = index_dt_sorted_single_.getSize();
                // ... (rest of the original loop code)
                
                for (int i=0; i<n_single; i++) {
                    const int j = single_list[i];
                    // ...
                    const auto& pj = ptcl[j];
                    if (_pid==pj.id) continue;
                    if (pj.mass==0) continue;
                    Float r2 = manager->interaction.calcAccJerkPairSingleSingle(_fi, _pi, pj);
                    ASSERT(r2>0.0);
                    _nbi.checkAndAddNeighborSingle(r2, particles[j], neighbors[j], j);
                    profile.hermite_single_interact_count++;
                }
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            }
            if (use_list_search_group) {
#endif
                
                // ... (Group loops) ...
                int* group_resolve_list = index_group_resolve_.getDataAddress();
                int n_group_resolve = index_group_resolve_.getSize();
                for (int i=0; i<n_group_resolve; i++) {
                    const int j =group_resolve_list[i];
                    auto& groupj = group_ptr[j];
                    if (_pid==groupj.particles.cm.id) continue;
                    if (groupj.particles.cm.mass==0) continue;
                    Float r2 = manager->interaction.calcAccJerkPairSingleGroupMember(_fi, _pi, groupj);
                    ASSERT(r2>0.0);
                    _nbi.checkAndAddNeighborGroup(r2, groupj, j+index_offset_group_);
                    profile.hermite_group_interact_count++;
                }

                int* group_cm_list = index_group_cm_.getDataAddress();
                int n_group_cm = index_group_cm_.getSize();
                for (int i=0; i<n_group_cm; i++) {
                    const int j = group_cm_list[i];
                    auto& groupj = group_ptr[j];
                    if (_pid==groupj.particles.cm.id) continue;
                    if (groupj.particles.cm.mass==0) continue;
                    const auto& pj = ptcl[j+index_offset_group_];
                    Float r2 = manager->interaction.calcAccJerkPairSingleGroupCM(_fi, _pi, groupj, pj);
                    ASSERT(r2>0.0);
                    _nbi.checkAndAddNeighborGroup(r2, groupj, j+index_offset_group_);
                    profile.hermite_group_interact_count++;
                }
#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE                
            }
#endif

#ifdef HERMITE_PERT_FORCE
            // perturber
            manager->interaction.calcAccJerkPerturber(_fi, _pi, particles.cm, perturber);
#endif
        }

        //! calculate one cm group interaction from all singles and groups
        /*! Neighbor information is also updated
          @param[out] _fi: acc and jerk of particle i
          @param[out] _groupi: group i 
          @param[in] _pi: predicted group i cm 
        */
        template <class Tpi, class Tgroupi>
        inline void calcOneGroupCMAccJerkNB(ForceH4 &_fi, 
                                             Tgroupi &_groupi, 
                                             const Tpi &_pi) {
            // clear force
            _fi.clear();
            auto& nbi = _groupi.perturber;
            nbi.resetNeighbor();

            // single list
            const int* single_list = index_dt_sorted_single_.getDataAddress();
            const int n_single = index_dt_sorted_single_.getSize();
            auto* ptcl = pred_.getDataAddress();
            for (int i=0; i<n_single; i++) {
                const int j = single_list[i];
                ASSERT(j<pred_.getSize());
                const auto& pj = ptcl[j];
                if (_pi.id==pj.id) continue;
                if (pj.mass==0.0) continue;
                Float r2 = manager->interaction.calcAccJerkPairGroupCMSingle(_fi, _groupi, _pi, pj);
                ASSERT(r2>0.0);
                nbi.checkAndAddNeighborSingle(r2, particles[j], neighbors[j], j);
            }

            auto* group_ptr = groups.getDataAddress();

            // resolved group list
            const int n_group_resolve = index_group_resolve_.getSize();
            for (int i=0; i<n_group_resolve; i++) {
                const int j =index_group_resolve_[i];
                auto& groupj = group_ptr[j];
                if(_pi.id==groupj.particles.cm.id) continue;
                if (groupj.particles.cm.mass==0.0) continue;
                Float r2 = manager->interaction.calcAccJerkPairGroupCMGroupMember(_fi, _groupi, _pi, groupj);
                ASSERT(r2>0.0);
                nbi.checkAndAddNeighborGroup(r2, groupj, j+index_offset_group_);
            }

            // cm group list
            const int n_group_cm = index_group_cm_.getSize();
            for (int i=0; i<n_group_cm; i++) {
                const int j = index_group_cm_[i];
                auto& groupj = group_ptr[j];
                if (_pi.id==groupj.particles.cm.id) continue;
                if (groupj.particles.cm.mass==0.0) continue;
                // used predicted particle instead of original cm
                const auto& pj = ptcl[j+index_offset_group_];
                ASSERT(j+index_offset_group_<pred_.getSize());
                Float r2 = manager->interaction.calcAccJerkPairGroupCMGroupCM(_fi, _groupi, _pi, groupj, pj);
                ASSERT(r2>0.0);
                nbi.checkAndAddNeighborGroup(r2, groupj, j+index_offset_group_);
            }
            ASSERT(nbi.n_neighbor_group + nbi.n_neighbor_single == nbi.neighbor_address.getSize());

#ifdef HERMITE_PERT_FORCE
            // perturber
            manager->interaction.calcAccJerkPerturber(_fi, _pi, particles.cm, perturber);
#endif
        }        

        //! calculate one resolved group interaction from all singles and groups
        /*! Neighbor information is also updated
          @param[out] _fi: acc and jerk of particle i
          @param[out] _groupi: group i 
          @param[in] _pi: predicted group i cm 
        */
        template <class Tpi, class Tgroupi>
        inline void calcOneGroupMemberAccJerkNB(ForceH4 &_fi, 
                                                Tgroupi &_groupi, 
                                                const Tpi &_pi) {
            auto& nbi = _groupi.perturber;
            nbi.resetNeighbor();
            
            // only get neighbors
            // single list
            const int* single_list = index_dt_sorted_single_.getDataAddress();
            const int n_single = index_dt_sorted_single_.getSize();
            auto* ptcl = pred_.getDataAddress();
            for (int i=0; i<n_single; i++) {
                const int j = single_list[i];
                ASSERT(j<pred_.getSize());
                const auto& pj = ptcl[j];
                if (pj.mass==0.0) continue;
                ASSERT(_pi.id!=pj.id);
                Float r2 = manager->interaction.calcR2Pair(_pi, pj);
                ASSERT(r2>0.0);
                nbi.checkAndAddNeighborSingle(r2, particles[j], neighbors[j], j);
            }

            auto* group_ptr = groups.getDataAddress();

            // resolved group list
            const int n_group_resolve = index_group_resolve_.getSize();
            for (int i=0; i<n_group_resolve; i++) {
                const int j =index_group_resolve_[i];
                // used predicted particle instead of original cm
                const auto& pj = ptcl[j+index_offset_group_];
                auto& groupj = group_ptr[j];
                if(_pi.id==pj.id) continue;
                if (pj.mass==0.0) continue;
                Float r2 = manager->interaction.calcR2Pair(_pi, pj);
                ASSERT(r2>0.0);
                nbi.checkAndAddNeighborGroup(r2, groupj, j+index_offset_group_);
            }

            // cm group list
            const int n_group_cm = index_group_cm_.getSize();
            for (int i=0; i<n_group_cm; i++) {
                const int j = index_group_cm_[i];
                auto& groupj = group_ptr[j];
                // used predicted particle instead of original cm
                const auto& pj = ptcl[j+index_offset_group_];
                if (pj.mass==0.0) continue;
                ASSERT(_pi.id!=pj.id);
                ASSERT(j+index_offset_group_<pred_.getSize());
                Float r2 = manager->interaction.calcR2Pair(_pi, pj);
                ASSERT(r2>0.0);
                nbi.checkAndAddNeighborGroup(r2, groupj, j+index_offset_group_);
            }
            ASSERT(nbi.n_neighbor_group + nbi.n_neighbor_single == nbi.neighbor_address.getSize());
            
            // clear force
            _fi.clear();
            auto* force_ptr = force_.getDataAddress();
            auto* neighbor_ptr = neighbors.getDataAddress();
            auto* member_adr = _groupi.particles.getOriginAddressArray();
            const int n_member = _groupi.particles.getSize();
#ifdef HERMITE_DEBUG
            Float mcm = 0.0;
#endif
            for (int j=0; j<n_member; j++) {
                // get particle index from memory address offset
                //const int kj = int((Tparticle*)member_adr[j]-ptcl);
                const int kj = _groupi.info.particle_index[j];
                ASSERT(kj<particles.getSize());
                ASSERT(kj>=0);
                auto& pkj = *(Tparticle*)member_adr[j];
                ASSERT((void*)member_adr[j]==(void*)&particles[kj]);
                auto& fkj = force_ptr[kj];
                auto& nbkj = neighbor_ptr[kj];
                calcOneSingleAccJerkNB(fkj, nbkj, pkj, _pi.id);

                // replace the cm. force with the summation of members
                _fi.acc0[0] += pkj.mass * fkj.acc0[0]; 
                _fi.acc0[1] += pkj.mass * fkj.acc0[1]; 
                _fi.acc0[2] += pkj.mass * fkj.acc0[2]; 

                _fi.acc1[0] += pkj.mass * fkj.acc1[0]; 
                _fi.acc1[1] += pkj.mass * fkj.acc1[1]; 
                _fi.acc1[2] += pkj.mass * fkj.acc1[2]; 

                _fi.pot += pkj.mass * fkj.pot;
#ifdef HERMITE_DEBUG
                mcm += pkj.mass;
#endif
            }
#ifdef HERMITE_DEBUG
            ASSERT(abs(mcm-_pi.mass)<1e-10);
#endif
            _fi.acc0[0] /= _pi.mass;
            _fi.acc0[1] /= _pi.mass;
            _fi.acc0[2] /= _pi.mass;

            _fi.acc1[0] /= _pi.mass;
            _fi.acc1[1] /= _pi.mass;
            _fi.acc1[2] /= _pi.mass;

            _fi.pot /= _pi.mass;

        }
        
        //! Calculate acc and jerk for lists of particles from all particles and update neighbor lists
        /*! 
          @param[in] _index_single: active particle index for singles
          @param[in] _n_single: number of active singles
          @param[in] _index_group: active particle index for groups
          @param[in] _n_group: number of active groups
        */
        inline void calcAccJerkNBList(const int* _index_single,
                                      const int  _n_single,
                                      const int* _index_group,
                                      const int  _n_group) {

            // predictor 
            //auto* ptcl = particles.getDataAddress();
            auto* pred_ptr = pred_.getDataAddress();
            auto* force_ptr = force_.getDataAddress();
            auto* neighbor_ptr = neighbors.getDataAddress();
            

            #pragma omp parallel for
            for (int k=0; k<_n_single; k++) {
                const int i = _index_single[k];
                auto& pi = pred_ptr[i];
                auto& fi = force_ptr[i];
                auto& nbi = neighbor_ptr[i];
                calcOneSingleAccJerkNB(fi, nbi, pi, pi.id);
            }

            // for group active particles
            auto* group_ptr = groups.getDataAddress();
            
            #pragma omp parallel for
            for (int k=0; k<_n_group; k++) {
                const int i = _index_group[k];
                auto& groupi = group_ptr[i];
                // use predictor of cm
                auto& pi = pred_ptr[i+index_offset_group_];
                auto& fi = force_ptr[i+index_offset_group_];
                if (groupi.particles.cm.mass>0) {
                    if (groupi.perturber.need_resolve_flag) calcOneGroupMemberAccJerkNB(fi, groupi, pi);
                    else calcOneGroupCMAccJerkNB(fi, groupi, pi);
                }
                else calcOneSingleAccJerkNB(fi, groupi.perturber, pi, pi.id);
            }
        }

        //! update time next 
        /*! update time_next array for a list of particles
          @param[in] _index_single: active particle index for singles
          @param[in] _n_single: number of active singles
          @param[in] _index_group: active particle index for groups
          @param[in] _n_group: number of active groups
        */
        void updateTimeNextList(const int* _index_single,
                                const int _n_single,
                                const int* _index_group,
                                const int _n_group) {
            // for single
            for (int i=0; i<_n_single; i++){
                const int k = _index_single[i];
                ASSERT(k<time_next_.getSize());
                time_next_[k] = step.correctTimeRoundOff(particles[k].time + particles[k].dt);
            }

            // for group
            for (int i=0; i<_n_group; i++) {
                const int k = _index_group[i];
                const int kf = k + index_offset_group_;
                ASSERT(kf<time_next_.getSize());
                auto& pcm = groups[k].particles.cm;
                time_next_[kf] = step.correctTimeRoundOff(pcm.time + pcm.dt);
            }
        }
            
        // for get sorted index of single
        class SortIndexDtSingle{
        private:
            Float * time_;
        public:
            SortIndexDtSingle(Float* _time): time_(_time) {}
            bool operator() (const int & left, const int & right) const {
                return time_[left] < time_[right];
            }
        };

        // for get sorted index of group
        class SortIndexDtGroup{
        private:
            Float * time_;
            int offset_;
        public:
            SortIndexDtGroup(Float * _time, int _offset): time_(_time), offset_(_offset) {}
            bool operator() (const int & left, const int & right) const {
                return time_[left+offset_] < time_[right+offset_];
            }
        };
        
        // ! remove index from bool table
        void removeDtIndexFromTable(COMM::List<int>& _index, int& _n_act, int& _n_init, COMM::List<bool>& _table) {
            int i = 0;
            int imove = 0;
            int n_index = _index.getSize();
            while (i<n_index) {
                if (_table[_index[i]]) {
                    if (i<_n_act) _n_act--;
                    if (i<_n_init) _n_init--;
                    imove++;
                    n_index--;
                }
                else i++;
                if (i>=n_index) break;
                _index[i] = _index[i+imove];
            }
            ASSERT(_n_act>=0);
            ASSERT(_n_act<=n_index);
            ASSERT(_n_init>=0);
            ASSERT(_n_init<=n_index);
            _index.resizeNoInitialize(n_index);
        }

        // ! remove group particle address of a list from table_group_mask_
        /*!
          \return remove number 
         */
        int removeNBGroupAddressFromTable(COMM::List<NBAdr<Tparticle>> & _adr) {
            int k = 0;
            int k_last = _adr.getSize()-1;
            int n_rm = 0;
            while (k<=k_last) {
                if (_adr[k].index>=index_offset_group_) {
                    const int kg = _adr[k].index-index_offset_group_;
                    if (table_group_mask_[kg]) {
                        _adr[k] = _adr[k_last];
                        k_last--;
                        n_rm++;
                    }
                    else k++;
                }
                else k++;
            }
            _adr.resizeNoInitialize(k_last+1);
            return n_rm;
        }

        // ! remove group particle address of a list from table_group_mask_
        /*!
          \return remove number 
         */
        int removeNBSingleAddressFromTable(COMM::List<NBAdr<Tparticle>> & _adr) {
            int k = 0;
            int k_last = _adr.getSize()-1;
            int n_rm = 0;
            while (k<=k_last) {
                if (_adr[k].index<index_offset_group_) {
                    if (table_single_mask_[_adr[k].index]) {
                        _adr[k] = _adr[k_last];
                        k_last--;
                        n_rm++;
                    }
                    else k++;
                }
                else k++;
            }
            _adr.resizeNoInitialize(k_last+1);
            return n_rm;
        }
        

    public:

        //! Initial system array
        /*!@param[in] _time_sys: current set time
         */
        void initialSystemSingle(const Float _time_sys) {
            ASSERT(checkParams());
            particles.setModifiedFalse();

            initial_system_flag_ = true;

            // start case, set n_init_single_ and n_init_group_ consistent with index_dt_sorted array
            // set particle numbers
            const int n_particle = particles.getSize();
            ASSERT(n_particle>1);
            
            // use increase since addgroups may already increase the sizes
            pred_.increaseSizeNoInitialize(n_particle);
            force_.increaseSizeNoInitialize(n_particle);
            time_next_.increaseSizeNoInitialize(n_particle);
            r_dt_limit_.increaseSizeNoInitialize(n_particle);
            for (int i=0; i<n_particle; i++) r_dt_limit_[i] = Float(-1.0);

            // set number of lists
            neighbors.resizeNoInitialize(n_particle);
            index_dt_sorted_single_.resizeNoInitialize(n_particle);
            table_single_mask_.resizeNoInitialize(n_particle);

            for (int i=0; i<n_particle; i++) {
                // initial index_dt_sorted_single_ first to allow initialIntegration work
                index_dt_sorted_single_[i] = i;
                table_single_mask_[i] = false;
            }
            // set initial time
            time_ = _time_sys;

            n_init_single_ = index_dt_sorted_single_.getSize();
            // if initial step, n_act are not given initially
            n_act_single_  = n_init_single_;
        }

        //! add groups from lists of particle index 
        /*! 
          @param[in] _particle_index: particle index
          @param[in] _n_group_offset: offset to separate groups in _particle_index
          @param[in] _n_group: number of new groups
         */
        /* Add particles from single (hermite.particles) to groups.
           Add new groups into index_dt_sorted_group_ and increase n_init_group_.
           set single mask to true for added particles
         */
        void addGroups(const int* _particle_index, const int* _n_group_offset, const int _n_group) {
            ASSERT(checkParams());
            ASSERT(!particles.isModified());
            ASSERT(initial_system_flag_);

            if (_n_group==0) return;

#ifdef ADJUST_GROUP_DEBUG
            geidPrepareStash(particles.getSize());
#endif

            modify_system_flag_ = true;

            // gether the new index in groups first
            int group_index[_n_group];
            for (int i=0; i<_n_group; i++) {
                // check suppressed group
                int igroup;
                if(index_group_mask_.getSize()>0) {
                    igroup = index_group_mask_.getLastMember();
                    table_group_mask_[igroup] = false;
                    index_group_mask_.decreaseSizeNoInitialize(1);
                }
                else {
                    // add new
                    igroup = groups.getSize();
                    table_group_mask_.addMember(false);
                    groups.increaseSizeNoInitialize(1);
                    // also increase the cm predictor force and time_next
                    pred_.increaseSizeNoInitialize(1);
                    force_.increaseSizeNoInitialize(1);
                    time_next_.increaseSizeNoInitialize(1);
                    r_dt_limit_.increaseSizeNoInitialize(1);
                    r_dt_limit_[igroup+index_offset_group_] = Float(-1.0);
                }
                group_index[i] = igroup;
            }

            // add new group
            for (int i=0; i<_n_group; i++) {
                auto& group_new = groups[group_index[i]];

                // set manager
                ASSERT(ar_manager!=NULL);
                group_new.manager = ar_manager;
#ifdef AR_G_FUNC
                // propagate the g-function option to the group integrator;
                // g_func_on is resolved in group initialIntegration()
                group_new.g_func = ar_manager->g_func;
#endif

                // allocate memory
                const int n_particle = _n_group_offset[i+1] - _n_group_offset[i];
                ASSERT(n_particle>0);
                ASSERT(n_particle<=particles.getSize());
                group_new.particles.setMode(COMM::ListMode::copy);
                group_new.particles.reserveMem(n_particle);
                group_new.reserveIntegratorMem();
                // Initial capacity only: the list grows on demand when the distance-based
                // rebuild exceeds it (Neighbor::checkAndGrowNeighborAddress), so the memory
                // follows the actual neighbor number instead of a global cap.
                // manager->n_neighbor_max is a first-allocation hint, not a hard limit.
                // Floor of 1: a 0/negative hint (only possible when the input ASSERT is
                // stripped by NDEBUG) must not silently disable the group address storage
                // (capacity 0 means "store no addresses" for singles); with the floor the
                // first fill simply grows to the actual neighbor number.
                const int n_address_init = std::max(1, std::min(std::min(particles.getSizeMax() + groups.getSizeMax(), manager->n_neighbor_max), neighbor_address_capacity_init));
                group_new.perturber.reserveMemNeighborAddress(n_address_init);
                group_new.info.reserveMem(n_particle);
            
                // Add members to AR 
                Float r_neighbor_crit_max = 0.0;
                for(int j=_n_group_offset[i]; j<_n_group_offset[i+1]; j++) {
                    const int p_index = _particle_index[j];
                    ASSERT(p_index<particles.getSize());
                    group_new.particles.addMemberAndAddress(particles[p_index]);
                    group_new.info.particle_index.addMember(p_index);
                    group_new.info.r_break_crit = std::max(group_new.info.r_break_crit, particles[p_index].getRGroup());
                    Float r_neighbor_crit = particles[p_index].getRNeighbor();
                    r_neighbor_crit_max = std::max(r_neighbor_crit_max, r_neighbor_crit);
                    // update single mask table 
                    ASSERT(table_single_mask_[p_index]==false);
                    table_single_mask_[p_index] = true;
#ifdef ADJUST_GROUP_DEBUG
                    // audit #7: snapshot the single's force state before it leaves the single list
                    {
                        auto& geid_stash = geid_force_stash_[p_index];
                        geid_stash.valid = true;
                        for (int d=0; d<3; d++) {
                            geid_stash.acc0[d] = particles[p_index].acc0[d];
                            geid_stash.acc1[d] = particles[p_index].acc1[d];
                        }
                        geid_stash.pot  = particles[p_index].pot;
                        geid_stash.time = particles[p_index].time;
                        geid_stash.dt   = particles[p_index].dt;
                    }
#endif
                }
                group_new.perturber.r_neighbor_crit_sq = std::max(group_new.perturber.r_neighbor_crit_sq, r_neighbor_crit_max*r_neighbor_crit_max);
                
                // calculate the c.m.
                group_new.particles.calcCenterOfMass();
                // set id to group_index + 1
                group_new.particles.cm.id = - (group_index[i]+1);
                // shift to c.m. frame
                group_new.particles.shiftToCenterOfMassFrame();

                group_new.particles.cm.setRNeighbor(r_neighbor_crit_max);                

                // get binarytree
                group_new.info.generateBinaryTree(group_new.particles,ar_manager->interaction.gravitational_constant);
                auto& bin = group_new.info.getBinaryTreeRoot();
                group_new.info.vcm_record[0] = bin.vel[0];
                group_new.info.vcm_record[1] = bin.vel[1];
                group_new.info.vcm_record[2] = bin.vel[2];
                // slot reuse (suppressed-group mask list) bypasses the constructor
                // and clear(); a reused slot must not inherit a stale pending credit
                // (same shape as the Neighbor::r_min_mass lesson, 2026-11-03)
                group_new.info.sd_kick_credit_pending = 0.0;

#ifdef ADJUST_GROUP_DEBUG
                std::cerr<<"Add new group, index: "<<group_index[i]<<" Member_index: ";
                for (int k=0; k<group_new.particles.getSize(); k++) 
                    std::cerr<<group_new.info.particle_index[k]<<" ";
                std::cerr<<"r_break_crit: "<<group_new.info.r_break_crit;
                std::cerr<<std::endl;
                bin.printColumnTitleOrbitAscii(std::cerr, 16);
                std::cerr<<std::endl;
                bin.printColumnOrbitAscii(std::cerr, 16);
                std::cerr<<std::endl;
#endif

                // resolve condition at formation (plan item 12, attempt 2): evaluated here, on the
                // stored states, so the first c.m. step already uses the right force law -- a group
                // formed unresolved takes a monopole-large first step, during which a strongly
                // perturbed orbit can cross the break boundary and churn (the isolated t3 burst,
                // 2026-12-25); the block-step check re-evaluates on the predicted states
                {
                    const auto& bin_new = group_new.info.getBinaryTreeRoot();
                    const int n_a = bin_new.isMemberTree(0) ? bin_new.getMemberAsTree(0)->getMemberN() : 1;
                    const int n_b = bin_new.isMemberTree(1) ? bin_new.getMemberAsTree(1)->getMemberN() : 1;
                    const Float apo_new = (bin_new.semi>0.0) ? bin_new.semi*(1.0+bin_new.ecc) : bin_new.r;
                    Float pos_new[3];
                    for (int d=0; d<3; d++) pos_new[d] = group_new.particles.cm.pos[d];
                    const Float ratio_new = calcFarPertTideRatio(pos_new, group_new.particles.cm.mass, apo_new, n_a+n_b,
                                                                group_new.info.particle_index.getDataAddress(),
                                                                group_new.particles.getSize(), -1, false);
                    group_new.perturber.need_resolve_flag = (ratio_new >= 1.0);
                }
            }
                
            // modify the sorted_dt array 
            const int n_group_old = index_dt_sorted_group_.getSize();
            index_dt_sorted_group_.increaseSizeNoInitialize(_n_group);
            for (int i=n_group_old-1; i>=0; i--) {
                index_dt_sorted_group_[i+_n_group] = index_dt_sorted_group_[i];
            }
            for (int i=0; i<_n_group; i++) {
                index_dt_sorted_group_[i] = group_index[i];
            }
            n_init_group_ += _n_group;
            n_act_group_  += _n_group;

            // remove single from index_dt_sorted
            removeDtIndexFromTable(index_dt_sorted_single_, n_act_single_, n_init_single_, table_single_mask_);
            // clear neighbor lists and add group index
            int n_group = index_dt_sorted_group_.getSize();
            for (int i=0; i<n_group; i++) {
                const int k = index_dt_sorted_group_[i];
                auto& nbk = groups[k].perturber;
                // remove single index 
                int n_rm_single= removeNBSingleAddressFromTable(nbk.neighbor_address);
                nbk.n_neighbor_single -= n_rm_single;
                ASSERT(nbk.n_neighbor_single>=0);
                // add new group index
                for (int j=0; j<_n_group; j++) {
                    const int jk = group_index[j];
                    if (k==jk) continue;
                    nbk.checkAndGrowNeighborAddress();
                    nbk.neighbor_address.addMember(NBAdr<Tparticle>(&groups[jk].particles, jk+index_offset_group_));
                    nbk.n_neighbor_group++;
                }
            }
        }

        //! Add group based on a configure file
        /*! @param[in] _fin: std::istream IO for read
          File format: N_group, group_offset_index_lst[N_group number], group_member_particle_index[total group member number]
         */
        void readGroupConfigureAscii(std::istream& _fin) {
            int n_group;
            _fin>>n_group;
            ASSERT(!_fin.eof());
            int n_group_offset[n_group+1];

            if (n_group>0) {
                for (int i=0; i<=n_group; i++) {
                    _fin>>n_group_offset[i];
                    ASSERT(!_fin.eof());
                }
                int n_members = n_group_offset[n_group];
                ASSERT(n_members>1);
                int particle_index[n_members];
                for (int i=0; i<n_members; i++) {
                    _fin>>particle_index[i];
                    ASSERT(!_fin.eof());
                }

                addGroups(particle_index, n_group_offset, n_group);
            }
        }

        //! break groups
        /* Split one group to two sub-groups based on the binarytree upper-most pair
           If sub-groups have only one particles, return it to the single list
           Notice if groups are removed, the group index are not changed, only the removed groups are masked and cleared for reusing
           @param[out] _new_group_particle_index_origin: particle index (for hermite particle data) of new group members
           @param[out] _new_n_group_offset:  group member boundary, first value is defined already 
           @param[out] _new_n_group:    number of new group
           @param[in] _break_group_index_with_offset:   break group index in groups
           @param[in] _n_break_no_add: number of break groups without adding new particles
           @param[in] _n_break:   number of break groups
         */
        void breakGroups(int* _new_group_particle_index_origin, 
                         int* _new_n_group_offset, 
                         int& _new_n_group,
                         const int* _break_group_index_with_offset, 
                         const int _n_break_no_add,
                         const int _n_break) {
            ASSERT(checkParams());
            ASSERT(!particles.isModified());
            ASSERT(initial_system_flag_);
            ASSERT(_n_break<=index_dt_sorted_group_.getSize());

            if (_n_break==0 && _n_break_no_add==0) return;

            modify_system_flag_=true;
            int new_index_single[particles.getSize()];
            int n_single_new=0;

            for (int k=0; k<_n_break; k++) {
                const int i = _break_group_index_with_offset[k] - index_offset_group_;
                ASSERT(i>=0&&i<groups.getSize());

                // before break group, first accummulating energy change 
                accumDESlowDownChangeBreakGroup(i);

                auto& groupi = groups[i];
                const int n_member =groupi.particles.getSize();
                int particle_index_origin[n_member];
                int ibreak = groupi.info.getTwoBranchParticleIndexOriginFromBinaryTree(particle_index_origin, groupi.particles.getDataAddress());

#ifdef ADJUST_GROUP_DEBUG
                auto& sd_root = groupi.info.getBinaryTreeRoot().slowdown;
                std::cerr<<"Break Group:  "
                         <<" Time: "<<time_
                         <<" k: "<<std::setw(2)<<i
                         <<" N_member: "<<std::setw(4)<<groupi.particles.getSize()
                         <<" step: "<<std::setw(12)<<groupi.profile.step_count_sum
                         <<" step(tsyn): "<<std::setw(10)<<groupi.profile.step_count_tsyn_sum
//                         <<" step(sum): "<<std::setw(12)<<profile.ar_step_count
//                         <<" step_tsyn(sum): "<<std::setw(12)<<profile.ar_step_count_tsyn
                         <<" Pert_In: "<<std::setw(20)<<sd_root.getPertIn()
                         <<" Pert_Out: "<<std::setw(20)<<sd_root.getPertOut()
                         <<" SD: "<<std::setw(20)<<sd_root.getSlowDownFactor()
                         <<" SD(org): "<<std::setw(20)<<sd_root.getSlowDownFactorOrigin();
                auto& bin = groupi.info.getBinaryTreeRoot();
                std::cerr<<" semi: "<<std::setw(20)<<bin.semi
                         <<" ecc: "<<std::setw(20)<<bin.ecc
                         <<" NB: "<<std::setw(4)<<groupi.perturber.neighbor_address.getSize()
                         <<std::endl;
#endif
                // set binary pair ID to 0
                groupi.info.checkAndSetBinaryPairIDIter(groupi.info.getBinaryTreeRoot(), true);

#ifdef ADJUST_GROUP_PRINT
                if (manager->group_info_output.isWriteEnabled()) {
                    groupi.printGroupInfo(1, manager->group_info_output, WRITE_WIDTH, &(particles.cm));
                }
#endif

                // clear group
                groupi.particles.shiftToOriginFrame();
                groupi.particles.template writeBackMemberAll<Tparticle>();
                groupi.clear();
                table_group_mask_[i] = true;
                index_group_mask_.addMember(i);
                
                // check single case
                // left side
                if (ibreak==1) {
                    ASSERT(particle_index_origin[0]<particles.getSize());
                    ASSERT(table_single_mask_[particle_index_origin[0]]==true);
                    table_single_mask_[particle_index_origin[0]] = false;
                    if (particles[particle_index_origin[0]].mass > 0.0) // no zero mass particle
                        new_index_single[n_single_new++] = particle_index_origin[0];
                }
                else {
                    // check first how many particles have mass>0
                    int count_mass = 0;
                    int index_has_mass_last = -1;
                    for (int j=0; j<ibreak; j++) {
                        if (particles[particle_index_origin[j]].mass > 0.0) {
                            count_mass++;
                            index_has_mass_last = particle_index_origin[j];
                        }
                    }
                    if (count_mass>=2) { // only form new group when at least two members have mass >0
                        int offset = _new_n_group_offset[_new_n_group];
                        for (int j=0; j<ibreak; j++) {
                            ASSERT(table_single_mask_[particle_index_origin[j]]==true);
                            table_single_mask_[particle_index_origin[j]] = false;
                            _new_group_particle_index_origin[offset++] = particle_index_origin[j];
                        }
                        _new_n_group_offset[++_new_n_group] = offset;
                    }
                    else if (count_mass==1) { // add single if only one particle has mass >0
                        ASSERT(index_has_mass_last<particles.getSize());
                        ASSERT(index_has_mass_last>=0);
                        ASSERT(table_single_mask_[index_has_mass_last]==true);
                        table_single_mask_[index_has_mass_last] = false;
                        new_index_single[n_single_new++] = index_has_mass_last;
                    }
                }
                // right side
                if (n_member-ibreak==1) {
                    ASSERT(particle_index_origin[ibreak]<particles.getSize());
                    ASSERT(table_single_mask_[particle_index_origin[ibreak]]==true);
                    table_single_mask_[particle_index_origin[ibreak]] = false;
                    if (particles[particle_index_origin[ibreak]].mass >0.0) 
                        new_index_single[n_single_new++] = particle_index_origin[ibreak];
                }
                else {
                    // check first how many particles have mass>0
                    int count_mass = 0;
                    int index_has_mass_last = -1;
                    for (int j=ibreak; j<n_member; j++) {
                        if (particles[particle_index_origin[j]].mass > 0.0) {
                            count_mass++;
                            index_has_mass_last = particle_index_origin[j];
                        }
                    }
                    if (count_mass>=2) { // only form new group when at least two members have mass >0
                        int offset = _new_n_group_offset[_new_n_group];
                        for (int j=ibreak; j<n_member; j++) {
                            ASSERT(table_single_mask_[particle_index_origin[j]]==true);
                            table_single_mask_[particle_index_origin[j]] = false;
                            _new_group_particle_index_origin[offset++] = particle_index_origin[j];
                        }
                        _new_n_group_offset[++_new_n_group] = offset;
                    }
                    else if (count_mass==1) { // add single if only one particle has mass >0
                        ASSERT(index_has_mass_last<particles.getSize());
                        ASSERT(index_has_mass_last>=0);
                        ASSERT(table_single_mask_[index_has_mass_last]==true);
                        table_single_mask_[index_has_mass_last] = false;
                        new_index_single[n_single_new++] = index_has_mass_last;
                    }
                }
            }

            // modify the sorted_dt array of single
            const int n_single_old = index_dt_sorted_single_.getSize();
            index_dt_sorted_single_.increaseSizeNoInitialize(n_single_new);
            for (int i=n_single_old-1; i>=0; i--) {
                index_dt_sorted_single_[i+n_single_new] = index_dt_sorted_single_[i];
            }
            for (int i=0; i<n_single_new; i++) {
                index_dt_sorted_single_[i] = new_index_single[i];
            }
            n_init_single_ += n_single_new;
            n_act_single_  += n_single_new;

            // only clear case
            for (int k=_n_break; k<_n_break+_n_break_no_add; k++) {
                const int i = _break_group_index_with_offset[k] - index_offset_group_;

                // before break group, first accummulating energy change
                accumDESlowDownChangeBreakGroup(i);

                auto& groupi = groups[i];
                groupi.particles.shiftToOriginFrame();
                groupi.particles.template writeBackMemberAll<Tparticle>();
                const int n_member = groupi.particles.getSize();
                ASSERT(n_member==groupi.info.particle_index.getSize());
                for (int j=0; j<n_member; j++) {
                    const int kj = groupi.info.particle_index[j];
                    ASSERT(kj<particles.getSize());
                    table_single_mask_[kj] = false;
                }
                groupi.clear();
                table_group_mask_[i] = true;
                index_group_mask_.addMember(i);
            }
            
            // clear index_dt_sorted_
            removeDtIndexFromTable(index_dt_sorted_group_, n_act_group_, n_init_group_, table_group_mask_);
            // clear neighbor lists and add single index
            int n_group = index_dt_sorted_group_.getSize();
            for (int i=0; i<n_group; i++) {
                const int k = index_dt_sorted_group_[i];
                auto& nbk = groups[k].perturber;
                // remove group index
                int n_rm_group = removeNBGroupAddressFromTable(nbk.neighbor_address);
                nbk.n_neighbor_group -= n_rm_group;
                ASSERT(nbk.n_neighbor_group>=0);
                // add single index
                for (int j=0; j<n_single_new; j++) {
                    const int jk = new_index_single[j];
                    nbk.checkAndGrowNeighborAddress();
                    nbk.neighbor_address.addMember(NBAdr<Tparticle>(&particles[jk],jk));
                    nbk.n_neighbor_single++;
                }
            }
        }

        //! Check break condition
        /*! Check whether it is necessary to break the chain \n
          1. Distance criterion of the root pair: break iff r > r_break_crit. \n
          2. Membership criterion (unified, 2026-12-23): the same state function as the \n
             formation side -- the tidal gate decides its scope, otherwise the root rule \n
             R_env = pert_out r^3/(m1+m2) < R_c(S-B) -- so break is the exact inverse of \n
             formation. The break cut is always the root pair (one tree level per break;\n
             the binding-sorted tree migrates weakening members outward, the per-node \n
             walk was removed 2026-12-24, see groupedCriterion's doc). The start flag \n
             exempts the environment test at the first adjust after a transition. \n
             
          @param[out] _break_group_index_with_offset: group index list to break with an offset of $index_offset_group_
          @param[out] _n_break: number of groups need to break
          @param[in] _start_flag: indicate this is the first adjust of the groups in the integration
        */
        void checkBreak(int* _break_group_index_with_offset, int& _n_break, const bool _start_flag) {
            const int n_group_act = index_dt_sorted_group_.getSize();
            if (n_group_act==0) return;

            const int n_group_tot = groups.getSize();
            bool merge_mask[n_group_tot];
            for (int k=0; k<n_group_tot; k++) merge_mask[k] = false;

            // check merger case
            const int n_merger = index_group_merger_.getSize();
            for (int i=0; i<n_merger; i++) {
                const int k = index_group_merger_[i];
                ASSERT(k<groups.getSize());
                ASSERT(table_group_mask_[k]==false);
                auto& groupk = groups[k];
#ifdef ADJUST_GROUP_DEBUG
                auto& bin_root = groupk.info.getBinaryTreeRoot();
                std::cerr<<"Break merger group: i_group: "<<k
                         <<" N_member: "<<groupk.particles.getSize()
                         <<" ecca: "<<bin_root.ecca
                         <<" separation : "<<bin_root.r
                         <<" apo: "<<bin_root.semi*(1.0+bin_root.ecc)
                         <<" dt: "<<groupk.particles.cm.dt
                         <<" r_crit: "<<groupk.info.r_break_crit
                         <<std::endl;
#endif
                // generate binary tree in order to move zero mass to the outer most
                groupk.info.generateBinaryTree(groupk.particles,ar_manager->interaction.gravitational_constant);
                _break_group_index_with_offset[_n_break++] = k + index_offset_group_;
                merge_mask[k] = true;
                
            }
            index_group_merger_.resizeNoInitialize(0);

            for (int i=0; i<n_group_act; i++) {
                const int k = index_dt_sorted_group_[i];
                ASSERT(table_group_mask_[k]==false);
                if (merge_mask[k]) continue;
                auto& groupk = groups[k];

                // generate binary tree
                groupk.info.generateBinaryTree(groupk.particles,ar_manager->interaction.gravitational_constant);
                
                auto& bin_root = groupk.info.getBinaryTreeRoot();

                // unified membership criterion (pure state function, time-even):
                // dissolve iff groupedCriterion is false; the environment estimate inside
                // uses the same recipe and c.m. convention as formation.
                // The strength test applies at all member counts (gate-scoped roots are decided
                // by the tidal gate alone inside groupedCriterion); the start flag exempts the
                // strength test at the first adjust. Root pair only (2026-12-24): the tree is
                // binding-sorted, so weakening members migrate outward to the root
                const bool test_enable = (!_start_flag);
                Float r_env_arg;
                // no input adapter here (contrast groupSwitchFormCriterion on the formation side):
                // the group already stores exactly what the core criterion consumes -- the root node
                // keeps the pair orbit and member masses, the group c.m. keeps the external field,
                // and the root's two member subtrees are the gate's sides; the formation side must
                // synthesize the same inputs from two scattered objects
                bool break_now = !groupedCriterion(bin_root.r, bin_root.semi, bin_root.ecc, groupk.info.r_break_crit,
                                      bin_root.m1, bin_root.m2,
                                      groupk.particles.cm.acc0, groupk.particles.cm.pot,
                                      bin_root.isMemberTree(0) ? bin_root.getMemberAsTree(0) : nullptr,
                                      bin_root.isMemberTree(1) ? bin_root.getMemberAsTree(1) : nullptr,
                                      test_enable, &r_env_arg);
                if (break_now) {
#ifdef ADJUST_GROUP_DEBUG
                    std::cerr<<"Break group (unified): time: "<<getTime()<<" i_group: "<<k<<" N_member: "<<groupk.particles.getSize()
                             <<" separation: "<<bin_root.r<<" semi: "<<bin_root.semi<<" ecc: "<<bin_root.ecc
                             <<" R_env: "<<r_env_arg
                             <<" r_crit: "<<groupk.info.r_break_crit<<std::endl;
#endif
                    _break_group_index_with_offset[_n_break++] = k + index_offset_group_;
                }
            }
        }

        //! check the pair with distance below r_crit for ptcl in adr_dt_sorted_
        /*! First check nearest neighbor distance r_min
          If r_min<r_crit, check the direction, if income, accept as group
          @param[out] _new_group_particle_index_origin: particle index (for hermite particle data) of new group members
          @param[out] _new_n_group_offset:  group member boundary, first value is defined already 
          @param[out] _new_n_group:    number of new group
          @param[in,out] _break_group_index_with_offset:   break group index in groups
          @param[out] _n_break_no_add: number of break groups without adding new particles
          @param[in] _n_break:   number of break groups
          @param[in] _start_flag: indicate this is the first adjust of the groups in the integration
        */
        void checkNewGroup(int* _new_group_particle_index_origin,
                           int* _new_n_group_offset, 
                           int& _new_n_group, 
                           int* _break_group_index_with_offset,
                           int& _n_break_no_add,
                           const int _n_break, 
                           const bool _start_flag) {
            const int n_particle = particles.getSize();
            const int n_group = groups.getSize();
            ASSERT(index_offset_group_==n_particle);

            int new_n_particle = 0;
            // used_mask store the current group index of particle i if it is already in new group
            int used_mask[n_particle+n_group];
            // -1 means not yet used 
            for (int k=0; k<n_particle; k++) used_mask[k] = table_single_mask_[k]?-2:-1;
            for (int k=0; k<n_group; k++) used_mask[k+index_offset_group_] = table_group_mask_[k]?-2:-1;
            // -2 means break groups/masked groups
            for (int k=0; k<_n_break; k++) used_mask[_break_group_index_with_offset[k]] = -2;
            
            //const Float r_crit_sq = manager->r_break_crit*manager->r_break_crit;

            // gether list together
            //const int n_check = n_act_single_+n_act_group_;
            //int check_index[n_check];
            //for (int k=0; k<n_act_single_; k++) check_index[k] = index_dt_sorted_single_[k];
            //for (int k=0; k<n_act_group_; k++) check_index[k+n_act_single_] = index_dt_sorted_group_[k] + index_offset_group_;

            // check only active particles 
            // single case
            for (int k=0; k<n_act_single_; k++) {
                const int i = index_dt_sorted_single_[k];
                const int j = neighbors[i].r_min_index;
                ASSERT(j<n_particle+n_group);
                if (j<0) continue; 

                const Float dr2 = neighbors[i].r_min_sq;
                ASSERT(dr2>0.0);

                auto& pi = particles[i];

                // avoid zero mass particle
                if (pi.mass==0.0) continue;

                // distance criterion
                Float r_crit = pi.getRGroup();
                if (j<index_offset_group_) 
                    r_crit = std::max(particles[j].getRGroup(), r_crit);
                else
                    r_crit = std::max(groups[j-index_offset_group_].info.r_break_crit, r_crit);
                Float r_crit_sq = r_crit*r_crit;
                
                if (dr2 < r_crit_sq) {

                    // avoid break/masked member
                    if(used_mask[j]==-2) continue;
                    
                    // avoid double count
                    if(used_mask[i]>=0 && used_mask[j]>=0) continue;

                    H4Ptcl* pj;
                    // neighbor is single 
                    if (j<index_offset_group_) {
                        pj = &particles[j];
                    }
                    else {
                        const int jg = j-index_offset_group_;
//#ifndef AR_SLOWDOWN_ARRAY
//                        // in case without AR slowdown inner, avoid form AR when inner kappa is >1.0
//                        Float kappa_org_j = groups[jg].info.getBinaryTreeRoot().slowdown.getSlowDownFactorOrigin();
//                        if (kappa_org_j>1.0) continue;
//#endif
                        pj = &groups[jg].particles.cm;
                    }

                    
                    // avoid zero mass particle
                    if(pj->mass==0.0) continue;

                    // this increase AR total step too much
                    //bool add_flag=false;
                    //Float semi, ecc, dr, drdv;
                    //AR::BinaryTree<Tparticle>::particleToSemiEcc(semi,ecc,dr,drdv, pi, *pj, ar_manager->interaction.gravitational_constant); 
                    //else {
                    //    Float rp = drdv/dr*dt_limit_ + dr;
                    //    if (rp < r_crit) add_flag = true;
                    //}

                    // no direction gate: membership is a state function (drdv is velocity-odd)
                    Float r_env;
                    if (!groupSwitchFormCriterion(i, j, pi, pj, r_crit, &r_env)) continue;

#ifdef ADJUST_GROUP_DEBUG
                    if (j<index_offset_group_) {
                        std::cerr<<"Find new group: time: "<<getTime()
                                 <<" index: "<<i<<" "<<j
                                 <<" dr: "<<sqrt(dr2)
                                 <<" R_env: "<<r_env<<"\n";
                    }
                    else {
                        auto& bin_root = groups[j-index_offset_group_].info.getBinaryTreeRoot();
                        std::cerr<<"Find new group: time: "<<getTime()
                                 <<" dr: "<<sqrt(dr2)
                                 <<" R_env: "<<r_env<<"\n"
                                 <<"       index         slowdown          apo \n"
                                 <<"i1 "
                                 <<std::setw(8)<<i
                                 <<std::setw(16)<<0
                                 <<std::setw(16)<<0;
                        std::cerr<<"\ni2 "
                                 <<std::setw(8)<<j
                                 <<std::setw(16)<<bin_root.slowdown.getSlowDownFactorOrigin()
                                 <<std::setw(16)<<bin_root.semi*(1.0+bin_root.ecc);
                        std::cerr<<std::endl;
                    }
#endif
                    insertParticleIndexToGroup(i, j, used_mask, _new_group_particle_index_origin, _new_n_group_offset, new_n_particle, _new_n_group, _break_group_index_with_offset, _n_break_no_add,  _n_break);
                }
            }
            // group case
            for (int k=0; k<n_act_group_; k++) {
                const int ig = index_dt_sorted_group_[k];
                const int i = ig + index_offset_group_;
                auto& groupi = groups[ig];
                if (used_mask[i]==-2) continue;

                const int j = groupi.perturber.r_min_index;
                ASSERT(j<n_particle+n_group);
                if(j<0) continue; 
                
                const Float dr2 = groupi.perturber.r_min_sq;
                ASSERT(dr2>0.0);

                Float r_crit = groupi.info.r_break_crit;
                if (j<index_offset_group_) 
                    r_crit = std::max(particles[j].getRGroup(), r_crit);
                else
                    r_crit = std::max(groups[j-index_offset_group_].info.r_break_crit, r_crit);
                Float r_crit_sq = r_crit*r_crit;

                // distance criterion
                if (dr2 < r_crit_sq) {

                    // avoid break member
                    if(used_mask[j]==-2) continue;
                    
                    // avoid double count
                    if(used_mask[i]>=0 && used_mask[j]>=0) continue;

                    auto& pi = groupi.particles.cm;

//#ifndef AR_SLOWDOWN_ARRAY
//                    // avoid kappa>1.0
//                    Float kappa_org_i = groupi.info.getBinaryTreeRoot().slowdown.getSlowDownFactorOrigin();
//                    if (kappa_org_i>1.0) continue;
//#endif

                    H4Ptcl* pj;
                    // neighbor is single 
                    if (j<index_offset_group_) {
                        //if (kappa_org_i>1.0) continue;
                        pj = &particles[j];
                    }
                    else {
                        const int jg = j-index_offset_group_;
//#ifndef AR_SLOWDOWN_ARRAY
//                        Float kappa_org_j = groups[jg].getBinaryTreeRoot().slowdown.getSlowDownFactorOrigin();
//                        if (kappa_org_j>1.0) continue;
//#endif

                        //if (kappa_org_i>1.0&&kappa_org_j>1.0) continue;
                        pj = &groups[jg].particles.cm;

                        // unknown, for test
                        //if (kappa_org_i*kappa_org_j>1.0) continue;
                    }
                    // no direction gate: membership is a state function (drdv is velocity-odd)
                    Float r_env;
                    if (!groupSwitchFormCriterion(i, j, pi, pj, r_crit, &r_env)) continue;

#ifdef ADJUST_GROUP_DEBUG
                    auto& bini = groupi.info.getBinaryTreeRoot();
                    std::cerr<<"Find new group: time: "<<getTime()
                             <<" dr: "<<sqrt(dr2)
                             <<" R_env: "<<r_env
                             <<"\n       index        slowdown         apo  \n"
                             <<"i1 "
                             <<std::setw(8)<<i
                             <<std::setw(16)<<bini.slowdown.getSlowDownFactorOrigin()
                             <<std::setw(16)<<bini.semi*(1.0+bini.ecc);
                    if(j<index_offset_group_) {
                        std::cerr<<"\ni2 "
                                 <<std::setw(8)<<j
                                 <<std::setw(16)<<0
                                 <<std::setw(16)<<0;
                    }
                    else {
                        auto& binj = groups[j-index_offset_group_].info.getBinaryTreeRoot();
                        Float kappaj = binj.slowdown.getSlowDownFactorOrigin();
                        std::cerr<<"\ni2 "
                                 <<std::setw(8)<<j
                                 <<std::setw(16)<<kappaj
                                 <<std::setw(16)<<binj.semi*(1.0+binj.ecc);
                    }
                    std::cerr<<std::endl;
#endif
                    insertParticleIndexToGroup(i, j, used_mask, _new_group_particle_index_origin, _new_n_group_offset, new_n_particle, _new_n_group, _break_group_index_with_offset, _n_break_no_add,  _n_break);
                }
            }
            // for total number of members
            _new_n_group_offset[_new_n_group] = new_n_particle;
            ASSERT(new_n_particle<=particles.getSize());
        }
        

        //! adjust groups
        /* check break and new groups and modify the groups
           @param[in] _start_flag: indicate this is the first adjust of the groups in the integration
         */
        void adjustGroups(const bool _start_flag) {
#ifdef SDAR_TIME_MEASURE
            profile.prof_tot.start();
            profile.prof_adjust.start();
#endif
            ASSERT(checkParams());
            ASSERT(!particles.isModified());
            ASSERT(initial_system_flag_);
            //ASSERT(ar_manager->interrupt_detection_option!=2||(ar_manager->interrupt_detection_option==2&&interrupt_binary_.status==AR::InterruptStatus::none));
            modify_system_flag_=true;

            // check
            // break index (with index_offset_group)
            int break_group_index_with_offset[groups.getSize()+1];
            int n_break = 0;
            int n_break_no_add = 0;
            // new index
            int new_group_particle_index[particles.getSize()];
            int new_n_group_offset[groups.getSizeMax()+1];
            int new_n_group = 0;

            checkBreak(break_group_index_with_offset, n_break, _start_flag);
            checkNewGroup(new_group_particle_index, new_n_group_offset, new_n_group, break_group_index_with_offset, n_break_no_add, n_break, _start_flag);
            ASSERT(n_break<=groups.getSize());
            ASSERT(new_n_group<=groups.getSizeMax());
            profile.break_group_count += n_break;
            profile.new_group_count += new_n_group;

            // integrate modified single/groups to current time
            integrateToTimeList(time_, new_group_particle_index, new_n_group_offset[new_n_group]);
            integrateToTimeList(time_, break_group_index_with_offset, n_break);

            // break groups
#ifdef ADJUST_GROUP_DEBUG
            // rewrite-purity measure (P1): identical state evaluated before/after the transition
            const bool geid_event = (n_break + n_break_no_add + new_n_group > 0);
            Float geid_etot_pre = 0.0;
            if (geid_event) {
                geid_event_count_++;
                geid_etot_pre = geidCalcEtotTrue();
            }
#endif
            breakGroups(new_group_particle_index, new_n_group_offset, new_n_group, break_group_index_with_offset, n_break_no_add, n_break);
            addGroups(new_group_particle_index, new_n_group_offset, new_n_group);
#ifdef ADJUST_GROUP_DEBUG
            if (geid_event) {
                const Float geid_etot_post = geidCalcEtotTrue();
                std::ios::fmtflags geid_f = std::cerr.flags();
                std::streamsize geid_p = std::cerr.precision();
                std::cerr<<std::setprecision(17)<<"Group transition:"
                         <<" time: "<<getTime()
                         <<" event: "<<geid_event_count_
                         <<" n_break: "<<n_break
                         <<" n_break_no_add: "<<n_break_no_add
                         <<" n_form: "<<new_n_group
                         <<" Etot_pre: "<<geid_etot_pre
                         <<" Etot_post: "<<geid_etot_post
                         <<" dE_rewrite: "<<(geid_etot_post-geid_etot_pre)
                         <<std::endl;
                std::cerr.flags(geid_f);
                std::cerr.precision(geid_p);
            }
#endif

            // initial integration (cannot do it here, in the case AR perturber need initialization first)
            // initialIntegration();
#ifdef SDAR_TIME_MEASURE
            profile.prof_adjust.end(); 
            profile.prof_tot.end();
#endif
        }

        //! Initial Hermite integrator
        /*! Initial f, fdot and step for new add/remove particles. 
          //If start_flag, the whole system are initialized; else the first n_init_single_ and n_init_group_ of sorted index list will be initialized. 
          The active particle number will be set to the total number of particles
          //@param[in] _start_flag: true: the starting step of integration.
        */
        //! negate all velocity-odd state for time-reversal (palindrome) tests
        /*! flips vel/acc1 of singles, group members, group c.m., predictor
            copies and the slowdown c.m. velocity record, so the predictor
            and slowdown bookkeeping stay consistent with the reversed velocities */
        void reverseVelocities() {
            auto* ptcl = particles.getDataAddress();
            const int n = particles.getSize();
            for (int i=0; i<n; i++) {
                for (int d=0; d<3; d++) ptcl[i].vel[d] = -ptcl[i].vel[d];
            }
            const int ng = groups.getSize();
            auto* gptr = groups.getDataAddress();
            for (int k=0; k<ng; k++) {
                if (table_group_mask_[k]) continue;
                auto& gk = gptr[k];
                for (int j=0; j<gk.particles.getSize(); j++) {
                    for (int d=0; d<3; d++) gk.particles[j].vel[d] = -gk.particles[j].vel[d];
                }
                for (int d=0; d<3; d++) {
                    gk.particles.cm.vel[d] = -gk.particles.cm.vel[d];
                    gk.info.vcm_record[d] = -gk.info.vcm_record[d];
                }
            }
            for (int i=0; i<pred_.getSize(); i++) {
                for (int d=0; d<3; d++) pred_[i].vel[d] = -pred_[i].vel[d];
            }
            // jerk is velocity-odd: flip acc1 in the force array (acc0/pot are even)
            auto* fptr = force_.getDataAddress();
            for (int i=0; i<force_.getSize(); i++) {
                for (int d=0; d<3; d++) fptr[i].acc1[d] = -fptr[i].acc1[d];
            }
        }

        void initialIntegration() {
#ifdef SDAR_TIME_MEASURE
            profile.prof_tot.start();
            profile.prof_init.start();
#endif

            ASSERT(!particles.isModified());
            ASSERT(initial_system_flag_);

            modify_system_flag_=false;


            // check table size and index_dt_sorted size
#ifdef HERMITE_DEBUG
            int particle_index_count[particles.getSize()];
            int group_index_count[std::max(groups.getSize(),1)];
            for (int i=0; i<particles.getSize(); i++) particle_index_count[i]=0;
            for (int i=0; i<groups.getSize(); i++) group_index_count[i]=0;
            // single list
            for (int i=0; i<index_dt_sorted_single_.getSize(); i++) {
                ASSERT(index_dt_sorted_single_[i]<particles.getSize());
                particle_index_count[index_dt_sorted_single_[i]]++;
            }
            for (int i=0; i<index_dt_sorted_group_.getSize(); i++) {
                ASSERT(index_dt_sorted_group_[i]<groups.getSize());
                group_index_count[index_dt_sorted_group_[i]]++;
            }
            ASSERT(table_single_mask_.getSize()==particles.getSize());
            for (int i=0; i<table_single_mask_.getSize(); i++) {
                if (table_single_mask_[i]) particle_index_count[i]++;
            }
            ASSERT(table_group_mask_.getSize()==groups.getSize());
            for (int i=0; i<table_group_mask_.getSize(); i++) {
                if (table_group_mask_[i]) group_index_count[i]++;
            }
            for (int i=0; i<particles.getSize(); i++) 
                ASSERT(particle_index_count[i]==1||(particle_index_count[i]==0&&particles[i].mass==0.0));
            for (int i=0; i<groups.getSize(); i++) 
                ASSERT(group_index_count[i]==1);

            ASSERT(n_init_group_<=index_dt_sorted_group_.getSize());
            ASSERT(n_act_group_<=index_dt_sorted_group_.getSize());
            ASSERT(n_init_single_<=index_dt_sorted_single_.getSize());
            ASSERT(n_act_single_<=index_dt_sorted_single_.getSize());
#endif            

            if (n_init_single_==0&&n_init_group_==0) {
#ifdef SDAR_TIME_MEASURE
                profile.prof_init.end();
                profile.prof_tot.end();
#endif
                return;
            }

            // single
            int* index_single = index_dt_sorted_single_.getDataAddress();

            auto* ptcl = particles.getDataAddress();
            for(int i=0; i<n_init_single_; i++){
                int k = index_single[i];
                ptcl[k].acc0[0] = ptcl[k].acc0[1] = ptcl[k].acc0[2] = 0.0;
                ptcl[k].acc1[0] = ptcl[k].acc1[1] = ptcl[k].acc1[2] = 0.0;
                ptcl[k].pot    = 0.0;
                ptcl[k].time = time_;
                ptcl[k].dt   = 0.0;
                pred_[k] = ptcl[k];
                // set neighbor radius
                neighbors[k].clearNoFreeMem();
                Float r_neighbor_crit = ptcl[k].getRNeighbor();
                neighbors[k].r_neighbor_crit_sq = r_neighbor_crit*r_neighbor_crit;

                // check parameters
                ASSERT(neighbors[k].checkParams());
            }

            //group
            int* index_group = index_dt_sorted_group_.getDataAddress();

            auto* group_ptr = groups.getDataAddress();
            for(int i=0; i<n_init_group_; i++){
                int k = index_group[i];
                ASSERT(table_group_mask_[k]==false);
                // initial cm
                auto& pcm = group_ptr[k].particles.cm;
                pcm.acc0[0] = pcm.acc0[1] = pcm.acc0[2] = 0.0;
                pcm.acc1[0] = pcm.acc1[1] = pcm.acc1[2] = 0.0;
                pcm.pot = 0.0;
                pcm.time = time_;
                pcm.dt   = 0.0;
                ASSERT(k+index_offset_group_<pred_.getSize());
                pred_[k+index_offset_group_] = pcm;

                // get initial perturber energy                
                Float epert = manager->interaction.calcEnergyPertOneGroup(group_ptr[k], perturber);
                group_ptr[k].info.epert_record = epert;
            }

            dt_limit_ = step.calcNextDtLimit(time_);

            // not evaluated here: the resolve condition is applied at formation
            // (addGroups, on the stored states) and re-evaluated each block step
            // (checkGroupResolve, on the predicted states)
            // checkGroupResolve(n_init_group_);
            writeBackResolvedGroupAndCreateJParticleList(false);

#ifdef HERMITE_ONLY_CALC_NEIGHBOR_FORCE
            if (kdtree.isParticleTreeBuilt() || kdtree.isGroupTreeBuilt() || 
                (index_dt_sorted_single_.getSize()+index_dt_sorted_group_.getSize() > manager->kdtree_n_particles_min)) {
                // use kdtree to speed up neighbor search
                kdtree.clear();
                // gather particle and group pointers
                kdtree.addParticles(particles, &index_dt_sorted_single_);
                kdtree.addGroups(groups, &index_dt_sorted_group_);
            }
#endif            
            calcAccJerkNBList(index_single, n_init_single_, index_group, n_init_group_);

            // store predicted force
            for(int i=0; i<n_init_single_; i++){
                const int k = index_single[i];
                ptcl[k].acc0[0] = force_[k].acc0[0];
                ptcl[k].acc0[1] = force_[k].acc0[1];
                ptcl[k].acc0[2] = force_[k].acc0[2];
                ptcl[k].acc1[0] = force_[k].acc1[0];
                ptcl[k].acc1[1] = force_[k].acc1[1];
                ptcl[k].acc1[2] = force_[k].acc1[2];
                ptcl[k].pot    = force_[k].pot;
#ifdef ADJUST_GROUP_DEBUG
                // audit #7: discontinuity of the re-entering single's force vs its pre-formation snapshot
                if (k<geid_force_stash_.getSize() && geid_force_stash_[k].valid) {
                    auto& geid_stash = geid_force_stash_[k];
                    Float da2=0.0, a2=0.0, dj2=0.0, j2=0.0;
                    for (int d=0; d<3; d++) {
                        const Float da = ptcl[k].acc0[d] - geid_stash.acc0[d];
                        const Float dj = ptcl[k].acc1[d] - geid_stash.acc1[d];
                        da2 += da*da; a2 += ptcl[k].acc0[d]*ptcl[k].acc0[d];
                        dj2 += dj*dj; j2 += ptcl[k].acc1[d]*ptcl[k].acc1[d];
                    }
                    const Float norm = std::max(sqrt(a2), sqrt(j2));
                    const Float scale = std::max(norm, static_cast<Float>(1e-300));
                    std::ios::fmtflags geid_f = std::cerr.flags();
                    std::streamsize geid_p = std::cerr.precision();
                    std::cerr<<std::setprecision(17)<<"Group re-entry:"
                             <<" time: "<<getTime()
                             <<" event: "<<geid_event_count_
                             <<" index: "<<k
                             <<" time_stash: "<<geid_stash.time
                             <<" dacc: "<<sqrt(da2)
                             <<" dacc_rel: "<<(sqrt(da2)/scale)
                             <<" djerk: "<<sqrt(dj2)
                             <<" djerk_rel: "<<(sqrt(dj2)/scale)
                             <<" dpot: "<<(ptcl[k].pot - geid_stash.pot)
                             <<" dt_stash: "<<geid_stash.dt
                             <<std::endl;
                    std::cerr.flags(geid_f);
                    std::cerr.precision(geid_p);
                    geid_stash.valid = false;
                }
#endif
            }

            for(int i=0; i<n_init_group_; i++){
                const int k = index_group[i];
                auto& pcm = group_ptr[k].particles.cm;
                auto& fcm = force_[k+index_offset_group_];
                
                pcm.acc0[0] = fcm.acc0[0];
                pcm.acc0[1] = fcm.acc0[1];
                pcm.acc0[2] = fcm.acc0[2];
                pcm.acc1[0] = fcm.acc1[0];
                pcm.acc1[1] = fcm.acc1[1];
                pcm.acc1[2] = fcm.acc1[2];
                pcm.pot    = fcm.pot;

                // initial group integration
                group_ptr[k].initialIntegration(time_);

#ifdef ADJUST_GROUP_DEBUG
                {
                    auto& bin_dbg = group_ptr[k].info.getBinaryTreeRoot();
                    auto& sd_dbg = bin_dbg.slowdown;
                    std::ios::fmtflags geid_f = std::cerr.flags();
                    std::streamsize geid_p = std::cerr.precision();
                    std::cerr<<std::setprecision(17)<<"Group formation:"
                             <<" time: "<<getTime()
                             <<" event: "<<geid_event_count_
                             <<" i_group: "<<k
                             <<" N_member: "<<group_ptr[k].particles.getSize()
                             <<" Member_index:";
                    for (int q=0; q<group_ptr[k].info.particle_index.getSize(); q++)
                        std::cerr<<" "<<group_ptr[k].info.particle_index[q];
                    std::cerr  // references derived at formation
                             <<" Etot_ref: "<<group_ptr[k].getEtotRef()
                             <<" Etot_SD_ref: "<<group_ptr[k].getEtotSlowDownRef()
                             <<" dE_SD_form: "<<(group_ptr[k].getEtotSlowDownRef()-group_ptr[k].getEtotRef())
                             <<" epert_record: "<<group_ptr[k].info.epert_record
                             // slowdown anchoring at formation
                             <<" SD: "<<sd_dbg.getSlowDownFactor()
                             <<" SD(org): "<<sd_dbg.getSlowDownFactorOrigin()
                             <<" SD(max): "<<sd_dbg.getSlowDownFactorMax()
                             <<" SD(ref): "<<sd_dbg.getSlowDownFactorReference()
                             <<" Pert_In: "<<sd_dbg.pert_in
                             <<" Pert_Out: "<<sd_dbg.pert_out
                             <<" period: "<<sd_dbg.period
                             <<" timescale: "<<sd_dbg.timescale
                             <<" time_update: "<<sd_dbg.getUpdateTime()
                             <<" time_to_update: "<<(sd_dbg.getUpdateTime()-time_)
                             // AR sync phase at formation
                             <<" AR_time: "<<group_ptr[k].getTime()
                             <<" time_diff: "<<(time_-group_ptr[k].getTime())
                             <<" semi: "<<bin_dbg.semi
                             <<" ecc: "<<bin_dbg.ecc
                             <<std::endl;
                    std::cerr.flags(geid_f);
                    std::cerr.precision(geid_p);
                }
#endif

                // if >2 particles, initial slowdown perturbation and period
                //if (group_ptr[k].particles.getSize()>2) {
                //    auto& bin_root = group_ptr[k].info.binarytree.getLastMember();
                //    group_ptr[k].slowdown.calcPertInBinary(bin_root.semi, bin_root.m1, bin_root.m2);
                //    group_ptr[k].slowdown.calcSlowDownFactor();
                //}

                // set time offset
                group_ptr[k].info.time_offset = time_offset_;
                // set hermite time limit
                group_ptr[k].info.dt_limit = step.getDtMax();
                // in the case of wide binary, make sure the next time step not exceed r_in
                auto& bin_root = group_ptr[k].info.getBinaryTreeRoot();
                if (bin_root.semi*(1.0+bin_root.ecc)>group_ptr[k].info.r_break_crit||bin_root.semi<0) {
                    // ecca <0 indicate binary go to peri-center, ecca=0.0 indicate peri-center, 0-t_peri indicate the time to peri-center
                    // In the initial step, ecca can >0.0 
                    // get boundary position ecca
                    Float ecc_anomaly = bin_root.calcEccAnomaly(group_ptr[k].info.r_break_crit);
                    Float mean_anomaly = bin_root.calcMeanAnomaly(ecc_anomaly, bin_root.ecc);
                    Float kappa = bin_root.slowdown.getSlowDownFactor();
                    // get cross boundary position timescale (half the time to peri-center from boundary), notice slowdown factor should be included
                    // the integrated orbital phase is slow-down by kappa
                    Float t_peri = 0.5*abs(mean_anomaly/12.5663706144*bin_root.period)*kappa;
                    // floor the target at dt_min: a (near-)zero t_peri estimate (near-parabolic/
                    // hyperbolic instantaneous elements or boundary-grazing formation) would
                    // otherwise crush dt_limit below the block-step grid (2026-10-12 crash)
                    Float t_peri_min = std::max(t_peri, step.getDtMin());
                    Float dt_limit = group_ptr[k].info.dt_limit;
                    while(dt_limit > t_peri_min) dt_limit *= 0.5;
                    group_ptr[k].info.dt_limit = dt_limit;
                }

                // check parameters
                ASSERT(group_ptr[k].info.checkParams());
                ASSERT(group_ptr[k].perturber.checkParams());

                // check whether the binary is pre-existed and set binary pair id
                bool pre_exist_flag = group_ptr[k].info.checkAndSetBinaryPairIDIter(bin_root, false);
//#ifdef ADJUST_GROUP_DEBUG
                // check whether each member can get correct binary id (not correct for quadruple systems)
                //auto bid = group_ptr[k].info.getBinaryID(group_ptr[k].particles[0]);
                //ASSERT(bid<0);
                //for (int i=0; i<group_ptr[k].particles.getSize(); i++) 
                //    ASSERT(bid==group_ptr[k].info.getBinaryID(group_ptr[k].particles[i]));
//#endif

#ifdef ADJUST_GROUP_PRINT
                // if not pre-exist, or more than 2 particles, print group info
                if (manager->group_info_output.isWriteEnabled() && (!pre_exist_flag || group_ptr[k].particles.getSize()>2)) {
                    group_ptr[k].printGroupInfo(0, manager->group_info_output, WRITE_WIDTH, &(particles.cm));
                }
#endif

            }

            calcDt2ndList(index_single, n_init_single_, index_group, n_init_group_, dt_limit_);
            
            updateTimeNextList(index_single, n_init_single_, index_group, n_init_group_);

            // reset n_init
            n_init_single_ = n_init_group_ = 0;

#ifdef SDAR_TIME_MEASURE
            profile.prof_init.end();
            profile.prof_tot.end();
#endif
        }


        //! Integrate groups
        /*! Integrate all groups to time
           For interruption case, 
           if ar_manager->interrupt_detection_option==1, modify groups depending on mergers or destroy
           else ar_manager->interrupt_detection_option==2, record interrupted binary information
         */
        void integrateGroupsOneStep() {
#ifdef SDAR_TIME_MEASURE
            profile.prof_tot.start();
            profile.prof_hermite_group.start();
#endif

            ASSERT(checkParams());
            ASSERT(!particles.isModified());
            ASSERT(initial_system_flag_);
            ASSERT(!modify_system_flag_);
            ASSERT(n_init_group_==0&&n_init_single_==0);

            // get next time
            Float time_next = getNextTime();

            //if (ar_manager->interrupt_detection_option>0) {
            //    interrupt_group_dt_sorted_group_index_ = -1;
            //    interrupt_binary_.clear();
            //}

//#ifdef HERMITE_DEBUG            
//            if (interrupt_binary_.status!=AR::InterruptStatus::none) ASSERT(interrupt_group_dt_sorted_group_index_>=0);
//#endif

            // integrate groups loop 
            const int n_group_tot = index_dt_sorted_group_.getSize();
            if (n_group_tot==0) {
#ifdef SDAR_TIME_MEASURE
                profile.prof_hermite_group.end();
                profile.prof_tot.end();
#endif
                return;
            }
            //std::cout<<"n_group: "<<n_group_tot<<std::endl;
            //const int i_start = interrupt_group_dt_sorted_group_index_>=0 ? interrupt_group_dt_sorted_group_index_ : 0;
            int interrupt_index_dt_group_list[n_group_tot];
            int n_interrupt_change_dt=0;

            // Array to store thread-specific times
            //double thread_times[omp_get_max_threads()] = {0.0};

            //for (int i=i_start; i<n_group_tot; i++) {
            #pragma omp parallel for
            for (int i=0; i<n_group_tot; i++) {
                //double start_time = omp_get_wtime(); // Start time for this thread

                const int k = index_dt_sorted_group_[i];

//#ifdef HERMITE_DEBUG            
//                ASSERT(table_group_mask_[k]==false);
//                if (i!=interrupt_group_dt_sorted_group_index_ ) 
//                    ASSERT(abs(groups[k].getTime()-time_)<=ar_manager->time_error_max);
//#endif
                // (plan item 5 fix, 2026-10-22) the per-block ds estimate is
                // REMOVED for slowdown-tree builds: the tree may have been
                // regenerated since the last sync (checkBreak refits every
                // active group each block to evaluate the break criterion),
                // so the slowdown state can be older than the Kepler
                // elements -- estimating on that state committed junk ds
                // (unset SlowDown::period from a hyperbolic-era sync ->
                // BLogH product /DBL_MAX -> denormal, ungated commit;
                // N=1000 benchmark abort 2026-10-22, see
                // docs/etot-sd-ref-tracking-corruption-plan.md item 5).
                // ds re-estimation is event-driven by design (tree rebuild /
                // dg jump / valve / interrupt, gated in syncTreeSlowDownAndDs
                // at integrateToTime entry and per loop-top); the per-step
                // error controller and the one-way cost valve cover the
                // intervals between events, and the first estimate now lives
                // in AR::initialIntegration. Non-slowdown builds keep the
                // plain estimate: no slowdown state exists to desync there
                // and there is no entry sync in those builds.
#ifndef AR_SLOWDOWN_TREE
#ifdef AR_G_FUNC
                groups[k].info.calcDsAndStepOption(ar_manager->step.getOrder(), ar_manager->interaction.gravitational_constant, ar_manager->ds_scale, groups[k].g_func_on);
#else
                groups[k].info.calcDsAndStepOption(ar_manager->step.getOrder(), ar_manager->interaction.gravitational_constant, ar_manager->ds_scale);
#endif
#endif

#ifdef SDAR_TIME_MEASURE
                profile.prof_ar.start();
#endif
                // group integration 
                auto interrupt_binary = groups[k].integrateToTime(time_next);
#ifdef SDAR_TIME_MEASURE
                profile.prof_ar.end();
#endif

                // profile
                #pragma omp atomic
                profile.ar_step_count += groups[k].profile.step_count;
                #pragma omp atomic
                profile.ar_step_count_tsyn += groups[k].profile.step_count_tsyn;

                if (interrupt_binary.status!=AR::InterruptStatus::none) {
                    // processing interruption case
                    if (ar_manager->interaction.interrupt_detection_option==1) {

                        #pragma omp critical
                        {
#ifdef HERMITE_DEBUG_PRINT
                        std::cerr<<"Interrupt ";
                        switch (interrupt_binary.status) {
                        case AR::InterruptStatus::change:
                            std::cerr<<" Change";
                            break;
                        case AR::InterruptStatus::merge:
                            std::cerr<<" Merge";
                            break;
                        case AR::InterruptStatus::destroy:
                            std::cerr<<" Destroy";
                            break;
                        case AR::InterruptStatus::none:
                            break;
                        }
                        std::cerr<<std::endl;
                        interrupt_binary.printColumnTitleOrbitAscii(std::cerr,16);
                        std::cerr<<std::endl;
                        interrupt_binary.printColumnOrbitAscii(std::cerr,16);
                        std::cerr<<std::endl;
#endif
                        // particle cm is the old cm in original frame
                        auto& pcm = groups[k].particles.cm;

                        // correct cm potential energy 
                        //Float dm = correctMassChangePotEnergyBinaryIter(*interrupt_binary.adr);
                        // notice the bin_root represent new c.m. in rest frame
                        auto& bink = groups[k].info.getBinaryTreeRoot();
                        Float dm = bink.mass - pcm.mass;
                        Float de_pot = force_[k+index_offset_group_].pot*dm;
                        energy_.de_cum += de_pot;
                        energy_.de_binary_interrupt += de_pot;
                        energy_sd_.de_cum += de_pot;
                        energy_sd_.de_binary_interrupt += de_pot;

                        // correct kinetic energy of cm
                        ASSERT(!groups[k].particles.isOriginFrame());
                        // first remove mass loss kinetic energy assuming original cm velocity
                        auto& vcm = pcm.vel;
                        auto& vbin = bink.vel;
                        auto& vbin_bk = groups[k].info.vcm_record;
                        //Float vbcm[3] = {vcm[0] + vbin_bk[0], vcm[1] + vbin_bk[1], vcm[2] + vbin_bk[2]};
                        Float de_kin = 0.5*dm*(vcm[0]*vcm[0]+vcm[1]*vcm[1]+vcm[2]*vcm[2]);
                        // then correct c.m. motion if the c.m. velocity is shifted, 
                        // this can be by adding m_cm(new) * v_cm(new;rest) \dot v_cm(old;origin)
                        Float dvbin[3] = {vbin[0] - vbin_bk[0], vbin[1] - vbin_bk[1], vbin[2] - vbin_bk[2]};
                        de_kin += bink.mass*(dvbin[0]*vcm[0]+dvbin[1]*vcm[1]+dvbin[2]*vcm[2]);
                        // quadratic completion of the c.m. kinetic-energy change:
                        // exact form is 0.5*dm*|V|^2 + M_new*(dvbin.V) + 0.5*M_new*|dvbin|^2;
                        // the two linear terms above suffice for wind mass loss (dvbin ~ 0)
                        // but a natal kick has |dvbin| ~ v_kick, making the missing term of
                        // the kick-energy scale (0.5*m_ns*v_kick^2): without it the kick
                        // energy enters the measured energy but never the reference
                        // (one-off Error_PP jump, 2026-11-03 reproducer petar_estep_1863e)
                        Float de_kin_quad = 0.5*bink.mass*(dvbin[0]*dvbin[0]+dvbin[1]*dvbin[1]+dvbin[2]*dvbin[2]);
                        de_kin += de_kin_quad;
                        energy_.de_cum += de_kin;
                        energy_.de_binary_interrupt += de_kin;
                        // SD gauge: for a change interrupt the AR-side de_sd credit already
                        // books the same c.m. recoil (root-CM kinetic term in ekin_sd_), so
                        // adding the quadratic here double-counts it (measured residual
                        // -0.5*M*|v_root|^2, wide0.9 reproducer 2026-11-03); the merge/destroy
                        // branch zeroes the AR SD reference and discards that credit, so only
                        // there must the Hermite side book the recoil itself
                        Float de_kin_sd = (interrupt_binary.status==AR::InterruptStatus::merge
                                           || interrupt_binary.status==AR::InterruptStatus::destroy)
                                          ? de_kin : (de_kin - de_kin_quad);
                        // (2026-11-03, sd-gauge kick weighting) on the change branch the AR-side
                        // de_sd credit at the interrupt books the post-kick root-CM kinetic
                        // (0.5*M_new*|v_root|^2, unweighted) into de_sd_change_cum_, but the
                        // measured ekin_sd_ drops that term at the first per-step rescale after
                        // the frame re-center; record it here so accumDESlowDownChange can
                        // subtract the unconsumed credit once when the group SD change is
                        // accumulated (measured convention). merge/destroy zero the AR SD
                        // reference and unwind the credit themselves - nothing to record.
                        if (interrupt_binary.status==AR::InterruptStatus::change)
                            groups[k].info.sd_kick_credit_pending += 0.5*bink.mass*(dvbin[0]*dvbin[0]
                                                                                 + dvbin[1]*dvbin[1]
                                                                                 + dvbin[2]*dvbin[2]);
                        else
                            // merge/destroy: the AR SD-reference zeroing unwinds the
                            // event credit itself (de_sd_change_cum_ -= etot_sd_ref_),
                            // so any recorded pending must not be subtracted later
                            groups[k].info.sd_kick_credit_pending = 0.0;
                        energy_sd_.de_cum += de_kin_sd;
                        energy_sd_.de_binary_interrupt += de_kin_sd;

                        // back up vcm for later on perturbation kinetic energy correction
                        vbin_bk[0] = vbin[0];
                        vbin_bk[1] = vbin[1];
                        vbin_bk[2] = vbin[2];


                        // update particle dm, velocity should not change to be consistent with frame
                        pcm.mass += dm;
                        //particles.cm.mass += dm;

                        if (interrupt_binary.status==AR::InterruptStatus::merge||interrupt_binary.status==AR::InterruptStatus::destroy)  {
                            index_group_merger_.addMember(k);
                            #pragma omp atomic
                            profile.merge_group_count++;
                        }
                        else {
                            // set initial step flag 
                            if (abs(dm/pcm.mass) > manager->reinitialize_step_dm_criterion || abs(de_kin/energy_.ekin) > manager->reinitialize_step_de_criterion)
                                groups[k].perturber.initial_step_flag=true;

                            if (step.correctTimeRoundOff(pcm.time + pcm.dt) >time_next) {
                                ASSERT(i>=n_act_group_);
                                // set cm step to reach time_next
                                pcm.dt = time_next - pcm.time;
                                time_next_[k+index_offset_group_] = time_next;
                                // recored index in index_dt_sort of the interrupt case for moving later
                                interrupt_index_dt_group_list[n_interrupt_change_dt++] = i;
                            }
                        }

                        }
                    }
                    // record interrupt information
                    else if (ar_manager->interaction.interrupt_detection_option==2) { 
                        #pragma omp critical
                        {    
                        auto bin = interrupt_binary.getBinaryTreeAddress();
                        if (!bin->isMemberTree(0) && !bin->isMemberTree(1)){
                            // only recored binary interruption
                            interrupt_binary_info_list_.addMember(interrupt_binary);
                            auto& binfo = interrupt_binary_info_list_.getLastMember();
                            binfo.backupBinaryTreeLocal();
                        }
                            
                        //    interrupt_group_dt_sorted_group_index_ = i;
                        // ASSERT(time_next - interrupt_binary_.time_now + ar_manager->time_error_max >= 0.0);
                        //    return interrupt_binary_;
                        //
                        }
                    }
                }
#ifdef HERMITE_DEBUG
                // groups[k].getTime() returns the internal integrated time (the AR clock),
                // matching the internal time_next.
                const Float time_now = groups[k].getTime();
                const Float time_diff = abs(time_now - time_next);
                // time_next is passed to the AR integrator as its _time_end, so this
                // tolerance must match the effective time_error clamped inside
                // AR::TimeTransformedSymplecticIntegrator::integrateToTime (a few ulps of
                // |time|), otherwise the AR group can legitimately finish up to that bound
                // away and this debug check would falsely fire near the round-off limit.
                const Float time_tol = std::max(ar_manager->time_error_max,
                                                Float(4.0)*std::numeric_limits<Float>::epsilon()*std::max(abs(time_next), Float(1.0)));
                ASSERT(time_diff <= time_tol);
#endif

                //double end_time = omp_get_wtime(); // End time for this thread
                //int i_omp = omp_get_thread_num();
                //thread_times[i_omp] += (end_time - start_time); // Accumulate time for this thread
            }

            // Print thread-specific times
            //for (int t = 0; t < omp_get_max_threads(); t++) {
            //    std::cout << "Thread " << t << " CPU time: " << thread_times[t] << " seconds" << std::endl;
            //}

            // Make sure the index list is in increasing order, to make the following shift work correctly             
            std::sort(interrupt_index_dt_group_list, interrupt_index_dt_group_list+n_interrupt_change_dt);

            // update index_dt_sorted_group_ due to the change of dt
            if (n_interrupt_change_dt>0) {
                // shift position starts from the last interrupt index in sorted list (right to left)
                int ishift_start = interrupt_index_dt_group_list[n_interrupt_change_dt-1]; 
                // back up group index
                int interrupt_index_group_list[n_interrupt_change_dt];
                interrupt_index_group_list[0] = index_dt_sorted_group_[ishift_start];
                // this is to record the offset need to shift index in sorted list
                int shift_offset=1;
                // scan from last interrupt index to first 
                for (int i=n_interrupt_change_dt-2; i>=0; i--) {
                    // shift left edge
                    int k = interrupt_index_dt_group_list[i];
                    // back up next index
                    interrupt_index_group_list[shift_offset] = index_dt_sorted_group_[k];
                    
                    for (int j=ishift_start; j>k+shift_offset; j--) {
                        index_dt_sorted_group_[j] = index_dt_sorted_group_[j-shift_offset];
                    }
                    // set new starting position
                    ishift_start = k+shift_offset;
                    // increase offset
                    shift_offset++;
                }
                ASSERT(shift_offset==n_interrupt_change_dt);
                // shift the range from the first k to beginning of sorted list
                for (int j=ishift_start; j>=shift_offset; j--) {
                    index_dt_sorted_group_[j] = index_dt_sorted_group_[j-shift_offset];
                }

                // add all interrupted group indice in front of index_dt_sorted_group_
                for (int i=0; i<n_interrupt_change_dt; i++) {
                    index_dt_sorted_group_[i] = interrupt_index_group_list[i];
                }
                n_act_group_  += n_interrupt_change_dt;
                n_act_group_ = std::min(n_act_group_, n_group_tot);

#ifdef HERMITE_DEBUG
                // check whether the new list is consistent with table_group_mask_ 
                int table_check_mask[n_group_tot];
                for (int i=0; i<n_group_tot; i++) table_check_mask[i]=0;
                for (int i=0; i<index_dt_sorted_group_.getSize(); i++) table_check_mask[index_dt_sorted_group_[i]]++;
                for (int i=0; i<n_group_tot; i++) {
                    ASSERT((table_check_mask[i]==1&&!table_group_mask_[i])||(table_check_mask[i]==0&&table_group_mask_[i]));
                }
                for (int i=0; i<n_act_group_; i++) {
                    ASSERT(time_next_[index_dt_sorted_group_[i]+index_offset_group_] == time_next);
                }
                if (n_act_group_<n_group_tot) {
                    ASSERT(time_next_[index_dt_sorted_group_[n_act_group_]+index_offset_group_] > time_next);
                }
#endif
            }

            // when no interrupt, clear interrupt records
            //interrupt_group_dt_sorted_group_index_ = -1;
            //interrupt_binary_.clear();

            //return interrupt_binary_;
#ifdef SDAR_TIME_MEASURE
            profile.prof_hermite_group.end();
            profile.prof_tot.end();
#endif
        }

        //! modify single particles due to external functions, update energy
        void modifySingleParticles() {
            if (n_act_single_==0) return;
#ifdef SDAR_TIME_MEASURE
            profile.prof_tot.start();
            profile.prof_modify_single.start();
#endif
            int mod_index[n_act_single_];
            int n_mod=0;
            for (int i=0; i<n_act_single_; i++) {
                int k = index_dt_sorted_single_[i];
                // use pred particle to back up velocity, it will be update at predictionAll, thus safe to change
                auto& pk = particles[k];
                auto& rbk = pred_[k].pos;
                auto& vbk = pred_[k].vel;
                auto& mbk = pred_[k].mass;
                vbk[0] = pk.vel[0];
                vbk[1] = pk.vel[1];
                vbk[2] = pk.vel[2];
                mbk = pk.mass;

                int modified_flag=ar_manager->interaction.modifyOneParticle(pk, time_+time_offset_, getNextTime()+time_offset_);
                if (modified_flag) {
                    auto& v = pk.vel;
#ifdef HERMITE_DEBUG_PRINT
                    std::cerr<<"Modify one particle: modify_flag: "<<modified_flag
                             <<" time: "<<pk.time
                             <<" dt: "<<pk.dt
                             <<" mass_bk: "<<mbk
                             <<" mass_new: "<<pk.mass
                             <<" vel_bk: "<<vbk[0]<<" "<<vbk[1]<<" "<<vbk[2]
                             <<" vel_new: "<<v[0]<<" "<<v[1]<<" "<<v[2]
                             <<std::endl;
#endif
                    // correct potential energy 
                    Float dm = pk.mass - mbk;
                    Float de_pot = force_[k].pot*dm;
                    energy_.de_cum += de_pot;
                    energy_.de_modify_single += de_pot;
                    energy_sd_.de_cum += de_pot;
                    energy_sd_.de_modify_single += de_pot;
                    
                    // correct kinetic energy
                    // first calc original kinetic energy;
                    Float de_kin = -0.5*mbk*(vbk[0]*vbk[0]+vbk[1]*vbk[1]+vbk[2]*vbk[2]);
                    // then new energy
                    Float ekin_new = 0.5*pk.mass*(v[0]*v[0]+v[1]*v[1]+v[2]*v[2]);
                    de_kin += ekin_new;
                    energy_.de_cum += de_kin;
                    energy_.de_modify_single += de_kin;
                    energy_sd_.de_cum += de_kin;
                    energy_sd_.de_modify_single += de_kin;
                    
                    // if change is not significant, no need to reinitialize step
                    if (abs(dm/pk.mass) > manager->reinitialize_step_dm_criterion || abs(de_kin/ekin_new) > manager->reinitialize_step_de_criterion)
                        neighbors[k].initial_step_flag = true;

                    // use predictor as template particle with mass of dm
                    mbk = pk.mass-mbk;
                    rbk[0] = pk.pos[0];
                    rbk[1] = pk.pos[1];
                    rbk[2] = pk.pos[2];
                    mod_index[n_mod++] = k;

                    //update time next
                    time_next_[k] = step.correctTimeRoundOff(pk.time + pk.dt);
                }
            }

            // fix over-corrected potential
            if (n_mod>1) {
                Float de_pot = 0.0;
                for (int i=0; i<n_mod; i++) {
                    for (int j=0; j<i; j++) {
                        de_pot += manager->interaction.calcEnergyPotSingleSingle(pred_[mod_index[i]],pred_[mod_index[j]]);
                    }
                }
                energy_.de_cum += de_pot;
                energy_.de_modify_single += de_pot;
                energy_sd_.de_cum += de_pot;
                energy_sd_.de_modify_single += de_pot;
            }
#ifdef SDAR_TIME_MEASURE
            profile.prof_modify_single.end();
            profile.prof_tot.end();
#endif
        }
        

        //! Integration single active particles and update steps 
        /*! Integrated to next time given by minimum step particle
        */
        void integrateSingleOneStepAct() {
#ifdef SDAR_TIME_MEASURE
            profile.prof_tot.start();
            profile.prof_hermite_single.start();
#endif            

            ASSERT(checkParams());
            ASSERT(!particles.isModified());
            ASSERT(initial_system_flag_);
            ASSERT(!modify_system_flag_);
            ASSERT(n_init_group_==0&&n_init_single_==0);
            //ASSERT(ar_manager->interrupt_detection_option!=2||(ar_manager->interrupt_detection_option==2&&interrupt_binary_.status==AR::InterruptStatus::none));
            // get next time
            Float time_next = getNextTime();

            dt_limit_ = step.calcNextDtLimit(time_next);

            // prediction positions
            predictAll(time_next);

            // check resolve status
            checkGroupResolve(n_act_group_);
            writeBackResolvedGroupAndCreateJParticleList(true);

            int* index_single = index_dt_sorted_single_.getDataAddress();
            int* index_group = index_dt_sorted_group_.getDataAddress();

            calcAccJerkNBList(index_single, n_act_single_, index_group, n_act_group_);

            correctAndCalcDt4thList(index_single, n_act_single_, index_group, n_act_group_, dt_limit_);

            updateTimeNextList(index_single, n_act_single_, index_group, n_act_group_);

            // update time
            time_ = time_next;

            // profile
            profile.hermite_single_step_count += n_act_single_;
            profile.hermite_group_step_count += n_act_group_;

#ifdef SDAR_TIME_MEASURE
            profile.prof_hermite_single.end();
            profile.prof_tot.end();
#endif            
        }

        //! Integrate a list of particle to current time (ingore dt)
        /*! Integrate a list of particle to current time.
          @param[in] _time_next: time to integrate (without offset)
          @param[in] _particle_index: particle index to integrate
          @param[in] _n_particle: number of particles
        */
        void integrateToTimeList(const Float _time_next,
                                 const int* _particle_index,
                                 const int _n_particle) {
            ASSERT(checkParams());
            ASSERT(!particles.isModified());
            ASSERT(initial_system_flag_);

            if (_n_particle==0) return;

            // adjust dt
            int index_single_select[_n_particle];
            int n_single_select =0;
            int index_group_select[std::max(groups.getSize(),1)];
            int n_group_select =0;

            auto* ptcl = particles.getDataAddress();
            auto* group_ptr = groups.getDataAddress();
            for (int i=0; i<_n_particle; i++){
                const int k = _particle_index[i];
                if (k<index_offset_group_) {
                    if (table_single_mask_[k]) continue;
                    if (step.correctTimeRoundOff(ptcl[k].time)>=_time_next) continue;
                    ptcl[k].dt = _time_next - ptcl[k].time;
                    index_single_select[n_single_select++] = k;
                }
                else {
                    const int kg = k - index_offset_group_;
                    if (table_group_mask_[kg]) continue;
                    auto& pcm = group_ptr[kg].particles.cm;
                    if (step.correctTimeRoundOff(pcm.time)>=_time_next) continue;
                    pcm.dt = _time_next - pcm.time;
                    index_group_select[n_group_select++] = kg;
                }
            }


            if (n_single_select>0 || n_group_select>0) {

                calcAccJerkNBList(index_single_select, n_single_select, index_group_select, n_group_select);

                correctAndCalcDt4thList(index_single_select, n_single_select, index_group_select, n_group_select, dt_limit_);

                updateTimeNextList(index_single_select, n_single_select, index_group_select, n_group_select);
            }
        }

        //! sort time step array and select active particles
        /*! Make sure time_next_ is updated already
         */
        void sortDtAndSelectActParticle() {
#ifdef SDAR_TIME_MEASURE
            profile.prof_tot.start();
            profile.prof_select_act.start();
#endif
            // sort single
            std::sort(index_dt_sorted_single_.getDataAddress(), index_dt_sorted_single_.getDataAddress()+n_act_single_, SortIndexDtSingle(time_next_.getDataAddress()));
            // sort group
            std::sort(index_dt_sorted_group_.getDataAddress(), index_dt_sorted_group_.getDataAddress()+n_act_group_, SortIndexDtGroup(time_next_.getDataAddress(), index_offset_group_));

            // get minimum next time from single and group
            time_next_min_ = NUMERIC_FLOAT_MAX;
            if (index_dt_sorted_single_.getSize()>0) time_next_min_ = time_next_[index_dt_sorted_single_[0]];
            if (index_dt_sorted_group_.getSize()>0) time_next_min_ = std::min(time_next_min_, time_next_[index_dt_sorted_group_[0]+index_offset_group_]);
            ASSERT(time_next_min_>0.0);

            // find active singles
            const int n_singles = index_dt_sorted_single_.getSize();
            for(n_act_single_=0; n_act_single_<n_singles; n_act_single_++){
                if (time_next_min_ < time_next_[index_dt_sorted_single_[n_act_single_]]) break;
            }

#ifdef HERMITE_DEBUG
            for (int i=0; i<n_singles-1; i++) {
                const int k= index_dt_sorted_single_[i];
                const int k1= index_dt_sorted_single_[i+1];
                ASSERT(particles[k].dt<=particles[k1].dt);
                ASSERT(time_next_[k]<=time_next_[k1]);
            }
#endif

            // find active groups
            const int n_groups = index_dt_sorted_group_.getSize();
            for(n_act_group_=0; n_act_group_<n_groups; n_act_group_++){
                if (time_next_min_ < time_next_[index_dt_sorted_group_[n_act_group_] + index_offset_group_]) break;
            }

#ifdef HERMITE_DEBUG
            for (int i=0; i<n_groups-1; i++) {
                const int k= index_dt_sorted_group_[i];
                const int k1= index_dt_sorted_group_[i+1];
                ASSERT(groups[k].particles.cm.dt<=groups[k1].particles.cm.dt);
                ASSERT(k<groups.getSize());
                ASSERT(k1<groups.getSize());
                ASSERT(time_next_[k+index_offset_group_]<=time_next_[k1+index_offset_group_]);
            }
#endif

            ASSERT(!(n_act_single_==0&&n_act_group_==0));

#ifdef SDAR_TIME_MEASURE
            profile.prof_select_act.end();
            profile.prof_tot.end();
#endif
        }

        //! write back group members to particles
        void writeBackGroupMembers() {
            const int n_group = index_dt_sorted_group_.getSize();
            for (int i=0; i<n_group; i++) {
                const int k = index_dt_sorted_group_[i];
                ASSERT(table_group_mask_[k]==false);
                groups[k].template writeBackParticlesOriginFrame<Tparticle>(); 
            }
        }

#ifdef ADJUST_GROUP_DEBUG
        //! true N-body energy in the origin frame (groups written back first); O(N^2), debug bench only
        Float geidCalcEtotTrue() {
            writeBackGroupMembers();
            const auto* geid_ptcl = particles.getDataAddress();
            const int geid_n = particles.getSize();
            const Float geid_G = ar_manager->interaction.gravitational_constant;
            Float geid_ekin = 0.0, geid_epot = 0.0;
            for (int i=0; i<geid_n; i++) {
                const auto& pi = geid_ptcl[i];
                if (pi.mass<=0.0) continue;
                geid_ekin += 0.5*pi.mass*(pi.vel[0]*pi.vel[0]+pi.vel[1]*pi.vel[1]+pi.vel[2]*pi.vel[2]);
                for (int j=i+1; j<geid_n; j++) {
                    const auto& pj = geid_ptcl[j];
                    if (pj.mass<=0.0) continue;
                    const Float dr0 = pj.pos[0]-pi.pos[0];
                    const Float dr1 = pj.pos[1]-pi.pos[1];
                    const Float dr2 = pj.pos[2]-pi.pos[2];
                    geid_epot -= geid_G*pi.mass*pj.mass/sqrt(dr0*dr0+dr1*dr1+dr2*dr2);
                }
            }
            return geid_ekin+geid_epot;
        }
#endif

        //! correct Etot slowdown reference due to the groups change
        /*! @param[in] _igroup: group index to accumulative de_sd_change_cum
         */
        void accumDESlowDownChangeBreakGroup(const int _igroup) {
            auto& groupi = groups[_igroup];
            // (2026-11-03, sd-gauge kick weighting) the break accounting below consumes
            // the group's de_sd_change_cum_ as-is (including any unconsumed root-CM
            // credit) and compensates it through the shutdown term (etot - etot_sd);
            // drop the pending here WITHOUT subtracting to preserve that behavior
            groupi.info.sd_kick_credit_pending = 0.0;
            Float de_binary_interrupt  = groupi.getDEChangeBinaryInterrupt();
            energy_.de_binary_interrupt += de_binary_interrupt;
            energy_.de_cum += de_binary_interrupt;
            energy_sd_.de_cum += groupi.getDESlowDownChangeCum();
            energy_sd_.de_binary_interrupt += groupi.getDESlowDownChangeBinaryInterrupt();
            // add the change due to the shutdown of slowdown 
            Float etot = groupi.getEkin() + groupi.getEpot();
            Float etot_sd = groupi.getEkinSlowDown() + groupi.getEpotSlowDown();
            energy_sd_.de_cum += etot - etot_sd;
            // add kinetic correction due to vcm change
            auto& vcm = groupi.particles.cm.vel;
            auto& bink = groupi.info.getBinaryTreeRoot();
            auto& vbin = bink.vel;
            auto& vbin_bk = groupi.info.vcm_record;
            Float dvbin[3] = {vbin[0] - vbin_bk[0], vbin[1] - vbin_bk[1], vbin[2] - vbin_bk[2]};
            Float de_kin = bink.mass*(dvbin[0]*vcm[0]+dvbin[1]*vcm[1]+dvbin[2]*vcm[2]);
            Float epert = manager->interaction.calcEnergyPertOneGroup(groupi, perturber);
            energy_.de_cum += (epert - groupi.info.epert_record) - de_kin;
            energy_sd_.de_cum += (epert - groupi.info.epert_record) - de_kin ;
#ifdef ADJUST_GROUP_DEBUG
            {
                auto& sd_dbg = bink.slowdown;
                std::ios::fmtflags geid_f = std::cerr.flags();
                std::streamsize geid_p = std::cerr.precision();
                std::cerr<<std::setprecision(17)<<"Group break:"
                         <<" time: "<<getTime()
                         <<" event: "<<geid_event_count_
                         <<" i_group: "<<_igroup
                         <<" N_member: "<<groupi.particles.getSize()
                         <<" Member_index:";
                for (int q=0; q<groupi.info.particle_index.getSize(); q++)
                    std::cerr<<" "<<groupi.info.particle_index[q];
                std::cerr  // bookkeeping terms booked at break
                         <<" dE_interrupt: "<<de_binary_interrupt
                         <<" dE_SD_change_cum: "<<groupi.getDESlowDownChangeCum()
                         <<" Etot_group: "<<etot
                         <<" Etot_SD_group: "<<etot_sd
                         <<" dE_SD_shutdown: "<<(etot-etot_sd)
                         <<" epert: "<<epert
                         <<" epert_record: "<<groupi.info.epert_record
                         <<" dEpert: "<<(epert-groupi.info.epert_record)
                         <<" dE_kin: "<<de_kin
                         // slowdown state at break
                         <<" SD: "<<sd_dbg.getSlowDownFactor()
                         <<" SD(org): "<<sd_dbg.getSlowDownFactorOrigin()
                         <<" SD(max): "<<sd_dbg.getSlowDownFactorMax()
                         <<" SD(ref): "<<sd_dbg.getSlowDownFactorReference()
                         <<" Pert_In: "<<sd_dbg.pert_in
                         <<" Pert_Out: "<<sd_dbg.pert_out
                         <<" period: "<<sd_dbg.period
                         <<" timescale: "<<sd_dbg.timescale
                         <<" time_update: "<<sd_dbg.getUpdateTime()
                         <<" time_to_update: "<<(sd_dbg.getUpdateTime()-time_)
                         // AR sync phase at break
                         <<" AR_time: "<<groupi.getTime()
                         <<" time_diff: "<<(time_-groupi.getTime())
                         <<" step: "<<groupi.profile.step_count_sum
                         <<" step(tsyn): "<<groupi.profile.step_count_tsyn_sum
                         // energy references at break
                         <<" Etot_ref: "<<groupi.getEtotRef()
                         <<" Etot_SD_ref: "<<groupi.getEtotSlowDownRef()
                         <<std::endl;
                std::cerr.flags(geid_f);
                std::cerr.precision(geid_p);
            }
#endif
        }

        //! correct Etot slowdown reference due to the groups change
        void accumDESlowDownChange() {
            const int n_group = index_dt_sorted_group_.getSize();
            ASSERT(n_group <= groups.getSize());
            for (int k=0; k<n_group; k++) {
                const int i = index_dt_sorted_group_[k];
                ASSERT(i<groups.getSize());
                ASSERT(i>=0);
                auto& gi = groups[i];

                // interrupt energy
                Float de_binary_interrupt  = gi.getDEChangeBinaryInterrupt();
                energy_.de_binary_interrupt += de_binary_interrupt;
                energy_.de_cum += de_binary_interrupt;
                gi.resetDEChangeBinaryInterrupt();

                // slowdown energy
                // (2026-11-03, sd-gauge kick weighting) remove the unconsumed root-CM
                // credit recorded at a change-branch interrupt: the measured ekin_sd_
                // does not carry it (dropped by the first per-step rescale), so the
                // Hermite SD reference must not either; one subtraction per recorded
                // credit, then clear (the group may persist and accumulate anew)
                energy_sd_.de_cum += gi.getDESlowDownChangeCum() - gi.info.sd_kick_credit_pending;
                energy_sd_.de_binary_interrupt += gi.getDESlowDownChangeBinaryInterrupt() - gi.info.sd_kick_credit_pending;
                gi.info.sd_kick_credit_pending = 0.0;
                gi.resetDESlowDownChangeCum();
                // slowdown interrupt energy
                gi.resetDESlowDownChangeBinaryInterrupt();
            } 
        }

        // correct energy due to mass change
        /*
          @param[in] _bin: interrupted binary to correct
          \return total mass change
        Float correctMassChangePotEnergyBinaryIter(AR::BinaryTree<Tparticle>& _bin) {
            Float dm_tot = 0.0;
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) dm_tot += correctMassChangePotEnergyBinaryIter(*_bin.getMemberAsTree(k));
                else {
                    //int i = _bin.getMemberIndex(k);
                    //Float& pot = force_[i].pot;
                    auto* pi = _bin.getMember(k);
                    dm_tot += pi->dm;
                    //Float de_pot = pot*pi->dm;
                    de_sd_change_cum_ += de_pot;
                    de_sd_change_interrupt_ += de_pot;
                    pi->dm = 0.0;
                }
            }
            return dm_tot;
        }
         */

        //! calculate slowdown energy
        /*! @param[in] _initial_flag: if true, set energy reference
         */
        void calcEnergySlowDown(const bool _initial_flag = false) {
            writeBackGroupMembers();
            // use a tempare array instead of modify pred_. As a good design, the function of calc energy should not influence integration.
            Tparticle ptmp[particles.getSize()];
            const auto* ptcl = particles.getDataAddress();
            const auto* pred = pred_.getDataAddress();

            // in single case, if particle time is not the current time, used predicted particle
            const int n_single = index_dt_sorted_single_.getSize();
            for (int k=0; k<n_single; k++){
                const int i = index_dt_sorted_single_[k];
                if (ptcl[i].time == time_) ptmp[i] = ptcl[i];
                else ptmp[i] = pred[i];
            }

            // in binary case, if c.m. is not up to date, correct member pos and vel
            const int n_group = index_dt_sorted_group_.getSize();
            ASSERT(n_group <= groups.getSize());
            auto* group_ptr = groups.getDataAddress();
            for (int k=0; k<n_group; k++) {
                const int i = index_dt_sorted_group_[k];
                const auto& groupi = group_ptr[i];
                const auto& pcm = groupi.particles.cm;
                auto& predcm = pred[i+index_offset_group_];

                const int n_member = groupi.particles.getSize();
                for (int j=0; j<n_member; j++) {
                    const int kj = groupi.info.particle_index[j];
                    ASSERT(kj<particles.getSize());
                    ptmp[kj] = ptcl[kj];
                    // if not up to date, add difference of predicted and current cm pos and vel to predicted members 
                    if (pcm.time < time_ ) {
                        ptmp[kj].pos[0] += predcm.pos[0] - pcm.pos[0];
                        ptmp[kj].pos[1] += predcm.pos[1] - pcm.pos[1];
                        ptmp[kj].pos[2] += predcm.pos[2] - pcm.pos[2];
                        ptmp[kj].vel[0] += predcm.vel[0] - pcm.vel[0];
                        ptmp[kj].vel[1] += predcm.vel[1] - pcm.vel[1];
                        ptmp[kj].vel[2] += predcm.vel[2] - pcm.vel[2];
                    }
                }
            }            

            // since a part of particles are not up to date, used predict particles to calculate energy, 
            // notice pred_.size is larger than particles.size because group c.m. is in pred_.
            manager->interaction.calcEnergy(energy_, ptmp, particles.getSize(), groups.getDataAddress(), index_dt_sorted_group_.getDataAddress(), index_dt_sorted_group_.getSize(), perturber);
            accumDESlowDownChange();
            // slowdown energy
            energy_sd_.ekin = energy_.ekin;
            energy_sd_.epot = energy_.epot;
            energy_sd_.epert= energy_.epert;
            for (int i=0; i<groups.getSize(); i++) {
                auto& gi = groups[i];
                energy_sd_.ekin -= gi.getEkin();
                energy_sd_.epot -= gi.getEpot(); 

                energy_sd_.ekin += gi.getEkinSlowDown();
                energy_sd_.epot += gi.getEpotSlowDown();
            }
            if (_initial_flag) {
                energy_init_ref_ = energy_.getEtot();
            }
            energy_.etot_ref    = energy_init_ref_ + energy_.de_cum;
            energy_sd_.etot_ref = energy_init_ref_ + energy_sd_.de_cum;
        }

        //! get slowdown energy error
        Float getEnergyErrorSlowDown() const {
            return energy_sd_.getEnergyError();
        }

        //! get energy error 
        /*! \return energy error
         */
        Float getEnergyError() const {
            return energy_.getEnergyError();
        }

        //! Get current total energy from ekin and epot
        /*! \return total integrated energy 
         */
        Float getEtot() const {
            return energy_.getEtot();
        }

        //! Get current total integrated energy 
        /*! \return total integrated energy 
         */
        Float getEtotRef() const {
            return energy_.etot_ref;
        }

        //! Get current total energy with slowdown from ekin_sd and epot_sd
        /*! \return total energy with slowdown
         */
        Float getEtotSlowDown() const {
            return energy_sd_.getEtot();
        }

        //! Get current total integrated energy with inner slowdown
        /*! \return total integrated energy with inner slowdown
         */
        Float getEtotSlowDownRef() const {
            return energy_sd_.etot_ref;
        }

        //! Get current kinetic energy
        /*! \return current kinetic energy
         */
        Float getEkin() const {
            return energy_.ekin;
        }

        //! Get current kinetic energy with slowdown
        /*! \return current slowdown kinetic energy
         */
        Float getEkinSlowDown() const {
            return energy_sd_.ekin;
        }

        //! Get current potential energy
        /*! \return current potetnial energy (negative value for bounded systems)
         */
        Float getEpot() const {
            return energy_.epot;
        }

        //! Get current potential energy with slowdown
        /*! \return current potetnial energy with slowdown (negative value for bounded systems)
         */
        Float getEpotSlowDown() const {
            return energy_sd_.epot;
        }

        //! get cumulative slowdown energy change due to slowdown change
        Float getDESlowDownChangeCum() const {
            return energy_sd_.de_cum;
        }

        //! reset cumulative slowdown energy change due to slowdown change
        void resetDESlowDownChangeCum()  {
            energy_sd_.de_cum = 0.0;
        }

        //! get cumulative slowdown energy change due to interruption
        Float getDESlowDownChangeBinaryInterrupt() const {
            return energy_sd_.de_binary_interrupt;
        }

        //! reset cumulative slowdown energy change due to interruption
        void resetDESlowDownChangeBinaryInterrupt()  {
            energy_sd_.de_binary_interrupt = 0.0;
        }

        //! get cumulative slowdown energy change due to modification of one particle
        Float getDESlowDownChangeModifySingle() const {
            return energy_sd_.de_modify_single;
        }

        //! reset cumulative slowdown energy change due to modification of one particle
        void resetDESlowDownChangeModifySingle()  {
            energy_sd_.de_modify_single = 0.0;
        }

        //! get cumulative energy change 
        Float getDEChangeCum() const {
            return energy_.de_cum;
        }

        //! reset cumulative energy change
        void resetDEChangeCum()  {
            energy_.de_cum = 0.0;
        }

        //! get cumulative energy change due to interruption
        Float getDEChangeBinaryInterrupt() const {
            return energy_.de_binary_interrupt;
        }

        //! reset cumulative energy change due to interruption
        void resetDEChangeBinaryInterrupt()  {
            energy_.de_binary_interrupt = 0.0;
        }

        //! get cumulative energy change due to modification of one particle
        Float getDEChangeModifySingle() const {
            return energy_.de_modify_single;
        }

        //! reset cumulative energy change due to modification of one particle
        void resetDEChangeModifySingle()  {
            energy_.de_modify_single = 0.0;
        }

        //! get next time for intergration
        Float getNextTime() const {
            return time_next_min_;
        }

        //! get current integration time 
        Float getTimeInt() const {
            return time_;
        }

        //! get current real time
        Float getTime() const {
            return time_+time_offset_;
        }

        //! set time offset
        void setTimeOffset(const Float& _time_offset) {
            time_offset_ = _time_offset;
        }

        //! Shift the internal time origin
        /*! Subtract _dt from all internal clocks (Hermite time_, particle times, group
          AR internal clocks) and add it to the time offsets, keeping the real physical
          time (getTime()) unchanged. This keeps the internal clock small so that the
          machine round-off limit (eps*|time|) does not degrade over very long runs.
          @param[in] _dt: shift amount, must be a multiple of dt_min so the block-time
          step grid (correctTimeRoundOff) stays aligned.
         */
        void shiftTimeOrigin(const Float _dt) {
            time_ -= _dt;
            time_offset_ += _dt;
            time_next_min_ -= _dt;
            // all real particles (singles and group members, members are referenced)
            auto* ptcl = particles.getDataAddress();
            for (int i=0; i<particles.getSize(); i++) ptcl[i].time -= _dt;
            // all AR groups (their internal time_, cm.time and time stamps)
            auto* group_ptr = groups.getDataAddress();
            for (int i=0; i<groups.getSize(); i++) group_ptr[i].shiftTimeOrigin(_dt);
            // time_next of every single/group in the sorted lists (active and inactive).
            // This is required for consistency: time_next_[k] = correctTimeRoundOff(time_k+dt_k)
            // must match the shifted time_k. Since _dt is a multiple of dt_min,
            // correctTimeRoundOff(x-_dt) == correctTimeRoundOff(x) - _dt, so the block grid
            // stays aligned. Masked/cleared groups are not in the lists and are recomputed
            // (updateTimeNextList) on reactivation.
            auto* tn = time_next_.getDataAddress();
            for (int i=0; i<index_dt_sorted_single_.getSize(); i++)
                tn[index_dt_sorted_single_[i]] -= _dt;
            for (int i=0; i<index_dt_sorted_group_.getSize(); i++)
                tn[index_dt_sorted_group_[i]+index_offset_group_] -= _dt;
        }

        //! get interrupt group index
        /*! if not exist, return -1
         */
        //int getInterruptGroupIndex() const {
        //    if (interrupt_group_dt_sorted_group_index_>=0) 
        //        return index_dt_sorted_group_[interrupt_group_dt_sorted_group_index_];
        //    else return -1;
        //}

        //! get interrupt binary (tree) address
        /*! if not exist, return NULL
         */
        //AR::InterruptBinary<Tparticle>& getInterruptBinary() {
        //    return interrupt_binary_;
        //}

        //! get interrupt binary number
        int getNInterrupt() const {
            return interrupt_binary_info_list_.getSize();
        }

        //! get interrupt binary information list
        /*! 
         */
        AR::InterruptBinary<Tparticle>& getInterruptInfo(const int _index) {
            return interrupt_binary_info_list_[_index];
        }

        //! get active number of particles of singles
        int getNActSingle() const{
            return n_act_single_;
        }

        //! get active number of particles of groups
        int getNActGroup() const{
            return n_act_group_;
        }

        //! get initial number of particles of groups
        int getNInitGroup() const{
            return n_init_group_;
        }

        //! get initial number of particles of singles
        int getNInitSingle() const{
            return n_init_single_;
        }

        //! get N groups
        int getNGroup() const {
            return index_dt_sorted_group_.getSize();
        }

        //! get the group slot index of the i-th active group (sorted-time order)
        int getGroupIndexSorted(const int _i) const {
            return index_dt_sorted_group_[_i];
        }

        //! get N single
        int getNSingle() const {
            return index_dt_sorted_single_.getSize();
        }

        //! get group index offset (group index + N_single_max)
        int getIndexOffsetGroup() const {
            return index_offset_group_;
        }

        //! get sorted dt index of singles
        int* getSortDtIndexSingle() {
            return index_dt_sorted_single_.getDataAddress();
        }

        //! get sorted dt index of groups
        int* getSortDtIndexGroup() {
            return index_dt_sorted_group_.getDataAddress();
        }

        //! set the dt-limit radius of one slot (single index or group index + offset)
        /*! index convention as time_next_: single k, group c.m. k+getIndexOffsetGroup() */
        void setRDtLimitOne(const int _slot, const Float _r_dt_limit) {
            r_dt_limit_[_slot] = _r_dt_limit;
        }

        //! print titles of class members using column style
        /*! print titles of class members in one line for column style
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width
          @param[in] _n_sd_list: AR inner slowdown numbers per group (list)
          @param[in] _n_group: total AR group number
          @param[in] _n_sd_tot: total slowdown numbers
        */
        void printColumnTitleAscii(std::ostream & _fout, const int _width, const int _n_sd_list[], const int _n_group, const int _n_sd_tot) {
            _fout<<std::setw(_width)<<"Time"
                 <<std::setw(_width)<<"Time_offset"
                 <<std::setw(_width)<<"dE"
                 <<std::setw(_width)<<"Etot_ref"
                 <<std::setw(_width)<<"Ekin"
                 <<std::setw(_width)<<"Epot"
                 <<std::setw(_width)<<"Epert"
                 <<std::setw(_width)<<"dE_cum"
                 <<std::setw(_width)<<"dE_intr"
                 <<std::setw(_width)<<"dE_mod"
                 <<std::setw(_width)<<"dE_SD"
                 <<std::setw(_width)<<"Etot_SD_ref"
                 <<std::setw(_width)<<"Ekin_SD"
                 <<std::setw(_width)<<"Epot_SD"
                 <<std::setw(_width)<<"Epert_SD"
                 <<std::setw(_width)<<"dE_SD_cum"
                 <<std::setw(_width)<<"dE_SD_intr"
                 <<std::setw(_width)<<"dE_SD_mod"
                 <<std::setw(_width)<<"N_SD";
#if (defined AR_SLOWDOWN_ARRAY) || (defined AR_SLOWDOWN_TREE)
            AR::SlowDown sd_empty;
            int n_sd_count = 0;
            for (int i=0; i<_n_group; i++) {
                n_sd_count += _n_sd_list[i];
                for (int j=0; j<_n_sd_list[i]; j++) 
                    sd_empty.printColumnTitleAscii(_fout, _width);
            }
            ASSERT(_n_sd_tot == n_sd_count);
#endif
            perturber.printColumnTitleAscii(_fout, _width);
            info.printColumnTitleAscii(_fout, _width);
            profile.printColumnTitleAscii(_fout, _width);
            particles.printColumnTitleAscii(_fout, _width);
        }    

        //! print data of class members using column style
        /*! print data of class members in one line for column style. Notice no newline is printed at the end
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width
          @param[in] _n_sd_list: AR inner slowdown numbers per group (list)
          @param[in] _n_group: total AR group number
          @param[in] _n_sd_tot: total slowdown numbers
        */
        void printColumnAscii(std::ostream & _fout, const int _width, const int _n_sd_list[], const int _n_group, const int _n_sd_tot){
            _fout<<std::setw(_width)<<time_
                 <<std::setw(_width)<<time_offset_;
            energy_.printColumnAscii(_fout, _width);
            energy_sd_.printColumnAscii(_fout, _width);
            _fout<<std::setw(_width)<<_n_sd_tot;
            AR::SlowDown sd_empty;
            int n_group_now = groups.getSize();
#if (defined AR_SLOWDOWN_ARRAY) || (defined AR_SLOWDOWN_TREE)
            int n_sd_count = 0;
            for (int i=0; i<_n_group; i++) {
                n_sd_count += _n_sd_list[i];
                if (i<n_group_now) {
                    auto & gi = groups[i];
#ifdef AR_SLOWDOWN_ARRAY
                    int n_sd_in = gi.binary_slowdown.getSize();
                    for (int j=0; j<_n_sd_list[i]; j++) {
                        if (j<n_sd_in) gi.binary_slowdown[j]->slowdown.printColumnAscii(_fout, _width);
                        else sd_empty.printColumnAscii(_fout, _width);
                    }
#else
                    int n_sd_in = gi.info.binarytree.getSize();
                    for (int j=0; j<_n_sd_list[i]; j++) {
                        if (j<n_sd_in) gi.info.binarytree[j].slowdown.printColumnAscii(_fout, _width);
                        else sd_empty.printColumnAscii(_fout, _width);
                    }
#endif
                }
                else {
                    for (int j=0; j<_n_sd_list[i]; j++) sd_empty.printColumnAscii(_fout, _width);
                    sd_empty.printColumnAscii(_fout, _width);
                }
            }
            ASSERT(_n_sd_tot == n_sd_count);
#endif
            perturber.printColumnAscii(_fout, _width);
            info.printColumnAscii(_fout, _width);
            profile.printColumnAscii(_fout, _width);
            particles.printColumnAscii(_fout, _width);
        }        

        //! count steps histogram
        void countStepHist(){
            for(int i=0; i<n_act_single_; i++) {
                int k = index_dt_sorted_single_[i];
                Float dt = particles[k].dt;
                auto p = profile.stephist.find(dt);
                if (p==profile.stephist.end()) profile.stephist[dt] = 1;
                else profile.stephist[dt]++;
            }
            for(int i=0; i<n_act_group_; i++) {
                int k = index_dt_sorted_group_[i];
                Float dt=groups[k].particles.cm.dt;
                auto p = profile.stephist.find(dt);
                if (p==profile.stephist.end()) profile.stephist[dt] = 1;
                else profile.stephist[dt]++;
            }
        }

        //! print step histogram
        void printStepHist(){
            std::cerr<<"Step hist: time = "<<getTime()<<"\n";
            for(auto i=profile.stephist.begin(); i!=profile.stephist.end(); i++) {
                std::cerr<<std::setw(24)<<i->first;
            }
            std::cerr<<std::endl;
            for(auto i=profile.stephist.begin(); i!=profile.stephist.end(); i++) {
                std::cerr<<std::setw(24)<<i->second;
            }
            std::cerr<<std::endl;
        }

    };
}
