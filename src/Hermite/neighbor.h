#pragma once

#include "Common/Float.h"
#include "Common/particle_group.h"
#include "Hermite/hermite_particle.h"
#include <limits>

namespace H4 {
    //! type of neighbor address
    enum class NBType {single, group, none};

    //! initial capacity of the per-group neighbor address list
    /*! The list grows on demand (Neighbor::checkAndGrowNeighborAddress) when the
      distance-based rebuild exceeds the initial reservation, so this is only the
      first-allocation size, not a hard cap; the memory follows the actual number
      of neighbors.
    */
    constexpr int neighbor_address_capacity_init = 64;

    // neighbor address 
    template <class Tparticle>
    struct NBAdr{ 
        typedef ParticleH4<Tparticle> Single;
        typedef COMM::ParticleGroup<Tparticle, ParticleH4<Tparticle>> Group;
        // adr;
        void* adr;
        int index;
        NBType type; // -1: undefine; 0: H4particle; 1: ParticleGroup
            
        NBAdr(): adr(NULL), index(-1), type(NBType::none) {}

        NBAdr(Single* _adr, const int _index): adr((void*)_adr), index(_index), type(NBType::single) {}

        NBAdr(Group* _adr, const int _index): adr((void*)_adr), index(_index), type(NBType::group) {}

        NBAdr& operator = (const NBAdr& _nb) {
            adr = _nb.adr;
            index =_nb.index;
            type = _nb.type;
            return *this;
        }
        
    };

    
//! Neighbor information collector
    template <class Tparticle>
    class Neighbor{
    public:

        int r_min_index;   // nearest neighbor index for each ptcl
        int mass_min_index;    // mimimum mass in neighbors
        Float r_min_sq;    // nearest neighbor distance square
        Float r_min_mass;   // nearest neighbor index for each ptcl
        Float mass_min;    // mimimum mass in neighbors
        Float r_neighbor_crit_sq; // neighbor radius criterion
        bool need_resolve_flag; // indicate whether the members need to be resolved for outside
        bool initial_step_flag; // indicate whether the time step need to be initialized due to the change of neighbors
        int n_neighbor_group; // number of group neighbor
        int n_neighbor_single; // number of single neighbor
        COMM::List<NBAdr<Tparticle>> neighbor_address; // neighbor perturber address

        //! constructor
        Neighbor(): r_min_index(-1), mass_min_index(-1), r_min_sq(NUMERIC_FLOAT_MAX), r_min_mass(0.0), mass_min(NUMERIC_FLOAT_MAX), r_neighbor_crit_sq(-1.0), need_resolve_flag(false), initial_step_flag(false), n_neighbor_group(0), n_neighbor_single(0), neighbor_address() {}

        //! check whether parameters values are correct
        /*! \return true: all correct
         */
        bool checkParams() {
            ASSERT(r_neighbor_crit_sq>0.0);
            return true;
        }        


        //! print titles of class members using column style
        /*! print titles of class members in one line for column style
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width (defaulted 20)
        */
        void printColumnTitleAscii(std::ostream & _fout, const int _width=20) {
            _fout<<std::setw(_width)<<"r_min_index"
                 <<std::setw(_width)<<"mass_min_index"
                 <<std::setw(_width)<<"r_min_sq"
                 <<std::setw(_width)<<"r_min_mass"
                 <<std::setw(_width)<<"mass_min"
                 <<std::setw(_width)<<"r_neighbor_crit_sq"
                 <<std::setw(_width)<<"need_resolve_flag"
                 <<std::setw(_width)<<"initial_step_flag"
                 <<std::setw(_width)<<"n_neighbor_group"
                 <<std::setw(_width)<<"n_neighbor_single";
        }

        //! print data of class members using column style
        /*! print data of class members in one line for column style. Notice no newline is printed at the end
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width (defaulted 20)
        */
        void printColumnAscii(std::ostream & _fout, const int _width=20){
            _fout<<std::setw(_width)<<r_min_index
                 <<std::setw(_width)<<mass_min_index
                 <<std::setw(_width)<<r_min_sq
                 <<std::setw(_width)<<r_min_mass
                 <<std::setw(_width)<<mass_min
                 <<std::setw(_width)<<r_neighbor_crit_sq
                 <<std::setw(_width)<<need_resolve_flag
                 <<std::setw(_width)<<initial_step_flag
                 <<std::setw(_width)<<n_neighbor_group
                 <<std::setw(_width)<<n_neighbor_single;
        }

        //! reserve memory for neighbor lists
        /*! 
          @param[in] _nmax: maximum number of neighbors
        */
        void reserveMemNeighborAddress(const int _nmax) {
            neighbor_address.setMode(COMM::ListMode::local);
            neighbor_address.reserveMem(_nmax);
        }

        //! ensure one free slot in the neighbor address list, grow the memory if full
        /*! Amortized O(1) filling: the capacity doubles (with a minimum margin of 32)
          when full, replacing the former fixed cap that either aborted the run
          (single path) or silently overflowed (group path, NDEBUG builds) when the
          actual neighbor number exceeded it.
          Do nothing when the address storage is not initialized (capacity 0, e.g. singles).
          \warning growMem reallocates the array: no pointer obtained from
          neighbor_address.getDataAddress() may be kept across this call
          (audited: all readers are transient within a single call).
        */
        void checkAndGrowNeighborAddress() {
            if (neighbor_address.getSizeMax()==0) return; // address storage not initialized
            if (neighbor_address.getSize() >= neighbor_address.getSizeMax()) {
                const int nmax_new = std::max(2*neighbor_address.getSizeMax(), neighbor_address.getSize()+32);
                neighbor_address.growMem(nmax_new);
            }
        }

        //! clear function
        void clearNoFreeMemNoResizeNeighborAdress() {
            r_min_index = -1;
            mass_min_index = -1;
            r_min_sq = NUMERIC_FLOAT_MAX;
            r_min_mass = 0.0;
            mass_min = NUMERIC_FLOAT_MAX;
            need_resolve_flag = false;
            initial_step_flag = false;
        }

        //! reset neighbor information
        void resetNeighbor() {
            r_min_index = -1;
            mass_min_index = -1;
            r_min_sq = NUMERIC_FLOAT_MAX;
            r_min_mass = 0.0;
            mass_min = NUMERIC_FLOAT_MAX;
            n_neighbor_group = 0;
            n_neighbor_single = 0;
            if (neighbor_address.getSizeMax()>0)
                neighbor_address.resizeNoInitialize(0);            
        }

        //! clear function
        void clear() {
            clearNoFreeMemNoResizeNeighborAdress();
            r_neighbor_crit_sq = -1.0;
            n_neighbor_group = 0;
            n_neighbor_single = 0;
            neighbor_address.clear();
        }

        //! clear no release memory
        void clearNoFreeMem() {
            clearNoFreeMemNoResizeNeighborAdress();
            n_neighbor_group = 0;
            n_neighbor_single = 0;
            if (neighbor_address.getSizeMax()>0)
                neighbor_address.resizeNoInitialize(0);            
        }

        //! check and add neighbor of single
        template <class Tp>
        void checkAndAddNeighborSingle(const Float _r2, Tp& _particle, const Neighbor<Tparticle>& _nbp, const int _index) {
            if (_r2<std::max(r_neighbor_crit_sq,_nbp.r_neighbor_crit_sq)) {
                if (neighbor_address.getSizeMax()>0) {// only add neighbor address if initialized
                    checkAndGrowNeighborAddress();
                    neighbor_address.addMember(NBAdr<Tparticle>(&_particle, _index));
                }
                n_neighbor_single++;
            }
            // mass weighted nearest neigbor
            Float mass = _particle.mass;
            if (_r2*r_min_mass < r_min_sq*mass) {
                r_min_sq = _r2;
                r_min_index = _index;
                r_min_mass = mass;
            }
            // minimum mass
            if(mass_min>mass) {
                mass_min = mass;
                mass_min_index = _index;
            }
            // if neighbor step need update, also set update flag for i particle
            if(_nbp.initial_step_flag) initial_step_flag = true;
        }

        //! check and add neighbor of group
        template <class Tgroup>
        void checkAndAddNeighborGroup(const Float _r2, Tgroup& _group, const int _index) {
            ASSERT(_r2>0.0);
            if (_r2<std::max(r_neighbor_crit_sq, _group.perturber.r_neighbor_crit_sq)) {
                if (neighbor_address.getSizeMax()>0) { // only add neighbor address if initialized
                    checkAndGrowNeighborAddress();
                    neighbor_address.addMember(NBAdr<Tparticle>(&_group.particles,_index));
                }
                n_neighbor_group++;
            }
            // mass weighted nearest neigbor
            Float mass_cm = _group.particles.cm.mass;
            if (_r2*r_min_mass < r_min_sq*mass_cm) {
                r_min_sq = _r2;
                r_min_index = _index;
                r_min_mass = mass_cm;
            }
            // minimum mass
            if(mass_min>mass_cm) {
                mass_min = mass_cm;
                mass_min_index = _index;
            }
            // if neighbor step need update, also set update flag for i particle
            if(_group.perturber.initial_step_flag) initial_step_flag = true;
        }

        //! check whether members should be resolved for outside
        /*! Off-switch (2026-12-24, plan section 3.6): by the H4 switching
          logic a group in the Hermite layer IS its c.m. — the AR
          perturbation layer already treats group perturbers as c.m. point
          masses (calcAccPert reads only the cm), and the gate boundary
          R_c bounds the c.m. monopole's quadrupole error at a merge
          (~R_c^{2/3} in the gate's scope: BTLogH, bound pair, bound
          side) — the gate merges when the tide grows past R_c, so a
          freshly merged group's outer representation starts at that
          certified boundary. Pairs outside the gate's scope
          (distance-split, hyperbolic or degenerate pair orbit,
          non-BTLogH) carry the geometric (a_in/r)^2 error instead —
          measured in plan section 3.6's isolated record, an accepted
          truncation scale.
          need_resolve_flag therefore stays false: the member-sum c.m.
          force and the member pair kernels are retained but dormant, and
          every cross-group force uses the point-mass pair on the predicted
          c.m. A future regime that needs the member-sum reintroduces its
          condition in this function alone; the flip bookkeeping is kept
          for that case: a representation change invalidates the current
          step size, so the first step after a flip is re-initialized
          (initial_step_flag, the same mechanism as a neighbor-list
          change). No hysteresis: the 2020 slowdown-factor suppression
          oscillated because its threshold did not bound the force jump.
         */
        void checkGroupResolve() {
            if (need_resolve_flag) {
                need_resolve_flag = false;
                initial_step_flag = true;
            }
        }

    };
}
