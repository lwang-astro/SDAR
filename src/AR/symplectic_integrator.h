#pragma once

#include <functional>
#include <fstream>
#include <map>
#include <string>
#include <iomanip>
#include "Common/Float.h"
#include "Common/list.h"
#include "Common/particle_group.h"
#include "AR/symplectic_step.h"
#include "AR/force.h"
#include "AR/slow_down.h"
#include "AR/profile.h"
#include "AR/information.h"
#include "AR/interrupt.h"
#include "AR/g_func.h"

//! Algorithmic regularization (time transformed explicit symplectic integrator) namespace
/*!
  All major AR classes and related acceleration functions (typedef) are defined
*/
namespace AR {

    //! Group information output helper for adjust-group logging
    class GroupInfoOutput {
    private:
        bool write_flag_;
        bool binary_flag_;
        bool append_flag_;
        int precision_;
        std::string filename_base_;
        std::map<int, std::fstream> file_map_;

    public:
        GroupInfoOutput(): write_flag_(true), binary_flag_(false), append_flag_(true), precision_(16), filename_base_(), file_map_() {}

        ~GroupInfoOutput() {
            close();
        }

        //! Configure output file naming and modes
        void setup(const std::string& _filename_base,
                   const bool _append,
                   const bool _binary,
                   const int _precision=16) {
            close();
            filename_base_ = _filename_base;
            append_flag_ = _append;
            binary_flag_ = _binary;
            precision_ = _precision;
        }

        //! Close all opened files
        void close() {
            for (auto& it: file_map_) {
                if (it.second.is_open()) it.second.close();
            }
            file_map_.clear();
        }

        //! Enable/disable writing
        void setWriteEnabled(const bool _flag) {
            write_flag_ = _flag;
        }

        //! Whether writing is enabled
        bool isWriteEnabled() const {
            return write_flag_;
        }

        //! Set binary mode flag (for deserialization path)
        void setBinaryFlag(const bool _flag) {
            binary_flag_ = _flag;
        }

        //! Whether binary output is enabled
        bool isBinary() const {
            return binary_flag_;
        }

        //! ASCII floating-point precision
        int getAsciiPrecision() const {
            return precision_;
        }

        //! Check runtime parameters
        bool checkParams() const {
            ASSERT(!write_flag_ || !filename_base_.empty());
            return true;
        }

        //! Get output stream for a given member number
        std::fstream& getStream(const int _n_member) {
            ASSERT(!filename_base_.empty());
            auto it = file_map_.find(_n_member);
            if (it==file_map_.end()) {
                std::string fname = filename_base_ + ".n" + std::to_string(_n_member);
                std::ios::openmode mode = std::ios::out;
                if (append_flag_) mode = mode | std::ios::app;
                if (binary_flag_) mode = mode | std::ios::binary;
                std::fstream fout;
                fout.open(fname.c_str(), mode);
                ASSERT(fout.is_open());
                auto res = file_map_.emplace(_n_member, std::move(fout));
                ASSERT(res.second);
                it = res.first;
            }
            ASSERT(it->second.is_open());
            return it->second;
        }
    };

    //! print features
    void printFeatures(std::ostream & fout) {
#ifdef AR_TTL
        fout<<"Use AR TTL method\n";
#else
        fout<<"Use AR LogH method\n";
#endif
#ifdef AR_SLOWDOWN_TREE
        fout<<"Use slowdown Tree method\n";
#endif
#ifdef AR_SLOWDOWN_TIMESCALE
        fout<<"Use slowdown timescale criterion\n";         
#endif
#ifdef AR_SLOWDOWN_MASSRATIO
        fout<<"Use slowdown mass ratio criterion\n";
#endif
    }

    //! print debug features
    void printDebugFeatures(std::ostream & fout) {
#ifdef AR_DEBUG
        fout<<"Debug mode: AR\n";
#endif        
    }

    //! print reference to cite
    void printReference(std::ostream & fout, const int offset=4) {
        for (int i=0; i<offset; i++) fout<<" ";
        fout<<"SDAR: Wang L., Nitadori K., Makino J., 2020, MNRAS, 493, 3398"
            <<std::endl;
    }

    //! ecc-auto-step feature switch: BTLogH builds only
    /*! The ecc-auto-step pericenter step subdivision (the "e-auto-adjusted step";
      docs/ecc-auto-step_notes.md; formerly coded "peri-guard") was designed and
      validated for the BTLogH tree (pericenter-singular product g under a
      time-varying tide). It is compiled in ONLY for BTLogH builds, so the other
      g-function methods neither carry the manager fields nor the option; at
      runtime it stays inert unless the group actually runs the BTLogH product g
      (g_func_on).
     */
#if defined(AR_G_FUNC_BTLOGH)
#define AR_ECC_AUTO_STEP
#endif

    //! Time Transformed Symplectic integrator manager
    /*! Tmethod is the class contain the interaction function, see sample of interaction.h:\n
     */
    template <class Tmethod>
    class TimeTransformedSymplecticManager {
    public:
        Float time_error_max; ///> maximum time error (absolute), should be positive and larger than round-off error 
        Float energy_error_relative_max; ///> maximum energy error requirement 
        Float time_step_min;        ///> minimum real time step allown
        Float ds_scale;            ///> scaling factor to determine ds
        Float slowdown_pert_ratio_ref;   ///> slowdown perturbation /inner ratio reference factor
#ifdef AR_SLOWDOWN_MASSRATIO
        Float slowdown_mass_ref;         ///> slowdown mass factor reference
#endif
        Float slowdown_timescale_max;       ///> slowdown maximum timescale to calculate maximum slowdown factor
        long long unsigned int step_count_max; ///> maximum step counts
#ifdef AR_G_FUNC
        int g_func;  ///> user-selected g-function option propagated to each group integrator (0=standard LogH; 1=method of this build; 2=auto, not available for AR_G_FUNC_BTLOGH)
#endif
#ifdef AR_ECC_AUTO_STEP
        //! ecc-auto-step (docs/ecc-auto-step_notes.md): BTLogH-only pericenter step
        //! subdivision. A step whose span meets a leaf pericenter corridor is
        //! integrated as ecc_auto_step identical substeps of ds/ecc_auto_step.
        int ecc_auto_step;      ///> subdivision factor for gated steps (<=1: off; default off)
        Float ecc_auto_step_e;  ///> leaf eccentricity threshold (arm above this ecc)
        Float ecc_auto_step_de; ///> half-width in eccentric anomaly of the pericenter corridor (radians)
#endif
        
        Tmethod interaction; ///> class contain interaction function
        SymplecticStep step;  ///> class to manager kick drift step

        //! constructor
        TimeTransformedSymplecticManager(): time_error_max(Float(-1.0)), energy_error_relative_max(Float(-1.0)), time_step_min(Float(-1.0)), ds_scale(1.0), slowdown_pert_ratio_ref(Float(-1.0)), 
#ifdef AR_SLOWDOWN_MASSRATIO
                                            slowdown_mass_ref(Float(-1.0)), 
#endif
                                            slowdown_timescale_max(0.0),
                                            step_count_max(0),
#ifdef AR_G_FUNC
                                            g_func(0),
#endif
#ifdef AR_ECC_AUTO_STEP
                                            ecc_auto_step(1), ecc_auto_step_e(Float(0.99)), ecc_auto_step_de(Float(0.3)),
#endif
                                            interaction(), step() {}

        //! check whether parameters values are correct
        /*! \return true: all correct
         */
        bool checkParams() {
            //ASSERT(time_error_max>ROUND_OFF_ERROR_LIMIT);
            ASSERT(time_error_max>0.0);
            ASSERT(energy_error_relative_max>ROUND_OFF_ERROR_LIMIT);
            //ASSERT(time_step_min>ROUND_OFF_ERROR_LIMIT);
            ASSERT(time_step_min>0.0);
            ASSERT(ds_scale>0.0);
            ASSERT(slowdown_pert_ratio_ref>0.0);
#ifdef AR_SLOWDOWN_MASSRATIO
            ASSERT(slowdown_mass_ref>0.0);
#endif
            ASSERT(slowdown_timescale_max>0);
            ASSERT(step_count_max>0);
#ifdef AR_ECC_AUTO_STEP
            ASSERT(ecc_auto_step>=1);
            ASSERT(ecc_auto_step_e>=0.0&&ecc_auto_step_e<1.0);
            ASSERT(ecc_auto_step_de>0.0&&ecc_auto_step_de<3.14159265);
#endif
            ASSERT(step.getOrder()>0);
            ASSERT(interaction.checkParams());
            return true;
        }

        //! write class data with BINARY format
        /*! @param[in] _fout: file IO for write
         */
        void writeBinary(FILE *_fout) {
            size_t size = sizeof(*this) - sizeof(interaction) - sizeof(step);
            fwrite(this, size, 1,_fout);
            interaction.writeBinary(_fout);
            step.writeBinary(_fout);
        }

        void printColumnBinary(std::ostream& _fout) const {
            size_t size = sizeof(*this) - sizeof(interaction) - sizeof(step);
            _fout.write(reinterpret_cast<const char*>(this), size);
            interaction.printColumnBinary(_fout);
            step.printColumnBinary(_fout);
        }

        //! read class data with BINARY format and initial the array
        /*! @param[in] _fin: file IO for read
         */
        void readBinary(FILE *_fin) {
            size_t size = sizeof(*this) - sizeof(interaction) - sizeof(step);
            size_t rcount = fread(this, size, 1, _fin);
            if (rcount<1) {
                std::cerr<<"Error: TimeTransformedSymplecticManager parameter reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
            interaction.readBinary(_fin);
            step.readBinary(_fin);
        }

        void readBinary(std::istream& _fin) {
            size_t size = sizeof(*this) - sizeof(interaction) - sizeof(step);
            _fin.read(reinterpret_cast<char*>(this), size);
            if (!_fin) {
                std::cerr<<"Error: TimeTransformedSymplecticManager parameter reading fails! requiring data number is 1.\n";
                abort();
            }
            interaction.readBinary(_fin);
            step.readBinary(_fin);
        }

        //! print parameters
        void print(std::ostream & _fout) const{
            _fout<<"time_error_max            : "<<time_error_max<<std::endl
                 <<"energy_error_relative_max : "<<energy_error_relative_max<<std::endl 
                 <<"time_step_min             : "<<time_step_min<<std::endl
                 <<"slowdown_pert_ratio_ref   : "<<slowdown_pert_ratio_ref<<std::endl
#ifdef AR_SLOWDOWN_MASSRATIO
                 <<"slowdown_mass_ref         : "<<slowdown_mass_ref<<std::endl
#endif
                 <<"slowdown_timescale_max    : "<<slowdown_timescale_max<<std::endl
                 <<"step_count_max            : "<<step_count_max<<std::endl
                 <<"ds_scale                  : "<<ds_scale<<std::endl
#ifdef AR_G_FUNC
                 <<"g_func                    : "<<g_func<<std::endl
#endif
#ifdef AR_ECC_AUTO_STEP
                 <<"ecc_auto_step             : "<<ecc_auto_step<<std::endl
                 <<"ecc_auto_step_e           : "<<ecc_auto_step_e<<std::endl
                 <<"ecc_auto_step_de          : "<<ecc_auto_step_de<<std::endl
#endif
            ;
            interaction.print(_fout);
            step.print(_fout);
        }
    };

    //! Time Transformed Symplectic integrator class for a group of particles
    /*! The basic steps to use the integrator \n
      1. Add particles (particles.addParticle/particles.linkParticleList)  \n
      2. Initial system (initial) \n
      3. Integration (integrateOneStep/integrateToTime) \n
      Requirement for Tparticle class, public memebers: pos[3], vel[3], mass\n
      Template dependence: Tparticle: particle type; Tpcm: particle cm type  Tpert: perturber class type, Tmethod: interaction class;
    */
    template <class Tparticle, class Tpcm, class Tpert, class Tmethod, class Tinfo>
    class TimeTransformedSymplecticIntegrator {
    private:
        // intergrated variables
        Float time_;   ///< integrated time (not the physical time, it is always 0 initially)
        Float etot_ref_; ///< integrated system energy

        // calculated varaiables
        Float ekin_;   ///< kinetic energy
        Float epot_;   ///< potential

        // cumulative slowdown (inner + outer) energy change
        Float de_change_interrupt_;      // energy change due to interruption
        Float dH_change_interrupt_;      // hamiltonian change due to interruption

#ifdef AR_SLOWDOWN_TREE
        Float ekin_sd_;  ///< slowdown (inner) kinetic energy
        Float epot_sd_;  ///< slowdown (inner) potential energy
        Float etot_sd_ref_;  ///< slowdown (inner) total energy

        Float de_sd_change_cum_;  // slowdown energy change
        Float dH_sd_change_cum_;  // slowdown Hamiltonian change 
        Float de_sd_change_interrupt_;   // slowdown energy change due to interruption
        Float dH_sd_change_interrupt_;   // slowdown energy change due to interruption
#ifdef AR_DEBUG
        // (2026-10-21) open-system work audit: cumulative perturbation work
        // credited to the references since construction -- full-weight
        // (physical channel) vs tree-kappa-weighted (SD channel). Diagnostic
        // only, never serialized; validates that the SD reference absorbs
        // work at the kappa-weighted rate (the slowdown system's energy S
        // responds to external perturbation as dS/dt = sum m_i vel_sd_i .
        // a_pert_i -- vel_sd is the exact velocity gradient of the tree-
        // decomposed ekin_sd, incl. the full-weight CM part). ROLLBACK
        // semantics: NOT restored by restoreIntData — after a reduce/retry
        // the discarded step's credits persist here while etot_sd_ref_ is
        // rolled back, so these totals overcount; valid for quiescent-phase
        // audits (no rollbacks) only.
        Float de_kick_full_cum_;  // cumulative full-weight perturbation work credited to etot_ref_
        Float de_kick_sd_cum_;    // cumulative kappa-weighted perturbation work credited to etot_sd_ref_
#endif

#endif

#ifdef AR_TTL
        // transformation factors
        Float gt_drift_inv_;  ///< integrated inverse time transformation factor for drift: dt(drift) = ds/gt_drift_inv_
#endif

        Float gt_kick_inv_;  ///< inverse time transformation factor for kick (sum of pair potentials with slowdown for LogH; product form when a g-func method is active)

        long ds_valve_call_count_;  ///< call counter for the ds cost valve (v2.1): throttles the periodic stale-ds re-estimation check to one per N_valve calls of syncTreeSlowDownAndDs

        // (2026-10-19→21) a rate-type H-drift EMA compensation lived here and
        // was removed after its two inputs were root-fixed (kappa-weighted
        // work credit; gauge-invariant control criterion). Case record:
        // docs/etot-sd-ref-tracking-corruption-plan.md + lessons 2026-10-19.

        // force array
        COMM::List<Force> force_; ///< acceleration array 

    public:
#ifdef AR_G_FUNC
        int  g_func;     ///> user-selected g-function option (unified template, never modified after setup): 0=standard LogH; 1=method of this build (see AR_G_FUNC_* macro); 2=auto switch between 1 and 0 (not available for AR_G_FUNC_BTLOGH)
        bool g_func_on;  ///> current active state of the g-function method: true=method of this build active, false=standard LogH (auto mode may flip this during integration; cached: used in the pair force hot path and printed in the g_func column)
#endif
        TimeTransformedSymplecticManager<Tmethod>* manager; ///< integration manager
        COMM::ParticleGroup<Tparticle,Tpcm> particles; ///< particle group manager
        Tpert    perturber; ///< perturber class 
        Tinfo    info;   ///< information of the system
        Profile  profile;  ///< profile to measure the performance
        
        //! Constructor
        TimeTransformedSymplecticIntegrator(): time_(0), etot_ref_(0), ekin_(0), epot_(0), de_change_interrupt_(0), dH_change_interrupt_(0),
#ifdef AR_SLOWDOWN_TREE
                                               ekin_sd_(0), epot_sd_(0), etot_sd_ref_(0), 
                                               de_sd_change_cum_(0), dH_sd_change_cum_(0), de_sd_change_interrupt_(0), dH_sd_change_interrupt_(0),
#ifdef AR_DEBUG
                                               de_kick_full_cum_(0), de_kick_sd_cum_(0),
#endif
#endif
#ifdef AR_TTL
                                               gt_drift_inv_(0),
#endif
                                               gt_kick_inv_(0.0), 
                                               ds_valve_call_count_(0),
                                               force_(), 
#ifdef AR_G_FUNC
                                               g_func(0),
                                               g_func_on(false),
#endif
                                               manager(NULL), particles(), 
                                               perturber(), info(), profile() {}

        //! check whether parameters values are correct
        /*! \return true: all correct
         */
        bool checkParams() {
            ASSERT(manager!=NULL);
            ASSERT(manager->checkParams());
            ASSERT(perturber.checkParams());
            ASSERT(info.checkParams());
            return true;
        }

        //! reserve memory for force
        /*! The size of force depends on the particle data size.Thus particles should be added first before call this function
        */
        void reserveIntegratorMem() {
            // force array always allocated local memory
            int nmax = particles.getSizeMax();
            ASSERT(nmax>0);
            force_.setMode(COMM::ListMode::local);
            force_.reserveMem(nmax);
        }

        //! Clear function
        /*! Free dynamical memory space allocated
         */
        void clear() {
            time_ = 0.0;
            etot_ref_ =0.0;
            ekin_ = 0.0;
            epot_ = 0.0;
            de_change_interrupt_ = 0.0;
            dH_change_interrupt_ = 0.0;
#ifdef AR_SLOWDOWN_TREE
            ekin_sd_ = 0.0;
            epot_sd_ = 0.0;
            etot_sd_ref_ = 0.0;
            de_sd_change_cum_ = 0.0;
            dH_sd_change_cum_ = 0.0;
            de_sd_change_interrupt_ = 0.0;
            dH_sd_change_interrupt_ = 0.0;
#ifdef AR_DEBUG
            de_kick_full_cum_ = 0.0;
            de_kick_sd_cum_ = 0.0;
#endif
#endif
#ifdef AR_TTL
            gt_drift_inv_ = 0.0;
#endif
            gt_kick_inv_ = 0.0;
            force_.clear();
#ifdef AR_G_FUNC
            g_func = 0;
            g_func_on = false;
#endif
            particles.clear();
            perturber.clear();
            info.clear();
            profile.clear();
        }

        //! destructor
        ~TimeTransformedSymplecticIntegrator() {
            clear();
        }

        //! operator = 
        /*! Copy function will remove the local data and also copy the particle data or the link
         */
        TimeTransformedSymplecticIntegrator& operator = (const TimeTransformedSymplecticIntegrator& _sym) {
            clear();
            time_   = _sym.time_;
            etot_ref_   = _sym.etot_ref_;

            ekin_   = _sym.ekin_;
            epot_   = _sym.epot_;
            de_change_interrupt_= _sym.de_change_interrupt_;
            dH_change_interrupt_= _sym.dH_change_interrupt_;
#ifdef AR_SLOWDOWN_TREE
            ekin_sd_= _sym.ekin_sd_;
            epot_sd_= _sym.epot_sd_;
            etot_sd_ref_= _sym.etot_sd_ref_;
            de_sd_change_cum_= _sym.de_sd_change_cum_;
            dH_sd_change_cum_= _sym.dH_sd_change_cum_;
            de_sd_change_interrupt_= _sym.de_sd_change_interrupt_;
            dH_sd_change_interrupt_= _sym.dH_sd_change_interrupt_;
#ifdef AR_DEBUG
            de_kick_full_cum_ = _sym.de_kick_full_cum_;
            de_kick_sd_cum_ = _sym.de_kick_sd_cum_;
#endif
#endif
#ifdef AR_TTL
            gt_drift_inv_ = _sym.gt_drift_inv_;
#endif
#ifdef AR_G_FUNC
            g_func = _sym.g_func;
            g_func_on = _sym.g_func_on;
#endif
            gt_kick_inv_ = _sym.gt_kick_inv_;
            ds_valve_call_count_ = _sym.ds_valve_call_count_;
            force_  = _sym.force_;
            manager = _sym.manager;
            particles = _sym.particles;
            info = _sym.info;
            profile = _sym.profile;

            return *this;
        }

    private:

#ifdef AR_SLOWDOWN_TREE
        //! iteration function to calculate perturbation and timescale information from binary tree j to binary i
        /*!
          @param[out] _pert_out: perturbation from particle j
          @param[out] _t_min_sq: timescale limit from particle j
          @param[in] _bini: binary i
          @param[in] _binj: binary tree j
         */
        void calcSlowDownPertInnerBinaryIter(Float& _pert_out, Float& _t_min_sq, AR::BinaryTree<Tparticle>& _bini, AR::BinaryTree<Tparticle>& _binj) {
            ASSERT(&_bini != &_binj);
//            ASSERT(_bini.getMemberIndex(0)!=_binj.getMemberIndex(0));

            for (int k=0; k<2; k++) {
                if (_binj.isMemberTree(k)) {
                    auto* bink =  _binj.getMemberAsTree(k);
                    int check_flag = _bini.isSameBranch(*bink);
                    if (check_flag==0) {// no relation
                        if (bink->semi>0.0) manager->interaction.calcSlowDownPertOne(_pert_out, _t_min_sq, _bini, *bink);
                        else calcSlowDownPertInnerBinaryIter(_pert_out, _t_min_sq, _bini, *bink);
                    }
                    else if (check_flag==-2) { // _binj is the upper root tree
                        calcSlowDownPertInnerBinaryIter(_pert_out, _t_min_sq, _bini, *bink);
                    }
                    // other cases (same or sub branch), stop iteration.
                }
                else {
                    auto* pk =  _binj.getMember(k);
                    if (pk->mass>0.0) manager->interaction.calcSlowDownPertOne(_pert_out, _t_min_sq, _bini, *pk);
                }
            }

            // calculate external peturbation on inner binary
            manager->interaction.calcSlowDownPertExt(_pert_out, _bini);
        }

        //! calculate slowdown factor for inner binary based on other particles and slowdown of system c.m.
        /*!
          @param[in] _bin: binary tree for calculating slowdown
        */
        void calcSlowDownInnerBinary(BinaryTree<Tparticle>& _bin) {
            _bin.slowdown.pert_in = COMM::Binary::calcPertFromBinary(_bin);

            Float pert_out = 0.0;
            Float t_min_sq = NUMERIC_FLOAT_MAX;
            auto& bin_root = info.getBinaryTreeRoot();

            calcSlowDownPertInnerBinaryIter(pert_out, t_min_sq, _bin, bin_root);

            _bin.slowdown.pert_out = pert_out + bin_root.slowdown.pert_out;

#ifdef AR_SLOWDOWN_TIMESCALE
            // velocity dependent method
            //Float trv_ave = sdtdat.mtot/sqrt(sdtdat.mvor[0]*sdtdat.mvor[0] + sdtdat.mvor[1]*sdtdat.mvor[1] + sdtdat.mvor[2]*sdtdat.mvor[2]);
            // get min of velocity and force dependent values
            //Float t_min = std::min(trv_ave, sqrt(sdtdat.trf2_min));
            _bin.slowdown.timescale = std::min(_bin.slowdown.getTimescaleMax(), sqrt(t_min_sq));

            // stablility criterion
            // The slowdown factor should not make the system unstable, thus the Qst/Q set the limitation of the increasing of inner semi-major axis.
            if (_bin.stab>0 && _bin.stab != NUMERIC_FLOAT_MAX) {
                Float semi_amplify_max =  std::max(Float(1.0),1.0/_bin.stab);
                Float period_amplify_max = pow(semi_amplify_max,3.0/2.0);
                Float timescale_stab = period_amplify_max*_bin.period;
                _bin.slowdown.timescale = std::min(_bin.slowdown.timescale, timescale_stab);
            }

#else
            _bin.slowdown.timescale = _bin.slowdown.getTimescaleMax();
#endif

            // only set slowdown if semi > 0 and stable
            bool set_sd_flag = true;
            if (_bin.semi>0) {
                for (int k=0; k<2; k++) {
                    if (_bin.isMemberTree(k)) {
                        auto* bink = _bin.getMemberAsTree(k);
                        if (bink->stab>1.0) set_sd_flag = false;
                    }
                }
            }
            else set_sd_flag = false;
            
            if (set_sd_flag) {
                _bin.slowdown.period = _bin.period;
                _bin.slowdown.calcSlowDownFactor();
            }
            else {
                // (plan item 5 fix, 2026-10-22) an elliptic level that gets no
                // slowdown (unstable child subtree) still must carry a valid
                // period: with kappa=1 the effective period IS the Kepler
                // period. Leaving the constructor default NUMERIC_FLOAT_MAX
                // here made getEffectivePeriod() return DBL_MAX on routine
                // dance states, which the Step-5 / Scheme-G prescans and the
                // BLogH ds estimator consume. Hyperbolic nodes (semi<=0)
                // deliberately keep the default: no legitimate caller queries
                // them (all call sites guard semi>0), and the default marks
                // "not slowdown-initialized" for the getEffectivePeriod()
                // ASSERT tripwire.
                if (_bin.semi > 0.0) _bin.slowdown.period = _bin.period;
                _bin.slowdown.setSlowDownFactor(1.0);
            }
        }

        //! Calculate twice (slowdown) kinetic energy iteration function with binary tree
        /*! cumulative ekin_ and ekin_sd_. Notice these two values should be initialized to zero and reduce by two after iteration.
          @param[in] _inv_nest_sd_up: upper inverse nested slowdown factor
          @param[in] _bin: current binary tree for kick etot and calc dgt_drift
        */
        void calcTwoEKinIter(const Float& _inv_nest_sd_up, AR::BinaryTree<Tparticle>& _bin){
            Float inv_nest_sd = _inv_nest_sd_up/_bin.slowdown.getSlowDownFactor();
#ifndef USE_CM_FRAME
            auto& vel_cm = _bin.vel;
#endif
            for (int k=0; k<2; k++) {
                Float* vk;
                Float  mk;
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    vk = &(bink->vel[0]);
                    mk = bink->mass;
                    calcTwoEKinIter(inv_nest_sd, *bink);
                }
                else {
                    auto* pk = _bin.getMember(k);
                    vk = &(pk->vel[0]);
                    mk = pk->mass;
                }
#ifdef USE_CM_FRAME
                auto& vrel = vk;
#else
                Float vrel[3] = {vk[0] - vel_cm[0],
                                 vk[1] - vel_cm[1],
                                 vk[2] - vel_cm[2]};
#endif
                ekin_ += mk * (vrel[0]*vrel[0]+vrel[1]*vrel[1]+vrel[2]*vrel[2]);
                ekin_sd_ += mk * inv_nest_sd * (vrel[0]*vrel[0] + vrel[1]*vrel[1] + vrel[2]*vrel[2]);
            }
        }

        //! Calculate (slowdown) kinetic energy
        void calcEKin() {
            ekin_ = ekin_sd_ = 0.0;
            auto& bin_root=info.getBinaryTreeRoot();
            Float sd_factor=1.0;
            
#ifdef USE_CM_FRAME
            ASSERT(!bin_root.isOriginFrame());
#endif
            calcTwoEKinIter(sd_factor, bin_root);
            auto& vcm = bin_root.vel;
            // notice the cm velocity may not be zero after interruption, thus need to be added 
            ekin_sd_ += bin_root.mass*(vcm[0]*vcm[0] + vcm[1]*vcm[1] + vcm[2]*vcm[2]);

            ekin_ *= 0.5;
            ekin_sd_ *= 0.5;
        }

        //! iteraction function to kick velocity with binary tree
        /*! First time step will be calculated, the velocities are kicked
          @param[in,out] _bin: binary tree to process
          @param[in] _dt: time step
        */
        void kickVelIter(AR::BinaryTree<Tparticle>& _bin, const Float& _dt) {
            Float dvb[3] = {0.0,0.0,0.0};
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    kickVelIter(*bink, _dt);
                    dvb[0] += bink->mass*bink->vel[0];
                    dvb[1] += bink->mass*bink->vel[1];
                    dvb[2] += bink->mass*bink->vel[2];
                }
                else {
                    auto* pk = _bin.getMember(k);
                    
                    // kick velocity
                    int pki = _bin.getMemberIndex(k);
                    Float* acc = force_[pki].acc_in;
                    Float* pert = force_[pki].acc_pert;
                    auto& vel = pk->vel;
                    vel[0] += _dt * (acc[0] + pert[0]);
                    vel[1] += _dt * (acc[1] + pert[1]);
                    vel[2] += _dt * (acc[2] + pert[2]);

                    // calculate new c.m. velocity
                    dvb[0] += pk->mass*vel[0];
                    dvb[1] += pk->mass*vel[1];
                    dvb[2] += pk->mass*vel[2];
                }
            }
            Float mcm_inv = 1.0/_bin.mass;
#ifdef AR_DEBUG
            ASSERT(_bin.mass == _bin.getMember(0)->mass + _bin.getMember(1)->mass);
#endif
            dvb[0] *= mcm_inv;
            dvb[1] *= mcm_inv;
            dvb[2] *= mcm_inv;
#ifdef USE_CM_FRAME
            // correct c.m. and member velocity
            _bin.vel[0] += dvb[0];
            _bin.vel[1] += dvb[1];
            _bin.vel[2] += dvb[2];
            for (int k=0; k<2; k++) {
                auto* pk = _bin.getMember(k);
                pk->vel[0] -= dvb[0];
                pk->vel[1] -= dvb[1];
                pk->vel[2] -= dvb[2];
            }
#else
            // calculate new binary c.m. velocity
            _bin.vel[0] = dvb[0];
            _bin.vel[1] = dvb[1];
            _bin.vel[2] = dvb[2];
#endif
        }

        //! kick velocity
        /*! First time step will be calculated, the velocities are kicked
          @param[in] _dt: time size
        */
        void kickVel(const Float& _dt) {
            // update binary c.m. velocity interation
            auto& bin_root=info.getBinaryTreeRoot();
#ifdef USE_CM_FRAME
            ASSERT(!bin_root.isOriginFrame());
#endif
            kickVelIter(bin_root, _dt);
        }

        //! drift position with slowdown tree
        /*!
          @param[in] _dt: drift time
          @param[in] _vel_sd_up: upper cm sd vel
          @param[in] _inv_nest_sd_up: upper inverse nested slowdown factor
          @param[in] _bin: current binary to drift pos
        */
        void driftPosTreeIter(const Float& _dt, 
#ifndef USE_CM_FRAME
                              const Float* _vel_sd_up, 
#endif
                              const Float& _inv_nest_sd_up, 
                              AR::BinaryTree<Tparticle>& _bin) { 
            // current nested sd factor
            Float inv_nest_sd = _inv_nest_sd_up/_bin.slowdown.getSlowDownFactor();
#ifdef USE_CM_FRAME
            // when members are in the c.m. frame, no need to include c.m. velocity
            auto driftPos=[&](Float* pos, Float* vel) {
                pos[0] += _dt * vel[0] * inv_nest_sd;
                pos[1] += _dt * vel[1] * inv_nest_sd;
                pos[2] += _dt * vel[2] * inv_nest_sd;
            };
#else
            auto& vel_cm = _bin.vel;
            auto driftPos=[&](Float* pos, Float* vel, Float* vel_sd) {
                //scale velocity referring to binary c.m.
                vel_sd[0] = (vel[0] - vel_cm[0]) * inv_nest_sd + _vel_sd_up[0];
                vel_sd[1] = (vel[1] - vel_cm[1]) * inv_nest_sd + _vel_sd_up[1]; 
                vel_sd[2] = (vel[2] - vel_cm[2]) * inv_nest_sd + _vel_sd_up[2];

                pos[0] += _dt * vel_sd[0];
                pos[1] += _dt * vel_sd[1];
                pos[2] += _dt * vel_sd[2];
            };
#endif

#if (defined USE_CM_FRAME) && (defined AR_DEBUG)
            Float dpb[3] = {0.0, 0.0, 0.0}; // c.m. position difference
            Float mcm_inv = 1.0/_bin.mass;
            ASSERT(_bin.mass == _bin.getMember(0)->mass + _bin.getMember(1)->mass);
#endif
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* pj = _bin.getMemberAsTree(k);
#ifdef USE_CM_FRAME
                    driftPos(&(pj->pos[0]), &(pj->vel[0]));
                    driftPosTreeIter(_dt, inv_nest_sd, *pj);

#ifdef AR_DEBUG
                    dpb[0] += pj->mass*pj->pos[0];
                    dpb[1] += pj->mass*pj->pos[1];
                    dpb[2] += pj->mass*pj->pos[2];
#endif
#else
                    Float vel_sd[3];
                    driftPos(&(pj->pos[0]), &(pj->vel[0]), vel_sd);
                    driftPosTreeIter(_dt, vel_sd, inv_nest_sd, *pj);
#endif
                }
                else {
                    auto* pj = _bin.getMember(k);
#ifdef USE_CM_FRAME
                    driftPos(&(pj->pos[0]), &(pj->vel[0]));

#ifdef AR_DEBUG
                    dpb[0] += pj->mass*pj->pos[0];
                    dpb[1] += pj->mass*pj->pos[1];
                    dpb[2] += pj->mass*pj->pos[2];
#endif
#else
                    Float vel_sd[3];
                    driftPos(&(pj->pos[0]), &(pj->vel[0]), vel_sd);
#endif
                }

            }

#if (defined USE_CM_FRAME) && (defined AR_DEBUG)
            dpb[0] *= mcm_inv;
            dpb[1] *= mcm_inv;
            dpb[2] *= mcm_inv;

            //Float dpbm = sqrt(dpb[0]*dpb[0] + dpb[1]*dpb[1] + dpb[2]*dpb[2]);
            //ASSERT(dpbm<ROUND_OFF_ERROR_LIMIT*100);
            /*// correct c.m. position
            _bin.pos[0] += dpb[0];
            _bin.pos[1] += dpb[1];
            _bin.pos[2] += dpb[2];
            for (int k=0; k<2; k++) {
                auto* pk = _bin.getMember(k);
                pk->pos[0] -= dpb[0];
                pk->pos[1] -= dpb[1];
                pk->pos[2] -= dpb[2];
            }
            */
#endif
        }

        //! drift time and position with slowdown tree
        /*! First (real) time is drifted, then positions are drifted
          @param[in] _dt: time step
        */
        void driftTimeAndPos(const Float& _dt) {
            // drift time 
            time_ += _dt;

            // the particle cm velocity is zero (assume in rest-frame)
            auto& bin_root=info.getBinaryTreeRoot();
            Float sd_factor=1.0;
#ifdef USE_CM_FRAME
            ASSERT(!bin_root.isOriginFrame());
            driftPosTreeIter(_dt, sd_factor, bin_root);
#else
            ASSERT(!particles.isOriginFrame());
            Float vel_cm[3] = {0.0,0.0,0.0};
            driftPosTreeIter(_dt, vel_cm, sd_factor, bin_root);
#endif
        }

        //! calc force, potential and inverse time transformation factor for one pair of particles
        /*!
          @param[in] _inv_nest_sd: inverse nested slowdown factor
          @param[in] _i: particle i index
          @param[in] _j: particle j index
          @param[in] _pos_offset: position offset need to be added to calculate dr
          @param[in] _calc_gt: if true, calculate gtgrad for AR_TTL mode and gt_kick_inv;
         */
        void calcAccPotAndGTKickInvTwo(const Float& _inv_nest_sd,
                                       const Float& _inv_sd,
                                       const int _i, const int _j, 
                                       const Float* _pos_offset, 
                                       const bool _calc_gt = true) {
            ASSERT(_i>=0&&_i<particles.getSize());
            ASSERT(_j>=0&&_j<particles.getSize());
            
            // calculate pair interaction
            Force fij[2];
            Float epotij;
            Float gt_kick_inv = manager->interaction.calcInnerAccPotAndGTKickInvTwo(
                fij[0], fij[1], epotij, particles[_i], particles[_j], _pos_offset);
            Float gt_kick_inv_sd = gt_kick_inv * _inv_nest_sd;

            // scale binary pair force with slowdown 
            force_[_i].acc_in[0] += fij[0].acc_in[0]*_inv_nest_sd;
            force_[_i].acc_in[1] += fij[0].acc_in[1]*_inv_nest_sd;
            force_[_i].acc_in[2] += fij[0].acc_in[2]*_inv_nest_sd;
            force_[_j].acc_in[0] += fij[1].acc_in[0]*_inv_nest_sd;
            force_[_j].acc_in[1] += fij[1].acc_in[1]*_inv_nest_sd;
            force_[_j].acc_in[2] += fij[1].acc_in[2]*_inv_nest_sd;

            epot_    += epotij;
            epot_sd_ += epotij*_inv_nest_sd;

            if (_calc_gt) { 
#ifdef AR_TTL
#ifdef AR_G_FUNC
                if (g_func_on) {
                    // gtgrad tracks gradient of ln(gkt). Slowdown factors kappa
                    // are constant w.r.t. particle positions, so they factor out
                    // and do NOT enter the gradient.
                    Float gt_kick = 1.0/gt_kick_inv;
                    force_[_i].gtgrad[0] += fij[0].gtgrad[0]*gt_kick;
                    force_[_i].gtgrad[1] += fij[0].gtgrad[1]*gt_kick;
                    force_[_i].gtgrad[2] += fij[0].gtgrad[2]*gt_kick;
                    force_[_j].gtgrad[0] += fij[1].gtgrad[0]*gt_kick;
                    force_[_j].gtgrad[1] += fij[1].gtgrad[1]*gt_kick;
                    force_[_j].gtgrad[2] += fij[1].gtgrad[2]*gt_kick;

                    // multiply gt_kick_inv by current-layer slowdown
                    gt_kick_inv_ *= gt_kick_inv * _inv_sd;
                }
                else {
#endif
                    // scale gtgrad with slowdown
                    force_[_i].gtgrad[0] += fij[0].gtgrad[0]*_inv_nest_sd;
                    force_[_i].gtgrad[1] += fij[0].gtgrad[1]*_inv_nest_sd;
                    force_[_i].gtgrad[2] += fij[0].gtgrad[2]*_inv_nest_sd;
                    force_[_j].gtgrad[0] += fij[1].gtgrad[0]*_inv_nest_sd;
                    force_[_j].gtgrad[1] += fij[1].gtgrad[1]*_inv_nest_sd;
                    force_[_j].gtgrad[2] += fij[1].gtgrad[2]*_inv_nest_sd;

                    gt_kick_inv_ += gt_kick_inv_sd;
#ifdef AR_G_FUNC
                }
#endif

#else // NO AR_TTL
                gt_kick_inv_ += gt_kick_inv_sd;
#endif
            }
        }

        //! calc force, potential and inverse time transformation factor for one particle by walking binary tree
        /*!
          @param[in] _inv_nest_sd: inverse nested slowdown factor
          @param[in] _i: particle index
          @param[in] _bin: binary tree for walking
          @param[in] _pos_offset: position offset need to be added to calculate dr
          @param[in] _calc_gt: if true, calculate gtgrad and gt_kick_inv for AR_TTL mode, not used for LogH mode
         */
        void calcAccPotAndGTKickInvOneTreeIter(const Float& _inv_nest_sd,
                                               const Float& _inv_sd,
                                               const int _i, 
                                               AR::BinaryTree<Tparticle>& _bin, 
                                               const Float* _pos_offset,
                                               const bool _calc_gt) {
#ifdef USE_CM_FRAME
            Float pos_offset[3] = {
                _pos_offset[0] + _bin.pos[0],
                _pos_offset[1] + _bin.pos[1],
                _pos_offset[2] + _bin.pos[2]};
#else
            const Float* pos_offset = _pos_offset;
#endif
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) // particle - tree
                    calcAccPotAndGTKickInvOneTreeIter(_inv_nest_sd, _inv_sd, _i, *(_bin.getMemberAsTree(k)), pos_offset, _calc_gt);
                else  // particle - particle
                    calcAccPotAndGTKickInvTwo(_inv_nest_sd, _inv_sd, _i, _bin.getMemberIndex(k), pos_offset, _calc_gt);
            }
        }

        //! calc crossing force, potential and inverse time transformation factor between binary tree i and binary tree j
        /*!
          @param[in] _inv_nest_sd: inverse nested slowdown factor
          @param[in] _bini: binary tree i for walking
          @param[in] _binj: binary tree j for walking
          @param[in] _pos_offset: position offset need to be added to calculate dr
          @param[in] _calc_gt: if true, calculate gtgrad and gt_kick_inv for AR_TTL mode, not used for LogH mode
         */
        void calcAccPotAndGTKickInvCrossTreeIter(const Float& _inv_nest_sd,
                                                  const Float& _inv_sd,
                                                  AR::BinaryTree<Tparticle>& _bini, 
                                                  AR::BinaryTree<Tparticle>& _binj, 
                                                  const Float* _pos_offset,
                                                  const bool _calc_gt) {
            ASSERT(&_bini!=&_binj);
#ifdef USE_CM_FRAME
            Float pos_offset[3] = {
                _pos_offset[0] - _bini.pos[0],
                _pos_offset[1] - _bini.pos[1],
                _pos_offset[2] - _bini.pos[2]};
#else
            const Float* pos_offset = _pos_offset;
#endif
            for (int k=0; k<2; k++) { 
                if (_bini.isMemberTree(k)) { // tree - tree
                    calcAccPotAndGTKickInvCrossTreeIter(_inv_nest_sd, _inv_sd, *(_bini.getMemberAsTree(k)), _binj, pos_offset, _calc_gt);
                }
                else  // particle - tree
                    calcAccPotAndGTKickInvOneTreeIter(_inv_nest_sd, _inv_sd, _bini.getMemberIndex(k), _binj, pos_offset, _calc_gt);
            }
        }

        //! calculate force, potential, gtgrad (for AR_TTL mode) and inverse time transformation factor for kick (gt_kick_inv_)
        /*!
          @param[in] _inv_nest_sd_up: upper inverse nested slowdown factor
          @param[in] _bin: current binary to drift pos
         */
        void calcAccPotAndGTKickInvTreeIter(const Float& _inv_nest_sd_up, AR::BinaryTree<Tparticle>& _bin) {
            // current-layer sd factor (for gt_kick_inv_ accumulation)
            Float inv_sd = 1.0 / _bin.slowdown.getSlowDownFactor();            
            // current nested sd factor (for gtgrad and force)
            Float inv_nest_sd = _inv_nest_sd_up*inv_sd;
#ifdef USE_CM_FRAME
            Float pos_offset[3] = {0.0, 0.0, 0.0};
#else
            Float* pos_offset = NULL;
#endif

            bool calc_gt_cross = true;
#ifdef AR_G_FUNC
            // When a g-func method is active, only the innermost binary pairs
            // enter gt_kick_inv; all cross pairs are skipped.
            if (g_func_on) calc_gt_cross = false;
#endif

            // check left 
            if (_bin.isMemberTree(0)) { // left is tree
                auto* bin_left = _bin.getMemberAsTree(0);
                // inner interaction of left tree
                calcAccPotAndGTKickInvTreeIter(inv_nest_sd, *bin_left);

                if (_bin.isMemberTree(1)) { // right is tree
                    auto* bin_right = _bin.getMemberAsTree(1);

                    // inner interaction of right tree
                    calcAccPotAndGTKickInvTreeIter(inv_nest_sd, *bin_right);

                    // cross interaction
                    calcAccPotAndGTKickInvCrossTreeIter(inv_nest_sd, inv_sd, *bin_left, *bin_right, pos_offset, calc_gt_cross);
                }
                else { // right is particle
                    // cross interaction from particle j to tree left
                    calcAccPotAndGTKickInvOneTreeIter(inv_nest_sd, inv_sd, _bin.getMemberIndex(1), *bin_left, pos_offset, calc_gt_cross);
                }
            }
            else { // left is particle
                if (_bin.isMemberTree(1)) { // right is tree
                    auto* bin_right = _bin.getMemberAsTree(1);
                    // inner interaction of right tree
                    calcAccPotAndGTKickInvTreeIter(inv_nest_sd, *bin_right);

                    // cross interaction from particle i to tree right
                    calcAccPotAndGTKickInvOneTreeIter(inv_nest_sd, inv_sd, _bin.getMemberIndex(0), *bin_right, pos_offset, calc_gt_cross);
                }
                else { // right is particle
                    // particle - particle interaction
                    calcAccPotAndGTKickInvTwo(inv_nest_sd, inv_sd, _bin.getMemberIndex(0), _bin.getMemberIndex(1), pos_offset, true);
                }
            }
        }

#ifdef AR_G_FUNC_BTLOGH
        //! Process non-leaf tree nodes for hierarchical BLogH (fused traversal)
        /*! Single tree traversal combining two operations for each node with >2 members:
            1. Multiply U_node = G * m1 * m2 / r_sep into gt_kick_inv_
            2. Distribute ∇ln U_node gradient to leaf particles via addOuterGradientToMember
            
            @param[in] _bin: current binary tree node
            @param[in] _inv_nest_sd: inverse of nested slowdown factor at this level
        */
        void processOuterNode(AR::BinaryTree<Tparticle>& _bin, const Float _P_r_eff_min) {
            if (_bin.getMemberN() > 2) {
                // (2026-10-28, BTLogH default-flip P0) zero-mass-member guard:
                // after a merger the vanished member (BSE kw=15, mass set
                // exactly 0) stays in the AR group until the H4 break, and
                // generateBinaryTree parks it at the outermost orbit — so this
                // node's U factor G*m1*m2/r_eff is exactly 0 and MUST be
                // skipped, not multiplied (a zero factor would null the whole
                // gt_kick_inv_ product); the gradient contributions scale with
                // the member mass and vanish with it. Recurse into children
                // only (the massive subtree still carries real inner levels).
                // ONLY the exact m==0 case skips: negative masses and
                // r_sep<=0 with positive masses are non-physical states that
                // must abort loudly below for investigation (measured abort:
                // T9 replay9 dump_binary_merger t=380.62, r_sep==0 with a
                // post-merger ghost; LogH survives the same state because
                // this walk is BTLogH-only).
                if (_bin.m1 == 0.0 || _bin.m2 == 0.0) {
                    for (int k = 0; k < 2; k++) {
                        if (_bin.isMemberTree(k)) {
                            processOuterNode(*_bin.getMemberAsTree(k), _P_r_eff_min);
                        }
                    }
                    return;
                }
                ASSERT(_bin.m1 > 0.0);
                ASSERT(_bin.m2 > 0.0);
                // --- common: separation and unit vector (computed once) ---
                auto* m0 = _bin.getMember(0);
                auto* m1 = _bin.getMember(1);
                Float dx = m0->pos[0] - m1->pos[0];
                Float dy = m0->pos[1] - m1->pos[1];
                Float dz = m0->pos[2] - m1->pos[2];
                Float r_sep = sqrt(dx*dx + dy*dy + dz*dz);
                ASSERT(r_sep > 0);
                Float inv_r = 1.0 / r_sep;
                Float r_hat[3] = {dx * inv_r, dy * inv_r, dz * inv_r};

                // --- U_node into gt_kick_inv_ (with current-layer slowdown) ---
                Float G = manager->interaction.gravitational_constant;
                // Hyperbolic outer orbit: two-sided separation clamp (Scheme G,
                // 2026-09-12; supersedes the one-sided peri-center q cap of
                // 2026-08-26):
                //   r_eff = clamp(r_sep, q, X),  q = |semi|*(ecc-1),
                //   X = q * P_r_eff / T_h,  T_h = 2*pi*|semi|^{3/2}/sqrt(G(m1+m2)),
                //   P_r_eff = fastest elliptic level's slowdown-effective period
                //             (P*kappa, live; NUMERIC_FLOAT_MAX if none exists).
                // ds is frozen with the tree (peri-center gauge + P_eff,min = T_h,
                // see multiplyDsByNodePotentials / calcBLogHDsIter). With the node
                // factor pinned at U(X) = G*m1*m2/X the resolution algebra gives
                //   steps/P_r = N_s * (P_r/T_h) * (q/X) = N_s  when X = q*P_r/T_h:
                // the escape tail relaxes exactly to the design rate instead of
                // paying the encounter rate N_s*P_r/T_h forever (measured 448 vs
                // 128 steps per P_r in the unstable-triple test). In-band
                // (q < r_sep < X) the true 1/r factor and gradient are kept, so:
                //   * plunges and transient flybys are unaffected (r <= q keeps
                //     the true potential; the approach phase never engages the
                //     upper clamp - X >= q by construction);
                //   * both clamp edges are continuous in value (gradient kinks
                //     only, integrable), so no discontinuous g jumps at tree
                //     rebuilds, unlike e.g. a 2|semi| cap (transient |semi| can
                //     be arbitrarily small during a three-body dance);
                //   * elliptic nodes are unaffected (closed orbit, r bounded);
                //   * marginal escape (T_h >= P_r_eff) gives X <= q: the clamp
                //     degenerates to the previous one-sided q cap - no behavior
                //     change where there is no over-resolution to release.
                // When clamped (r_sep > X) the factor is constant => its
                // gradient must be suppressed as well, otherwise gt_drift_inv_
                // would evolve inconsistently with the g value (TTL consistency).
                bool grad_active = true;
                Float inv_r_eff = inv_r;
                if (_bin.semi < 0.0 && _bin.ecc > 1.0) {
                    Float q_peri = (-_bin.semi) * (_bin.ecc - 1.0);
                    if (q_peri > 0.0) {
                        Float T_h = 2.0 * COMM::PI
                                  * sqrt(pow(-_bin.semi, Float(3))
                                         / (G * (_bin.m1 + _bin.m2)));
                        Float r_cap = q_peri;
                        if (T_h > 0.0 && _P_r_eff_min < NUMERIC_FLOAT_MAX
                            && _P_r_eff_min > T_h) {
                            r_cap = q_peri * _P_r_eff_min / T_h;
                        }
                        if (r_sep > r_cap) {
                            inv_r_eff = 1.0 / r_cap;
                            grad_active = false;
                        }
                    }
                }
                gt_kick_inv_ *= G * _bin.m1 * _bin.m2 * inv_r_eff
                    / _bin.slowdown.getSlowDownFactor();

                // --- distribute gradient to leaf particles (no slowdown) ---
                if (grad_active) {
                    // Left member
                    if (_bin.isMemberTree(0)) {
                        addOuterGradientToMember(*_bin.getMemberAsTree(0),
                            r_hat, -inv_r / _bin.m1);
                    } else {
                        int idx = _bin.getMemberIndex(0);
                        Float factor = particles[idx].mass * (-inv_r / _bin.m1);
                        force_[idx].gtgrad[0] += r_hat[0] * factor;
                        force_[idx].gtgrad[1] += r_hat[1] * factor;
                        force_[idx].gtgrad[2] += r_hat[2] * factor;
                    }

                    // Right member
                    if (_bin.isMemberTree(1)) {
                        addOuterGradientToMember(*_bin.getMemberAsTree(1),
                            r_hat, +inv_r / _bin.m2);
                    } else {
                        int idx = _bin.getMemberIndex(1);
                        Float factor = particles[idx].mass * (+inv_r / _bin.m2);
                        force_[idx].gtgrad[0] += r_hat[0] * factor;
                        force_[idx].gtgrad[1] += r_hat[1] * factor;
                        force_[idx].gtgrad[2] += r_hat[2] * factor;
                    }
                }

                // --- single recursion into children ---
                for (int k = 0; k < 2; k++) {
                    if (_bin.isMemberTree(k)) {
                        processOuterNode(*_bin.getMemberAsTree(k), _P_r_eff_min);
                    }
                }
            }
        }

        //! Distribute outer node gradient to all leaf particles within a subtree
        /*! @param[in] _bin: subtree root
            @param[in] _r_hat: unit direction vector (from right to left)
            @param[in] _scale: pre-factor = ±1/(r * M_member)
        */
        void addOuterGradientToMember(AR::BinaryTree<Tparticle>& _bin,
                                       const Float* _r_hat,
                                       const Float _scale) {
            if (_bin.getMemberN() > 2) {
                for (int k = 0; k < 2; k++) {
                    if (_bin.isMemberTree(k)) {
                        addOuterGradientToMember(*_bin.getMemberAsTree(k),
                            _r_hat, _scale);
                    } else {
                        int idx = _bin.getMemberIndex(k);
                        Float factor = particles[idx].mass * _scale;
                        force_[idx].gtgrad[0] += _r_hat[0] * factor;
                        force_[idx].gtgrad[1] += _r_hat[1] * factor;
                        force_[idx].gtgrad[2] += _r_hat[2] * factor;
                    }
                }
            } else {
                for (int k = 0; k < _bin.getMemberN(); k++) {
                    int idx = _bin.getMemberIndex(k);
                    Float factor = particles[idx].mass * _scale;
                    force_[idx].gtgrad[0] += _r_hat[0] * factor;
                    force_[idx].gtgrad[1] += _r_hat[1] * factor;
                    force_[idx].gtgrad[2] += _r_hat[2] * factor;
                }
            }
        }
#endif

        //! calc force, potential and inverse time transformation factor for kick
        inline void calcAccPotAndGTKickInv() {
            epot_ = 0.0;
            epot_sd_ = 0.0;
            for (int i=0; i<force_.getSize(); i++) force_[i].clear();
#ifdef AR_G_FUNC
            gt_kick_inv_ = g_func_on ? 1.0 : 0.0; // product form accumulates from 1, sum form from 0
#else
            gt_kick_inv_ = 0.0;
#endif
#ifdef USE_CM_FRAME
            ASSERT(!info.getBinaryTreeRoot().isOriginFrame());
#endif
            calcAccPotAndGTKickInvTreeIter(1.0, info.getBinaryTreeRoot());

#ifdef AR_G_FUNC_BTLOGH
            if (g_func_on) {
                // Scheme G pre-scan: fastest elliptic effective period P*kappa
                // over all tree levels (flat O(N) pass, same traversal style as
                // syncTreeSlowDownAndDs Step 5 but covering ALL elliptic levels).
                // Transient by design - never stored, BinarySlowDown I/O is
                // unchanged. With no elliptic level (all-hyperbolic transient
                // tree) it stays NUMERIC_FLOAT_MAX and the clamp in
                // processOuterNode degenerates to the one-sided q cap.
                Float P_r_eff_min = NUMERIC_FLOAT_MAX;
                const int n_bin_prescan = info.binarytree.getSize();
                for (int i = 0; i < n_bin_prescan; i++) {
                    auto& bini = info.binarytree[i];
                    if (bini.m1 > 0.0 && bini.m2 > 0.0
                        && bini.semi > 0.0 && bini.period > 0.0) {
                        Float P_eff_i = bini.slowdown.getEffectivePeriod();
                        if (P_eff_i > 0.0 && P_eff_i < P_r_eff_min) {
                            P_r_eff_min = P_eff_i;
                        }
                    }
                }
                processOuterNode(info.getBinaryTreeRoot(), P_r_eff_min);
            }
#endif

            // pertuber force
            manager->interaction.calcAccPert(force_.getDataAddress(), particles.getDataAddress(), particles.getSize(), particles.cm, perturber, getTime());
        }

#ifdef AR_TTL
        //! kick energy and time transformation function for drift of binary tree 
        /*!
          @param[in] _dt: time step
          @param[in] _vel_up: upper cm vel
          @param[in] _vel_sd_up: upper cm sd vel
          @param[in] _inv_nest_sd_up: upper inverse nested slowdown factor
          @param[in] _bin: current binary tree for kick etot and calc dgt_drift
          \return gt_drift_inv change 
        */
        Float kickEtotAndGTDriftTreeIter(const Float& _dt, 
#ifdef USE_CM_FRAME
                                         const Float* _vel_up,
#endif
                                         const Float* _vel_sd_up, 
                                         const Float& _inv_nest_sd_up, 
                                         AR::BinaryTree<Tparticle>& _bin) {
            // current nested sd factor
            Float inv_nest_sd = _inv_nest_sd_up/_bin.slowdown.getSlowDownFactor();
            Float dgt_drift_inv = 0.0;
            Float de = 0.0;
            Float de_sd = 0.0; // (2026-10-21) kappa-weighted work rate absorbed by the sd-energy S

#ifndef USE_CM_FRAME
            auto& vel_cm = _bin.vel;
#endif
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    // get no sd velocity in original frame
#ifdef USE_CM_FRAME
                    auto& vel_rel = bink->vel;
                    Float vel[3] = {vel_rel[0] + _vel_up[0], 
                                    vel_rel[1] + _vel_up[1], 
                                    vel_rel[2] + _vel_up[2]};
#else
                    auto& vel = bink->vel;
                    Float vel_rel[3] = {vel[0] - vel_cm[0], 
                                        vel[1] - vel_cm[1], 
                                        vel[2] - vel_cm[2]}; 
#endif
                    // sd velocity in original frame
                    Float vel_sd[3] = {vel_rel[0] * inv_nest_sd + _vel_sd_up[0], 
                                       vel_rel[1] * inv_nest_sd + _vel_sd_up[1], 
                                       vel_rel[2] * inv_nest_sd + _vel_sd_up[2]}; 

                    dgt_drift_inv += kickEtotAndGTDriftTreeIter(_dt, 
#ifdef USE_CM_FRAME
                                                                vel,
#endif
                                                                vel_sd, 
                                                                inv_nest_sd, 
                                                                *bink);
                }
                else {
                    int i = _bin.getMemberIndex(k);
                    ASSERT(i>=0&&i<particles.getSize());
                    ASSERT(&particles[i]==_bin.getMember(k));
                    
#ifdef USE_CM_FRAME
                    auto& vel_rel = particles[i].vel;
                    Float vel[3] = {vel_rel[0] + _vel_up[0], 
                                    vel_rel[1] + _vel_up[1], 
                                    vel_rel[2] + _vel_up[2]};
#else
                    auto& vel = particles[i].vel;
                    Float vel_rel[3] = {vel[0] - vel_cm[0], 
                                        vel[1] - vel_cm[1], 
                                        vel[2] - vel_cm[2]}; 
#endif
                    Float vel_sd[3] = {vel_rel[0] * inv_nest_sd + _vel_sd_up[0], 
                                       vel_rel[1] * inv_nest_sd + _vel_sd_up[1], 
                                       vel_rel[2] * inv_nest_sd + _vel_sd_up[2]}; 

                    Float* gtgrad = force_[i].gtgrad;
                    dgt_drift_inv += (vel_sd[0] * gtgrad[0] + 
                                      vel_sd[1] * gtgrad[1] +
                                      vel_sd[2] * gtgrad[2]);

                    Float* pert   = force_[i].acc_pert;

                    de += particles[i].mass * (vel[0] * pert[0] +
                                               vel[1] * pert[1] +
                                               vel[2] * pert[2]);
                    // (2026-10-21) SD-channel work credit: the slowdown system
                    // is the modified dynamics actually integrated (inner forces
                    // 1/kappa, inner drift v/kappa, perturbation kicks at full
                    // strength in real time), and its energy S responds to the
                    // perturbation through its OWN velocity gradient -- vel_sd
                    // (= dS/d(m v), the telescoping identity of the tree
                    // decomposition, incl. the full-weight CM part) -- NOT the
                    // physical velocity. Crediting the full-weight de to
                    // etot_sd_ref_ made R = S - etot_sd_ref_ drift at
                    // -(1-1/kappa)*W per unit work (measured 2026-10-19:
                    // per-step |dH| ~ W*dt/|E| with the FULL W), feeding the
                    // degenerate-gauge scenario. The 2-body path has always
                    // been consistent (etot_sd_ref_ = etot_ref_*kappa_inv).
                    de_sd += particles[i].mass * (vel_sd[0] * pert[0] +
                                                  vel_sd[1] * pert[1] +
                                                  vel_sd[2] * pert[2]);
                }
            }
            etot_ref_     += _dt * de;
            etot_sd_ref_ += _dt * de_sd;
#ifdef AR_DEBUG
            de_kick_full_cum_ += _dt * de;
            de_kick_sd_cum_   += _dt * de_sd;
#endif

            return dgt_drift_inv;
        }

        //! kick energy and time transformation function for drift
        /*!
          @param[in] _dt: time step
        */
        void kickEtotAndGTDrift(const Float _dt) {
            // the particle cm velocity is zero (assume in rest-frame)
            auto& bin_root=info.getBinaryTreeRoot();
            Float vel_cm[3] = {0.0,0.0,0.0};
            Float sd_factor=1.0;
#ifdef USE_CM_FRAME
            ASSERT(!bin_root.isOriginFrame());
            Float dgt_drift_inv = kickEtotAndGTDriftTreeIter(_dt, vel_cm, vel_cm, sd_factor, bin_root); 
#else
            ASSERT(!particles.isOriginFrame());
            Float dgt_drift_inv = kickEtotAndGTDriftTreeIter(_dt, vel_cm, sd_factor, bin_root);
#endif
#ifdef AR_G_FUNC
            // plain product: d(ln g) = dg / g
            if (g_func_on)
                dgt_drift_inv *= gt_kick_inv_;
#endif
            gt_drift_inv_ += dgt_drift_inv*_dt;
        }

#else //! AR_TTL
        //! kick energy iteration function (LogH gauge) with binary tree
        /*! (plan item 2, 2026-10-25) mirrors kickEtotAndGTDriftTreeIter (TTL)
            minus the gt-gradient part: accumulates the full-weight
            perturbation work (etot_ref_) and the kappa-weighted SD-channel
            work (etot_sd_ref_) using vel_sd, the velocity gradient of the
            tree-decomposed ekin_sd (telescoping identity, incl. the
            full-weight CM part).
          @param[in] _dt: time step
          @param[in] _vel_up: upper cm vel (USE_CM_FRAME only)
          @param[in] _vel_sd_up: upper cm sd vel
          @param[in] _inv_nest_sd_up: upper inverse nested slowdown factor
          @param[in] _bin: current binary tree node
        */
        void kickEtotTreeIter(const Float& _dt,
#ifdef USE_CM_FRAME
                              const Float* _vel_up,
#endif
                              const Float* _vel_sd_up,
                              const Float& _inv_nest_sd_up,
                              AR::BinaryTree<Tparticle>& _bin) {
            // current nested sd factor
            Float inv_nest_sd = _inv_nest_sd_up/_bin.slowdown.getSlowDownFactor();
            Float de = 0.0;
            Float de_sd = 0.0; // kappa-weighted work rate absorbed by the sd-energy S

#ifndef USE_CM_FRAME
            auto& vel_cm = _bin.vel;
#endif
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
#ifdef USE_CM_FRAME
                    auto& vel_rel = bink->vel;
                    Float vel[3] = {vel_rel[0] + _vel_up[0],
                                    vel_rel[1] + _vel_up[1],
                                    vel_rel[2] + _vel_up[2]};
#else
                    auto& vel = bink->vel;
                    Float vel_rel[3] = {vel[0] - vel_cm[0],
                                        vel[1] - vel_cm[1],
                                        vel[2] - vel_cm[2]};
#endif
                    Float vel_sd[3] = {vel_rel[0] * inv_nest_sd + _vel_sd_up[0],
                                       vel_rel[1] * inv_nest_sd + _vel_sd_up[1],
                                       vel_rel[2] * inv_nest_sd + _vel_sd_up[2]};

                    kickEtotTreeIter(_dt,
#ifdef USE_CM_FRAME
                                     vel,
#endif
                                     vel_sd,
                                     inv_nest_sd,
                                     *bink);
                }
                else {
                    int i = _bin.getMemberIndex(k);
                    ASSERT(i>=0&&i<particles.getSize());
                    ASSERT(&particles[i]==_bin.getMember(k));

#ifdef USE_CM_FRAME
                    auto& vel_rel = particles[i].vel;
                    Float vel[3] = {vel_rel[0] + _vel_up[0],
                                    vel_rel[1] + _vel_up[1],
                                    vel_rel[2] + _vel_up[2]};
#else
                    auto& vel = particles[i].vel;
                    Float vel_rel[3] = {vel[0] - vel_cm[0],
                                        vel[1] - vel_cm[1],
                                        vel[2] - vel_cm[2]};
#endif
                    Float vel_sd[3] = {vel_rel[0] * inv_nest_sd + _vel_sd_up[0],
                                       vel_rel[1] * inv_nest_sd + _vel_sd_up[1],
                                       vel_rel[2] * inv_nest_sd + _vel_sd_up[2]};

                    Float* pert   = force_[i].acc_pert;

                    de += particles[i].mass * (vel[0] * pert[0] +
                                               vel[1] * pert[1] +
                                               vel[2] * pert[2]);
                    // (plan item 2, 2026-10-25) SD-channel work credit,
                    // mirroring the TTL fix (2026-10-21, commit 6a8a357): the
                    // slowdown system's energy S responds to the perturbation
                    // through its OWN velocity gradient vel_sd, NOT the
                    // physical velocity. The previous flat loop credited the
                    // full-weight de to etot_sd_ref_, making
                    // R = S - etot_sd_ref_ drift at -(1-1/kappa)*W per unit
                    // work -- the same corruption class as the archived etot
                    // fix, retained here in the non-default LogH+slowdown
                    // gauge. 2-body consistency: in the c.m. frame
                    // sum(m_i v_i,rel) = 0, so de_sd = de/kappa -- the same
                    // relation the 2-body path maintains via
                    // etot_sd_ref_ = etot_ref_*kappa_inv. The tree walk also
                    // adds the v_cm . F_net term the flat c.m.-frame loop
                    // dropped.
                    de_sd += particles[i].mass * (vel_sd[0] * pert[0] +
                                                  vel_sd[1] * pert[1] +
                                                  vel_sd[2] * pert[2]);
                }
            }
            etot_ref_     += _dt * de;
            etot_sd_ref_ += _dt * de_sd;
#ifdef AR_DEBUG
            de_kick_full_cum_ += _dt * de;
            de_kick_sd_cum_   += _dt * de_sd;
#endif
        }

        //! kick energy (LogH gauge) with the slowdown tree
        /*! (plan item 2, 2026-10-25) kappa-weighted SD work credit via a tree
            walk for vel_sd, replacing the flat full-weight loop (history in
            kickEtotTreeIter).
          @param[in] _dt: time step
        */
        inline void kickEtot(const Float _dt) {
            // the particle cm velocity is zero (assume in rest-frame)
            auto& bin_root = info.getBinaryTreeRoot();
            Float vel_cm[3] = {0.0,0.0,0.0};
            Float sd_factor = 1.0;
#ifdef USE_CM_FRAME
            ASSERT(!bin_root.isOriginFrame());
            kickEtotTreeIter(_dt, vel_cm, vel_cm, sd_factor, bin_root);
#else
            ASSERT(!particles.isOriginFrame());
            kickEtotTreeIter(_dt, vel_cm, sd_factor, bin_root);
#endif
        }
#endif // AR_TTL

#else //! AR_SLOWDOWN_TREE

        //! Calculate kinetic energy
        inline void calcEKin(){
            ekin_ = Float(0.0);
            const int num = particles.getSize();
            Tparticle* pdat = particles.getDataAddress();
            for (int i=0; i<num; i++) {
                const auto& vi=pdat[i].vel;
                ekin_ += 0.5 * pdat[i].mass * (vi[0]*vi[0]+vi[1]*vi[1]+vi[2]*vi[2]);
            }
        }

        //! kick velocity
        /*! First time step will be calculated, the velocities are kicked
          @param[in] _dt: time size
        */
        inline void kickVel(const Float _dt) {
            const int num = particles.getSize();            
            Tparticle* pdat = particles.getDataAddress();
            Force* force = force_.getDataAddress();
            for (int i=0; i<num; i++) {
                // kick velocity
                auto& vel = pdat[i].vel;
                Float* acc = force[i].acc_in;
                Float* pert= force[i].acc_pert;
                // half dv 
                vel[0] += _dt * (acc[0] + pert[0]);
                vel[1] += _dt * (acc[1] + pert[1]);
                vel[2] += _dt * (acc[2] + pert[2]);
            }
        }

        //! drift time and position
        /*! First (real) time is drifted, then positions are drifted
          @param[in] _dt: time step
        */
        inline void driftTimeAndPos(const Float _dt) {
            // drift time 
            time_ += _dt;

            // drift position
            const int num = particles.getSize();
            Tparticle* pdat = particles.getDataAddress();
            for (int i=0; i<num; i++) {
                auto& pos = pdat[i].pos;
                auto& vel = pdat[i].vel;
                pos[0] += _dt * vel[0];
                pos[1] += _dt * vel[1];
                pos[2] += _dt * vel[2];
            }
        }

        //! calc force, potential and inverse time transformation factor for kick
        inline void calcAccPotAndGTKickInv() {

#ifdef USE_CM_FRAME
            Float pos_offset[3] = {0.0, 0.0 ,0.0};
#else
            Float* pos_offset = NULL;
#endif
            if (particles.getSize()==2) 
                gt_kick_inv_ = manager->interaction.calcInnerAccPotAndGTKickInvTwo(force_[0], force_[1], epot_, particles[0], particles[1], pos_offset);
            else 
                gt_kick_inv_ = manager->interaction.calcInnerAccPotAndGTKickInv(force_.getDataAddress(), epot_, particles.getDataAddress(), particles.getSize());

            // pertuber force
            manager->interaction.calcAccPert(force_.getDataAddress(), particles.getDataAddress(), particles.getSize(), particles.cm, perturber, getTime());

        }

#ifdef AR_TTL
        //! kick energy and time transformation function for drift
        /*!
          @param[in] _dt: time step
        */

        inline void kickEtotAndGTDrift(const Float _dt) {
            Float de = Float(0.0);
            Float dg = Float(0.0);
            const int num = particles.getSize();
            Tparticle* pdat = particles.getDataAddress();
            Force* force = force_.getDataAddress();
            for (int i=0;i<num;i++) {
                Float  mass= pdat[i].mass;
                auto& vel = pdat[i].vel;
                Float* pert= force[i].acc_pert;
                Float* gtgrad=force[i].gtgrad;
                de += mass * (vel[0] * pert[0] +
                              vel[1] * pert[1] +
                              vel[2] * pert[2]);
                dg +=  (vel[0] * gtgrad[0] +
                        vel[1] * gtgrad[1] +
                        vel[2] * gtgrad[2]);
            }
            etot_ref_ += _dt * de;
            gt_drift_inv_ += _dt * dg;
        }

#else //!AR_TTL
        //! kick energy
        /*!
          @param[in] _dt: time step
        */
        inline void kickEtot(const Float _dt) {
            Float de = 0.0;
            const int num = particles.getSize();
            Tparticle* pdat = particles.getDataAddress();
            Force* force = force_.getDataAddress();
            for (int i=0;i<num;i++) {
                Float  mass= pdat[i].mass;
                auto& vel = pdat[i].vel;
                Float* pert= force[i].acc_pert;
                de += mass * (vel[0] * pert[0] +
                              vel[1] * pert[1] +
                              vel[2] * pert[2]);
            }
            etot_ref_ += _dt * de;
        }
#endif //AR_TTL

#endif // AR_SLOWDOWN_TREE

        //! set all binary c.m. mass to zero
        void setBinaryCMZeroIter(AR::BinaryTree<Tparticle>& _bin) {
            _bin.mass = 0.0;
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    setBinaryCMZeroIter(*bink);
                }
            }
        }
            
    public:
        //! update binary semi, ecc and period iteratively for unstable multiple systems
        bool updateBinarySemiEccPeriodIter(AR::BinaryTree<Tparticle>& _bin, const Float& _G, const Float _time, const bool _check=false) {
            bool check = _check;
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    check=updateBinarySemiEccPeriodIter(*bink, _G, _time, _check);
                }
            }
            if ((_time>_bin.stab_check_time&&_bin.stab>1.0&&_bin.m1>0.0&&_bin.m2>0.0)||check) {
                _bin.calcSemiEccPeriod(_G);
                _bin.stab_check_time = _time + _bin.period;
                return true;
            }
            return false;
        }

#ifdef AR_SLOWDOWN_TREE
        //! calculate root + inner binary slowdown, optionally collect max pert_out/pert_in ratio
        /*! The collected tree-stale ratio uses the instantaneous tidal metric
            (r^3/(m_i*m_j)) via calcPertFromMR on the LIVE member separation — the same
            metric as the binary-tree construction pairing in generateBinaryTree — so
            that tree-stale detection (pert_ratio_max > 1) is self-consistent with the
            tree construction. The apo-based calcPertFromBinary pert_in is retained only
            for the (conservative) slowdown factor itself: at peri-center it would
            overestimate the ratio by (apo/r)^3 (~7000x at e=0.9) and cause spurious
            tree rebuilds.
            @return true if any inner binary exists (slowdown changed)
         */
        bool calcBinaryTreeSlowDown(Float* _pert_ratio_max = nullptr) {
            // --- root binary pert ---
            auto& bin_root = info.getBinaryTreeRoot();
            auto& sd_root = bin_root.slowdown;
            sd_root.pert_in = COMM::Binary::calcPertFromBinary(bin_root);
            sd_root.pert_out = 0.0;
            Float t_min_sq = NUMERIC_FLOAT_MAX;
            manager->interaction.calcSlowDownPert(sd_root.pert_out, t_min_sq, getTime(), bin_root, particles.cm, perturber);
            sd_root.timescale = std::min(sd_root.getTimescaleMax(), sqrt(t_min_sq));

            // --- inner binary slowdown ---
            if (_pert_ratio_max) *_pert_ratio_max = 0.0;
            int n_bin = info.binarytree.getSize();
            if (n_bin <= 1) return false;
            for (int i = 0; i < n_bin - 1; i++) {
                auto& bini = info.binarytree[i];
#ifndef USE_CM_FRAME
                bini.calcCenterOfMass();
#endif
                calcSlowDownInnerBinary(bini);
                if (_pert_ratio_max) {
                    // instantaneous inner binding — live member separation
                    // (leaf particle pos or subtree CM pos), same metric as the
                    // tree construction pairing r^3/(m_i*m_j)
                    // note: getMemberAsTree()->pos is the (live) subtree CM stored in
                    // the Tparticle base subobject, works for both Float[3] and F64vec
                    const auto& pm0 = (bini.isMemberTree(0) ? *bini.getMemberAsTree(0) : *bini.getMember(0));
                    const auto& pm1 = (bini.isMemberTree(1) ? *bini.getMemberAsTree(1) : *bini.getMember(1));
                    Float dr[3] = {pm1.pos[0]-pm0.pos[0], pm1.pos[1]-pm0.pos[1], pm1.pos[2]-pm0.pos[2]};
                    Float r2 = dr[0]*dr[0] + dr[1]*dr[1] + dr[2]*dr[2];
                    if (r2 > 0.0 && bini.m1 > 0.0 && bini.m2 > 0.0) {
                        Float pert_in_mr = COMM::Binary::calcPertFromMR(sqrt(r2), bini.m1, bini.m2);
                        if (pert_in_mr > 0.0) {
                            // only the intra-group perturbation matters for the member
                            // pairing; the group-external part (from bin_root, e.g. the
                            // host cluster/galaxy potential in PeTar) cannot restructure
                            // this group's internal hierarchy
                            Float pert_out_internal = bini.slowdown.pert_out - bin_root.slowdown.pert_out;
                            if (pert_out_internal > 0.0) {
                                Float ratio = pert_out_internal / pert_in_mr;
                                if (ratio > *_pert_ratio_max) *_pert_ratio_max = ratio;
                            }
                        }
                    }
                }
            }
            return true;
        }

        //! set root slowdown factor based on current stab and stability check flag
        void applyStableCheckAndSlowDown(const bool _stable_check_flag) {
            auto& bin_root = info.getBinaryTreeRoot();
            auto& sd_root = bin_root.slowdown;
            // sync period also when no slowdown is applied (factor=1): a 2-particle
            // leaf-root group never enters calcBinaryTreeSlowDown's inner loop, so
            // without this its SlowDown::period stays at the constructor default
            // NUMERIC_FLOAT_MAX and getEffectivePeriod() (=P*kappa) poisons the
            // BLogH-family ds estimator
            if (bin_root.semi > 0.0 && bin_root.period > 0.0) sd_root.period = bin_root.period;
            if (_stable_check_flag) {
                Float apo = bin_root.semi * (1 + bin_root.ecc);
                if (bin_root.stab < 1.0 && apo < info.r_break_crit) {
                    sd_root.period = bin_root.period;
                    sd_root.calcSlowDownFactor();
                }
                else sd_root.setSlowDownFactor(1.0);
            }
            else if (bin_root.semi > 0) {
                sd_root.period = bin_root.period;
                sd_root.calcSlowDownFactor();
            }
            else sd_root.setSlowDownFactor(1.0);
        }

        //! update slowdown, detect tree-stale, switch g_func, recalc ds, and correct energy
        /*! Unified function: slowdown update → tree-stale detection (rebuild once if needed) →
            stable check / slowdown factor → BTLogH κ-capping → g_func auto-switch →
            ds recalculation (if tree/g_func changed) → energy correction.
            @param [in] _update_energy_flag: Record cumulative slowdown energy change if true;
            @param [in] _stable_check_flag: check whether the binary tree is stable if true;
         */
        void syncTreeSlowDownAndDs(const bool _update_energy_flag, const bool _stable_check_flag,
                                    const bool _is_interrupt = false) {
            auto& G = manager->interaction.gravitational_constant;

            Float sd_backup = 0.0;
#ifdef AR_TTL
            sd_backup = info.getBinaryTreeRoot().slowdown.getSlowDownFactor();
#endif

            // --- Step 1 & 2: slowdown + tree rebuild if stale (or forced by interrupt) ---
            bool tree_rebuilt = false;
            bool inner_sd_change_flag;
            if (_is_interrupt) {
                info.generateBinaryTree(particles, G);
                tree_rebuilt = true;
                inner_sd_change_flag = calcBinaryTreeSlowDown();
            } else {
                Float pert_ratio_max;
                inner_sd_change_flag = calcBinaryTreeSlowDown(&pert_ratio_max);
                if (pert_ratio_max > 1.0) {
                    info.generateBinaryTree(particles, G);
                    tree_rebuilt = true;
                    inner_sd_change_flag = calcBinaryTreeSlowDown();
                }
            }

            // --- Step 3: stability check (update stab when tree was rebuilt) ---
            if (tree_rebuilt) {
                auto& bin_root = info.getBinaryTreeRoot();
                bin_root.stableCheckIter(bin_root, 10000 * bin_root.period);
            }

            // --- Step 4: stable check / slowdown factor (on final tree) ---
            applyStableCheckAndSlowDown(_stable_check_flag);

            // --- Step 5: BTLogH κ-capping ---
#ifdef AR_G_FUNC_BTLOGH
            if (g_func_on) {
                Float P_eff_min = NUMERIC_FLOAT_MAX;
                int n_bin_kc = info.binarytree.getSize();
                for (int i = 0; i < n_bin_kc - 1; i++) {
                    auto& bini = info.binarytree[i];
                    if (bini.semi > 0 && bini.period > 0) {
                        Float P_eff = bini.slowdown.getEffectivePeriod();
                        if (P_eff < P_eff_min) P_eff_min = P_eff;
                    }
                }
                // κ-capping disabled: H4 tests show larger κ does NOT reduce resolution
                // of other binaries in product-form g. If P_eff_min is needed for ds
                // calculation in the future, keep the computation above and only
                // uncomment the loop below.
                //if (P_eff_min < NUMERIC_FLOAT_MAX) {
                //    for (int i = 0; i < n_bin - 1; i++) {
                //        info.binarytree[i].slowdown.capSlowDownFactor(P_eff_min);
                //    }
                //}
            }
#endif

            // --- Step 6: g_func auto-switch (option 2; not available for BTLogH) ---
            bool g_func_switched = false;
#if defined(AR_G_FUNC) && !defined(AR_G_FUNC_BTLOGH)
            if (g_func == 2) {
                auto& bin_root = info.getBinaryTreeRoot();
                bool target = checkGFuncCriterionIter(bin_root);
                if (target != g_func_on) {
#ifdef AR_DEBUG_PRINT
                    std::cerr << "g_func auto-switch: " << g_func_on
                              << " -> " << target
                              << " at time " << time_ << std::endl;
#endif
                    g_func_on = target;
                    g_func_switched = true;
                }
            }
#endif

            // --- Step 7: force sync + energy correction + ds ---
            bool need_ds_update = false;
            bool need_force_sync = tree_rebuilt || g_func_switched || (_update_energy_flag && inner_sd_change_flag);

            // BSE/orbit-change events can alter the trajectory timescale
            // without an instantaneous gt jump (an SN velocity kick at wide
            // separation leaves the potential unchanged but creates a
            // plunging orbit), so the dg gate below misses them: re-estimate
            // ds on the interrupt path like the non-slowdown branch does.
            // The estimate itself is cheap and commits nothing by default;
            // the accept logic below commits only a >2x timescale shrink,
            // and the frequent per-period entry/mid-call syncs
            // (non-interrupt) still go through the quiescence gate.
            if (_is_interrupt) need_ds_update = true;

            // sd-energy snapshot BEFORE the force sync: calcAccPotAndGTKickInv()
            // updates epot_sd_; the de_sd correction below must see that jump,
            // otherwise etot_sd_ref_ drifts by the missed amount every correction
            Float ekin_sd_pre = ekin_sd_;
            Float epot_sd_pre = epot_sd_;

            if (need_force_sync) {
                Float gt_kick_inv_bk = gt_kick_inv_;
                calcAccPotAndGTKickInv();
                Float dg = gt_kick_inv_ - gt_kick_inv_bk;
                // tree/g_func change: gt could jump; reset if > 1e-3 relative
                if (fabs(dg) / std::max(fabs(gt_kick_inv_bk), fabs(gt_kick_inv_)) > 1e-3) {
                    need_ds_update = true;
#ifdef AR_TTL
                    gt_drift_inv_ = gt_kick_inv_;
                }
                else {
                    gt_drift_inv_ += dg;
#endif
                }
            }

            if (_update_energy_flag) {
                Float H_sd_bk = getHSlowDown();
                if (need_force_sync) {
                    calcEKin();
                } else {
                    Float kappa_inv = 1.0 / info.getBinaryTreeRoot().slowdown.getSlowDownFactor();
#ifdef AR_TTL
                    Float gt_kick_inv_new = gt_kick_inv_ * sd_backup * kappa_inv;
                    gt_drift_inv_ += gt_kick_inv_new - gt_kick_inv_;
                    gt_kick_inv_ = gt_kick_inv_new;
#endif
                    ekin_sd_ = ekin_ * kappa_inv;
                    epot_sd_ = epot_ * kappa_inv;
                }
                Float de_sd = (ekin_sd_ - ekin_sd_pre) + (epot_sd_ - epot_sd_pre);
                etot_sd_ref_ += de_sd;
                Float dH_sd = getHSlowDown() - H_sd_bk;
                de_sd_change_cum_ += de_sd;
                dH_sd_change_cum_ += dH_sd;
                if (_is_interrupt) {
                    de_sd_change_interrupt_ += de_sd;
                    dH_sd_change_interrupt_ += dH_sd;
                }
            }

#ifdef AR_G_FUNC
            // Cost valve v2.1 (2026-09-02, one-way): the reproducibility gate only
            // sees candidates at tree regenerations; with a stable tree no
            // regeneration occurs, and a stale, too-small committed ds can
            // persist for a whole post-encounter epoch (measured: the S256
            // quintuple run spent 24.4M of 25.4M steps at ~200x design
            // resolution after the burst because ds stayed frozen at a
            // dance-tail value while the configuration had long dissolved).
            // When the live step count per P_eff,min under the committed ds
            // exceeds C_valve x design, offer a fresh candidate every
            // N_valve calls. ONE-WAY: a valve-triggered candidate is accepted
            // only if it is LARGER than the committed ds (releasing stale
            // over-resolution toward lower cost); decreasing ds (adding
            // resolution) remains the job of tree-regeneration events, where
            // the safety valve also protects under-resolution. Without the
            // one-way restriction the 256-step checkpoint spacing makes
            // consecutive candidates trivially agree (osculating elements
            // drift negligibly over 256 steps), defeating the gate and letting
            // ds follow the estimator down into dance depths (observed: S256
            // stalled at t=0.095 with ds collapsing).
            bool ds_valve_triggered = false;
            if (!need_ds_update && g_func_on
                && info.ds > 0.0 && info.peff_min > 0.0 && info.peff_min < NUMERIC_FLOAT_MAX) {
                ds_valve_call_count_++;
                const long n_valve = 256;
                if (ds_valve_call_count_ >= n_valve) {
                    ds_valve_call_count_ = 0;
                    const Float c_valve = 30.0;
                    Float n_live_valve = info.peff_min * gt_kick_inv_ / info.ds;
                    if (n_live_valve > c_valve * 32.0 / manager->ds_scale) {
                        need_ds_update = true;
                        ds_valve_triggered = true;
                    }
                }
            }
#endif

            if (need_ds_update) {
                // Quiescence gate v2 (2026-09-02, replaces Fix-2): ds is an epoch
                // invariant of the extended-phase-space integration and must be
                // set from data that represents the epoch. A robust, physical
                // acceptance test is REPRODUCIBILITY: an epoch invariant must be
                // recovered by two consecutive, independent re-estimates (successive
                // tree regens). Transient post-encounter fits churn wildly
                // (quintuple S128 dance: consecutive estimates 3.96 vs 0.08, the
                // latter from a junk P_eff_min ~ 8e-6 tight pair — burning 6.8M of
                // 7.6M steps when frozen), so they never falsely agree; genuine
                // adiabatic evolution drifts slowly and agrees; a real structural
                // change (ejection) defers ~2 regens until the new tree's fits
                // stabilize. Policy:
                //   * candidate agrees with the previous candidate (within x3)
                //     or no previous candidate -> ACCEPT;
                //   * disagrees -> DEFER: restore the committed (ds, peff_min,
                //     fix_step_option) and keep integrating with the old healthy
                //     ds (momentarily over/under-resolved, but a passage's s-cost
                //     is bounded by its Kepler action);
                //   * safety valve: if the live step count per P_eff_min under the
                //     COMMITTED (trusted) peff_min falls below the design value,
                //     accept unconditionally (a fresh estimate still beats ~1
                //     step per orbit).
                // The instant-g step-count ceiling (Fix 2, 2026-08-29) is removed:
                // it enforced an instantaneous contract on an epoch invariant at
                // exactly the worst (spike) moments (S128: ds 51 -> 556 with the
                // encounter-instant gt, then steps/P_eff_min decayed to ~1 as g
                // fell; measured de 3.4e-8 -> 1.3e-3).
                Float ds_bk = info.ds;
                Float peff_bk = info.peff_min;
                AR::FixStepOption fso_bk = info.fix_step_option;
                info.calcDsAndStepOption(manager->step.getOrder(), G, manager->ds_scale
#ifdef AR_G_FUNC
                                         , g_func_on
#endif
                );
                Float ds_candidate = info.ds;
                bool accept = !info.ds_est_prev_valid
                              || (ds_candidate < 3.0 * info.ds_est_prev
                                  && ds_candidate > info.ds_est_prev / 3.0);
                if (!accept && peff_bk > 0.0 && ds_bk > 0.0 && peff_bk < NUMERIC_FLOAT_MAX) {
                    // safety valve on the COMMITTED peff_min (only accepted
                    // updates set it, so it is never transient junk)
                    Float n_live = peff_bk * gt_kick_inv_ / ds_bk;
                    if (n_live < 32.0 / manager->ds_scale) accept = true;
                }
                // interrupt events (BSE kick/merger/orbit change): commit only
                // a LARGE timescale shrink; the estimate above still refreshes
                // ds_est_prev, but smaller changes and growth keep the
                // committed ds, so frequent events cannot churn it (growth is
                // left to the regular recovery/cost-valve machinery)
                if (!accept && _is_interrupt && ds_bk > 0.0
                    && ds_candidate < 0.5 * ds_bk) accept = true;
#ifdef AR_G_FUNC
                // one-way cost valve: a valve-triggered update may only RAISE ds
                // (see the valve block above for the rationale)
                if (accept && ds_valve_triggered && !(ds_candidate > ds_bk)) accept = false;
#endif
                info.ds_est_prev = ds_candidate;
                info.ds_est_prev_valid = true;
                if (!accept) {
                    info.ds = ds_bk;
                    info.peff_min = peff_bk;
                    info.fix_step_option = fso_bk;
                }
            }
        }
#endif

#if defined(AR_G_FUNC) && !defined(AR_G_FUNC_BTLOGH)
        //! check whether the g-function method can be used (auto-switch criterion, option 2)
        /*! Conservative peri-center formula: compares the worst-case inner apo-center
            against the outer peri-center. Used by all methods that provide auto-switch
            (BTLogH does not compile this function: it has no auto-switch and its
            hyperbolic levels are handled by the q-cap in processOuterNode).
            perturbation ratio is  m_3*(m_1+m_2)/(m_1*m_2) * (sep_ratio)^3
         */
        bool checkGFuncCriterionIter(AR::BinaryTree<Tparticle>& _bin) {
            bool use_gfunc = true;
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    if (bink->getMemberN()>2) {
                        // if bink is a multiple system, check subsystems iteratively
                        use_gfunc = use_gfunc && checkGFuncCriterionIter(*bink);
                    }
                    else {
                        if (bink->semi>0) {
                            // check perturbation ratio, if too strong, return false
                            Float r_ratio = bink->semi*(1+bink->ecc) / (_bin.semi*(1-_bin.ecc));
                            Float pert_ratio = _bin.m1*_bin.m2/(bink->m1*bink->m2) * r_ratio*r_ratio*r_ratio;
                            if (pert_ratio>1) use_gfunc = false;
                        }
                        else use_gfunc= false; // not used for hyperbolic orbit
                    }
                }
            }
            return use_gfunc;
        }

#endif // AR_G_FUNC && !AR_G_FUNC_BTLOGH

        //! initialization for integration
        /*! initialize the system. Acceleration, energy and time transformation factors are updated. If the center-of-mass is not yet calculated, the system will be shifted to center-of-mass frame.
          @param[in] _time: real physical time to initialize
        */
        void initialIntegration(const Float _time) {
            ASSERT(checkParams());

            // particle number and data address
            const int n_particle = particles.getSize();

            // resize force array
            force_.resizeNoInitialize(n_particle);

            // Initial intgrt value t (avoid confusion of real time when slowdown is used)
            time_ = _time;

            // check particle number
            ASSERT(particles.getSize()>=2);

            // reset particle modification flag
            particles.setModifiedFalse();

            // check the center-of-mass initialization
#ifndef USE_CM_FRAME
            if(particles.isOriginFrame()) {
                particles.calcCenterOfMass();
                particles.shiftToCenterOfMassFrame();
                for (int i=0; i<info.binarytree.getSize(); i++) {
                    auto& bin = info.binarytree[i];
                    bin.pos[0] -= particles.cm.pos[0];
                    bin.pos[1] -= particles.cm.pos[1];
                    bin.pos[2] -= particles.cm.pos[2];
                    bin.vel[0] -= particles.cm.vel[0];
                    bin.vel[1] -= particles.cm.vel[1];
                    bin.vel[2] -= particles.cm.vel[2];
                }
            }
            ASSERT(info.getBinaryTreeRoot().pos[0]*info.getBinaryTreeRoot().pos[0]<1e-10);
            ASSERT(info.getBinaryTreeRoot().vel[0]*info.getBinaryTreeRoot().vel[0]<1e-10);
#endif

#ifdef AR_SLOWDOWN_TREE
//#ifdef USE_CM_FRAME
//            auto& bin_root = info.getBinaryTreeRoot();
//            if (bin_root.isOriginFrame()) bin_root.shiftToCenterOfMassFrame();
//#endif
            for (int i=0; i<info.binarytree.getSize(); i++) 
                info.binarytree[i].slowdown.initialSlowDownReference(manager->slowdown_pert_ratio_ref, manager->slowdown_timescale_max);

            // slowdown initialization (tree was just built — no rebuild needed)
            calcBinaryTreeSlowDown();
            auto& bin_root = info.getBinaryTreeRoot();
            bin_root.stableCheckIter(bin_root, 10000 * bin_root.period);
            applyStableCheckAndSlowDown(true);

#endif // END AR_SLOWDOWN_TREE

#ifdef AR_G_FUNC
            // resolve the active g-function state from the user option (unified template)
            if (g_func == 2) {
#ifdef AR_G_FUNC_BTLOGH
                // BTLogH has no auto-switch (CLI rejects option 2); fall back to fixed-on
                g_func_on = true;
#else
                auto& bin_root = info.getBinaryTreeRoot();
                g_func_on = checkGFuncCriterionIter(bin_root);
#endif
#ifdef AR_DEBUG_PRINT
                std::cerr << "g_func init: option " << g_func
                          << " active " << g_func_on << std::endl;
#endif
            }
            else g_func_on = (g_func == 1);
#endif

#ifdef AR_TTL
            calcAccPotAndGTKickInv();

            // initially gt_drift 
            gt_drift_inv_ = gt_kick_inv_;

#else
            calcAccPotAndGTKickInv();
#endif

            // calculate kinetic energy
            calcEKin();

            etot_ref_ = ekin_ + epot_;

#ifdef AR_SLOWDOWN_TREE
            etot_sd_ref_ = ekin_sd_ + epot_sd_;

            Float de_sd = etot_sd_ref_ - etot_ref_;

            // add slowdown change to the global slowdown energy
            de_sd_change_cum_ += de_sd;
            dH_sd_change_cum_ = 0.0;
#endif

            // (plan item 5 fix, 2026-10-22) first ds estimation, restoring the
            // documented creation sequence (generateBinaryTree -> slowdown
            // init -> ... -> calcDsAndStepOption; the call had drifted to the
            // driver call sites). Runs on the freshly synced, consistent tree
            // built above, so the ungated estimate is safe. Also covers group
            // slot reuse: a newly formed group occupying a recycled slot must
            // not inherit the PREVIOUS group's info.ds now that the H4
            // per-block estimate is removed (and a fresh 0.0 would trip
            // ASSERT(_ds>0) on the first step).
#ifdef AR_G_FUNC
            info.calcDsAndStepOption(manager->step.getOrder(),
                                     manager->interaction.gravitational_constant,
                                     manager->ds_scale, g_func_on);
#else
            info.calcDsAndStepOption(manager->step.getOrder(),
                                     manager->interaction.gravitational_constant,
                                     manager->ds_scale);
#endif
        }

#ifdef AR_MULTI_STEP
        //! integration with KDKDK
        void integrateMultiStepChin4th(const Float _ds, 
#ifndef USE_CM_FRAME
                                       const Float* _vel_up,
                                       const Float* _vel_sd_up, 
#endif
                                       const Float _inv_nest_sd_up,
                                       AR::BinaryTree<Tparticle>& _bin) {
            ASSERT(checkParams());
            ASSERT(!particles.isModified());
            ASSERT(_ds>0);
#ifdef USE_CM_FRAME
            ASSERT(!_bin.isOriginFrame());
#else
            ASSERT(!particles.isOriginFrame());
#endif

            // Kick 1/6
            calcAccPot(_bin);

            Float dt_kick = _ds/6.0*gt_kick_inv_;
            
            kickVelIter(_bin, 0.5*dt_kick);
#ifdef AR_TTL   
            // kick total energy and inverse time transformation factor for drift
            kickEtotAndGTDriftTreeIter(dt_kick, _vel_up, _vel_sd_up, _inv_nest_sd_up, _bin);
#else
            // kick total energy
            kickEtotIter(dt_kick);
#endif
            kickVelIter(_bin, 0.5*dt_kick);
            
            // Drift 1/2
            Float dt_drift = 0.5*_ds*gt_drift_inv_;
#ifdef USE_CM_FRAME
            driftPosTreeIter(_dt, _inv_nest_sd_up, _bin);
#else
            driftPosTreeIter(_dt, _vel_sd_up, _inv_nest_sd_up, _bin);
#endif

            // Kick 4/6 with Grad
            calcAccPot();
            calcGrad();
            kickVelIter(_bin, 4.0*dt_kick);

            // Drift 1/2
            Float dt_drift = 0.5*_ds*gt_drift_inv_;
#ifdef USE_CM_FRAME
            driftPosTreeIter(_dt, _inv_nest_sd_up, _bin);
#else
            driftPosTreeIter(_dt, _vel_sd_up, _inv_nest_sd_up, _bin);
#endif
        }

        //! integration for one step
        /*!
          @param[in] _ds: step size
          @param[out] _time_table: for high order symplectic integration, store the substep integrated (real) time, used for estimate the step for time synchronization, size should be consistent with step.getCDPairSize().
        */
        void integrateOneStepAR(const Float _ds, 
#ifndef USE_CM_FRAME
                                const Float* _vel_up,
                                const Float* _vel_sd_up, 
#endif
                                const Float _inv_nest_sd_up,
                                AR::BinaryTree<Tparticle>& _bin,
                                Float _time_table[]) {
            ASSERT(checkParams());

            ASSERT(!particles.isModified());
            ASSERT(_ds>0);

            // symplectic step coefficent group n_particleber
            const int nloop = manager->step.getCDPairSize();

            for (int i=0; i<nloop; i++) {
                // step for drift
                Float ds_drift = manager->step.getCK(i)*_ds;

                // inverse time transformation factor for drift
#ifdef AR_TTL
                Float gt_drift_inv = gt_drift_inv_;
#else 
#ifdef AR_SLOWDOWN_TREE
                Float gt_drift_inv = manager->interaction.calcGTDriftInv(ekin_sd_-etot_sd_ref_); // pt = -etot
#else
                Float gt_drift_inv = manager->interaction.calcGTDriftInv(ekin_-etot_ref_); // pt = -etot
#endif
#endif

                // drift
                Float dt_drift = ds_drift/gt_drift_inv;

                // drift time and postion
                driftTimeAndPos(dt_drift);
                _time_table[i] = time_;

                // step for kick
                Float ds_kick = manager->step.getDK(i)*_ds;

                //! calc force, potential and inverse time transformation factor for kick
                calcAccPotAndGTKickInv();
                Float gt_kick_inv = gt_kick_inv_;

                // time step for kick
                Float dt_kick = ds_kick/gt_kick_inv;

                // kick half step for velocity
                kickVel(0.5*dt_kick);

#ifdef AR_TTL   
                // kick total energy and inverse time transformation factor for drift
                kickEtotAndGTDrift(dt_kick);
#else
                // kick total energy 
                kickEtot(dt_kick);
#endif
                // kick half step for velocity
                kickVel(0.5*dt_kick);

                // calculate kinetic energy
                calcEKin();
            }
        }

#endif // END AR_MULTI_STEP

#ifdef AR_ECC_AUTO_STEP
        //! (ecc-auto-step, docs/ecc-auto-step_notes.md; formerly peri-guard) subdivision factor for the coming step
        /*! Returns manager->ecc_auto_step when any LEAF binary node's orbit phase
          is inside the pericenter corridor: bound orbit, ecc in (ecc_auto_step_e,1),
          and eccentric anomaly within ecc_auto_step_de of periapsis, i.e.
          cosE = (1 - r/semi)/ecc > cos(ecc_auto_step_de) — the same anomaly convention
          as COMM::Binary::calcEccAnomaly. The phase gate is e-blind:
          the gated fraction of each orbit is ~2*dE/(2*pi) independent of ecc, unlike
          an r/q radius gate whose corridor covers the whole orbit once
          rfactor*(1-e) ~ 2 (the v1 failure mode, measured 4.8x wall on the KL window).
          Orbit elements come from the canonical static COMM::Binary::particleToSemiEcc
          (single source of truth with the rest of SDAR) through a SCRATCH object —
          deliberately NOT bini.calcSemiEccPeriod()/updateBinarySemiEccPeriodIter(),
          which write the node fields (semi/ecc/period/stab_check_time): the guard must
          stay read-only w.r.t. the tree, both to avoid disturbing the slowdown
          machinery between syncs and because the iter updater is stab_check_time-gated
          (stale elements). A leaf's two members share the same reference frame
          (own-CM frame in USE_CM_FRAME builds, group frame otherwise), so the relative
          position/velocity are frame-consistent.
          Internal nodes are skipped (v1 scope); unbound leaves are skipped (hyperbolic
          branch has its own clamp).
          \return subdivision factor (>=1)
        */
        int calcEccAutoStepNSub() {
            const int nsub = manager->ecc_auto_step;
            if (nsub<=1) return 1;
            const Float ecc_min = manager->ecc_auto_step_e;
            const Float dE_cos = cos(manager->ecc_auto_step_de);
            const Float G = manager->interaction.gravitational_constant;
            COMM::Binary orb; // scratch orbit element holder (no tree side effects)
            for (int i=0; i<info.binarytree.getSize(); i++) {
                auto& bini = info.binarytree[i];
                // leaves only: both members are particles (v1 scope)
                if (bini.isMemberTree(0)||bini.isMemberTree(1)) continue;
                Tparticle* p1 = bini.getMember(0);
                Tparticle* p2 = bini.getMember(1);
                if (p1->mass + p2->mass <= Float(0.0)) continue;
                Float rv; // r dot v (not needed by the gate, output of the shared calc)
                // canonical SDAR two-body element computation (Binary::particleToSemiEcc)
                COMM::Binary::particleToSemiEcc(orb.semi, orb.ecc, orb.r, rv, *p1, *p2, G);
                if (orb.semi<=Float(0.0) || orb.ecc<ecc_min || orb.ecc>=Float(1.0)) continue;
                // phase gate: eccentric anomaly within dE of periapsis
                const Float cosE = (Float(1.0) - orb.r/orb.semi)/orb.ecc;
                if (cosE > dE_cos) {
#ifdef AR_ECC_AUTO_STEP_DIAG
                    // TEMP-DIAG: gate firing log (time, ecc, r, semi)
                    static long long nfire = 0;
                    if (nfire%50==0)
                        std::cerr<<"[ecc-auto-step] fire "<<nfire<<" t="<<time_<<" ecc="<<orb.ecc<<" r="<<orb.r<<" a="<<orb.semi<<std::endl;
                    nfire++;
#endif
                    return nsub;
                }
            }
            return 1;
        }

        //! (ecc-auto-step) one step with pericenter step subdivision — BTLogH builds only
        /*! Called ONLY when eligible: the call sites (integrateToTime and the sample
          step loops) select it when ecc_auto_step>1, the group runs the BTLogH product g
          (g_func_on) and the step is neither a time-sync landing nor boundary-truncated;
          every other step of every method goes directly to integrateOneStep.
          When a leaf pericenter approach falls inside this step's SPAN, the step
          is integrated as nsub identical substeps of ds/nsub.
          v3 (2026-11-10, user proposal) SYMMETRIC-SPAN gating: v1 decided from the
          START state only, which breaks the time-reversal symmetry of the step-size
          SEQUENCE (the backward trajectory would gate a different step set) —
          measured as quasi-linear quiet-phase error growth (quad.bklogh.pgq.*;
          NOTES 2026-11-10(n)). v3 predicts with one plain trial step and applies
          the endpoint-symmetric criterion inside(start) OR inside(end); when the
          span qualifies only via the endpoint, the trial is rolled back with the
          controller backup (backupIntData/restoreIntData) and redone subdivided.
          With the corridor (2*dE ~ 0.6 rad in eccentric anomaly) much wider than
          one step's E advance, endpoint-OR == span-intersects-corridor, and the
          gated step set is shared by both time directions (residual asymmetry
          only for the corridor-edge sliver, second order in the gated-vs-plain
          step difference). Wall cost: plain steps are their own trial (kept);
          only corridor-ENTRY steps pay trial + redo.
        */
        void integrateOneStepEccAutoStep(const Float _ds, Float _time_table[]) {
            // fast path: start state already inside the corridor -> gate now
            // (the OR criterion fires from either endpoint; same as v1 here)
            if (calcEccAutoStepNSub()>1) {
                const Float ds_guard = _ds/manager->ecc_auto_step;
                for (int ig=0; ig<manager->ecc_auto_step; ig++) integrateOneStep(ds_guard, _time_table);
                return;
            }
            // start outside: trial plain step, then test the endpoint
            // (completes inside(start) OR inside(end))
            const int bk_size_v3 = getBackupDataSize();
            Float backup_v3[bk_size_v3];
            const int bk_written_v3 = backupIntData(backup_v3);
            ASSERT(bk_written_v3 == bk_size_v3);
            (void)bk_written_v3;
            integrateOneStep(_ds, _time_table);
            if (calcEccAutoStepNSub()>1) {
                // span entered the corridor: roll back the trial, redo gated
                const int bk_read_v3 = restoreIntData(backup_v3);
                ASSERT(bk_read_v3 == bk_size_v3);
                (void)bk_read_v3;
                const Float ds_guard = _ds/manager->ecc_auto_step;
                for (int ig=0; ig<manager->ecc_auto_step; ig++) integrateOneStep(ds_guard, _time_table);
            }
        }
#endif // AR_ECC_AUTO_STEP

        //! integration for one step
        /*!
          @param[in] _ds: step size
          @param[out] _time_table: for high order symplectic integration, store the substep integrated (real) time, used for estimate the step for time synchronization, size should be consistent with step.getCDPairSize().
        */
        void integrateOneStep(const Float _ds, Float _time_table[]) {
            ASSERT(checkParams());

            ASSERT(!particles.isModified());
            ASSERT(_ds>0);

#ifdef SDAR_TIME_MEASURE
            // profile
            profile.prof_int.start();
#endif

            // symplectic step coefficent group n_particleber
            const int nloop = manager->step.getCDPairSize();

            for (int i=0; i<nloop; i++) {
                // step for drift
                Float ds_drift = manager->step.getCK(i)*_ds;

                // inverse time transformation factor for drift
#ifdef AR_TTL
                Float gt_drift_inv = gt_drift_inv_;
#else 
#ifdef AR_SLOWDOWN_TREE
                Float gt_drift_inv = manager->interaction.calcGTDriftInv(ekin_sd_-etot_sd_ref_); // pt = -etot
#else
                Float gt_drift_inv = manager->interaction.calcGTDriftInv(ekin_-etot_ref_); // pt = -etot
#endif
#endif

                // drift
                Float dt_drift = ds_drift/gt_drift_inv;

                // drift time and postion
                driftTimeAndPos(dt_drift);
                _time_table[i] = time_;

                // step for kick
                Float ds_kick = manager->step.getDK(i)*_ds;

                //! calc force, potential and inverse time transformation factor for kick
                calcAccPotAndGTKickInv();
                Float gt_kick_inv = gt_kick_inv_;

                // time step for kick
                Float dt_kick = ds_kick/gt_kick_inv;

                // kick half step for velocity
                kickVel(0.5*dt_kick);

#ifdef AR_TTL   
                // kick total energy and inverse time transformation factor for drift
                kickEtotAndGTDrift(dt_kick);
#else
                // kick total energy 
                kickEtot(dt_kick);
#endif
                // kick half step for velocity
                kickVel(0.5*dt_kick);

                // calculate kinetic energy
                calcEKin();
            }

#ifdef SDAR_TIME_MEASURE
            // profile
            profile.prof_int.end();            
#endif
        }

        //! integration for two body one step
        /*! For two-body problem the calculation can be much symplified to improve performance. 
          Besides, the slow-down factor calculation is embedded in the Drift (for time) and Kick (for perturbation). 
          @param[in] _ds: step size
          @param[out] _time_table: for high order symplectic integration, store the substep integrated (real) time, used for estimate the step for time synchronization, size should be consistent with step.getCDPairSize().         
        */
        void integrateTwoOneStep(const Float _ds, Float _time_table[]) {
            ASSERT(checkParams());
#ifdef SDAR_TIME_MEASURE
            // profile
            profile.prof_int.start();
#endif

            ASSERT(!particles.isModified());
            ASSERT(_ds>0);

            // symplectic step coefficent group number
            const int nloop = manager->step.getCDPairSize();
            
            const int n_particle = particles.getSize();
            ASSERT(n_particle==2);

#ifdef AR_SLOWDOWN_TREE
            const Float kappa_inv = 1.0/info.getBinaryTreeRoot().slowdown.getSlowDownFactor();
#endif

#ifdef USE_CM_FRAME
            const Float pos_offset[3] = {0.0, 0.0, 0.0};
#else
            Float* pos_offset = NULL;
#endif

            Tparticle* particle_data = particles.getDataAddress();
            Float mass1 = particle_data[0].mass;
            auto& pos1 = particle_data[0].pos;
            auto& vel1 = particle_data[0].vel;

            Float mass2 = particle_data[1].mass;
            auto& pos2 = particle_data[1].pos;
            auto& vel2 = particle_data[1].vel;

            Force* force_data = force_.getDataAddress();
            Float* acc1 = force_data[0].acc_in;
            Float* pert1= force_data[0].acc_pert;

            Float* acc2 = force_data[1].acc_in;
            Float* pert2= force_data[1].acc_pert;
#ifdef AR_TTL
            Float* gtgrad1 = force_data[0].gtgrad;
            Float* gtgrad2 = force_data[1].gtgrad;
#endif

#ifdef AR_DEBUG_PRINT_DKD
            std::cout<<"K "<<time_<<" "
                     <<pos2[0]-pos1[0]<<" "<<pos2[1]-pos1[1]<<" "<<pos2[2]-pos1[2]<<" "
                     <<vel2[0]-vel1[0]<<" "<<vel2[1]-vel1[1]<<" "<<vel2[2]-vel1[2]<<" "
                     <<ekin_<<" "<<epot_<<" "<<etot_ref_<<std::endl;
#endif

#ifdef AR_KDK_PERT
            // inverse time transformation factor for drift
#ifdef AR_TTL
            Float gt_inv = gt_drift_inv_;
#else 
#ifdef AR_SLOWDOWN_TREE
            Float gt_inv = manager->interaction.calcGTDriftInv(ekin_sd_-etot_sd_ref_); // pt = -etot_sd
#else
            Float gt_inv = manager->interaction.calcGTDriftInv(ekin_-etot_ref_); // pt = -etot
#endif
#endif
            // add first perturbation kick, note no need to divide kappa_inv, 
            // since gt_inv already include kappa
            Float ds = manager->step.getHalfK(0)*_ds;
            Float dt = ds/gt_inv;

            // pertuber force kick
            // manager->interaction.calcAccPert(force_data, particle_data, n_particle, particles.cm, perturber, time_);
            vel1[0] += dt * pert1[0];
            vel1[1] += dt * pert1[1];
            vel1[2] += dt * pert1[2];
            vel2[0] += dt * pert2[0];
            vel2[1] += dt * pert2[1];
            vel2[2] += dt * pert2[2];

            // kick total energy and time transformation factor for drift
            /*etot_ref_ += dt * (mass1* (vel1[0] * pert1[0] + 
                                       vel1[1] * pert1[1] + 
                                       vel1[2] * pert1[2]) +
                               mass2* (vel2[0] * pert2[0] + 
                                       vel2[1] * pert2[1] + 
                                       vel2[2] * pert2[2]));
                                       */
            Float ekin_new = 0.5 * (mass1 * (vel1[0]*vel1[0]+vel1[1]*vel1[1]+vel1[2]*vel1[2]) +
                                    mass2 * (vel2[0]*vel2[0]+vel2[1]*vel2[1]+vel2[2]*vel2[2]));
            etot_ref_ += ekin_new - ekin_;
            ekin_ = ekin_new;
#ifdef AR_SLOWDOWN_TREE
            etot_sd_ref_ = etot_ref_ * kappa_inv;
#endif

            // DKD loop
            for (int i=0; i<nloop-1; i++) {
                // first drift
                ds = manager->step.getHalfK(i)*_ds;

                // drift
                dt = ds/gt_inv;
                ASSERT(!ISNAN(dt));
                
                // drift time 
                time_ += dt;

                // update real time
                _time_table[i] = time_;

#ifdef AR_SLOWDOWN_TREE
                dt *= kappa_inv;
#endif
                // drift position
                pos1[0] += dt * vel1[0];
                pos1[1] += dt * vel1[1];
                pos1[2] += dt * vel1[2];

                pos2[0] += dt * vel2[0];
                pos2[1] += dt * vel2[1];
                pos2[2] += dt * vel2[2];

                // step for kick
                ds = manager->step.getDK(i)*_ds;

                gt_inv = manager->interaction.calcInnerAccPotAndGTKickInvTwo(force_data[0], force_data[1], epot_, particle_data[0], particle_data[1], pos_offset);

                ASSERT(!ISNAN(epot_));

                // kick half step for velocity
                Float dvel1[3], dvel2[3];

                dt = 0.5*ds/gt_inv;

                dvel1[0] = dt * acc1[0];
                dvel1[1] = dt * acc1[1];
                dvel1[2] = dt * acc1[2];

                dvel2[0] = dt * acc2[0];
                dvel2[1] = dt * acc2[1];
                dvel2[2] = dt * acc2[2];

                vel1[0] += dvel1[0];
                vel1[1] += dvel1[1];
                vel1[2] += dvel1[2];

                vel2[0] += dvel2[0];
                vel2[1] += dvel2[1];
                vel2[2] += dvel2[2];

#ifdef AR_TTL   

#ifdef AR_SLOWDOWN_TREE
                // back up gt_kick_inv
                gt_kick_inv_ = gt_inv*kappa_inv;
                // integrate gt_drift_inv
                Float dgt_drift_inv = 2.0*dt*kappa_inv* (vel1[0] * gtgrad1[0] +
                                                         vel1[1] * gtgrad1[1] +
                                                         vel1[2] * gtgrad1[2] +
                                                         vel2[0] * gtgrad2[0] +
                                                         vel2[1] * gtgrad2[1] +
                                                         vel2[2] * gtgrad2[2]);
                // no g-func branch: for two bodies the product g equals the
                // LogH sum (single pair), the drift evolution is identical
                gt_drift_inv_ += dgt_drift_inv;

#else // NO Slowdown
                // back up gt_kick_inv
                gt_kick_inv_ = gt_inv;
                // integrate gt_drift_inv
                gt_drift_inv_ +=  2.0*dt* (vel1[0] * gtgrad1[0] +
                                           vel1[1] * gtgrad1[1] +
                                           vel1[2] * gtgrad1[2] +
                                           vel2[0] * gtgrad2[0] +
                                           vel2[1] * gtgrad2[1] +
                                           vel2[2] * gtgrad2[2]);
#endif // END SLOWDOWN

#endif // AR_TTL

                // kick half step for velocity
                vel1[0] += dvel1[0];
                vel1[1] += dvel1[1];
                vel1[2] += dvel1[2];
                
                vel2[0] += dvel2[0];
                vel2[1] += dvel2[1];
                vel2[2] += dvel2[2];
                                                                                                                
                // calculate kinetic energy
                ekin_ = 0.5 * (mass1 * (vel1[0]*vel1[0]+vel1[1]*vel1[1]+vel1[2]*vel1[2]) +
                               mass2 * (vel2[0]*vel2[0]+vel2[1]*vel2[1]+vel2[2]*vel2[2]));

#ifdef AR_SLOWDOWN_TREE
                // make consistent slowdown inner energy 
                ekin_sd_ = ekin_*kappa_inv;
#endif

                // second drift
                ds = manager->step.getHalfK(i)*_ds;
                // inverse time transformation factor for drift
#ifdef AR_TTL
                gt_inv = gt_drift_inv_;
#else 
#ifdef AR_SLOWDOWN_TREE
                gt_inv = manager->interaction.calcGTDriftInv(ekin_sd_-etot_sd_ref_); // pt = -etot_sd
#else
                gt_inv = manager->interaction.calcGTDriftInv(ekin_-etot_ref_); // pt = -etot
#endif
#endif
                // drift
                dt = ds/gt_inv;
                ASSERT(!ISNAN(dt));
                
                // drift time 
                time_ += dt;

                // update real time
                _time_table[i+1] = time_;
#ifdef AR_SLOWDOWN_TREE
                dt *= kappa_inv;
#endif
                // drift position
                pos1[0] += dt * vel1[0];
                pos1[1] += dt * vel1[1];
                pos1[2] += dt * vel1[2];

                pos2[0] += dt * vel2[0];
                pos2[1] += dt * vel2[1];
                pos2[2] += dt * vel2[2];

                // pertuber force
                manager->interaction.calcAccPert(force_data, particle_data, n_particle, particles.cm, perturber, time_);
                
                ds = manager->step.getCK(i+1)*_ds;
                dt = ds/gt_inv;

                // kick velocity due to perturbartion
                vel1[0] += dt * pert1[0];
                vel1[1] += dt * pert1[1];
                vel1[2] += dt * pert1[2];
                vel2[0] += dt * pert2[0];
                vel2[1] += dt * pert2[1];
                vel2[2] += dt * pert2[2];

                // update kinetic energy
                ekin_new = 0.5 * (mass1 * (vel1[0]*vel1[0]+vel1[1]*vel1[1]+vel1[2]*vel1[2]) +
                                  mass2 * (vel2[0]*vel2[0]+vel2[1]*vel2[1]+vel2[2]*vel2[2]));                
                
                // kick total energy and time transformation factor for drift
                /*etot_ref_ += dt * (mass1* (vel1[0] * pert1[0] + 
                                          vel1[1] * pert1[1] + 
                                          vel1[2] * pert1[2]) +
                                   mass2* (vel2[0] * pert2[0] + 
                                          vel2[1] * pert2[1] + 
                                          vel2[2] * pert2[2]));
                                          */
                etot_ref_ += ekin_new - ekin_;
                ekin_ = ekin_new;
#ifdef AR_SLOWDOWN_TREE
                ekin_sd_ = ekin_*kappa_inv;
                etot_sd_ref_ = etot_ref_*kappa_inv;
#endif
            }
            
            // update potential and inverse time transformation factor for kick
            gt_inv = manager->interaction.calcInnerAccPotAndGTKickInvTwo(force_data[0], force_data[1], epot_, particle_data[0], particle_data[1], pos_offset);
#ifdef AR_SLOWDOWN_TREE
            epot_sd_ = epot_*kappa_inv;
            gt_kick_inv_ = gt_inv*kappa_inv;
#else
            gt_kick_inv_ = gt_inv;
#endif            

#else // NO AR_KDK_PERT
            for (int i=0; i<nloop; i++) {
                // step for drift
                Float ds = manager->step.getCK(i)*_ds;
                // inverse time transformation factor for drift
#ifdef AR_TTL
                Float gt_inv = gt_drift_inv_;
#else 
#ifdef AR_SLOWDOWN_TREE
                Float gt_inv = manager->interaction.calcGTDriftInv(ekin_sd_-etot_sd_ref_); // pt = -etot_sd
#else
                Float gt_inv = manager->interaction.calcGTDriftInv(ekin_-etot_ref_); // pt = -etot
#endif
#endif
                // drift
                Float dt = ds/gt_inv;
                ASSERT(!ISNAN(dt));
                
                // drift time 
                time_ += dt;

                // update real time
                _time_table[i] = time_;

#ifdef AR_SLOWDOWN_TREE
                dt *= kappa_inv;
#endif
                // drift position
                pos1[0] += dt * vel1[0];
                pos1[1] += dt * vel1[1];
                pos1[2] += dt * vel1[2];

                pos2[0] += dt * vel2[0];
                pos2[1] += dt * vel2[1];
                pos2[2] += dt * vel2[2];

                // step for kick
                ds = manager->step.getDK(i)*_ds;

                gt_inv = manager->interaction.calcInnerAccPotAndGTKickInvTwo(force_data[0], force_data[1], epot_, particle_data[0], particle_data[1], pos_offset);

                // pertuber force
                manager->interaction.calcAccPert(force_data, particle_data, n_particle, particles.cm, perturber, _time_table[i]);

                ASSERT(!ISNAN(epot_));

#ifdef AR_DEBUG_PRINT_DKD
                if (i>0)
                    std::cout<<"K "<<time_<<" "
                             <<pos2[0]-pos1[0]<<" "<<pos2[1]-pos1[1]<<" "<<pos2[2]-pos1[2]<<" "
                             <<vel2[0]-vel1[0]<<" "<<vel2[1]-vel1[1]<<" "<<vel2[2]-vel1[2]<<" "
                             <<ekin_<<" "<<epot_<<" "<<etot_ref_<<std::endl;
#endif

                // kick half step for velocity
                Float dvel1[3], dvel2[3];

#ifdef AR_SLOWDOWN_TREE
                // time step for kick
                gt_inv *= kappa_inv;

                dt = 0.5*ds/gt_inv;

                dvel1[0] = dt * (acc1[0]*kappa_inv + pert1[0]);
                dvel1[1] = dt * (acc1[1]*kappa_inv + pert1[1]);
                dvel1[2] = dt * (acc1[2]*kappa_inv + pert1[2]);

                dvel2[0] = dt * (acc2[0]*kappa_inv + pert2[0]);
                dvel2[1] = dt * (acc2[1]*kappa_inv + pert2[1]);
                dvel2[2] = dt * (acc2[2]*kappa_inv + pert2[2]);
#else
                dt = 0.5*ds/gt_inv;

                dvel1[0] = dt * (acc1[0] + pert1[0]);
                dvel1[1] = dt * (acc1[1] + pert1[1]);
                dvel1[2] = dt * (acc1[2] + pert1[2]);

                dvel2[0] = dt * (acc2[0] + pert2[0]);
                dvel2[1] = dt * (acc2[1] + pert2[1]);
                dvel2[2] = dt * (acc2[2] + pert2[2]);
#endif

                vel1[0] += dvel1[0];
                vel1[1] += dvel1[1];
                vel1[2] += dvel1[2];

                vel2[0] += dvel2[0];
                vel2[1] += dvel2[1];
                vel2[2] += dvel2[2];

#ifdef AR_DEBUG_PRINT_DKD
                std::cout<<"D "<<time_<<" "
                         <<pos2[0]-pos1[0]<<" "<<pos2[1]-pos1[1]<<" "<<pos2[2]-pos1[2]<<" "
                         <<vel2[0]-vel1[0]<<" "<<vel2[1]-vel1[1]<<" "<<vel2[2]-vel1[2]<<" "
                         <<ekin_<<" "<<epot_<<" "<<etot_ref_<<std::endl;
#endif

                // kick total energy and time transformation factor for drift
                etot_ref_ += 2.0*dt * (mass1* (vel1[0] * pert1[0] + 
                                               vel1[1] * pert1[1] + 
                                               vel1[2] * pert1[2]) +
                                       mass2* (vel2[0] * pert2[0] + 
                                               vel2[1] * pert2[1] + 
                                               vel2[2] * pert2[2]));

#ifdef AR_TTL   
                // back up gt_kick_inv
                gt_kick_inv_ = gt_inv;

#ifdef AR_SLOWDOWN_TREE
                etot_sd_ref_ = etot_ref_*kappa_inv;

                // integrate gt_drift_inv
                Float dgt_drift_inv = 2.0*dt*kappa_inv*kappa_inv* (vel1[0] * gtgrad1[0] +
                                                                   vel1[1] * gtgrad1[1] +
                                                                   vel1[2] * gtgrad1[2] +
                                                                   vel2[0] * gtgrad2[0] +
                                                                   vel2[1] * gtgrad2[1] +
                                                                   vel2[2] * gtgrad2[2]);
                // no g-func branch: for two bodies the product g equals the
                // LogH sum (single pair), the drift evolution is identical
                gt_drift_inv_ += dgt_drift_inv;

#else // NO Slowdown
                // integrate gt_drift_inv
                gt_drift_inv_ +=  2.0*dt* (vel1[0] * gtgrad1[0] +
                                           vel1[1] * gtgrad1[1] +
                                           vel1[2] * gtgrad1[2] +
                                           vel2[0] * gtgrad2[0] +
                                           vel2[1] * gtgrad2[1] +
                                           vel2[2] * gtgrad2[2]);
#endif // END SLOWDOWN

#endif // AR_TTL

                // kick half step for velocity
                vel1[0] += dvel1[0];
                vel1[1] += dvel1[1];
                vel1[2] += dvel1[2];
                
                vel2[0] += dvel2[0];
                vel2[1] += dvel2[1];
                vel2[2] += dvel2[2];
                                                                                                                
                // calculate kinetic energy
                ekin_ = 0.5 * (mass1 * (vel1[0]*vel1[0]+vel1[1]*vel1[1]+vel1[2]*vel1[2]) +
                               mass2 * (vel2[0]*vel2[0]+vel2[1]*vel2[1]+vel2[2]*vel2[2]));

#ifdef AR_SLOWDOWN_TREE
                // make consistent slowdown inner energy 
                ekin_sd_ = ekin_*kappa_inv;
#endif
            }
#ifdef AR_SLOWDOWN_TREE
            epot_sd_ = epot_*kappa_inv;
#endif            

#endif // END AR_KDK_PERT`  

#ifdef SDAR_TIME_MEASURE
            // profile
            profile.prof_int.end();
#endif
        }
        
        // Integrate the system to a given time
        /*!
          @param[in] _time_end: the expected finishing time without offset
          \return binary tree of the pair which triggers interruption condition
         */
        InterruptBinary<Tparticle> integrateToTime(const Float _time_end) {
            ASSERT(checkParams());

#ifdef SDAR_TIME_MEASURE
            // profile            
            profile.prof_tot.start();
#endif

            // real full time step
            const Float dt_full = _time_end - time_;

            // time error
            // time_error_max is an absolute tolerance. Once |time| becomes large it can drop
            // below the machine round-off (e.g. time_error_max=2.8e-14 at time ~256, where
            // 1 ulp = 5.7e-14). Then the finish window [_time_end-time_error, _time_end+time_error]
            // collapses to a single representable value (or even an empty range after rounding),
            // the time synchronization can never converge, and dt may stay 0 (infinite loop).
            // Clamp the effective time error to a few ulps of |_time_end| so the window always
            // contains representable time values.
            const Float time_error = std::max(manager->time_error_max,
                Float(4.0)*std::numeric_limits<Float>::epsilon()*std::max(abs(_time_end), Float(1.0)));

            // energy error limit
            const Float energy_error_rel_max = manager->energy_error_relative_max;
            // expect energy_error using half step if energy_error_rel_max reached
            //const Float energy_error_rel_max_half_step = energy_error_rel_max * manager->step.calcErrorRatioFromStepModifyFactor(0.5);
            //const Float dt_min = manager->time_step_min;

            // backup data size
            const int bk_data_size = getBackupDataSize();
            
            Float backup_data[bk_data_size]; // for backup particle data
#ifdef AR_DEBUG_DUMP
            Float backup_data_init[bk_data_size]; // for backup initial data
#endif
            bool backup_flag=true; // flag for backup or restore

#ifdef AR_SLOWDOWN_TREE
            syncTreeSlowDownAndDs(true, true);
#endif

            // reset binary stab_check_time (after possible tree rebuild)
            for (int i=0; i<info.binarytree.getSize(); i++)
                info.binarytree[i].stab_check_time = time_;

            // time table
            const int cd_pair_size = manager->step.getCDPairSize();
            Float time_table[cd_pair_size]; // for storing sub-integrated time 

            // two switch step control
            Float ds[2] = {info.ds,info.ds}; // step with a buffer
            Float ds_init   = info.ds;  //backup initial step
            int   ds_switch=0;   // 0 or 1

            // reduce ds control, the maximum level
            const int n_reduce_level_max=10;

            // ds manager
            struct DsBackupManager{
                Float ds_backup[n_reduce_level_max+1];
                int n_step_wait_recover_ds[n_reduce_level_max+1];
                int n_reduce_level; 

                DsBackupManager(const Float _ds) { initial(_ds), n_reduce_level = -1; }

                void initial(const Float _ds) {
                    for (int i=0; i<n_reduce_level_max; i++) {
                        ds_backup[i] = _ds;
                        n_step_wait_recover_ds[i] = 0;
                    }
                }

                // shift backup by one level, if successful, return true
                bool shiftReduceLevel() {
                    if (n_reduce_level>0) {
                        for (int i=0; i<n_reduce_level-1; i++) {
                            ds_backup[i] =ds_backup[i+1];
                            n_step_wait_recover_ds[i] = n_step_wait_recover_ds[i+1];
                        }
                        n_reduce_level--;
                        return true;
                    }
                    return false;
                }

                // record ds to backup
                void backup(const Float _ds, const Float _modify_factor) {
                    //if (n_reduce_level==n_reduce_level_max) shiftReduceLevel();  // not converse sometimes, becomes infinite small steps
                    if (n_reduce_level==n_reduce_level_max) 
                        n_step_wait_recover_ds[n_reduce_level] += 2*to_int(1.0/_modify_factor);
                    else {
                        n_reduce_level++;
                        ds_backup[n_reduce_level] = _ds;
                        n_step_wait_recover_ds[n_reduce_level] = 2*to_int(1.0/_modify_factor);
                    }
                }

                // count step (return false) and recover ds if necessary (return true)
                bool countAndRecover(Float &_ds, Float &_modify_factor, const bool _recover_flag) {
                    if (n_reduce_level>=0) {
                        if (n_step_wait_recover_ds[n_reduce_level] ==0) {
                            if (_recover_flag) {
                                _modify_factor = ds_backup[n_reduce_level]/_ds;
                                _ds = ds_backup[n_reduce_level];
                                n_step_wait_recover_ds[n_reduce_level] = -1;
                                n_reduce_level--;
                                return true;
                            }
                        }
                        else {
                            n_step_wait_recover_ds[n_reduce_level]--;
                            return false;
                        }
                    }
                    return false;
                }

            } ds_backup(info.ds);

            int reduce_ds_count=0; // number of reduce ds (ignore first few steps)
            Float step_modify_factor=1.0; // step modify factor 
            Float previous_step_modify_factor=1.0; // step modify factor 
            Float previous_error_ratio=-1; // previous error ratio when ds is reduced
            bool previous_is_restore=false; // previous step is reduced or not

            // time end control
            int n_step_end=0;  // number of steps integrated to reach the time end for one during the time sychronization sub steps
            bool time_end_flag=false; // indicate whether time reach the end

            // step count
            long long unsigned int step_count=0; // integration step 
            long long unsigned int step_count_tsyn=0; // time synchronization step

            // interrupted binary recorder
            InterruptBinary<Tparticle> bin_interrupt;
            bin_interrupt.time_now=time_ + info.time_offset;
            bin_interrupt.time_end=_time_end + info.time_offset;
            InterruptBinary<Tparticle> bin_interrupt_return = bin_interrupt;
            
            // particle data
            const int n_particle = particles.getSize();

            /* This must suppress since after findslowdowninner, slowdown inner is reset to 1.0, recalculate ekin_sdi give completely wrong value for energy correction for slowdown change later
#ifdef AR_DEBUG
            Float ekin_check = ekin_;
            calcEKin();
            ASSERT(abs(ekin_check-ekin_)<1e-10);
            ekin_ = ekin_check;
#endif
            */

            // warning print flag
            bool warning_print_once=true;

#ifdef AR_DEBUG_DUMP
            // back up initial data
            backupIntData(backup_data_init);
#endif
      
#ifdef AR_KDK_PERT
            manager->interaction.calcAccPert(force_.getDataAddress(), particles.getDataAddress(), n_particle, particles.cm, perturber, time_);            
#endif

            // (2026-10-21) Physical-error gate for sd-gauge repairs
            // (user-directed): a repair (ds-floor degenerate trigger or the
            // structural-NaN rebase) discards the accumulated sd-bookkeeping
            // residual R; acceptable only while the PHYSICAL energy error is
            // within tolerance. |R| is compared against the physical scale
            // max(|ekin_|,|epot_|) (never degenerate, unlike the
            // kappa-collapsed |epot_sd|); over energy_error_rel_max this is
            // real error accumulation, not a parametrization event: dump the
            // state for replay (ASSERT-style) and abort. Measured context:
            // healthy runs sit >=1e6x from a flip (bookfix/gauge_*.log
            // step scans); the pre-fix natural cases had |R|/|E|~1e-4 and
            // would abort here.
            auto abortSdGaugeRepair = [&](const char* _site, const Float _R) {
                const Float rel_phys = fabs(_R)
                    / std::max(fabs(ekin_), fabs(epot_));
                std::cerr<<"Error! sd-gauge repair rejected ("<<_site
                         <<"): physical energy error |R|/max(|Ekin|,|Epot|) = "<<rel_phys
                         <<" > "<<energy_error_rel_max
                         <<" (R = "<<_R<<", Ekin = "<<ekin_<<", Epot = "<<epot_
                         <<") at time "<<time_<<std::endl;
                printColumnTitleAscii(std::cerr,20,info.binarytree.getSize());
                std::cerr<<std::endl;
                printColumnAscii(std::cerr,20,info.binarytree.getSize());
                std::cerr<<std::endl;
#ifdef AR_DEBUG_DUMP
                {
                    std::string dump_name = "dump_sd_gauge_repair_rejected_ar_n"
                        + std::to_string(particles.getSize());
                    DATADUMP(dump_name.c_str());
                }
#endif
                abort();
            };

            // integration loop
            while(true) {
                // backup data
                bool binary_update_flag=false;
                auto& bin_root = info.getBinaryTreeRoot();
                auto& G = manager->interaction.gravitational_constant;
                
                if(backup_flag) {
                    // check interrupt condiction, ensure that time end not reach
                    if (manager->interaction.interrupt_detection_option>0 && !time_end_flag) {
                        bin_interrupt.time_now = time_ + info.time_offset;
                        bin_interrupt.time_end = _time_end + info.time_offset;
                        // calc perturbation energy
                        //Float epert=0.0;
                        //for (int i=0; i<n_particle; i++) {
                        //    epert += force_[i].pot_pert*particles[i].mass;
                        //}
                        manager->interaction.modifyAndInterruptIter(bin_interrupt, bin_root);
                        //InterruptBinary<Tparticle>* bin_intr_ptr = &bin_interrupt;
                        //bin_intr_ptr = bin_root.processRootIter(bin_intr_ptr, Tmethod::modifyAndInterruptIter);
                        ASSERT(bin_interrupt.checkParams());
                        if (bin_interrupt.status!=InterruptStatus::none) {
                            if (manager->interaction.interrupt_detection_option==2) {

                                // return the first one of detection
                                if (bin_interrupt_return.status == InterruptStatus::none) 
                                    bin_interrupt_return = bin_interrupt;
                            }
                            else {
                                // check whether destroy appears (all masses becomes zero)
                                if (bin_interrupt.status==InterruptStatus::destroy) {
                                    // all particles become zero masses
#ifdef AR_DEBUG
                                    for (int j=0; j<n_particle; j++) {
                                        ASSERT(particles[j].mass==0.0);
                                    }
#endif
                                    de_change_interrupt_ -= etot_ref_;
                                    dH_change_interrupt_ -= getH();
                                    ekin_ = epot_ = etot_ref_ = 0.0;
#ifdef AR_SLOWDOWN_TREE
                                    de_sd_change_cum_ -= etot_sd_ref_;
                                    dH_sd_change_interrupt_ -= getHSlowDown();
                                    ekin_sd_ = epot_sd_ = etot_sd_ref_ = 0.0;
#endif                                    
#ifdef AR_DEBUG_PRINT
                                    std::cerr<<"Interrupt condition triggered! Destroy";
                                    std::cerr<<" Time: "<<time_;
                                    auto bin_adr = bin_interrupt.getBinaryTreeAddress();
                                    bin_adr->printColumnTitleOrbitAscii(std::cerr,16);
                                    std::cerr<<std::endl;
                                    bin_adr->printColumnOrbitAscii(std::cerr,16);
                                    std::cerr<<std::endl;
                                    //Tparticle::printColumnTitleAscii(std::cerr,16);
                                    //std::cerr<<std::endl;
                                    //for (int j=0; j<2; j++) {
                                    //    bin_adr->getMember(j)->printColumnAscii(std::cerr,16);
                                    //    std::cerr<<std::endl;
                                    //}
#endif

                                    // set binary tree mass to zero
                                    setBinaryCMZeroIter(bin_root);

                                    // cumulative step count 
                                    profile.step_count = step_count;
                                    profile.step_count_tsyn = step_count_tsyn;
                                    profile.step_count_sum += step_count;
                                    profile.step_count_tsyn_sum += step_count_tsyn;

                                    Float dt = _time_end - time_;
                                    time_ += dt;

#ifdef SDAR_TIME_MEASURE
                                    profile.prof_tot.end();
#endif
                                    return bin_interrupt;
                                }

                                Float ekin_bk = ekin_;
                                Float epot_bk = epot_;
                                Float H_bk = getH();

#ifdef AR_DEBUG_PRINT
                                std::cerr<<"Interrupt condition triggered!";
                                std::cerr<<" Time: "<<time_;
                                {
                                    auto bin_adr = bin_interrupt.getBinaryTreeAddress();
                                    bin_adr->printColumnTitleOrbitAscii(std::cerr,16);
                                    std::cerr<<std::endl;
                                    bin_adr->printColumnOrbitAscii(std::cerr,16);
                                    std::cerr<<std::endl;
                                }
#endif

                                binary_update_flag = true;

#ifdef AR_SLOWDOWN_TREE
                                // tree rebuild + slowdown + forces + g_func + ds (handles interrupt energy too)
                                syncTreeSlowDownAndDs(true, true, true);
#else
                                info.generateBinaryTree(particles, G);
#if defined(AR_G_FUNC) && !defined(AR_G_FUNC_BTLOGH)
                                if (g_func == 2) {
                                    auto& bin_root = info.getBinaryTreeRoot();
                                    g_func_on = checkGFuncCriterionIter(bin_root);
                                }
#endif
#ifdef AR_TTL
                                Float gt_kick_inv_bk = gt_kick_inv_;
                                calcAccPotAndGTKickInv();
                                Float d_gt_kick_inv = gt_kick_inv_ - gt_kick_inv_bk;
                                if (fabs(d_gt_kick_inv) / std::max(fabs(gt_kick_inv_bk), fabs(gt_kick_inv_)) > 1e-3)
                                    gt_drift_inv_ = gt_kick_inv_;
                                else
                                    gt_drift_inv_ += d_gt_kick_inv;
#else
                                calcAccPotAndGTKickInv();
#endif
                                calcEKin();
#endif

                                // non-slowdown interrupt energy accounting
                                Float de = (ekin_ + epot_) - (ekin_bk + epot_bk);
                                etot_ref_ += de;
                                de_change_interrupt_ += de;
                                dH_change_interrupt_ += getH() - H_bk;

                                // change fix step option to make safety if energy change is large
                                //info.fix_step_option=FixStepOption::none;
                                
                                // if time_end flag set, reset it to be safety
                                //time_end_flag = false;

                                // check merger case
                                if (bin_interrupt.status==InterruptStatus::merge) {
                                    // count particle having mass
                                    int count_mass=0;
                                    int index_mass_last=-1;
                                    for (int j=0; j<n_particle; j++) {
                                        if (particles[j].mass>0.0) {
                                            count_mass++;
                                            index_mass_last=j;
                                        }
                                    }
                                    // only one particle has mass, drift directly
                                    if (count_mass==1) {
                                        ASSERT(index_mass_last<n_particle&&index_mass_last>=0);
                                        // close the slowdown-energy bookkeeping like the
                                        // destroy branch: the merged-away member removed
                                        // its (large, close-pair) potential from the group;
                                        // leaving etot_sd_ref_ at the pre-merger value
                                        // makes dE_SD/Etot_SD blow up (measured 2.7e33)
                                        // in the caller's energy monitor
#ifdef AR_SLOWDOWN_TREE
                                        de_sd_change_cum_ -= etot_sd_ref_;
                                        dH_sd_change_interrupt_ -= getHSlowDown();
                                        ekin_sd_ = epot_sd_ = etot_sd_ref_ = 0.0;
#endif
                                        auto& p = particles[index_mass_last];
                                        Float dt = _time_end - time_;
                                        p.pos[0] += dt * p.vel[0];
                                        p.pos[1] += dt * p.vel[1];
                                        p.pos[2] += dt * p.vel[2];

                                        // cumulative step count 
                                        profile.step_count = step_count;
                                        profile.step_count_tsyn = step_count_tsyn;
                                        profile.step_count_sum += step_count;
                                        profile.step_count_tsyn_sum += step_count_tsyn;

                                        time_ += dt;

#ifdef SDAR_TIME_MEASURE
                                        profile.prof_tot.end();
#endif
                                        return bin_interrupt;
                                    }
                                    // if only two particles have mass, switch off auto ds adjustment
                                    if (count_mass==2) {
                                        info.fix_step_option=FixStepOption::later;
                                    }
                                    //else {
                                    //    info.generateBinaryTree(particles, G);
                                    //}
                                }

#ifdef AR_SLOWDOWN_TREE
                                // ds already set by syncTreeSlowDownAndDs via calcDsAndStepOption
#else
                                info.calcDsAndStepOption(manager->step.getOrder(), G, manager->ds_scale
#ifdef AR_G_FUNC
                                    , g_func_on
#endif
                                );
#endif
                                Float ds_max = manager->step.calcStepModifyFactorFromErrorRatio(2.0)*ds_init;
                                Float ds_min = manager->step.calcStepModifyFactorFromErrorRatio(0.5)*ds_init;
                                if (info.ds>ds_max || info.ds<ds_min) {
#ifdef AR_DEBUG_PRINT
                                    std::cerr<<"Change ds after interruption: ds(init): "<<ds_init<<" ds(new): "<<info.ds<<" ds(now): "<<ds[0]<<std::endl;
#endif
                                    ASSERT(info.ds>0);
                                    ds[0] = std::min(ds[0], info.ds);
                                    ds[1] = std::min(ds[1], info.ds);
                                    ds_backup.initial(info.ds);
                                    ds_init = info.ds;
                                }
                                else info.ds = ds_init;

                                // return one should be the top root
                                if (bin_interrupt_return.status!=InterruptStatus::none) {
                                    bin_interrupt_return.setBinaryTreeAddress(&(info.getBinaryTreeRoot()));
                                    if (bin_interrupt.status==InterruptStatus::merge) 
                                        bin_interrupt_return.status = InterruptStatus::merge;
                                }
                                else {
                                    bin_interrupt_return = bin_interrupt;
                                    bin_interrupt_return.setBinaryTreeAddress(&(info.getBinaryTreeRoot()));
                                }
                            }
                            bin_interrupt.clear();
                        }
                    }

                    // update binary orbit and ds if unstable
                    if (!time_end_flag&&!binary_update_flag) {
                        bool update_flag=updateBinarySemiEccPeriodIter(bin_root, G, time_);
                        if (update_flag) {
                            // orbits changed: update stab before slowdown/ds
                            bin_root.stableCheckIter(bin_root, 10000 * bin_root.period);
                        }
#ifdef AR_SLOWDOWN_TREE
                        Float ds_before = info.ds;
                        syncTreeSlowDownAndDs(true, true);
                        if (info.ds != ds_before) {
                            ASSERT(info.ds > 0);
                            ds[0] = std::min(ds[0], info.ds);
                            ds[1] = std::min(ds[1], info.ds);
                            ds_backup.initial(info.ds);
                            ds_init = info.ds;
                        }
                        else
#endif
                        if (update_flag) {
#ifdef AR_DEBUG_PRINT
                            std::cerr<<"Update binary tree orbits, time= "<<time_<<"\n";
#endif
                            info.calcDsAndStepOption(manager->step.getOrder(), G, manager->ds_scale
#ifdef AR_G_FUNC
                                , g_func_on
#endif
                            );
                            if (abs(ds_init-info.ds)/ds_init>0.1) {
#ifdef AR_DEBUG_PRINT
                                std::cerr<<"Change ds after update binary orbit: ds(init): "<<ds_init<<" ds(new): "<<info.ds<<" ds(now): "<<ds[0]<<std::endl;
#endif
                                ASSERT(info.ds>0);
                                ds[0] = std::min(ds[0], info.ds);
                                ds[1] = std::min(ds[1], info.ds);
                                ds_backup.initial(info.ds);
                                ds_init = info.ds;
                            }
                        }
                    }

                    int bk_return_size = backupIntData(backup_data);
                    ASSERT(bk_return_size == bk_data_size);
                    (void)bk_return_size;

                }
                else { //restore data
                    int bk_return_size = restoreIntData(backup_data);
                    ASSERT(bk_return_size == bk_data_size);
                    (void)bk_return_size;
//ifdef AR_SLOWDOWN_TREE
#ifndef USE_CM_FRAME
                    info.getBinaryTreeRoot().calcCenterOfMassIter();
#endif
//#endif
                }

                // get real time 
                Float dt = time_;
                // time at the start of this composition step; the landing
                // rescale below needs step-start-referenced ratios, the
                // absolute form _time_end/time_table[k] silently assumed a
                // zero start time
                const Float time_step_start = time_;
                bool ds_truncated = false; // this step was boundary-truncated; its dt must not drive the ds-enlarge heuristic below

                // inverse time transformation factor for drift (same gauge as
                // the drift substeps in integrateOneStep), shared by the ds floor
                // check and the predictive truncation below
#ifdef AR_TTL
                const Float gt_drift_inv_pred = gt_drift_inv_;
#else
#ifdef AR_SLOWDOWN_TREE
                const Float gt_drift_inv_pred = manager->interaction.calcGTDriftInv(ekin_sd_-etot_sd_ref_); // pt = -etot_sd
#else
                const Float gt_drift_inv_pred = manager->interaction.calcGTDriftInv(ekin_-etot_ref_); // pt = -etot
#endif
#endif
                // defensive floor on the adaptive ds: abort only when one full
                // step can no longer advance the integrated time at the
                // FLOATING-POINT resolution (dt < ~4 ulp of the time scale) -
                // then the finish window can never be closed and the loop is
                // stuck (historical failure: halving until ds hit exactly 0).
                // The representability scale is the CURRENT integrated time
                // (time_ + dt must differ from time_), NOT max(|time_end|,1):
                // clamping to 1.0 inflates the floor by 1/|time_end| for
                // code-unit times < 1 (measured: time_end=0.0039 -> floor
                // 256x too strict, a landing step of ~812 ulp of time_ was
                // killed) and degenerates into exactly the time_error floor
                // case described next whenever |time_end| < 1.
                // Do NOT use time_error as the floor: dt_end can sit just
                // above time_error (measured: dt_end/time_error = 1.017 in the
                // ustabquin dance) while a healthy landing undershoots with
                // dt < time_error to enter the finish window - a time_error
                // floor kills that final, perfectly convergent step.
                const Float dt_step_floor = Float(4.0)*std::numeric_limits<Float>::epsilon()*std::max(abs(time_), abs(_time_end));
                if (!(ds[ds_switch] > 0.0)
                    ||(gt_drift_inv_pred > 0.0 && ds[ds_switch]/gt_drift_inv_pred < dt_step_floor)) {
#ifdef AR_SLOWDOWN_TREE
                    // (2026-10-20) The ds floor is the EXACT 'halving is
                    // futile' criterion for a degenerate sd-energy gauge:
                    // convergent crossings (pericenter passages) clear at
                    // larger ds and never arrive here; only a quasi-static
                    // degeneration drives ds to the floor. The condition
                    // covers both a hard violation (num <= 0, H NaN) and a
                    // DEGENERATE argument (num < 1e-6*den, i.e. H < -13.8:
                    // the reference drifted so far that the log ratio is
                    // meaningless -- measured rp=0.4 BTLogH: H=-24.9,
                    // num/den ~1e-11, per-step |Int_err|=1.4e-3 fully excused
                    // by the then-active drift-rate compensation
                    // (|Int_err_eff|=0, the Finding-7 blindness), NaN sign-flips interleaved with clean steps
                    // cascading ds 1.72 -> 9e-12 while the PHYSICAL channel
                    // stayed at |dE/E|~2e-12; measured numbers recorded in
                    // docs/etot-sd-ref-tracking-corruption-plan.md Finding 4/7
                    // and the 2026-10-20 session logs). Repair the gauge and
                    // resume at the epoch ds; a genuine pure-resolution wall
                    // (healthy log argument) still aborts below.
                    if (ekin_sd_ - etot_sd_ref_ < Float(1e-6)*(-epot_sd_)) {
                        const Float R_repair = (ekin_sd_ + epot_sd_) - etot_sd_ref_;
                        if (fabs(R_repair) > energy_error_rel_max*std::max(fabs(ekin_),fabs(epot_)))
                            abortSdGaugeRepair("ds-floor degenerate gauge", R_repair);
                        Float etot_sd_ref_old = etot_sd_ref_;
                        etot_sd_ref_ = ekin_sd_ + epot_sd_;
                        de_sd_change_cum_ += etot_sd_ref_ - etot_sd_ref_old;
                        std::cerr<<"Warning: ds floor reached with a degenerate sd-energy gauge (log argument <= 1e-6); sd-energy reference rebased "
                                 <<etot_sd_ref_old<<" -> "<<etot_sd_ref_
                                 <<", ds restored to "<<info.ds
                                 <<" at time "<<time_<<std::endl;
                        // resume at the committed epoch ds with a fresh
                        // backup of the repaired state (backup_flag=true so
                        // the next loop top re-backs-up instead of restoring
                        // the pre-repair backup_data)
                        ds[0] = ds[1] = info.ds;
                        ds_backup.initial(info.ds);
                        backup_flag = true;
                        continue;
                    }
#endif
                    std::cerr<<"Error! adaptive ds below time resolution in integrateToTime: ds="<<ds[ds_switch]
                             <<" dt(one step)="<<ds[ds_switch]/gt_drift_inv_pred
                             <<" dt_step_floor="<<dt_step_floor
                             <<" gt_drift_inv="<<gt_drift_inv_pred
                             <<" time="<<time_<<" time_end="<<_time_end
                             <<" step_count="<<step_count<<std::endl;
                    printColumnTitleAscii(std::cerr,20,info.binarytree.getSize());
                    std::cerr<<std::endl;
                    printColumnAscii(std::cerr,20,info.binarytree.getSize());
                    std::cerr<<std::endl;
                    abort();
                }

                // predictive first-step truncation: when the remaining real time
                // is shorter than one natural step, truncate
                // ds BEFORE integrating instead of integrating-overshooting-
                // restoring, which wasted one full step per output interval when
                // ds*gt ~ remaining time (measured: ~5-6 steps per output
                // interval, ~8000 steps over a 1456-interval ustabtri -m full run).
                // The truncated value is written only to the ACTIVE ds buffer; the
                // passive buffer keeps the working ds, so an undershoot (gt drifted
                // upward within the step) automatically restores it via
                // 'ds[ds_switch] = ds[1-ds_switch]' in the time check below, and a
                // slight overshoot is finished by the existing time_table-ratio
                // landing branches (which correctly rescale from the truncated ds
                // that was actually used). gt <= 0 (possible for the non-TTL
                // analytic gauge) disables the prediction; the old overshoot path
                // then applies unchanged. The natural-step estimate is
                // dt = Sum(CK)*ds/gt with Sum(CK) = 1 by construction of the
                // composition (only the drift substeps advance the integrated
                // time). Do NOT replace the sum by
                // getSortCumSumCK(cd_pair_size-1): the sorted table stores
                // PARTIAL sums, and for negative-coefficient compositions
                // (Yoshida type B, e.g. order -8) its last entry is the largest
                // partial sum (~1.406), not the total.
                if (!time_end_flag && gt_drift_inv_pred > 0.0) {
                    Float dt_pred = ds[ds_switch]/gt_drift_inv_pred;
                    Float dt_end_pred = _time_end - time_;
                    if (dt_pred > dt_end_pred && dt_end_pred > 0.0) {
                        ds[ds_switch] *= dt_end_pred/dt_pred;
                        ASSERT(ds[ds_switch] > 0.0);
                        ds_truncated = true;
                    }
                }

                // integrate one step
                ASSERT(!ISINF(ds[ds_switch]));
#ifdef SDAR_TIME_MEASURE
                // profile for time synchronization
                if (time_end_flag) profile.prof_int_tsyn.start();
#endif

                if(n_particle==2) integrateTwoOneStep(ds[ds_switch], time_table);
#ifdef AR_ECC_AUTO_STEP
                // (ecc-auto-step, BTLogH builds only) enter the pericenter step
                // subdivision only when armed, this group runs the BTLogH product g,
                // and the step is neither a time-sync landing nor boundary-truncated;
                // step_count not inflated. See docs/ecc-auto-step_notes.md.
                else if (manager->ecc_auto_step>1 && g_func_on && !time_end_flag && !ds_truncated)
                    integrateOneStepEccAutoStep(ds[ds_switch], time_table);
                else
#endif
                    integrateOneStep(ds[ds_switch], time_table);

#ifdef SDAR_TIME_MEASURE
                if (time_end_flag) profile.prof_int_tsyn.end();
#endif

                //info.generateBinaryTree(particles, G);

                // real step size
                dt =  time_ - dt;
//                ASSERT(dt>0.0);
                
                step_count++;

                // energy check
#ifdef AR_SLOWDOWN_TREE
                Float energy_error_bk = getEnergyErrorSlowDownFromBackup(backup_data);
                Float etot_ref_bk = getEtotSlowDownRefFromBackup(backup_data);
                Float energy_error = getEnergyErrorSlowDown();
                Float H_bk = getHSlowDownFromBackup(backup_data);
                Float H = getHSlowDown();
#else
                Float energy_error_bk = getEnergyErrorFromBackup(backup_data);
                Float etot_ref_bk = getEtotRefFromBackup(backup_data);
                Float energy_error = getEnergyError();
                Float H_bk = getHFromBackup(backup_data);
                Float H = getH();
#endif
                Float energy_error_diff = energy_error - energy_error_bk;

                Float energy_error_rel_abs = abs(energy_error_diff/etot_ref_bk);

                // (2026-10-21) Controller criterion: gauge-invariant per-step
                // sd-ENERGY error, replacing the H-gauge |H-H_bk| as the
                // reduce/growth/recovery signal. Rationale (measured,
                // ~/sdar_run/etot-research/bookfix/loc15.log): H = ln(1+R/epot_sd)
                // re-normalizes at EVERY slowdown sync (epot_sd is rescaled by
                // the new kappa; the de_sd bridge preserves R exactly), giving a
                // persistent-signed per-sync H shift ~R*Delta(1/epot_sd) — 72%
                // of steps in a kappa-active dance, same-sign persistence 0.97,
                // amplitude ~3e-8: a pure gauge artifact, not energy error (the
                // kappa-const steps are zero-mean truncation; correlation with
                // the kick-work increments is ~0). The kappa-weighted work
                // credit removes the work-rate component at source, and this
                // criterion is immune to the re-normalization by construction.
                // Denominator rationale: Delta R is an ABSOLUTE energy
                // change and must be normalized to compare against the
                // relative threshold (ar-max-error); max(|ref|,|epot_sd|)
                // lets whichever term is nonzero carry the energy scale in
                // the regime where the other collapses: a marginally bound
                // group crosses ref ~ 0 (measured: g4e etot_sd_ref_ -946 ->
                // +988) while |epot_sd| stays O(binding); a dissolving group
                // has |epot_sd| -> 0 while |ref| -> |ekin_sd| > 0. This is
                // NOT inherited from the old |H-H_bk| criterion — the log
                // form self-normalized and had no division; the pre-existing
                // |dR/etot_ref_bk| is print-only. No zero-floor guard is
                // needed: epot_sd_ is a sum of strictly negative pair terms
                // and equals 0.0 only with <=1 massive particle — the
                // interrupt machinery handles that (destroy and
                // single-mass merger branches return before any further
                // step; mass changes and interrupt detection happen in the
                // same modifyAndInterruptIter call, so no window exists
                // where integration continues in a zero-potential state).
                // (2026-10-21, review fix B1) denominator guarded for
                // non-AR_SLOWDOWN_TREE builds (epot_sd_ does not exist there;
                // use the physical epot_ mirror — verified failing without
                // the guard on sample/AR use_sd=no variants)
#ifdef AR_SLOWDOWN_TREE
                const Float control_error_abs = abs(energy_error_diff)
                    / std::max(abs(etot_ref_bk), abs(epot_sd_));
#else
                const Float control_error_abs = abs(energy_error_diff)
                    / std::max(abs(etot_ref_bk), abs(epot_));
#endif

                // (2026-12-18) Round-off floor of the monitor. E_sd is formed
                // from GROUP-FRAME coordinates: a tight pair far from the
                // frame origin carries eps*|x|/r_ij of rounding in its
                // separation, and near the pericenter of a near-parabolic
                // binary this reaches the tolerance (measured: a = 3.3e-5,
                // e = 0.999982, r_p = 6e-10 at |x| = 4e-4 ... 1e-3 gives
                // 1e-10 ... 4e-10 per step against a tolerance of 1e-10). A ds
                // reduction cannot remove it; the controller halved ds through
                // six decades without effect and dt hit the time floor
                // ("adaptive ds below time resolution"). The floor is
                // evaluated only when the raw error is above the tolerance,
                // and nothing changes unless the floor itself reaches the
                // tolerance: below that the step sequence is bit for bit the
                // previous one. Above it the part of the error within the
                // floor is not controlled (the monitor cannot see it). Only
                // the reduce gate uses the corrected error: the modify
                // factor, the recovery of ds after a reduction and the
                // enlargement keep the raw error, so the step size is never
                // grown back while the monitor sits at its floor (measured:
                // recovering on the corrected error loosens the effective
                // tolerance to the floor, S6_s1 t = 0.05 |dE/E0| 2.3e-5
                // instead of 9.8e-7).
                Float roundoff_floor = 0.0;
                Float control_error_ctrl = control_error_abs;
                // (tolerance 0 keeps the old gate err > 0: no floor is applied)
                if (control_error_abs>energy_error_rel_max
                    && energy_error_rel_max>Float(0.0)
                    && info.fix_step_option!=FixStepOption::always) {
                    roundoff_floor = calcEnergyRoundoffFloor();
                    if (roundoff_floor>=energy_error_rel_max) {
                        control_error_ctrl = std::max(Float(0.0), control_error_abs - roundoff_floor);
                    }
                }

                // get integration error for extended Hamiltonian
                Float integration_error_rel_abs = abs(H-H_bk);
                // H should be zero initially
                Float integration_error_rel_cum_abs = abs(H);

                // (2026-10-21) ratio for the step-modify factor estimate now
                // uses the control criterion (see control_error_abs above).
                // No zero guard needed: control_error_abs is used for control
                // only after the >threshold gate fired (so it is positive),
                // and the exact-zero case (Delta R == 0 to the last bit)
                // gives threshold/+0.0 = +inf per IEEE — the same "full
                // recovery allowed" semantics the pre-EMA code had with its
                // unguarded |H-H_bk| division. (The 1e-300 guard here was an
                // EMA-era leftover: the EMA-subtracted eff could be exactly
                // 0; control_error_abs inherits no such subtraction.)
                Float integration_error_ratio = energy_error_rel_max/control_error_abs;

                // time error
                Float time_diff_rel = (_time_end - time_)/dt_full;

                //! regular block time step modification factor
                auto regularStepFactor = [](const Float _fac) {
                    Float fac = 1.0;
                    if (_fac<1) while (fac>_fac) fac *= 0.5;
                    else {
                        while (fac<=_fac) fac *= 2.0;
                        fac *= 0.5;
                    }
                    return fac;
                };

                Float error_increase_ratio_regular = manager->step.calcErrorRatioFromStepModifyFactor(2.0);

                // error message print
                auto printMessage = [&](const char* message) {
                    std::cerr<<message<<std::endl;
                    std::cerr<<"  T: "<<time_
                             <<"  dT_err/T: "<<time_diff_rel
                             <<"  ds: "<<ds[ds_switch]
                             <<"  ds_init: "<<ds_init
                             <<"  |Int_err/E|: "<<integration_error_rel_abs
                             <<"  |Int_err_cum/E|: "<<integration_error_rel_cum_abs
                             <<"  |dE/E|: "<<energy_error_rel_abs
                             <<"  dE_cum: "<<energy_error
                             <<"  Etot_sd: "<<etot_ref_bk
                             <<"  T_end_flag: "<<time_end_flag
                             <<"  Step_count: "<<step_count;
                    switch (info.fix_step_option) {
                    case FixStepOption::always:
                        std::cerr<<"  Fix:  always"<<std::endl;
                        break;
                    case FixStepOption::later:
                        std::cerr<<"  Fix:  later"<<std::endl;
                        break;
                    case FixStepOption::none:
                        std::cerr<<"  Fix:  none"<<std::endl;
                        break;
                    default:
                        break;
                    }
                };

#ifdef AR_COLLECT_DS_MODIFY_INFO
                auto collectDsModifyInfo = [&](const char* error_message) {
                    std::cerr<<error_message<<": "
                             <<"time "<<time_<<" " 
                             <<"ds_new "<<ds[1-ds_switch]<<" "
                             <<"ds_init "<<ds_init<<" "
                             <<"modify "<<step_modify_factor<<" "
                             <<"steps "<<step_count<<" "
                             <<"n_mods "<<reduce_ds_count<<" "
                             <<"err "<<integration_error_rel_abs<<" "
                             <<"err/max "<<1.0/integration_error_ratio<<" "
                             <<"errcum/E "<<integration_error_rel_cum_abs<<" "
                             <<"dt "<<dt<<" "
                             <<"n_ptcl "<<n_particle<<" "
                             <<"floor "<<roundoff_floor<<" "
                             <<"ctrl/max "<<control_error_ctrl/energy_error_rel_max<<" ";
                    for (int i=0; i<info.binarytree.getSize(); i++) {
                        auto& bini = info.binarytree[i];
                        std::cerr<<"semi "<<bini.semi<<" "
                                 <<"ecc "<<bini.ecc<<" "
                                 <<"period "<<bini.period<<" "
                                 <<"m1 "<<bini.m1<<" "
                                 <<"m2 "<<bini.m2<<" "
                                 <<"stab "<<bini.stab<<" "
                                 <<"sd "<<bini.slowdown.getSlowDownFactor()<<" "
                                 <<"sd_org "<<bini.slowdown.getSlowDownFactorOrigin()<<" "
                                 <<"pert_in "<<bini.slowdown.getPertIn()<<" "
                                 <<"pert_out "<<bini.slowdown.getPertOut()<<" ";
                    }
                    std::cerr<<std::endl;
                };
#endif 

//#ifdef AR_WARN
                // warning for large number of steps
                if(warning_print_once&&step_count>=manager->step_count_max) {
                    if(step_count%manager->step_count_max==0) {
                        printMessage("Warning: step count is signficiant large");
                        for (int i=0; i<info.binarytree.getSize(); i++){
                            auto& bin = info.binarytree[i];
                            std::cerr<<"  Binary["<<i<<"]: "
                                     <<"  i1="<<bin.getMemberIndex(0)
                                     <<"  i2="<<bin.getMemberIndex(1)
                                     <<"  m1="<<bin.m1
                                     <<"  m2="<<bin.m2
                                     <<"  semi= "<<bin.semi
                                     <<"  ecc= "<<bin.ecc
                                     <<"  period= "<<bin.period
                                     <<"  stab= "<<bin.stab
                                     <<"  SD= "<<bin.slowdown.getSlowDownFactor()
                                     <<"  SD_org= "<<bin.slowdown.getSlowDownFactorOrigin()
                                     <<"  Tscale= "<<bin.slowdown.timescale
                                     <<"  pert_in= "<<bin.slowdown.pert_in
                                     <<"  pert_out= "<<bin.slowdown.pert_out;
                            std::cerr<<std::endl;
                            warning_print_once = false;
                        }
                        //printColumnTitleAscii(std::cerr,20,info.binarytree.getSize());
                        //std::cerr<<std::endl;
                        //printColumnAscii(std::cerr,20,info.binarytree.getSize());
                        //std::cerr<<std::endl;
#ifdef AR_DEBUG_DUMP
                        if (!info.dump_flag) {
                            std::string dump_name = "dump_large_step_ar_n" + std::to_string(particles.getSize());
                            DATADUMP(dump_name.c_str());
                            info.dump_flag=true;
                        }
#endif

//                        // increase step size if energy error is small, not works correctly, suppress
//                        if(integration_error_rel_abs<energy_error_rel_max) {
//                            Float integration_error_ratio = energy_error_rel_max/integration_error_rel_abs;
//                            Float step_modify_factor = manager->step.calcStepModifyFactorFromErrorRatio(integration_error_ratio);
//                            ASSERT(step_modify_factor>0.0);
//                            ds[ds_switch] *= step_modify_factor;
//                            info.ds = ds[ds_switch];
//                            ds[1-ds_switch] = ds[ds_switch];
//                            ds_backup.initial(info.ds);
//                            ds_init = info.ds;
//                            ASSERT(!ISINF(ds[ds_switch]));
//#ifdef AR_DEBUG_PRINT
//                            std::cerr<<"Energy error is small enough for increase step, integration_error_rel_abs="<<integration_error_rel_abs
//                                     <<" energy_error_rel_max="<<energy_error_rel_max<<" step_modify_factor="<<step_modify_factor<<" new ds="<<ds[1-ds_switch]<<std::endl;
//#endif
//                        }
                    }
                }
//#endif
          
                // When time sychronization steps too large, abort
                if(step_count_tsyn>manager->step_count_max) {
                    printMessage("Error! step count after time synchronization is too large");
                    printColumnTitleAscii(std::cerr,20,info.binarytree.getSize());
                    std::cerr<<std::endl;
                    printColumnAscii(std::cerr,20,info.binarytree.getSize());
                    std::cerr<<std::endl;
//                    restoreIntData(backup_data_init);
#ifdef AR_DEBUG_DUMP
                    if (!info.dump_flag) {
                        std::string dump_name = "dump_large_step_ar_n" + std::to_string(particles.getSize());
                        DATADUMP(dump_name.c_str());
                        info.dump_flag=true;
                    }
#endif
                    abort();
                }

#ifdef AR_DEEP_DEBUG
                printMessage("");
                std::cerr<<"Timetable: ";
                for (int i=0; i<cd_pair_size; i++) std::cerr<<" "<<time_table[manager->step.getSortCumSumCKIndex(i)];
                std::cerr<<std::endl;
#endif

                // (2026-10-21) The former ISNAN(H) NaN-gauge block (restore+
                // halve for step-transient log-domain flips, gated rebase
                // for committed violations) was REMOVED for all builds:
                // * LogH: num IS the drift gauge (calcGTDriftInv returns it,
                //   dt = ds/num), so a domain exit (num <= 0) makes dt <= 0
                //   and is caught by the pre-existing negative-dt tripwire
                //   below at the same post-step point -- same restore+reduce
                //   cure for transients; committed violations halve down to
                //   the ds-floor degenerate repair (gated) after a bounded
                //   (~1e3-step) grind. The NaN check was a redundant
                //   detector plus a grind shortcut.
                // * TTL: the trajectory never consults num; the controller
                //   (control_error_abs, finite) handles real error, the
                //   ds-floor repair handles quasi-static degeneration, and a
                //   fast crossing's symptom is loud (H/dE_SD columns, the
                //   caller's energy monitor) -- measured margins put it
                //   >=1e6 away in gauge space (bookfix/gauge_*.log step
                //   scans; the kappa cap bounds the denominator collapse).
                // H is print-only everywhere now.

                // modify step if energy error is large
                // (2026-10-21) criterion = gauge-invariant control_error_abs;
                // the H-gauge signal (integration_error_rel_abs) is printed
                // for diagnostics only (it carries the kappa-resync
                // re-normalization artifact — not energy error)
                // (2026-12-18) the gate uses the floor-corrected error (see
                // roundoff_floor above); the step-enlargement branch below keeps
                // the raw error on purpose.
                if(control_error_ctrl>energy_error_rel_max && info.fix_step_option!=FixStepOption::always) {

                    bool check_flag = true;

                    // check whether already modified
                    if (previous_step_modify_factor!=1.0) {
                        ASSERT(previous_error_ratio>0.0);

                        // if error does not reduce much, do not modify step anymore
                        if (integration_error_ratio>0.5*previous_error_ratio) check_flag=false;
                    }

                    if (check_flag) {
                        // for initial steps, reduce step permanently 
                        if(step_count<5) {

                            // estimate the modification factor based on the symplectic order
                            // limit step_modify_factor to 0.125
                            step_modify_factor = std::max(regularStepFactor(manager->step.calcStepModifyFactorFromErrorRatio(integration_error_ratio)), Float(0.125));
                            ASSERT(step_modify_factor>0.0);

                            previous_step_modify_factor = step_modify_factor;
                            previous_error_ratio = integration_error_ratio;

                            ds[ds_switch] *= step_modify_factor;
                            ds[1-ds_switch] = ds[ds_switch];
                            // permanently reduce ds
                            // info.ds = ds[ds_switch];
                            // ASSERT(!ISINF(info.ds));
                            ds_backup.initial(info.ds);

                            backup_flag = false;
#ifdef AR_COLLECT_DS_MODIFY_INFO
                            collectDsModifyInfo("Large_energy_error");
#endif
                            continue;
                        }
                        // for big energy error, reduce step temparely
                        else if (info.fix_step_option==FixStepOption::none) {

                            // estimate the modification factor based on the symplectic order
                            // limit step_modify_factor to 0.125
                            step_modify_factor = std::max(regularStepFactor(manager->step.calcStepModifyFactorFromErrorRatio(integration_error_ratio)), Float(0.125));
                            ASSERT(step_modify_factor>0.0);

                            previous_step_modify_factor = step_modify_factor;
                            previous_error_ratio = integration_error_ratio;

                            ds_backup.backup(ds[ds_switch], step_modify_factor);
                            if(previous_is_restore) reduce_ds_count++;

                            ds[ds_switch] *= step_modify_factor;
                            ds[1-ds_switch] = ds[ds_switch];
                            ASSERT(!ISINF(ds[ds_switch]));

                            // if multiple times reduction happens, permanently reduce ds
                            //if (reduce_ds_count>3) {
                            //    bool shift_flag = ds_backup.shiftReduceLevel();
                            //    if (!shift_flag) ds_backup.initial(ds[ds_switch]);
                            //    info.ds = ds_backup.ds_backup[0];
                            //    reduce_ds_count=0;
                            //}

                            backup_flag = false;
#ifdef AR_COLLECT_DS_MODIFY_INFO
                            collectDsModifyInfo("Large_energy_error");
#endif
                            continue;
                        }
                    }
                }
// too much output
//#ifdef AR_WARN
//                if(integration_error_rel_abs>100.0*energy_error_rel_max) {
//                    std::cerr<<"Warning: symplectic integrator error > 100*criterion:"<<integration_error_rel_abs<<std::endl;
//                }
//#endif

                // if negative step, reduce step size
                if(!time_end_flag&&dt<0) {
                    // negative dt is a too-large-ds artifact: the composition
                    // substeps sample the gauge (gt) off-trajectory (e.g.
                    // hyperbolic pericenter with high-order coefficients);
                    // shrinking ds restores dt>0. Reduce unconditionally;
                    // genuinely stuck cases terminate at the ds-floor/underflow
                    // abort above or the step_count_max abort.
                    // limit step_modify_factor to 0.125
                    step_modify_factor = std::min(std::max(regularStepFactor(manager->step.calcStepModifyFactorFromErrorRatio(abs(_time_end/dt))), Float(0.0625)),Float(0.5)); 
                    ASSERT(step_modify_factor>0.0);
                    previous_step_modify_factor = step_modify_factor;
                    previous_error_ratio = integration_error_ratio;

                    ds[ds_switch] *= step_modify_factor;
                    ds[1-ds_switch] = ds[ds_switch];
                    ASSERT(!ISINF(ds[ds_switch]));

                    // for initial steps, reduce step permanently
                    if (step_count<5) {
                        //info.ds = ds[ds_switch];
                        ds_backup.initial(info.ds);
                    }
                    else { // reduce step temparely
                        ds_backup.backup(ds[ds_switch], step_modify_factor);
                    }

                    backup_flag = false;

#ifdef AR_COLLECT_DS_MODIFY_INFO
                    collectDsModifyInfo("Negative_step");
#endif
                    continue;
//                    std::cerr<<"Error! symplectic integrated time step ("<<dt<<") < minimum step ("<<dt_min<<")!\n";
//                    printMessage();
//#ifdef AR_DEBUG_DUMP
//                    DATADUMP("dump_negative_time");
//#endif
//                    abort();
                }

                // if no modification, reset previous values
                previous_step_modify_factor = 1.0;
                previous_error_ratio = -1.0;

                // check integration time
                if(time_ < _time_end - time_error){
                    // step increase depend on n_step_wait_recover_ds
                    if(info.fix_step_option==FixStepOption::none && !time_end_flag) {
                        // waiting step count reach
                        previous_is_restore=ds_backup.countAndRecover(ds[1-ds_switch], step_modify_factor, integration_error_ratio>error_increase_ratio_regular);
                        if (previous_is_restore) {
                            //previous_error_ratio = -1;
                            //previous_step_modify_factor = 1.0;
#ifdef AR_COLLECT_DS_MODIFY_INFO
                            collectDsModifyInfo("Reuse_backup_ds");
#endif
                        }
                        // increase step size if energy error is small, not works correctly, integration error may not increase when ds becomes larger, then a very large ds may appear after several iterations. suppress
                        // ds_truncated: a boundary-truncated step has an artificially small dt; do not let it trigger the enlargement (it would permanently raise info.ds)
                        // (2026-10-21) criterion = control_error_abs (gauge-invariant
                        // sd-energy error; the H-gauge signal is not used for control)
                        else if(!ds_truncated && control_error_abs<0.5*energy_error_rel_max && dt>0.0 && dt_full/dt>std::max(100.0,0.02*manager->step_count_max)) {
                            // (m4, 2026-10-21) renamed: was a shadowing local
                            // `integration_error_ratio` differing from the outer
                            // one only in the zero-guard constant
                            Float enlarge_error_ratio = (control_error_abs>0.0) ? energy_error_rel_max/control_error_abs : Float(1.0e14);
                            Float step_modify_factor = std::min(Float(100.0),manager->step.calcStepModifyFactorFromErrorRatio(enlarge_error_ratio));
                            ASSERT(step_modify_factor>0.0);
                            ds[1-ds_switch] *= step_modify_factor;
                            info.ds = ds[1-ds_switch];
                            ASSERT(!ISINF(ds[1-ds_switch]));
#ifdef AR_DEBUG_PRINT
                            std::cerr<<"Energy error is small enough for increase step, integration_error_rel_abs="<<integration_error_rel_abs
                                     <<" energy_error_rel_max="<<energy_error_rel_max<<" step_modify_factor="<<step_modify_factor<<" new ds="<<ds[1-ds_switch]<<std::endl;
#endif
                        }
                    }

                    // time sychronization on case, when step size too small to reach time end, increase step size
                    if(time_end_flag && ds[ds_switch]==ds[1-ds_switch]) {
                        step_count_tsyn++;

                        Float dt_end = _time_end - time_;
                        if (dt<0) {
                            // same cure as the pre-sync negative-dt branch:
                            // reduce ds; step_count_tsyn bounds the retries
                            // limit step_modify_factor to 0.125
                            step_modify_factor = std::min(std::max(regularStepFactor(manager->step.calcStepModifyFactorFromErrorRatio(abs(_time_end/dt))), Float(0.0625)),Float(0.5)); 
                            ASSERT(step_modify_factor>0.0);

                            ds[ds_switch] *= step_modify_factor;
                            ds[1-ds_switch] = ds[ds_switch];
                            ASSERT(!ISINF(ds[ds_switch]));
#ifdef AR_COLLECT_DS_MODIFY_INFO
                            collectDsModifyInfo("Negative_step_tsyn");
#endif
                        }
                        else if (n_step_end>1 && dt<0.3*dt_end) {
                            // dt should be >0.0
                            // ASSERT(dt>0.0);
                            if (dt==0.0) ds[1-ds_switch] = ds[ds_switch] * dt_end/time_error;
                            else ds[1-ds_switch] = ds[ds_switch] * dt_end/dt;
                            ASSERT(!ISINF(ds[1-ds_switch]));
#ifdef AR_DEEP_DEBUG
                            std::cerr<<"Time step dt(real) "<<dt<<" <0.3*(time_end-time)(real) "<<dt_end<<" enlarge step factor: "<<dt_end/dt<<" new ds: "<<ds[1-ds_switch]<<std::endl;
#endif
                        }
                        else n_step_end++;
                    }

                    // when used once, update to the new step
                    ds[ds_switch] = ds[1-ds_switch]; 
                    ASSERT(!ISINF(ds[ds_switch]));
                    ds_switch = 1-ds_switch;

                    if (dt>0) backup_flag = true;
                    else backup_flag = false;
                }
                else if(time_ > _time_end + time_error) {
                    time_end_flag = true;
                    backup_flag = false;

                    step_count_tsyn++;
                    n_step_end=0;

                    // check timetable
                    int i=-1,k=0; // i indicate the increasing time index, k is the corresponding index in time_table
                    for(i=0; i<cd_pair_size; i++) {
                        k = manager->step.getSortCumSumCKIndex(i);
                        if(_time_end<=time_table[k]) break;
                    }
                    if (i==0) { // first step case
                        // reference the landing ratio to the START of the
                        // retried step, not to time zero: the group time is
                        // generally nonzero and the absolute form
                        // _time_end/time_table[k] mis-scales the landing
                        // whenever time_step_start != 0
                        const Float dt_first = time_table[k] - time_step_start;
                        ASSERT(dt_first!=0.0);
                        if (dt_first>0.0) 
                            ds[ds_switch] *= manager->step.getSortCumSumCK(i)*(_time_end-time_step_start)/dt_first;
                        else {
                            // first substep moved time backward (gauge flip):
                            // conservative halving retry
                            ds[ds_switch] *= 0.5;
                        }
                        ds[1-ds_switch] = ds[ds_switch];
                        ASSERT(!ISINF(ds[ds_switch]));
#ifdef AR_DEEP_DEBUG
                        std::cerr<<"Time_end reach, time[k]= "<<time_table[k]<<" time= "<<time_<<" dt_first="<<dt_first<<" (time_end-t0)="<<(_time_end-time_step_start)<<" CumSum_CK="<<manager->step.getSortCumSumCK(i)<<" ds(next) = "<<ds[ds_switch]<<" ds(next_next) = "<<ds[1-ds_switch]<<"\n";
#endif
                    }
                    else { // not first step case, get the interval time 
                        // previous integrated sub time in time table
                        Float time_prev = time_table[manager->step.getSortCumSumCKIndex(i-1)];
                        Float dt_k = time_table[k] - time_prev;
                        Float ds_tmp = ds[ds_switch];
                        // get cumsum CK factor for two steps near the time_end
                        Float cck_prev = manager->step.getSortCumSumCK(i-1);
                        Float cck = manager->step.getSortCumSumCK(i);
                        // in case the time is between two sub step, first scale the next step with the previous step CumSum CK cck(i-1)
                        ASSERT(!ISINF(cck_prev));
                        ds[ds_switch] *= cck_prev;  
                        ASSERT(!ISINF(ds[ds_switch]));
                        // then next next step, scale with the CumSum CK between two step: cck(i) - cck(i-1) 
                        ASSERT(dt_k>0.0);
                        ds[1-ds_switch] = ds_tmp*(cck-cck_prev)*std::min(Float(1.0),(_time_end-time_prev+time_error)/dt_k); 
                        ASSERT(!ISINF(ds[1-ds_switch]));

#ifdef AR_DEEP_DEBUG
                        std::cerr<<"Time_end reach, time_prev= "<<time_prev<<" time[k]= "<<time_table[k]<<" time= "<<time_<<" (time_end-time_prev)/dt="<<(_time_end-time_prev)/dt<<" CumSum_CK="<<cck<<" CumSum_CK(prev)="<<cck_prev<<" ds(next) = "<<ds[ds_switch]<<" ds(next_next) = "<<ds[1-ds_switch]<<" \n";
#endif
                    }
                }
                else {
                    // time is within time_error of _time_end here (the finish window), so
                    // snap the integrated time to _time_end exactly. This makes the returned
                    // time exactly the requested end, which matters when time_error is at the
                    // machine round-off level and |time| is large: the Hermite caller keeps
                    // group times on its block-time-step grid (multiples of dt_min), and an
                    // off-grid error up to time_error could otherwise exceed dt_min/2 and
                    // corrupt the correctTimeRoundOff snapping.
                    time_ = _time_end;
#ifdef AR_DEEP_DEBUG
                    std::cerr<<"Finish, time_diff_rel = "<<time_diff_rel<<" integration_error_rel_abs = "<<integration_error_rel_abs<<std::endl;
#endif
//#ifdef AR_WARN
//                    if (integration_error_rel_cum_abs>energy_error_rel_max) {
//                        std::cerr<<"AR large energy error at the end! ";
//                        printMessage();
//#ifdef AR_DEBUG_DUMP
////                        restoreIntData(backup_data_init);
//                        DATADUMP("dump_large_error");
//#endif
//                    }
//#endif
                    break;
                }
            }

            // cumulative step count 
            profile.step_count = step_count;
            profile.step_count_tsyn = step_count_tsyn;
            profile.step_count_sum += step_count;
            profile.step_count_tsyn_sum += step_count_tsyn;
#ifdef SDAR_TIME_MEASURE
            profile.prof_tot.end();
#endif

            return bin_interrupt_return;
        }

        //! correct CM drift
        /*! calculate c.m. and correct the member data to the c.m. frame.
          This is used after the perturbation, in case the c.m. drift when members are in c.m. frame
         */
        void correctCenterOfMassDrift() {
            ASSERT(!particles.isOriginFrame());
            Float mcm=0.0, pos_cm[3]={0.0,0.0,0.0}, vel_cm[3]={0.0,0.0,0.0};
            auto* particle_data= particles.getDataAddress();
            for (int i=0; i<particles.getSize(); i++) {
                const auto& ri = particle_data[i].pos;
                const auto& vi = particle_data[i].vel;
                const Float mi  = particle_data[i].mass;

                pos_cm[0] += ri[0] * mi;
                pos_cm[1] += ri[1] * mi;
                pos_cm[2] += ri[2] * mi;

                vel_cm[0] += vi[0] * mi;
                vel_cm[1] += vi[1] * mi;
                vel_cm[2] += vi[2] * mi;
                mcm += mi;
            }
            pos_cm[0] /= mcm; 
            pos_cm[1] /= mcm; 
            pos_cm[2] /= mcm; 
            vel_cm[0] /= mcm; 
            vel_cm[1] /= mcm; 
            vel_cm[2] /= mcm;

            for (int i=0; i<particles.getSize(); i++) {
                auto& ri = particle_data[i].pos;
                auto& vi = particle_data[i].vel;

                ri[0] -= pos_cm[0]; 
                ri[1] -= pos_cm[1]; 
                ri[2] -= pos_cm[2]; 
                vi[0] -= vel_cm[0]; 
                vi[1] -= vel_cm[1]; 
                vi[2] -= vel_cm[2]; 
            }
        }

#ifdef AR_SLOWDOWN_TREE

        //! write back slowdown particle iteration function
        /*!
          @param[in] _pos_up: upper cm position
          @param[in] _vel_sd_up: upper slowdown cm velocity
          @param[in] _inv_nest_sd_up: upper inverse nested slowdown factor
          @param[in] _bin: current binary
         */
        void writeBackSlowDownParticlesIter(const Float* _pos_up,
                                            const Float* _vel_sd_up, 
                                            const Float& _inv_nest_sd_up, 
                                            AR::BinaryTree<Tparticle>& _bin) {
            Float inv_nest_sd = _inv_nest_sd_up/_bin.slowdown.getSlowDownFactor();
#ifndef USE_CM_FRAME
            auto& vel_cm = _bin.vel;
#endif
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    auto& vel = bink->vel;
#ifdef USE_CM_FRAME
                    auto& pos_rel = bink.pos;
                    const Float pos[3] = {pos_rel[0] + _pos_up[0],
                                          pos_rel[1] + _pos_up[1],
                                          pos_rel[2] + _pos_up[2]};

                    Float vel_sd[3] = {vel[0] * inv_nest_sd + _vel_sd_up[0], 
                                       vel[1] * inv_nest_sd + _vel_sd_up[1], 
                                       vel[2] * inv_nest_sd + _vel_sd_up[2]}; 
#else
                    const Float* pos = _pos_up;
                    Float vel_sd[3] = {(vel[0] - vel_cm[0]) * inv_nest_sd + _vel_sd_up[0], 
                                       (vel[1] - vel_cm[1]) * inv_nest_sd + _vel_sd_up[1], 
                                       (vel[2] - vel_cm[2]) * inv_nest_sd + _vel_sd_up[2]}; 
#endif
                    writeBackSlowDownParticlesIter(pos, vel_sd, inv_nest_sd, *bink);
                }
                else {
                    int i = _bin.getMemberIndex(k);
                    auto& pk = particles[i];
                    auto* pk_adr = particles.getMemberOriginAddress(i);
                    auto& vel = pk.vel;
                    pk_adr->mass = pk.mass;
#ifdef USE_CM_FRAME
                    Float vel_sd[3] = {vel[0] * inv_nest_sd + _vel_sd_up[0], 
                                       vel[1] * inv_nest_sd + _vel_sd_up[1], 
                                       vel[2] * inv_nest_sd + _vel_sd_up[2]}; 
#else
                    Float vel_sd[3] = {(vel[0] - vel_cm[0]) * inv_nest_sd + _vel_sd_up[0], 
                                       (vel[1] - vel_cm[1]) * inv_nest_sd + _vel_sd_up[1], 
                                       (vel[2] - vel_cm[2]) * inv_nest_sd + _vel_sd_up[2]};
#endif
                    pk_adr->pos[0] = pk.pos[0] + _pos_up[0];
                    pk_adr->pos[1] = pk.pos[1] + _pos_up[1];
                    pk_adr->pos[2] = pk.pos[2] + _pos_up[2];

                    pk_adr->vel[0] = vel_sd[0];
                    pk_adr->vel[1] = vel_sd[1];
                    pk_adr->vel[2] = vel_sd[2];
                }
            }
        }

        //! write back particles with slowdown velocity
        /*! write back particles with slowdown velocity to original address
          @param[in] _particle_cm: center of mass particle to calculate the original frame, different from the particles.cm
         */
        template <class Tptcl>
        void writeBackSlowDownParticles(const Tptcl& _particle_cm) {
            //! iteration function using binarytree
            auto& bin_root=info.getBinaryTreeRoot();
            const Float* vel_cm = &(_particle_cm.vel[0]);
            const Float* pos_cm = &(_particle_cm.pos[0]);
            Float sd_factor=1.0;
            writeBackSlowDownParticlesIter(pos_cm, vel_cm, sd_factor, bin_root);
        }
        
#endif

#ifdef USE_CM_FRAME

        //! write back slowdown particle iteration function
        /*!
          @param[in] _pos_up: upper cm position
          @param[in] _vel_up: upper cm velocity
          @param[in] _bin: current binary
         */
        template <class Tptcl>
        void writeBackParticlesOriginFrameIter(const Float* _pos_up,
                                               const Float* _vel_up, 
                                               AR::BinaryTree<Tparticle>& _bin) {
            for (int k=0; k<2; k++) {
                if (_bin.isMemberTree(k)) {
                    auto* bink = _bin.getMemberAsTree(k);
                    
                    auto& vel_rel = bink->vel;
                    auto& pos_rel = bink->pos;
                    Float pos[3] = {pos_rel[0] + _pos_up[0],
                                    pos_rel[1] + _pos_up[1],
                                    pos_rel[2] + _pos_up[2]};

                    Float vel[3] = {vel_rel[0] + _vel_up[0], 
                                    vel_rel[1] + _vel_up[1], 
                                    vel_rel[2] + _vel_up[2]}; 

                    writeBackParticlesOriginFrameIter(pos, vel, *bink);
                }
                else {
                    int i = _bin.getMemberIndex(k);
                    auto& pk = particles[i];
                    auto* pk_adr = particles.getMemberOriginAddress(i);

                    pk_adr->mass = pk.mass;
                    pk_adr->pos[0] = pk.pos[0] + _pos_up[0];
                    pk_adr->pos[1] = pk.pos[1] + _pos_up[1];
                    pk_adr->pos[2] = pk.pos[2] + _pos_up[2];

                    pk_adr->vel[0] = pk.vel[0] + _vel_up[0];
                    pk_adr->vel[1] = pk.vel[1] + _vel_up[1];
                    pk_adr->vel[2] = pk.vel[2] + _vel_up[2];
                }
            }
        }

        //! write back particles to original address
        /*! If particles are in center-of-the-mass frame, write back the particle in original frame but not modify local copies to avoid roundoff error
         */
        template <class Tptcl>
        void writeBackParticlesOriginFrame() {
            ASSERT(particles.getMode()==COMM::ListMode::copy);
            auto& bin_root=info.getBinaryTreeRoot();
            if (bin_root.isOriginFrame()) {
                auto* particle_adr = particles.getOriginAddressArray();
                auto* particle_data= particles.getDataAddress();
                if (particles.isOriginFrame()) {
                    for (int i=0; i<particles.getSize(); i++) {
                        *(Tptcl*)particle_adr[i] = particle_data[i];
                    }
                }
                else {
                    for (int i=0; i<particles.getSize(); i++) {
                        Tptcl pc = particle_data[i];

                        pc.pos[0] = particle_data[i].pos[0] + particles.cm.pos[0];
                        pc.pos[1] = particle_data[i].pos[1] + particles.cm.pos[1];
                        pc.pos[2] = particle_data[i].pos[2] + particles.cm.pos[2];

                        pc.vel[0] = particle_data[i].vel[0] + particles.cm.vel[0];
                        pc.vel[1] = particle_data[i].vel[1] + particles.cm.vel[1];
                        pc.vel[2] = particle_data[i].vel[2] + particles.cm.vel[2];
                    
                        *(Tptcl*)particle_adr[i] = pc;
                    }
                }
            }
            else {
                //! iteration function using binarytree
                if (particles.isOriginFrame()) {
                    Float pos_cm = {0.0, 0.0, 0.0};
                    Float vel_cm = {0.0, 0.0, 0.0};
                    writeBackParticlesOriginFrameIter(pos_cm, vel_cm, bin_root);
                }
                else {
                    Float* vel_cm = &(particles.cm.vel[0]);
                    Float* pos_cm = &(particles.cm.pos[0]);
                    writeBackParticlesOriginFrameIter(pos_cm, vel_cm, bin_root);
                }
            }
        }

#else
        //! write back particles to original address
        /*! If particles are in center-of-the-mass frame, write back the particle in original frame but not modify local copies to avoid roundoff error
         */
        template <class Tptcl>
        void writeBackParticlesOriginFrame() {
            ASSERT(particles.getMode()==COMM::ListMode::copy);
            auto* particle_adr = particles.getOriginAddressArray();
            auto* particle_data= particles.getDataAddress();
            if (particles.isOriginFrame()) {
                for (int i=0; i<particles.getSize(); i++) {
                    *(Tptcl*)particle_adr[i] = particle_data[i];
                }
            }
            else {
                for (int i=0; i<particles.getSize(); i++) {
                    Tptcl pc = particle_data[i];

                    pc.pos[0] = particle_data[i].pos[0] + particles.cm.pos[0];
                    pc.pos[1] = particle_data[i].pos[1] + particles.cm.pos[1];
                    pc.pos[2] = particle_data[i].pos[2] + particles.cm.pos[2];

                    pc.vel[0] = particle_data[i].vel[0] + particles.cm.vel[0];
                    pc.vel[1] = particle_data[i].vel[1] + particles.cm.vel[1];
                    pc.vel[2] = particle_data[i].vel[2] + particles.cm.vel[2];
                    
                    *(Tptcl*)particle_adr[i] = pc;
                }
            }
        }
#endif

        //! Get current integrated time
        /*! \return the internal integrated time. This is the clock used by all internal
          physics: calcSlowDownPert extrapolates particle positions with
          _time - particle.time, which requires _time and particle.time to be in the same
          (internal) frame. Do NOT add info.time_offset here: once the time origin is
          re-anchored (shiftTimeOrigin) the offset grows and this would produce huge
          prediction intervals, corrupting the slowdown/perturbation. The real (physical)
          time is time_ + info.time_offset and is only reported at the interface (e.g.
          bin_interrupt).
         */
        Float getTime() const {
            return time_;
        }

        //! Shift the internal time origin
        /*! Subtract _dt from the internal integrated time and all internal time stamps,
          and add it to info.time_offset, so that the physical time (getTime()) is unchanged
          while the internal clock stays small. Used by the outer (Hermite) integrator to
          periodically re-anchor the clock and avoid the machine round-off limit
          (eps*|time|) degrading over very long runs.
          @param[in] _dt: shift amount, must be a multiple of the outer block step (dt_min)
         */
        void shiftTimeOrigin(const Float _dt) {
            time_ -= _dt;
            info.time_offset += _dt;
            // shift internal time stamps consistently
            particles.cm.time -= _dt;
            for (int i=0; i<info.binarytree.getSize(); i++) {
                info.binarytree[i].stab_check_time -= _dt;
                info.binarytree[i].slowdown.shiftTime(_dt);
            }
        }

        //! Get current kinetic energy
        /*! \return current kinetic energy
         */
        Float getEkin() const {
            return ekin_;
        }

        //! Get current potential energy
        /*! \return current potetnial energy (negative value for bounded systems)
         */
        Float getEpot() const {
            return epot_;
        }

        //! Get current total integrated energy 
        /*! \return total integrated energy 
         */
        Float getEtotRef() const {
            return etot_ref_;
        }

        //! Get current total energy from ekin and epot
        /*! \return total integrated energy 
         */
        Float getEtot() const {
            return ekin_ + epot_;
        }

        //! get perturbation potential energy
        /*! \return perturbation potential energy
         */
        Float getEpert() const {
            Float epert=0.0;
            int n_particle = particles.getSize();
            for (int i=0; i<n_particle; i++) {
                epert += force_[i].pot_pert*particles[i].mass;
            }
            return epert;
        }

        //! get energy error 
        /*! \return energy error
         */
        Float getEnergyError() const {
            return ekin_ + epot_ - etot_ref_;
        }

        //! get energy error from backup data
        Float getEnergyErrorFromBackup(Float* _bk) const {
            return -_bk[1] + _bk[2] + _bk[3];
        }

        //! get integrated energy from backup data
        Float getEtotRefFromBackup(Float* _bk) const {
            return _bk[1];
        }

        //! get total energy from backup data (ekin+epot)
        Float getEtotFromBackup(Float* _bk) const {
            return _bk[2] + _bk[3];
        }

        //! reset cumulative energy/hamiltonian change due to interruption
        void resetDEChangeBinaryInterrupt() {
            de_change_interrupt_ = 0.0;
            dH_change_interrupt_ = 0.0;
        }

        //! get cumulative energy change due to interruption
        Float getDEChangeBinaryInterrupt() const {
            return de_change_interrupt_;
        }

        //! get cumulative hamiltonian change due to interruption
        Float getDHChangeBinaryInterrupt() const {
            return dH_change_interrupt_;
        }

        //! get Hamiltonian
        Float getH(bool return_approx = false) const {
//#ifdef AR_TTL
            //return (ekin_ - etot_ref_)/gt_drift_inv_ + epot_/gt_kick_inv_;
            //return (ekin_ + epot_ - etot_ref_)/gt_kick_inv_;
///#else
            if (return_approx)
                return (ekin_ + epot_ - etot_ref_)/epot_;
            else
                return manager->interaction.calcH(ekin_ - etot_ref_, epot_);
//#endif
        }

        //! get Hamiltonian from backup data
        /*! Use the same formula as getH(): the per-step |H - H_bk| check in
          integrateToTime must measure the Hamiltonian change of one step. The
          old AR_TTL branch returned a TTL-form H ((e+U-Eref)/gt_kick_inv) while
          the live getH() returns the calcH (LogH) form; with the mismatch,
          |H - H_bk| contains a constant offset between the two expressions
          (same energy error divided by |U| vs gt_kick_inv) that no ds reduction
          can remove, so the adaptive loop reduced ds without a lower bound
          until it underflowed to exactly zero (ASSERT(_ds>0); unstable triple,
          -m full, BTLogH+TTL).
         */
        Float getHFromBackup(Float* _bk) const {
            Float& etot_ref =_bk[1];
            Float& ekin = _bk[2];
            Float& epot = _bk[3];
            return manager->interaction.calcH(ekin - etot_ref, epot);
        }

#ifdef AR_SLOWDOWN_TREE
        //! reset cumulative energy change due to slowdown change
        void resetDESlowDownChangeCum() {
            de_sd_change_cum_ = 0.0;
            dH_sd_change_cum_ = 0.0;
        }

        //! get cumulative energy change due to slowdown change
        Float getDESlowDownChangeCum() const {
            return de_sd_change_cum_;
        }

        //! get cumulative hamiltonian change due to slowdown change
        Float getDHSlowDownChangeCum() const {
            return dH_sd_change_cum_;
        }

        //! reset cumulative energy change due to interruption
        void resetDESlowDownChangeBinaryInterrupt() {
            de_sd_change_interrupt_ = 0.0;
            dH_sd_change_interrupt_ = 0.0;
        }

        //! get cumulative energy change due to interruption
        Float getDESlowDownChangeBinaryInterrupt() const {
            return de_sd_change_interrupt_;
        }

        //! get cumulative hamiltonian change due to interruption
        Float getDHSlowDownChangeBinaryInterrupt() const {
            return dH_sd_change_interrupt_;
        }

        //! Get current kinetic energy with inner slowdown
        /*! \return current kinetic energy with inner slowdown
         */
        Float getEkinSlowDown() const {
            return ekin_sd_;
        }

        //! Get current potential energy with inner slowdown
        /*! \return current potetnial energy with inner slowdown (negative value for bounded systems)
         */
        Float getEpotSlowDown() const {
            return epot_sd_;
        }

        //! Get current total integrated energy with inner slowdown
        /*! \return total integrated energy with inner slowdown
         */
        Float getEtotSlowDownRef() const {
            return etot_sd_ref_;
        }

        //! Get current total energy with inner slowdown from ekin_sdi and epot_sdi
        /*! \return total energy with inner slowdown
         */
        Float getEtotSlowDown() const {
            return ekin_sd_ + epot_sd_;
        }

        //! (2026-12-18) a-priori round-off floor of the per-step sd-energy error monitor
        /*! The monitor forms E_sd from GROUP-FRAME coordinates: a pair term
            U_ij = G m_i m_j / |x_i - x_j| inherits the coordinate rounding
            eps*|x_k| of both members, i.e. a relative error
            eps*(|x_i|+|x_j|)/r_ij. For a tight pair far from the frame origin
            this is amplified by |x|/r (1e6-1e7 at the pericenter of a
            near-parabolic binary inside a group); the consecutive-step
            difference decorrelates, giving a per-step |dE_sd| noise that a
            ds reduction cannot remove. The factor 8 covers the measured
            spread (noise up to twice the 2*eps estimate).
            Evaluated only when the raw error is above the tolerance.
            \return floor of |dE_sd| / max(|etot_sd_ref|, |epot_sd|), kappa-invariant; 0 in USE_CM_FRAME builds (relative coordinates, no cancellation) and for <= 1 massive particle
         */
        Float calcEnergyRoundoffFloor() const {
#ifdef USE_CM_FRAME
            return Float(0.0);
#else
            const Float G = manager->interaction.gravitational_constant;
            const int n = particles.getSize();
#ifdef AR_SLOWDOWN_TREE
            const Float escale = std::max(abs(etot_sd_ref_), abs(epot_sd_));
            const Float sd_scale = (epot_!=Float(0.0)) ? epot_sd_/epot_ : Float(1.0);
#else
            const Float escale = std::max(abs(etot_ref_), abs(epot_));
            const Float sd_scale = 1.0;
#endif
            if (!(escale>Float(0.0))) return Float(0.0);
            Float amp = 0.0;
            // indexed access: pos is a Float[3] for SDAR particles and a
            // ParticleSimulator::F64vec for PeTar's hard particles
            for (int i=0; i<n; i++) {
                const Float mi = particles[i].mass;
                Float xi2 = 0.0;
                for (int c=0; c<3; c++) xi2 += particles[i].pos[c]*particles[i].pos[c];
                for (int j=i+1; j<n; j++) {
                    Float r2 = 0.0, xj2 = 0.0;
                    for (int c=0; c<3; c++) {
                        const Float dr = particles[j].pos[c]-particles[i].pos[c];
                        r2 += dr*dr;
                        xj2 += particles[j].pos[c]*particles[j].pos[c];
                    }
                    if (!(r2>Float(0.0))) continue;
                    const Float r = sqrt(r2);
                    const Float u_sd = G*mi*particles[j].mass/r*sd_scale;
                    amp = std::max(amp, abs(u_sd/escale)*(sqrt(xi2)+sqrt(xj2))/r);
                }
            }
            return Float(8.0)*std::numeric_limits<Float>::epsilon()*amp;
#endif
        }

        //! get energy error with inner slowdown
        /*! \return energy error with inner slowdown
         */
        Float getEnergyErrorSlowDown() const {
            return ekin_sd_ + epot_sd_ - etot_sd_ref_;
        }

        //! get energy error with inner slowdown from backup data 
        Float getEnergyErrorSlowDownFromBackup(Float* _bk) const {
            return -_bk[6] + _bk[7] + _bk[8];
        }

        //! get slowdown Hamiltonian
        Float getHSlowDown(bool return_approx = false) const {
//#ifdef AR_TTL
            //return (ekin_sd_ - etot_sd_ref_)/gt_drift_inv_ + epot_sd_/gt_kick_inv_;
//            return (ekin_sd_ + epot_sd_ - etot_sd_ref_)/gt_kick_inv_;
//#else
            if (return_approx)
                return (ekin_sd_ + epot_sd_ - etot_sd_ref_)/epot_sd_;
            else
                return manager->interaction.calcH(ekin_sd_ - etot_sd_ref_, epot_sd_);
//#endif
        }

        //! get slowdown Hamiltonian from backup data
        /*! Use the same formula as getHSlowDown() (calcH); see getHFromBackup
          for why the backup and live evaluators must agree.
         */
        Float getHSlowDownFromBackup(Float* _bk) const {
            Float& etot_sd_ref =_bk[6];
            Float& ekin_sd = _bk[7];
            Float& epot_sd = _bk[8];
            return manager->interaction.calcH(ekin_sd - etot_sd_ref, epot_sd);
        }

        //! get integrated energy with inner slowdown from backup data
        Float getEtotSlowDownRefFromBackup(Float* _bk) const {
            return _bk[6];
        }

        //! get energy with inner slowdown from backup data (ekin_sdi + epot_sdi)
        Float getEtotSlowDownFromBackup(Float* _bk) const {
            return _bk[7] + _bk[8];
        }

#endif

        //! get backup data size
        int getBackupDataSize() const {
            int bk_size = 6;
#ifdef AR_SLOWDOWN_TREE
            bk_size += 7; 
            //bk_size += SlowDown::getBackupDataSize();
#endif
#ifdef AR_TTL
            bk_size += 2;
#endif
            bk_size += particles.getSize()*6;
#ifdef USE_CM_FRAME
            bk_size += info.binarytree.getSize()*6;
#endif
#ifdef AR_KDK_PERT
            bk_size += force_.getSize()*3;
#endif
            return bk_size;
        }

        //! Backup integration data 
        /*! Backup $time_, $etot_, $ekin_, $epot_, $gt_drift_, $gt_kick_inv_, #particles, $slowdown to one Float data array
          \return backup array size
        */
        int backupIntData(Float* _bk) {
            int bk_size=0;
            _bk[bk_size++] = time_;       //0
            _bk[bk_size++] = etot_ref_;   //1
            _bk[bk_size++] = ekin_;       //2
            _bk[bk_size++] = epot_;       //3 
            _bk[bk_size++] = de_change_interrupt_;     //4
            _bk[bk_size++] = dH_change_interrupt_;     //5
#ifdef AR_SLOWDOWN_TREE
            _bk[bk_size++] = etot_sd_ref_; //6
            _bk[bk_size++] = ekin_sd_;     //7
            _bk[bk_size++] = epot_sd_;     //8
            _bk[bk_size++] = de_sd_change_cum_; //9
            _bk[bk_size++] = dH_sd_change_cum_; //10
            _bk[bk_size++] = de_sd_change_interrupt_; //11
            _bk[bk_size++] = dH_sd_change_interrupt_; //12
#endif

#ifdef AR_TTL
            _bk[bk_size++] = gt_drift_inv_;  //13 / 6
            _bk[bk_size++] = gt_kick_inv_;   //14 / 7
#endif

            for (int i=0; i<particles.getSize(); i++) {
                auto& pos = particles[i].pos;
                auto& vel = particles[i].vel;
                _bk[bk_size++] = pos[0];
                _bk[bk_size++] = pos[1];
                _bk[bk_size++] = pos[2];
                _bk[bk_size++] = vel[0];
                _bk[bk_size++] = vel[1];
                _bk[bk_size++] = vel[2];
            }

#ifdef USE_CM_FRAME
            std::function<void(AR::BinaryTree<Tparticle>&)> backupCMPosVelIter = [&](AR::BinaryTree<Tparticle>& _bin) {
                _bk[bk_size++] = _bin.pos[0];
                _bk[bk_size++] = _bin.pos[1];
                _bk[bk_size++] = _bin.pos[2];
                _bk[bk_size++] = _bin.vel[0];
                _bk[bk_size++] = _bin.vel[1];
                _bk[bk_size++] = _bin.vel[2];
                for (int k=0; k<2; k++) {
                    if (_bin.isMemberTree(k)) {
                        auto* bink = _bin.getMemberAsTree(k);
                        backupCMPosVelIter(*bink);
                    } 
                }
            };
            backupCMPosVelIter(info.getBinaryTreeRoot());
#endif

#ifdef AR_KDK_PERT
            for (int i=0; i<force_.getSize(); i++) {
                _bk[bk_size++] = force_[i].acc_pert[0];
                _bk[bk_size++] = force_[i].acc_pert[1];
                _bk[bk_size++] = force_[i].acc_pert[2];
            }
#endif
//#ifdef AR_SLOWDOWN_TREE
//            bk_size += info.getBinaryTreeRoot().slowdown.backup(&_bk[bk_size]); // slowdownfactor
//#endif
            return bk_size;
        }

        //! Restore integration data
        /*! restore $time_, $etot_, $ekin_, $epot_, $gt_drift_, $gt_kick_inv_, #particles, $slowdown from one Float data array
          \return backup array size
        */
        int restoreIntData(Float* _bk) {
            int bk_size = 0;
            time_     = _bk[bk_size++];
            etot_ref_ = _bk[bk_size++];
            ekin_     = _bk[bk_size++];
            epot_     = _bk[bk_size++];
            de_change_interrupt_= _bk[bk_size++];
            dH_change_interrupt_= _bk[bk_size++];

#ifdef AR_SLOWDOWN_TREE
            etot_sd_ref_ = _bk[bk_size++];
            ekin_sd_     = _bk[bk_size++];
            epot_sd_     = _bk[bk_size++];

            de_sd_change_cum_= _bk[bk_size++];
            dH_sd_change_cum_= _bk[bk_size++];
            de_sd_change_interrupt_= _bk[bk_size++];
            dH_sd_change_interrupt_= _bk[bk_size++];
#endif
#ifdef AR_TTL
            gt_drift_inv_  = _bk[bk_size++];
            gt_kick_inv_   = _bk[bk_size++];
#endif

            //! restore member particle position and velocity
            for (int i=0; i<particles.getSize(); i++) {
                auto& pos = particles[i].pos;
                auto& vel = particles[i].vel;
                pos[0] = _bk[bk_size++];
                pos[1] = _bk[bk_size++];
                pos[2] = _bk[bk_size++];
                vel[0] = _bk[bk_size++];
                vel[1] = _bk[bk_size++];
                vel[2] = _bk[bk_size++];
            }

#ifdef USE_CM_FRAME
            std::function<void(AR::BinaryTree<Tparticle>&)> restoreCMPosVelIter = [&](AR::BinaryTree<Tparticle>& _bin) {
                _bin.pos[0] = _bk[bk_size++];
                _bin.pos[1] = _bk[bk_size++];
                _bin.pos[2] = _bk[bk_size++];
                _bin.vel[0] = _bk[bk_size++];
                _bin.vel[1] = _bk[bk_size++];
                _bin.vel[2] = _bk[bk_size++];
                for (int k=0; k<2; k++) {
                    if (_bin.isMemberTree(k)) {
                        auto* bink = _bin.getMemberAsTree(k);
                        restoreCMPosVelIter(*bink);
                    } 
                }
            };
            restoreCMPosVelIter(info.getBinaryTreeRoot());
#endif      

#ifdef AR_KDK_PERT
            for (int i=0; i<force_.getSize(); i++) {
                force_[i].acc_pert[0] = _bk[bk_size++];
                force_[i].acc_pert[1] = _bk[bk_size++];
                force_[i].acc_pert[2] = _bk[bk_size++];
            }
#endif
//#ifdef AR_SLOWDOWN_TREE
//            bk_size += info.getBinaryTreeRoot().slowdown.restore(&_bk[bk_size]);
//#endif
            return bk_size;
        }

#ifdef AR_TTL
        //! Get integrated inverse time transformation factor
        /*! In TTF case, it is calculated by integrating \f$ \frac{dg}{dt} = \sum_k \frac{\partial g}{\partial \vec{r_k}} \bullet \vec{v_k} \f$.
          Notice last step is the sub-step in one symplectic loop
          \return inverse time transformation factor for drift
        */
        Float getGTDriftInv() const {
            return gt_drift_inv_;
        }
#endif

        //! print group information 
        /*! Message, Number of members, time, binary tree printing iteration
            @param[in] _type: 0: new group (if pair id is same, no printing); 1: end group (always print and reset pair id)
            @param[in,out] _group_out: group-output manager
            @param[in] _width: print width (ascii mode only)
            @param[in] _pcm: center of mass particle to calculate origin position and velocity, if NULL, assume cm pos and vel are zero
        */
        template<class Tptcl>
        void printGroupInfo(const int _type, GroupInfoOutput& _group_out, const int _width, const Tptcl* _pcm=NULL) {
            auto& bin_root = info.getBinaryTreeRoot();
            //auto* p1 = bin_root.getLeftMember();
            //auto* p2 = bin_root.getRightMember();
            const int n_member = bin_root.getMemberN();

            Float pos_cm[3], vel_cm[3];
            auto& pcm_loc = particles.cm;
            if (_pcm!=NULL) {
                pos_cm[0] = pcm_loc.pos[0] + _pcm->pos[0];
                pos_cm[1] = pcm_loc.pos[1] + _pcm->pos[1];
                pos_cm[2] = pcm_loc.pos[2] + _pcm->pos[2];
                vel_cm[0] = pcm_loc.vel[0] + _pcm->vel[0];
                vel_cm[1] = pcm_loc.vel[1] + _pcm->vel[1];
                vel_cm[2] = pcm_loc.vel[2] + _pcm->vel[2];
            }
            else {
                pos_cm[0] = pcm_loc.pos[0]; 
                pos_cm[1] = pcm_loc.pos[1]; 
                pos_cm[2] = pcm_loc.pos[2]; 
                vel_cm[0] = pcm_loc.vel[0]; 
                vel_cm[1] = pcm_loc.vel[1]; 
                vel_cm[2] = pcm_loc.vel[2]; 
            }
#pragma omp critical
            {
                auto& fout = _group_out.getStream(n_member);
                if (_group_out.isBinary()) {
                    const Float time_group = time_ + info.time_offset;
                    fout.write(reinterpret_cast<const char*>(&_type), sizeof(_type));
                    fout.write(reinterpret_cast<const char*>(&n_member), sizeof(n_member));
                    fout.write(reinterpret_cast<const char*>(&time_group), sizeof(time_group));
                    fout.write(reinterpret_cast<const char*>(pos_cm), sizeof(Float)*3);
                    fout.write(reinterpret_cast<const char*>(vel_cm), sizeof(Float)*3);
                    bin_root.printBinaryTreeIterBinary(fout);
                }
                else {
                    const int precision = _group_out.getAsciiPrecision();
                    fout<<std::setprecision(precision);
                    fout<<std::setw(_width)<<_type
                        <<std::setw(_width)<<n_member
                        <<std::setw(_width)<<time_ + info.time_offset;
                    fout<<std::setw(_width)<<pos_cm[0]
                        <<std::setw(_width)<<pos_cm[1]
                        <<std::setw(_width)<<pos_cm[2]
                        <<std::setw(_width)<<vel_cm[0]
                        <<std::setw(_width)<<vel_cm[1]
                        <<std::setw(_width)<<vel_cm[2];
                    bin_root.printBinaryTreeIterAscii(fout, _width);
                    fout<<std::endl;
                }
            }
            //if (_type==0) { // register pair id to avoid repeating printing
            //    p1->setBinaryPairID(p2->id);
            //    p2->setBinaryPairID(p1->id);
            //}
            //else { // break case reset pair id
            //    p1->setBinaryPairID(0);
            //    p2->setBinaryPairID(0);
            //}
        }

        //! print titles of class members using column style
        /*! print titles of class members in one line for column style
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width 
          @param[in] _n_sd: slowdown inner group
        */
        void printColumnTitleAscii(std::ostream & _fout, const int _width=20, const int _n_sd=0) {
            _fout<<std::setw(_width)<<"Time"
                 <<std::setw(_width)<<"dE"
                 <<std::setw(_width)<<"Etot"
                 <<std::setw(_width)<<"Ekin"
                 <<std::setw(_width)<<"Epot"
                 <<std::setw(_width)<<"Gt_drift"
                 <<std::setw(_width)<<"H"
#ifdef AR_PRINT_H_APPROX
                 <<std::setw(_width)<<"H_approx"
#endif
                 <<std::setw(_width)<<"dE_intr"
                 <<std::setw(_width)<<"dH_intr";
            perturber.printColumnTitleAscii(_fout, _width);
            info.printColumnTitleAscii(_fout, _width);
#ifdef AR_G_FUNC
            _fout<<std::setw(_width)<<"g_func";
#endif
            profile.printColumnTitleAscii(_fout, _width);
#ifdef AR_SLOWDOWN_TREE
            _fout<<std::setw(_width)<<"dE_SD" 
                 <<std::setw(_width)<<"Etot_SD" 
                 <<std::setw(_width)<<"Ekin_SD" 
                 <<std::setw(_width)<<"Epot_SD"
                 <<std::setw(_width)<<"dE_SDC_cum" 
                 <<std::setw(_width)<<"dH_SDC_cum"
                 <<std::setw(_width)<<"dE_SDC_intr" 
                 <<std::setw(_width)<<"dH_SDC_intr"; 
            _fout<<std::setw(_width)<<"N_SD";
            for (int i=0; i<_n_sd; i++) {
                _fout<<std::setw(_width)<<"I1"
                     <<std::setw(_width)<<"I2";
                SlowDown::printColumnTitleAscii(_fout, _width);
            }
#endif
            particles.printColumnTitleAscii(_fout, _width);
        }

        //! print data of class members using column style
        /*! print data of class members in one line for column style. Notice no newline is printed at the end
          @param[out] _fout: std::ostream output object
          @param[in] _width: print width 
          @param[in] _n_sd: slowdown inner group
        */
        void printColumnAscii(std::ostream & _fout, const int _width=20, const int _n_sd=0){
            _fout<<std::setw(_width)<<getTime()
                 <<std::setw(_width)<<getEnergyError()
                 <<std::setw(_width)<<etot_ref_
                 <<std::setw(_width)<<ekin_
                 <<std::setw(_width)<<epot_
#ifdef AR_SLOWDOWN_TREE
#ifdef AR_TTL
                 <<std::setw(_width)<<1.0/gt_drift_inv_
#else
                 <<std::setw(_width)<<1.0/manager->interaction.calcGTDriftInv(ekin_sd_-etot_sd_ref_)
#endif
                 <<std::setw(_width)<<getHSlowDown()
#ifdef AR_PRINT_H_APPROX
                 <<std::setw(_width)<<getHSlowDown(true)
#endif
#else
#ifdef AR_TTL
                 <<std::setw(_width)<<1.0/gt_drift_inv_
#else
                 <<std::setw(_width)<<1.0/manager->interaction.calcGTDriftInv(ekin_-etot_ref_)
#endif
                 <<std::setw(_width)<<getH()
#ifdef AR_PRINT_H_APPROX
                 <<std::setw(_width)<<getH(true)
#endif
#endif
                 <<std::setw(_width)<<de_change_interrupt_
                 <<std::setw(_width)<<dH_change_interrupt_;
            perturber.printColumnAscii(_fout, _width);
            info.printColumnAscii(_fout, _width);
#ifdef AR_G_FUNC
            _fout<<std::setw(_width)<<(int)g_func_on;
#endif
            profile.printColumnAscii(_fout, _width);
#ifdef AR_SLOWDOWN_TREE
            _fout<<std::setw(_width)<<getEnergyErrorSlowDown()
                 <<std::setw(_width)<<etot_sd_ref_ 
                 <<std::setw(_width)<<ekin_sd_ 
                 <<std::setw(_width)<<epot_sd_
                 <<std::setw(_width)<<de_sd_change_cum_
                 <<std::setw(_width)<<dH_sd_change_cum_
                 <<std::setw(_width)<<de_sd_change_interrupt_
                 <<std::setw(_width)<<dH_sd_change_interrupt_;
            SlowDown sd_empty;
            int n_sd_now = info.binarytree.getSize();
            _fout<<std::setw(_width)<<n_sd_now;
            for (int i=0; i<_n_sd; i++) {
                if (i<n_sd_now) {
                    _fout<<std::setw(_width)<<info.binarytree[i].getMemberIndex(0)
                         <<std::setw(_width)<<info.binarytree[i].getMemberIndex(1);
                    info.binarytree[i].slowdown.printColumnAscii(_fout, _width);
                }
                else {
                    _fout<<std::setw(_width)<<-1
                         <<std::setw(_width)<<-1;
                    sd_empty.printColumnAscii(_fout, _width);
                }
            }
#endif
#ifdef USE_CM_FRAME
            _fout<<std::setw(_width)<<particles.getSize();
            particles.cm.printColumnAscii(_fout, _width);
            info.getBinaryTreeRoot().printMemberIter(_fout, _width);
#else                
            particles.printColumnAscii(_fout, _width);
#endif            
        }

        //! write class data with BINARY format
        /*! @param[in] _fout: file IO for write
         */
        void writeBinary(FILE *_fout) {
            fwrite(&time_, sizeof(Float), 1, _fout);
            fwrite(&etot_ref_, sizeof(Float), 1, _fout);
            fwrite(&ekin_, sizeof(Float), 1, _fout);
            fwrite(&epot_, sizeof(Float), 1, _fout);
#ifdef AR_TTL
            fwrite(&gt_drift_inv_, sizeof(Float), 1, _fout);
#endif
            int size = force_.getSize();
            fwrite(&size, sizeof(int), 1, _fout);
            for (int i=0; i<size; i++) force_[i].writeBinary(_fout);

#ifdef USE_CM_FRAME
            int n_particle = particles.getSize();
            fwrite(&n_particle, sizeof(int), 1, _fout);
            info.getBinaryTreeRoot().writeMemberBinaryIter(_fout);
#else
            particles.writeBinary(_fout);
#endif            
            perturber.writeBinary(_fout);
            info.writeBinary(_fout);
            profile.writeBinary(_fout);
        }

        void printColumnBinary(std::ostream& _fout) {
            _fout.write(reinterpret_cast<const char*>(&time_), sizeof(Float));
            _fout.write(reinterpret_cast<const char*>(&etot_ref_), sizeof(Float));
            _fout.write(reinterpret_cast<const char*>(&ekin_), sizeof(Float));
            _fout.write(reinterpret_cast<const char*>(&epot_), sizeof(Float));
#ifdef AR_TTL
            _fout.write(reinterpret_cast<const char*>(&gt_drift_inv_), sizeof(Float));
#endif
            int size = force_.getSize();
            _fout.write(reinterpret_cast<const char*>(&size), sizeof(int));
            for (int i=0; i<size; i++) force_[i].printColumnBinary(_fout);

#ifdef USE_CM_FRAME
            int n_particle = particles.getSize();
            _fout.write(reinterpret_cast<const char*>(&n_particle), sizeof(int));
            info.getBinaryTreeRoot().writeMemberBinaryIter(_fout);
#else
            particles.printColumnBinary(_fout);
#endif
            perturber.printColumnBinary(_fout);
            info.printColumnBinary(_fout);
            profile.printColumnBinary(_fout);
        }

        //! read class data with BINARY format and initial the array
        /*! @param[in] _fin: file IO for read
         */
        void readBinary(FILE *_fin) {
            size_t rcount = fread(&time_, sizeof(Float), 1, _fin);
            rcount += fread(&etot_ref_, sizeof(Float), 1, _fin);
            rcount += fread(&ekin_, sizeof(Float), 1, _fin);
            rcount += fread(&epot_, sizeof(Float), 1, _fin);
            if (rcount<4) {
                std::cerr<<"Error: Data reading fails! requiring data number is 4, only obtain "<<rcount<<".\n";
                abort();
            }
#ifdef AR_TTL
            rcount = fread(&gt_drift_inv_, sizeof(Float), 1, _fin);
            if (rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
#endif
            int size;
            rcount = fread(&size, sizeof(int),1, _fin);
            if(rcount<1) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1, only obtain "<<rcount<<".\n";
                abort();
            }
            if(size<0) {
                std::cerr<<"Error: array size <0 "<<size<<"<=0!\n";
                abort();
            }
            if (size>0) {
                force_.setMode(COMM::ListMode::local);
                force_.reserveMem(size);
                force_.resizeNoInitialize(size);
                for (int i=0; i<size; i++) force_[i].readBinary(_fin);
            }
            
            particles.setMode(COMM::ListMode::local);
            particles.readBinary(_fin);
            perturber.readBinary(_fin);
            info.readBinary(_fin);
            profile.readBinary(_fin);
        }

        void readBinary(std::istream& _fin) {
            _fin.read(reinterpret_cast<char*>(&time_), sizeof(Float));
            _fin.read(reinterpret_cast<char*>(&etot_ref_), sizeof(Float));
            _fin.read(reinterpret_cast<char*>(&ekin_), sizeof(Float));
            _fin.read(reinterpret_cast<char*>(&epot_), sizeof(Float));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 4.\n";
                abort();
            }
#ifdef AR_TTL
            _fin.read(reinterpret_cast<char*>(&gt_drift_inv_), sizeof(Float));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
#endif
            int size;
            _fin.read(reinterpret_cast<char*>(&size), sizeof(int));
            if (!_fin) {
                std::cerr<<"Error: Data reading fails! requiring data number is 1.\n";
                abort();
            }
            if(size<0) {
                std::cerr<<"Error: array size <0 "<<size<<"<=0!\n";
                abort();
            }
            if (size>0) {
                force_.setMode(COMM::ListMode::local);
                force_.reserveMem(size);
                force_.resizeNoInitialize(size);
                for (int i=0; i<size; i++) force_[i].readBinary(_fin);
            }

            particles.setMode(COMM::ListMode::local);
            particles.readBinary(_fin);
            perturber.readBinary(_fin);
            info.readBinary(_fin);
            profile.readBinary(_fin);
        }

    };
}
