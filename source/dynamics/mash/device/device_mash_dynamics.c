/**
 * @file device_mash_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the MASH dynamics function on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#define _MASH_MAX_TRIAL_STEPS_ 1024

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/dynamics/mash_dynamics.h"
#include "../../../../include/dynamics/dynamics_kernel.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"
#include "../../../../include/util/util_dynamical_variables.h"
#include "../../../../include/numerical.h"

#include <complex.h>

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_
typedef double complex dcmplx;
#endif // _FLAG_DCMPLX_DEFINED_

#define _MASH_DYNAMICS_ ((struct mash_dynamics*)dynamics)
#define _MASH_DYNAMICS_SRC_ ((struct mash_dynamics*)dynamics_src)
#define _MASH_DYNAMICS_DST_ ((struct mash_dynamics*)dynamics_dst)
#define _MASH_SETUP_ ((struct setup_definition*)setup)
#define _MASH_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_mash_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_DEVICE_(dynamics,void,1,sizeof(struct mash_dynamics));
    return dynamics;
}

void device_mash_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    memcpy(dynamics_dst,dynamics_src,sizeof(struct mash_dynamics));

    return;
}

void device_mash_dynamics_deallocator(
    void* dynamics
) {
    free(_MASH_DYNAMICS_); dynamics = NULL;
    return;
}

int device_mash_dynamics_run(
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
) {

    int errorSignal = 0;

    // // * ---------------------------------------------------------- *
    // // * SKETCH OF DYNAMICS MASH                                    *
    // // * 0. Initialization of the active state                      *
    // // * -------- IF nStep == 0 RETURN ---------------------------- *
    // // * -------- ELSE FOR STEPS ---------------------------------- *
    // // * 1a. p <- p + dp/dt dt/2                                    *
    // // * 2b. q <- q + dq/dt dt                                      *
    // // * 3x. g <- exp(-iHdt) g                                      *
    // // * 30fs. calculate the active state and perform possible      *
    // // *       switching along NADC1 d                              *
    // // * 4a. p <- p + dp/dt dt/2                                    *
    // // * ---------------------------------------------------------- *

    // 0i. Initialization of the active state
    if(_MASH_SETUP_->flagActiveStateInitialized == 0) {

        // ! If the active state is not initialized, we initialize the active state in the dynamical function.
        // We set the flag to be "initialized" when entering this region.
        _MASH_SETUP_->flagActiveStateInitialized = 1;

        // ! We calculate the initial active state by choosing the maximized populated state.
        // ! NOTICE THAT the population is calculated by the corresponding definitions in the dynamics, namely here by the Ehrenfest definition.

        int _trialActiveState = 0;  // trial active state
        double _tempActivePop = 0.0, _tempPtrPop;  // temporary active population and pointer population
        for(int ek = 0; ek < _MASH_DYNAMICS_->nF; ek++) {

            // ! For each state we calculate the population defined by the Ehrenfest definition.

            _tempPtrPop = 0.5*creal(_MASH_DYNVAR_->locadiaElectronicg[ek]*conj(_MASH_DYNVAR_->locadiaElectronicg[ek]));

            // ! If the population is larger than the current maximum, we update the trial active state and the temporary active population.

            if(_tempPtrPop >= _tempActivePop) {
                _trialActiveState = ek;
                _tempActivePop = _tempPtrPop;
            }

        }

        // ! ... and the active state is defined as the maximum populated state.
        _MASH_DYNVAR_->locActiveState = _trialActiveState;

    }

    // ! If nStep == 0, the dynamics function is called to initialize the active state only, and is required to return directly.
    if(nStep == 0)
        return 0;

    device_AdiaDiabTransformationInner_kernel_dynamics(
        dynamical_variables,
        _MASH_SETUP_->representationDynamics,
        _MASH_SETUP_->representationDynamicsElectronic
    );

    for(long long int step = 0; step < nStep; step++) {
    
        // sketch of dynamics
        // 1a. p <- p + dp/dt dt/2
        // 2b. q <- q + dq/dt dt
        // 3x. g <- exp(-iHdt) g
        // 30fs. calculate the active state and perform possible switching. let us cast the momentum switching procedure for a start. (TODO)
        // 4a. p <- p + dp/dt dt/2

        // 1a. p <- p + dp/dt dt/2
        // 1a1. calculate the force acting on nuclear DOFs

        // ! Note that only the adiabatic representation is supported.
        // ! Only the active adiabatic force is calculated.
        for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++) {
            _MASH_DYNVAR_->locNuclearForce[nk] = -_MASH_DYNVAR_->locadiadV[_MASH_DYNVAR_->locActiveState*_MASH_DYNVAR_->nN+nk];
        }

        // 1a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MASH_SETUP_->timeStep/2.0);

        // 2b. q <- q + dq/dt dt
        // 2b1. update nuclear position
        device_updateCoordinate_kernel_dynamics(dynamical_variables,_MASH_SETUP_->timeStep);

        // 2b2. generate force field and corresponding adiabatic<->diabatic transformation
        _MASH_SETUP_->device_systemForceField(
            system,
            _MASH_DYNVAR_->locNuclearX,
            _MASH_DYNVAR_->locNuclearP,
            _MASH_DYNVAR_->locdiabPotential,
            _MASH_DYNVAR_->locdiabdV,
            _MASH_DYNVAR_->locadiaPotential,
            _MASH_DYNVAR_->locadiadV,
            _MASH_DYNVAR_->locNADC1
        );

        // /**
        //  * @brief Representation transformation after the force field is generated.
        //  * @note Note that the illegal transformation combinations are checked and precluded in this part.
        //  * 
        //  */
        
        if (_MASH_SETUP_->representationSystem == _REPRESENTATION_DIABATIC) {

            if(
                _MASH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_mash_dynamics_run(): device_generateTransformation_kernel_dynamics failed with return %d.\n",errorSignal);
                    return -1;
                }
            } else if (
                _MASH_SETUP_->representationDynamics == _REPRESENTATION_NONADC_DIABATIC
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics_nonadc(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_mash_dynamics_run(): device_generateTransformation_kernel_dynamics_nonadc failed with return %d.\n",errorSignal);
                    return -1;
                }
            }

        }

        // 3x. g <- exp(-iHdt) g
        // 3x1. prepare the effective Hamiltonian
        dcmplx* _buffer_Veff;
        dcmplx* _buffer_Ute;
        _SAFE_MALLOC_DEVICE_( _buffer_Veff,dcmplx,_MASH_DYNVAR_->nF*_MASH_DYNVAR_->nF,sizeof(dcmplx));
        _SAFE_MALLOC_DEVICE_( _buffer_Ute,dcmplx,_MASH_DYNVAR_->nF*_MASH_DYNVAR_->nF,sizeof(dcmplx));
        if(_MASH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC) {
            
            // The following code is equivalent to the following line,
            // for(int emn = 0; emn < _MASH_DYNVAR_->nF*_MASH_DYNVAR_->nF; emn++) {
            //     _buffer_Veff[emn] = _MASH_DYNVAR_->locdiabPotential[emn];
            // }
            memcpy(_buffer_Veff,_MASH_DYNVAR_->locdiabPotential,_MASH_DYNVAR_->nF*_MASH_DYNVAR_->nF*sizeof(dcmplx));

        } else if (_MASH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC) {

            for(int en = 0; en < _MASH_DYNVAR_->nF; en++) {
                for(int ek = 0; ek < _MASH_DYNVAR_->nF; ek++) {
                    _buffer_Veff[en*_MASH_DYNVAR_->nF+ek] = (en==ek)?_MASH_DYNVAR_->locadiaPotential[en]:0.0;
                    for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++)
                        _buffer_Veff[en*_MASH_DYNVAR_->nF+ek] += -I*_MASH_DYNVAR_->locNuclearP[nk]/_MASH_DYNVAR_->locNuclearMass[nk]*_MASH_DYNVAR_->locNADC1[en*_MASH_DYNVAR_->nF*_MASH_DYNVAR_->nN+ek*_MASH_DYNVAR_->nN+nk];
                }
            }
            
        }
        
        // 3x2. cast the evolution of electronic coefficients
        errorSignal = device_calculateunitary_evolution_matrix_kernel_dynamics(
            dynamical_variables,
            _buffer_Veff,
            _MASH_SETUP_->timeStep,
            _buffer_Ute
        );
        if(errorSignal != 0) {
            printf("[ERROR] device_mash_dynamics_run(): device_calculateunitary_evolution_matrix_kernel_dynamics failed with return %d.\n", errorSignal);
            return -1;
        }

        // for(int emn = 0; emn < _MASH_DYNVAR_->nF*_MASH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Veff[emn]),cimag(_buffer_Veff[emn]));
        // } printf("\n");
        // for(int emn = 0; emn < _MASH_DYNVAR_->nF*_MASH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Ute[emn]),cimag(_buffer_Ute[emn]));
        // } printf("\n");
        // for(int em = 0; em < _MASH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MASH_DYNVAR_->locdiabElectronicg[em]),cimag(_MASH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");

        device_updateElectronicg_kernel_dynamics(
            dynamical_variables,
            _buffer_Ute,
            _MASH_SETUP_->representationDynamicsElectronic
        );
        
        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _MASH_SETUP_->representationDynamicsElectronic,
            _MASH_SETUP_->representationDynamics
        );

        // for(int em = 0; em < _MASH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MASH_DYNVAR_->locdiabElectronicg[em]),cimag(_MASH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");
        
        _SAFE_FREE(_buffer_Veff);
        _SAFE_FREE(_buffer_Ute);

        // 3fs. calculate the active state and perform possible switching. let us cast the momentum switching procedure for a start.

        // 3fs.f calculate the active state.
        // ! The active state is defined to be the maximized populated state.
        int _trialActiveState = 0;
        double _tempActivePop = 0.0, _tempPtrPop;
        for(int ek = 0; ek < _MASH_DYNVAR_->nF; ek++) {
            _tempPtrPop = 0.5*creal(_MASH_DYNVAR_->locadiaElectronicg[ek]*conj(_MASH_DYNVAR_->locadiaElectronicg[ek]));
            if(_tempPtrPop >= _tempActivePop) {
                _trialActiveState = ek;
                _tempActivePop = _tempPtrPop;
            }
        }

        // 3fs.s try to perform the switching, and only after a succeeded switching can we update the active state.

        if(_MASH_DYNVAR_->locActiveState != _trialActiveState) {
            // ! In the MASH dynamics, the switching is decided by the NADC1.
            // ! We first calculate the momentum along NADC1: P_d = (P.d_{ij}/|d_{ij}|^2)d_{ij}, where d_{ij} is the NADC1 along the active state i and the trial state j.
            // ! Then we decide whether P_d^2/2M + E_active >=? E_trial.
            // ! If no...
            // !    Then P <- P - 2 P_d (i.e., the momentum is reflected along NADC1) and the active state is the locActiveState UNCHANGED.
            // ! If yes...
            // !    Then P <- P P_d (\sqrt{(T_active+E_active-E_trial)/T_active} - 1) (i.e., the momentum is rescaled along NADC1) and the active state is updated to the trial one.

            // ! Calculate the momentum projected onto NADC1
            dcmplx* _3fs_cursor_NADC1 = _MASH_DYNVAR_->locNADC1+_MASH_DYNVAR_->locActiveState*_MASH_DYNVAR_->nF*_MASH_DYNVAR_->nN+_trialActiveState*_MASH_DYNVAR_->nN;
            double _3fs_tempNADC1Norm = 0.0, _3fs_tempNADC1MomentumProj = 0.0;
            double* _3fs_momentum_along_NADC1;
            _SAFE_MALLOC_DEVICE_(_3fs_momentum_along_NADC1,double,_MASH_DYNVAR_->nN,sizeof(double));
            for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++) {
                _3fs_tempNADC1MomentumProj += creal(_MASH_DYNVAR_->locNuclearP[nk]*_3fs_cursor_NADC1[nk]);
                _3fs_tempNADC1Norm += creal(_3fs_cursor_NADC1[nk]*conj(_3fs_cursor_NADC1[nk]));
            }
            for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++) {
                _3fs_momentum_along_NADC1[nk] = _3fs_tempNADC1MomentumProj/_3fs_tempNADC1Norm*creal(_3fs_cursor_NADC1[nk]);
            }

            // ! Calculate the kinetic energy along NADC1 after switching
            double _3fs_tempKineticEnergyAlongNADC1 = 0.0, _3fs_tempKineticEnergyAlongNADC1AfterSwitching, _3fs_tempMomentumScale;
            for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++)
                _3fs_tempKineticEnergyAlongNADC1 += 0.5*_3fs_momentum_along_NADC1[nk]*_3fs_momentum_along_NADC1[nk]/_MASH_DYNVAR_->locNuclearMass[nk];
            _3fs_tempKineticEnergyAlongNADC1AfterSwitching = _3fs_tempKineticEnergyAlongNADC1+_MASH_DYNVAR_->locadiaPotential[_MASH_DYNVAR_->locActiveState]-_MASH_DYNVAR_->locadiaPotential[_trialActiveState];

            // ! Decide whether to switch
            if(_3fs_tempKineticEnergyAlongNADC1AfterSwitching >= 0) {
                // ! The switching is succeeded.
                // ! The active state is updated.
                _MASH_DYNVAR_->locActiveState = _trialActiveState;
                // ! The momentum is rescaled along NADC1.
                _3fs_tempMomentumScale = sqrt(_3fs_tempKineticEnergyAlongNADC1AfterSwitching/_3fs_tempKineticEnergyAlongNADC1);
                for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++)
                    _MASH_DYNVAR_->locNuclearP[nk] += _3fs_momentum_along_NADC1[nk]*(_3fs_tempMomentumScale-1.0);
            } else {
                // ! The switching is failed.
                // ! The active state is not updated.
                // ! The momentum is reflected.
                for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++)
                    _MASH_DYNVAR_->locNuclearP[nk] -= 2.0*_3fs_momentum_along_NADC1[nk];
            }

            // ! Free the momentum projected onto NADC1
            _SAFE_FREE(_3fs_momentum_along_NADC1);

        } else {
            // ! Nothing is done if the active state is not changed in the trial step.
        }
                
        // 4a. p <- p + dp/dt dt/2
        // calculate the mean field force
        // 4a1. calculate the force acting on nuclear DOFs
        
        // ! Note that only the adiabatic representation is supported.
        // ! Only the active adiabatic force is calculated.
        for(int nk = 0; nk < _MASH_DYNVAR_->nN; nk++) {
            _MASH_DYNVAR_->locNuclearForce[nk] = -_MASH_DYNVAR_->locadiadV[_MASH_DYNVAR_->locActiveState*_MASH_DYNVAR_->nN+nk];
        }

        // 4a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MASH_SETUP_->timeStep/2.0);

    }

    
    return 0;
}