/**
 * @file device_msmash_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the MS-MASH dynamics function on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#define _MSMASH_MAX_TRIAL_STEPS_ 1024

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/dynamics/msmash_dynamics.h"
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

#define _MSMASH_DYNAMICS_ ((struct msmash_dynamics*)dynamics)
#define _MSMASH_DYNAMICS_SRC_ ((struct msmash_dynamics*)dynamics_src)
#define _MSMASH_DYNAMICS_DST_ ((struct msmash_dynamics*)dynamics_dst)
#define _MSMASH_SETUP_ ((struct setup_definition*)setup)
#define _MSMASH_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_msmash_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_DEVICE_(dynamics,void,1,sizeof(struct msmash_dynamics));
    return dynamics;
}

void device_msmash_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    memcpy(dynamics_dst,dynamics_src,sizeof(struct msmash_dynamics));

    return;
}

void device_msmash_dynamics_deallocator(
    void* dynamics
) {
    free(_MSMASH_DYNAMICS_); dynamics = NULL;
    return;
}

int device_msmash_dynamics_run(
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
) {

    int errorSignal = 0;

    // // * ---------------------------------------------------------- *
    // // * SKETCH OF DYNAMICS MSMASH                                    *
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
    if(_MSMASH_SETUP_->flagActiveStateInitialized == 0) {

        // ! If the active state is not initialized, we initialize the active state in the dynamical function.
        // We set the flag to be "initialized" when entering this region.
        _MSMASH_SETUP_->flagActiveStateInitialized = 1;

        // ! We calculate the initial active state by choosing the maximized populated state.
        // ! NOTICE THAT the population is calculated by the corresponding definitions in the dynamics, namely here by the Ehrenfest definition.

        int _trialActiveState = 0;  // trial active state
        double _tempActivePop = 0.0, _tempPtrPop;  // temporary active population and pointer population
        for(int ek = 0; ek < _MSMASH_DYNAMICS_->nF; ek++) {

            // ! For each state we calculate the population defined by the Ehrenfest definition.

            _tempPtrPop = 0.5*creal(_MSMASH_DYNVAR_->locadiaElectronicg[ek]*conj(_MSMASH_DYNVAR_->locadiaElectronicg[ek]));

            // ! If the population is larger than the current maximum, we update the trial active state and the temporary active population.

            if(_tempPtrPop >= _tempActivePop) {
                _trialActiveState = ek;
                _tempActivePop = _tempPtrPop;
            }

        }

        // ! ... and the active state is defined as the maximum populated state.
        _MSMASH_DYNVAR_->locActiveState = _trialActiveState;

    }

    // ! If nStep == 0, the dynamics function is called to initialize the active state only, and is required to return directly.
    if(nStep == 0)
        return 0;

    device_AdiaDiabTransformationInner_kernel_dynamics(
        dynamical_variables,
        _MSMASH_SETUP_->representationDynamics,
        _MSMASH_SETUP_->representationDynamicsElectronic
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
        for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++) {
            _MSMASH_DYNVAR_->locNuclearForce[nk] = -_MSMASH_DYNVAR_->locadiadV[_MSMASH_DYNVAR_->locActiveState*_MSMASH_DYNVAR_->nN+nk];
        }

        // 1a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MSMASH_SETUP_->timeStep/2.0);

        // 2b. q <- q + dq/dt dt
        // 2b1. update nuclear position
        device_updateCoordinate_kernel_dynamics(dynamical_variables,_MSMASH_SETUP_->timeStep);

        // 2b2. generate force field and corresponding adiabatic<->diabatic transformation
        _MSMASH_SETUP_->device_systemForceField(
            system,
            _MSMASH_DYNVAR_->locNuclearX,
            _MSMASH_DYNVAR_->locNuclearP,
            _MSMASH_DYNVAR_->locdiabPotential,
            _MSMASH_DYNVAR_->locdiabdV,
            _MSMASH_DYNVAR_->locadiaPotential,
            _MSMASH_DYNVAR_->locadiadV,
            _MSMASH_DYNVAR_->locNADC1
        );

        // /**
        //  * @brief Representation transformation after the force field is generated.
        //  * @note Note that the illegal transformation combinations are checked and precluded in this part.
        //  * 
        //  */
        
        if (_MSMASH_SETUP_->representationSystem == _REPRESENTATION_DIABATIC) {

            if(
                _MSMASH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_msmash_dynamics(): device_generateTransformation_kernel_dynamics failed with return %d.\n",errorSignal);
                    return -1;
                }
            } else if (
                _MSMASH_SETUP_->representationDynamics == _REPRESENTATION_NONADC_DIABATIC
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics_nonadc(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_msmash_dynamics(): device_generateTransformation_kernel_dynamics_nonadc failed with return %d.\n",errorSignal);
                    return -1;
                }
            }

        }

        // 3x. g <- exp(-iHdt) g
        // 3x1. prepare the effective Hamiltonian
        dcmplx* _buffer_Veff;
        dcmplx* _buffer_Ute;
        _SAFE_MALLOC_DEVICE_( _buffer_Veff,dcmplx,_MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nF,sizeof(dcmplx));
        _SAFE_MALLOC_DEVICE_( _buffer_Ute,dcmplx,_MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nF,sizeof(dcmplx));
        if(_MSMASH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC) {
            
            // The following code is equivalent to the following line,
            // for(int emn = 0; emn < _MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nF; emn++) {
            //     _buffer_Veff[emn] = _MSMASH_DYNVAR_->locdiabPotential[emn];
            // }
            memcpy(_buffer_Veff,_MSMASH_DYNVAR_->locdiabPotential,_MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nF*sizeof(dcmplx));

        } else if (_MSMASH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC) {

            for(int en = 0; en < _MSMASH_DYNVAR_->nF; en++) {
                for(int ek = 0; ek < _MSMASH_DYNVAR_->nF; ek++) {
                    _buffer_Veff[en*_MSMASH_DYNVAR_->nF+ek] = (en==ek)?_MSMASH_DYNVAR_->locadiaPotential[en]:0.0;
                    for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++)
                        _buffer_Veff[en*_MSMASH_DYNVAR_->nF+ek] += -I*_MSMASH_DYNVAR_->locNuclearP[nk]/_MSMASH_DYNVAR_->locNuclearMass[nk]*_MSMASH_DYNVAR_->locNADC1[en*_MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nN+ek*_MSMASH_DYNVAR_->nN+nk];
                }
            }
            
        }
        
        // 3x2. cast the evolution of electronic coefficients
        errorSignal = device_calculateunitary_evolution_matrix_kernel_dynamics(
            dynamical_variables,
            _buffer_Veff,
            _MSMASH_SETUP_->timeStep,
            _buffer_Ute
        );
        if(errorSignal != 0) {
            printf("[ERROR] device_msmash_dynamics(): device_calculateunitary_evolution_matrix_kernel_dynamics failed with return %d.\n", errorSignal);
            return -1;
        }

        // for(int emn = 0; emn < _MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Veff[emn]),cimag(_buffer_Veff[emn]));
        // } printf("\n");
        // for(int emn = 0; emn < _MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Ute[emn]),cimag(_buffer_Ute[emn]));
        // } printf("\n");
        // for(int em = 0; em < _MSMASH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MSMASH_DYNVAR_->locdiabElectronicg[em]),cimag(_MSMASH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");

        device_updateElectronicg_kernel_dynamics(
            dynamical_variables,
            _buffer_Ute,
            _MSMASH_SETUP_->representationDynamicsElectronic
        );
        
        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _MSMASH_SETUP_->representationDynamicsElectronic,
            _MSMASH_SETUP_->representationDynamics
        );

        // for(int em = 0; em < _MSMASH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MSMASH_DYNVAR_->locdiabElectronicg[em]),cimag(_MSMASH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");
        
        _SAFE_FREE(_buffer_Veff);
        _SAFE_FREE(_buffer_Ute);

        // 3fs. calculate the active state and perform possible switching. let us cast the momentum switching procedure for a start.

        // 3fs.f calculate the active state.
        // ! The active state is defined to be the maximized populated state.
        int _trialActiveState = 0;
        double _tempActivePop = 0.0, _tempPtrPop;
        for(int ek = 0; ek < _MSMASH_DYNVAR_->nF; ek++) {
            _tempPtrPop = 0.5*creal(_MSMASH_DYNVAR_->locadiaElectronicg[ek]*conj(_MSMASH_DYNVAR_->locadiaElectronicg[ek]));
            if(_tempPtrPop >= _tempActivePop) {
                _trialActiveState = ek;
                _tempActivePop = _tempPtrPop;
            }
        }

        // 3fs.s try to perform the switching, and only after a succeeded switching can we update the active state.

        if(_MSMASH_DYNVAR_->locActiveState != _trialActiveState) {
            // ! In the MSMASH dynamics, the switching is decided by the weighted NADC1.
            // ! IN THE FOLLOWING PART WE CALCULATE THE DIRECTION = 
            // ! \delta^{j}_{kl} = 1/\sqrt{M_j} \sum_{r} Re(c^*_{r}d^j_{rk}c_k-c^*_{r}d^j_{rl}c_l)
            // ! We first calculate the momentum along NADC1: P_d = (P.d_{ij}/|d_{ij}|^2)d_{ij}, where d_{ij} is the NADC1 along the active state i and the trial state j.
            // ! Then we decide whether P_d^2/2M + E_active >=? E_trial.
            // ! If no...
            // !    Then P <- P - 2 P_d (i.e., the momentum is reflected along NADC1) and the active state is the locActiveState UNCHANGED.
            // ! If yes...
            // !    Then P <- P P_d (\sqrt{(T_active+E_active-E_trial)/T_active} - 1) (i.e., the momentum is rescaled along NADC1) and the active state is updated to the trial one.

            // ! Calculate the rescaling direction (unchanged)
            double* _3fs_tempRescalingDirectionUnscaled;
            _SAFE_MALLOC_DEVICE_(_3fs_tempRescalingDirectionUnscaled,double,_MSMASH_DYNVAR_->nN,sizeof(double));
            for(int nj = 0; nj < _MSMASH_DYNVAR_->nN; nj++) {
                _3fs_tempRescalingDirectionUnscaled[nj] = 0.0;
                for(int er = 0; er < _MSMASH_DYNVAR_->nF; er++) {
                    _3fs_tempRescalingDirectionUnscaled[nj] += 1.0/sqrt(_MSMASH_DYNVAR_->locNuclearMass[nj])*creal(
                        conj(_MSMASH_DYNVAR_->locadiaElectronicg[er])
                        *_MSMASH_DYNVAR_->locadiaElectronicg[_MSMASH_DYNVAR_->locActiveState]
                        *_MSMASH_DYNVAR_->locNADC1[
                            er*_MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nN+_MSMASH_DYNVAR_->locActiveState*_MSMASH_DYNVAR_->nN+nj
                        ]
                        - conj(_MSMASH_DYNVAR_->locadiaElectronicg[er])
                        *_MSMASH_DYNVAR_->locadiaElectronicg[_trialActiveState]
                        *_MSMASH_DYNVAR_->locNADC1[
                            er*_MSMASH_DYNVAR_->nF*_MSMASH_DYNVAR_->nN+_trialActiveState*_MSMASH_DYNVAR_->nN+nj
                        ]
                    )/2.0;
                }
            }

            // ! Calculate the momentum projected onto the unrescaled rescaling direction
            double _3fs_tempResdirNorm = 0.0, _3fs_tempResdirMomentumProj = 0.0;
            double* _3fs_momentum_along_resdir;
            _SAFE_MALLOC_DEVICE_(_3fs_momentum_along_resdir,double,_MSMASH_DYNVAR_->nN,sizeof(double));
            for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++) {
                _3fs_tempResdirMomentumProj += _MSMASH_DYNVAR_->locNuclearP[nk]*_3fs_tempRescalingDirectionUnscaled[nk];
                _3fs_tempResdirNorm += _3fs_tempRescalingDirectionUnscaled[nk]*_3fs_tempRescalingDirectionUnscaled[nk];
            }
            for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++) {
                _3fs_momentum_along_resdir[nk] = _3fs_tempResdirMomentumProj/_3fs_tempResdirNorm*_3fs_tempRescalingDirectionUnscaled[nk];
            }

            // ! Calculate the kinetic energy along resdir after switching
            double _3fs_tempKineticEnergyAlongResdir = 0.0, _3fs_tempKineticEnergyAlongResdirAfterSwitching, _3fs_tempMomentumScale;
            for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++)
                _3fs_tempKineticEnergyAlongResdir += 0.5*_3fs_momentum_along_resdir[nk]*_3fs_momentum_along_resdir[nk]/_MSMASH_DYNVAR_->locNuclearMass[nk];
            _3fs_tempKineticEnergyAlongResdirAfterSwitching = _3fs_tempKineticEnergyAlongResdir+_MSMASH_DYNVAR_->locadiaPotential[_MSMASH_DYNVAR_->locActiveState]-_MSMASH_DYNVAR_->locadiaPotential[_trialActiveState];

            // ! Decide whether to switch
            if(_3fs_tempKineticEnergyAlongResdirAfterSwitching >= 0) {
                // ! The switching is succeeded.
                // ! The active state is updated.
                _MSMASH_DYNVAR_->locActiveState = _trialActiveState;
                // ! The momentum is rescaled along resdir
                _3fs_tempMomentumScale = sqrt(_3fs_tempKineticEnergyAlongResdirAfterSwitching/_3fs_tempKineticEnergyAlongResdir);
                for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++)
                    _MSMASH_DYNVAR_->locNuclearP[nk] += _3fs_momentum_along_resdir[nk]*(_3fs_tempMomentumScale-1.0);
            } else {
                // ! The switching is failed.
                // ! The active state is not updated.
                // ! The momentum is reflected.
                for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++)
                    _MSMASH_DYNVAR_->locNuclearP[nk] -= 2.0*_3fs_momentum_along_resdir[nk];

            }

            // ! Free the momentum projected onto resdir and unres resdir
            _SAFE_FREE(_3fs_momentum_along_resdir);
            _SAFE_FREE(_3fs_tempRescalingDirectionUnscaled);

        } else {
            // ! Nothing is done if the active state is not changed in the trial step.
        }
                
        // 4a. p <- p + dp/dt dt/2
        // calculate the mean field force
        // 4a1. calculate the force acting on nuclear DOFs
        
        // ! Note that only the adiabatic representation is supported.
        // ! Only the active adiabatic force is calculated.
        for(int nk = 0; nk < _MSMASH_DYNVAR_->nN; nk++) {
            _MSMASH_DYNVAR_->locNuclearForce[nk] = -_MSMASH_DYNVAR_->locadiadV[_MSMASH_DYNVAR_->locActiveState*_MSMASH_DYNVAR_->nN+nk];
        }

        // 4a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MSMASH_SETUP_->timeStep/2.0);

    }

    
    return 0;
}