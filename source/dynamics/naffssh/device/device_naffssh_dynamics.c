/**
 * @file device_naffssh_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the NaF-FSSH dynamics function on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/dynamics/naffssh_dynamics.h"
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

#define _NAFFSSH_DYNAMICS_ ((struct naffssh_dynamics*)dynamics)
#define _NAFFSSH_DYNAMICS_SRC_ ((struct naffssh_dynamics*)dynamics_src)
#define _NAFFSSH_DYNAMICS_DST_ ((struct naffssh_dynamics*)dynamics_dst)
#define _NAFFSSH_SETUP_ ((struct setup_definition*)setup)
#define _NAFFSSH_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_naffssh_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_DEVICE_(dynamics,void,1,sizeof(struct naffssh_dynamics));
    return dynamics;
}

void device_naffssh_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    memcpy(dynamics_dst,dynamics_src,sizeof(struct naffssh_dynamics));

    return;
}

void device_naffssh_dynamics_deallocator(
    void* dynamics
) {
    free(_NAFFSSH_DYNAMICS_); dynamics = NULL;
    return;
}

int device_naffssh_dynamics_run(
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
) {

    int errorSignal = 0;

    // 0f. calculate the active state.
    if(_NAFFSSH_SETUP_->flagActiveStateInitialized == 0) {

        _NAFFSSH_SETUP_->flagActiveStateInitialized = 1;

        // 0f. calculate the active state if (*locActiveState) < 0. Here note that the initial active state is sampled along something.
        // NOTE This indicates that the program needs to calculate the initial active state on the fly.    
        // 0fs.1f calculate the active state.
        double* _tempActiveStateProbabilityBuffer_1;
        _SAFE_MALLOC_DEVICE_(_tempActiveStateProbabilityBuffer_1,double,_NAFFSSH_DYNVAR_->nF,sizeof(double));
        double _trialRandomNumber_1 = _DEVICE_RAND_CLOSED_UNIFORM(_DEVICE_CPE_RNG);

        for(int em = 0; em < _NAFFSSH_DYNVAR_->nF; em++) {
            _tempActiveStateProbabilityBuffer_1[em] = 0.5*pow(cabs(_NAFFSSH_DYNVAR_->locadiaElectronicg[em]),2);
        }
        for(int em = 0; em < _NAFFSSH_DYNVAR_->nF; em++) {
            _trialRandomNumber_1 -= _tempActiveStateProbabilityBuffer_1[em];
            if(_trialRandomNumber_1 <= 0) {
                (_NAFFSSH_DYNVAR_->locActiveState) = em;
                break;
            }
            if(em == _NAFFSSH_DYNVAR_->nF - 1) {
                (_NAFFSSH_DYNVAR_->locActiveState) = em;
            }
        }
        
        _SAFE_FREE(_tempActiveStateProbabilityBuffer_1);

    }   // else the initial active state is already set.


    for(long long int step = 0; step < nStep; step++) {

        // sketch of dynamics
        /**
         * Electronic g |---------------xxxxx---x
        //  * Dynamical  g x                       |
        //  *             pre-1a            3x   pre-4a
        //  */
        // 0f. calculate the active state if (*locActiveState) = -1, which has been moded to parser
        // 1a. p <- p + dp/dt dt/2
        // 2b. q <- q + dq/dt dt
        // 3x. g <- exp(-iHdt) g
        // 30fs. surface hopping.
        // 4a. p <- p + dp/dt dt/2

        // /**
        //  * @brief Note that we cast the representation transformation at the very beginning: representationDynamics -> representationDynamicsElectronic
        //  *          as the representationDynamicsElectronics does not change until phase 3x. We ASSUME that the representationDynamics is previously defined.
        //  * 
        //  */
        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _NAFFSSH_SETUP_->representationDynamics,
            _NAFFSSH_SETUP_->representationDynamicsElectronic
        );

        // 1a. p <- p + dp/dt dt/2
        // 1a1. calculating the force acting on nuclear DOFs
        // if(_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) {
        // NOTE We directly copy the force of the active state...
        // 1a. p <- p + dp/dt dt/2
        // calculate the mean field force
        // 1a1. calculate the force acting on nuclear DOFs
        dcmplx* _buffer_af;

        _SAFE_MALLOC_DEVICE_(_buffer_af,dcmplx,_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF,sizeof(dcmplx));
        for(int ek = 0; ek < _NAFFSSH_DYNVAR_->nF; ek++) {
            for(int el = 0; el < _NAFFSSH_DYNVAR_->nF; el++) {
                _buffer_af[ek*_NAFFSSH_DYNVAR_->nF+el] = 0.5*_NAFFSSH_DYNVAR_->locadiaElectronicg[ek]*conj(_NAFFSSH_DYNVAR_->locadiaElectronicg[el]);
                if(ek == el)
                    _buffer_af[ek*_NAFFSSH_DYNVAR_->nF+el] -= 0.0;
            }
        }

        for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++) {
            _NAFFSSH_DYNVAR_->locNuclearForce[nk] = 0.0;
        }

        // Calculate the nonadiabatic force
        for(int ek = 0; ek < _NAFFSSH_DYNVAR_->nF; ek++) {
            for(int el = 0; el < _NAFFSSH_DYNVAR_->nF; el++) {
                if(ek != el) {
                    for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++) {
                        _NAFFSSH_DYNVAR_->locNuclearForce[nk] += creal(
                            -(_NAFFSSH_DYNVAR_->locadiaPotential[ek]-_NAFFSSH_DYNVAR_->locadiaPotential[el])*_NAFFSSH_DYNVAR_->locNADC1[el*_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nN+ek*_NAFFSSH_DYNVAR_->nN+nk]*_buffer_af[ek*_NAFFSSH_DYNVAR_->nF+el]
                        );
                    }
                }
            }
        }


        _SAFE_FREE(_buffer_af);


        // Calculate the adiabatic force
        for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++) {
            _NAFFSSH_DYNVAR_->locNuclearForce[nk] += -(_NAFFSSH_DYNVAR_->locadiadV[_NAFFSSH_DYNVAR_->locActiveState*_NAFFSSH_DYNVAR_->nN+nk]);
        }

        // } else if (_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC) {
 
        // ! The diabatic representation is not supported in the NAFFSSH dynamics and is already precluded in the parser.
        //     printf("[ERROR] The diabatic representation is not supported in the NAFFSSH dynamics.\n");
        //     return -1;
 
        // }

        // 1a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_NAFFSSH_SETUP_->timeStep/2.0);

        // 2b. q <- q + dq/dt dt
        // 2b1. update nuclear position
        device_updateCoordinate_kernel_dynamics(dynamical_variables,_NAFFSSH_SETUP_->timeStep);

        // 2b2. generate force field and corresponding adiabatic<->diabatic transformation
        _NAFFSSH_SETUP_->device_systemForceField(
            system,
            _NAFFSSH_DYNVAR_->locNuclearX,
            _NAFFSSH_DYNVAR_->locNuclearP,
            _NAFFSSH_DYNVAR_->locdiabPotential,
            _NAFFSSH_DYNVAR_->locdiabdV,
            _NAFFSSH_DYNVAR_->locadiaPotential,
            _NAFFSSH_DYNVAR_->locadiadV,
            _NAFFSSH_DYNVAR_->locNADC1
        );

        // /**
        //  * @brief Representation transformation after the force field is generated.
        //  * @note Note that the illegal transformation combinations are checked and precluded in this part.
        //  * 
        //  */
        
        if(_NAFFSSH_SETUP_->representationSystem == _REPRESENTATION_ADIABATIC) {
            if(
                (_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC) ||
                (_NAFFSSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC)
            ) {
                printf("Error: The system is adiabatic but the dynamics is diabatic.\n");
                return -1;
            } else {
                // Nothing is done as dynamics representation == system representation && electronic evolution representation == system representation
            }
            // // * Note that the following case is the "else" case above of the above "if" statement.
            // if(
            //     (_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) &&
            //     (_NAFFSSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC)
            // ) {
            //     // Nothing is done as dynamics representation == system representation
            // }
        } else if (_NAFFSSH_SETUP_->representationSystem == _REPRESENTATION_DIABATIC) {

            if(
                (_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) ||
                (_NAFFSSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC)
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_naffssh_dynamics_run(): device_generateTransformation_kernel_dynamics failed with exit %d.\n", errorSignal);
                    return -1;
                }
            } else {
                // // * which is exactly the same as if((_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC)&&( _NAFFSSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC))
                // Nothing is done as dynamics representation == system representation
            }
        }

        // 3c. g <- exp(-iHdt) g
        // 3c1. prepare the effective Hamiltonian
        dcmplx* _buffer_Veff;
        dcmplx* _buffer_Ute;
        _SAFE_MALLOC_DEVICE_( _buffer_Veff,dcmplx,_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF,sizeof(dcmplx));
        _SAFE_MALLOC_DEVICE_( _buffer_Ute,dcmplx,_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF,sizeof(dcmplx));

        // /**
        //  * @note In this part we assume that the force information under representationDynamicsElectronic is available.
        //  * The illegal cases have been already precluded in the previous case.
        //  * 
        //  */
        if(_NAFFSSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC) {
            
            // The following code is equivalent to the following line,
            // for(int emn = 0; emn < _NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF; emn++) {
            //     _buffer_Veff[emn] = _NAFFSSH_DYNVAR_->locdiabPotential[emn];
            // }
            memcpy(_buffer_Veff,_NAFFSSH_DYNVAR_->locdiabPotential,_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF*sizeof(dcmplx));

        } else if (_NAFFSSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC) {

            for(int en = 0; en < _NAFFSSH_DYNVAR_->nF; en++) {
                for(int ek = 0; ek < _NAFFSSH_DYNVAR_->nF; ek++) {
                    _buffer_Veff[en*_NAFFSSH_DYNVAR_->nF+ek] = (en==ek)?_NAFFSSH_DYNVAR_->locadiaPotential[en]:0.0;
                    for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++)
                        _buffer_Veff[en*_NAFFSSH_DYNVAR_->nF+ek] += -I*_NAFFSSH_DYNVAR_->locNuclearP[nk]/_NAFFSSH_DYNVAR_->locNuclearMass[nk]*_NAFFSSH_DYNVAR_->locNADC1[en*_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nN+ek*_NAFFSSH_DYNVAR_->nN+nk];
                }
            }
   
        }
        
        // 3c2. cast the evolution of electronic coefficients
        errorSignal = device_calculateunitary_evolution_matrix_kernel_dynamics(
            dynamical_variables,
            _buffer_Veff,
            _NAFFSSH_SETUP_->timeStep,
            _buffer_Ute
        );
        if(errorSignal != 0) {
            printf("[ERROR] device_naffssh_dynamics_run(): device_calculateunitary_evolution_matrix_kernel_dynamics failed with exit %d.\n", errorSignal);
            return -1;
        }

        // for(int emn = 0; emn < _NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Veff[emn]),cimag(_buffer_Veff[emn]));
        // } printf("\n");
        // for(int emn = 0; emn < _NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Ute[emn]),cimag(_buffer_Ute[emn]));
        // } printf("\n");
        // for(int em = 0; em < _NAFFSSH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_NAFFSSH_DYNVAR_->locdiabElectronicg[em]),cimag(_NAFFSSH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");

        device_updateElectronicg_kernel_dynamics(
            dynamical_variables,
            _buffer_Ute,
            _NAFFSSH_SETUP_->representationDynamicsElectronic
        );

        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _NAFFSSH_SETUP_->representationDynamicsElectronic,
            _NAFFSSH_SETUP_->representationDynamics
        );

        // for(int em = 0; em < _NAFFSSH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_NAFFSSH_DYNVAR_->locdiabElectronicg[em]),cimag(_NAFFSSH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");
        
        _SAFE_FREE(_buffer_Veff);
        _SAFE_FREE(_buffer_Ute);


        // 3fs. calculate the active state and perform possible switching. let us cast the momentum switching procedure for a start. (TODO)

        // 3fs.f calculate the active state.
        double* _tempActiveStateProbabilityBuffer;
        _SAFE_MALLOC_DEVICE_(_tempActiveStateProbabilityBuffer,double,_NAFFSSH_DYNVAR_->nF,sizeof(double));
        int _trialActiveState = _NAFFSSH_DYNVAR_->locActiveState;
        double _trialRandomNumber = _DEVICE_RAND_CLOSED_UNIFORM(_DEVICE_CPE_RNG);

        for(int em = 0; em < _NAFFSSH_DYNVAR_->nF; em++) {
            if(em != _NAFFSSH_DYNVAR_->locActiveState) {
                _tempActiveStateProbabilityBuffer[em] = 0.0;
                for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++) {
                    _tempActiveStateProbabilityBuffer[em] += _NAFFSSH_DYNVAR_->locNuclearP[nk]*_NAFFSSH_DYNVAR_->locNADC1[(_NAFFSSH_DYNVAR_->locActiveState)*_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nN+em*_NAFFSSH_DYNVAR_->nN+nk]/_NAFFSSH_DYNVAR_->locNuclearMass[nk];
                }
                _tempActiveStateProbabilityBuffer[em] *= 2.0*_NAFFSSH_SETUP_->timeStep*creal(_NAFFSSH_DYNVAR_->locadiaElectronicg[em]*conj(_NAFFSSH_DYNVAR_->locadiaElectronicg[_NAFFSSH_DYNVAR_->locActiveState]));
                _tempActiveStateProbabilityBuffer[em] /= creal(_NAFFSSH_DYNVAR_->locadiaElectronicg[_NAFFSSH_DYNVAR_->locActiveState]*conj(_NAFFSSH_DYNVAR_->locadiaElectronicg[_NAFFSSH_DYNVAR_->locActiveState]));
                _tempActiveStateProbabilityBuffer[em] = (_tempActiveStateProbabilityBuffer[em]>0)?_tempActiveStateProbabilityBuffer[em]:0.0;
                _tempActiveStateProbabilityBuffer[em] = (_tempActiveStateProbabilityBuffer[em]<1)?_tempActiveStateProbabilityBuffer[em]:1.0;
                // NOTE that as the nominator and the denominator is doubled as we use \sqrt{2}g, the final probability is the same as required.
            } else {
                _tempActiveStateProbabilityBuffer[em] = 0.0;
            }
        }

        for(int i = 0; i < _NAFFSSH_DYNVAR_->nF; i++) {
            _trialRandomNumber -= _tempActiveStateProbabilityBuffer[i];
            if(_trialRandomNumber < 0) {
                _trialActiveState = i;
                break;
            }   // if the loop does not generate a trialrandomnumber<0-solution, then trialActivestate is not updated.
        }        
        
        _SAFE_FREE(_tempActiveStateProbabilityBuffer);

        // 3fs.s try to perform the switching, and only after a succeeded switching can we update the active state.

        if((_NAFFSSH_DYNVAR_->locActiveState) != _trialActiveState) {    // HERE we perform a 'switching along nonadiabatic momentum direction'
            double* _tempJumpingDirection;
            _SAFE_MALLOC_DEVICE_(_tempJumpingDirection,double,_NAFFSSH_DYNVAR_->nN,sizeof(double));
            double _tempJumpingDirectionNormalization = 0.0, _tempJumpingAlpha, _tempJumpingBeta, _tempJumpingGamma, _tempJumpingDelta;
            // for(int i = 0; i < nN; i++) { // along P
            //     _tempJumpingDirection[i] = locNuclearP[i];
            //     _tempJumpingDirectionNormalization += locNuclearP[i]*locNuclearP[i];
            // }
            for(int i = 0; i < _NAFFSSH_DYNVAR_->nN; i++) { // along d, ie, NADC1
                _tempJumpingDirection[i] = _NAFFSSH_DYNVAR_->locNADC1[(_NAFFSSH_DYNVAR_->locActiveState)*_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nN+_trialActiveState*_NAFFSSH_DYNVAR_->nN+i];
                _tempJumpingDirectionNormalization += _tempJumpingDirection[i]*_tempJumpingDirection[i];
            }
            _tempJumpingDirectionNormalization = sqrt(_tempJumpingDirectionNormalization);
            for(int i = 0; i < _NAFFSSH_DYNVAR_->nN; i++)
                _tempJumpingDirection[i] /= _tempJumpingDirectionNormalization;
            
            _tempJumpingAlpha = 0.0;
            for(int i = 0; i < _NAFFSSH_DYNVAR_->nN; i++) { // alpha = e^T M^{-1} e / 2
                _tempJumpingAlpha += 0.5*_tempJumpingDirection[i]*_tempJumpingDirection[i]/_NAFFSSH_DYNVAR_->locNuclearMass[i];
            }
            _tempJumpingBeta = 0.0;
            for(int i = 0; i < _NAFFSSH_DYNVAR_->nN; i++) { // beta = P^T M^{-1} e
                _tempJumpingBeta += _tempJumpingDirection[i]*_NAFFSSH_DYNVAR_->locNuclearP[i]/_NAFFSSH_DYNVAR_->locNuclearMass[i];
            }
            _tempJumpingDelta = _tempJumpingBeta*_tempJumpingBeta+4.0*_tempJumpingAlpha*(_NAFFSSH_DYNVAR_->locadiaPotential[_NAFFSSH_DYNVAR_->locActiveState]-_NAFFSSH_DYNVAR_->locadiaPotential[_trialActiveState]);
            if(_tempJumpingDelta >= 0) { // Jumping.
                if(_tempJumpingBeta >= 0) {
                    _tempJumpingGamma = (_tempJumpingBeta-sqrt(_tempJumpingDelta))/2.0/_tempJumpingAlpha;
                } else {
                    _tempJumpingGamma = (_tempJumpingBeta+sqrt(_tempJumpingDelta))/2.0/_tempJumpingAlpha;
                }
                for(int i = 0; i < _NAFFSSH_DYNVAR_->nN; i++) {
                    _NAFFSSH_DYNVAR_->locNuclearP[i] -= _tempJumpingGamma*_tempJumpingDirection[i];
                }
                // cerr << omp_get_thread_num() << " " << *locActiveState << " -> " << _trialActiveState << endl;
                _NAFFSSH_DYNVAR_->locActiveState = _trialActiveState;  // Only updated after a succeeded switching!!!!!
            } else { // Jumping failed. Reflect.
                // _tempJumpingGamma = 0.0;
                // for(int i = 0; i < nN; i++) { // HERE we perform a reflection along d
                //     _tempJumpingGamma += _tempJumpingDirection[i]*locNuclearP[i];
                // }
                // for(int i = 0; i < nN; i++) {
                //     locNuclearP[i] -= 2.0*_tempJumpingGamma*_tempJumpingDirection[i];
                // }
                // NO REFLECT.
                // No switching.
                    // HERE WE DO NOTHING INSTEAD OF CASTING A REFLECTION.
            }
            _SAFE_FREE(_tempJumpingDirection);
        } else {
            // ACTIVE STATE REMAINS. PASS.
        }

        // 4a. p <- p + dp/dt dt/2
        // 4a1. calculating the force acting on nuclear DOFs
        // if(_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) {
        // NOTE We directly copy the force of the active state...

        _SAFE_MALLOC_DEVICE_(_buffer_af,dcmplx,_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nF,sizeof(dcmplx));
        for(int ek = 0; ek < _NAFFSSH_DYNVAR_->nF; ek++) {
            for(int el = 0; el < _NAFFSSH_DYNVAR_->nF; el++) {
                _buffer_af[ek*_NAFFSSH_DYNVAR_->nF+el] = 0.5*_NAFFSSH_DYNVAR_->locadiaElectronicg[ek]*conj(_NAFFSSH_DYNVAR_->locadiaElectronicg[el]);
                if(ek == el)
                    _buffer_af[ek*_NAFFSSH_DYNVAR_->nF+el] -= 0.0;
            }
        }

        for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++) {
            _NAFFSSH_DYNVAR_->locNuclearForce[nk] = 0.0;
        }

        // Calculate the nonadiabatic force
        for(int ek = 0; ek < _NAFFSSH_DYNVAR_->nF; ek++) {
            for(int el = 0; el < _NAFFSSH_DYNVAR_->nF; el++) {
                if(ek != el) {
                    for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++) {
                        _NAFFSSH_DYNVAR_->locNuclearForce[nk] += creal(
                            -(_NAFFSSH_DYNVAR_->locadiaPotential[ek]-_NAFFSSH_DYNVAR_->locadiaPotential[el])*_NAFFSSH_DYNVAR_->locNADC1[el*_NAFFSSH_DYNVAR_->nF*_NAFFSSH_DYNVAR_->nN+ek*_NAFFSSH_DYNVAR_->nN+nk]*_buffer_af[ek*_NAFFSSH_DYNVAR_->nF+el]
                        );
                    }
                }
            }
        }


        _SAFE_FREE(_buffer_af);

        // Calculate the adiabatic force
        for(int nk = 0; nk < _NAFFSSH_DYNVAR_->nN; nk++) {
            _NAFFSSH_DYNVAR_->locNuclearForce[nk] += -(_NAFFSSH_DYNVAR_->locadiadV[_NAFFSSH_DYNVAR_->locActiveState*_NAFFSSH_DYNVAR_->nN+nk]);
        }

        // } else if (_NAFFSSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC) {
 
        // ! The diabatic representation is not supported in the NAFFSSH dynamics and is already precluded in the parser.
        //     printf("[ERROR] The diabatic representation is not supported in the NAFFSSH dynamics.\n");
        //     return -1;
 
        // }

        // 4a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_NAFFSSH_SETUP_->timeStep/2.0);
    }
    
    return 0;
}