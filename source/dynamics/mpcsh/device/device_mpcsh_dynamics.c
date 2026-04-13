/**
 * @file device_mpcsh_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the mPCSH dynamics function on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/dynamics/mpcsh_dynamics.h"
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

#define _MPCSH_DYNAMICS_ ((struct mpcsh_dynamics*)dynamics)
#define _MPCSH_DYNAMICS_SRC_ ((struct mpcsh_dynamics*)dynamics_src)
#define _MPCSH_DYNAMICS_DST_ ((struct mpcsh_dynamics*)dynamics_dst)
#define _MPCSH_SETUP_ ((struct setup_definition*)setup)
#define _MPCSH_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_mpcsh_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_DEVICE_(dynamics,void,1,sizeof(struct mpcsh_dynamics));
    return dynamics;
}

void device_mpcsh_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    memcpy(dynamics_dst,dynamics_src,sizeof(struct mpcsh_dynamics));

    return;
}

void device_mpcsh_dynamics_deallocator(
    void* dynamics
) {
    free(_MPCSH_DYNAMICS_); dynamics = NULL;
    return;
}

int device_mpcsh_dynamics_run(
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
) {

    int errorSignal = 0;

    // 0f. calculate the active state.
    if(_MPCSH_SETUP_->flagActiveStateInitialized == 0) {

        _MPCSH_SETUP_->flagActiveStateInitialized = 1;

        // 0f. calculate the active state if (*locActiveState) < 0. Here note that the initial active state is sampled along something.
        // NOTE This indicates that the program needs to calculate the initial active state on the fly.    
        // 0fs.1f calculate the active state.
        double* _tempActiveStateProbabilityBuffer_1;
        _SAFE_MALLOC_DEVICE_(_tempActiveStateProbabilityBuffer_1,double,_MPCSH_DYNVAR_->nF,sizeof(double));
        double _trialRandomNumber_1 = _DEVICE_RAND_CLOSED_UNIFORM(_DEVICE_CPE_RNG);

        for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++) {
            _tempActiveStateProbabilityBuffer_1[em] = 0.5*pow(cabs(_MPCSH_DYNVAR_->locadiaElectronicg[em]),2);
        }
        for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++) {
            _trialRandomNumber_1 -= _tempActiveStateProbabilityBuffer_1[em];
            if(_trialRandomNumber_1 <= 0) {
                (_MPCSH_DYNVAR_->locActiveState) = em;
                break;
            }
            if(em == _MPCSH_DYNVAR_->nF - 1) {
                (_MPCSH_DYNVAR_->locActiveState) = em;
            }
        }
        
        _SAFE_FREE(_tempActiveStateProbabilityBuffer_1);

    }   // else the initial active state is already set.


    for(long long int step = 0; step < nStep; step++) {

        // sketch of dynamics
        // /**
        //  * Electronic g |---------------xxxxx---x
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
            _MPCSH_SETUP_->representationDynamics,
            _MPCSH_SETUP_->representationDynamicsElectronic
        );

        // 1a. p <- p + dp/dt dt/2
        // 1a1. calculating the force acting on nuclear DOFs
        // if(_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) {
        // NOTE We directly copy the force of the active state...
        for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++) {
            _MPCSH_DYNVAR_->locNuclearForce[nk] = -(_MPCSH_DYNVAR_->locadiadV[_MPCSH_DYNVAR_->locActiveState*_MPCSH_DYNVAR_->nN+nk]);
        }

        // } else if (_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC) {
 
        // ! The diabatic representation is not supported in the MPCSH dynamics and is already precluded in the parser.
        //     printf("[ERROR] The diabatic representation is not supported in the MPCSH dynamics.\n");
        //     exit(1);
 
        // }

        // 1a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MPCSH_SETUP_->timeStep/2.0);

        // 2b. q <- q + dq/dt dt
        // 2b1. update nuclear position
        device_updateCoordinate_kernel_dynamics(dynamical_variables,_MPCSH_SETUP_->timeStep);

        // 2b2. generate force field and corresponding adiabatic<->diabatic transformation
        _MPCSH_SETUP_->device_systemForceField(
            system,
            _MPCSH_DYNVAR_->locNuclearX,
            _MPCSH_DYNVAR_->locNuclearP,
            _MPCSH_DYNVAR_->locdiabPotential,
            _MPCSH_DYNVAR_->locdiabdV,
            _MPCSH_DYNVAR_->locadiaPotential,
            _MPCSH_DYNVAR_->locadiadV,
            _MPCSH_DYNVAR_->locNADC1
        );

        // /**
        //  * @brief Representation transformation after the force field is generated.
        //  * @note Note that the illegal transformation combinations are checked and precluded in this part.
        //  * 
        //  */
        
        if(_MPCSH_SETUP_->representationSystem == _REPRESENTATION_ADIABATIC) {
            if(
                (_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC) ||
                (_MPCSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC)
            ) {
                printf("[ERROR] device_mpcsh_dynamics_run(): The system is adiabatic but the dynamics is diabatic.\n");
                return -1;
            } else {
                // Nothing is done as dynamics representation == system representation && electronic evolution representation == system representation
            }
            // // * Note that the following case is the "else" case above of the above "if" statement.
            // if(
            //     (_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) &&
            //     (_MPCSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC)
            // ) {
            //     // Nothing is done as dynamics representation == system representation
            // }
        } else if (_MPCSH_SETUP_->representationSystem == _REPRESENTATION_DIABATIC) {

            if(
                (_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) ||
                (_MPCSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC)
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_mpcsh_dynamics_run(): device_generateTransformation_kernel_dynamics failed with return %d.\n", errorSignal);
                    return -1;
                }
            } else {
                // // * which is exactly the same as if((_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC)&&( _MPCSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC))
                // Nothing is done as dynamics representation == system representation
            }
        }

        // 3c. g <- exp(-iHdt) g
        // 3c1. prepare the effective Hamiltonian
        dcmplx* _buffer_Veff;
        dcmplx* _buffer_Ute;
        // ! NOTE THAT the following variable is a temporal vector calculating tmp_momentum on each state.
        dcmplx* _buffer_MPCSH_TmpMomentum;

        _SAFE_MALLOC_DEVICE_( _buffer_Veff,dcmplx,_MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nF,sizeof(dcmplx));
        _SAFE_MALLOC_DEVICE_( _buffer_Ute,dcmplx,_MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nF,sizeof(dcmplx));
        _SAFE_MALLOC_DEVICE_(_buffer_MPCSH_TmpMomentum,dcmplx,_MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nN, sizeof(dcmplx));

        // /**
        //  * ! NOTE THAT this part is an extra part for MPCSH to calculate
        //  * !    the ficitious (auxiliary) momentum _TmpMomentum.
        //  */
        // ! buffer for step 3x, temporal kinetic energy
        double _buffer_3x_TmpEnkin, _buffer_3x_CurrEnkin;
        _buffer_3x_CurrEnkin = 0.0;
        for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++)
            _buffer_3x_CurrEnkin += 0.5*_MPCSH_DYNVAR_->locNuclearP[nk]*_MPCSH_DYNVAR_->locNuclearP[nk]/_MPCSH_DYNVAR_->locNuclearMass[nk];
        for(int ek = 0; ek < _MPCSH_DYNVAR_->nF; ek++) {
            if(ek != _MPCSH_DYNVAR_->locActiveState) {
                _buffer_3x_TmpEnkin = _buffer_3x_CurrEnkin + _MPCSH_DYNVAR_->locadiaPotential[_MPCSH_DYNVAR_->locActiveState] - _MPCSH_DYNVAR_->locadiaPotential[ek];
                if(_buffer_3x_TmpEnkin >= 0) {
                    for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++)
                        _buffer_MPCSH_TmpMomentum[ek*_MPCSH_DYNVAR_->nN+nk] = _MPCSH_DYNVAR_->locNuclearP[nk]*sqrt(_buffer_3x_TmpEnkin/_buffer_3x_CurrEnkin);
                }
                else {
                    // ! This indicates a failed virtual hopping. 
                    // ! In mPCSH, an imaginary momentum is introduced here.
                    for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++)
                        _buffer_MPCSH_TmpMomentum[ek*_MPCSH_DYNVAR_->nN+nk] = I * _MPCSH_DYNVAR_->locNuclearP[nk] * sqrt(-_buffer_3x_TmpEnkin/_buffer_3x_CurrEnkin);
                }
            }
            else {
                // ! The momentum is the current one
                for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++)
                    _buffer_MPCSH_TmpMomentum[ek*_MPCSH_DYNVAR_->nN+nk] = _MPCSH_DYNVAR_->locNuclearP[nk];
            }
        }

        // /**
        //  * @note In this part we assume that the force information under representationDynamicsElectronic is available.
        //  * The illegal cases have been already precluded in the previous case.
        //  * ! In mPCSH, an non-Hermitian matrix is introduced.
        //  */
        if(_MPCSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC) {
            
            // The following code is equivalent to the following line,
            // for(int emn = 0; emn < _MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nF; emn++) {
            //     _buffer_Veff[emn] = _MPCSH_DYNVAR_->locdiabPotential[emn];
            // }
            memcpy(_buffer_Veff,_MPCSH_DYNVAR_->locdiabPotential,_MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nF*sizeof(dcmplx));

            // ! For MPCSH, we have to cast the modification under the diabatic representation. Say, V_(diab,mod)_{nk} = V_(diab){nk} + C_{ns} D_s C_{ks}^*
            dcmplx* _buffer_MPCSH_fix;   // ! The D-matrix in mPCSH is here a complex matrix.
            _SAFE_MALLOC_DEVICE_(_buffer_MPCSH_fix,dcmplx,_MPCSH_DYNVAR_->nF, sizeof(dcmplx));

            for(int es = 0; es < _MPCSH_DYNVAR_->nF; es++) {
                _buffer_MPCSH_fix[es] = -_MPCSH_DYNVAR_->locadiaPotential[es];
                for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++) {
                    _buffer_MPCSH_fix[es] -= _MPCSH_DYNVAR_->locNuclearP[nk]*_buffer_MPCSH_TmpMomentum[es*_MPCSH_DYNVAR_->nN+nk]/_MPCSH_DYNVAR_->locNuclearMass[nk];
                }
            }

            for(int en = 0; en < _MPCSH_DYNVAR_->nF; en++) {
                for(int ek = 0; ek < _MPCSH_DYNVAR_->nF; ek++) {
                    for(int es = 0; es < _MPCSH_DYNVAR_->nF; es++) {
                        _buffer_Veff[en*_MPCSH_DYNVAR_->nF+ek] += _MPCSH_DYNVAR_->locAdiaTransform[en*_MPCSH_DYNVAR_->nF+es]*_buffer_MPCSH_fix[es]*conj(_MPCSH_DYNVAR_->locAdiaTransform[ek*_MPCSH_DYNVAR_->nF+es]);
                    }
                }
            }

            _SAFE_FREE(_buffer_MPCSH_fix);

        } else if (_MPCSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC) {

            for(int en = 0; en < _MPCSH_DYNVAR_->nF; en++) {
                for(int ek = 0; ek < _MPCSH_DYNVAR_->nF; ek++) {
                    _buffer_Veff[en*_MPCSH_DYNVAR_->nF+ek] = (en==ek)?_MPCSH_DYNVAR_->locadiaPotential[en]:0.0;
                    for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++)
                        _buffer_Veff[en*_MPCSH_DYNVAR_->nF+ek] += -I*_MPCSH_DYNVAR_->locNuclearP[nk]/_MPCSH_DYNVAR_->locNuclearMass[nk]*_MPCSH_DYNVAR_->locNADC1[en*_MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nN+ek*_MPCSH_DYNVAR_->nN+nk];
                }
            }
            // /**
            //  * ! This is the MPCSH modification to the V_eff under the original adiabatic representation.
            //  */
            for(int en = 0; en < _MPCSH_DYNVAR_->nF; en++) {
                for(int ek = 0; ek < _MPCSH_DYNVAR_->nF; ek++) {
                    if(en == ek) {
                        // ! The diagonals are modified.
                        _buffer_Veff[en*_MPCSH_DYNVAR_->nF+ek] = 0.0;
                        for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++) {
                            _buffer_Veff[en*_MPCSH_DYNVAR_->nF+ek] -= _MPCSH_DYNVAR_->locNuclearP[nk]*_buffer_MPCSH_TmpMomentum[en*_MPCSH_DYNVAR_->nN+nk]/_MPCSH_DYNVAR_->locNuclearMass[nk];
                        }
                    } else {
                        // ! Does nothing.
                    }
                }
            }
        }
        
        // 3c2. cast the evolution of electronic coefficients
        // ! Note that a non-hermitian evolution is encountered.
        errorSignal = device_calculateNonHermitianunitary_evolution_matrix_kernel_dynamics(
            dynamical_variables,
            _buffer_Veff,
            _MPCSH_SETUP_->timeStep,
            _buffer_Ute
        );
        if(errorSignal != 0) {
            printf("[ERROR] device_mpcsh_dynamics_run(): device_calculateNonHermitianunitary_evolution_matrix_kernel_dynamics failed with return %d.\n", errorSignal);
            return -1;
        }
        // ! A renormaization is encountered. This step records the previous information of the normalization factor.
        double _buffer_3xNormalization = 0.0;
        dcmplx* _tmpPointer_targetElectronicg = ((_MPCSH_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC)?(_MPCSH_DYNVAR_->locdiabElectronicg):(_MPCSH_DYNVAR_->locadiaElectronicg));
        for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++)
            _buffer_3xNormalization += creal(_tmpPointer_targetElectronicg[em])*creal(_tmpPointer_targetElectronicg[em])+cimag(_tmpPointer_targetElectronicg[em])*cimag(_tmpPointer_targetElectronicg[em]);

        // for(int emn = 0; emn < _MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Veff[emn]),cimag(_buffer_Veff[emn]));
        // } printf("\n");
        // for(int emn = 0; emn < _MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Ute[emn]),cimag(_buffer_Ute[emn]));
        // } printf("\n");
        // for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MPCSH_DYNVAR_->locdiabElectronicg[em]),cimag(_MPCSH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");

        device_updateElectronicg_kernel_dynamics(
            dynamical_variables,
            _buffer_Ute,
            _MPCSH_SETUP_->representationDynamicsElectronic
        );

        // ! A renormaization is encountered. This step records the post information of the normalization factor.
        double _gNormalization = 0.0;
        for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++)
            _gNormalization += creal(_tmpPointer_targetElectronicg[em])*creal(_tmpPointer_targetElectronicg[em])+cimag(_tmpPointer_targetElectronicg[em])*cimag(_tmpPointer_targetElectronicg[em]);

        // ! _factorNormalization = post / pre, and a renormalization step is cast.
        double _factorNormalization = sqrt(_gNormalization/_buffer_3xNormalization);
        for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++)
            _tmpPointer_targetElectronicg[em] /= _factorNormalization;

        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _MPCSH_SETUP_->representationDynamicsElectronic,
            _MPCSH_SETUP_->representationDynamics
        );

        // for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MPCSH_DYNVAR_->locdiabElectronicg[em]),cimag(_MPCSH_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");
        
        _SAFE_FREE(_buffer_Veff);
        _SAFE_FREE(_buffer_Ute);
        _SAFE_FREE(_buffer_MPCSH_TmpMomentum);


        // 3fs. calculate the active state and perform possible switching. let us cast the momentum switching procedure for a start. (TODO)

        // 3fs.f calculate the active state.
        double* _tempActiveStateProbabilityBuffer;
        _SAFE_MALLOC_DEVICE_(_tempActiveStateProbabilityBuffer,double,_MPCSH_DYNVAR_->nF,sizeof(double));
        int _trialActiveState = _MPCSH_DYNVAR_->locActiveState;
        double _trialRandomNumber = _DEVICE_RAND_CLOSED_UNIFORM(_DEVICE_CPE_RNG);

        for(int em = 0; em < _MPCSH_DYNVAR_->nF; em++) {
            if(em != _MPCSH_DYNVAR_->locActiveState) {
                _tempActiveStateProbabilityBuffer[em] = 0.0;
                for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++) {
                    _tempActiveStateProbabilityBuffer[em] += _MPCSH_DYNVAR_->locNuclearP[nk]*_MPCSH_DYNVAR_->locNADC1[(_MPCSH_DYNVAR_->locActiveState)*_MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nN+em*_MPCSH_DYNVAR_->nN+nk]/_MPCSH_DYNVAR_->locNuclearMass[nk];
                }
                _tempActiveStateProbabilityBuffer[em] *= 2.0*_MPCSH_SETUP_->timeStep*creal(_MPCSH_DYNVAR_->locadiaElectronicg[em]*conj(_MPCSH_DYNVAR_->locadiaElectronicg[_MPCSH_DYNVAR_->locActiveState]));
                _tempActiveStateProbabilityBuffer[em] /= creal(_MPCSH_DYNVAR_->locadiaElectronicg[_MPCSH_DYNVAR_->locActiveState]*conj(_MPCSH_DYNVAR_->locadiaElectronicg[_MPCSH_DYNVAR_->locActiveState]));
                _tempActiveStateProbabilityBuffer[em] = (_tempActiveStateProbabilityBuffer[em]>0)?_tempActiveStateProbabilityBuffer[em]:0.0;
                _tempActiveStateProbabilityBuffer[em] = (_tempActiveStateProbabilityBuffer[em]<1)?_tempActiveStateProbabilityBuffer[em]:1.0;
                // NOTE that as the nominator and the denominator is doubled as we use \sqrt{2}g, the final probability is the same as required.
            } else {
                _tempActiveStateProbabilityBuffer[em] = 0.0;
            }
        }

        for(int i = 0; i < _MPCSH_DYNVAR_->nF; i++) {
            _trialRandomNumber -= _tempActiveStateProbabilityBuffer[i];
            if(_trialRandomNumber < 0) {
                _trialActiveState = i;
                break;
            }   // if the loop does not generate a trialrandomnumber<0-solution, then trialActivestate is not updated.
        }        
        
        _SAFE_FREE(_tempActiveStateProbabilityBuffer);

        // 3fs.s try to perform the switching, and only after a succeeded switching can we update the active state.

        if((_MPCSH_DYNVAR_->locActiveState) != _trialActiveState) {    // HERE we perform a 'switching along nonadiabatic momentum direction'
            double* _tempJumpingDirection;
            _SAFE_MALLOC_DEVICE_(_tempJumpingDirection,double,_MPCSH_DYNVAR_->nN,sizeof(double));
            double _tempJumpingDirectionNormalization = 0.0, _tempJumpingAlpha, _tempJumpingBeta, _tempJumpingGamma, _tempJumpingDelta;
            // for(int i = 0; i < nN; i++) { // along P
            //     _tempJumpingDirection[i] = locNuclearP[i];
            //     _tempJumpingDirectionNormalization += locNuclearP[i]*locNuclearP[i];
            // }
            for(int i = 0; i < _MPCSH_DYNVAR_->nN; i++) { // along d, ie, NADC1
                _tempJumpingDirection[i] = _MPCSH_DYNVAR_->locNADC1[(_MPCSH_DYNVAR_->locActiveState)*_MPCSH_DYNVAR_->nF*_MPCSH_DYNVAR_->nN+_trialActiveState*_MPCSH_DYNVAR_->nN+i];
                _tempJumpingDirectionNormalization += _tempJumpingDirection[i]*_tempJumpingDirection[i];
            }
            _tempJumpingDirectionNormalization = sqrt(_tempJumpingDirectionNormalization);
            for(int i = 0; i < _MPCSH_DYNVAR_->nN; i++)
                _tempJumpingDirection[i] /= _tempJumpingDirectionNormalization;
            
            _tempJumpingAlpha = 0.0;
            for(int i = 0; i < _MPCSH_DYNVAR_->nN; i++) { // alpha = e^T M^{-1} e / 2
                _tempJumpingAlpha += 0.5*_tempJumpingDirection[i]*_tempJumpingDirection[i]/_MPCSH_DYNVAR_->locNuclearMass[i];
            }
            _tempJumpingBeta = 0.0;
            for(int i = 0; i < _MPCSH_DYNVAR_->nN; i++) { // beta = P^T M^{-1} e
                _tempJumpingBeta += _tempJumpingDirection[i]*_MPCSH_DYNVAR_->locNuclearP[i]/_MPCSH_DYNVAR_->locNuclearMass[i];
            }
            _tempJumpingDelta = _tempJumpingBeta*_tempJumpingBeta+4.0*_tempJumpingAlpha*(_MPCSH_DYNVAR_->locadiaPotential[_MPCSH_DYNVAR_->locActiveState]-_MPCSH_DYNVAR_->locadiaPotential[_trialActiveState]);
            if(_tempJumpingDelta >= 0) { // Jumping.
                if(_tempJumpingBeta >= 0) {
                    _tempJumpingGamma = (_tempJumpingBeta-sqrt(_tempJumpingDelta))/2.0/_tempJumpingAlpha;
                } else {
                    _tempJumpingGamma = (_tempJumpingBeta+sqrt(_tempJumpingDelta))/2.0/_tempJumpingAlpha;
                }
                for(int i = 0; i < _MPCSH_DYNVAR_->nN; i++) {
                    _MPCSH_DYNVAR_->locNuclearP[i] -= _tempJumpingGamma*_tempJumpingDirection[i];
                }
                // cerr << omp_get_thread_num() << " " << *locActiveState << " -> " << _trialActiveState << endl;
                _MPCSH_DYNVAR_->locActiveState = _trialActiveState;  // Only updated after a succeeded switching!!!!!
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
        // if(_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) {
        // NOTE We directly copy the force of the active state...
        for(int nk = 0; nk < _MPCSH_DYNVAR_->nN; nk++) {
            _MPCSH_DYNVAR_->locNuclearForce[nk] = -(_MPCSH_DYNVAR_->locadiadV[_MPCSH_DYNVAR_->locActiveState*_MPCSH_DYNVAR_->nN+nk]);
        }

        // } else if (_MPCSH_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC) {
 
        // ! The diabatic representation is not supported in the MPCSH dynamics and is already precluded in the parser.
        //     printf("[ERROR] The diabatic representation is not supported in the MPCSH dynamics.\n");
        //     exit(1);
 
        // }

        // 4a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MPCSH_SETUP_->timeStep/2.0);
    }
    
    return 0;
}