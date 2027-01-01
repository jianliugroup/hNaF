/**
 * @file device_nafcv_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the NaFcv dynamics function on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#define _NAFCV_MAX_TRIAL_STEPS_ 1024

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/dynamics/nafcv_dynamics.h"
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

#define _NAFCV_DYNAMICS_ ((struct nafcv_dynamics*)dynamics)
#define _NAFCV_DYNAMICS_SRC_ ((struct nafcv_dynamics*)dynamics_src)
#define _NAFCV_DYNAMICS_DST_ ((struct nafcv_dynamics*)dynamics_dst)
#define _NAFCV_SETUP_ ((struct setup_definition*)setup)
#define _NAFCV_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_nafcv_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_DEVICE_(dynamics,void,1,sizeof(struct nafcv_dynamics));
    return dynamics;
}

void device_nafcv_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    memcpy(dynamics_dst,dynamics_src,sizeof(struct nafcv_dynamics));

    return;
}

void device_nafcv_dynamics_deallocator(
    void* dynamics
) {
    free(_NAFCV_DYNAMICS_); dynamics = NULL;
    return;
}

int device_nafcv_dynamics_run(
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
) {
    int errorSignal = 0;

    // // * ---------------------------------------------------------- *
    // // * SKETCH OF DYNAMICS NAFCV                                     *
    // // * 0i. Initialization of the conservation energy and the act. *
    // // *    state.                                                  *
    // // * -------- IF nStep == 0 RETURN ---------------------------- *
    // // * -------- ELSE FOR STEPS ---------------------------------- *
    // // * ---------------- FLAG = 1 -------------------------------- *
    // // * ---------------- RECORD DYNVAR --------------------------- *
    // // * ---------------- TMPnStep = 1  --------------------------- *
    // // * ---------------- WHILE FLAG ------------------------------ *
    // // * 1a. p <- p + Fadia dt/2                                    *
    // // * 1a'. p <- (p rotating w.r.t. NAFCV)                          *
    // // *    IF [ROT FAILED] AND TMPnStep PERMITTED                  *
    // // *        TMPnStep *= 2                                       *
    // // *        RESTORE THE DYNVAR TO BE 'NOTHING HAPPENED'         *
    // // *        FLAGUTE = 0                                         *
    // // * 2x. g <- exp(-iHdt/2) g                                    *
    // // *    NOTE here an additional switch does not affect our res. *
    // // *    IF FLAGUTE = 0 RECALC                                   *
    // // * 3b. q <- q + dq/dt dt                                      *
    // // *    NOTE here we recalculate our FF                         *
    // // *    FLAGUTE = 0                                             *
    // // * 4x. g <- exp(-iHdt/2) g                                    *
    // // *    IF FLAGUTE = 0 RECALC                                   *
    // // * 40fs. calculate the active state and perform possible      *
    // // *       switching.                                           *
    // // * 5a. p <- p + dp/dt dt/2                                    *
    // // * 5a'. p <- (p rotating w.r.t. NAFCV)                          *
    // // *    IF [ROT FAILED] AND TMPnStep PERMITTED                  *
    // // *        TMPnStep *= 2                                       *
    // // *        RESTORE THE DYNVAR TO BE 'NOTHING HAPPENED'         *
    // // *        FLAGUTE = 0                                         *
    // // * 6f. FLAG = 0                                               *
    // // * ---------------- END WHILE ------------------------------- *

    // 0i. Initialization of the conservation of energy and the active state
    if(_NAFCV_SETUP_->flagActiveStateInitialized == 0) {

        // ! If the active state is not initialized, we initialize the active state in the dynamical function.
        // We set the flag to be "initialized" when entering this region.
        _NAFCV_SETUP_->flagActiveStateInitialized = 1;

        // ! We calculate the initial active state by choosing the maximized populated state.
        // ! NOTICE THAT the population is calculated by the corresponding definitions in the dynamics, namely here ON THE STIEFEL MANIFOLD !!!!!

        int _trialActiveState = 0;  // trial active state
        double _tempActivePop = 0.0, _tempPtrPop;  // temporary active population and pointer population
        for(int ek = 0; ek < _NAFCV_DYNAMICS_->nF; ek++) {

            // ! For each state we calculate the population defined on the stiefel manifold...

            _tempPtrPop = 0.5*creal(_NAFCV_DYNVAR_->locadiaElectronicg[ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicg[ek]));
            for(int cvk = 0; cvk < _NAFCV_DYNAMICS_->nF; cvk++) {
                _tempPtrPop -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*creal(
                    _NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek])
                );
            }

            // ! If the population is larger than the current maximum, we update the trial active state and the temporary active population.

            if(_tempPtrPop >= _tempActivePop) {
                _trialActiveState = ek;
                _tempActivePop = _tempPtrPop;
            }

        }

        // ! ... and the active state is defined as the maximum populated state.
        _NAFCV_DYNVAR_->locActiveState = _trialActiveState;

        // ! Next, we calculate the initial energy of NAF.
        _NAFCV_DYNVAR_->locConservation = 0.0;
        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
            _NAFCV_DYNVAR_->locConservation += 0.5*_NAFCV_DYNVAR_->locNuclearP[nk]*_NAFCV_DYNVAR_->locNuclearP[nk]/_NAFCV_DYNVAR_->locNuclearMass[nk];  // Kinetic energy
        }
        _NAFCV_DYNVAR_->locConservation += _NAFCV_DYNVAR_->locadiaPotential[_NAFCV_DYNVAR_->locActiveState];  // Potential energy
    }

    // ! If nStep == 0, the dynamics function is called to initialize the active state and the conservation of energy only, and is required to return directly.
    if(nStep == 0)
        return 0;

    device_AdiaDiabTransformationInner_kernel_dynamics(
        dynamical_variables,
        _NAFCV_SETUP_->representationDynamics,
        _NAFCV_SETUP_->representationDynamicsElectronic
    );
    device_AdiaDiabTransformationInner_kernel_dynamics_CV(
        dynamical_variables,
        _NAFCV_SETUP_->representationDynamics,
        _NAFCV_SETUP_->representationDynamicsElectronic
    );

    // ! If nStep != 0, the dynamics function is called to perform the dynamics evolution.
    void* _tmpDynvarStorage;

    _tmpDynvarStorage = device_dynamical_variables_copyallocator(dynamical_variables,setup,system);   // Allocate the dynamical variable storage for adjustable steps
    

    double* _buffer_pi;                     // mass-weighted momentum               Pi
    double* _buffer_eb;                     // unit vector for mass-weighted NaF    eB
    double* _buffer_respi;                  // residue of Pi perpendicular to eB    resPi
    dcmplx* _buffer_af;                     // effective electronic density matrix
    dcmplx* _buffer_afq;                    // Q-matrix for nonadiabatic force
    double _tmpEnkin, _tmpB, _tmppipar, _tmpBP;
    double _tmpSqrt2Enkin;
    
    dcmplx* _buffer_Veff;
    dcmplx* _buffer_Ute;
    
    _SAFE_MALLOC_DEVICE_(_buffer_pi,double,_NAFCV_DYNVAR_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_buffer_eb,double,_NAFCV_DYNVAR_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_buffer_respi,double,_NAFCV_DYNVAR_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_buffer_af,dcmplx,_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nF,sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_(_buffer_afq,dcmplx,_NAFCV_DYNVAR_->nF,sizeof(dcmplx));

    _SAFE_MALLOC_DEVICE_( _buffer_Veff,dcmplx,_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nF,sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_( _buffer_Ute,dcmplx,_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nF,sizeof(dcmplx));

    // ! Set to 1 after a Ute is calculated
    // ! Set to 0 after resp. r (diab) / (r,p) (adia) is updated or looped.
    int _flagUteValid = 0;

    for(long long int step = 0; step < nStep; step++) {
        
        // ! For each dynamical step

        int _loopFlag = 1;  // Loop flag
        int _tmpNSmallStep = 1;  // Temporary small step number <= _NAFCV_MAX_TRIAL_STEPS_

        device_dynamical_variables_copier(dynamical_variables,_tmpDynvarStorage,setup,system);  // Copy the dynamical variables to the temporary storage

        while(_loopFlag != 0) { // ! While loop continues
            
            double _tmpTimeStep = _NAFCV_SETUP_->timeStep/_tmpNSmallStep;  // ! The time step for each small step

            for(int _tmpStep = 0; _tmpStep < _tmpNSmallStep; _tmpStep++) {  // ! For each small step

                // // * sketch of dynamics
                // // * 1a. p <- p + Fadia dt/2                                    *
                // // * 1a'. p <- (p rotating w.r.t. NAFCV)                          *
                // // *    IF [ROT FAILED] AND TMPnStep PERMITTED                  *
                // // *        TMPnStep *= 2                                       *
                // // *        RESTORE THE DYNVAR TO BE 'NOTHING HAPPENED'         *
                // // *        FLAGUTE = 0                                         *
                // // * 2x. g <- exp(-iHdt/2) g                                    *
                // // *    NOTE here an additional switch does not affect our res. *
                // // *    IF FLAGUTE = 0 RECALC                                   *
                // // * 3b. q <- q + dq/dt dt                                      *
                // // *    NOTE here we recalculate our FF                         *
                // // *    FLAGUTE = 0                                             *
                // // * 4x. g <- exp(-iHdt/2) g                                    *
                // // *    IF FLAGUTE = 0 RECALC                                   *
                // // * 40fs. calculate the active state and perform possible      *
                // // *       switching.                                           *
                // // * 5a. p <- p + dp/dt dt/2                                    *
                // // * 5a'. p <- (p rotating w.r.t. NAFCV)                          *
                // // *    IF [ROT FAILED] AND TMPnStep PERMITTED                  *
                // // *        TMPnStep *= 2                                       *
                // // *        RESTORE THE DYNVAR TO BE 'NOTHING HAPPENED'         *
                // // *        FLAGUTE = 0                                         *
                // // * 6f. FLAG = 0                                               *

                // // * 1a. p <- p + Fadia dt/2

                // // * 1a1. Calculate the adiabatic force
                for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                    _NAFCV_DYNVAR_->locNuclearForce[nk] = -(_NAFCV_DYNVAR_->locadiadV[_NAFCV_DYNVAR_->locActiveState*_NAFCV_DYNVAR_->nN+nk]);
                }
                // // * 1a2. update the act of adiabatic force on momentum.
                device_updateMomentum_kernel_dynamics(dynamical_variables,_tmpTimeStep/2.0);

                
                // // * 1a'. p <- (p rotating w.r.t. NAFCV)                          *
                // // *    IF [ROT FAILED] AND TMPnStep PERMITTED                  *
                // // *        TMPnStep *= 2                                       *
                // // *        RESTORE THE DYNVAR TO BE 'NOTHING HAPPENED'         *
                // // *        FLAGUTE = 0                                         *

                if(_NAFCV_DYNVAR_->nN <= 1) {

                    // ! 1-dimension: No NAF is cast.
                    // ! Done.

                } else {

                    // ! >= 2-dimension. NaF is cast.
                    
                    // // * 1a'.1 Calculate the nonadiabatic force
                    // ! For changing NaF definition, please change the estimation of rho_eff.
                    // ! There are three Rho_effs in total.
                    // ! Adiabatic NaF: Rho_eff adiabatic
                    // ! Diabatic Naf: Rho_eff diabatic, and adiabatic diag'nal.
                    switch (_NAFCV_SETUP_->representationDynamics)
                    {
                    case _REPRESENTATION_ADIABATIC:

                        // // * 1a'.1.adia.1 Calculate the Rho_eff under adiabatic representation.
                        // // *                The formula is g_m g*_n/2 - gamma delta_{mn}.
                        // // *                This does not require a set-to-zero for _buffer_af.
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] = 0.5*_NAFCV_DYNVAR_->locadiaElectronicg[ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicg[el]);
                                for(int cvk = 0; cvk < _NAFCV_DYNVAR_->nF; cvk++) {
                                    _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*(
                                        _NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+el])
                                    );
                                }
                            }
                        }

                        // // * 1a'.1.adia.2 Calculate NAF under adiabatic representation.
                        // // *                This requires a done set-to-zero for _NAFCV_DYNVAR_->locNuclearForce.
                        // ! Note that here we use negative NaF.
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _NAFCV_DYNVAR_->locNuclearForce[nk] = 0.0;
                        }
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                if(ek != el) {
                                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                                        _NAFCV_DYNVAR_->locNuclearForce[nk] += creal(
                                            (_NAFCV_DYNVAR_->locadiaPotential[ek]-_NAFCV_DYNVAR_->locadiaPotential[el])*_NAFCV_DYNVAR_->locNADC1[el*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+ek*_NAFCV_DYNVAR_->nN+nk]*_buffer_af[ek*_NAFCV_DYNVAR_->nF+el]
                                        );
                                    }
                                }
                            }
                        }
                        break;
                    
                    case _REPRESENTATION_NONADC_DIABATIC:


                        // // * 1a'.1.diab.1 Calculate the Rho_eff under diabatic representation.
                        // // *                The formula is g_m g*_n/2 - gamma delta_{mn}.
                        // // *                This does not require a set-to-zero for _buffer_af.
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] = 0.5*_NAFCV_DYNVAR_->locdiabElectronicg[ek]*conj(_NAFCV_DYNVAR_->locdiabElectronicg[el]);
                                for(int cvk = 0; cvk < _NAFCV_DYNVAR_->nF; cvk++) {
                                    _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*(
                                        _NAFCV_DYNVAR_->locdiabElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek]*conj(_NAFCV_DYNVAR_->locdiabElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+el])
                                    );
                                }
                            }
                        }

                        // // * 1a'.1.diab.2 Calculate the minus-diagonal correction Q to Rho_eff under diabatic representation.
                        // // *                The formula is - (g_m g*_n/2 - gamma delta_{mn}) (adiabatic) to diabatic..
                        // // *                This does not require a set-to-zero for _buffer_afq.
                        // // *                This does not require a set-to-zero for _buffer_af.
                        for(int er = 0; er < _NAFCV_DYNVAR_->nF; er++) {
                            _buffer_afq[er] = 0.5*_NAFCV_DYNVAR_->locadiaElectronicg[er]*conj(_NAFCV_DYNVAR_->locadiaElectronicg[er]);
                            for(int cvk = 0; cvk < _NAFCV_DYNVAR_->nF; cvk++) {
                                _buffer_afq[er] -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*(
                                    _NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+er]*conj(_NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+er])
                                );
                            }
                            _buffer_afq[er] = -_buffer_afq[er];
                        }
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                for(int er = 0; er < _NAFCV_DYNVAR_->nF; er++) {
                                    _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] += _NAFCV_DYNVAR_->locAdiaTransform[ek*_NAFCV_DYNVAR_->nF+er]*_buffer_afq[er]*conj(_NAFCV_DYNVAR_->locAdiaTransform[el*_NAFCV_DYNVAR_->nF+er]);
                                }
                            }
                        }

                        // // * 1a'.1.diab.3 Calculate NAF under diabatic representation.
                        // // *                This requires a done set-to-zero for _NAFCV_DYNVAR_->locNuclearForce.
                        // ! Note that here we calculatre negative NaF.
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _NAFCV_DYNVAR_->locNuclearForce[nk] = 0.0;
                        }
                        if(_NAFCV_DYNAMICS_->switchDiabConstCp == 0) {
                            for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                                for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                                        _NAFCV_DYNVAR_->locNuclearForce[nk] += creal(_NAFCV_DYNVAR_->locdiabdV[ek*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+el*_NAFCV_DYNVAR_->nN+nk]*_buffer_af[el*_NAFCV_DYNVAR_->nF+ek]);
                                    }
                                }
                            }
                        } else {
                            for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                                for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                                    _NAFCV_DYNVAR_->locNuclearForce[nk] += creal(_NAFCV_DYNVAR_->locdiabdV[ek*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+ek*_NAFCV_DYNVAR_->nN+nk]*_buffer_af[ek*_NAFCV_DYNVAR_->nF+ek]);
                                }
                            }
                        }

                        break;

                    default:

                        printf("[ERROR] device_nafcv_dynamics_run(): The dynamics representation is not supported.\n");
                        return -1;
                        break;

                    }

                    // // * 1a'.2 Calculate the auxiliary variables

                    // ? Mass-weighted momentum Pi = M^{-1/2} . P
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_pi[nk] = _NAFCV_DYNVAR_->locNuclearP[nk]/sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]);

                    // ? Unit vector and norm of NaF B = M^{-1/2} . (-F_NaF)
                    // ! Note that here we have calculated -F_NaF into locNuclearForce.
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_eb[nk] = _NAFCV_DYNVAR_->locNuclearForce[nk]/sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]);
                    _tmpB = 0.0;
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _tmpB += _buffer_eb[nk]*_buffer_eb[nk];
                    _tmpB = sqrt(_tmpB);
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_eb[nk] /= _tmpB;
                    
                    // ? Current kinetic energy and crsp. \sqrt{2 Ek}
                    _tmpEnkin = 0.0;
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _tmpEnkin += 0.5*_NAFCV_DYNVAR_->locNuclearP[nk]*_NAFCV_DYNVAR_->locNuclearP[nk]/_NAFCV_DYNVAR_->locNuclearMass[nk];
                    _tmpSqrt2Enkin = sqrt(2.0*_tmpEnkin);
                    
                    // ? Pi \cdot eb, i.e., the projection along eb
                    _tmppipar = 0.0;
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _tmppipar += _buffer_pi[nk] * _buffer_eb[nk];
                    
                    // ? the orthogonal complementary of Pi w.r.t. eb
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_respi[nk] = _buffer_pi[nk] - _tmppipar*_buffer_eb[nk];
                    
                    // // * 1a'.3 Cast the NaF rotating
                    if(
                        (_tmpB*(_tmpTimeStep/2.0)/_tmpSqrt2Enkin) < 1.0e-20
                    ) {
                        
                        // // * 1a'.3.a B(dt/2)/sqrt(2Ek) < 1.0e-20 (it is always positive)...

                        _tmpBP = 0.0;
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _tmpBP += _tmpB * _buffer_eb[nk] / sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]) * _NAFCV_DYNVAR_->locNuclearP[nk];
                        }
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _NAFCV_DYNVAR_->locNuclearP[nk] = (
                                1.0
                                + (_tmpTimeStep/2.0) * _tmpBP / 2.0 / _tmpEnkin
                            ) * _NAFCV_DYNVAR_->locNuclearP[nk]
                            - (_tmpTimeStep/2.0) * sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]) * _tmpB * _buffer_eb[nk];
                        }

                    } else {
                        
                        // // * 1a'.3.? B(dt/2)/sqrt(2Ek) > 1.0e-20 (it is always positive)...

                        double _tmpBexp = exp(-_tmpB*(_tmpTimeStep/2.0)/_tmpSqrt2Enkin);
                        double _tmpDenominator = (_tmpSqrt2Enkin - _tmppipar)
                            + (_tmppipar + _tmpSqrt2Enkin) * _tmpBexp * _tmpBexp;
                        double _tmpFactor1 = _tmpSqrt2Enkin * (
                            (_tmppipar - _tmpSqrt2Enkin)
                            + (_tmppipar + _tmpSqrt2Enkin) * _tmpBexp * _tmpBexp
                        );
                        double _tmpFactor2 = 2.0*_tmpSqrt2Enkin* _tmpBexp;

                        if(
                            (_tmpBexp > 100.0)
                            && (fabs(1.0-_tmppipar/_tmpSqrt2Enkin) < 1.0e-20)
                        ) {
                            
                            // // * 1a'.3.b Denominator -> 0. An ATS procedure should be cast.

                            // ! Loop.
                            
                            // ! If it is on, we perform the multiscale procedure.
                            // ! A failed constraint rescaling
                            if(_tmpNSmallStep > _NAFCV_MAX_TRIAL_STEPS_) {

                                // ! Maximum trial steps reached. We do not deprecate steps.
                                _loopFlag = 0;

                            } else {

                                // ! Maximum trial steps not reached. We double the trial steps, restore the dynamical variables and break the for-loop to continue a new loop
                                
                                _loopFlag = 1;
                                _tmpNSmallStep *= 2;
                                device_dynamical_variables_copier(_tmpDynvarStorage,dynamical_variables,setup,system);
                                _flagUteValid = 0;

                                break;

                            }
                        } else {

                            // // * 1a'.3.c No numerical instability is encountered.

                            // ! Normal.
                            for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {

                                _NAFCV_DYNVAR_->locNuclearP[nk] = sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]) * (
                                    _tmpFactor1 * _buffer_eb[nk]
                                    + _tmpFactor2 * _buffer_respi[nk]
                                ) / _tmpDenominator;

                            }

                        }
                    }

                }

                // // * 2x. g <- exp(-iHdt/2) g
                // // *    NOTE here an additional switch does not affect our res. *
                // // *    IF FLAGUTE = 0 RECALC                                   *
                // // * 2x.1 generate Ute if required

                // // * 2x.1 prepare the effective Hamiltonian and Ute if required
                if(_flagUteValid != 1) {

                    // ! No available Ute

                    // // * 2x.1.a.1 Calculate Veff
                    if(_NAFCV_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC) {
                        
                        // The following code is equivalent to the following line,
                        // for(int emn = 0; emn < _NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nF; emn++) {
                        //     _buffer_Veff[emn] = _NAFCV_DYNVAR_->locdiabPotential[emn];
                        // }
                        memcpy(_buffer_Veff,_NAFCV_DYNVAR_->locdiabPotential,_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nF*sizeof(dcmplx));

                    } else if (_NAFCV_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC) {

                        for(int en = 0; en < _NAFCV_DYNVAR_->nF; en++) {
                            for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                                _buffer_Veff[en*_NAFCV_DYNVAR_->nF+ek] = (en==ek)?_NAFCV_DYNVAR_->locadiaPotential[en]:0.0;
                                for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                                    _buffer_Veff[en*_NAFCV_DYNVAR_->nF+ek] += -I*_NAFCV_DYNVAR_->locNuclearP[nk]/_NAFCV_DYNVAR_->locNuclearMass[nk]*_NAFCV_DYNVAR_->locNADC1[en*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+ek*_NAFCV_DYNVAR_->nN+nk];
                            }
                        }
                    }
                        
                    // // * 2x.1.a.2 Calculate Ute
                    errorSignal = device_calculateunitary_evolution_matrix_kernel_dynamics(
                        dynamical_variables,
                        _buffer_Veff,
                        _tmpTimeStep/2.0,
                        _buffer_Ute
                    );
                
                    if(errorSignal != 0) {
                        printf("[ERROR] device_nafcv_dynamics_run(): device_calculateunitary_evolution_matrix_kernel_dynamics failed with return %d.\n", errorSignal);
                        return -1;
                    }

                    _flagUteValid = 1;   // ! Reset Ute to valid
                }

                // // * 2x.2 cast the evolution of electronic coefficients
                device_updateElectronicg_kernel_dynamics(
                    dynamical_variables,
                    _buffer_Ute,
                    _NAFCV_SETUP_->representationDynamicsElectronic
                );
                device_updateElectronicg_kernel_dynamics_CV(
                    dynamical_variables,
                    _buffer_Ute,
                    _NAFCV_SETUP_->representationDynamicsElectronic
                );

                device_AdiaDiabTransformationInner_kernel_dynamics(
                    dynamical_variables,
                    _NAFCV_SETUP_->representationDynamicsElectronic,
                    _NAFCV_SETUP_->representationDynamics
                );
                device_AdiaDiabTransformationInner_kernel_dynamics_CV(
                    dynamical_variables,
                    _NAFCV_SETUP_->representationDynamicsElectronic,
                    _NAFCV_SETUP_->representationDynamics
                );

                // // * 3b. q <- q + dq/dt dt
                // // *    NOTE here we recalculate our FF                         *
                // // *    FLAGUTE = 0                                             *

                // // * 3b.1 update nuclear position
                device_updateCoordinate_kernel_dynamics(dynamical_variables,_tmpTimeStep);

                // // * 3b.2 generate force field and corresponding adiabatic<->diabatic transformation
                _NAFCV_SETUP_->device_systemForceField(
                    system,
                    _NAFCV_DYNVAR_->locNuclearX,
                    _NAFCV_DYNVAR_->locNuclearP,
                    _NAFCV_DYNVAR_->locdiabPotential,
                    _NAFCV_DYNVAR_->locdiabdV,
                    _NAFCV_DYNVAR_->locadiaPotential,
                    _NAFCV_DYNVAR_->locadiadV,
                    _NAFCV_DYNVAR_->locNADC1
                ); _flagUteValid = 0;    // ! Note that here the previous Ute is no longer valid.

                // /**
                // * @brief Representation transformation after the force field is generated.
                // * @note Note that the illegal transformation combinations are checked and precluded in this part.
                // * 
                // */
                
                if (_NAFCV_SETUP_->representationSystem == _REPRESENTATION_DIABATIC) {

                    if(
                        _NAFCV_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC
                    ) {
                        errorSignal = device_generateTransformation_kernel_dynamics(dynamical_variables);
                        if(errorSignal != 0) {
                            printf("[ERROR] device_nafcv_dynamics_run(): device_generateTransformation_kernel_dynamics failed with return %d.\n", errorSignal);
                            return -1;
                        }
                    } else if (
                        _NAFCV_SETUP_->representationDynamics == _REPRESENTATION_NONADC_DIABATIC
                    ) {
                        errorSignal = device_generateTransformation_kernel_dynamics_nonadc(dynamical_variables);
                        if(errorSignal != 0) {
                            printf("[ERROR] device_nafcv_dynamics_run(): device_generateTransformation_kernel_dynamics_nonadc failed with return %d.\n", errorSignal);
                            return -1;
                        }
                    }
                }

                // // * 4x. g <- exp(-iHdt/2) g
                // // *    NOTE here an additional switch does not affect our res. *
                // // *    IF FLAGUTE = 0 RECALC                                   *
                // // * 4x.1 generate Ute if required

                // // * 4x.1 prepare the effective Hamiltonian and Ute if required
                if(_flagUteValid != 1) {

                    // ! No available Ute

                    // // * 4x.1.a.1 Calculate Veff
                    if(_NAFCV_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC) {
                        
                        // The following code is equivalent to the following line,
                        // for(int emn = 0; emn < _NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nF; emn++) {
                        //     _buffer_Veff[emn] = _NAFCV_DYNVAR_->locdiabPotential[emn];
                        // }
                        memcpy(_buffer_Veff,_NAFCV_DYNVAR_->locdiabPotential,_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nF*sizeof(dcmplx));

                    } else if (_NAFCV_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC) {

                        for(int en = 0; en < _NAFCV_DYNVAR_->nF; en++) {
                            for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                                _buffer_Veff[en*_NAFCV_DYNVAR_->nF+ek] = (en==ek)?_NAFCV_DYNVAR_->locadiaPotential[en]:0.0;
                                for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                                    _buffer_Veff[en*_NAFCV_DYNVAR_->nF+ek] += -I*_NAFCV_DYNVAR_->locNuclearP[nk]/_NAFCV_DYNVAR_->locNuclearMass[nk]*_NAFCV_DYNVAR_->locNADC1[en*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+ek*_NAFCV_DYNVAR_->nN+nk];
                            }
                        }
                    }
                        
                    // // * 4x.1.a.2 Calculate Ute
                    errorSignal = device_calculateunitary_evolution_matrix_kernel_dynamics(
                        dynamical_variables,
                        _buffer_Veff,
                        _tmpTimeStep/2.0,
                        _buffer_Ute
                    );
                
                    if(errorSignal != 0) {
                        printf("[ERROR] device_nafcv_dynamics_run(): device_calculateunitary_evolution_matrix_kernel_dynamics failed with return %d.\n", errorSignal);
                        return -1;
                    }

                    _flagUteValid = 1;   // ! Reset Ute to valid
                }

                // // * 4x.2 cast the evolution of electronic coefficients
                device_updateElectronicg_kernel_dynamics(
                    dynamical_variables,
                    _buffer_Ute,
                    _NAFCV_SETUP_->representationDynamicsElectronic
                );
                device_updateElectronicg_kernel_dynamics_CV(
                    dynamical_variables,
                    _buffer_Ute,
                    _NAFCV_SETUP_->representationDynamicsElectronic
                );

                device_AdiaDiabTransformationInner_kernel_dynamics(
                    dynamical_variables,
                    _NAFCV_SETUP_->representationDynamicsElectronic,
                    _NAFCV_SETUP_->representationDynamics
                );
                device_AdiaDiabTransformationInner_kernel_dynamics_CV(
                    dynamical_variables,
                    _NAFCV_SETUP_->representationDynamicsElectronic,
                    _NAFCV_SETUP_->representationDynamics
                );

                // // * 40fs. calculate the active state and perform possible switching.
                // // * 40fs.1 calculate the active state
                int _trialActiveState = 0;
                double _tempActivePop = 0.0, _tempPtrPop;
                for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                    _tempPtrPop = 0.5*creal(_NAFCV_DYNVAR_->locadiaElectronicg[ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicg[ek]));
                    for(int cvk = 0; cvk < _NAFCV_DYNVAR_->nF; cvk++) {
                        _tempPtrPop -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*creal(
                            _NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek])
                        );
                    }
                    if(_tempPtrPop >= _tempActivePop) {
                        _trialActiveState = ek;
                        _tempActivePop = _tempPtrPop;
                    }
                }

                // // * 40fs.2 try to perform the switching, and only after a succeeded switching can we update the active state.

                if(_NAFCV_DYNVAR_->locActiveState != _trialActiveState) {    // HERE we perform a 'switching along momentum without reflection'.
                    
                    // Before: No stepwise energy conservation
                    // double _tempKineticEnergy = 0.0, _tempKineticEnergyAfterSwitching, _tempMomentumScale;
                    // for(int nk = 0; nk < nN; nk++)
                    //     _tempKineticEnergy += 0.5*locNuclearP[nk]*locNuclearP[nk]/dynNuclearMass[batch][nk];
                    
                    // _tempKineticEnergyAfterSwitching = _tempKineticEnergy+locadiaPotential[(*locActiveState)]-locadiaPotential[_trialActiveState];

                    // if(_tempKineticEnergyAfterSwitching >= 0) {  // nonnegative kinetic energy after switching. Rescaling along P.
                    //     _tempMomentumScale = sqrt(_tempKineticEnergyAfterSwitching/_tempKineticEnergy);
                    //     for(int nk = 0; nk < nN; nk++)
                    //         locNuclearP[nk] *= _tempMomentumScale;
                    //     (*locActiveState) = _trialActiveState;  // Only updated after a succeeded switching!!!!!
                    // } else {    // a failed switching.
                    //     // No reflection.
                    //     // No active state update.
                    // }

                    // Now: energy conservation, stepwise. The result might not be robust !!!
                    double _40fs_tempKineticEnergy = 0.0, _40fs_tempKineticEnergyAfterSwitching, _40fs_tempMomentumScale;
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _40fs_tempKineticEnergy += 0.5*_NAFCV_DYNVAR_->locNuclearP[nk]*_NAFCV_DYNVAR_->locNuclearP[nk]/_NAFCV_DYNVAR_->locNuclearMass[nk];
                    
                    _40fs_tempKineticEnergyAfterSwitching =  _40fs_tempKineticEnergy + _NAFCV_DYNVAR_->locadiaPotential[_NAFCV_DYNVAR_->locActiveState] -_NAFCV_DYNVAR_->locadiaPotential[_trialActiveState];

                    if(_40fs_tempKineticEnergyAfterSwitching >= 0) {  // nonnegative kinetic energy after switching. Rescaling along P.
                        _40fs_tempMomentumScale = sqrt(_40fs_tempKineticEnergyAfterSwitching/_40fs_tempKineticEnergy);
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                            _NAFCV_DYNVAR_->locNuclearP[nk] *= _40fs_tempMomentumScale;
                        _NAFCV_DYNVAR_->locActiveState = _trialActiveState;  // Only updated after a succeeded switching!!!!!
                    } else {    // a failed switching.
                        // No reflection.
                        // No active state update.
                    }

                } else {
                    // ACTIVE STATE REMAINS. PASS.
                }


                // // * 5a'. p <- (p rotating w.r.t. NAFCV)                          *
                // // *    IF [ROT FAILED] AND TMPnStep PERMITTED                  *
                // // *        TMPnStep *= 2                                       *
                // // *        RESTORE THE DYNVAR TO BE 'NOTHING HAPPENED'         *
                // // *        FLAGUTE = 0                                         *

                if(_NAFCV_DYNVAR_->nN <= 1) {

                    // ! 1-dimension: No NAF is cast.
                    // ! Done.

                } else {

                    // ! >= 2-dimension. NaF is cast.
                    
                    // // * 5a'.1 Calculate the nonadiabatic force
                    // ! For changing NaF definition, please change the estimation of rho_eff.
                    // ! There are three Rho_effs in total.
                    // ! Adiabatic NaF: Rho_eff adiabatic
                    // ! Diabatic Naf: Rho_eff diabatic, and adiabatic diag'nal.
                    switch (_NAFCV_SETUP_->representationDynamics)
                    {
                    case _REPRESENTATION_ADIABATIC:

                        // // * 5a'.1.adia.1 Calculate the Rho_eff under adiabatic representation.
                        // // *                The formula is g_m g*_n/2 - gamma delta_{mn}.
                        // // *                This does not require a set-to-zero for _buffer_af.
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] = 0.5*_NAFCV_DYNVAR_->locadiaElectronicg[ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicg[el]);
                                for(int cvk = 0; cvk < _NAFCV_DYNVAR_->nF; cvk++) {
                                    _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*(
                                        _NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek]*conj(_NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+el])
                                    );
                                }
                            }
                        }

                        // // * 5a'.1.adia.2 Calculate NAF under adiabatic representation.
                        // // *                This requires a done set-to-zero for _NAFCV_DYNVAR_->locNuclearForce.
                        // ! Note that here we use negative NaF.
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _NAFCV_DYNVAR_->locNuclearForce[nk] = 0.0;
                        }
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                if(ek != el) {
                                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                                        _NAFCV_DYNVAR_->locNuclearForce[nk] += creal(
                                            (_NAFCV_DYNVAR_->locadiaPotential[ek]-_NAFCV_DYNVAR_->locadiaPotential[el])*_NAFCV_DYNVAR_->locNADC1[el*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+ek*_NAFCV_DYNVAR_->nN+nk]*_buffer_af[ek*_NAFCV_DYNVAR_->nF+el]
                                        );
                                    }
                                }
                            }
                        }
                        break;
                    
                    case _REPRESENTATION_NONADC_DIABATIC:


                        // // * 5a'.1.diab.1 Calculate the Rho_eff under diabatic representation.
                        // // *                The formula is g_m g*_n/2 - gamma delta_{mn}.
                        // // *                This does not require a set-to-zero for _buffer_af.
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] = 0.5*_NAFCV_DYNVAR_->locdiabElectronicg[ek]*conj(_NAFCV_DYNVAR_->locdiabElectronicg[el]);
                                for(int cvk = 0; cvk < _NAFCV_DYNVAR_->nF; cvk++) {
                                    _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*(
                                        _NAFCV_DYNVAR_->locdiabElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+ek]*conj(_NAFCV_DYNVAR_->locdiabElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+el])
                                    );
                                }
                            }
                        }

                        // // * 5a'.1.diab.2 Calculate the minus-diagonal correction Q to Rho_eff under diabatic representation.
                        // // *                The formula is - (g_m g*_n/2 - gamma delta_{mn}) (adiabatic) to diabatic..
                        // // *                This does not require a set-to-zero for _buffer_afq.
                        // // *                This does not require a set-to-zero for _buffer_af.
                        for(int er = 0; er < _NAFCV_DYNVAR_->nF; er++) {
                            _buffer_afq[er] = 0.5*_NAFCV_DYNVAR_->locadiaElectronicg[er]*conj(_NAFCV_DYNVAR_->locadiaElectronicg[er]);
                            for(int cvk = 0; cvk < _NAFCV_DYNVAR_->nF; cvk++) {
                                _buffer_afq[er] -= 0.5*_NAFCV_DYNVAR_->locElectronicCVs[cvk]*(
                                    _NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+er]*conj(_NAFCV_DYNVAR_->locadiaElectronicCVg[cvk*_NAFCV_DYNVAR_->nF+er])
                                );
                            }
                            _buffer_afq[er] = -_buffer_afq[er];
                        }
                        for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                            for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                for(int er = 0; er < _NAFCV_DYNVAR_->nF; er++) {
                                    _buffer_af[ek*_NAFCV_DYNVAR_->nF+el] += _NAFCV_DYNVAR_->locAdiaTransform[ek*_NAFCV_DYNVAR_->nF+er]*_buffer_afq[er]*conj(_NAFCV_DYNVAR_->locAdiaTransform[el*_NAFCV_DYNVAR_->nF+er]);
                                }
                            }
                        }

                        // // * 5a'.1.diab.3 Calculate NAF under diabatic representation.
                        // // *                This requires a done set-to-zero for _NAFCV_DYNVAR_->locNuclearForce.
                        // ! Note that here we calculatre negative NaF.
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _NAFCV_DYNVAR_->locNuclearForce[nk] = 0.0;
                        }
                        if(_NAFCV_DYNAMICS_->switchDiabConstCp == 0) {
                            for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                                for(int el = 0; el < _NAFCV_DYNVAR_->nF; el++) {
                                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                                        _NAFCV_DYNVAR_->locNuclearForce[nk] += creal(_NAFCV_DYNVAR_->locdiabdV[ek*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+el*_NAFCV_DYNVAR_->nN+nk]*_buffer_af[el*_NAFCV_DYNVAR_->nF+ek]);
                                    }
                                }
                            }
                        } else {
                            for(int ek = 0; ek < _NAFCV_DYNVAR_->nF; ek++) {
                                for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                                    _NAFCV_DYNVAR_->locNuclearForce[nk] += creal(_NAFCV_DYNVAR_->locdiabdV[ek*_NAFCV_DYNVAR_->nF*_NAFCV_DYNVAR_->nN+ek*_NAFCV_DYNVAR_->nN+nk]*_buffer_af[ek*_NAFCV_DYNVAR_->nF+ek]);
                                }
                            }
                        }

                        break;

                    default:

                        printf("[ERROR] device_nafcv_dynamics_run(): The dynamics representation is not supported.\n");
                        return -1;
                        break;

                    }

                    // // * 5a'.2 Calculate the auxiliary variables

                    // ? Mass-weighted momentum Pi = M^{-1/2} . P
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_pi[nk] = _NAFCV_DYNVAR_->locNuclearP[nk]/sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]);

                    // ? Unit vector and norm of NaF B = M^{-1/2} . (-F_NaF)
                    // ! Note that here we have calculated -F_NaF into locNuclearForce.
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_eb[nk] = _NAFCV_DYNVAR_->locNuclearForce[nk]/sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]);
                    _tmpB = 0.0;
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _tmpB += _buffer_eb[nk]*_buffer_eb[nk];
                    _tmpB = sqrt(_tmpB);
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_eb[nk] /= _tmpB;
                    
                    // ? Current kinetic energy and crsp. \sqrt{2 Ek}
                    _tmpEnkin = 0.0;
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _tmpEnkin += 0.5*_NAFCV_DYNVAR_->locNuclearP[nk]*_NAFCV_DYNVAR_->locNuclearP[nk]/_NAFCV_DYNVAR_->locNuclearMass[nk];
                    _tmpSqrt2Enkin = sqrt(2.0*_tmpEnkin);
                    
                    // ? Pi \cdot eb, i.e., the projection along eb
                    _tmppipar = 0.0;
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _tmppipar += _buffer_pi[nk] * _buffer_eb[nk];
                    
                    // ? the orthogonal complementary of Pi w.r.t. eb
                    for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++)
                        _buffer_respi[nk] = _buffer_pi[nk] - _tmppipar*_buffer_eb[nk];
                    
                    // // * 5a'.3 Cast the NaF rotating
                    if(
                        (_tmpB*(_tmpTimeStep/2.0)/_tmpSqrt2Enkin) < 1.0e-20
                    ) {
                        
                        // // * 5a'.3.a B(dt/2)/sqrt(2Ek) < 1.0e-20 (it is always positive)...

                        _tmpBP = 0.0;
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _tmpBP += _tmpB * _buffer_eb[nk] / sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]) * _NAFCV_DYNVAR_->locNuclearP[nk];
                        }
                        for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                            _NAFCV_DYNVAR_->locNuclearP[nk] = (
                                1.0
                                + (_tmpTimeStep/2.0) * _tmpBP / 2.0 / _tmpEnkin
                            ) * _NAFCV_DYNVAR_->locNuclearP[nk]
                            - (_tmpTimeStep/2.0) * sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]) * _tmpB * _buffer_eb[nk];
                        }

                    } else {
                        
                        // // * 5a'.3.? B(dt/2)/sqrt(2Ek) > 1.0e-20 (it is always positive)...

                        double _tmpBexp = exp(-_tmpB*(_tmpTimeStep/2.0)/_tmpSqrt2Enkin);
                        double _tmpDenominator = (_tmpSqrt2Enkin - _tmppipar)
                            + (_tmppipar + _tmpSqrt2Enkin) * _tmpBexp * _tmpBexp;
                        double _tmpFactor1 = _tmpSqrt2Enkin * (
                            (_tmppipar - _tmpSqrt2Enkin)
                            + (_tmppipar + _tmpSqrt2Enkin) * _tmpBexp * _tmpBexp
                        );
                        double _tmpFactor2 = 2.0*_tmpSqrt2Enkin* _tmpBexp;

                        if(
                            (_tmpBexp > 100.0)
                            && (fabs(1.0-_tmppipar/_tmpSqrt2Enkin) < 1.0e-20)
                        ) {
                            
                            // // * 5a'.3.b Denominator -> 0. An ATS procedure should be cast.

                            // ! Loop.
                            
                            // ! If it is on, we perform the multiscale procedure.
                            // ! A failed constraint rescaling
                            if(_tmpNSmallStep > _NAFCV_MAX_TRIAL_STEPS_) {

                                // ! Maximum trial steps reached. We do not deprecate steps.
                                _loopFlag = 0;

                            } else {

                                // ! Maximum trial steps not reached. We double the trial steps, restore the dynamical variables and break the for-loop to continue a new loop
                                
                                _loopFlag = 1;
                                _tmpNSmallStep *= 2;
                                device_dynamical_variables_copier(_tmpDynvarStorage,dynamical_variables,setup,system);
                                _flagUteValid = 0;

                                break;

                            }
                        } else {

                            // // * 5a'.3.c No numerical instability is encountered.

                            // ! Normal.
                            for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {

                                _NAFCV_DYNVAR_->locNuclearP[nk] = sqrt(_NAFCV_DYNVAR_->locNuclearMass[nk]) * (
                                    _tmpFactor1 * _buffer_eb[nk]
                                    + _tmpFactor2 * _buffer_respi[nk]
                                ) / _tmpDenominator;

                            }

                        }
                    }

                }
                
                
                // // * 5a. p <- p + Fadia dt/2

                // // * 5a1. Calculate the adiabatic force
                for(int nk = 0; nk < _NAFCV_DYNVAR_->nN; nk++) {
                    _NAFCV_DYNVAR_->locNuclearForce[nk] = -(_NAFCV_DYNVAR_->locadiadV[_NAFCV_DYNVAR_->locActiveState*_NAFCV_DYNVAR_->nN+nk]);
                }
                // // * 5a2. update the act of adiabatic force on momentum.
                device_updateMomentum_kernel_dynamics(dynamical_variables,_tmpTimeStep/2.0);

                
                // // * 6f. FLAG = 0                                               *
                _loopFlag = 0;

            }

        }
    }

    _SAFE_FREE(_buffer_pi)
    _SAFE_FREE(_buffer_eb)
    _SAFE_FREE(_buffer_respi)
    _SAFE_FREE(_buffer_af)
    _SAFE_FREE(_buffer_afq)
    _SAFE_FREE(_buffer_Veff);
    _SAFE_FREE(_buffer_Ute);

    device_dynamical_variables_deallocator(_tmpDynvarStorage);
    free((struct dynamical_variables*)_tmpDynvarStorage); _tmpDynvarStorage = NULL;

    return 0;
}