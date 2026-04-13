/**
 * @file device_mean_field_cv_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the mean field cv dynamics function on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/dynamics/mean_field_cv_dynamics.h"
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

#define _MEAN_FIELD_CV_DYNAMICS_ ((struct mean_field_cv_dynamics*)dynamics)
#define _MEAN_FIELD_CV_DYNAMICS_SRC_ ((struct mean_field_cv_dynamics*)dynamics_src)
#define _MEAN_FIELD_CV_DYNAMICS_DST_ ((struct mean_field_cv_dynamics*)dynamics_dst)
#define _MEAN_FIELD_CV_SETUP_ ((struct setup_definition*)setup)
#define _MEAN_FIELD_CV_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void* device_mean_field_cv_dynamics_allocator() {
    void* dynamics;
    _SAFE_MALLOC_DEVICE_(dynamics,void,1,sizeof(struct mean_field_cv_dynamics));
    return dynamics;
}

void device_mean_field_cv_dynamics_broadcaster(
    void* dynamics_src,
    void* dynamics_dst
) {
    memcpy(dynamics_dst,dynamics_src,sizeof(struct mean_field_cv_dynamics));

    return;
}

void device_mean_field_cv_dynamics_deallocator(
    void* dynamics
) {
    free(_MEAN_FIELD_CV_DYNAMICS_); dynamics = NULL;
    return;
}

int device_mean_field_cv_dynamics_run(
    void* dynamics,
    void* setup,
    void* system,
    void* dynamical_variables,
    long long int nStep
) {
    int errorSignal = 0;
    
    for(long long int step = 0; step < nStep; step++) {
        // sketch of dynamics
        // 1a. p <- p + dp/dt dt/2
        // 2b. q <- q + dq/dt dt
        // 3x. g <- exp(-iHdt) g
        // 4a. p <- p + dp/dt dt/2

        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _MEAN_FIELD_CV_SETUP_->representationDynamics,
            _MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic
        );
        device_AdiaDiabTransformationInner_kernel_dynamics_CV(
            dynamical_variables,
            _MEAN_FIELD_CV_SETUP_->representationDynamics,
            _MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic
        );

        // 1a. p <- p + dp/dt dt/2
        // calculate the mean field force

        // 1a1. calculating the force acting on nuclear DOFs
        if(
            _MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC
        ) {
            dcmplx* _buffer_af;
            _SAFE_MALLOC_DEVICE_(_buffer_af,dcmplx,_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF,sizeof(dcmplx));
            for(int ek = 0; ek < _MEAN_FIELD_CV_DYNVAR_->nF; ek++) {
                for(int el = 0; el < _MEAN_FIELD_CV_DYNVAR_->nF; el++) {
                    _buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+el] = 0.5*_MEAN_FIELD_CV_DYNVAR_->locadiaElectronicg[ek]*conj(_MEAN_FIELD_CV_DYNVAR_->locadiaElectronicg[el]);
                    for(int cvk = 0; cvk < _MEAN_FIELD_CV_DYNVAR_->nF; cvk++) {
                        _buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+el] -= 0.5*_MEAN_FIELD_CV_DYNVAR_->locElectronicCVs[cvk]*(
                            _MEAN_FIELD_CV_DYNVAR_->locadiaElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+el]*conj(_MEAN_FIELD_CV_DYNVAR_->locadiaElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+ek])
                        );
                    }
                }
            }
            for(int nk = 0; nk < _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] = 0.0;
            }
            for(int ek = 0; ek < _MEAN_FIELD_CV_DYNVAR_->nF; ek++) {
                for(int el = 0; el < _MEAN_FIELD_CV_DYNVAR_->nF; el++) {
                    if(ek != el) {
                        for(int nk = 0; nk < _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                            _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] += creal(
                                -(_MEAN_FIELD_CV_DYNVAR_->locadiaPotential[ek]-_MEAN_FIELD_CV_DYNVAR_->locadiaPotential[el])*_MEAN_FIELD_CV_DYNVAR_->locNADC1[el*_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nN+ek*_MEAN_FIELD_CV_DYNVAR_->nN+nk]*_buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+el]
                            );
                        }
                    }
                }
                for(int nk = 0; nk < _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                    _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] += creal(
                        -(_MEAN_FIELD_CV_DYNVAR_->locadiadV[ek*_MEAN_FIELD_CV_DYNVAR_->nN+nk])*_buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+ek]
                    );
                }
            }
            _SAFE_FREE(_buffer_af);
        } else if (
            (_MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC)
            || (_MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_NONADC_DIABATIC)
        ) {
            dcmplx* _buffer_af;
            _SAFE_MALLOC_DEVICE_(_buffer_af,dcmplx,_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF,sizeof(dcmplx));
            for(int em = 0; em < _MEAN_FIELD_CV_DYNVAR_->nF; em++) {
                for(int en = 0; en < _MEAN_FIELD_CV_DYNVAR_->nF; en++) {
                    _buffer_af[em*_MEAN_FIELD_CV_DYNVAR_->nF+en] = 0.5*_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[em]*conj(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[en]);
                    for(int cvk = 0; cvk < _MEAN_FIELD_CV_DYNVAR_->nF; cvk++) {
                        _buffer_af[em*_MEAN_FIELD_CV_DYNVAR_->nF+en] -= 0.5*_MEAN_FIELD_CV_DYNVAR_->locElectronicCVs[cvk]*(
                            _MEAN_FIELD_CV_DYNVAR_->locdiabElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+en]*conj(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+em])
                        );
                    }
                }
            }
            for(int nk = 0; nk <  _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] = 0.0;
                for(int em = 0; em <  _MEAN_FIELD_CV_DYNVAR_->nF; em++) {
                    for(int en = 0; en <  _MEAN_FIELD_CV_DYNVAR_->nF; en++) {
                        _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] += creal(
                            (-_MEAN_FIELD_CV_DYNVAR_->locdiabdV[em* _MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nN+en* _MEAN_FIELD_CV_DYNVAR_->nN+nk])*_buffer_af[em*_MEAN_FIELD_CV_DYNVAR_->nF+en]
                        );
                    }
                }
            }
            _SAFE_FREE(_buffer_af);
        }

        // 1a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MEAN_FIELD_CV_SETUP_->timeStep/2.0);

        // 2b. q <- q + dq/dt dt
        // 2b1. update nuclear position
        device_updateCoordinate_kernel_dynamics(dynamical_variables,_MEAN_FIELD_CV_SETUP_->timeStep);

        // 2b2. generate force field and corresponding adiabatic<->diabatic transformation
        _MEAN_FIELD_CV_SETUP_->device_systemForceField(
            system,
            _MEAN_FIELD_CV_DYNVAR_->locNuclearX,
            _MEAN_FIELD_CV_DYNVAR_->locNuclearP,
            _MEAN_FIELD_CV_DYNVAR_->locdiabPotential,
            _MEAN_FIELD_CV_DYNVAR_->locdiabdV,
            _MEAN_FIELD_CV_DYNVAR_->locadiaPotential,
            _MEAN_FIELD_CV_DYNVAR_->locadiadV,
            _MEAN_FIELD_CV_DYNVAR_->locNADC1
        );

        // /**
        //  * @brief Representation transformation after the force field is generated.
        //  * @note Note that the illegal transformation combinations are checked and precluded in this part.
        //  * 
        //  */

        if (_MEAN_FIELD_CV_SETUP_->representationSystem == _REPRESENTATION_DIABATIC) {

            if(
                _MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_mean_field_cv_dynamics_run(): device_generateTransformation_kernel_dynamics failed with return %d.\n", errorSignal);
                    return -1;
                }
            } else if (
                _MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_NONADC_DIABATIC
            ) {
                errorSignal = device_generateTransformation_kernel_dynamics_nonadc(dynamical_variables);
                if(errorSignal != 0) {
                    printf("[ERROR] device_mean_field_cv_dynamics_run(): device_generateTransformation_kernel_dynamics_nonadc failed with return %d.\n", errorSignal);
                    return -1;
                }
            }

        }

        // 3x. g <- exp(-iHdt) g
        // 3x1. prepare the effective Hamiltonian
        dcmplx* _buffer_Veff;
        dcmplx* _buffer_Ute;
        _SAFE_MALLOC_DEVICE_( _buffer_Veff,dcmplx,_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF,sizeof(dcmplx));
        _SAFE_MALLOC_DEVICE_( _buffer_Ute,dcmplx,_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF,sizeof(dcmplx));
        if(_MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic == _REPRESENTATION_DIABATIC) {
            
            // The following code is equivalent to the following line,
            // for(int emn = 0; emn < _MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF; emn++) {
            //     _buffer_Veff[emn] = _MEAN_FIELD_CV_DYNVAR_->locdiabPotential[emn];
            // }
            memcpy(_buffer_Veff,_MEAN_FIELD_CV_DYNVAR_->locdiabPotential,_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF*sizeof(dcmplx));

        } else if (_MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic == _REPRESENTATION_ADIABATIC) {

            for(int en = 0; en < _MEAN_FIELD_CV_DYNVAR_->nF; en++) {
                for(int ek = 0; ek < _MEAN_FIELD_CV_DYNVAR_->nF; ek++) {
                    _buffer_Veff[en*_MEAN_FIELD_CV_DYNVAR_->nF+ek] = (en==ek)?_MEAN_FIELD_CV_DYNVAR_->locadiaPotential[en]:0.0;
                    for(int nk = 0; nk < _MEAN_FIELD_CV_DYNVAR_->nN; nk++)
                        _buffer_Veff[en*_MEAN_FIELD_CV_DYNVAR_->nF+ek] += -I*_MEAN_FIELD_CV_DYNVAR_->locNuclearP[nk]/_MEAN_FIELD_CV_DYNVAR_->locNuclearMass[nk]*_MEAN_FIELD_CV_DYNVAR_->locNADC1[en*_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nN+ek*_MEAN_FIELD_CV_DYNVAR_->nN+nk];
                }
            }
            
        }
        
        // 3x2. cast the evolution of electronic coefficients
        errorSignal = device_calculateunitary_evolution_matrix_kernel_dynamics(
            dynamical_variables,
            _buffer_Veff,
            _MEAN_FIELD_CV_SETUP_->timeStep,
            _buffer_Ute
        );
        if(errorSignal != 0) {
            printf("[ERROR] device_mean_field_cv_dynamics_run(): device_calculateunitary_evolution_matrix_kernel_dynamics failed with return %d.\n", errorSignal);
            return -1;
        }

        // for(int emn = 0; emn < _MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Veff[emn]),cimag(_buffer_Veff[emn]));
        // } printf("\n");
        // for(int emn = 0; emn < _MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF; emn++) {
        //     printf("%f %f\t",creal(_buffer_Ute[emn]),cimag(_buffer_Ute[emn]));
        // } printf("\n");
        // for(int em = 0; em < _MEAN_FIELD_CV_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[em]),cimag(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");

        device_updateElectronicg_kernel_dynamics(
            dynamical_variables,
            _buffer_Ute,
            _MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic
        );
        device_updateElectronicg_kernel_dynamics_CV(
            dynamical_variables,
            _buffer_Ute,
            _MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic
        );
        
        device_AdiaDiabTransformationInner_kernel_dynamics(
            dynamical_variables,
            _MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic,
            _MEAN_FIELD_CV_SETUP_->representationDynamics
        );
        device_AdiaDiabTransformationInner_kernel_dynamics_CV(
            dynamical_variables,
            _MEAN_FIELD_CV_SETUP_->representationDynamicsElectronic,
            _MEAN_FIELD_CV_SETUP_->representationDynamics
        );

        // for(int em = 0; em < _MEAN_FIELD_CV_DYNVAR_->nF; em++) {
        //     printf("%f %f\t",creal(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[em]),cimag(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[em]));
        // } printf("\n");
        
        _SAFE_FREE(_buffer_Veff);
        _SAFE_FREE(_buffer_Ute);

        // 4a. p <- p + dp/dt dt/2
        // 4a1. calculating the force acting on nuclear DOFs
        if(_MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC) {
            dcmplx* _buffer_af;
            _SAFE_MALLOC_DEVICE_(_buffer_af,dcmplx,_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF,sizeof(dcmplx));
            for(int ek = 0; ek < _MEAN_FIELD_CV_DYNVAR_->nF; ek++) {
                for(int el = 0; el < _MEAN_FIELD_CV_DYNVAR_->nF; el++) {
                    _buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+el] = 0.5*_MEAN_FIELD_CV_DYNVAR_->locadiaElectronicg[ek]*conj(_MEAN_FIELD_CV_DYNVAR_->locadiaElectronicg[el]);
                    for(int cvk = 0; cvk < _MEAN_FIELD_CV_DYNVAR_->nF; cvk++) {
                        _buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+el] -= 0.5*_MEAN_FIELD_CV_DYNVAR_->locElectronicCVs[cvk]*(
                            _MEAN_FIELD_CV_DYNVAR_->locadiaElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+el]*conj(_MEAN_FIELD_CV_DYNVAR_->locadiaElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+ek])
                        );
                    }
                }
            }
            for(int nk = 0; nk < _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] = 0.0;
            }
            for(int ek = 0; ek < _MEAN_FIELD_CV_DYNVAR_->nF; ek++) {
                for(int el = 0; el < _MEAN_FIELD_CV_DYNVAR_->nF; el++) {
                    if(ek != el) {
                        for(int nk = 0; nk < _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                            _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] += creal(
                                -(_MEAN_FIELD_CV_DYNVAR_->locadiaPotential[ek]-_MEAN_FIELD_CV_DYNVAR_->locadiaPotential[el])*_MEAN_FIELD_CV_DYNVAR_->locNADC1[el*_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nN+ek*_MEAN_FIELD_CV_DYNVAR_->nN+nk]*_buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+el]
                            );
                        }
                    }
                }
                for(int nk = 0; nk < _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                    _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] += creal(
                        -(_MEAN_FIELD_CV_DYNVAR_->locadiadV[ek*_MEAN_FIELD_CV_DYNVAR_->nN+nk])*_buffer_af[ek*_MEAN_FIELD_CV_DYNVAR_->nF+ek]
                    );
                }
            }
            _SAFE_FREE(_buffer_af);
        } else if (
            (_MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_DIABATIC)
            || (_MEAN_FIELD_CV_SETUP_->representationDynamics == _REPRESENTATION_NONADC_DIABATIC)
        ) {
            dcmplx* _buffer_af;
            _SAFE_MALLOC_DEVICE_(_buffer_af,dcmplx,_MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nF,sizeof(dcmplx));
            for(int em = 0; em < _MEAN_FIELD_CV_DYNVAR_->nF; em++) {
                for(int en = 0; en < _MEAN_FIELD_CV_DYNVAR_->nF; en++) {
                    _buffer_af[em*_MEAN_FIELD_CV_DYNVAR_->nF+en] = 0.5*_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[em]*conj(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicg[en]);
                    for(int cvk = 0; cvk < _MEAN_FIELD_CV_DYNVAR_->nF; cvk++) {
                        _buffer_af[em*_MEAN_FIELD_CV_DYNVAR_->nF+en] -= 0.5*_MEAN_FIELD_CV_DYNVAR_->locElectronicCVs[cvk]*(
                            _MEAN_FIELD_CV_DYNVAR_->locdiabElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+en]*conj(_MEAN_FIELD_CV_DYNVAR_->locdiabElectronicCVg[cvk*_MEAN_FIELD_CV_DYNVAR_->nF+em])
                        );
                    }
                }
            }
            for(int nk = 0; nk <  _MEAN_FIELD_CV_DYNVAR_->nN; nk++) {
                _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] = 0.0;
                for(int em = 0; em <  _MEAN_FIELD_CV_DYNVAR_->nF; em++) {
                    for(int en = 0; en <  _MEAN_FIELD_CV_DYNVAR_->nF; en++) {
                        _MEAN_FIELD_CV_DYNVAR_->locNuclearForce[nk] += creal(
                            (-_MEAN_FIELD_CV_DYNVAR_->locdiabdV[em* _MEAN_FIELD_CV_DYNVAR_->nF*_MEAN_FIELD_CV_DYNVAR_->nN+en* _MEAN_FIELD_CV_DYNVAR_->nN+nk])*_buffer_af[em*_MEAN_FIELD_CV_DYNVAR_->nF+en]
                        );
                    }
                }
            }
            _SAFE_FREE(_buffer_af);
        }

        // 4a2. update momentum within dt/2
        device_updateMomentum_kernel_dynamics(dynamical_variables,_MEAN_FIELD_CV_SETUP_->timeStep/2.0);
    }
    
    return 0;
}