/**
 * @file device_spin_boson_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines spin boson system-related functions on device
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 */

#ifdef __CC_HETERO__
#include <athread.h>
#include <slave.h>
#endif // __CC_HETERO__

#include "../../../../include/system/spin_boson_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _SPIN_BOSON_SYSTEM_ ((struct spin_boson_system*)system)
#define _SPIN_BOSON_SYSTEM_SRC_ ((struct spin_boson_system*)system_src)
#define _SPIN_BOSON_SYSTEM_DST_ ((struct spin_boson_system*)system_dst)

void* device_spin_boson_system_allocator() {
    void* system;
    _SAFE_MALLOC_DEVICE_(system,void,1,sizeof(struct spin_boson_system));
    return system;
}

void device_spin_boson_system_broadcaster(
    void* system_src,
    void* system_dst
) {

    memcpy(system_dst,system_src,sizeof(struct spin_boson_system));

    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->systemHamiltonian,dcmplx,_SPIN_BOSON_SYSTEM_DST_->nF*_SPIN_BOSON_SYSTEM_DST_->nF,sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->nNnB,int,_SPIN_BOSON_SYSTEM_DST_->nB,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->frequencyList,double,_SPIN_BOSON_SYSTEM_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->couplingList,double,_SPIN_BOSON_SYSTEM_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->betaList,double,_SPIN_BOSON_SYSTEM_DST_->nN,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->nCnB,int,_SPIN_BOSON_SYSTEM_DST_->nB,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->couplingIndexList,int,2*_SPIN_BOSON_SYSTEM_DST_->nC,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->couplingCoefList,dcmplx,_SPIN_BOSON_SYSTEM_DST_->nC,sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->nSnB,int,_SPIN_BOSON_SYSTEM_DST_->nB,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->siteIndexList,int,_SPIN_BOSON_SYSTEM_DST_->nS,sizeof(int));
    _SAFE_MALLOC_DEVICE_(_SPIN_BOSON_SYSTEM_DST_->nuclearMass,double,_SPIN_BOSON_SYSTEM_DST_->nN,sizeof(double));

    memcpy(_SPIN_BOSON_SYSTEM_DST_->systemHamiltonian,_SPIN_BOSON_SYSTEM_SRC_->systemHamiltonian,_SPIN_BOSON_SYSTEM_DST_->nF*_SPIN_BOSON_SYSTEM_DST_->nF*sizeof(dcmplx));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->nNnB,_SPIN_BOSON_SYSTEM_SRC_->nNnB,_SPIN_BOSON_SYSTEM_DST_->nB*sizeof(int));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->frequencyList,_SPIN_BOSON_SYSTEM_SRC_->frequencyList,_SPIN_BOSON_SYSTEM_DST_->nN*sizeof(double));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->couplingList,_SPIN_BOSON_SYSTEM_SRC_->couplingList,_SPIN_BOSON_SYSTEM_DST_->nN*sizeof(double));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->betaList,_SPIN_BOSON_SYSTEM_SRC_->betaList,_SPIN_BOSON_SYSTEM_DST_->nN*sizeof(double));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->nCnB,_SPIN_BOSON_SYSTEM_SRC_->nCnB,_SPIN_BOSON_SYSTEM_DST_->nB*sizeof(int));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->couplingIndexList,_SPIN_BOSON_SYSTEM_SRC_->couplingIndexList,2*_SPIN_BOSON_SYSTEM_DST_->nC*sizeof(int));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->couplingCoefList,_SPIN_BOSON_SYSTEM_SRC_->couplingCoefList,_SPIN_BOSON_SYSTEM_DST_->nC*sizeof(dcmplx));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->nSnB,_SPIN_BOSON_SYSTEM_SRC_->nSnB,_SPIN_BOSON_SYSTEM_DST_->nB*sizeof(int));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->siteIndexList,_SPIN_BOSON_SYSTEM_SRC_->siteIndexList,_SPIN_BOSON_SYSTEM_DST_->nS*sizeof(int));
    memcpy(_SPIN_BOSON_SYSTEM_DST_->nuclearMass,_SPIN_BOSON_SYSTEM_SRC_->nuclearMass,_SPIN_BOSON_SYSTEM_DST_->nN*sizeof(double));

    return;
}

void device_spin_boson_system_deallocator(
    void* system
) {

    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->systemHamiltonian);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->nNnB);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->frequencyList);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->couplingList);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->betaList);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->nCnB);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->couplingIndexList);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->couplingCoefList);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->nSnB);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->siteIndexList);
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->nuclearMass);
    free(_SPIN_BOSON_SYSTEM_); system = NULL;

    return;
}

void device_spin_boson_system_force_field(
    void* system,
    double* locNuclearX,
    double* locNuclearP,
    dcmplx* locdiabPotential,
    dcmplx* locdiabdV,
    double* locadiaPotential,
    double* locadiadV,
    dcmplx* locNADC1
) {
    // Nothing is done to the adiabatic utilitiies, as the force field is defined in the diabatic representation.

    // Initialize with default Hamiltonian
    // The following code is equivalent to the following:
    // for(int i = 0; i < _SPIN_BOSON_SYSTEM_->nF*_SPIN_BOSON_SYSTEM_->nF; i++) {
    //     locdiabPotential[i] = _SPIN_BOSON_SYSTEM_->systemHamiltonian[i];
    // }
    memcpy(locdiabPotential,_SPIN_BOSON_SYSTEM_->systemHamiltonian,_SPIN_BOSON_SYSTEM_->nF*_SPIN_BOSON_SYSTEM_->nF*sizeof(dcmplx));

    for(int i = 0; i < _SPIN_BOSON_SYSTEM_->nF*_SPIN_BOSON_SYSTEM_->nF*_SPIN_BOSON_SYSTEM_->nN; i++) {
        locdiabdV[i] = 0.0;
    }

    // Add baths
    double _tmpBuffer;
    for(int ibath = 0; ibath < _SPIN_BOSON_SYSTEM_->nB; ibath++) {

        // for each bath there are two parts: the diagonal part and the off-diagonal part.

        // for the diagonal part of potential, the potential is added by
        // Sum_(all modes in this bath) (1/2 M w^2 x^2) \otimes Sum_(all diagonal sites coupled to this bath) (|s><s|)
        _tmpBuffer = 0.0;
        for(int nk = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
            // 1/2 M w^2 x^2
            _tmpBuffer += 0.5*_SPIN_BOSON_SYSTEM_->nuclearMass[nk]*_SPIN_BOSON_SYSTEM_->frequencyList[nk]*_SPIN_BOSON_SYSTEM_->frequencyList[nk]*locNuclearX[nk]*locNuclearX[nk];
        }
        for(int sS = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nSnB[ibath-1]); sS < _SPIN_BOSON_SYSTEM_->nSnB[ibath]; sS++) {
            locdiabPotential[_SPIN_BOSON_SYSTEM_->siteIndexList[sS]*_SPIN_BOSON_SYSTEM_->nF+_SPIN_BOSON_SYSTEM_->siteIndexList[sS]] += _tmpBuffer;
        }

        // for the off-diagonal part of potential, the potential is added by
        // Sum_(all modes in this bath) (-c X) \otimes Sum_(all off-diagonal couplings on this bath) (|cp1><cp2|) cpcoeff_{cp1,cp2}
        _tmpBuffer = 0.0;
        for(int nk = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
            // -c X
            _tmpBuffer -= _SPIN_BOSON_SYSTEM_->couplingList[nk]*locNuclearX[nk];
        }
        for(int cC = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nCnB[ibath-1]); cC < _SPIN_BOSON_SYSTEM_->nCnB[ibath]; cC++) {
            locdiabPotential[_SPIN_BOSON_SYSTEM_->couplingIndexList[2*cC]*_SPIN_BOSON_SYSTEM_->nF+_SPIN_BOSON_SYSTEM_->couplingIndexList[2*cC+1]] += _tmpBuffer*_SPIN_BOSON_SYSTEM_->couplingCoefList[cC];
        }

        // then let us calculate dV.
        // for the diagonal part of dV, the dV is added by
        // Sum_(all modes in this bath) (M w^2 x_mode e_mode) \otimes Sum_(all diagonal sites coupled to this bath) (|s><s|)
        for(int nk = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
            // M w^2 x_mode
            _tmpBuffer = _SPIN_BOSON_SYSTEM_->nuclearMass[nk]*_SPIN_BOSON_SYSTEM_->frequencyList[nk]*_SPIN_BOSON_SYSTEM_->frequencyList[nk]*locNuclearX[nk];
            for(int sS = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nSnB[ibath-1]); sS < _SPIN_BOSON_SYSTEM_->nSnB[ibath]; sS++) {
                locdiabdV[_SPIN_BOSON_SYSTEM_->siteIndexList[sS]*_SPIN_BOSON_SYSTEM_->nF*_SPIN_BOSON_SYSTEM_->nN+_SPIN_BOSON_SYSTEM_->siteIndexList[sS]*_SPIN_BOSON_SYSTEM_->nN+nk] += _tmpBuffer;
            }
        }

        // for the off-diagonal part of dV, the dV is added by
        // Sum_(all modes in this bath) (-c e_mode) \otimes Sum_(all off-diagonal couplings on this bath) (|cp1><cp2|) cpcoeff_{cp1,cp2}
        for(int nk = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
            // -c e_mode
            _tmpBuffer = -_SPIN_BOSON_SYSTEM_->couplingList[nk];
            for(int cC = ((ibath==0)?0:_SPIN_BOSON_SYSTEM_->nCnB[ibath-1]); cC < _SPIN_BOSON_SYSTEM_->nCnB[ibath]; cC++) {
                locdiabdV[_SPIN_BOSON_SYSTEM_->couplingIndexList[2*cC]*_SPIN_BOSON_SYSTEM_->nF*_SPIN_BOSON_SYSTEM_->nN+_SPIN_BOSON_SYSTEM_->couplingIndexList[2*cC+1]*_SPIN_BOSON_SYSTEM_->nN+nk] += _tmpBuffer*_SPIN_BOSON_SYSTEM_->couplingCoefList[cC];
            }
        }
    }

    return;
    
}

// void device_spin_boson_system_force_field_priv(
//     void* system,
//     double* locNuclearX,
//     double* locNuclearP,
//     dcmplx* locdiabPotential,
//     dcmplx* locdiabdV,
//     double* locadiaPotential,
//     double* locadiadV,
//     dcmplx* locNADC1
// ) {
//     // Nothing is done to the adiabatic utilitiies, as the force field is defined in the diabatic representation.

//     int nF = _SPIN_BOSON_SYSTEM_->nF;
//     int nN = _SPIN_BOSON_SYSTEM_->nN;
//     int nB = _SPIN_BOSON_SYSTEM_->nB;
//     int nC = _SPIN_BOSON_SYSTEM_->nC;
//     int nS = _SPIN_BOSON_SYSTEM_->nS;

//     int* tmp_nNnB;
//     _SAFE_MALLOC_DEVICE_(tmp_nNnB,int,nB,sizeof(int));
//     memcpy(tmp_nNnB,_SPIN_BOSON_SYSTEM_->nNnB,nB*sizeof(int));

//     int* tmp_nCnB;
//     _SAFE_MALLOC_DEVICE_(tmp_nCnB,int,nB,sizeof(int));
//     memcpy(tmp_nCnB,_SPIN_BOSON_SYSTEM_->nCnB,nB*sizeof(int));

//     int* tmp_nSnB;
//     _SAFE_MALLOC_DEVICE_(tmp_nSnB,int,nB,sizeof(int));
//     memcpy(tmp_nSnB,_SPIN_BOSON_SYSTEM_->nSnB,nB*sizeof(int));

//     double* tmp_nuclearMass;
//     _SAFE_MALLOC_DEVICE_(tmp_nuclearMass,double,nN,sizeof(double));
//     memcpy(tmp_nuclearMass,_SPIN_BOSON_SYSTEM_->nuclearMass,nN*sizeof(double));

//     double* tmp_frequencyList;
//     _SAFE_MALLOC_DEVICE_(tmp_frequencyList,double,nN,sizeof(double));
//     memcpy(tmp_frequencyList,_SPIN_BOSON_SYSTEM_->frequencyList,nN*sizeof(double));
    
//     double* tmp_couplingList;
//     _SAFE_MALLOC_DEVICE_(tmp_couplingList,double,nN,sizeof(double));
//     memcpy(tmp_couplingList,_SPIN_BOSON_SYSTEM_->couplingList,nN*sizeof(double));

//     int* tmp_couplingIndexList;
//     _SAFE_MALLOC_DEVICE_(tmp_couplingIndexList,int,2*nC,sizeof(int));
//     memcpy(tmp_couplingIndexList,_SPIN_BOSON_SYSTEM_->couplingIndexList,2*nC*sizeof(int));

//     dcmplx* tmp_couplingCoefList;
//     _SAFE_MALLOC_DEVICE_(tmp_couplingCoefList,dcmplx,nC,sizeof(dcmplx));
//     memcpy(tmp_couplingCoefList,_SPIN_BOSON_SYSTEM_->couplingCoefList,nC*sizeof(dcmplx));

//     int* tmp_siteIndexList;
//     _SAFE_MALLOC_DEVICE_(tmp_siteIndexList,int,nS,sizeof(int));
//     memcpy(tmp_siteIndexList,_SPIN_BOSON_SYSTEM_->siteIndexList,nS*sizeof(int));
    
//     // Initialize with default Hamiltonian
//     // The following code is equivalent to the following:
//     // for(int i = 0; i < nF*nF; i++) {
//     //     locdiabPotential[i] = _SPIN_BOSON_SYSTEM_->systemHamiltonian[i];
//     // }
//     memcpy(locdiabPotential,_SPIN_BOSON_SYSTEM_->systemHamiltonian,nF*nF*sizeof(dcmplx));

//     for(int i = 0; i < nF*nF*nN; i++) {
//         locdiabdV[i] = 0.0;
//     }

//     // Add baths
//     double _tmpBuffer;
//     for(int ibath = 0; ibath < nB; ibath++) {

//         // for each bath there are two parts: the diagonal part and the off-diagonal part.

//         // for the diagonal part of potential, the potential is added by
//         // Sum_(all modes in this bath) (1/2 M w^2 x^2) \otimes Sum_(all diagonal sites coupled to this bath) (|s><s|)
//         _tmpBuffer = 0.0;
//         for(int nk = ((ibath==0)?0:tmp_nNnB[ibath-1]); nk < tmp_nNnB[ibath]; nk++) {
//             // 1/2 M w^2 x^2
//             _tmpBuffer += 0.5*tmp_nuclearMass[nk]*tmp_frequencyList[nk]*tmp_frequencyList[nk]*locNuclearX[nk]*locNuclearX[nk];
//         }
//         for(int sS = ((ibath==0)?0:tmp_nSnB[ibath-1]); sS < tmp_nSnB[ibath]; sS++) {
//             locdiabPotential[tmp_siteIndexList[sS]*nF+tmp_siteIndexList[sS]] += _tmpBuffer;
//         }

//         // for the off-diagonal part of potential, the potential is added by
//         // Sum_(all modes in this bath) (-c X) \otimes Sum_(all off-diagonal couplings on this bath) (|cp1><cp2|) cpcoeff_{cp1,cp2}
//         _tmpBuffer = 0.0;
//         for(int nk = ((ibath==0)?0:tmp_nNnB[ibath-1]); nk < tmp_nNnB[ibath]; nk++) {
//             // -c X
//             _tmpBuffer -= tmp_couplingList[nk]*locNuclearX[nk];
//         }
//         for(int cC = ((ibath==0)?0:tmp_nCnB[ibath-1]); cC < tmp_nCnB[ibath]; cC++) {
//             locdiabPotential[tmp_couplingIndexList[2*cC]*nF+tmp_couplingIndexList[2*cC+1]] += _tmpBuffer*tmp_couplingCoefList[cC];
//         }

//         // then let us calculate dV.
//         // for the diagonal part of dV, the dV is added by
//         // Sum_(all modes in this bath) (M w^2 x_mode e_mode) \otimes Sum_(all diagonal sites coupled to this bath) (|s><s|)
//         for(int nk = ((ibath==0)?0:tmp_nNnB[ibath-1]); nk < tmp_nNnB[ibath]; nk++) {
//             // M w^2 x_mode
//             _tmpBuffer = tmp_nuclearMass[nk]*tmp_frequencyList[nk]*tmp_frequencyList[nk]*locNuclearX[nk];
//             for(int sS = ((ibath==0)?0:tmp_nSnB[ibath-1]); sS < tmp_nSnB[ibath]; sS++) {
//                 locdiabdV[tmp_siteIndexList[sS]*nF*nN+tmp_siteIndexList[sS]*nN+nk] += _tmpBuffer;
//             }
//         }

//         // for the off-diagonal part of dV, the dV is added by
//         // Sum_(all modes in this bath) (-c e_mode) \otimes Sum_(all off-diagonal couplings on this bath) (|cp1><cp2|) cpcoeff_{cp1,cp2}
//         for(int nk = ((ibath==0)?0:tmp_nNnB[ibath-1]); nk < tmp_nNnB[ibath]; nk++) {
//             // -c e_mode
//             _tmpBuffer = -tmp_couplingList[nk];
//             for(int cC = ((ibath==0)?0:tmp_nCnB[ibath-1]); cC < tmp_nCnB[ibath]; cC++) {
//                 locdiabdV[tmp_couplingIndexList[2*cC]*nF*nN+tmp_couplingIndexList[2*cC+1]*nN+nk] += _tmpBuffer*tmp_couplingCoefList[cC];
//             }
//         }
//     }

//     _SAFE_FREE(tmp_nNnB);
//     _SAFE_FREE(tmp_nCnB);
//     _SAFE_FREE(tmp_nSnB);
//     _SAFE_FREE(tmp_nuclearMass);
//     _SAFE_FREE(tmp_frequencyList);
//     _SAFE_FREE(tmp_couplingList);
//     _SAFE_FREE(tmp_couplingIndexList);
//     _SAFE_FREE(tmp_couplingCoefList);
//     _SAFE_FREE(tmp_siteIndexList);

//     return;
    
// }

double* device_spin_boson_system_frequency(void* system) {
    return _SPIN_BOSON_SYSTEM_->frequencyList;
}

double* device_spin_boson_system_beta(void* system) {
    return _SPIN_BOSON_SYSTEM_->betaList;
}

double* device_spin_boson_system_mass(void* system) {
    return _SPIN_BOSON_SYSTEM_->nuclearMass;
}
