/**
 * @file device_dynamical_variables_util.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Manages the initialization, allocation and deallocation of dynamical variables
 * @version 0.1
 * 
 * @copyright Copyright (c) 2024
 * 
 */

#include <stdlib.h>
#include <memory.h>
#include <stdio.h>
#include <string.h>

#include "../../../include/util/util_dynamical_variables.h"
#include "../../../include/util/util_setup.h"
#include "../../../include/util/util_simple.h"

#define _DYNVAR_DYNVAR_ ((struct dynamical_variables*)dynvar)
#define _DYNVAR_DYNVAR_SRC_ ((struct dynamical_variables*)dynvar_src)
#define _DYNVAR_DYNVAR_DST_ ((struct dynamical_variables*)dynvar_dst)
#define _DYNVAR_SETUP_ ((struct setup_definition*)setup)

void device_dynamical_variables_allocator(
    void* dynvar,
    void* setup,
    void* system
) {
    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locNuclearMass,double,_DYNVAR_SETUP_->nN,sizeof(double));
    memcpy(_DYNVAR_DYNVAR_->locNuclearMass,_DYNVAR_SETUP_->device_systemMass(system),_DYNVAR_SETUP_->nN*sizeof(double));
    
    _DYNVAR_DYNVAR_->nN = _DYNVAR_SETUP_->nN;
    _DYNVAR_DYNVAR_->nF = _DYNVAR_SETUP_->nF;
    
    _DYNVAR_DYNVAR_->MPI_rank = _DYNVAR_SETUP_->MPI_rank;
    _DYNVAR_DYNVAR_->deviceIndex = _DYNVAR_SETUP_->deviceIndex;
    _DYNVAR_DYNVAR_->ndph = _DYNVAR_SETUP_->ndph;
    _DYNVAR_DYNVAR_->icIndex = _DYNVAR_SETUP_->icIndex;

    _DYNVAR_DYNVAR_->locNuclearX = NULL;             // NIC NIC<-REPOINTED
    _DYNVAR_DYNVAR_->locNuclearP = NULL;             // NIC NIC<-REPOINTED
    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locNuclearForce,double,_DYNVAR_SETUP_->nN,sizeof(double));

    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locdiabPotential,dcmplx,_DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nF,sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locdiabdV,dcmplx,_DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nN,sizeof(dcmplx));
    _DYNVAR_DYNVAR_->locdiabElectronicg = NULL;      // EIC EIC<-REPOINTED
    _DYNVAR_DYNVAR_->locadiaElectronicg = NULL;      // EIC EIC<-REPOINTED
    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locadiaPotential,double,_DYNVAR_SETUP_->nF,sizeof(double));
    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locadiadV,double,_DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nN,sizeof(double));
    
    if(_DYNVAR_SETUP_->representationDynamics == _REPRESENTATION_ADIABATIC){
        // ! NADC1 is only supported in adiabatic dynamics.
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locNADC1,dcmplx,_DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nN,sizeof(dcmplx));
    } else {
        // ! while NADC1 is not used in diabatic / nonadc-diabatic dynamics.
        _DYNVAR_DYNVAR_->locNADC1 = NULL;
    }

    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locAdiaTransformMemory,dcmplx,_DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nF,sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->loc_initial_condition_weight,dcmplx,1,sizeof(dcmplx));
    _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_->locAdiaTransform, dcmplx, _DYNVAR_SETUP_->nF*_DYNVAR_SETUP_->nF, sizeof(dcmplx));

    // ! The auxiliary weights defined by TCFs are set to be zero.
    _DYNVAR_DYNVAR_->loc_auxiliary_initial_condition_weight = NULL;
    _DYNVAR_DYNVAR_->loc_auxiliary_initial_condition_weight_size = 0;

    _DYNVAR_DYNVAR_->locdiabElectronicCVg = NULL;    // EIC EIC<-REPOINTED
    _DYNVAR_DYNVAR_->locadiaElectronicCVg = NULL;    // EIC EIC<-REPOINTED
    _DYNVAR_DYNVAR_->locElectronicCVs = NULL;        // EIC EIC<-REPOINTED

    // _DYNVAR_DYNVAR_->locTempElectronicEstimatorBuffer = NULL; // SELF
    // _DYNVAR_DYNVAR_->loc_ElectronicEstimatorMemory = NULL;    // SELF

    return;

}

void* device_dynamical_variables_copyallocator(
    void* dynvar_src,
    void* setup,
    void* system
) {

    void* dynvar_dst;
    _SAFE_MALLOC_DEVICE_(dynvar_dst,struct dynamical_variables,1,sizeof(struct dynamical_variables));

    _DYNVAR_DYNVAR_DST_->nF = _DYNVAR_DYNVAR_SRC_->nF;
    _DYNVAR_DYNVAR_DST_->nN = _DYNVAR_DYNVAR_SRC_->nN;

    _DYNVAR_DYNVAR_DST_->MPI_rank = _DYNVAR_DYNVAR_SRC_->MPI_rank;
    _DYNVAR_DYNVAR_DST_->deviceIndex = _DYNVAR_DYNVAR_SRC_->deviceIndex;
    _DYNVAR_DYNVAR_DST_->ndph = _DYNVAR_DYNVAR_SRC_->ndph;
    _DYNVAR_DYNVAR_DST_->icIndex = _DYNVAR_DYNVAR_SRC_->icIndex;

    if(_DYNVAR_DYNVAR_SRC_->locNuclearMass != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locNuclearMass,double,_DYNVAR_DYNVAR_SRC_->nN,sizeof(double));
    } else {
        _DYNVAR_DYNVAR_DST_->locNuclearMass = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locNuclearX != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locNuclearX,double,_DYNVAR_DYNVAR_SRC_->nN,sizeof(double));
    } else {
        _DYNVAR_DYNVAR_DST_->locNuclearX = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locNuclearP != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locNuclearP,double,_DYNVAR_DYNVAR_SRC_->nN,sizeof(double));
    } else {
        _DYNVAR_DYNVAR_DST_->locNuclearP = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locNuclearForce != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locNuclearForce,double,_DYNVAR_DYNVAR_SRC_->nN,sizeof(double));
    } else {
        _DYNVAR_DYNVAR_DST_->locNuclearForce = NULL;
    }

    if(_DYNVAR_DYNVAR_SRC_->locdiabPotential != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locdiabPotential,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locdiabPotential = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locdiabdV != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locdiabdV,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nN,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locdiabdV = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locdiabElectronicg != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locdiabElectronicg,dcmplx,_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locdiabElectronicg = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiaElectronicg != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locadiaElectronicg,dcmplx,_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locadiaElectronicg = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiaPotential != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locadiaPotential,double,_DYNVAR_DYNVAR_SRC_->nF,sizeof(double));
    } else {
        _DYNVAR_DYNVAR_DST_->locadiaPotential = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiadV != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locadiadV,double,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nN,sizeof(double));
    } else {
        _DYNVAR_DYNVAR_DST_->locadiadV = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locNADC1 != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locNADC1,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nN,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locNADC1 = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locAdiaTransformMemory != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locAdiaTransformMemory,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locAdiaTransformMemory = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->loc_initial_condition_weight != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->loc_initial_condition_weight,dcmplx,1,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->loc_initial_condition_weight = NULL;
    }

    _DYNVAR_DYNVAR_DST_->loc_auxiliary_initial_condition_weight_size = _DYNVAR_DYNVAR_SRC_->loc_auxiliary_initial_condition_weight_size;
    if(
        (_DYNVAR_DYNVAR_SRC_->loc_auxiliary_initial_condition_weight != NULL)
        && ( _DYNVAR_DYNVAR_DST_->loc_auxiliary_initial_condition_weight_size > 0)
    ) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->loc_auxiliary_initial_condition_weight,dcmplx,1,_DYNVAR_DYNVAR_SRC_->loc_auxiliary_initial_condition_weight_size*sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->loc_auxiliary_initial_condition_weight = NULL;
    }

    if(_DYNVAR_DYNVAR_SRC_->locAdiaTransform != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locAdiaTransform,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locAdiaTransform = NULL;
    }

    if(_DYNVAR_DYNVAR_SRC_->locdiabElectronicCVg != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locdiabElectronicCVg,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locdiabElectronicCVg = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiaElectronicCVg != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locadiaElectronicCVg,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    } else {
        _DYNVAR_DYNVAR_DST_->locadiaElectronicCVg = NULL;
    }
    if(_DYNVAR_DYNVAR_SRC_->locElectronicCVs != NULL) {
        _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locElectronicCVs,double,_DYNVAR_DYNVAR_SRC_->nF,sizeof(double));
    } else {
        _DYNVAR_DYNVAR_DST_->locElectronicCVs = NULL;
    }

    // if(_DYNVAR_DYNVAR_SRC_->locTempElectronicEstimatorBuffer != NULL) {
    //     _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->locTempElectronicEstimatorBuffer,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    // } else {
    //     _DYNVAR_DYNVAR_DST_->locTempElectronicEstimatorBuffer = NULL;
    // }
    // if(_DYNVAR_DYNVAR_SRC_->loc_ElectronicEstimatorMemory != NULL) {
    //     _SAFE_MALLOC_DEVICE_(_DYNVAR_DYNVAR_DST_->loc_ElectronicEstimatorMemory,dcmplx,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF,sizeof(dcmplx));
    // } else {
    //     _DYNVAR_DYNVAR_DST_->loc_ElectronicEstimatorMemory = NULL;
    // }

    _DYNVAR_DYNVAR_DST_->locConservation = _DYNVAR_DYNVAR_SRC_->locConservation;
    _DYNVAR_DYNVAR_DST_->locActiveState = _DYNVAR_DYNVAR_SRC_->locActiveState;

    return dynvar_dst;

}

void device_dynamical_variables_copier(
    void* dynvar_src,
    void* dynvar_dst,
    void* setup,
    void* system
) {

    _DYNVAR_DYNVAR_DST_->nF = _DYNVAR_DYNVAR_SRC_->nF;
    _DYNVAR_DYNVAR_DST_->nN = _DYNVAR_DYNVAR_SRC_->nN;
    _DYNVAR_DYNVAR_DST_->loc_auxiliary_initial_condition_weight_size = _DYNVAR_DYNVAR_SRC_->loc_auxiliary_initial_condition_weight_size;

    _DYNVAR_DYNVAR_DST_->MPI_rank = _DYNVAR_DYNVAR_SRC_->MPI_rank;
    _DYNVAR_DYNVAR_DST_->deviceIndex = _DYNVAR_DYNVAR_SRC_->deviceIndex;
    _DYNVAR_DYNVAR_DST_->ndph = _DYNVAR_DYNVAR_SRC_->ndph;
    _DYNVAR_DYNVAR_DST_->icIndex = _DYNVAR_DYNVAR_SRC_->icIndex;

    if(_DYNVAR_DYNVAR_SRC_->locNuclearMass != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locNuclearMass,_DYNVAR_DYNVAR_SRC_->locNuclearMass,_DYNVAR_DYNVAR_SRC_->nN*sizeof(double));
    }
    if(_DYNVAR_DYNVAR_SRC_->locNuclearX != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locNuclearX, _DYNVAR_DYNVAR_SRC_->locNuclearX, _DYNVAR_DYNVAR_SRC_->nN*sizeof(double));
    }
    if(_DYNVAR_DYNVAR_SRC_->locNuclearP != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locNuclearP, _DYNVAR_DYNVAR_SRC_->locNuclearP, _DYNVAR_DYNVAR_SRC_->nN*sizeof(double));
    }
    if(_DYNVAR_DYNVAR_SRC_->locNuclearForce != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locNuclearForce,_DYNVAR_DYNVAR_SRC_->locNuclearForce,_DYNVAR_DYNVAR_SRC_->nN*sizeof(double));
    }
    
    
    if(_DYNVAR_DYNVAR_SRC_->locdiabPotential != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locdiabPotential,_DYNVAR_DYNVAR_SRC_->locdiabPotential,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locdiabdV != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locdiabdV,_DYNVAR_DYNVAR_SRC_->locdiabdV,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nN*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locdiabElectronicg != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locdiabElectronicg,_DYNVAR_DYNVAR_SRC_->locdiabElectronicg,_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiaElectronicg != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locadiaElectronicg,_DYNVAR_DYNVAR_SRC_->locadiaElectronicg,_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiaPotential != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locadiaPotential,_DYNVAR_DYNVAR_SRC_->locadiaPotential,_DYNVAR_DYNVAR_SRC_->nF*sizeof(double));
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiadV != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locadiadV,_DYNVAR_DYNVAR_SRC_->locadiadV,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nN*sizeof(double));
    }
    if(_DYNVAR_DYNVAR_SRC_->locNADC1 != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locNADC1,_DYNVAR_DYNVAR_SRC_->locNADC1,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nN*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locAdiaTransformMemory != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locAdiaTransformMemory,_DYNVAR_DYNVAR_SRC_->locAdiaTransformMemory,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->loc_initial_condition_weight != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->loc_initial_condition_weight,_DYNVAR_DYNVAR_SRC_->loc_initial_condition_weight,1*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locAdiaTransform != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locAdiaTransform,_DYNVAR_DYNVAR_SRC_->locAdiaTransform,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->loc_auxiliary_initial_condition_weight != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->loc_auxiliary_initial_condition_weight,_DYNVAR_DYNVAR_SRC_->loc_auxiliary_initial_condition_weight,sizeof(dcmplx)*_DYNVAR_DYNVAR_DST_->loc_auxiliary_initial_condition_weight_size);
    }
    
    if(_DYNVAR_DYNVAR_SRC_->locdiabElectronicCVg != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locdiabElectronicCVg,_DYNVAR_DYNVAR_SRC_->locdiabElectronicCVg,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locadiaElectronicCVg != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locadiaElectronicCVg,_DYNVAR_DYNVAR_SRC_->locadiaElectronicCVg,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    }
    if(_DYNVAR_DYNVAR_SRC_->locElectronicCVs != NULL) {
        memcpy(_DYNVAR_DYNVAR_DST_->locElectronicCVs,_DYNVAR_DYNVAR_SRC_->locElectronicCVs,_DYNVAR_DYNVAR_SRC_->nF*sizeof(double));
    }
    
    // if(_DYNVAR_DYNVAR_SRC_->locTempElectronicEstimatorBuffer != NULL) {
    //     memcpy(_DYNVAR_DYNVAR_DST_->locTempElectronicEstimatorBuffer,_DYNVAR_DYNVAR_SRC_->locTempElectronicEstimatorBuffer,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    // }
    // if(_DYNVAR_DYNVAR_SRC_->loc_ElectronicEstimatorMemory != NULL) {
    //     memcpy(_DYNVAR_DYNVAR_DST_->loc_ElectronicEstimatorMemory,_DYNVAR_DYNVAR_SRC_->loc_ElectronicEstimatorMemory,_DYNVAR_DYNVAR_SRC_->nF*_DYNVAR_DYNVAR_SRC_->nF*sizeof(dcmplx));
    // }

    _DYNVAR_DYNVAR_DST_->locConservation = _DYNVAR_DYNVAR_SRC_->locConservation;
    _DYNVAR_DYNVAR_DST_->locActiveState = _DYNVAR_DYNVAR_SRC_->locActiveState;
             
    return;
    
}

void device_dynamical_variables_deallocator(
    void* dynvar
) {
    
    _SAFE_FREE(_DYNVAR_DYNVAR_->locNuclearMass);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locNuclearX);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locNuclearP);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locNuclearForce);

    _SAFE_FREE(_DYNVAR_DYNVAR_->locdiabPotential);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locdiabdV);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locdiabElectronicg);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locadiaElectronicg);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locadiaPotential);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locadiadV);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locNADC1);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locAdiaTransformMemory);
    _SAFE_FREE(_DYNVAR_DYNVAR_->loc_initial_condition_weight);

    _SAFE_FREE(_DYNVAR_DYNVAR_->loc_auxiliary_initial_condition_weight);
    
    _SAFE_FREE(_DYNVAR_DYNVAR_->locAdiaTransform);

    _SAFE_FREE(_DYNVAR_DYNVAR_->locdiabElectronicCVg);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locadiaElectronicCVg);
    _SAFE_FREE(_DYNVAR_DYNVAR_->locElectronicCVs);

    // _SAFE_FREE(_DYNVAR_DYNVAR_->locTempElectronicEstimatorBuffer);
    // _SAFE_FREE(_DYNVAR_DYNVAR_->loc_ElectronicEstimatorMemory);


}