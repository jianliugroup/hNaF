/**
 * @file device_kernel_dynamics.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the dynamics kernel on device
 * @version 1.0
 * 
 * @copyright Copyright (c) 2024
 * 
 */

#include "../../../include/dynamics/dynamics_kernel.h"
#include "../../../include/lapacke_device.h"
#include "../../../include/util/util_dynamical_variables.h"

#define _KERNEL_DYNVAR_ ((struct dynamical_variables*)dynamical_variables)

void device_updateMomentum_kernel_dynamics(
    void* dynamical_variables,
    double dt
) {
    for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++)
        _KERNEL_DYNVAR_->locNuclearP[nk] += _KERNEL_DYNVAR_->locNuclearForce[nk] * dt;
    return;
}

void device_updateCoordinate_kernel_dynamics(
    void* dynamical_variables,
    double dt
) {
    for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++)
        _KERNEL_DYNVAR_->locNuclearX[nk] += _KERNEL_DYNVAR_->locNuclearP[nk] / _KERNEL_DYNVAR_->locNuclearMass[nk] * dt;
    return;
}

int device_calculateunitary_evolution_matrix_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* effective_hamiltonian,
    double dt,
    dcmplx* unitary_evolution_matrix
) {
    double* _buffer_Veffev;
    _SAFE_MALLOC_DEVICE_(_buffer_Veffev,double,_KERNEL_DYNVAR_->nF,sizeof(double));
    dcmplx* _buffer_Veffevexp;
    _SAFE_MALLOC_DEVICE_(_buffer_Veffevexp,dcmplx,_KERNEL_DYNVAR_->nF,sizeof(dcmplx));
    dcmplx* _buffer_effective_hamiltonian;
    _SAFE_MALLOC_DEVICE_(_buffer_effective_hamiltonian,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));
    memcpy(_buffer_effective_hamiltonian,effective_hamiltonian,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx));

    for(int emn = 0; emn < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; emn++)
        unitary_evolution_matrix[emn] = 0.0;
    
    int _zheevInfo = LAPACKE_zheev(
        LAPACK_ROW_MAJOR,
        'V',
        'U',
        _KERNEL_DYNVAR_->nF,
        _buffer_effective_hamiltonian,
        _KERNEL_DYNVAR_->nF,
        _buffer_Veffev
    );
    if(_zheevInfo != 0) {
        printf("[ERROR] device_calculateunitary_evolution_matrix_kernel_dynamics(): LAPACKE_zheev failed with error code %d\n",_zheevInfo);
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                printf("%+lf %+lf\t",creal(_buffer_effective_hamiltonian[em*_KERNEL_DYNVAR_->nF+en]),cimag(_buffer_effective_hamiltonian[em*_KERNEL_DYNVAR_->nF+en]));
            } printf("\n");
        }
        return -1;
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++)
        _buffer_Veffevexp[en] = cexp(-I * dt * _buffer_Veffev[en]);

    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++)
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++)
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++)
                unitary_evolution_matrix[en*_KERNEL_DYNVAR_->nF+em] += _buffer_effective_hamiltonian[en*_KERNEL_DYNVAR_->nF+ek]*conj(_buffer_effective_hamiltonian[em*_KERNEL_DYNVAR_->nF+ek])*_buffer_Veffevexp[ek];

    _SAFE_FREE(_buffer_Veffev);
    _SAFE_FREE(_buffer_Veffevexp);
    _SAFE_FREE(_buffer_effective_hamiltonian);
    
    return 0;
}

int device_calculateNonHermitianunitary_evolution_matrix_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* effective_hamiltonian,
    double dt,
    dcmplx* unitary_evolution_matrix
) {

    dcmplx* _buffer_Veffev; // ! eigenvalues
    _SAFE_MALLOC_DEVICE_(_buffer_Veffev,dcmplx,_KERNEL_DYNVAR_->nF,sizeof(dcmplx));
    dcmplx* _buffer_REVec; // ! REVec
    _SAFE_MALLOC_DEVICE_(_buffer_REVec,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));
    dcmplx* _buffer_invREVec; // ! InvREVec
    _SAFE_MALLOC_DEVICE_(_buffer_invREVec,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));
    int* _zgetrfPivot;
    _SAFE_MALLOC_DEVICE_(_zgetrfPivot,int,_KERNEL_DYNVAR_->nF,sizeof(int));

    dcmplx* _buffer_Veffevexp;
    _SAFE_MALLOC_DEVICE_(_buffer_Veffevexp,dcmplx,_KERNEL_DYNVAR_->nF,sizeof(dcmplx));
    dcmplx* _buffer_effective_hamiltonian;
    _SAFE_MALLOC_DEVICE_(_buffer_effective_hamiltonian,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));
    memcpy(_buffer_effective_hamiltonian,effective_hamiltonian,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx));

    // ! Step 1. Calculate the eigenvalues
    int _zgeevInfo = LAPACKE_zgeev(
        LAPACK_ROW_MAJOR,
        'N',
        'V',
        _KERNEL_DYNVAR_->nF,
        _buffer_effective_hamiltonian,
        _KERNEL_DYNVAR_->nF,
        _buffer_Veffev,
        NULL,
        _KERNEL_DYNVAR_->nF,
        _buffer_REVec,
        _KERNEL_DYNVAR_->nF
    );
    if(_zgeevInfo != 0) {
        printf("[ERROR] device_calculateNonHermitianunitary_evolution_matrix_kernel_dynamics(): LAPACKE_zgeev failed with error code %d\n",_zgeevInfo);
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                printf("%+lf %+lf\t",creal(_buffer_effective_hamiltonian[em*_KERNEL_DYNVAR_->nF+en]),cimag(_buffer_effective_hamiltonian[em*_KERNEL_DYNVAR_->nF+en]));
            } printf("\n");
        }
        return -1;
    }
    
    // ! Compute the Veffevexp
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++)
        _buffer_Veffevexp[en] = cexp(-I * dt * _buffer_Veffev[en]);

    // ! Step 2. calculate the inverse of the right eigenvectors
    // ! Step 2a. call zgetrf to cast the LU factorization of REVec
    memcpy(_buffer_invREVec,_buffer_REVec,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx));
    int _zgetrfInfo = LAPACKE_zgetrf(
        LAPACK_ROW_MAJOR,
        _KERNEL_DYNVAR_->nF,
        _KERNEL_DYNVAR_->nF,
        _buffer_invREVec,
        _KERNEL_DYNVAR_->nF,
        _zgetrfPivot
    );
    if(_zgetrfInfo != 0) {
        printf("[ERROR] device_calculateNonHermitianunitary_evolution_matrix_kernel_dynamics(): LAPACKE_zgetrf failed with error code %d\n",_zgetrfInfo);
        return -1;
    }
    // ! Step 2b. call zgetri to cast the inverse of REVec
    int _zgetriInfo = LAPACKE_zgetri(
        LAPACK_ROW_MAJOR,
        _KERNEL_DYNVAR_->nF,
        _buffer_invREVec,
        _KERNEL_DYNVAR_->nF,
        _zgetrfPivot
    );
    if(_zgetriInfo != 0) {
        printf("[ERROR] device_calculateNonHermitianunitary_evolution_matrix_kernel_dynamics(): LAPACKE_zgetri failed with error code %d\n",_zgetriInfo);
        return -1;
    }

    // ! Finally, Ute = U exp(-idt D) U^-1
    for(int emn = 0; emn < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; emn++)
        unitary_evolution_matrix[emn] = 0.0;
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++)
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++)
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++)
                unitary_evolution_matrix[en*_KERNEL_DYNVAR_->nF+em] += _buffer_effective_hamiltonian[en*_KERNEL_DYNVAR_->nF+ek]*conj(_buffer_effective_hamiltonian[em*_KERNEL_DYNVAR_->nF+ek])*_buffer_Veffevexp[ek];

    _SAFE_FREE(_buffer_Veffev);
    _SAFE_FREE(_buffer_Veffevexp);
    _SAFE_FREE(_buffer_effective_hamiltonian);
    _SAFE_FREE(_buffer_REVec);
    _SAFE_FREE(_buffer_invREVec);
    _SAFE_FREE(_zgetrfPivot);
    
    return 0;
}

void device_updateElectronicg_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* unitary_evolution_matrix,
    int representation
) {

    dcmplx* _buffer;
    _SAFE_MALLOC_DEVICE_(_buffer,dcmplx,_KERNEL_DYNVAR_->nF,sizeof(dcmplx));

    dcmplx* _ptr_dynElectronicg;
    if(representation == _REPRESENTATION_DIABATIC) {
        _ptr_dynElectronicg = _KERNEL_DYNVAR_->locdiabElectronicg;
    } else {
        _ptr_dynElectronicg = _KERNEL_DYNVAR_->locadiaElectronicg;
    }

    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        _buffer[en] = 0.0;
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++)
            _buffer[en] += unitary_evolution_matrix[en*_KERNEL_DYNVAR_->nF+em]*_ptr_dynElectronicg[em];
    }
    
    // The following code is equilvalent to the following line,
    // for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++)
    //     _ptr_dynElectronicg[en] = _buffer[en];
    memcpy(_ptr_dynElectronicg,_buffer,_KERNEL_DYNVAR_->nF*sizeof(dcmplx));

    _SAFE_FREE(_buffer);

    return;

}


void device_updateElectronicg_kernel_dynamics_CV(
    void* dynamical_variables,
    dcmplx* unitary_evolution_matrix,
    int representation
) {

    dcmplx* _buffer;
    _SAFE_MALLOC_DEVICE_(_buffer,dcmplx,_KERNEL_DYNVAR_->nF,sizeof(dcmplx));

    dcmplx* _ptr_dynElectronicCVg;
    if(representation == _REPRESENTATION_DIABATIC) {
        _ptr_dynElectronicCVg = _KERNEL_DYNVAR_->locdiabElectronicCVg;
    } else {
        _ptr_dynElectronicCVg = _KERNEL_DYNVAR_->locadiaElectronicCVg;
    }

    for(int cvk = 0; cvk < _KERNEL_DYNVAR_->nF; cvk++) {
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            _buffer[en] = 0.0;
            for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++)
                _buffer[en] += unitary_evolution_matrix[en*_KERNEL_DYNVAR_->nF+em]*_ptr_dynElectronicCVg[cvk*_KERNEL_DYNVAR_->nF+em];
        }
        memcpy(
            _ptr_dynElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,
            _buffer,
            _KERNEL_DYNVAR_->nF*sizeof(dcmplx)
        );
    }
    
    _SAFE_FREE(_buffer);

    return;

}

int device_generateTransformationInit_kernel_dynamics (
    void* dynamical_variables
) {
    // only the diabatic to adiabatic transformation can be generated.
    
    // 1. diagonalize the diabatic potential and prepare locadiaE.
    dcmplx* _tmpBuffer;
    _SAFE_MALLOC_DEVICE_(_tmpBuffer,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF, sizeof(dcmplx));
    memcpy(_tmpBuffer,_KERNEL_DYNVAR_->locdiabPotential,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx));
    int _zheevInfo = LAPACKE_zheev(
        LAPACK_ROW_MAJOR,
        'V',
        'U',
        _KERNEL_DYNVAR_->nF,
        _tmpBuffer,
        _KERNEL_DYNVAR_->nF,
        _KERNEL_DYNVAR_->locadiaPotential
    );
    if(_zheevInfo != 0) {
        printf("[ERROR] device_generateTransformationInit_kernel_dynamics(): LAPACKE_zheev failed with error code %d\n",_zheevInfo);
        return -1;
    }

    memcpy(_KERNEL_DYNVAR_->locAdiaTransform,_tmpBuffer,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx)); // write the buffer into transformation matrix

    _SAFE_FREE(_tmpBuffer);

    // 2. calculate the adiabatic force locadiadE
    
    dcmplx* _buffer_23;
    _SAFE_MALLOC_DEVICE_(_buffer_23,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN,sizeof(dcmplx)); // notice that this will be used in 3

    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            }
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                    _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += _KERNEL_DYNVAR_->locdiabdV[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+em*_KERNEL_DYNVAR_->nN+nk]*_KERNEL_DYNVAR_->locAdiaTransform[em*_KERNEL_DYNVAR_->nF+ek];
                }
            }
        }
    }
    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] += _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]*conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ek]);
            }
        }
    }


    // 3. calculate the NADC1 matrix

    for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            }
        }
    }

    for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            if(ej == ek) {
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++)
                    _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ej*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            } else {
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                        _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ej])*_buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]/(_KERNEL_DYNVAR_->locadiaPotential[ek]-_KERNEL_DYNVAR_->locadiaPotential[ej]);
                    }
                }
            }
        }
    }

    _SAFE_FREE(_buffer_23);
    
    memcpy(_KERNEL_DYNVAR_->locAdiaTransformMemory,_KERNEL_DYNVAR_->locAdiaTransform,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx)); // copy the transformation matrix into transformation memory

    return 0;
}


int device_generateTransformation_kernel_dynamics(
    void* dynamical_variables
) {
    // only the diabatic to adiabatic transformation can be generated.
    
    // 1. diagonalize the diabatic potential and prepare locadiaE.
    dcmplx* _tmpBuffer;
    _SAFE_MALLOC_DEVICE_(_tmpBuffer,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF, sizeof(dcmplx));
    memcpy(_tmpBuffer,_KERNEL_DYNVAR_->locdiabPotential,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx));
    int _zheevInfo = LAPACKE_zheev(
        LAPACK_ROW_MAJOR,
        'V',
        'U',
        _KERNEL_DYNVAR_->nF,
        _tmpBuffer,
        _KERNEL_DYNVAR_->nF,
        _KERNEL_DYNVAR_->locadiaPotential
    );
    if(_zheevInfo != 0) {
        printf("[ERROR] device_generateTransformation_kernel_dynamics(): LAPACKE_zheev failed with error code %d\n",_zheevInfo);
        return -1;
    }
    memcpy(_KERNEL_DYNVAR_->locAdiaTransform,_tmpBuffer,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx)); // write the buffer into transformation matrix

    _SAFE_FREE(_tmpBuffer);

    // 1.x fix the sign and order or diabatic potential and E, adjusted from opendf by X. He
    dcmplx* _tmpBuffer1xM;
    dcmplx* _tmpBuffer1xN;
    double* _tmpBuffer1xE;
    _SAFE_MALLOC_DEVICE_(_tmpBuffer1xM,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));  // matrix buffer 1, for (U^+ Uold) = <k|l_old>
    _SAFE_MALLOC_DEVICE_(_tmpBuffer1xN,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));  // matrix buffer 2, for U (U^+ Uold) = <m|k> <k|l_old>
    _SAFE_MALLOC_DEVICE_(_tmpBuffer1xE,double,_KERNEL_DYNVAR_->nF,sizeof(double));     // vector buffer, for E (U^t Uold)

    double _tmpConst1xa = 0.1*sqrt(1.0/_KERNEL_DYNVAR_->nF);     // a temporal constant, 0.1/sqrt(nF)
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++)
        _tmpBuffer1xM[i] = 0.0;
    for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {            // calculate U^+ Uold
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                _tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en] += conj(_KERNEL_DYNVAR_->locAdiaTransform[ek*_KERNEL_DYNVAR_->nF+em])*_KERNEL_DYNVAR_->locAdiaTransformMemory[ek*_KERNEL_DYNVAR_->nF+en];
            }
        }
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF; i++) {               // transfer U^+ Uold into a signed permutation matrix
        double _tmpVarMaxNorm = 0.0, _tmpVarSign;
        int _tmpVarMaxRow = 0, _tmpVarMaxCol = 0, _tmpVarMaxInd = 0;
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {        // search for the element with max norm and record its index
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                if(cabs(_tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en]) > _tmpVarMaxNorm) {   // _tmpConst1xa is used to label the elements that have already been processed
                    _tmpVarMaxNorm = cabs(_tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en]);
                    _tmpVarMaxRow = em;
                    _tmpVarMaxCol = en;
                    _tmpVarMaxInd = em*_KERNEL_DYNVAR_->nF+en;
                }
            }
        }
        _tmpVarSign = (creal(_tmpBuffer1xM[_tmpVarMaxInd]) > 0) ? 1.0 : (-1.0);  // record maximal sign
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {    // delete the row and col related to _tmpVarMaxNorm
            _tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+_tmpVarMaxCol] = 0.0;
            _tmpBuffer1xM[_tmpVarMaxRow*_KERNEL_DYNVAR_->nF+em] = 0.0;
        }
        _tmpBuffer1xM[_tmpVarMaxInd] = _tmpVarSign*_tmpConst1xa;    // label the element with sign
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++)  // restrict every element to 0, -1, 1. round returns closest integer to the input.
        _tmpBuffer1xM[i] = (double)(round(_tmpBuffer1xM[i]/_tmpConst1xa));
    
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++)
        _tmpBuffer1xN[i] = 0.0;
    for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {    // calculate the final transformation matrix
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                _tmpBuffer1xN[em*_KERNEL_DYNVAR_->nF+en] += _KERNEL_DYNVAR_->locAdiaTransform[em*_KERNEL_DYNVAR_->nF+ek]*_tmpBuffer1xM[ek*_KERNEL_DYNVAR_->nF+en];
            }
        }
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++) {    // copy transformation matrix into transfm mat and memory
        _KERNEL_DYNVAR_->locAdiaTransform[i] = _tmpBuffer1xN[i];
        _KERNEL_DYNVAR_->locAdiaTransformMemory[i] = _tmpBuffer1xN[i];
    }
    
    for(int i = 0; i < _KERNEL_DYNVAR_->nF; i++)
        _tmpBuffer1xE[i] = 0.0;
    for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {    // calculate the reordered eigenvalues
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            _tmpBuffer1xE[en] += _KERNEL_DYNVAR_->locadiaPotential[em]*cabs(_tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en]);
        }
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF; i++) {       // copy E into E
        _KERNEL_DYNVAR_->locadiaPotential[i] = _tmpBuffer1xE[i];
    }

    // cout << "1xTM" << endl;
    // for(int i = 0; i < nF*nF; i++)
    //     cout << _tmpBuffer1xM[i] << endl;
    // cout << "1xTN" << endl;
    // for(int i = 0; i < nF*nF; i++)
    //     cout << _tmpBuffer1xM[i] << endl;
    // cout << "1xTE" << endl;
    // for(int i = 0; i < nF; i++)
    //     cout << _tmpBuffer1xE[i] << endl;

    _SAFE_FREE(_tmpBuffer1xM);
    _SAFE_FREE(_tmpBuffer1xN);
    _SAFE_FREE(_tmpBuffer1xE);

    // 2. calculate the adiabatic force locadiadE
    
    dcmplx* _buffer_23;
    _SAFE_MALLOC_DEVICE_(_buffer_23,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN,sizeof(dcmplx)); // notice that this will be used in 3

    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            }
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                    _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += _KERNEL_DYNVAR_->locdiabdV[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+em*_KERNEL_DYNVAR_->nN+nk]*_KERNEL_DYNVAR_->locAdiaTransform[em*_KERNEL_DYNVAR_->nF+ek];
                }
            }
        }
    }
    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] += _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]*conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ek]);
            }
        }
    }


    // 3. calculate the NADC1 matrix

    for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            }
        }
    }

    for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            if(ej == ek)
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++)
                    _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ej*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            else {
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                        _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ej])*_buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]/(_KERNEL_DYNVAR_->locadiaPotential[ek]-_KERNEL_DYNVAR_->locadiaPotential[ej]);
                    }
                }
            }
        }
    }

    _SAFE_FREE(_buffer_23);
        
    return 0;
}


int device_generateTransformationInit_kernel_dynamics_nonadc(
    void* dynamical_variables
) {
    // only the diabatic to adiabatic transformation can be generated.
    
    // 1. diagonalize the diabatic potential and prepare locadiaE.
    dcmplx* _tmpBuffer;
    _SAFE_MALLOC_DEVICE_(_tmpBuffer,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF, sizeof(dcmplx));
    memcpy(_tmpBuffer,_KERNEL_DYNVAR_->locdiabPotential,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx));
    int _zheevInfo = LAPACKE_zheev(
        LAPACK_ROW_MAJOR,
        'V',
        'U',
        _KERNEL_DYNVAR_->nF,
        _tmpBuffer,
        _KERNEL_DYNVAR_->nF,
        _KERNEL_DYNVAR_->locadiaPotential
    );
    if(_zheevInfo != 0) {
        printf("[ERROR] device_generateTransformationInit_kernel_dynamics_nonadc(): LAPACKE_zheev failed with error code %d\n",_zheevInfo);
        return -1;
    }

    memcpy(_KERNEL_DYNVAR_->locAdiaTransform,_tmpBuffer,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx)); // write the buffer into transformation matrix

    _SAFE_FREE(_tmpBuffer);

    // 2. calculate the adiabatic force locadiadE
    
    dcmplx* _buffer_23;
    _SAFE_MALLOC_DEVICE_(_buffer_23,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN,sizeof(dcmplx)); // notice that this will be used in 3

    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            }
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                    _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += _KERNEL_DYNVAR_->locdiabdV[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+em*_KERNEL_DYNVAR_->nN+nk]*_KERNEL_DYNVAR_->locAdiaTransform[em*_KERNEL_DYNVAR_->nF+ek];
                }
            }
        }
    }
    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] += _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]*conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ek]);
            }
        }
    }


    // // 3. calculate the NADC1 matrix

    // for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
    //     for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
    //         for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
    //             _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
    //         }
    //     }
    // }

    // for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
    //     for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
    //         if(ej == ek) {
    //             for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++)
    //                 _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ej*_KERNEL_DYNVAR_->nN+nk] = 0.0;
    //         } else {
    //             for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
    //                 for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
    //                     _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ej])*_buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]/(_KERNEL_DYNVAR_->locadiaPotential[ek]-_KERNEL_DYNVAR_->locadiaPotential[ej]);
    //                 }
    //             }
    //         }
    //     }
    // }

    _SAFE_FREE(_buffer_23);
    
    memcpy(_KERNEL_DYNVAR_->locAdiaTransformMemory,_KERNEL_DYNVAR_->locAdiaTransform,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx)); // copy the transformation matrix into transformation memory

    return 0;
}


int device_generateTransformation_kernel_dynamics_nonadc(
    void* dynamical_variables
) {
    // only the diabatic to adiabatic transformation can be generated.
    
    // 1. diagonalize the diabatic potential and prepare locadiaE.
    dcmplx* _tmpBuffer;
    _SAFE_MALLOC_DEVICE_(_tmpBuffer,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF, sizeof(dcmplx));
    memcpy(_tmpBuffer,_KERNEL_DYNVAR_->locdiabPotential,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx));
    int _zheevInfo = LAPACKE_zheev(
        LAPACK_ROW_MAJOR,
        'V',
        'U',
        _KERNEL_DYNVAR_->nF,
        _tmpBuffer,
        _KERNEL_DYNVAR_->nF,
        _KERNEL_DYNVAR_->locadiaPotential
    );
    if(_zheevInfo != 0) {
        printf("[ERROR] device_generateTransformation_kernel_dynamics_nonadc LAPACKE_zheev failed with error code %d\n",_zheevInfo);
        return -1;
    }
    memcpy(_KERNEL_DYNVAR_->locAdiaTransform,_tmpBuffer,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*sizeof(dcmplx)); // write the buffer into transformation matrix

    _SAFE_FREE(_tmpBuffer);

    // 1.x fix the sign and order or diabatic potential and E, adjusted from opendf by X. He
    dcmplx* _tmpBuffer1xM;
    dcmplx* _tmpBuffer1xN;
    double* _tmpBuffer1xE;
    _SAFE_MALLOC_DEVICE_(_tmpBuffer1xM,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));  // matrix buffer 1, for (U^+ Uold) = <k|l_old>
    _SAFE_MALLOC_DEVICE_(_tmpBuffer1xN,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF,sizeof(dcmplx));  // matrix buffer 2, for U (U^+ Uold) = <m|k> <k|l_old>
    _SAFE_MALLOC_DEVICE_(_tmpBuffer1xE,double,_KERNEL_DYNVAR_->nF,sizeof(double));     // vector buffer, for E (U^t Uold)

    double _tmpConst1xa = 0.1*sqrt(1.0/_KERNEL_DYNVAR_->nF);     // a temporal constant, 0.1/sqrt(nF)
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++)
        _tmpBuffer1xM[i] = 0.0;
    for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {            // calculate U^+ Uold
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                _tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en] += conj(_KERNEL_DYNVAR_->locAdiaTransform[ek*_KERNEL_DYNVAR_->nF+em])*_KERNEL_DYNVAR_->locAdiaTransformMemory[ek*_KERNEL_DYNVAR_->nF+en];
            }
        }
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF; i++) {               // transfer U^+ Uold into a signed permutation matrix
        double _tmpVarMaxNorm = 0.0, _tmpVarSign;
        int _tmpVarMaxRow = 0, _tmpVarMaxCol = 0, _tmpVarMaxInd = 0;
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {        // search for the element with max norm and record its index
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                if(cabs(_tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en]) > _tmpVarMaxNorm) {   // _tmpConst1xa is used to label the elements that have already been processed
                    _tmpVarMaxNorm = cabs(_tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en]);
                    _tmpVarMaxRow = em;
                    _tmpVarMaxCol = en;
                    _tmpVarMaxInd = em*_KERNEL_DYNVAR_->nF+en;
                }
            }
        }
        _tmpVarSign = (creal(_tmpBuffer1xM[_tmpVarMaxInd]) > 0) ? 1.0 : (-1.0);  // record maximal sign
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {    // delete the row and col related to _tmpVarMaxNorm
            _tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+_tmpVarMaxCol] = 0.0;
            _tmpBuffer1xM[_tmpVarMaxRow*_KERNEL_DYNVAR_->nF+em] = 0.0;
        }
        _tmpBuffer1xM[_tmpVarMaxInd] = _tmpVarSign*_tmpConst1xa;    // label the element with sign
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++)  // restrict every element to 0, -1, 1. round returns closest integer to the input.
        _tmpBuffer1xM[i] = (double)(round(_tmpBuffer1xM[i]/_tmpConst1xa));
    
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++)
        _tmpBuffer1xN[i] = 0.0;
    for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {    // calculate the final transformation matrix
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                _tmpBuffer1xN[em*_KERNEL_DYNVAR_->nF+en] += _KERNEL_DYNVAR_->locAdiaTransform[em*_KERNEL_DYNVAR_->nF+ek]*_tmpBuffer1xM[ek*_KERNEL_DYNVAR_->nF+en];
            }
        }
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF; i++) {    // copy transformation matrix into transfm mat and memory
        _KERNEL_DYNVAR_->locAdiaTransform[i] = _tmpBuffer1xN[i];
        _KERNEL_DYNVAR_->locAdiaTransformMemory[i] = _tmpBuffer1xN[i];
    }
    
    for(int i = 0; i < _KERNEL_DYNVAR_->nF; i++)
        _tmpBuffer1xE[i] = 0.0;
    for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {    // calculate the reordered eigenvalues
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            _tmpBuffer1xE[en] += _KERNEL_DYNVAR_->locadiaPotential[em]*cabs(_tmpBuffer1xM[em*_KERNEL_DYNVAR_->nF+en]);
        }
    }
    for(int i = 0; i < _KERNEL_DYNVAR_->nF; i++) {       // copy E into E
        _KERNEL_DYNVAR_->locadiaPotential[i] = _tmpBuffer1xE[i];
    }

    // cout << "1xTM" << endl;
    // for(int i = 0; i < nF*nF; i++)
    //     cout << _tmpBuffer1xM[i] << endl;
    // cout << "1xTN" << endl;
    // for(int i = 0; i < nF*nF; i++)
    //     cout << _tmpBuffer1xM[i] << endl;
    // cout << "1xTE" << endl;
    // for(int i = 0; i < nF; i++)
    //     cout << _tmpBuffer1xE[i] << endl;

    _SAFE_FREE(_tmpBuffer1xM);
    _SAFE_FREE(_tmpBuffer1xN);
    _SAFE_FREE(_tmpBuffer1xE);

    // 2. calculate the adiabatic force locadiadE
    
    dcmplx* _buffer_23;
    _SAFE_MALLOC_DEVICE_(_buffer_23,dcmplx,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN,sizeof(dcmplx)); // notice that this will be used in 3

    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
            }
        }
    }
    for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
        for(int em = 0; em < _KERNEL_DYNVAR_->nF; em++) {
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
                for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
                    _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += _KERNEL_DYNVAR_->locdiabdV[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+em*_KERNEL_DYNVAR_->nN+nk]*_KERNEL_DYNVAR_->locAdiaTransform[em*_KERNEL_DYNVAR_->nF+ek];
                }
            }
        }
    }
    for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
        for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
                _KERNEL_DYNVAR_->locadiadV[ek*_KERNEL_DYNVAR_->nN+nk] += _buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]*conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ek]);
            }
        }
    }


    // // 3. calculate the NADC1 matrix

    // for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
    //     for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
    //         for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
    //             _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] = 0.0;
    //         }
    //     }
    // }

    // for(int ej = 0; ej < _KERNEL_DYNVAR_->nF; ej++) {
    //     for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
    //         if(ej == ek)
    //             for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++)
    //                 _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ej*_KERNEL_DYNVAR_->nN+nk] = 0.0;
    //         else {
    //             for(int nk = 0; nk < _KERNEL_DYNVAR_->nN; nk++) {
    //                 for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
    //                     _KERNEL_DYNVAR_->locNADC1[ej*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk] += conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ej])*_buffer_23[en*_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN+ek*_KERNEL_DYNVAR_->nN+nk]/(_KERNEL_DYNVAR_->locadiaPotential[ek]-_KERNEL_DYNVAR_->locadiaPotential[ej]);
    //                 }
    //             }
    //         }
    //     }
    // }

    _SAFE_FREE(_buffer_23);
        
    return 0;
}


void device_AdiaDiabTransformation_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* electronicg_src,
    dcmplx* electronicg_dst,
    int representation_src,
    int representation_dst
) {     // ! QUASI_DIABATIC IS REGARDED AS DIABATIC
    if(
        (representation_src != _REPRESENTATION_ADIABATIC)
            == (representation_dst != _REPRESENTATION_ADIABATIC)
    ) {
        // does nothing
    } else if (
        (representation_src != _REPRESENTATION_ADIABATIC)
            && (representation_dst == _REPRESENTATION_ADIABATIC)
    ) {
        // gtilde_k = <k|psi> = <k|n><n|psi> = U_nk^* g_n
        for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++) {
            electronicg_dst[ek] = 0.0;
            for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++)
                electronicg_dst[ek] += conj(_KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ek])*electronicg_src[en];
        }
    } else if (
        (representation_src == _REPRESENTATION_ADIABATIC)
            && (representation_dst != _REPRESENTATION_ADIABATIC)
    ) {
        // g_n = <n|psi> = <n|k><k|psi> = U_nk gtilde_k
        for(int en = 0; en < _KERNEL_DYNVAR_->nF; en++) {
            electronicg_dst[en] = 0.0;
            for(int ek = 0; ek < _KERNEL_DYNVAR_->nF; ek++)
                electronicg_dst[en] += _KERNEL_DYNVAR_->locAdiaTransform[en*_KERNEL_DYNVAR_->nF+ek]*electronicg_src[ek];
        }

    }
    return;
}



void device_AdiaDiabTransformationInner_kernel_dynamics(
    void* dynamical_variables,
    int representation_src,
    int representation_dst
) { // ! QUASI_DIABATIC IS REGARDED AS ALL IN DST, OR DIABATIC IN SRC
    if(representation_dst != _REPRESENTATION_NONADC_DIABATIC) {
        if(
            (representation_src != _REPRESENTATION_ADIABATIC)
                == (representation_dst != _REPRESENTATION_ADIABATIC)
        ) {
            // does nothing
        } else if (
            (representation_src != _REPRESENTATION_ADIABATIC)
                && (representation_dst == _REPRESENTATION_ADIABATIC)
        ) {
            device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locdiabElectronicg,_KERNEL_DYNVAR_->locadiaElectronicg,_REPRESENTATION_DIABATIC,_REPRESENTATION_ADIABATIC);
        } else if (
            (representation_src == _REPRESENTATION_ADIABATIC)
                && (representation_dst != _REPRESENTATION_ADIABATIC)
        ) {
            device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locadiaElectronicg,_KERNEL_DYNVAR_->locdiabElectronicg,_REPRESENTATION_ADIABATIC,_REPRESENTATION_DIABATIC);
        }
    } else {
        if(representation_src == _REPRESENTATION_DIABATIC) {
            device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locdiabElectronicg,_KERNEL_DYNVAR_->locadiaElectronicg,_REPRESENTATION_DIABATIC,_REPRESENTATION_ADIABATIC);
        } else if (representation_src == _REPRESENTATION_ADIABATIC) {
            device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locadiaElectronicg,_KERNEL_DYNVAR_->locdiabElectronicg,_REPRESENTATION_ADIABATIC,_REPRESENTATION_DIABATIC);
        }
    }
    return;
}

void device_AdiaDiabTransformationInner_kernel_dynamics_CV(
    void* dynamical_variables,
    int representation_src,
    int representation_dst
) { // ! QUASI_DIABATIC IS REGARDED AS ALL IN DST, OR DIABATIC IN SRC
    if(representation_dst != _REPRESENTATION_NONADC_DIABATIC) {
        if(
            (representation_src != _REPRESENTATION_ADIABATIC)
                == (representation_dst != _REPRESENTATION_ADIABATIC)
        ) {
            // does nothing
        } else if (
            (representation_src != _REPRESENTATION_ADIABATIC)
                && (representation_dst == _REPRESENTATION_ADIABATIC)
        ) {
            for(int cvk = 0; cvk < _KERNEL_DYNVAR_->nF; cvk++)
                device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locdiabElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->locadiaElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_REPRESENTATION_DIABATIC,_REPRESENTATION_ADIABATIC);
        } else if (
            (representation_src == _REPRESENTATION_ADIABATIC)
                && (representation_dst != _REPRESENTATION_ADIABATIC)
        ) {
            for(int cvk = 0; cvk < _KERNEL_DYNVAR_->nF; cvk++)
                device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locadiaElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->locdiabElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_REPRESENTATION_ADIABATIC,_REPRESENTATION_DIABATIC);
        }
    } else {
        if(representation_src == _REPRESENTATION_DIABATIC) {
            for(int cvk = 0; cvk < _KERNEL_DYNVAR_->nF; cvk++)
                device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locdiabElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->locadiaElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_REPRESENTATION_DIABATIC,_REPRESENTATION_ADIABATIC);
        } else if (representation_src == _REPRESENTATION_ADIABATIC) {
            for(int cvk = 0; cvk < _KERNEL_DYNVAR_->nF; cvk++)
                device_AdiaDiabTransformation_kernel_dynamics(dynamical_variables,_KERNEL_DYNVAR_->locadiaElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->locdiabElectronicCVg+cvk*_KERNEL_DYNVAR_->nF,_REPRESENTATION_ADIABATIC,_REPRESENTATION_DIABATIC);
        }
    }
    return;
}

void device_dumpDynamicalVariables(
    void* dynamical_variables
) {
    printf("Dumping dynamical variables...\n");
    printf("_KERNEL_DYNVAR_->nF\t%d\n", _KERNEL_DYNVAR_->nF);
    printf("_KERNEL_DYNVAR_->nF\t%d\n", _KERNEL_DYNVAR_->nN);

#define __KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_TITLE_,_MAXIND_)   \
    printf(_TOOL_STR(_TITLE_)); printf("\n");           \
    if(_TITLE_ == NULL) {                               \
        printf("NULL\n");                               \
    } else {                                            \
        for(int ik = 0; ik < _MAXIND_; ik++)            \
            printf("%+9.6le\t", _TITLE_[ik]);           \
        printf("\n");                                   \
    }

#define _KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_TITLE_,_MAXIND_) __KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_TITLE_,_MAXIND_)

#define __KERNEL_DYNVAR_PRINTVECTOR_DCMPLX(_TITLE_,_MAXIND_)   \
    printf(_TOOL_STR(_TITLE_)); printf("\n");           \
    if(_TITLE_ == NULL) {                               \
        printf("NULL\n");                               \
    } else {                                            \
        for(int ik = 0; ik < _MAXIND_; ik++)            \
            printf("%+9.6le %+9.6le\t", creal(_TITLE_[ik]), cimag(_TITLE_[ik]));           \
        printf("\n");                                   \
    }

#define _KERNEL_DYNVAR_PRINTVECTOR_DCMPLX(_TITLE_,_MAXIND_) __KERNEL_DYNVAR_PRINTVECTOR_DCMPLX(_TITLE_,_MAXIND_)

#define __KERNEL_DYNVAR_PRINTMATRIX_DOUBLE(_TITLE_,_MAXIND1_,_MAXIND2_)   \
    printf(_TOOL_STR(_TITLE_)); printf("\n");           \
    if(_TITLE_ == NULL) {                               \
        printf("NULL\n");                               \
    } else {                                            \
        for(int ik = 0; ik < _MAXIND1_; ik++) {         \
            for(int il = 0; il < _MAXIND2_; il++) {     \
                printf("%+9.6le\t",_TITLE_[(_MAXIND2_)*ik+il]); \
            } printf("\n");                             \
        }                                               \
    }

#define _KERNEL_DYNVAR_PRINTMATRIX_DOUBLE(_TITLE_,_MAXIND1_,_MAXIND2_) __KERNEL_DYNVAR_PRINTMATRIX_DOUBLE(_TITLE_,_MAXIND1_,_MAXIND2_)

#define __KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_TITLE_,_MAXIND1_,_MAXIND2_)   \
    printf(_TOOL_STR(_TITLE_)); printf("\n");           \
    if(_TITLE_ == NULL) {                               \
        printf("NULL\n");                               \
    } else {                                            \
        for(int ik = 0; ik < _MAXIND1_; ik++) {         \
            for(int il = 0; il < _MAXIND2_; il++) {     \
                printf("%+9.6le %+9.6le\t",creal(_TITLE_[(_MAXIND2_)*ik+il]),cimag(_TITLE_[(_MAXIND2_)*ik+il])); \
            } printf("\n");                             \
        }                                               \
    }

#define _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_TITLE_,_MAXIND1_,_MAXIND2_) __KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_TITLE_,_MAXIND1_,_MAXIND2_)

    _KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_KERNEL_DYNVAR_->locNuclearMass,_KERNEL_DYNVAR_->nN);
    _KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_KERNEL_DYNVAR_->locNuclearX,_KERNEL_DYNVAR_->nN);
    _KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_KERNEL_DYNVAR_->locNuclearP,_KERNEL_DYNVAR_->nN);
    _KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_KERNEL_DYNVAR_->locNuclearForce,_KERNEL_DYNVAR_->nN);    

    _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_KERNEL_DYNVAR_->locdiabPotential,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nF);
    _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_KERNEL_DYNVAR_->locdiabdV,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN);
    _KERNEL_DYNVAR_PRINTVECTOR_DCMPLX(_KERNEL_DYNVAR_->locdiabElectronicg,_KERNEL_DYNVAR_->nF);
    _KERNEL_DYNVAR_PRINTVECTOR_DCMPLX(_KERNEL_DYNVAR_->locadiaElectronicg,_KERNEL_DYNVAR_->nF);
    _KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_KERNEL_DYNVAR_->locadiaPotential,_KERNEL_DYNVAR_->nF);
    _KERNEL_DYNVAR_PRINTMATRIX_DOUBLE(_KERNEL_DYNVAR_->locadiadV,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nN);
    _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_KERNEL_DYNVAR_->locNADC1,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nF*_KERNEL_DYNVAR_->nN);
    _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_KERNEL_DYNVAR_->locAdiaTransformMemory,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nF);
    _KERNEL_DYNVAR_PRINTVECTOR_DCMPLX(_KERNEL_DYNVAR_->loc_initial_condition_weight,1);

    printf("_KERNEL_DYNVAR_->loc_auxiliary_initial_condition_weight_size %d\n", _KERNEL_DYNVAR_->loc_auxiliary_initial_condition_weight_size);
    _KERNEL_DYNVAR_PRINTVECTOR_DCMPLX(_KERNEL_DYNVAR_->loc_auxiliary_initial_condition_weight,_KERNEL_DYNVAR_->loc_auxiliary_initial_condition_weight_size);

    _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_KERNEL_DYNVAR_->locAdiaTransform,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nF);

    _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_KERNEL_DYNVAR_->locdiabElectronicCVg,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nF);
    _KERNEL_DYNVAR_PRINTMATRIX_DCMPLX(_KERNEL_DYNVAR_->locadiaElectronicCVg,_KERNEL_DYNVAR_->nF,_KERNEL_DYNVAR_->nF);
    _KERNEL_DYNVAR_PRINTVECTOR_DOUBLE(_KERNEL_DYNVAR_->locElectronicCVs,_KERNEL_DYNVAR_->nF);

    printf("_KERNEL_DYNVAR_->locConservation %+9.6le\n",_KERNEL_DYNVAR_->locConservation);
    printf("_KERNEL_DYNVAR_->locActiveState %d\n",_KERNEL_DYNVAR_->locActiveState);


}