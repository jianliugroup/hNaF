#ifndef _HNAF_DYNAMICS_KERNEL_H_
#define _HNAF_DYNAMICS_KERNEL_H_

/**
 * @file dynamics_kernel.h
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief defines the dynamics kernel of hNaF
 * @version 1.0
 * 
 * @copyright Peking University 2024
 * 
 * @details
 *  The dynamics kernel is defined as the common-used functions
 *  for updating the dynamical variables and performing dynamics
 *  in hNaF.
 *  If several dynamics functions need somehow "a common process",
 *  they should be defined here and implemented in the dynamics_kernel.c file.
 * 
 *  The functions here should not be device-specific.
 * 
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <memory.h>
#include <string.h>
#include <complex.h>

#include "../util/util_simple.h"
#include "../util/util_dynamical_variables.h"

#ifndef _FLAG_DCMPLX_DEFINED_
#define _FLAG_DCMPLX_DEFINED_

/**
 * @brief The complex number type used in hNaF.
 */
typedef double complex dcmplx;

#endif // _FLAG_DCMPLX_DEFINED_

/**
 * @brief Update the momentum of dynamical variables.
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @param[in]     dt                   Timestep in double.
 *
 * @details This function updates the momentum of the dynamical variable by
 * \f[
 *  \mathbf{P}(t+dt) = \mathbf{P}(t) + dt * \mathbf{F}(t).
 * \f]
 */
void device_updateMomentum_kernel_dynamics(
    void* dynamical_variables,
    double dt
);

/**
 * @brief Update the coordinates of dynamical variables.
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @param[in]     dt                   Timestep in double.
 * 
 * @details This function updates the coordinates of the dynamical variable by
 * \f[
 *  \mathbf{X}(t+dt) = \mathbf{X}(t) + dt * \mathbf{M}^{-1} \mathbf{P}(t).
 * \f]
 */
void device_updateCoordinate_kernel_dynamics(
    void* dynamical_variables,
    double dt
);

/**
 * @brief Calculate the unitary evolution matrix for the dynamical variables.
 * 
 * @param[in]     dynamical_variables      Pointer to the dynamical variables struct.
 * @param[in]     effective_hamiltonian    Pointer to the effective Hamiltonian matrix (dcmplx, nF*nF).
 * @param[in]     dt                       Timestep in double.
 * @param[out]    unitary_evolution_matrix Pointer to the unitary evolution matrix (dcmplx, nF*nF).
 * @return int     Return value of the diagonalization function in LAPACK (or any other function you want).
 * 
 * @details This function calculates the unitary evolution matrix for the dynamical variables
 *  by diagonalizing the effective Hamiltonian matrix and casting a matrix exponential, i.e.,
 *  \f(\mathbf{H}_\mathrm{eff} = \mathbf{C} \mathbf{D} * \mathbf{C}^\dagger \f), where \f(\mathbf{D}\f) is the diagonal matrix of eigenvalues (the diagonalization is precast), and
 *  \f(\mathbf{C}\f) is the matrix of eigenvectors.
 *  The unitary evolution matrix is then calculated as
 *  \f(\mathbf{U}(t) = \mathbf{C} \exp(-i \mathbf{D} dt) \mathbf{C}^\dagger\f).
 */
int device_calculateunitary_evolution_matrix_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* effective_hamiltonian,
    double dt,
    dcmplx* unitary_evolution_matrix
);

/**
 * @brief Calculate the non-Hermitian unitary evolution matrix for the dynamical variables.
 * 
 * @param[in]     dynamical_variables      Pointer to the dynamical variables struct.
 * @param[in]     effective_hamiltonian    Pointer to the effective Hamiltonian matrix (dcmplx, nF*nF).
 * @param[in]     dt                       Timestep in double.
 * @param[out]    unitary_evolution_matrix Pointer to the unitary evolution matrix (dcmplx, nF*nF).
 * @return int   Return value of the diagonalization function in LAPACK (or any other function you want).
 * 
 * @details This function calculates the non-Hermitian unitary evolution matrix for the dynamical variables
 * by diagonalizing the effective Hamiltonian matrix and casting a matrix exponential, i.e.,
 * \f(
 *   \mathbf{H}_\mathrm{eff} = \mathbf{C} \mathbf{D} \mathbf{C}^{-1}
 * \f),
 * where \f(\mathbf{D}\f) is the diagonal matrix of eigenvalues (the diagonalization is precast), and
 * \f(\mathbf{C}\f) is the matrix of right eigenvectors.
 * The unitary evolution matrix is then calculated as
 * \f(
 *   \mathbf{U}(t) = \mathbf{C} \exp(-i \mathbf{D} dt) \mathbf{C}^{-1}
 * \f).
 */
int device_calculateNonHermitianunitary_evolution_matrix_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* effective_hamiltonian,
    double dt,
    dcmplx* unitary_evolution_matrix
);

/**
 * @brief Update the electronic g vector of the dynamical variables.
 *
 * @param[in,out] dynamical_variables      Pointer to the dynamical variables struct.
 * @param[in]     unitary_evolution_matrix Pointer to the unitary evolution matrix (dcmplx, nF*nF).
 * @param[in]     representation           Representation of the electronic g vector (0 for diabatic, 1 for adiabatic).
 *
 * @details This function updates the electronic g vector of the dynamical variables
 * by applying the unitary evolution matrix to the electronic g vector:
 * \f[
 *   \mathbf{g}(t+dt) = \mathbf{U}(dt) \cdot \mathbf{g}(t)
 * \f]
 * where the electronic \f(\mathbf{g}\f) vector is chosen to be either diabatic or adiabatic
 * according to the representation parameter.
 */
void device_updateElectronicg_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* unitary_evolution_matrix,
    int representation
);

/**
 * @brief Update the electronic g vector and CV g vectors of the dynamical variables.
 *
 * @param[in,out] dynamical_variables      Pointer to the dynamical variables struct.
 * @param[in]     unitary_evolution_matrix Pointer to the unitary evolution matrix (dcmplx, nF*nF).
 * @param[in]     representation           Representation of the electronic g vector (0 for diabatic, 1 for adiabatic).
 *
 * @details This function updates the electronic g vector of the dynamical variables
 * by applying the unitary evolution matrix to the electronic g vector:
 * \f[
 *   \mathbf{g}(t+dt) = \mathbf{U}(dt) \cdot \mathbf{g}(t)
 * \f]
 * where the electronic \f(\mathbf{g}\f) vector is chosen to be either diabatic or adiabatic
 * according to the representation parameter.
 * The CV g vectors are also updated in the same way.
 */
void device_updateElectronicg_kernel_dynamics_CV(
    void* dynamical_variables,
    dcmplx* unitary_evolution_matrix,
    int representation
);

/**
 * @brief Generate the initial transformation matrix for the dynamical variables.
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @return int   Return value of the diagonalization function in LAPACK (or any other function you want).
 *
 * @details This function generates the initial transformation matrix for the dynamical variables
 * by diagonalizing the diabatic potential matrix and preparing the locadiaE vector (with NADC1).
 * The transformation matrix is stored in the locAdiaTransform field of the dynamical variables struct.
 * The locadiaE vector is also prepared in the locadiaPotential field.
 * The NADC1 matrix is also calculated and stored in the locNADC1 field, with the Hellmann-Feynman theorem.
 * This function is only called once at the beginning of the dynamics, as an initial "memory"
 * is needed to define the global gauge.
 */
int device_generateTransformationInit_kernel_dynamics(
    void* dynamical_variables
);

/**
 * @brief Generate the transformation matrix for the dynamical variables.
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @return int   Return value of the diagonalization function in LAPACK (or any other function you want).
 *
 * @details This function generates the transformation matrix for the dynamical variables
 * by diagonalizing the diabatic potential matrix and preparing the locadiaE vector (with NADC1).
 * The transformation matrix is stored in the locAdiaTransform field of the dynamical variables struct.
 * The locadiaE vector is also prepared in the locadiaPotential field.
 * The NADC1 matrix is also calculated and stored in the locNADC1 field, with the Hellmann-Feynman theorem.
 * Note that this function should NEVER be called at the beginning of the dynamics,
 * as the initial global gauge is NOT defined then.
 */
int device_generateTransformation_kernel_dynamics(
    void* dynamical_variables
);

/**
 * @brief Generate the initial transformation matrix for the dynamical variables (without any NADC).
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @return int   Return value of the diagonalization function in LAPACK (or any other function you want).
 *
 * @details This function generates the initial transformation matrix for the dynamical variables
 * by diagonalizing the diabatic potential matrix and preparing the locadiaE vector.
 * The transformation matrix is stored in the locAdiaTransform field of the dynamical variables struct.
 * The locadiaE vector is also prepared in the locadiaPotential field.
 * The NADC1 matrix is NOT calculated.
 * This function is only called once at the beginning of the dynamics, as an initial "memory"
 * is needed to define the global gauge.
 */
int device_generateTransformationInit_kernel_dynamics_nonadc(
    void* dynamical_variables
);

/**
 * @brief Generate the transformation matrix for the dynamical variables (without any NADC).
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @return int   Return value of the diagonalization function in LAPACK (or any other function you want).
 *
 * @details This function generates the transformation matrix for the dynamical variables
 * by diagonalizing the diabatic potential matrix and preparing the locadiaE vector.
 * The transformation matrix is stored in the locAdiaTransform field of the dynamical variables struct.
 * The locadiaE vector is also prepared in the locadiaPotential field.
 * The NADC1 matrix is NOT calculated.
 * Note that this function should NEVER be called at the beginning of the dynamics,
 * as the initial global gauge is NOT defined then.
 */
int device_generateTransformation_kernel_dynamics_nonadc(
    void* dynamical_variables
);

/**
 * @brief Cast the representation transformation of kernel dynamics.
 *
 * @param[in]  dynamical_variables   Pointer to the dynamical variables struct.
 * @param[in]  electronicg_src      Source of electronic g.
 * @param[out] electronicg_dst      Destination of electronic g.
 * @param[in]  representation_src   Representation of source g.
 * @param[out] representation_dst   Representation of destination g.
 *
 * @details This function reads the representations and casts the transformation automatically.
 * If the representations are the same, then nothing is done and no copy is performed.
 */
void device_AdiaDiabTransformation_kernel_dynamics(
    void* dynamical_variables,
    dcmplx* electronicg_src,
    dcmplx* electronicg_dst,
    int representation_src,
    int representation_dst
);

/**
 * @brief Cast the representation transformation of kernel dynamics inside the dynamical variables struct.
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @param[in]     representation_src   Source representation of electronic g.
 * @param[in]     representation_dst   Destination representation of electronic g.
 *
 * @details This function reads the representations and casts the transformation automatically.
 * The electronic g vectors are those defined by the representations in dynamical_variables.
 * If the representations are the same, nothing is done.
 */
void device_AdiaDiabTransformationInner_kernel_dynamics(
    void* dynamical_variables,
    int representation_src,
    int representation_dst
);

/**
 * @brief Cast the representation transformation of kernel dynamics inside the CV dynamical variables struct.
 *
 * @param[in,out] dynamical_variables  Pointer to the dynamical variables struct.
 * @param[in]     representation_src   Source representation of electronic g.
 * @param[in]     representation_dst   Destination representation of electronic g.
 *
 * @details This function reads the representations and casts the transformation of CV (commutator variables) automatically.
 * The electronic CV g vectors are those defined by the representations in dynamical_variables.
 * If the representations are the same, nothing is done.
 */
void device_AdiaDiabTransformationInner_kernel_dynamics_CV(
    void* dynamical_variables,
    int representation_src,
    int representation_dst
);

/**
 * @brief Dump the dynamical variables if needed.
 *
 * @param[in] dynamical_variables  Pointer to the dynamical variables struct.
 *
 * @note If the corresponding pointer is NULL, then nothing is printed.
 */
void device_dumpDynamicalVariables(
    void* dynamical_variables
);

#endif // _HNAF_DYNAMICS_KERNEL_H_