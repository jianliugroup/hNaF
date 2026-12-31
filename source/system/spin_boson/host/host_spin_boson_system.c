/**
 * @file host_spin_boson_system.c
 * @author Bingqi Li (bqli@pku.edu.cn)
 * @brief Definiton of host functions of spin-boson system
 * @version 1.0
 * 
 * @copyright Peking University 2024-2027
 * 
 */

#include "../../../../include/system/spin_boson_system.h"
#include "../../../../include/util/util_simple.h"
#include "../../../../include/util/util_setup.h"

#define _SPIN_BOSON_SYSTEM_ ((struct spin_boson_system*)system)
#define _SPIN_BOSON_SETUP_ ((struct setup_definition*)setup)

void* host_spin_boson_system_allocator() {
    void* system;
    _SAFE_MALLOC_HOST_(system,void,1,sizeof(struct spin_boson_system));
    return system;
}

void host_spin_boson_system_parser(
    char* system_file,
    void* setup,
    void* system,
    int flag_print
) {

    if(flag_print) printf("---------- System phase spin_boson ----------\n");

    // The files are read sequentially.
    FILE* fp;

    // Buffer for reading the file
    char buffer[256];

    // Signal for successfully reading the file
    int signalRead;

    // define the system size
    _SPIN_BOSON_SETUP_->systemSize = sizeof(struct spin_boson_system);

    fp = fopen(system_file, "r");
    if (fp == NULL) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): cannot open the system file\n");
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    signalRead = fscanf(fp, "Number_of_electronic_states = %d\n", &(_SPIN_BOSON_SETUP_->nF));
    if (signalRead != 1) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of electronic states with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_electronic_states                %d\n",_SPIN_BOSON_SETUP_->nF);
    _SPIN_BOSON_SYSTEM_->nF = _SPIN_BOSON_SETUP_->nF;
    
    signalRead = fscanf(fp, "Number_of_nuclear_DOFs = %d\n", &(_SPIN_BOSON_SETUP_->nN));
    if (signalRead != 1) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of nuclear DOFs with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_nuclear_DOFs                     %d\n",_SPIN_BOSON_SETUP_->nN);
    _SPIN_BOSON_SYSTEM_->nN = _SPIN_BOSON_SETUP_->nN;

    _SPIN_BOSON_SETUP_->representationSystem = _REPRESENTATION_DIABATIC;
    if(flag_print) printf("RepresentationSystem                       DIABATIC\n");
    
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->nuclearMass,double,_SPIN_BOSON_SETUP_->nN,sizeof(double));
    for(int nk = 0; nk < _SPIN_BOSON_SETUP_->nN; nk++)
        _SPIN_BOSON_SYSTEM_->nuclearMass[nk] = 1.0;
    if(flag_print) printf("Mass                                       ALL_1.0\n");

    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->systemHamiltonian,dcmplx,_SPIN_BOSON_SETUP_->nF*_SPIN_BOSON_SETUP_->nF,sizeof(dcmplx));
    fscanf(fp, "System_Hamiltonian\n");
    double buffer_real, buffer_imag;
    for(int em = 0; em < _SPIN_BOSON_SETUP_->nF; em++) {
        for(int en = 0; en < _SPIN_BOSON_SETUP_->nF; en++) {
            signalRead = fscanf(fp, "%lf %lf ", &buffer_real, &buffer_imag);
            if (signalRead != 2) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the system Hamiltonian with signalRead %d.\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            _SPIN_BOSON_SYSTEM_->systemHamiltonian[em*_SPIN_BOSON_SETUP_->nF+en] = buffer_real + buffer_imag*I;
        } fscanf(fp, "\n");
    }
    if(flag_print) printf("System_Hamiltonian\n");
    for(int em = 0; em < _SPIN_BOSON_SETUP_->nF; em++) {
        for(int en = 0; en < _SPIN_BOSON_SETUP_->nF; en++) {
            if(flag_print) printf("%+le%+leI ", creal(_SPIN_BOSON_SYSTEM_->systemHamiltonian[em*_SPIN_BOSON_SETUP_->nF+en]), cimag(_SPIN_BOSON_SYSTEM_->systemHamiltonian[em*_SPIN_BOSON_SETUP_->nF+en]));
        } if(flag_print) printf("\n");
    }

    signalRead = fscanf(fp, "Number_of_baths = %d\n", &(_SPIN_BOSON_SYSTEM_->nB));
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of baths with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Number_of_baths                            %d\n",_SPIN_BOSON_SYSTEM_->nB);

    signalRead = fscanf(fp, "Total_number_of_couplings = %d\n", &(_SPIN_BOSON_SYSTEM_->nC));
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of couplings with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Total_number_of_couplings                  %d\n",_SPIN_BOSON_SYSTEM_->nC);

    signalRead = fscanf(fp, "Total_number_of_coupled_sites = %d\n", &(_SPIN_BOSON_SYSTEM_->nS));
    if(signalRead != 1) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of coupled sites with signalRead %d.\n", signalRead);
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    if(flag_print) printf("Total_number_of_coupled_sites              %d\n",_SPIN_BOSON_SYSTEM_->nS);

    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->nNnB,int,_SPIN_BOSON_SYSTEM_->nB,sizeof(int));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->frequencyList,double,_SPIN_BOSON_SETUP_->nN,sizeof(double));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->couplingList,double,_SPIN_BOSON_SETUP_->nN,sizeof(double));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->betaList,double,_SPIN_BOSON_SETUP_->nN,sizeof(double));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->nCnB,int,_SPIN_BOSON_SYSTEM_->nB,sizeof(int));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->couplingIndexList,int,2*_SPIN_BOSON_SYSTEM_->nC,sizeof(int));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->couplingCoefList,dcmplx,_SPIN_BOSON_SYSTEM_->nC,sizeof(dcmplx));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->nSnB,int,_SPIN_BOSON_SYSTEM_->nB,sizeof(int));
    _SAFE_MALLOC_HOST_(_SPIN_BOSON_SYSTEM_->siteIndexList,int,_SPIN_BOSON_SYSTEM_->nS,sizeof(int));

    for(int ibath = 0; ibath < _SPIN_BOSON_SYSTEM_->nB; ibath++) {

        signalRead = fscanf(fp, "Bathtype = %s\n", buffer);
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the bath type with signalRead %d.\n", signalRead);
            if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Bathtype                                   %s\n",buffer);
        
        signalRead = fscanf(fp, "BathNDOF = %d\n", &(_SPIN_BOSON_SYSTEM_->nNnB[ibath]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of nuclear DOFs in the bath with signalRead %d.\n", signalRead);
            if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("BathNDOF                                   %d\n",_SPIN_BOSON_SYSTEM_->nNnB[ibath]);
        if(ibath != 0) {
            _SPIN_BOSON_SYSTEM_->nNnB[ibath] += _SPIN_BOSON_SYSTEM_->nNnB[ibath-1];
        }
        
        double _bufferBeta;
        signalRead = fscanf(fp, "Beta = %lf\n", &_bufferBeta);
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the inverse temperature with signalRead %d\n", signalRead);
            if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Beta                                       %le\n", _bufferBeta);
        for(int nk = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1])); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
            _SPIN_BOSON_SYSTEM_->betaList[nk] = _bufferBeta;
        }

        // construct frequencyList and couplingList
        if(strncmp("ohmic",buffer,5) == 0) {

            double _ohmic_alpha, _ohmic_omegac;
            signalRead = fscanf(fp, "Ohmic_alpha = %lf\n", &_ohmic_alpha);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the ohmic alpha with signalRead %d\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            if(flag_print) printf("Ohmic_alpha                                %le\n", _ohmic_alpha);
            signalRead = fscanf(fp, "Ohmic_omegac = %lf\n", &_ohmic_omegac);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the ohmic omega_c with signalRead %d\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            if(flag_print) printf("Ohmic_omegac                               %le\n", _ohmic_omegac);

            for(int nk = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1])); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
                _SPIN_BOSON_SYSTEM_->frequencyList[nk] = -_ohmic_omegac*log(1.0-(nk- ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]))+1.0)/(1.0+_SPIN_BOSON_SYSTEM_->nNnB[ibath]-((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]))));
                _SPIN_BOSON_SYSTEM_->couplingList[nk] = _SPIN_BOSON_SYSTEM_->frequencyList[nk]*sqrt(_ohmic_alpha*_ohmic_omegac/(1.0+_SPIN_BOSON_SYSTEM_->nNnB[ibath]-((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]))));
            }

        } else if (strncmp("debye",buffer,5) == 0) {

            double _debye_lambda, _debye_omegac;
            signalRead = fscanf(fp, "Debye_lambda = %lf\n", &_debye_lambda);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the debye lambda with signalRead %d\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            if(flag_print) printf("Debye_lambda                               %le\n", _debye_lambda);
            signalRead = fscanf(fp, "Debye_omegac = %lf\n", &_debye_omegac);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the debye omega_c with signalRead %d\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            if(flag_print) printf("Debye_omegac                               %le\n", _debye_omegac);

            for(int nk = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1])); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
                _SPIN_BOSON_SYSTEM_->frequencyList[nk] = _debye_omegac*tan(_PI*0.5*(1.0-(nk-((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]))+1.0)/(1.0+_SPIN_BOSON_SYSTEM_->nNnB[ibath]-((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1])))));
                _SPIN_BOSON_SYSTEM_->couplingList[nk] = _SPIN_BOSON_SYSTEM_->frequencyList[nk]*sqrt(2.0*_debye_lambda/(1.0+_SPIN_BOSON_SYSTEM_->nNnB[ibath]-((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]))));
            }

        } else if (strncmp("diy",buffer,3) == 0) {
            
            signalRead = fscanf(fp, "Frequency_list\n");
            for(int nk = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1])); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
                signalRead = fscanf(fp, "%lf ", &(_SPIN_BOSON_SYSTEM_->frequencyList[nk]));
                if(signalRead != 1) {
                    if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the frequency list with signalRead %d\n", signalRead);
                    if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                    exit(1);
                }
            } fscanf(fp, "\n");
            signalRead = fscanf(fp, "Coupling_list\n");
            for(int nk = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1])); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
                signalRead = fscanf(fp, "%lf ", &(_SPIN_BOSON_SYSTEM_->couplingList[nk]));
                if(signalRead != 1) {
                    if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the coupling list with signalRead %d\n", signalRead);
                    if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                    exit(1);
                }
            } fscanf(fp, "\n");

        } else if (strncmp("cavity",buffer,6) == 0) {

            double cavity_L, cavity_r;
            // /**
            //  * @note the cavity model is defined to be
            //  * H = \sum_{k=1}^F E_k |k><k| + \sum_{k,k'}^F\sum_a^N w_a lmbd_a \mu_{kk'} R_a |k><k'|
            //  * where r and L are predefined parameters (in AiC L = 2.362e5 and r = L/2 = 1.181e5)
            //  * we define c_a = w_a lmbd_a as the coupling strength in the common spin boson models
            //  * and w_a and lmbd_a are defined as follows,
            //  * w_a = a c pi / L, a in [1,N], c = 137.036
            //  * lmbd_a = sqrt(2/eps0/L) sin(a pi r/L), eps0 = 1/4/pi
            //  */
            signalRead = fscanf(fp, "Cavity_L = %lf\n", &cavity_L);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the cavity length with signalRead %d\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            if(flag_print) printf("Cavity_L                                   %le\n", cavity_L);
            signalRead = fscanf(fp, "Cavity_r = %lf\n", &cavity_r);
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the cavity radius with signalRead %d\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            if(flag_print) printf("Cavity_r                                   %le\n", cavity_r);
            
            for(int nk = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1])); nk < _SPIN_BOSON_SYSTEM_->nNnB[ibath]; nk++) {
                _SPIN_BOSON_SYSTEM_->frequencyList[nk] = (nk-((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]))+1.0)*137.036*_PI/cavity_L;
                _SPIN_BOSON_SYSTEM_->couplingList[nk] = _SPIN_BOSON_SYSTEM_->frequencyList[nk]*sqrt(8.0*_PI/cavity_L)*sin((nk-((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nNnB[ibath-1]))+1.0)*_PI*cavity_r/cavity_L);
            }

        } else {
            if(flag_print) printf("[ERROR] spin_boson_parser(): cannot recognize the bath type %s.\n", buffer);
            if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
            exit(1);
        }

        // construct nCnB
        signalRead = fscanf(fp, "Number_of_coupling_elements = %d\n", &(_SPIN_BOSON_SYSTEM_->nCnB[ibath]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of couplings in the bath with signalRead %d.\n", signalRead);
            if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Number_of_coupling_elements                %d\n",_SPIN_BOSON_SYSTEM_->nCnB[ibath]);
        if(ibath != 0) {
            _SPIN_BOSON_SYSTEM_->nCnB[ibath] += _SPIN_BOSON_SYSTEM_->nCnB[ibath-1];
        }

        // construct couplingIndexList
        signalRead = fscanf(fp, "Coupling_elements\n");
        for(int nc = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nCnB[ibath-1])); nc < _SPIN_BOSON_SYSTEM_->nCnB[ibath]; nc++) {
            signalRead = fscanf(fp, "%d %d ", &(_SPIN_BOSON_SYSTEM_->couplingIndexList[2*nc]), &(_SPIN_BOSON_SYSTEM_->couplingIndexList[2*nc+1]));
            if(signalRead != 2) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the coupling index list with signalRead %d.\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        } fscanf(fp, "\n");
        if(flag_print) printf("Coupling_elements\n");
        for(int nc = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nCnB[ibath-1])); nc < _SPIN_BOSON_SYSTEM_->nCnB[ibath]; nc++) {
            if(flag_print) printf("%d %d ", _SPIN_BOSON_SYSTEM_->couplingIndexList[2*nc], _SPIN_BOSON_SYSTEM_->couplingIndexList[2*nc+1]);
        } if(flag_print) printf("\n");

        // construct couplingCoefList
        signalRead = fscanf(fp, "Coupling_coefficients\n");
        for(int nc = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nCnB[ibath-1])); nc < _SPIN_BOSON_SYSTEM_->nCnB[ibath]; nc++) {
            signalRead = fscanf(fp, "%lf %lf ", &buffer_real, &buffer_imag);
            if(signalRead != 2) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the coupling coefficient list with signalRead %d.\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
            _SPIN_BOSON_SYSTEM_->couplingCoefList[nc] = buffer_real + buffer_imag*I;
        } fscanf(fp, "\n");

        // construct nSnB
        signalRead = fscanf(fp, "Number_of_coupled_sites = %d\n", &(_SPIN_BOSON_SYSTEM_->nSnB[ibath]));
        if(signalRead != 1) {
            if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the number of coupled sites in the bath with signalRead %d.\n", signalRead);
            if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
            exit(1);
        }
        if(flag_print) printf("Number_of_coupled_sites                    %d\n",_SPIN_BOSON_SYSTEM_->nSnB[ibath]);
        if(ibath != 0) {
            _SPIN_BOSON_SYSTEM_->nSnB[ibath] += _SPIN_BOSON_SYSTEM_->nSnB[ibath-1];
        }
    
        // construct siteIndexList
        signalRead = fscanf(fp, "Coupled_sites\n");
        for(int ns = ((ibath==0)?(0):(_SPIN_BOSON_SYSTEM_->nSnB[ibath-1])); ns < _SPIN_BOSON_SYSTEM_->nSnB[ibath]; ns++) {
            signalRead = fscanf(fp, "%d ", &(_SPIN_BOSON_SYSTEM_->siteIndexList[ns]));
            if(signalRead != 1) {
                if(flag_print) printf("[ERROR] spin_boson_parser(): cannot read the site index list with signalRead %d.\n", signalRead);
                if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
                exit(1);
            }
        } fscanf(fp, "\n");
    }

    // consistency check: nNnB[nB-1] == nN or the initialization is inconsistent.
    if(_SPIN_BOSON_SYSTEM_->nNnB[_SPIN_BOSON_SYSTEM_->nB-1] != _SPIN_BOSON_SETUP_->nN) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): the number of nuclear DOFs in the bath is not consistent with the total number of nuclear DOFs.\n");
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    // consistency check: nCnB[nB-1] == nC or the initialization is inconsistent.
    if(_SPIN_BOSON_SYSTEM_->nCnB[_SPIN_BOSON_SYSTEM_->nB-1] != _SPIN_BOSON_SYSTEM_->nC) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): the number of coupling elements in the bath is not consistent with the total number of coupling elements.\n");
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }
    
    // consistency check: nSnB[nB-1] == nS or the initialization is inconsistent.
    if(_SPIN_BOSON_SYSTEM_->nSnB[_SPIN_BOSON_SYSTEM_->nB-1] != _SPIN_BOSON_SYSTEM_->nS) {
        if(flag_print) printf("[ERROR] spin_boson_parser(): the number of coupled sites in the bath is not consistent with the total number of coupled sites.\n");
        if(flag_print) printf("[ERROR] spin_boson_parser(): Terminated with exit 1.\n");
        exit(1);
    }

    fclose(fp);
    return;
}

void host_spin_boson_system_deallocator(
    void* system
) {
    _SAFE_FREE(_SPIN_BOSON_SYSTEM_->nuclearMass);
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
    free(_SPIN_BOSON_SYSTEM_); system = NULL;
    return;
}

void host_spin_boson_system_broadcaster(
    void* system_src,
    void* system_dst
) {
    // Nothing is done as in the cache mode on the common heterogeneous platformss there is no operation required on host.
    return;
}

double* host_spin_boson_system_frequency(void* system) {
    return _SPIN_BOSON_SYSTEM_->frequencyList;
}

double* host_spin_boson_system_beta(void* system) {
    return _SPIN_BOSON_SYSTEM_->betaList;
}

double* host_spin_boson_system_mass(void* system) {
    return _SPIN_BOSON_SYSTEM_->nuclearMass;
}
