#pragma once
#include <cstdint>

void evolve_gal(const float &hubble_h, const float &omega_b, const float &omega_m, const int32_t &delayedSNfeedback, const int32_t &localDescID, const int32_t &numProg, const int32_t &snapnumber, const float &ti, const float &tf, const float &dt_deltaTimeInMyr, float &Mvir, float &Mvir_prog, float &Rvir, float &Mgas, float &Mstar, float *igmMetallicity, float &igmDustFraction, float *fracMmetalMer, float *Mmetal, float &Mdust, float &fracMgasMer, float &FS, float &FW, float *SNenergy, const float &photHI_bg, const float &scalefactor, const float &zreion, const float &temp, const float &mu, const int32_t &radfeedback_model);

void correct_Mvir_to_continously_rise(float &Mvir, float &Mvir_prog, float &Rvir);

void get_accreted_and_merged(const float &omega_b, const float &omega_m, const int32_t &numProg, const int32_t &snapnumber, float *igmMetallicity, float &igmDustFraction, float &Mvir, float &Mvir_prog, float &Mgas, float &fracMgasMer, float *Mmetal, float *fracMmetalMer, float &Mdust);

void apply_radFeedback_and_metals(const float &hubble_h, const float &omega_b, const float &omega_m, const int32_t &snapnumber, float &Mvir, float &Mgas, float *Mmetal, float &Mdust, const float &photHI_bg, const float &scalefactor, const float &zreion, const float &temp, const float &mu, const int32_t &radfeedback_model);

float get_corrFactorTimeStep(const float tf, const float ti, const float dt_deltaTimeInMyr, int snap);

void do_starFormation_and_SNfeedback(const float &tf, const float &ti, const float &dt_deltaTimeInMyr, float &Mvir, float &Rvir,float &Mgas, float &fracMgasMer, float &MgasIni, float &Mstar, const float &hubble_h, const float &omega_b, const float &omega_m, const int32_t &snapnumber, const float &scalefactor, const float &temp, const float &mu, const float &zreion, const int32_t &radfeedback_model, const int &delayedSNfeedback, float &FS, float &FW, float *SNenergy);
