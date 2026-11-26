#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <stdint.h>
#include <assert.h>
#include <complex.h>
#include <math.h>

//#include "const.h"
//#include "utils.h"

//#include "dconfObj.h"
//#include "gal_gtree.h"
#include "starformation_SNfeedback.h"

// Graviational constant kpc Msol^-1 (km/s)^2
const float G_grav = 4.30091727e-06;

/*---------------------------------------------------------------------*/
/* SUPERNOVA FEEDBACK                                                  */
/*---------------------------------------------------------------------*/

float calc_SNejection_efficiency(const int delayedSNfeedback, float &FW, float *SNenergy, const int32_t &snapnumber, float &Mvir, float &Rvir, const float &scalefactor, float &fracMgasMer, float &MgasIni, float corrFactorTimeStep){
  // circular velocity in km/s
  float vc = sqrt(G_grav * Mvir / (Rvir * scalefactor));

  //   printf("Mvir = %e\t rvir = %e\t vc = %e\n", thisGal->Mvir, thisGal->Rvir, vc);
  float fw = FW / (1. + (corrFactorTimeStep - 1.) * fracMgasMer);
  float SNejection_efficiency = 0.;
  float Mgas = MgasIni;

  if(delayedSNfeedback == 1){
    float SNenergyPast = calc_SNenergy_past(snapnumber, SNenergy);
    float factorSNenergyPast = 0.;

    if(Mgas > 0.){
      factorSNenergyPast = 1. - fw * SNenergyPast / (Mgas * vc * vc);
    }
    
    float SNenergyCurrent = get_SNenergy_current(snapnumber, SNenergy);
    float factorSNenergyCurrent = vc * vc / (vc * vc + fw * SNenergyCurrent);
    
    SNejection_efficiency = factorSNenergyCurrent * fmax(0., factorSNenergyPast);
  }
  else {
    // Fixed Circular velocity in km/s
    float vs = 611.;
    SNejection_efficiency = vc * vc / (vc * vc + fw * vs * vs);
  }
  
  return SNejection_efficiency;
}


float calc_remaining_gasfraction(const int delayedSNfeedback, float &FW, float *SNenergy, const int32_t &snapnumber, float &Mvir, float &Rvir, const float &scalefactor, float &fracMgasMer, float &MgasIni, float corrFactorTimeStep, float &fej, float &feff){
  // Circular velocity in km/s
  float vc = sqrt(G_grav * Mvir / (Rvir * scalefactor));

  float fw = FW / (1. + (corrFactorTimeStep - 1.) * fracMgasMer);
  float remainingGasfraction = 0.;
  
  if(delayedSNfeedback == 1){
    float SNenergyCurrent = get_SNenergy_current(snapnumber, SNenergy);
    remainingGasfraction = (fej - feff) * (vc * vc + fw * SNenergyCurrent) / (vc * vc * (1. - feff));
  }
  else{
    remainingGasfraction = feff * (1. - fej) / (fej * (1. - feff));
  }
  
  return remainingGasfraction;
}

float get_SNenergy_current(const int &snapnumber, float *SNenergy){
  float result = 0.;
  int snap = snapnumber;

  if(snap > 0){
    result = SNenergy[snap*(snap-1)/2 + snap - 1];
  }

  return result;
}

float calc_SNenergy_past(const int &snapnumber, float *SNenergy){
  //NOTE: SNenergy is a pre-computed tables.
  float result = 0.;
  int snap = snapnumber;
  //TODO: we provably need to change this. Currently, it seems it's accessing the memory of the SFR of the same halos in the previous snapshots, but in this implementation, we cannot do this. Consider passing the comulative stellar mass formed in the previous snapshots as an argument to this function and evolve_gal.
  //TODO: see Equation (8) in paper I https://arxiv.org/pdf/2004.08401
  for(int prevSnap=1; prevSnap<snap; prevSnap++){
    // TODO: result += SNenergy[snap*(snap-1)/2 + prevSnap - 1]; * thisGal->stellarmasshistory[prevSnap]; //TODO: here should be newMstar (in prevSnap)
    result = +SNenergy[snap*(snap-1)/2 + prevSnap - 1];
  }
  
  return result;
}

//float *get_SNenergy_delayed(dconfObj_t simParam)
