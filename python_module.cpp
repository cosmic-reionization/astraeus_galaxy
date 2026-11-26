#include <cstdint>
//#include <cstddef>

#include "evol_gal.h"
#include "radiative_feedback.h"

#include <Python.h>
#include <numpy/arrayobject.h>

void evolve_gal(const float &hubble_h, const float &omega_b, const float &omega_m, const int &delayedSNfeedback, const int32_t &localDescID, const int32_t &numProg, const int32_t &snapnumber, const float &ti, const float &tf, const float &dt_deltaTimeInMyr, float &Mvir, float &Mvir_prog, float &Rvir, float &Mgas, float &Mstar, float *igmMetallicity, float &igmDustFraction, float *fracMmetalMer, float *Mmetal, float &Mdust, float &fracMgasMer, float &FS, float &FW, float *SNenergy, const float &photHI_bg, const float &scalefactor, const float &zreion, const float &temp, const float &mu, const int32_t &radfeedback_model);

extern "C" {
    static PyObject *astraeus_evolve_gal(PyObject *self, PyObject *args){
    float hubble_h;
    float omega_b;
    float omega_m;
    int32_t delayedSNfeedback;
    int32_t localDescID;
    int32_t numProg;
    int32_t snapnumber;
    float ti;
    float tf;
    float dt_deltaTimeInMyr;
    float Mvir;
    float Mvir_prog;
    float Rvir;
    float Mgas;
    float Mstar;
    PyArrayObject *igmMetallicity;  // 3-dim array
    float igmDustFraction;
    PyArrayObject *fracMmetalMer;     // 3-dim array
    PyArrayObject *Mmetal;          // 3-dim array
    float Mdust;
    float fracMgasMer;
    float FS;
    float FW;
    PyArrayObject *SNenergy;          // 3-dim array
    float photHI_bg;
    float scalefactor;
    float zreion;
    float temp;
    float mu;
    int32_t radfeedback_model;

    if (!PyArg_ParseTuple(args, "fffiiiiffffffffOfOOffffOffffi", &hubble_h, &omega_b, &omega_m, &delayedSNfeedback, &localDescID, &numProg, &snapnumber, &ti, &tf, &dt_deltaTimeInMyr, &Mvir, &Mvir_prog, &Rvir, &Mgas, &Mstar, &igmMetallicity, &igmDustFraction, &fracMmetalMer, &Mmetal, &Mdust, &fracMgasMer, &FS, &FW, &SNenergy, &photHI_bg, &scalefactor, &zreion, &temp, &mu, &radfeedback_model))
        return NULL;

    // Error checking
    // TODO: consider adding some error checking

    // Get Array data
    float *igmMetallicity_data = (float *)PyArray_DATA(igmMetallicity);
    float *fracMmetalMer_data = (float *)PyArray_DATA(fracMmetalMer);
    float *Mmetal_data = (float *)PyArray_DATA(Mmetal);
    float *SNenergy_data = (float *)PyArray_DATA(SNenergy);
    
    evolve_gal(hubble_h, omega_b, omega_m, delayedSNfeedback, localDescID, numProg, snapnumber, ti, tf, dt_deltaTimeInMyr, Mvir, Mvir_prog, Rvir, Mgas, Mstar, igmMetallicity_data, igmDustFraction, fracMmetalMer_data, Mmetal_data, Mdust, fracMgasMer, FS, FW, SNenergy_data, photHI_bg, scalefactor, zreion, temp, mu, radfeedback_model);

    Py_RETURN_NONE;
    }

    static PyMethodDef astraeus_methods[] = {
        {"evolve_gal", astraeus_evolve_gal, METH_VARARGS, "Evolve one galaxy."},
        {NULL, NULL, 0, NULL} // Sentinel
    };

    static PyModuleDef astraeus_module = {
        PyModuleDef_HEAD_INIT,                  
        "astraeus",                                     // name of the module (this need to match the name TARGET in the Makefile)
        "Galaxy evolution functions from Astraeus.",    // module documentation
        -1,                                             // size of per-interpreter state of the module, or -1 if the module keeps state in global variables (no return value)
        astraeus_methods
    };

    PyMODINIT_FUNC PyInit_astraeus(void){
        import_array();
        return PyModule_Create(&astraeus_module);   // import module
    }
}
