/* *****************************************************************************
Copyright (c) 2015-2017, The Regents of the University of California (Regents).
All rights reserved.

Redistribution and use in source and binary forms, with or without 
modification, are permitted provided that the following conditions are met:

1. Redistributions of source code must retain the above copyright notice, this
   list of conditions and the following disclaimer.
2. Redistributions in binary form must reproduce the above copyright notice,
   this list of conditions and the following disclaimer in the documentation
   and/or other materials provided with the distribution.

THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS" AND
ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE IMPLIED
WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE ARE
DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT OWNER OR CONTRIBUTORS BE LIABLE FOR
ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES
(INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES;
LOSS OF USE, DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND
ON ANY THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
(INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.

The views and conclusions contained in the software and documentation are those
of the authors and should not be interpreted as representing official policies,
either expressed or implied, of the FreeBSD Project.

REGENTS SPECIFICALLY DISCLAIMS ANY WARRANTIES, INCLUDING, BUT NOT LIMITED TO, 
THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE.
THE SOFTWARE AND ACCOMPANYING DOCUMENTATION, IF ANY, PROVIDED HEREUNDER IS 
PROVIDED "AS IS". REGENTS HAS NO OBLIGATION TO PROVIDE MAINTENANCE, SUPPORT, 
UPDATES, ENHANCEMENTS, OR MODIFICATIONS.

*************************************************************************** */


// Written: Minjie

// Description: This file contains the class definition for Python Module
// PythonModule implements a DL_Interpreter for the python language
//

#include "PythonModule.h"
#include "PythonStream.h"
#include <OPS_Globals.h>
#include <cstring>
#include <cctype>

// Ladruno Patch 9: this translation unit is compiled once per Python target.
// The sequential target imports as `opensees`; the parallel shim translation
// units (PythonMPIModule.cpp / PythonSPModule.cpp) pre-#define these before
// #include "PythonModule.cpp" so the same source emits `openseesmp` /
// `openseessp` with distinct PyInit_* symbols. Defaults keep the sequential
// build byte-identical.
#ifndef OPS_PY_MODULE_NAME
#define OPS_PY_MODULE_NAME "opensees"
#endif
#ifndef OPS_PY_INIT_FUNC
#define OPS_PY_INIT_FUNC PyInit_opensees
#endif

// define opserr
static PythonStream sserr;
OPS_Stream *opserrPtr = &sserr;


PythonModule::PythonModule()
        : wrapper(), cmds(this) {
    // does nothing
}

PythonModule::~PythonModule() {
    // does nothing
}

int
PythonModule::run() {
    return 0;
}

int
PythonModule::addCommand(const char *, Command &) {
    return -1;
}

int
PythonModule::removeCommand(const char *) {
    return -1;
}

const char *PythonModule::trimSpaces(PyObject *o) {
  Py_ssize_t size = 0;
  const char *s = PyUnicode_AsUTF8AndSize(o, &size);

  // empty string
  if (size == 0) {
    return s;
  }

  // find first char that is not space
  Py_ssize_t firstLoc = 0;
  for (Py_ssize_t i = 0; i < size; ++i) {
    if (isspace(s[i])) {
      firstLoc = i + 1;
    } else {
      break;
    }
  }

  // find last char that is not space
  Py_ssize_t lastLoc = size - 1;
  for (Py_ssize_t i = size - 1; i >= 0; --i) {
    if (isspace(s[i])) {
      lastLoc = i - 1;
    } else {
      break;
    }
  }

  // new Py Object
  PyObject *newo = 0;

  // all spaces: make an empty string
  if (firstLoc == size || lastLoc < 0) {
    newo = PyUnicode_FromString("");
  }

  // get substring
  else if (firstLoc > 0 || lastLoc < size - 1) {
    newo = PyUnicode_Substring(o, firstLoc, lastLoc + 1);
  }

  // get string
  if (newo == 0) {
    return s;
  }

  const char* news = PyUnicode_AsUTF8(newo);
  Py_DECREF(newo);
  return news;
}

int
PythonModule::getNumRemainingInputArgs(void) {
    return wrapper.getNumberArgs() - wrapper.getCurrentArg();
}

int
PythonModule::getInt(int *data, int numArgs) {
    if ((wrapper.getNumberArgs() - wrapper.getCurrentArg()) < numArgs) {
        return -1;
    }

    for (int i = 0; i < numArgs; i++) {
        PyObject *o = PyTuple_GetItem(wrapper.getCurrentArgv(), wrapper.getCurrentArg());
        wrapper.incrCurrentArg();
        if (PyLong_Check(o) || PyFloat_Check(o) || PyBool_Check(o)) {
            PyErr_Clear();
            data[i] = PyLong_AsLong(o);
            if (PyErr_Occurred()) {
                return -1;
            }
        } else {
            return -1;
        }
    }

    return 0;
}

int
PythonModule::getDouble(double *data, int numArgs) {
    if ((wrapper.getNumberArgs() - wrapper.getCurrentArg()) < numArgs) {
        return -1;
    }

    for (int i = 0; i < numArgs; i++) {
        PyObject *o = PyTuple_GetItem(wrapper.getCurrentArgv(), wrapper.getCurrentArg());
        wrapper.incrCurrentArg();
        if (PyLong_Check(o) || PyFloat_Check(o) || PyBool_Check(o)) {
            PyErr_Clear();
            data[i] = PyFloat_AsDouble(o);
            if (PyErr_Occurred()) {
                return -1;
            }
        } else {
            return -1;
        }
    }

    return 0;
}

int PythonModule::getDoubleList(int* size, Vector* data)
{
    if (wrapper.getCurrentArg() >= wrapper.getNumberArgs()) {
        return -1;
    }

    PyObject* o = PyTuple_GetItem(wrapper.getCurrentArgv(), wrapper.getCurrentArg());
    wrapper.incrCurrentArg();

    if (PyList_Check(o)) {
        *size = PyList_Size(o);
        data->resize(*size);
        for (int i = 0; i < *size; i++) {
            PyErr_Clear();
            PyObject* item = PyList_GetItem(o, i);
            if (!(PyLong_Check(item) || PyFloat_Check(item) || PyBool_Check(item))) {
                opserr << "PythonModule::getDoubleList error: item " << i << " in list is not a float (or int or bool)\n";
                return -1;
            }
            (*data)(i) = PyFloat_AsDouble(item);
            if (PyErr_Occurred()) {
                return -1;
            }
        }
    }
    else if (PyTuple_Check(o)) {
        *size = PyTuple_Size(o);
        data->resize(*size);
        for (int i = 0; i < *size; i++) {
            PyErr_Clear();
            PyObject* item = PyTuple_GetItem(o, i);
            if (!(PyLong_Check(item) || PyFloat_Check(item) || PyBool_Check(item))) {
                opserr << "PythonModule::getDoubleList error: item " << i << " in tuple is not a float (or int or bool)\n";
                return -1;
            }
            (*data)(i) = PyFloat_AsDouble(item);
            if (PyErr_Occurred()) {
                return -1;
            }
        }
    }
    else {
      // Removing this error message for Path series list inputs -- MHS
      //opserr << "PythonModule::getDoubleList error: input is neither a list nor a tuple\n";
        return -1;
    }

    return 0;
}

const char *
PythonModule::getString() {
    if (wrapper.getCurrentArg() >= wrapper.getNumberArgs()) {
        return 0;
    }

    PyObject *o = PyTuple_GetItem(wrapper.getCurrentArgv(), wrapper.getCurrentArg());
    wrapper.incrCurrentArg();
#if PY_MAJOR_VERSION >= 3
    if (!PyUnicode_Check(o)) {
        return 0;
    }

    // PyObject* space = PyUnicode_FromString(" ");
    // PyObject* empty = PyUnicode_FromString("");
    // PyObject* newo = PyUnicode_Replace(o, space, empty, -1);
    const char* res = trimSpaces(o);
    // Py_DECREF(newo);
    // Py_DECREF(space);
    // Py_DECREF(empty);

    return res;
#else
    if (!PyString_Check(o)) {
        return 0;
    }

    return PyString_AS_STRING(o);
#endif
}

const char *PythonModule::getStringFromAll(char* buffer, int len) {
    if (wrapper.getCurrentArg() >= wrapper.getNumberArgs()) {
        return 0;
    }

    PyObject *o =
        PyTuple_GetItem(wrapper.getCurrentArgv(), wrapper.getCurrentArg());
    wrapper.incrCurrentArg();

    // check if int
    if (PyLong_Check(o) || PyBool_Check(o)) {
        PyErr_Clear();
        int data = PyLong_AsLong(o);
        if (PyErr_Occurred()) {
            return 0;
        }
        snprintf(buffer, len, "%d", data);
        return buffer;
    }
    // check if double
    else if (PyFloat_Check(o)) {
        PyErr_Clear();
        double data = PyFloat_AsDouble(o);
        if (PyErr_Occurred()) {
            return 0;
        }
        snprintf(buffer, len, "%.20f", data);
        return buffer;
    }

#if PY_MAJOR_VERSION >= 3
    if (!PyUnicode_Check(o)) {
        return 0;
    }

    // PyObject *space = PyUnicode_FromString(" ");
    // PyObject *empty = PyUnicode_FromString("");
    // PyObject *newo = PyUnicode_Replace(o, space, empty, -1);
    const char* res = trimSpaces(o);
    // Py_DECREF(newo);
    // Py_DECREF(space);
    // Py_DECREF(empty);

    int lenres = int(strlen(res)) + 1;
    if (lenres > len) {
        lenres = len;
    }

    strncpy(buffer, res, lenres);

    return buffer;
#else
    if (!PyString_Check(o)) {
        return 0;
    }

    return PyString_AS_STRING(o);
#endif
}

void*
PythonModule::getVoidPtr()
{
    if (wrapper.getCurrentArg() >= wrapper.getNumberArgs()) {
        return nullptr;
    }
    PyObject *obj =
        PyTuple_GetItem(wrapper.getCurrentArgv(), wrapper.getCurrentArg());
    wrapper.incrCurrentArg();
    return static_cast<void*>(obj);
}

int
PythonModule::getStringCopy(char **stringPtr) {
    return -1;
}

int 
PythonModule::evalDoubleStringExpression(const char* theExpression, double& current_val)
{
    if (theExpression == 0) {
        opserr << "OPS_EvalDoubleStringExpression Error: Expression not set\n";
        return -1;
    }

    // run the string and get results
    PyObject* py_main = PyImport_AddModule("__main__");
    if (py_main == NULL) {
        opserr << "OPS_EvalDoubleStringExpression Error: cannot add module  __main__\n";
        return -1;
    }
    PyObject* py_dict = PyModule_GetDict(py_main);
    if (py_main == NULL) {
        opserr << "OPS_EvalDoubleStringExpression Error: cannot get dict of module __main__\n";
        return -1;
    }
    PyObject* PyRes = PyRun_String(theExpression, Py_eval_input, py_dict, py_dict);

    if (PyRes == NULL) {
        opserr << "OPS_EvalDoubleStringExpression Error: failed to evaluate expression\n";
        return -1;
    }

    // get results
    if (!(PyLong_Check(PyRes) || PyFloat_Check(PyRes) || PyBool_Check(PyRes))) {
        opserr << "OPS_EvalDoubleStringExpression Error: the expression must return a float (or int or bool)\n";
        return -1;
    }
    current_val = PyFloat_AsDouble(PyRes);

    // done
    return 0;
}

void
PythonModule::resetInput(int cArg) {
    wrapper.resetCommandLine(cArg);
}

int
PythonModule::setInt(int *data, int numArgs, bool scalar) {
    wrapper.setOutputs(data, numArgs, scalar);

    return 0;
}

int PythonModule::setInt(std::vector<std::vector<int>> &data) {
    wrapper.setOutputs(data);
    return 0;
}

int PythonModule::setInt(std::map<const char*, int>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int PythonModule::setInt(std::map<const char*, std::vector<int>>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int
PythonModule::setDouble(double *data, int numArgs, bool scalar) {
    wrapper.setOutputs(data, numArgs, scalar);

    return 0;
}

int PythonModule::setDouble(std::vector<std::vector<double>> &data) {
    wrapper.setOutputs(data);
    return 0;
}

int PythonModule::setDouble(std::map<const char*, double>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int PythonModule::setDouble(std::map<const char*, std::vector<double>>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int
PythonModule::setString(const char *str) {
    wrapper.setOutputs(str);

    return 0;
}

int
PythonModule::setString(std::vector<const char*>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int
PythonModule::setString(std::vector<std::vector<const char*>>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int PythonModule::setString(std::map<const char*, const char*>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int PythonModule::setString(std::map<const char*, std::vector<const char*>>& data) {
    wrapper.setOutputs(data);
    return 0;
}

int PythonModule::setGenericDict(GenericDict& data) {
    wrapper.setGenericDictOutput(data);
    return 0;
}

int
PythonModule::runCommand(const char *cmd) {
    return PyRun_SimpleString(cmd);
}

static PythonModule *module = 0;

PyMethodDef *getmethodsFunc() {
    module = new PythonModule;
    PythonWrapper *wrapper = module->getWrapper();
    wrapper->addOpenSeesCommands();

    return wrapper->getMethods();
}

void cleanupFunc() {
    // Ladruno: null-safe + idempotent. Py_AtExit may invoke this after a
    // prior invocation already freed `module` (see LEDGER_quirks.md,
    // "re-import ... crashes Python AT SHUTDOWN"); the old code deref'd the
    // dangling pointer before its own null check.
    if (module != 0) {
        module->getCmds().wipe();
        delete module;
        module = 0;
    }
}

struct module_state {
    PyObject *error;
};

#if PY_MAJOR_VERSION >= 3
#define GETSTATE(m) ((struct module_state*)PyModule_GetState(m))
#else
#define GETSTATE(m) (&_state)
static struct module_state _state;
#endif

// static PyObject *
// error_out(PyObject *m)
// {
//     struct module_state *st = GETSTATE(m);
//     PyErr_SetString(st->error, "something bad happened");
//
//     return NULL;
// }

#if PY_MAJOR_VERSION >= 3

static int opensees_traverse(PyObject *m, visitproc visit, void *arg) {
    Py_VISIT(GETSTATE(m)->error);

    return 0;
}

static int opensees_clear(PyObject *m) {
    Py_CLEAR(GETSTATE(m)->error);

    return 0;
}

static struct PyModuleDef moduledef = {
        PyModuleDef_HEAD_INIT,
        OPS_PY_MODULE_NAME,
        NULL,
        sizeof(struct module_state),
        getmethodsFunc(),
        NULL,
        opensees_traverse,
        opensees_clear,
        NULL
};

#define INITERROR return NULL

PyMODINIT_FUNC
OPS_PY_INIT_FUNC(void)

#else
#define INITERROR return

//void
PyMODINIT_FUNC
initopensees(void)
#endif
{
#if PY_MAJOR_VERSION >= 3
    PyObject *pymodule = PyModule_Create(&moduledef);
#else
    PyObject *pymodule = Py_InitModule(OPS_PY_MODULE_NAME, getmethodsFunc());
#endif

    if (pymodule == NULL)
        INITERROR;

    // Ladruno banner. Suppress with LADRUNO_OPENSEES_QUIET=1.
    if (getenv("LADRUNO_OPENSEES_QUIET") == nullptr) {
        static const char *ladrunoBanner =
            "\n"
            " ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄\n"
            "███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███\n"
            "███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███\n"
            "███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███\n"
            "███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███\n"
            "███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███\n"
            "███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███\n"
            "█████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀\n"
            "▀                                   ███    ███\n"
            "\n";
        PySys_FormatStdout("%s", ladrunoBanner);
#ifdef OPENSEES_VERSION
        PySys_FormatStdout("Ladruno OpenSees build: %s\n", OPENSEES_VERSION);
#endif
        // Ladruno feature list. Auto-generated between FEATURES-START/END by
        // Ladruno_scripts/patch_banner.py from Ladruno_scripts/banner_features.txt.
        // Edit that .txt then re-run the script — do not hand-edit between markers.
        // FEATURES-START
        static const char *kFeatures =
"      Ladruno fork — active features:\n"
"        • OpenSeesPyMP — import openseesmp (MPI-parallel Python)\n"
"        • EnergyBalance recorder — per-region energy channels (-v2, MPI)\n"
"        • ExplicitBathe — Noh-Bathe explicit (-lnvd damping, -sms scaling)\n"
"        • CentralDifferenceLadruno — robust explicit central difference\n"
"        • CentralDifferenceSMS — selective mass scaling (explicit)\n"
"        • CentralDifferenceSMSConsistent — Olovsson mass scaling (explicit)\n"
"        • HRZ mass-conserving lumping (-lump hrz) for dt_cr\n"
"        • Queryable critical time step (dt_cr)\n"
"        • BezierTri6 — quadratic Bezier triangle (Kadapa 2018)\n"
"        • BezierTet10 — quadratic Bezier tetrahedron (Kadapa 2018)\n"
"        • LadrunoBrick — unified hex (std/bbar/uri/ssp/eas + hourglass)\n"
"        • LadrunoBrick20 — 20-node quadratic hex (std/uri/HRZ lumping)\n"
"        • LadrunoQuad/CST/LST/CSTPair — 2D continuum (std/bbar/ssp/eas)\n"
"        • Solid -geom methods — linear/corot/finite (F-bar)/hypo (UL rate)\n"
"        • LadrunoJ2 — iso + Chaboche AF kinematic J2\n"
"        • LadrunoJ2Finite — finite-strain J2, co-rotating backstress\n"
"        • LadrunoUniaxialJ2 — uniaxial Chaboche AF J2 fiber/truss\n"
"        • StagedDefGrad/InitDefGrad — stress-free staged activation (finite)\n"
"        • StagedStrain — stress-free staged activation (small-strain)\n"
"        • Lemaitre ductile damage (-damage lemaitre, +lch, +IMPL-EX)\n"
"        • LadrunoIMKBeam — concentrated-plasticity IMK beam hinges\n"
"        • LadrunoDispBeamColumn — regularized disp beam + cohesive hinges\n"
"        • LadrunoForceBeamColumn — regularized force beam + cohesive hinges\n"
"        • LadrunoRebarBuckling — rebar buckling wrapper (cyclic)\n"
"        • LadrunoRCConcrete — RC plastic-damage + MCFT softening (shell)\n"
"        • LadrunoRCFiniteStrain — finite-strain (Hencky) RC plastic-damage\n"
"        • LadrunoConcrete3D — CDPM2-grade solid concrete (Menetrey-Willam)\n"
"        • LadrunoBondSlip — 1D bond-slip tau-s (CEB-FIP MC2010)\n"
"        • LadrunoCohesiveHinge — cohesive moment-rotation hinge (Gf)\n"
"        • LadrunoCohesiveHingeBiaxial — coupled Mz-My cohesive hinge\n"
"        • LadrunoEmbeddedRebar — rebar in non-matching mesh (bond/AL)\n"
"        • LadrunoEmbeddedNode — node-to-host embed tie (implicit+explicit)\n"
"        • LadrunoDistributingCoupling — RBE3 distributing coupling\n"
"        • LadrunoKinematicCoupling — RBE2 rigid kinematic coupling\n"
"        • LadrunoArcLength — adaptive arc-length radius (Ramm)\n"
"        • LadrunoDynamicRelaxation — quasi-static dynamic relaxation\n"
"        • LadrunoIndirectControl — indirect/CMOD control (snap-back)\n"
"        • LadrunoHHT — sensitivity/DDM HHT\n"
"        • LadrunoGeneralizedAlpha — sensitivity/DDM generalized-alpha\n"
"        • LadrunoStabilizedUnbalance — true-equilibrium test (-stabilize)\n"
"        • LadrunoProjection — explicit constraint projection (equalDOF+)\n"
"        • LadrunoTie — non-conforming mesh ties (collocation + mortar)\n"
"        • LadrunoContact — NTS + mortar/ALM contact, friction, 2D + 3D\n"
"        • contact + zeroLength on ndf >= 3 nodes (u-p pressure DOF as passenger)\n"
"        • stressesPlaneStrain — exact sigma_zz response (plane strain)\n"
"        • Ladruno — modular HDF5 .ladruno recorder\n"
"        • Ladruno recorder — fail-loud HDF5, eigen-after-wipe, MP rank probe (WP-163)\n"
"        • Ladruno recorder — -flush / -compress, 1 MiB chunks, in-place envelopes (WP-164)\n"
"        • Ladruno recorder — topology-keyed stages, persistent energy, RUN_ID (WP-165)\n"
"        • Ladruno recorder — SWMR writes, survives a hard kill (WP-233)\n"
"        • Ladruno recorder — off-thread chunk compression, threaded reactions (WP-251)\n"
"        • LadrunoMonitor — live SWMR-HDF5 analysis monitor\n"
"        • LadrunoRigidBody — 6-DOF rigid body (finite-rotation slaving)\n"
"        • LadrunoSolidShell — 8-node ANS/EAS solid-shell\n"
"        • LadrunoComplexEigen — complex/state-space modal (QZ pencil)\n"
"        • FeastEigen — band-targeted eigensolver (eigen -feast)\n"
"        • LadrunoModalResponse — exact PWL modal-superposition transient\n"
"        • Modal combination — SRSS/CQC/ABS/TenPercent response spectrum\n"
"        • Modal frequency domain — FRF sweep, steady-state, random PSD\n"
"        • residualModes — missing-mass static-correction pseudo-modes\n"
"        • ritzVectors — load-dependent Ritz vectors as the mode set\n"
"        • modalProperties -print tags residual / Ritz modes (R / Z)\n"
"        • responseSpectrumPerMode — per-mode RSA reactions and resultants in one call\n"
"        • LadrunoUP — Biot u-p saturated-porous element family\n"
"        • LadrunoPorousOverlay — staggered u-p overlay pattern\n"
"        • system Pardiso — threaded MKL sparse-direct (reuse, -krylov, -stats)\n"
"        • system Mumps — distributed MUMPS (-BLR, -stats, half-storage)\n"
"        • MohrCoulombTensionCutoff — MC + Rankine composite (ASDPlastic)\n"
"        • LadrunoSANISAND — -implex, p_r/p_min, -maxSubsteps, psi/yieldDistance\n"
"        • LadrunoLoadControl — -tangentPredictor for prescribed-disp paths\n"
"        • LadrunoShellModifier — ETABS-style shell stiffness modifiers\n"
"        • LadrunoNDFiber — shear-profile NDFiber section (Model C parabola) + LadrunoUniaxialFiber bars\n"
"        • LadrunoMCFTStrip — Model C MCFT strip fibre (one transverse unknown, smeared ties) + LadrunoMCFTSteel bars\n"
"        • ASDPlasticMaterial3D — fail-loud, parser, Voigt+apex (ADR-94)\n"
"        • ASDPlasticMaterial3D — Closest_Point return map (opt-in, ADR-97)\n"
"        • IMPL-EX commit-time refusal latch — no silent partial commits\n"
"        • ladrunoThreads — OpenMP element state-determination loop (opt-in)\n"
"        • LadrunoSANISAND — -pRe elastic-only stiffness floor (ADR-93 II.1)\n"
"        • LadrunoSANISAND — -flipAlphaIn init default (thread-count-proof flip)\n"
"        • LadrunoSANISAND — -cppmOnFail refuse / -cppmTangent fixed / -meFallback cppm (WP-130)\n"
"        • LadrunoSANISAND — IntScheme 129 SAS-ME (alpha-aware error, refuses, no force-accept)\n"
"        • LadrunoSANISAND — SAS-ME -sasHFloor / -sasReseatHyst / -sasSoftCap (WP-151 R1)\n"
"        • LadrunoSANISAND — SAS-ME -sasTensionCutoff (separation at p' ~ 0, WP-152)\n"
"        • system Pardiso — -deterministic / -cbwr (MKL CNR, reproducible)\n"
"        • relativeMassDamping: Rayleigh mass term relative to a v_ref(t)\n"
"        • LadrunoMembrane — polygonal tributary & FEA load-transfer membrane\n"
"        • LadrunoMembrane — exact all-node diaphragm, -f11/-f22/-f12, membrane forces (WP-204)\n"
"        • LadrunoCPML — 2D/3D CFS-PML absorber (9 shapes, box/plane, Biot -up)\n"
"        • LadrunoHS/HSSmall — Hardening Soil + HSsmall (mc/mn Lode, WP-210)\n"
"        • mpm — explicit MPM engine: uGIMP, MUSL PIC/FLIP, frictional walls (WP-232)\n"
"        • mpm — implicit / quasi-static MPM (mode A): LadrunoMPMPoint particle elements (WP-232f)\n"
"        • mpm — quadratic / cubic B-spline bases, images on roller faces, MMS orders (WP-232i)\n"
"        • mpm — anti-locking: cell-centre F-bar on the step increment, modes F and A (WP-232j)\n"
"        • mpm — soil particles: LadrunoSANISAND and LadrunoHS, one stage walk in both modes (WP-232k)\n"
"        • mpm — two-phase saturated u-p particles: route E (mode A) and route S (mode F) (WP-232l)\n"
"        • mpm — mode F on ladrunoThreads, bit-identical to 1 thread; soil models thread the transfer loops (WP-253)\n"
"        • mpm — multi-body frictional contact, multi-velocity grid, mode F (mpm contact, WP-232m)\n"
"        • mpm — mode-F database restart: particle materials, contact rows and tallies in the pack (WP-301)\n"
"        • testNDMaterial — nD material tester: views, mixed strain/stress control, explicit commit (WP-248)\n"
"        • LadrunoDual — dual tangents & DDM: J2, C3D, UP, hinges (WP-262..267)\n"
"        • LadrunoRCConcrete -dualTangent — exact crack-model tangent (WP-263)\n"
"        • LadrunoHS -cornerSens dual; exact HSsmall reversal tangent (WP-268)\n"
"        • -corotTangent consistent — exact corotational solid tangent (WP-269)\n"
"        • contact -mortar -geomtan — consistent mortar normal tangent (WP-270)\n"
"        • LadrunoUP DDM — perm, biotAlpha, poro, Kf, Ks sensitivities (WP-271)\n"
"        • LadrunoSANISAND -dualTangent — exact ME tangent, 3|Ce| cap (WP-272)\n"
"        • LadrunoDual — cheaper dual tangents, same numbers (WP-273)\n"
"        • setParameter exactTangent/contactTangent — runtime switch (WP-274)\n"
"        • LadrunoUP — transient guard: p-row rate block in the tangent (WP-275)\n"
"        • -corotTangent lever — rotational lever, LadrunoUP default (WP-276)\n"
"        • LadrunoSANISAND — dual tangent by default, safe first step (WP-278)\n"
"        • LadrunoSANISAND — lazy dual tangent, computed only when read (WP-279/280)\n"
"        • ladrunoActivate — element birth/death, sparsity kept, Pardiso reuse (WP-296)\n"
"\n";
        // FEATURES-END
        PySys_FormatStdout("%s\n", kFeatures);
        PySys_FormatStdout("Suppress this banner with LADRUNO_OPENSEES_QUIET=1\n\n");
    }

    struct module_state *st = GETSTATE(pymodule);

    // add OpenSeesError
    st->error = PyErr_NewExceptionWithDoc(OPS_PY_MODULE_NAME ".OpenSeesError", "Internal OpenSees errors.", NULL, NULL);
    if (st->error == NULL) {
        Py_DECREF(pymodule);
        INITERROR;
    }
    Py_INCREF(st->error);
    PyModule_AddObject(pymodule, "OpenSeesError", st->error);

    // add OpenSeesParameter dict
    auto *par = PyDict_New();
    if (par == NULL) {
      INITERROR;
    }
    if (PyModule_AddObject(pymodule, "OpenSeesParameter", par) < 0) {
        Py_DECREF(par);
        INITERROR;
    }

    sserr.setError(st->error);

    // Ladruno: m_size > 0 makes CPython RE-RUN this init when the module is
    // re-imported after a sys.modules.pop of the same DLL; an unconditional
    // Py_AtExit here then registers cleanupFunc twice and the second call at
    // Py_FinalizeEx wipes a dangling PythonModule* (0xC0000005/0xC0000409).
    static bool cleanupRegistered = false;
    if (!cleanupRegistered) {
        Py_AtExit(cleanupFunc);
        cleanupRegistered = true;
    }

#if PY_MAJOR_VERSION >= 3
    return pymodule;
#endif
}
