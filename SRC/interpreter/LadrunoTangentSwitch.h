// LADRUNO-HEADER-START
// ==========================================================================
//
//   ▄█          ▄████████ ████████▄     ▄████████ ███    █▄  ███▄▄▄▄    ▄██████▄
//  ███         ███    ███ ███   ▀███   ███    ███ ███    ███ ███▀▀▀██▄ ███    ███
//  ███         ███    ███ ███    ███   ███    ███ ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███  ▄███▄▄▄▄██▀ ███    ███ ███   ███ ███    ███
//  ███       ▀███████████ ███    ███ ▀▀███▀▀▀▀▀   ███    ███ ███   ███ ███    ███
//  ███         ███    ███ ███    ███ ▀███████████ ███    ███ ███   ███ ███    ███
//  ███▌    ▄   ███    ███ ███   ▄███   ███    ███ ███    ███ ███   ███ ███    ███
//  █████▄▄██   ███    █▀  ████████▀    ███    ███ ████████▀   ▀█   █▀   ▀██████▀
//  ▀                                   ███    ███
//
//  Ladruno — a research fork of OpenSees
//  Created by:  Nicolas Mora Bowen  ·  Patricio Palacios  ·  José Abell  ·  Guppi
//
// Header auto-stamped by Ladruno_scripts/stamp_headers.py (art: banner_ASCII.txt).
// Do not hand-edit between the markers; edit the script/art and re-run instead.
// ==========================================================================
// LADRUNO-HEADER-END

// Ladruno WP-274: the runtime tangent switch, interpreter side.
//
// The switches themselves live in the objects (setParameter/updateParameter
// tokens `dualTangent`, `cornerSens`, `corotTangent`, the umbrella
// `exactTangent`; the `contactTangent` command for contacts). This header holds
// the three things the COMMANDS need and the objects cannot do:
//
//   1. applyElementState(): the body of vanilla ElementStateParameter::setDomain,
//      with the two numbers it threw away -- how many elements claimed the
//      parameter, and how many of the claimed objects REFUSED the update
//      (updateParameter < 0). Vanilla setParameter (DL OPS_setParameter and the
//      classic-Tcl proc) discarded both, so a refused switch looked accepted
//      (issue #1204's sibling on the setParameter path). Both commands call this
//      ONLY for a WP-274 switch token, and fail on its refusal; every other name
//      keeps the vanilla path, refusals discarded (owner, 2026-11-30: WP-274
//      scope only; the general fix is #1204's follow-up).
//   2. sensitivityActive(): whether DDM sensitivities are on (an integrator with
//      its SensitivityKey set by `sensitivityAlgorithm`). An OBJECT cannot know
//      this: the key lives on the integrator, which no DomainComponent can reach,
//      and activateParameter() tells only the parameter's own target -- while the
//      DDM solve uses EVERY object's converged tangent. So the D-B refusal is
//      decided here, at the command, not in the objects.
//   3. refuseRobustUnderDDM(): D-B (owner, 2026-11-30, revised from "warn"):
//      a switch to the robust tangent (value 0) while sensitivities are on is
//      REFUSED before any object is touched; switching to exact stays allowed.
//      WP-278: so is 2 (LadrunoSANISAND's default mode), whose safe first step
//      commits on the robust tangent.

#ifndef LadrunoTangentSwitch_h
#define LadrunoTangentSwitch_h

#include <cstring>

#include <Domain.h>
#include <Element.h>
#include <ElementIter.h>
#include <ID.h>
#include <OPS_Globals.h>
#include <Parameter.h>
#include <StaticIntegrator.h>
#include <TransientIntegrator.h>
#include <elementAPI.h>

namespace ladruno_tangent_switch {

// The WP-274 switch tokens: value 1 = the exact tangent, 0 = the robust one.
inline bool isSwitchToken(const char *t)
{
    return t != 0 && (std::strcmp(t, "dualTangent") == 0 || std::strcmp(t, "cornerSens") == 0 ||
                      std::strcmp(t, "corotTangent") == 0 || std::strcmp(t, "exactTangent") == 0);
}

// The token may sit behind a selector (`material 3 dualTangent`): scan every arg.
inline const char *switchTokenIn(const char **argv, int argc)
{
    for (int i = 0; i < argc; i++)
        if (isSwitchToken(argv[i]))
            return argv[i];
    return 0;
}

// DDM-capable, conservatively (review of #1207, M3b): 1 = an integrator's SensitivityKey is
// set (`sensitivityAlgorithm`); 2 = an integrator exists AND the domain holds a Parameter, so
// `computeGradients` can run DDM without the key ever being set. 0 = neither. Case 2 also
// catches a `parameter` used only for `updateParameter`: the refusal names it.
// Caveat (DL): the interpreter keeps a static integrator after a switch to a transient analysis
// (and the reverse), so a finished DDM stage keeps answering 1 until `wipe`/`wipeAnalysis`.
inline int sensitivityActive(void)
{
    StaticIntegrator **si = OPS_GetStaticIntegrator();
    TransientIntegrator **ti = OPS_GetTransientIntegrator();
    const bool haveSI = (si != 0 && *si != 0), haveTI = (ti != 0 && *ti != 0);
    if ((haveSI && (*si)->activateSensitivity()) || (haveTI && (*ti)->activateSensitivity()))
        return 1;
    Domain *d = OPS_GetDomain();
    if ((haveSI || haveTI) && d != 0 && d->getNumParameters() > 0)
        return 2;
    return 0;
}

// D-B (owner, 2026-11-30, revised: REFUSE, not warn -- a stderr line is missed in batch
// runs, and silent wrong sensitivities are what the dual program exists to remove). True =
// refused: the caller returns an error and changes nothing.
inline bool refuseRobustUnderDDM(const char *what, double value)
{
    if (value != 0.0 && value != 2.0)          // WP-278: 2 may commit on the robust tangent
        return false;
    const int why = sensitivityActive();
    if (why == 0)
        return false;
    opserr << "WARNING " << what << " " << (int)value << ": refused -- "
           << (why == 1 ? "DDM sensitivities are on (sensitivityAlgorithm)"
                        : "DDM sensitivities are possible (an integrator and a `parameter` exist, so "
                          "computeGradients can run DDM; remove the parameter to switch)")
           << ", and the DDM solve uses the converged tangent, so every step that committed on a "
              "robust (non-consistent) tangent would have WRONG sensitivities. Nothing was "
              "switched; switching to the exact tangent (1) is allowed. (Ladruno WP-274, D-B)\n";
    return true;
}

// Review of #1207, M3a: the `parameter` / `addToParameter` + `updateParameter` route would
// switch a tangent with no D-B check and no verdict (Parameter::update's result is discarded,
// #1204). The four tokens are therefore NOT registrable that way: refused by name.
inline bool refuseParameterRoute(const char *cmd, const char **argv, int argc)
{
    const char *tok = switchTokenIn(argv, argc);
    if (tok == 0)
        return false;
    opserr << "WARNING " << cmd << ": '" << tok << "' is a WP-274 tangent switch; switch it with "
              "`setParameter -val 1|0 ... " << tok << "` (which checks DDM and surfaces refusals), "
              "not through a parameter object. Refused.\n";
    return true;
}

// Review of #1207, m2: for a switch token, an explicit element selection must be explicit:
// `-ele` with no tag (vanilla falls back to EVERY element) or a tag that is not in the domain
// (vanilla skips it silently) is refused BEFORE anything is switched. True = refused.
inline bool refuseSelection(Domain *theDomain, const char *tok, bool selectorGiven, int flag,
                            const ID &eleIDs)
{
    if (selectorGiven && flag == 0) {
        opserr << "WARNING setParameter " << tok << ": -ele with no element tag (vanilla would "
                  "switch EVERY element); refused, nothing switched (WP-274)\n";
        return true;
    }
    if (flag == 1 && theDomain != 0)
        for (int i = 0; i < eleIDs.Size(); i++)
            if (theDomain->getElement(eleIDs(i)) == 0) {
                opserr << "WARNING setParameter " << tok << ": element " << eleIDs(i)
                       << " is not in the domain; refused, nothing switched (WP-274)\n";
                return true;
            }
    return false;
}

struct ApplyResult {
    int claimed = 0;   // elements whose setParameter answered (!= -1)
    int refused = 0;   // of those, the ones whose update returned < 0
};

// flag 0: every element; 1: the tags in eleIDs; 2: the range [eleIDs(0), eleIDs(1)] --
// vanilla ElementStateParameter::setDomain, loop for loop, plus the two counts.
inline ApplyResult applyElementState(Domain *theDomain, double value, const char **argv, int argc,
                                     int flag, const ID &eleIDs)
{
    ApplyResult r;
    if (theDomain == 0 || argc < 1)
        return r;
    Parameter theParameter(0, 0, 0, 0);
    auto visit = [&](Element *theEle) {
        if (theEle->setParameter(argv, argc, theParameter) != -1) {
            r.claimed++;
            if (theParameter.update(value) < 0)
                r.refused++;
            theParameter.clean();
        }
    };
    if (flag == 1) {
        for (int i = 0; i < eleIDs.Size(); i++) {
            Element *theEle = theDomain->getElement(eleIDs(i));
            if (theEle != 0)
                visit(theEle);
        }
    } else {
        const int lo = (flag == 2) ? eleIDs(0) : 0;
        const int hi = (flag == 2) ? eleIDs(1) : 0;
        ElementIter &theEles = theDomain->getElements();
        Element *theEle;
        while ((theEle = theEles()) != 0)
            if (flag == 0 || (theEle->getTag() >= lo && theEle->getTag() <= hi))
                visit(theEle);
    }
    return r;
}

// The verdict both setParameter commands return for a WP-274 switch token (the
// callers take the vanilla path for any other name): 0 = accepted, -1 = refused.
//  * a refusal (any claimed object's update < 0) fails the command: the
//    refusing object printed why and kept its old value;
//  * a token that NO element claimed fails too (a switch that switched nothing:
//    `corotTangent` on a vanilla element, `dualTangent` on an element whose
//    materials have no dual tangent);
//  (a switch to robust while sensitivities are on never gets here: the callers
//  refuse it first, refuseRobustUnderDDM, D-B.)
inline int verdict(const ApplyResult &r, double value, const char **argv, int argc)
{
    const char *tok = switchTokenIn(argv, argc);
    if (r.refused > 0) {
        opserr << "WARNING setParameter " << (argc > 0 ? argv[argc - 1] : "") << " -val " << value
               << ": refused by " << r.refused << " of the " << r.claimed
               << " element(s) that claimed it (see the warning above); a refusing object keeps "
                  "its previous value (Ladruno WP-274 / #1204)\n";
        return -1;
    }
    if (tok != 0 && r.claimed == 0) {
        opserr << "WARNING setParameter " << tok << ": no element in the selection has this "
                  "tangent switch (WP-274: dualTangent -> LadrunoSANISAND / LadrunoRCConcrete, "
                  "cornerSens -> LadrunoHS, corotTangent -> LadrunoBrick / BezierTet10 / "
                  "LadrunoUP with -geom corot, exactTangent -> any of them); nothing was switched\n";
        return -1;
    }
    return 0;
}

}  // namespace ladruno_tangent_switch

#endif
