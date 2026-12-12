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

// Ladruno WP-296 (ADR-296): element activation that keeps the sparsity.
//
// `ladrunoActivate on|off ...` switches elements with the upstream flag
// (Element::activate/deactivate). FE_Element already skips an inactive
// element in every assembly path, and nothing here touches the Domain's
// change stamp, so the equation numbering, the graph and the solver's
// symbolic factorisation survive a stage change.
//
// What this file adds is the ORPHAN STAMP: a node whose every element is
// inactive has an all-zero row, so the system is singular. Each such node is
// given a diagonal-only stiffness on its own DOFs (the owning inactive
// element's initial-stiffness diagonal), stamped by exactly one inactive
// element. A diagonal term is always in the graph, and with no off-diagonal
// coupling the orphan DOFs decouple exactly: the active solution equals the
// fresh model's (ADR-296 D3).

#ifndef LadrunoActivation_h
#define LadrunoActivation_h

class Domain;
class Element;
class Matrix;

namespace Ladruno {

// The command shared by the three engines. Reads its arguments through the
// elementAPI cursor (OPS_GetString / OPS_GetIntInput) and puts its answer in
// `result`; each engine sets its own interpreter result from it (classic Tcl's
// Tcl_GetInt leaves an error string in the result when a probe for an integer
// fails, so the core must not append to it). Returns 0 on success, -1 on a
// usage error.
int activateCommand(Domain *theDomain, int &result);

// Assembly hook, called by FE_Element for an INACTIVE element only. Adds
// fact * k on the element-local diagonal entries of the orphan DOFs this
// element owns. Cheap no-op when the element owns none. Read-only on the
// registry, so it is safe from the threaded assembly (WP-192).
void activationStamp(const Element *theEle, Matrix &tangent, double fact);

// Rebuild the orphan registry from the domain's current activation state.
// Returns the number of orphan nodes stamped.
int activationRebuild(Domain *theDomain);

}  // namespace Ladruno

#endif
