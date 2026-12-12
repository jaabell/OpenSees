/* ****************************************************************** **
**    OpenSees - Open System for Earthquake Engineering Simulation    **
**          Pacific Earthquake Engineering Research Center            **
**                                                                    **
**                                                                    **
** (C) Copyright 1999, The Regents of the University of California    **
** All Rights Reserved.                                               **
**                                                                    **
** Commercial use of this program without express permission of the   **
** University of California, Berkeley, is strictly prohibited.  See   **
** file 'COPYRIGHT'  in main directory for information on usage and   **
** redistribution,  and for a DISCLAIMER OF ALL WARRANTIES.           **
**                                                                    **
** Developed by:                                                      **
**   Frank McKenna (fmckenna@ce.berkeley.edu)                         **
**   Gregory L. Fenves (fenves@ce.berkeley.edu)                       **
**   Filip C. Filippou (filippou@ce.berkeley.edu)                     **
**                                                                    **
** ****************************************************************** */

// Developed by: J.A. Abell (Ladruño project)
//
// Description: `ladrunoSnapshot save|restore|clear ?name?`, in-memory copies
// of the committed state of the domain, so that a script can return to an
// earlier equilibrium (e.g. the last converged strength reduction factor after
// a runaway, the state after gravity, or a branch point of a load path)
// without database save/restore. Each name is a separate slot; no name is the
// default slot. A slot holds
//   - the domain time (restore sets the current and committed time to it);
//   - the load factors of the continuation channels (OPS_ContinuationLambda,
//     read by ContinuationTimeSeries and written by DisplacementControl,
//     ArcLength, ... in -dt / continuation-time mode). A continuation
//     integrator reads its committed factor from the channel when it is
//     created, so re-issue the `integrator` command after a restore (a live
//     integrator keeps the factor of its own last commit);
//   - nodes: committed displacement, velocity and acceleration;
//   - every object that answers the parameter names ladrunoSaveState /
//     ladrunoRestoreState / ladrunoClearState [name], which elements pass to
//     their material points: ASDPlasticMaterial3D, LadrunoConcrete3D,
//     LadrunoUniaxialJ2, and LadrunoBrick (its own committed state and its
//     hourglass shadow copies).
// Elements whose committed state is more than their nodes and materials, and
// materials that do not implement the names, are not restored; the command
// returns how many objects took part (an element that passes the names to
// all its material slots counts each slot). restore leaves the domain
// committed at the copy and marks it changed, so the next analyze re-seeds
// the integrator (for LadrunoDynamicRelaxation: velocities and the fictitious
// mass) from it. Material parameters (e.g. strength values) are not part of
// the copy. In a parallel run each process keeps its own subdomain.
// Header-only, shared by the interpreters.

#ifndef LadrunoSnapshot_h
#define LadrunoSnapshot_h

#include <Domain.h>
#include <Node.h>
#include <NodeIter.h>
#include <Element.h>
#include <ElementIter.h>
#include <Parameter.h>
#include <Vector.h>
#include <elementAPI.h>
#include <ContinuationLambda.h>
#include <OPS_Globals.h>
#include <map>
#include <string.h>
#include <string>

namespace Ladruno {

struct SnapshotNode {
    Vector disp, vel, accel;
};

struct SnapshotSlot {
    std::map<int, SnapshotNode> nodes;
    double time;
    double lambda[OPS_ContinuationLambda::numChannels];   // continuation channels
    bool lambdaValid[OPS_ContinuationLambda::numChannels];
    SnapshotSlot() : time(0.0)
    {
        for (int i = 0; i < OPS_ContinuationLambda::numChannels; i++) {
            lambda[i] = 0.0;
            lambdaValid[i] = false;
        }
    }
};

inline std::map<std::string, SnapshotSlot> &snapshotSlots()
{
    static std::map<std::string, SnapshotSlot> slots;
    return slots;
}

// a Parameter that is never registered with the domain, used to reach the
// material points of every element by name
class SnapshotParameter : public Parameter
{
  public:
    SnapshotParameter() : Parameter(0) {}
    int count(void) const { return numObjects; }
};

// pass `name` (and the slot, if not the default one) to every element and
// invoke it; returns the number of objects that accepted it, < 0 on failure
inline int snapshotMaterials(Domain *dom, const char *name, const std::string &slot)
{
    SnapshotParameter p;
    const char *argv[2] = {name, slot.c_str()};
    int argc = slot.empty() ? 1 : 2;
    ElementIter &theEles = dom->getElements();
    Element *ele;
    while ((ele = theEles()) != 0)
        ele->setParameter(argv, argc, p);   // elements without state of their own just decline
    if (p.count() > 0 && p.update(1.0) != 0)
        return -1;
    return p.count();
}

inline int snapshotCommand(Domain *dom)
{
    if (dom == 0)
        return -1;
    if (OPS_GetNumRemainingInputArgs() < 1) {
        opserr << "WARNING ladrunoSnapshot - expects save|restore|clear ?name?\n";
        return -1;
    }
    const char *sub = OPS_GetString();
    std::string name;
    if (OPS_GetNumRemainingInputArgs() > 0)
        name = OPS_GetString();
    if (OPS_GetNumRemainingInputArgs() > 0) {
        opserr << "WARNING ladrunoSnapshot " << sub << " - too many arguments (expects ?name?)\n";
        return -1;
    }
    std::map<std::string, SnapshotSlot> &slots = snapshotSlots();
    const char *label = name.empty() ? "(default)" : name.c_str();

    if (strcmp(sub, "clear") == 0) {
        slots.erase(name);
        int nm = snapshotMaterials(dom, "ladrunoClearState", name);
        if (nm < 0)
            nm = 0;
        int n = 1;
        OPS_SetIntOutput(&n, &nm, true);
        return 0;
    }

    if (strcmp(sub, "save") == 0) {
        SnapshotSlot &slot = slots[name];
        slot.nodes.clear();
        slot.time = dom->getCurrentTime();
        for (int i = 0; i < OPS_ContinuationLambda::numChannels; i++) {
            slot.lambdaValid[i] = OPS_ContinuationLambda::isValid(i);
            slot.lambda[i] = slot.lambdaValid[i] ? OPS_ContinuationLambda::get(i) : 0.0;
        }
        NodeIter &theNodes = dom->getNodes();
        Node *nd;
        while ((nd = theNodes()) != 0) {
            SnapshotNode &s = slot.nodes[nd->getTag()];
            s.disp = nd->getDisp();
            s.vel = nd->getVel();
            s.accel = nd->getAccel();
        }
        int nm = snapshotMaterials(dom, "ladrunoSaveState", name);
        if (nm < 0) {
            opserr << "WARNING ladrunoSnapshot save " << label << " - an object failed to save its state\n";
            return -1;
        }
        if (nm == 0)
            opserr << "WARNING ladrunoSnapshot save " << label << " - no material point saved its state "
                      "(none of the elements' materials implements it); only the nodes and time are kept\n";
        int n = 1;
        OPS_SetIntOutput(&n, &nm, true);
        return 0;
    }

    if (strcmp(sub, "restore") == 0) {
        std::map<std::string, SnapshotSlot>::iterator found = slots.find(name);
        if (found == slots.end() || found->second.nodes.empty()) {
            opserr << "WARNING ladrunoSnapshot restore " << label
                   << " - no such snapshot (use `ladrunoSnapshot save ?name?`)\n";
            return -1;
        }
        SnapshotSlot &slot = found->second;
        NodeIter &theNodes = dom->getNodes();
        Node *nd;
        int missing = 0;
        while ((nd = theNodes()) != 0) {
            std::map<int, SnapshotNode>::iterator it = slot.nodes.find(nd->getTag());
            if (it == slot.nodes.end() || it->second.disp.Size() != nd->getNumberDOF()) {
                missing++;
                continue;
            }
            nd->setTrialDisp(it->second.disp);
            nd->setTrialVel(it->second.vel);
            nd->setTrialAccel(it->second.accel);
            nd->commitState();
        }
        if (missing > 0) {
            opserr << "WARNING ladrunoSnapshot restore " << label << " - " << missing
                   << " nodes were not in the snapshot; the domain changed since save\n";
            return -1;
        }
        int nm = snapshotMaterials(dom, "ladrunoRestoreState", name);
        if (nm < 0) {
            opserr << "WARNING ladrunoSnapshot restore " << label << " - an object had no saved state\n";
            return -1;
        }
        dom->setCurrentTime(slot.time);
        dom->setCommittedTime(slot.time);
        // the continuation load factors; then apply the loads at the restored time, so the
        // patterns' load factors (getLoadFactor) and the nodal loads are those of the commit
        // the copy was taken at (they are otherwise those of the last step before restore)
        for (int i = 0; i < OPS_ContinuationLambda::numChannels; i++) {
            if (slot.lambdaValid[i])
                OPS_ContinuationLambda::set(i, slot.lambda[i]);
            else
                OPS_ContinuationLambda::invalidate(i);
        }
        dom->applyLoad(slot.time);
        dom->setCommittedTime(slot.time);
        // Update the elements, so that what they keep from their last update
        // (e.g. a corotational truss's current length and direction) is that
        // of the restored nodes, and restore the materials again: the update
        // integrated them to the restored strain with their current parameters
        // (e.g. the strengths of a trial that failed), and their trial outputs
        // (tangent, damage) must be the saved ones, as after the commit the
        // copy was taken at. The continued run then repeats bit for bit.
        dom->update();
        nm = snapshotMaterials(dom, "ladrunoRestoreState", name);
        if (nm < 0) {
            opserr << "WARNING ladrunoSnapshot restore " << label << " - an object had no saved state\n";
            return -1;
        }
        // re-seed the analysis (integrator state) from the restored domain
        dom->domainChange();
        int n = 1;
        OPS_SetIntOutput(&n, &nm, true);
        return 0;
    }

    opserr << "WARNING ladrunoSnapshot - unknown subcommand '" << sub
           << "' (use save|restore|clear ?name?)\n";
    return -1;
}

} // namespace Ladruno

#endif
