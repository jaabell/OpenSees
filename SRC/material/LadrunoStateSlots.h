// Developed by: J.A. Abell (Ladruño project)
//
// Named copies of an object's committed state, for `ladrunoSnapshot`
// (SRC/analysis/integrator/LadrunoSnapshot.h). The command reaches every
// material point through Parameter / setParameter with the names
//   ladrunoSaveState    [slot]   keep a copy of the committed state
//   ladrunoRestoreState [slot]   make the copy the committed (and trial) state
//   ladrunoClearState   [slot]   forget the copy
// where slot is an optional name (no name = the default slot ""). An object
// claims the name in setParameter (remembering the slot) and acts on it in
// updateParameter; ladrunoSnapshot calls the two back to back.
//
// Usage, in a class with a struct Saved holding its committed variables:
//   LadrunoStateSlots<Saved> *snap;          // null until first used
//   setParameter:   int op = LadrunoStateSlots<Saved>::claim(snap, argv, argc);
//                   if (op != 0) return param.addObject(LadrunoStateSlots<Saved>::ID0 + op, this);
//   updateParameter: ID0+1 save -> snap->saveSlot() = {...};
//                    ID0+2 restore -> const Saved *s = snap->find(); (null: no copy)
//                    ID0+3 clear -> snap->clear();
// Copies are not part of getCopy, sendSelf or recvSelf.

#ifndef LadrunoStateSlots_h
#define LadrunoStateSlots_h

#include <map>
#include <string>
#include <string.h>

template <class Saved>
class LadrunoStateSlots
{
  public:
    enum { SAVE = 1, RESTORE = 2, CLEAR = 3 };
    // parameter ids used by the hooks: ID0+1 .. ID0+3 (pick ID0 clear of the
    // object's own parameter ids)
    static const int ID0 = 91000;

    // the operation named by argv[0] (0 if none); remembers the slot
    static int claim(LadrunoStateSlots *&snap, const char **argv, int argc)
    {
        if (argc < 1)
            return 0;
        int op = 0;
        if (strcmp(argv[0], "ladrunoSaveState") == 0) op = SAVE;
        else if (strcmp(argv[0], "ladrunoRestoreState") == 0) op = RESTORE;
        else if (strcmp(argv[0], "ladrunoClearState") == 0) op = CLEAR;
        if (op == 0)
            return 0;
        if (snap == 0)
            snap = new LadrunoStateSlots;
        snap->pending = (argc > 1 && argv[1] != 0) ? argv[1] : "";
        return op;
    }

    Saved &saveSlot(void) { return slots[pending]; }
    const Saved *find(void) const
    {
        typename std::map<std::string, Saved>::const_iterator it = slots.find(pending);
        return (it == slots.end()) ? 0 : &it->second;
    }
    void clear(void) { slots.erase(pending); }
    const std::string &slot(void) const { return pending; }

  private:
    std::map<std::string, Saved> slots;
    std::string pending;
};

#endif
