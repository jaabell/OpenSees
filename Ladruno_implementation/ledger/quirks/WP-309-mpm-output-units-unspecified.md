---
wp: WP-309
title: "An mpm output file says its units are unspecified"
pr: "#1335"
date: 2026-12-16
---
### An `mpm output` `.ladruno` says its units are "unspecified" (viewer cannot convert)

The particle file's units are `MODEL/PARTICLES@UNIT_LENGTH/FORCE/TIME/SYSTEM` (232a §2.4). They come only from a loaded Contract-1 set or from `mpm units <L> <F> <T> [-system <id>]`; the pattern's defaults are the literal string `"unspecified"` (`LadrunoMPMPattern.cpp` constructors). Decks that seed with `mpm body` / `mpm particle` and skip `mpm units` write `"unspecified"`, and apeGmshViewer shows no units (all WP-308 V1/V5/V6 files did). The argument order is length, force, time: `mpm units m kN s -system kN_m_s` (not `kN m s`). The `-system` id is one apeGmsh knows (`kN_m_s`, `tf_m_s`, `kgf_m_s`, `N_mm_s`, `N_m_s`, `kip_in_s`, `dyne_cm_s`) and must agree with the three symbols, or the viewer refuses it. There is no unit code in `recorder ladruno` to copy: an FE `.ladruno` gets its units from apeGmsh, which stamps `INFO/PROVENANCE@units` after the run (schema §7b.1). Since WP-309 `mpm output` prints a WARNING once per stage when the units are still unspecified.
