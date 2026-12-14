---
title: esmeralda Linux build guide
project: Ladruno
tags:
  - internal
  - build
  - linux
---

# Building & running ladruno OpenSees on esmeralda (Linux)

**Status:** proven 2026-06-11 — full build from `ladruno` HEAD (`5865f22`) compiled
clean and passed a physics smoke test (elastic truss, `nodeDisp` = PL/EA exact).

`esmeralda` is an Ubuntu 22.04 Linux box reachable as `ssh esmeralda` (key-based,
`BatchMode` works, so scripts can drive it non-interactively). This guide records
what's on the machine, where the built binaries live, how to run them, and how to
rebuild when `ladruno` moves.

---

## 1. The machine

| Item | Value |
|---|---|
| OS | Ubuntu 22.04.1 LTS (Jammy), kernel 6.8 |
| CPU / RAM | 24 cores / 31 GB |
| Home | `/mnt/deadmanschest/nmorabowen` (NVMe, ~710 GB free) |
| C/C++/Fortran | gcc, g++, gfortran 11.4 (gcc-12 also installed) |
| CMake | 3.22.1 (system) — above our 3.16 floor, **below 3.23** (see §5) |
| MPI | OpenMPI 4.1.2 + `libopenmpi-dev` (`mpicc`/`mpicxx`/`mpirun` on PATH) |
| BLAS/LAPACK | apt MKL 2020 packages, OpenBLAS, reference LAPACK — all present |
| Tcl | tcl8.6 + `tcl8.6-dev` (system), plus the conan tcl 8.6.11 used by the build |
| Python | 3.10.12 + `python3-dev` (configure found Development/Embed for OpenSeesPy) |
| Conan | **not system-installed** — lives in the venv below |

## 2. Where everything lives on esmeralda

Everything is under `~/ladruno_build_test/`:

| Path | What it is |
|---|---|
| `~/ladruno_build_test/OpenSees/` | clone of `github.com/nmorabowen/OpenSees`, branch `ladruno` |
| `~/ladruno_build_test/OpenSees/build/Release/OpenSees` | **the built binary** (~40 MB, Release) |
| `~/ladruno_build_test/opensees.sh` | **run wrapper** — sets `TCL_LIBRARY` and execs the binary (use this) |
| `~/ladruno_build_test/conan_venv/` | Python venv holding Conan 2.29 (`./conan_venv/bin/conan`) |
| `~/ladruno_build_test/conan_install.log` | dependency-install log from the proven build |
| `~/ladruno_build_test/cmake_configure.log` | configure log |
| `~/ladruno_build_test/build_opensees.log` | full compile log (ends `BUILD_OK`) |
| `~/.conan2/p/tcl*/p/lib/tcl8.6/` | conan Tcl runtime scripts (`init.tcl`) the binary needs |

## 3. How to run it

### The wrapper (recommended)

```bash
ssh esmeralda
~/ladruno_build_test/opensees.sh model.tcl        # batch
~/ladruno_build_test/opensees.sh                  # interactive OpenSees > prompt
```

The wrapper exists because of one gotcha: the binary links conan's Tcl 8.6.11,
which can't find its `init.tcl` startup scripts on its own. Run bare, it dies with
*"Can't find a usable init.tcl"*. The wrapper locates the scripts in the conan
cache and exports `TCL_LIBRARY` before exec'ing the real binary.

### Running the binary directly

If you'd rather not use the wrapper (e.g. inside another script):

```bash
export TCL_LIBRARY=$(dirname $(find ~/.conan2/p -path '*tcl*' -name init.tcl | head -1))
~/ladruno_build_test/OpenSees/build/Release/OpenSees model.tcl
```

### One-shot from Windows (no interactive login)

```powershell
ssh esmeralda '~/ladruno_build_test/opensees.sh /path/to/model.tcl'
```

Pair with `scp` to push the model and pull results:

```powershell
scp model.tcl esmeralda:/tmp/
ssh esmeralda '~/ladruno_build_test/opensees.sh /tmp/model.tcl'
scp esmeralda:/tmp/results.out .
```

### Sanity check

```bash
ssh esmeralda '~/ladruno_build_test/opensees.sh /tmp/smoke.tcl'
```

`/tmp/smoke.tcl` (left on the machine) is a 1-element elastic truss; expected
output is `DISP=0.001` (= PL/EA with P=1, L=1, E=1000, A=1). The splash also
prints the git SHA the binary was built from — use it to confirm which commit
you're running.

## 4. How it was built (the proven recipe)

This mirrors the Zone-A Linux CI job (`.github/workflows/ladruno.yml`):
Conan supplies HDF5 1.14.0 / Tcl 8.6.11 / zlib 1.3.1 / Eigen 3.4.0, CMake
consumes the conan toolchain.

```bash
# one-time setup
mkdir -p ~/ladruno_build_test && cd ~/ladruno_build_test
python3 -m venv conan_venv
./conan_venv/bin/pip install conan                      # Conan 2.x
export PATH=$HOME/ladruno_build_test/conan_venv/bin:$PATH
git clone --depth 1 --branch ladruno https://github.com/nmorabowen/OpenSees.git
cd OpenSees
conan profile detect --force                            # gcc 11, gnu17, Release

# dependencies (~1 min — all four come as prebuilt conan-center binaries)
conan install . --build=missing

# configure + build (~30 min wall at -j20)
cmake -S . -B build/Release \
  -DCMAKE_TOOLCHAIN_FILE=build/Release/generators/conan_toolchain.cmake \
  -DCMAKE_BUILD_TYPE=Release
cmake --build build/Release --target OpenSees -j20
```

Configure highlights worth knowing: profiler HDF5 writer enabled (HDF5 1.14.0),
Python 3.10 Development/Embed found (so the `OpenSeesPy` target is configured),
no ZLIB drama (the Windows CMake-4.3-shadowing quirk doesn't exist here).

## 5. Gotchas

- **CMake 3.22 < 3.23 → no presets.** Conan prints `cmake --preset conan-release`
  as the suggested command; that fails on esmeralda. Use the explicit
  `-DCMAKE_TOOLCHAIN_FILE=...` form shown above.
- **`TCL_LIBRARY` is mandatory at runtime** (§3). Symptom: *"Can't find a usable
  init.tcl"* then `invalid command name "model"`.
- **The build looks hung at 98%.** It isn't. `OPS_Material` ends with a few huge
  translation units compiling single-threaded for ~10+ minutes after the parallel
  phase drains. Check `pgrep -c cc1plus` — 1 running compiler means it's working.
- **Conan is venv-local.** A bare `conan` on a fresh shell won't resolve; either
  `export PATH=$HOME/ladruno_build_test/conan_venv/bin:$PATH` or call
  `~/ladruno_build_test/conan_venv/bin/conan` directly.

## 6. Rebuilding when `ladruno` moves

```bash
ssh esmeralda
cd ~/ladruno_build_test/OpenSees
git fetch origin ladruno && git reset --hard origin/ladruno
export PATH=$HOME/ladruno_build_test/conan_venv/bin:$PATH
conan install . --build=missing      # no-op unless deps changed
cmake --build build/Release --target OpenSees -j20
```

Incremental rebuilds only recompile what changed; the 30-minute figure is for a
cold build. (The clone is `--depth 1`, so `git fetch` + `reset --hard` is the
update path — don't expect full history locally.)

## 7. OpenSeesMP — built & cluster-verified (2026-06-11)

**Status:** proven — built from the same `5865f22` tree and validated on the
SLURM compute nodes (2-rank job via `srun --mpi=pmix_v3`, real distinct
`getPID` ranks, splash `Version 3.8.0 (5865f22…)`).

| Path | What it is |
|---|---|
| `~/ladruno_build_test/OpenSees/build/Release/OpenSeesMP` | the MP binary (~45 MB, MUMPS enabled) |
| `~/ladruno_build_test/openseesmp.sh` | **run wrapper** — TCL_LIBRARY + LD_LIBRARY_PATH (use this, also under srun) |
| `~/ladruno_build_test/cmake_configure_mp2.log` / `build_openseesmp2.log` | configure + build logs of the proven build |

### The two facts that make or break it

1. **Compute nodes have NO apt OpenMPI.** The login node's
   `/usr/lib/x86_64-linux-gnu/openmpi` (4.1.2) does not exist on the nodes —
   a binary linked against it dies there with *"libmpi_cxx.so.40: cannot open
   shared object file"* (exit 127). The cluster's canonical MPI is
   **`/opt/openmpi` (4.0.5)**, present on every node; all working lab
   binaries link it. Configure with its compiler wrappers (below).
2. **MUMPS must be linked in.** apeGmsh-emitted partitioned decks auto-emit
   `system Mumps`; a `-D_NOMUMPS` build is useless for them. The static libs
   and headers already live on the share: `/mnt/nfshare/lib/lib{dmumps,
   mumps_common,pord}.a` + `/mnt/nfshare/include/dmumps_c.h`, with ScaLAPACK
   at `/mnt/nfshare/lib/libscalapack-openmpi.so` (node-visible — do NOT use
   the login node's apt scalapack for the same reason as fact 1).

### The proven recipe

```bash
cd ~/ladruno_build_test/OpenSees
# force FindMPI to re-detect if a previous configure cached the apt MPI
sed -i '/^MPI_/d;/^FindMPI/d' build/Release/CMakeCache.txt
cmake -S . -B build/Release \
  -DCMAKE_TOOLCHAIN_FILE=build/Release/generators/conan_toolchain.cmake \
  -DCMAKE_BUILD_TYPE=Release \
  -DMPI_C_COMPILER=/opt/openmpi/bin/mpicc \
  -DMPI_CXX_COMPILER=/opt/openmpi/bin/mpicxx \
  -DMPI_Fortran_COMPILER=/opt/openmpi/bin/mpif90 \
  -DMUMPS_DIR=/mnt/nfshare/lib \
  -DMUMPS_INCLUDE_DIR=/mnt/nfshare/include \
  -DSCALAPACK_LIBRARIES=/mnt/nfshare/lib/libscalapack-openmpi.so \
  -DOPENMPI=TRUE
cmake --build build/Release --target OpenSeesMP -j20   # minutes, not 30 — object libs are reused
```

Sanity-check the link before shipping it to the queue:

```bash
ldd build/Release/OpenSeesMP | grep -E 'mpi|scalapack'
# every libmpi* line must say /opt/openmpi/lib, scalapack must say /mnt/nfshare/lib
```

### Running under SLURM

The wrapper exports what the conan-Tcl + nfshare link needs and `exec`s the
binary, so it is the thing to hand to `srun` (each rank execs through it):

```bash
srun --cpu-bind=cores --mpi=pmix_v3 ~/ladruno_build_test/openseesmp.sh deck.tcl
```

From apeGmsh (the `apeGmsh.hpc` module, ADR 0060 there):

```python
job = cluster.submit(job_dir, np=8,
    binary="/mnt/deadmanschest/nmorabowen/ladruno_build_test/openseesmp.sh")
```

Note for **sequential-style decks on the queue**: this is a true
`_PARALLEL_INTERPRETERS` build — every rank runs the full script with its own
`getPID`. Decks must be partition-aware (apeGmsh partitioned emits are).

## 8. `system Pardiso` — opt-in, verified 2026-09-28

**A default build has no `system Pardiso`.** On Windows the verb comes from
`find_package(MKL)`; on Linux it needs `-DLADRUNO_MKL_PARDISO_LINUX=ON` at
configure time. Without it the serial binary warns (older binaries print
`WARNING system Pardiso is unknown or not installed`) and the command fails.
Several builds in `~/ladruno_build_test` predate the opt-in, including the
`OpenSees/` tree the cluster benchmarks use.

Threaded layer (recommended for one big model per node):

```bash
M=/mnt/nfshare/software/spack/opt/spack/linux-zen3/intel-oneapi-mkl-2024.2.2-4olf4bnrh4yzaqbhq742doqvnim6yynl/mkl/2024.2
LAP="$M/lib/libmkl_intel_lp64.so;$M/lib/libmkl_gnu_thread.so;$M/lib/libmkl_core.so;-lgomp;-lm;-ldl"
cmake -S . -B build/pdl_thr \
  -DCMAKE_TOOLCHAIN_FILE=build/Release/generators/conan_toolchain.cmake \
  -DCMAKE_BUILD_TYPE=Release \
  -DLADRUNO_MKL_PARDISO_LINUX=ON -DLADRUNO_MKL_PARDISO_LINUX_THREADED=ON \
  -DMKL_RT_HINT=$M/lib "-DLAPACK_LIBRARIES=$LAP" "-DBLAS_LIBRARIES=$LAP"
cmake --build build/pdl_thr --target OpenSees OpenSeesPy -j22
```

Sequential layer (many single-core copies per node, the contention bench):
the same, with `libmkl_sequential.so` in place of `libmkl_gnu_thread.so`,
no `-lgomp`, and `-DLADRUNO_MKL_PARDISO_LINUX_THREADED=OFF`. The threaded
option refuses to configure beside `-DLADRUNO_MKL_FEAST_LINUX=ON` (one process
carries one MKL threading layer), so a single binary cannot have both
threaded Pardiso and FEAST.

Check: `ldd build/pdl_thr/OpenSees | grep -E 'mkl|gomp'` names the spack
2024.2 libraries. The MKL directory is in the binary's RUNPATH, so no
`LD_LIBRARY_PATH` is needed at run time (`TCL_LIBRARY` still is, §3).

Measured on the cluster-bench tower deck (`~/cluster_bench/tiny20`, one core):
UmfPack 30.1 s wall (22.1 s of it in gravity), Pardiso 1.69 s, peak RSS
1.11 → 0.63 GB, floor displacements equal to recorder precision. The
Pardiso pytest battery (`test_pardiso_*`, `test_wp132_*`,
`test_printa_unsized_soe`, the SANISAND flip test) passes under
`conan_venv/bin/python` (3.10, has numpy + pytest) once its `win32` skip is
lifted, except for the platform rule below and two cases that assume a
threaded layer when run against the sequential one.

Gotchas:

- **`ladrunoBuild` is stamped at configure time.** `OPENSEES_VERSION` comes from
  `git log -1` when CMake configures. An incremental `cmake --build` after a
  `git fetch` / `git reset` therefore ships the new code under the OLD hash. Re-run
  `cmake -S . -B build/Release …` before every build of a moved tree.
  `build.bat` reconfigures on Windows, which is why this only bites here (WP-232j,
  2026-11-17: a warrant run had to be redone).
- **The apt-MKL `OpenSeesPy.so` under Python needs `libmkl_core` preloaded.**
  Without it, an MPM deck dies in MKL's dispatcher (`libmkl_def.so: undefined
  symbol: mkl_sparse_optimize_bsr_trsm_i8`). With the GNU-threaded layer it exits
  127 silently. Use the sequential layer:
  `LD_PRELOAD=/lib/x86_64-linux-gnu/libmkl_core.so:/lib/x86_64-linux-gnu/libmkl_sequential.so:/lib/x86_64-linux-gnu/libmkl_gf_lp64.so`
  (WP-232j; plain UmfPack decks import fine without it).
- **Never overwrite a loaded `opensees.so` in place.** `cp -f OpenSeesPy.so
  tests/opensees.so` rewrites the same inode. Every running Python job that
  mapped it then dies without a traceback, and its log just stops. Install a new
  binary by copying it to a temporary name and then `mv` (a new inode), and only
  when `cmp` says it changed. Or give each campaign its own directory for the
  `.so`. WP-232k, 2026-11-18: two HS footing runs died when a later job sourced
  the old copy-in-place setup.
- **Build on the head node.** The compute nodes have no `cmake` (the generated
  Makefiles call it) and no internet (`git clone` and `conan install` fail on
  DNS). A cold build of `OpenSees` + `OpenSeesPy` took ~3 min at `-j22` here.
- **MKL here is oneMKL 2024.2; Windows has 2025.1.** Code that names an MKL
  symbol newer than 2024.2 compiles on Windows and fails here. It happened
  with `MKL_CBWR_AVX10` (WP-132): guard such names with `#ifdef`. CI job
  `mkl-compat` (WP-148) now compiles the MKL-gated sources against 2024.2.2
  on every PR, so this fails there first.
- **`-deterministic` must come before the first solve of the process on
  Linux.** An earlier Pardiso or UmfPack solve makes MKL refuse the mode (rc
  -8); on Windows only an earlier LAPACK call does. `export MKL_CBWR=AUTO`
  before launch always works. See `75c_pardiso_solver_recipe.md`.

## 9. Not yet built (but expected to work)

- **`OpenSeesPy`** — built 2026-09-28 alongside the Pardiso opt-in (§8), not
  yet in the plain `OpenSees/` tree; build with
  `cmake --build build/Release --target OpenSeesPy -j20`. The module imports
  under esmeralda's Python 3.10, not the Windows 3.12 test env; tests copy
  `OpenSeesPy.so` to `tests/opensees.so`, as the Zone-A CI job does.
- **`OpenSeesSP`** — same MPI recipe as §7 should apply
  (`--target OpenSeesSP`). Untested.

## 10. An OpenSeesPy module in an sbatch job (WP-232m, 2026-12-04)

The compute nodes do not have the login node's libraries. `node9` (seen 2026-12-04) has no
shared `libpython3.10`, no `libgfortran` and no apt MKL, so an `OpenSeesPy.so` built on the login
node imports there and fails to import in an sbatch job. This recipe import-verified on node9 (WP-232m C5, job 12500).

1. **Bundle, on the login node**, into a directory the nodes mount (about 800 MB: libpython3.10,
   libgfortran, libquadmath, libgomp, libstdc++, libgcc_s, libz, libexpat and all of the apt MKL):

   ```bash
   B=/mnt/deadmanschest/nmorabowen/ladruno_build_test
   mkdir -p $B/c5_libs
   ldd OpenSeesPy.so | awk '/=> \//{print $3}' | grep -vE '/(libc|libm|libpthread|libdl|librt|ld-linux[^/]*)\.so' | xargs -I{} cp -Ln {} $B/c5_libs/
   cp -Ln /lib/x86_64-linux-gnu/libmkl_*.so $B/c5_libs/
   ```

2. **In the job**, before Python starts:

   ```bash
   export LD_LIBRARY_PATH=$B/c5_libs:$LD_LIBRARY_PATH
   export LD_PRELOAD=$B/c5_libs/libmkl_core.so:$B/c5_libs/libmkl_sequential.so:$B/c5_libs/libmkl_gf_lp64.so
   ```

   The `LD_PRELOAD` is the existing WP-232j MKL-dispatcher fix; `LD_LIBRARY_PATH` resolves
   everything else. Also set `TCL_LIBRARY` as in §3, and `PYTHONPATH=<tests dir>` when the job's
   script lives elsewhere.

3. Check it from the job itself: `python3 -c "import opensees; print(opensees.ladrunoBuild())"`.

Untested: mixing the spack oneMKL 2024.2.2 (§8) with this apt-MKL-linked module. Keep
`--exclude=node1,node2,node12,node13` on every `sbatch` / `srun`. The WP-232m C5 tests are
slow-tier and their a/16 cases are esmeralda jobs: run them with `--runslow` and
`LADRUNO_C5_A16=1`. Ledger quirk: `WP-232m-esmeralda-compute-nodes-lack-login-node-libs`.
