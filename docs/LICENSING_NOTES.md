# Licensing notes for the LGE release (internal, not for delivery)

## Status (2026-12-07, after the owner's decision)

- (a) ParMETIS: resolved by rebuilding. The release `pancake.exe` links PETSc
  3.25.1 built from source into `C:\Dev\petsc-3.25.1-noparmetis` with
  `--with-parmetis=0 --with-hwloc=0 --with-fc=0 --with-fortran-bindings=0`
  (otherwise as the MSYS2 build: static, double, MS-MPI, OpenBLAS, METIS).
  The binary has no ParMETIS code (only PETSc's "reconfigure with
  --download-parmetis" stubs) and no hwloc/libltdl. Built in
  `share\build-release-noparmetis`; CTest 74/74; the steady example matches
  the MSYS2-PETSc build in every printed digit.
- (b) libquadmath, libgfortran and libgomp stay: the static MSYS2 OpenBLAS
  contains Fortran LAPACK and OpenMP. libquadmath (LGPL-2.1) is still a
  question for LGE legal; removing it needs an OpenBLAS without Fortran
  (C LAPACK) as well.
- (c) pancake's own licence: the release ships a placeholder LICENSE.txt
  (terms per the KAIST-LGE agreement, to be confirmed by the owner).

Date: 2026-12-07. Scope: `share/release/` (pancake.exe, pancake_gui.exe, python_gui/).
Full component list and texts: `THIRD_PARTY_NOTICES.txt`. I am not a lawyer; the
points below are questions for LGE legal and the project owner, with the evidence.

## (a) ParMETIS 4.0.3: licence does not allow redistribution without approval

- MSYS2 package `mingw-w64-x86_64-parmetis 4.0.3-4`: licence field `custom`, no
  licence file installed. MSYS2 builds it from Debian's copy of the original 4.0.3
  tarball. The current upstream `KarypisLab/ParMETIS/LICENSE` (read 2026-12-07) still
  has the same custom notice; I found no relicensed version.
- Terms (upstream): free use "for educational and research purposes by non-profit
  institutions and US government agencies only"; other organisations may use it for
  evaluation only; no sale or redistribution without prior approval.
- It is in the binary: PETSc 3.25.1 (MSYS2) was configured `--with-parmetis=1`, and
  pancake.exe contains ParMETIS code (e.g. `ParMETIS_V3_PartKway`).
- pancake does not call it: no ParMETIS, METIS or `MatPartitioning` call in `src/`.
  Domain decomposition is pancake's own 1-D theta split; the linear solvers use
  `PCASM` / `PCBJACOBI` on that row ownership. It is reachable only through PETSc
  runtime options (`PetscInitialize` gets argv, `KSPSetFromOptions` is called), e.g.
  `-mat_partitioning_type parmetis`.
- Decision needed: shipping the binary is redistribution whether or not the code
  runs. Either get approval from the University of Minnesota or remove it (see d).

## (b) LGPL code linked statically

- libquadmath (GCC 16.1.0): LGPL-2.1-or-later, not covered by the GCC Runtime
  Library Exception. Present in pancake.exe (`quadmath_snprintf`, `__quadmath_*`),
  pulled in by libgfortran and the MSYS2 PETSc link line (`-lgfortran -lquadmath`).
- libltdl (Libtool 2.5.4, via hwloc): LGPL-2.0-or-later with the Libtool exception.
  The exception covers programs "built using GNU Libtool"; pancake is built with
  CMake, so it may not apply. Safer to treat it as plain LGPL.
- LGPL-2.1 section 6 for static linking: give the recipient the means to relink
  pancake.exe with a modified library (pancake object files or source plus the link
  command), the library source or a written offer, and the licence text.
- Decision needed: is LGE, as recipient, entitled to these, and how do we deliver
  them (source tree, object files, or a dynamic build)?

## (c) pancake's own licence is not settled

- The repo `LICENSE` says MIT, "Copyright (c) 2026 Seongho Han". The release folder
  has no licence statement for pancake itself.
- MIT would let LGE redistribute freely. That may conflict with the KAIST-LGE
  agreement (ownership of project results). The owner must give the line to use.

## (d) Options to remove the issues

| Option | Removes | Effort (my estimate) |
|---|---|---|
| Rebuild PETSc (static `dmo`) from the MSYS2 recipe with `--with-parmetis=0`; also `--with-hwloc=0` | ParMETIS; libltdl (if hwloc goes) | ~1 day: PETSc build (needs free cores), relink, ctest, one reference case to confirm identical results |
| Link libgfortran/libquadmath as DLLs and ship them | relinking duty (DLL is replaceable); notice and source offer remain | ~0.5 day; mixing `-static` with a few DLLs in MinGW needs care |
| Deliver pancake object files + link command (or source) | relinking duty met | small, if (c) allows giving LGE the code |
| Drop Fortran: PETSc `--with-fc=0` and an OpenBLAS built without Fortran LAPACK | libgfortran and libquadmath | 1-3 days, custom OpenBLAS build, full re-verification |

On "`--with-quadmath` off": the PETSc configure line in the binary has no quadmath
switch; the dependency comes from `LIBS=-lgfortran -lquadmath` and from libgfortran
itself, so the Fortran route (last row) is what removes it. Not fully verified.

Also unresolved: PETSc, METIS and JetBrains Mono (OFL-1.1) full texts and the METIS
copyright line are not on this machine; the notices file gives URLs instead.
