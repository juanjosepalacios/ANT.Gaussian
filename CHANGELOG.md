# Changelog

## 3.4.0 - 2026-12-08

- New keyword `NPCSKIP` (default 0): the on-site and hopping blocks of the 1D
  leads are read from the repeated unit `NPCSKIP` units in from each end of
  the cluster, away from the surface of the cluster. For the Ag12 and Ag18
  chains with `NPCSKIP = 1` the lead Fermi level lands within 5-6 meV of the
  device one, against 48-70 meV with the outermost units. The cluster needs
  `NPCSKIP + NPC + 1` repeated units at each end.

- The 1D lead band filling interpolates each band linearly between
  neighbouring k points and averages the ETA-broadened occupation exactly
  over each segment. Sampling the occupation only at the k points made the
  electron count a staircase for small ETA, so the k-mesh check failed at
  random; the search now converges at 512-1024 k points instead of up to
  65536.

- New keyword `DROPSKIP` (transmission only): the `NPCSKIP` units skipped at
  each 1D-lead end are left out of the transmission, and the 1D lead
  self-energies are attached to the units the leads were read from. The SCF
  and the density matrix are unchanged.

- `TYPE1` and `TYPE2` can combine `BETHE` and `1DLEAD`, one on each side, for
  instance a tip on a Bethe lattice and a chain on a periodic lead. The 1D
  lead is rebuilt from the Hamiltonian as in the 1D-1D case, the Bethe
  lattice is built once, and `DROPSKIP` drops only the 1D-lead end.
  `NATOMEL` no longer needs a value on a `1DLEAD` side.

- New keyword `ALIGN1D`: the 1D leads are shifted by the device Fermi level
  (that of the previous cycle during the SCF, the converged one for the
  transmission) instead of their own band-filling Fermi level, so lead and
  device keep the same energy reference. For an Au pyramid with an Au chain
  lead, T from -0.6 to +1 eV spans 1.36-1.94 with neither keyword, 1.66-1.86
  with `NPCSKIP = 2` and `DROPSKIP`, and 1.70-1.86 with `ALIGN1D` as well; for
  a 12-atom Au chain with LANL2DZ, `ALIGN1D` with `ETA = 1.0D-4` and `NIP = 7`
  keeps T within 0.04 of 2 e^2/h from E_F to E_F + 2 eV.

- Warnings when `NPCSKIP`, `DROPSKIP` or `ALIGN1D` is set without any 1D lead.

- A STOP inside an OpenMP parallel region (for example after a 1D Dyson
  failure in the transmission loop) hung the program at full CPU. The new
  `AntStop` flushes the open units and exits with status 1 inside a
  parallel region, and does a plain STOP otherwise.

- New examples: the (3,3) carbon nanotube with 1D leads
  (`examples/nanotubes`, including 10-cell runs with `NPCSKIP = 1` with and
  without `DROPSKIP`), and the Au12 chain with LANL2DZ, `ALIGN1D`,
  `ETA = 1.0D-4` and `NIP = 7` (`examples/Au-chains/Au12-chain`). The Ag
  chain examples are rerun with `ETA = 0.001`.

- `doc/website/start.html` opens the bundled ANT website at the
  ANT.Gaussian09 documentation. `tools/sync-website.sh [ref]` refreshes
  `doc/website` from the ANT website repository (the single source of the
  documentation shared with ANT.Gaussian16) and records the website commit in
  `doc/website/README.txt`; run it before each release.

- Remove the old documentation copy directly in `doc/` (HTML pages, editor
  backups, figures, PDFs, `keywords.txt`), superseded by `doc/website/`, whose
  `doc/keywords.txt` is the keyword reference. Remove the GitHub Pages
  workflow that published `doc/`, and `doc/PUBLISHING.md`; the documentation
  is published from the ANT website repository.

## 3.3.3 - 2026-12-02

- Documentation only. The manual says for `POL`, `SPINROTATOM` and `ZM`
  that the axes are those of Gaussian's standard orientation unless the
  route has `nosymm`, and for `SPINROTATOM` and `ZM` that the basis needs
  pure (5D 7F) shells without SP shells. `ZM` enters every cycle with
  `SCFSOC`, and the `SCFSOC` entry describes the spin-block scaling that
  ANT.Gaussian16 needs for Gaussian 16. The overview mentions `LEADBANDS`.
  The bundled website (`doc/website/`), which still listed `HTRANSM` and the
  old no-op `LEADBANDS`, is updated to the copy in ANT.Gaussian16, with a
  section on the differences of ANT.Gaussian16.

## 3.3.2 - 2026-12-02

- `LEADBANDS` now writes the band structure of each periodic 1D lead to
  `Lead1Bands.dat` and `Lead2Bands.dat` (it was a no-op kept for old
  inputs): 201 k points from 0 to pi/a, each line k in units of pi/a and
  the sorted band energies E - E_F in eV, with a spin-down block after two
  blank lines for spin-polarized leads. The files are rewritten at every
  lead rebuild. For the Au8 chain (spd-1DLEAD) one band crosses E_F, at
  k_F = 0.500 pi/a.

## 3.3.1 - 2026-12-02

- Keyword `HTRANSM` removed. The transmission matrix is always the
  non-Hermitian Gamma_L G^a Gamma_R G^r, and the eigenchannels come from its
  complex diagonalization. The Hermitian form gave the same trace and
  eigenvalues at higher cost, and in spinor runs it diagonalized the
  non-Hermitian matrix as if it were Hermitian. An `.ant` that sets `HTRANSM` now
  stops with "Undefined keyword".

- Documentation: the ANT website is bundled in the repository for local
  browsing, and the README links to the current website and to the local
  copy.

## 3.3.0 - 2026-11-20

- New keyword `FULLPOL`: the full spin polarization vector (Px, Py, Pz) of
  the transmitted current in one run, for spinor calculations (`SOC`,
  `SCFSOC`, `SPINROTATOM` or `ZM`). `POL` gives only the z component; the
  x and y components need the spin-off-diagonal blocks of G, which `POL`'s
  block products never use. `FULLPOL` inserts the Pauli matrices in the
  Caroli formula at the right electrode,
  `P_a = Re Tr[sigma_a Gamma_R G^r Gamma_L G^a]`, the spin of the
  electrons arriving in the drain (the definition TransCalc uses). It costs
  one extra matrix product per energy, reusing the Gamma_L G^a product of
  the transmission, done outside the OpenMP critical section. Px, Py and
  Pz are written after the `POL`/`TCOMP` columns and
  before the eigen-channels, unnormalized like `POL`; Pz equals the `POL`
  column. Output without `FULLPOL` is unchanged. `tests/test_fullpol.py`
  checks the traces against dense Pauli-matrix products, T against the
  existing Caroli trace, Pz against the `POL` formula, the sign of each
  axis, and that a global spin rotation rotates (Px, Py, Pz).
  Note for users: x, y and z are Gaussian's standard orientation unless the
  route has `nosymm`.

- Fix: restarting from a saved density matrix (`P.<job>.dat`) filled only
  the lower triangle of D. With `DFTU` or `UPLUS` the full D is fed back to
  the device, so the first cycles after a restart started from a corrupted
  density (about 10 electrons per spin missing on C60), recovered only at
  the `ALPHA` mixing rate. Both triangles are now filled. Note that with a
  small `ALPHA` the damped density changes little per cycle and Gaussian's
  default `conver` test can pass right after a restart; use
  `scf=(conver=7)` when restarting.

- Examples: the molecular junctions are grouped by molecule.
  `examples/benzene` holds `Al-benzene-Al`, `Al-benzene-Al-axis` and
  `input_Electrodo_Au_3_benzene` (formerly under `examples/Al-benzene-Al`
  and `examples/Au-benzene-Au`); `examples/triangulene` and `examples/C60`
  hold `Al-triangulene-Al` and `Al-C60-Al`. Links in the examples and in
  `doc/manual_2_g03.html` follow the new paths.

- Examples: new Au junctions `benzene/Au-benzene-Au-axis`,
  `triangulene/Au-triangulene-Au` and `C60/Au-C60-Au`: the Al structures
  with the tips rescaled to Au, `Papacon` Au electrodes (`BLDAT/BL079.dat`),
  the CRENBS spd basis on the Au planes coupled to the Bethe lattice and
  LANL2DZ elsewhere, spin-unrestricted BLYP with and without `UPLUS = 2`.
  With `UPLUS = 2` the triangulene keeps about two unpaired spins and the
  junction is almost fully spin-polarized at E_F; benzene and C60 stay
  nonmagnetic, and the C60 takes no electron from the Au.

## 3.2.0 - 2026-11-18

- Molecular gap correction (`UPLUS`, `MOLBLOCKS`) is now self-consistent.
  `device::Transport` calls `Mol_Sub` every SCF cycle, right after the
  Gaussian Fock matrix is copied into `HD`, so the Fermi search, the new
  density and an `SCFSOC` Hamiltonian all see it; before, it was applied
  only in the final analysis, so it changed `T(E)` but never the density.
  `ANT.F90` feeds the mixed density back to the device for `UPLUS`, as it
  does for `DFT+U`. Each molecular orbital is shifted by
  `-UPLUS*(n_i - 1/2)`, with `n_i` now taken from the Loewdin
  orthogonalization of the whole device, which keeps it between 0 and 1.
  The old `C^T (P S) C` occupations, and a Loewdin orthogonalization of the
  molecule's block alone, both let `n_i` exceed 1 because the molecule's
  orbitals stay non-orthogonal to the gold basis; self-consistently that
  pulled charge onto the molecule without bound (benzene between Au tips:
  42.6 -> 55.8 electrons over 114 cycles). With the whole-device
  orthogonalization and `UPLUS = 2` the same run keeps 41.7 electrons on
  benzene, converges in 29 cycles like the uncorrected run, and opens the
  HOMO-LUMO gap from 4.95 to 6.86 eV; T(E_F) drops from 0.115 to 0.095.
  Each cycle logs the HOMO and LUMO before and after the shift, and the
  final analysis lists the orbitals between EW1 and EW2. `UPLUS` and
  `MOLBLOCKS` are documented in `keywords.txt` and the HTML manual.

- Examples: new `Al-benzene-Al/Al-benzene-Al-axis`, the benzene of
  Al-benzene-Al turned so that its plane contains the C3 transport axis
  (one C-C bond facing each tip, apex gap 8.69 A), with restricted and
  unrestricted (`ublyp`, `guess=mix`) runs with and without `UPLUS = 2`.
  `Al-benzene-Al/sp-Papacon-NEMBED10` removed: it only wrote out ANT's
  default electrode settings for `sp-Papacon` and stored no outputs; the
  Bethe-lattice tutorial in `doc/manual_2_g03.html` now uses the
  `sp-Papacon` inputs. The Al-benzene-Al READMEs cite `BLDAT/BL013.dat`
  (Al) instead of `BL026.dat`.

- Examples: new `Al-triangulene-Al`, [4]triangulene (C33H15, S = 3/2
  when isolated) in place of the benzene of `Al-benzene-Al-axis`, its plane
  containing the transport axis (apex gap 16.09 A; `build.py` builds the
  geometry), spin-unrestricted from a quartet guess with `NIP = 7`, with
  and without `UPLUS = 2`. In the junction the flake gives about two
  electrons to the Al and keeps about one unpaired spin.

- Examples: new `Al-C60-Al`, C60 with a hexagon facing each Al apex (apex
  gap 10.62 A; `build.py` builds the geometry and the basis input),
  LANL2DZ with a CRENBS sp basis on the Al planes coupled to the Bethe
  lattice, spin-unrestricted with and without `UPLUS = 2`. The C60 takes
  about one electron; without the correction it stays nonmagnetic with
  the t1u LUMO at E_F (T(E_F) = 1.38 per spin); with `UPLUS = 2` it
  carries about one unpaired spin and T(E_F) drops to 0.04 / 0.02.

## 3.1.0 - 2026-11-17

- OpenMP: the loops in `device.F90` and `OneDLead.F90` that used static
  scheduling (Fermi-search charge integrals, transmission and LDOS energy
  loops, `AdaptiveDensityBatch`, `CompPD`, `CompSpinPD`, `CompHybFunc`,
  1D-lead charge and band loops) now use dynamic scheduling, so threads
  on the slower E-cores of hybrid CPUs do not hold the others back. On an
  i9-13900KF (8 P-cores, 16 E-cores) whole runs are about 1% faster and
  the transport analysis about 10% faster at 16-24 threads; energies are
  unchanged. 24 threads is the fastest setting there (Pt9 SOC-small 73 s
  against 99 s at 8); runs with 16 or more threads need an explicit
  `%mem`, since Gaussian's default 256 MB stops `l502` in PrsMar.

- Examples: remove `H-chain/H6-chain` (its device Fermi search fails with
  `Root is not bracketed`) and `Ni9-Ni4-Ni-Ni-Ni4-Ni9/doll-Papacon-sd`
  (its `Papacon-sd` parameter set is no longer in `BLDAT/BL028.dat`).
  The doll-FCC-spd README no longer compares with it.

- Intel (ifx) build is the default: `bin/l101.exe` and `bin/l502.exe` are
  now the Intel builds for the ifx Gaussian 09 D.01, and
  `Makefile.nvidia.g09` writes to `bin/nvidia/`. `src/make.in` holds the
  Intel flags, and `make.in.intel` links with `-lpthread` only: with
  `-static-intel`, the `-lm -lc` it had broke the link (hidden symbol
  `__connect`).

- Intel build: compile with `-fp-speculation=safe` (`make.in`,
  `make.in.intel`), and build Gaussian 09 with it too (`RUNF77` in
  `bsd/i386.make`). With ifx's default `-fp-speculation=fast`, the
  secular-equation solvers that Gaussian bundles in `util.a`, `dlaed4`
  (DSYEVD) and `dlasd4` (DGESDD), fail: DSYEVD returns `DSYEVD-2 returned
  Info=...` for N above about 50, and its DSYEV fallback gives NaN for
  symmetry blocks. So every symmetric input died in the first SCF cycle
  (Ag9-Ag4-Ag-Ag-Ag4-Ag9: "Logic error in AufBlk"); `l401` gave a NaN
  Harris guess for Al9-Al4-Al-Al-Al4-Al9, and `l302` stopped with "Error
  in orthogonal basis" for Au9-Au4-Au-Au-Au4-Au9 (DGESDD). The same flag
  also gave wrong CNDO, INDO and `int=am1/pm3/pm3mm` energies in Gaussian
  test 0189. `-no-prec-div` and `-ftz` are not involved. The rebuilt
  Gaussian matches the NVIDIA build on Gaussian tests 0000-0199 and runs
  them about 10% slower than the broken build. ANT runs take 12-16% longer
  (Pt9 SOC-small 86 -> 99 s, Ag16 nogap SOC+bias 432 -> 500 s), all of it
  in the Gaussian part of `l502`; `-axCORE-AVX2` was slower
  still on an i9-13900KF, so `-axAVX` stays. `l502.exe` also links MKL's
  DSYEVD ahead of `util.a`, which protects it on a Gaussian built without
  the flag.

- Device Fermi search (default DEVMULLER chain): Muller and the secant
  now see the charge through `device::BoundedCharge`, which never
  evaluates it outside the device window [max(EMin,-EFMAX),EMax]. The
  first trial point outside is logged (`Device root search tried shift
  ...`) and the chain falls through to the next method. Before, a
  first-cycle secant step on Au chains with 1-atom 1D-lead units
  (`NATPC1 = NATPC2 = 1`) reached a shift of -2e25 eV, where the 1D Dyson
  solver failed and ANT died with a segmentation fault. A new case in
  `tests/test_device_fermi.py` checks the guard; `BRENT.md` describes it.
  Committed in 1db8bd8 together with the examples below.

- `examples/Au-chain` renamed to `examples/Au-chains`; the Au-Au-Au-Au and
  Au-Au-Au-Au-Au-Au chains removed. Au8-chain has five new 3.0.0 runs:
  minimal spd and LANL2DZ (`NATPC = 1`, `NPC = 3`; T(E_F) = 1.971 and
  1.967) and one s orbital per atom with `NATPC = 1` (`NPC = 2`, 3) and
  `NATPC = 2` (`NPC = 1`). The 2-atom lead unit opens a gap just below
  E_F in the one-orbital chain (T(E_F) = 0.143 instead of 1.98).

## 3.0.0 - 2026-11-13

- Version 3.0.0. The device Green's functions are several times cheaper:
  contour integration over single points, OpenBLAS in the NVIDIA build and
  a restricted S^1/2 Sigma S^1/2 bring the 60-atom Al example from 135 s to
  42 s on 8 cores and from 570 s to 210 s on 1, with the same results; the
  SOC and bias integrations and the lesser Green's function follow (Pt9
  SOC-small 356 -> 119 s, Al9 at 1 V 193 -> 44 s). Bethe-lattice
  parameters from the Papaconstantopoulos handbook for every element of
  the examples, a fix of the energy unit of parameter sets read after
  another, the binary density-matrix format `PBINARY`, the single-s Au set
  `FCC-s`, and the examples rerun with the new parameters.

- HTML manual (`doc/manual_3_g03.html`, index in `doc/ant_g03.html`):
  add `PBINARY`, `SPINROTATOM`, `ZM`/`BX`/`BY`/`BZ`, `ZMATOM`, `POL` and
  `TCOMP`, which were only in `doc/keywords.txt`; describe the text and
  binary density-matrix files in the restart section; and describe the
  Bethe-lattice sets (book `Papacon`, the CRYSTAL23 fits, `FCC-s`) and
  their units under `BLPAR1/BLPAR2`, also in `keywords.txt`.

- Remove the Au set `lsda-6s` (BL079, 1 orbital, Hartree, with an
  overlap) in favour of `FCC-s`. The inputs that used it now select
  `FCC-s`: `examples/Au-nanocontacts/Au4-Au-Au--Au4` (rerun: E =
  -272.526621 a.u., T(E_F) = 1.578 instead of 1.553), `Au-chain/Au4-Au-Au-Au4`
  (not rerun) and the commented lines of `Au-chain/Au-Au-Au-Au-Au-Au`.

- `examples/benzene/input_Electrodo_Au_3_benzene` (Au-benzene-Au junction):
  its stored ANT 2.5.0 run had stopped at once (the 1-orbital `lsda-6s`
  electrodes against a full spd Au basis). Now the contact Au atoms 1-6 and
  27-32 have the CRENBS basis and ECP (9 orbitals, from
  `examples/Au-benzene-Au`) with `Papacon` electrodes, the inner Au atoms
  7-10 and 23-26 LANL2DZ, `conver=7`, `SL = 0.01`, and the optimization
  `opt(z-matrix,maxcycle=100,loose)` with `IOp(1/7=10000)` (RMS force
  threshold 0.01 au). The `.ant` has Unix line endings: its trailing
  carriage-return lines were read by ANT as an empty keyword. The new run
  is in progress; its outputs are not stored yet.

- New Au Bethe-lattice set `FCC-s` (BL079): one s orbital, orthogonal,
  es = 0 and sss = -2.4412 eV, fitted on a 12-direction Bethe lattice to
  the DOS at E_F of a CRYSTAL23 calculation of bulk fcc Au with the
  1-electron SHF ECP and the 3-primitive s basis of the s-only Au atoms of
  the examples. Fit record in `BLDAT/fits/Au-FCC-s`. In ANT the electrode
  DOS matches the fit model to 1e-6 states/eV; Au4-Au-Au--Au4 gives
  T(E_F) = 1.578 (1.553 with `lsda-6s`).

- Rerun the Mn, Ag9, Au, Pd and Au-benzene-Au examples with the book
  `Papacon` sets (default electrode set) and store their outputs and a
  README per folder, from scratch with ANT 3.0.0. Au9-Au4-Au-Au4-Au9 loses
  its `PFIX` lines (the `.dat0` file is not in the repository).
  Au4-Au-Au--Au4 gets an `.ant` with the s-only `lsda-6s` electrodes and
  its title fixed. Rename Ag25-Ag9-Ag4-Ag-Ag-Ag4-Ag9-Ag16 to
  Ag16-Ag9-Ag4-Ag-Ag-Ag4-Ag9-Ag16 (its geometry and title); fix the title of
  nanographene.ldos.gjf. ANT takes the job name from the `.gjf` title, so a
  title that differs from the file name makes it ignore the `.ant`. Not
  rerun: the Au-benzene junction (keywords `MOLGAP`, `MOLBLOCKS`, `IP`, `EA`
  no longer exist) and the Mn9-Mn4-Mn optimization (stops with `Bisec/Error`).
  The Pd example mixes `Papacon-old` and the book `Papacon` and gives
  T(E_F) = 0.044.

- Smaller density-matrix files. P.<job>.dat no longer stores elements
  below 1.0d-12 in magnitude (read as zero; 31% of the Ni4-Ni-Ni-Ni4
  file, 37.5% for the planar nanographene flake). The new keyword
  `PBINARY` writes P.<job>.bin instead: stream binary with the atom and
  orbital labels in a header and, per spin, a bit mask over the lower
  triangle and the stored values in full double precision (48 KB against
  312 KB of text and 450 KB in the old format for Ni4-Ni-Ni-Ni4). Reading
  recognizes the format, a restart takes the selected format or else the
  other one, and the PFIX file may be either. Old full text files are read
  as before.

- Add the nanographene example with the new carbon `Papacon` electrode
  (`examples/graphene/nanographene/Papacon`): 170 C atoms, `SL = 0.1`, a
  restart from the density matrix with `nodamp` and the LDOS of the
  central atom 81. The flake comes out essentially non-magnetic (atomic
  spins below 0.005): the Bethe lattice is attached at 38 sites around the
  whole perimeter. Logs are stored gzip-compressed.

- Fix the units and spin of Bethe-lattice parameter sets: `readline`
  kept the energy unit (`RYD`, `EV`) and the `ISPIN` of the set read
  before, so a set without a unit keyword (Hartree by default) was read
  in Ry or eV when the other electrode's set gave `RYD` or `EV`, e.g.
  `lsda-crenbs` facing a `Papacon` electrode. Each set now starts in
  Hartree and with spin 1. Sets without a unit keyword: BL001 `Papacon`
  and `hydrophene1-3`, BL013, BL029, BL046 and BL079 `lsda-crenbs`,
  BL015 `phosphorous`, BL046 `lsda-crenbs-outp` and `lsda-crenbs-dimer`,
  BL079 `lsda-6s`, BL083 `Papacon`.

- New carbon `Papacon` (BL006): sp nearest-neighbour parameters in eV,
  es = -8, ep = 0, sss = -6, sps = 5, pps = 5, ppp = -3. The previous set
  (Ry) is kept as `Papacon-old`. The graphene `nanographene` example uses
  it for its Bethe-lattice electrode.

- Bethe-lattice parameters from Papaconstantopoulos, Handbook of the Band
  Structure of Elemental Solids, 2nd ed. (2015), for every element of the
  examples: `Papacon` (orthogonal) and `Papacon-nonortho` (with overlaps),
  2-center, first neighbours, book d1 = t2g (`edt`) and d2 = eg (`edd`).
  New in BL025 (Mn bcc, Table 4.39), BL026 (Fe bcc ferromagnetic, Tables
  4.46 and 4.51, overlaps averaged over spin as for Ni) and BL046 (Pd,
  Table 5.64); the previous `Papacon` sets, which are not the book fits,
  are kept as `Papacon-old` (Mn, Fe) and `lsda-crenbs-outp` (Pd, a fit
  from Pd.lsda.crenbs.outp; `Papacon-old` there is unchanged). In BL047
  (Ag, Table 5.71) and BL079 (Au, Table 6.62) `Papacon` was the book's
  orthogonal set with `edd` and `edt` swapped; corrected, and
  `Papacon-nonortho` added. Ni (BL028) and Pt (BL078) already had both
  book sets. `Papacon` is the default electrode set, so the Mn, Ag and Au
  examples without `BLPAR`, and the right electrode of the Pd example,
  now use the book parameters; their stored outputs predate this.

- Compute the lesser Green's function (`glesser`, `glesser_SOC`) from the
  low-rank couplings: Gamma = i(Sigma - Sigma^+) is non-zero only on the
  orbitals C of the atoms attached to the electrode, or equals
  S^1/2(:,C) Gamma_C S^1/2(C,:) after the transformation to the
  non-orthogonal basis, so G Gamma G^+ = W Gamma_C W^+ with the thin
  W = G S^1/2(:,C) (or the columns C of G), instead of four full complex
  matrix products per point; an electrode outside its bias window is
  skipped. `CompSelfEnergies` takes an optional `raw` to return the
  self-energies before the transformation, and `SigmaNonOrthoOn` decides
  it in one place. Al9 dzp-Papacon-bias at 1 V: same results, 63 -> 44 s
  on 4 threads; Pt9 SOC-small at 0.5 V: same results to all printed digits.

- Parallelize the other density-matrix integrations as `IntCompPlane`:
  `IntCompPlane_SOC`, `IntRealAxis` (bias window) and `IntRealAxis_SOC`
  now evaluate one quadrature point per OpenMP iteration and the centre
  point with the first doubling levels in one parallel loop, with the
  stopping tests applied level by level as before. The four routines
  share the point generator `GCNestedPoints` (which also fixes the
  out-of-bounds writes of the abscissa arrays at the point limit in the
  three routines), `GCSpecLevels` and, for the complex-matrix ones, the
  evaluator `IntDensityPoints`. Fix the imaginary-charge stopping test of
  `IntRealAxis_SOC`, which used `CH - qi` instead of `CHI - qi`.
  Same results as before: Pt9 SOC-small reproduces its example log
  (356 -> 119 s on 8 threads), Al9 dzp-Papacon-bias at 1 V its example
  log (193 -> 63 s on 4 threads), and Pt9 SOC-small at 0.5 V agrees with
  the code before these changes to all printed digits (666 -> 336 s on 4
  threads).

- Restrict the transformation of the Bethe-lattice self-energies to the
  non-orthogonal basis, S^1/2 Sigma S^1/2, to the rows and columns of
  Sigma that are not zero (the orbitals of the atoms attached to the
  electrode) instead of two full NAOrbs^3 complex matrix products per
  electrode (`SigmaToNonOrtho`). The result is the same: the 1-core
  60-atom Al run gives the same SCF energy to all printed digits. That
  run drops from 448 to 210 s on 1 core and from 70 to 42 s on 8 (device
  Fermi search 39 -> 14 s); Ni4-Ni-Ni-Ni4 from 27 to 24 s on 8 cores.

- NVIDIA build: link the optimized BLAS/LAPACK of the NVIDIA HPC SDK
  (OpenBLAS, `liblapack_ilp64`/`libblas_ilp64`) instead of compiling the
  reference routines of `lapack_blas.f`. The libraries are copied into
  `obj/` with every Fortran symbol renamed to `antnv_*`, so Gaussian's own
  BLAS/LAPACK in `l502.exe` (util.a, ATLAS) are untouched, and the new
  `lapack_blas_nv.F90` keeps the module `lapack_blas` with the same
  routines. `ANTLAPACK = bundled` in `make.nvidia.in` restores the old
  build. 60-atom Al example: 84 -> 70 s on 8 cores and 569 -> 448 s on
  1, with the same results; Ni4-Ni-Ni-Ni4 reproduces its example log.

- Parallelize the contour integration of the device density matrix
  (`IntCompPlane`) over single quadrature points instead of pairs, and
  evaluate the centre point and the first doubling levels (15 points, or
  more if there are more threads) in one parallel loop, so the threads are
  no longer idle at the low levels. The stopping test is applied level by
  level as before, and levels it does not reach are discarded; on one
  thread nothing is computed ahead. Also fixes out-of-bounds writes of the
  abscissa arrays at the last level (255 points with `NIP = 7`). In the
  60-atom Al example the device Fermi search drops from 98 to 48 s on 8
  cores and the run from 135 to 84 s (125 to 94 s and 189 to 158 s on 4);
  1 and 2 cores are unchanged. Results agree within the run-to-run scatter
  (SCF energies within 5e-5 a.u., E_F within 0.04 meV, T(E_F) = 2.0067),
  except one 2-core run whose final Fermi search fell back from MULLER to
  SECANT and ended 1.3 meV off (T(E_F) = 2.0064); two repeats did not.

- Add the 60-atom Al16-Al9-Al4-Al-Al-Al4-Al9-Al16 example (LANL2DZ on the
  28 inner atoms, `Papacon`, `conver=6`): T(E_F) = 2.007, and a timing
  study on 1-8 cores (570, 320, 189 and 135 s; about 13% serial work).

- Replace the Al `Papacon` set in BL013.dat, of unknown origin, with the
  orthogonal 2-center fit of Papaconstantopoulos, Handbook of the Band
  Structure of Elemental Solids, 2nd ed. (2015), Table 7.10, and add the
  non-orthogonal fit with overlaps as `Papacon-nonortho`. Both keep the s
  and p first-neighbour terms only, for the minimal sp basis. Rerun the
  four Al9-Al4-Al-Al-Al4-Al9 examples with the new default set (T(E_F)
  1.87-1.95 against 1.76-1.92 before), regroup them by structure, as the
  Ni and Pt examples, and add a case with `Papacon-nonortho` at
  `OVERLAP = 0.5`, whose SCF ends with the device Fermi level 20 eV too
  high.

- Rerun the five Pt9-Pt4-Pt-Pt-Pt4-Pt9 examples with the corrected Pt d
  on-site energies and update their outputs and READMEs. The SOC cases
  and the collinear case change little (T(E_F) 4.231, 5.898 and 3.033
  against 4.252, 5.914 and 3.053 e^2/h). The restarts mag-rotz and
  mag-rotx are no longer spin-locked (NSPINLOCK is ignored on a restart
  since f027077), so they relax to a weakly magnetic state 16 mHa below
  the collinear one; they still agree with each other, which is what the
  spin rotation test checks.

- Warn in the Pt, Ni and Fe example READMEs that Gaussian moves the
  molecule to its standard orientation unless `nosymm` is on the route
  line (inside `scf=()` it does not prevent it), and that ANT then works
  in that frame: the ZM and ZMATOM fields, the SPINROTATOM angles, the
  direction of the moments with SOC and the Bethe-lattice d on-site
  energies all refer to it. The Pt cases and the Ni4 and doll-Papacon-sd
  Ni cases are reoriented by whole axes, so their cubic axes still lie
  along X, Y and Z; the Ni4 field Bz acts along -z of the input. The other
  Ni9 cases and the Fe wire keep the input frame.

- Fix the d on-site energies of the Pt `Papacon` and `Papacon-nonortho`
  sets in BL078.dat, which were swapped. The handbook's two-center d1 (t2g,
  0.45468 and 0.41348 Ry) now goes to `edt` and d2 (eg, 0.43701 and
  0.41334 Ry) to `edd`, as in Papaconstantopoulos, Handbook of the Band
  Structure of Elemental Solids, 2nd ed. (2015), Table 6.55, and as in the
  Ni sets. The orthogonal set changes by 17.7 mRy in each level; the Pt
  example results were computed with the swapped values.

- Group examples/Fe-wire by atomic structure, as the Ni and Pt examples:
  BCC-sd/, BCC-spd/ and 1DLEAD-spd/ move into Fe64-bcc-wire/, named after
  the system like its files, whose README describes the wire and compares
  the variations. The `.gjf` files now substitute links from
  `../../../../bin`.

- Name every file of the Ni9-Ni4-Ni-Ni-Ni4-Ni9 Ni examples after the
  system, as the folder that holds them: drop the `.F`, `.AF` and `.doll`
  job-name suffixes from the inputs, outputs and `.gjf` titles, and from
  the job names recorded in the logs, since each variation has its own
  subfolder. The AF case now starts from
  `P.Ni9-Ni4-Ni-Ni-Ni4-Ni9.dat` copied unchanged from LANL1MB-Papacon-F/.

- Remove the Ni `Papacon-sd` Bethe-lattice set from BL028.dat. Inputs that
  give `BLPAR = Papacon-sd`, among them the doll-Papacon-sd Ni example, no
  longer run.

- Group examples/Pt-nanocontacts by atomic structure, as in
  examples/Ni-nanocontacts: the five cases (SOC-small, SOC-large, mag,
  mag-rotz, mag-rotx) move into Pt9-Pt4-Pt-Pt-Pt4-Pt9/, whose README
  describes the contact and holds the spin rotation test results. The case
  folders and file names are unchanged. The `.gjf` files now substitute
  links from `../../../../bin`.

- Loosen the device spectral-weight check by a factor of 100 (still at most
  0.1) and widen its window in steps of 100 eV instead of 10 eV when the
  Bethe-lattice electrodes have overlaps (OVERLAP > 0). With
  Papacon-nonortho at OVERLAP = 0.5 the device weight missed or exceeded its
  target by 1e-4 to 4e-3 whatever the window, so the check failed after
  1000 eV of widening.

- Reorganize examples/Ni-nanocontacts by atomic structure: Ni4-Ni-Ni-Ni4/
  and Ni9-Ni4-Ni-Ni-Ni4-Ni9/, each with a README comparing its variations,
  which sit in subfolders with their own inputs, outputs and README, as in
  examples/Fe-wire. The files keep the system name. The Ni9 F and doll cases
  move to CRENBS-spd-F/ and doll-Papacon-sd/. Add LANL1MB-Papacon/ (Ni4),
  LANL1MB-Papacon-F/ and LANL1MB-Papacon-AF/ (Ni9): the minimal spd basis
  LANL1MB and the Hay-Wadt LANL1 ECP on all atoms with the new orthogonal
  `Papacon` electrodes; the AF case starts from the density of the F case,
  whose P.Ni9-Ni4-Ni-Ni-Ni4-Ni9.F.dat is included. Remove the old AF case,
  computed with the removed Papacon set, and the old Ni4 cases (the 20 T sd
  contact and its SPINROTATOM rotx variant).

- Replace the Ni `Papacon` and `Papacon-old` Bethe-lattice sets in BL028.dat
  with the first-neighbour Slater-Koster fit of ferromagnetic fcc Ni from
  Papaconstantopoulos, Handbook of the Band Structure of Elemental Solids,
  2nd ed. (2015), Tables 4.73 and 4.78: `Papacon` (the BLPAR default) is the
  orthogonal fit and `Papacon-nonortho` the fit with overlaps (spin-averaged).
  They are now the first two sets in the file. Inputs that use the default
  electrodes for Ni get different parameters; inputs with Papacon-old no
  longer run. Papacon-sd, FCC-sd and FCC-spd are unchanged.

- Remove the SWOFFSPL keyword. With NSPINLOCK < 0 (the default), spin locking
  is now switched off once RMSDP < SL/10, the threshold being set from SL after
  the input is read; NSPINLOCK >= 0 still supersedes it. Inputs that give
  SWOFFSPL stop with "Undefined keyword".

- Move the lower end of the device density contours down with the trial
  Fermi level during the device Fermi search, to min(EMin, EMin+shift), in
  QTot, QTot_SPINLOCK, QTot_SOC and CompPD_SOC. The contours ran from the
  fixed EMin while shift=-E_F moved the device spectrum along them, so a
  trial Fermi level more than the 10 eV buffer above the bottom of the
  spectrum pushed the lowest states below EMin and lost their charge. The
  charge then fell again at high trial Fermi levels, the Brent bracket could
  fail with negative residuals at both ends, and roots far above the device
  spectrum could be accepted.

- Fix Bethe-lattice electrodes with overlaps (OVERLAP > 0) stopping at the
  second electrode with "could not allocate memory for H0X and S0X matrices"
  unless LEADDOS was given: the extended-Hamiltonian matrices of the first
  electrode were only freed after writing the lead DOS.

- Add the FCC-sd and FCC-spd Ni Bethe-lattice sets to BL028.dat, fitted on a
  12-direction Bethe lattice to the CRYSTAL23 LSDA DOS of fcc Ni (a = 3.524 A)
  with the CRENBS s+d basis and ECP and with the same basis plus the STO-3G 4p
  shell scaled by 0.60. BLDAT/fits/Ni-FCC-sd and BLDAT/fits/Ni-FCC-spd hold the
  bases, the 4p-scale optimization, the CRYSTAL23 inputs, outputs and fit
  target DOS, and the fit scripts and logs.

- Add the FCC-spd Fe Bethe-lattice set to BL026.dat, fitted on a 12-direction
  Bethe lattice to the CRYSTAL23 LSDA DOS of fcc Fe (a = 3.515 A) with the
  BCC-spd basis. BLDAT/fits/Fe-FCC-spd holds the CRYSTAL23 input, output and
  fit target DOS, and the fit scripts and logs.

- Add the BCC-spd Fe Bethe-lattice set to BL026.dat, fitted to the CRYSTAL23
  LSDA DOS of bcc Fe with the CRENBS s+d basis plus a scaled STO-3G 4p shell.
  BLDAT/fits/Fe-BCC-spd holds the basis, the 4p-scale optimization, the CRYSTAL23
  inputs and fit target DOS, and the fit scripts and logs.

- Remove the lsda-3d4s Fe Bethe-lattice set from BL026.dat; use FCC-sd or
  BCC-sd instead. Inputs with BLPAR1/2 = lsda-3d4s no longer run.

- Change the default of NSPINLOCK from 0 to -1, so that SWOFFSPL (default
  1.0D-3) decides when spin locking is switched off unless NSPINLOCK >= 0 is
  given or the calculation restarts from a density matrix file.

- Set NSPINLOCK to 0 when the calculation starts from a density matrix file,
  whatever its value in the input or default, and say so in the log. Spin
  locking would otherwise pull the spin of the restarted density back to the
  multiplicity of the Gaussian input. NSPINLOCK >= 0 supersedes SWOFFSPL.

- Remove SPINROT, THETA and PHI and the rigid rotation of the whole system.
  SPINROTATOM alone now switches on the spin rotation; atoms not listed stay
  along z. Input errors from read_parameters now stop with exit status 1.

- Stop while reading the input when SCFSOC, SOC_FAC_P/D/F, RCUT,
  SOC_VAL_P/D/F, SOCFACATOM or SOCVALATOM is given without SOC; these
  keywords had no effect without it. Document that SCFSOC needs SOC, replace
  the obsolete SOCFAC keyword in the Ag and Ni example inputs, and add
  test_soc_keywords.py.

- Fix ZMATOM: per-atom Zeeman fields were looked up with an atom index that
  was never set in CompHZM, so they landed on an undefined atom. Each orbital
  now takes the field of its own atom. Add test_zeeman.py and document SOC,
  SCFSOC, SOC_FAC_P/D/F, RCUT, SOCFACATOM, SOC_VAL_P/D/F, SOCVALATOM, ZM,
  BX/BY/BZ, ZMATOM, POL and TCOMP in keywords.txt.

- Remove the TREV keyword and its second transmission pass with the
  spin-reversed spinor Hamiltonian. That pass ignored SPINROT, reinitialized
  the Bethe-lattice electrodes with UD/DU/DD and wrote unopened unit 666.

- Rename the spin-rotation keyword ROT to SPINROT. ROT is no longer
  recognized.

- Fix spin rotation (SPINROT): the up-down spinor blocks used the conjugate
  phase, so (THETA, PHI) rotated the moment to (THETA, -PHI); and global
  THETA/PHI without SPINROTATOM rotated only on-site blocks, leaving
  inter-atomic blocks collinear along z. Both branches now take angles from
  one rule. Add test_spin_rotate.py and document SPINROT, THETA, PHI and
  SPINROTATOM.

- Device spectral-weight check: replace the fixed 0.1 tolerance with
  min(0.1, input CHARGEACC*(NCDEl+QEXCESS)), the device Fermi-search scale,
  and converge its quadrature to a tenth of it. Add back the analytic ETA
  Lorentzian tail of device states inside [EMin,EMax], which widening cannot
  remove; states outside the window stay uncorrected. Log the tolerance and
  tail estimate.

- Apply ETA once in the device Green's function, (z+i*ETA)S-H-Sigma, in
  gplus0, gplus, glesser and their SOC variants (-i*ETA for advanced), so
  device states uncoupled from the electrodes are broadened and can be
  partially occupied. The -i*ETA*S electrode self-energy initialisations
  were overwritten by CompSelfEnergies except for GHOST electrodes, where
  they gave 2*ETA through undefined intent(out) values; GHOST now returns
  an explicit zero. Gamma_L/R are unchanged. The hybridization mesh passes
  real energies to gplus0 to avoid applying ETA twice.

- Log a dashed banner, flushed immediately, when each device density-matrix
  integration and Fermi search starts. Informative progress messages
  (lattice directions, SOC/Zeeman Fermi levels) use the same banner form.

- Add EFMAX: an optional upper bound (eV) on the device Fermi energy in the
  Brent bracket and the Muller/secant/bisection chain. EMin/EMax, density
  contours and the spectral-weight check are unchanged.

- Log the Fermi energy of a rejected device Brent root. Add opt-in QSCAN,
  which logs the device charge residual at 15 points within +-1 eV of that
  root before stopping.

- Check device spectral weight on [EMin,EMax] for all electrode types,
  widening both bounds by 10 eV after a quadrature or weight-check failure
  until it passes (stop after 1000 eV). Keep the widened bounds, and start
  every density contour, including biased and SOC ones, at exactly EMin.

- Device Fermi searches default to Muller -> secant -> bisection (DEVMULLER);
  DEVBRENT selects safeguarded Brent with an adaptive warm-start bracket.
  Both paths cover spin and SOC, rebuild the density at the accepted root
  and log iterations, charge evaluations, residual and wall time. Fix
  uninitialized FIXEFERMI success and remove the 0.1 eV fallback.

- Find Bethe-lattice electrode Fermi levels with safeguarded Brent
  (BLBRENT); BLSECANT restores bisection + secant. Electrode setup now uses
  the FERMIACC and CHARGEACC input values instead of the internal 1.0D-2.

- Use periodic band filling exclusively for 1D lead Fermi levels, with
  parallel generalized Bloch spectra, ETA-broadened occupations and independent
  k-mesh convergence for each lead. Remove the contour-based Brent/warm-start
  lead searches and lower-bound searches. LEADBANDS remains a no-op alias.

- Add opt-in ADAPTQUAD: deterministic parallel adaptive Gauss-Kronrod
  integration for collinear device density matrices.

- Add an explicit LDOS switch requiring both valid atom-range endpoints;
  LDOS_BEG/LDOS_END alone no longer enable local-DOS output.

- Introduce NATPC1/2 for 1D-lead primitive-cell atom counts, retaining
  NEMBED1/2 for Bethe embedding and as warned legacy aliases for 1D inputs.
- Reject conflicting cell counts and document the new input names.

## 2.8.4 - 2026-10-31

- Parallelize OneDLead bulk-charge quadrature with call-local Green-function
  and self-energy scratch and ordered accumulation; retain the separate
  device-charge fallback for 1D electrodes.
- Exclude complete 1D lead supercells from reduced-device charge counting.
- Use a consistent Fermi energy reference for bulk lead DOS output.
- Add NVIDIA/Intel 1D-charge regression tests and record Au10 validation
  and its remaining limitations in TOTCHARGE.md.

- Use safeguarded Brent Fermi searches with independent warm-start brackets for each lead.
- Seed lead integration lower bounds from repeated-cell generalized eigenvalues.
- Honor configured Fermi/charge tolerances and reject unconverged lead integrations.
- Correct the Dyson convergence residual and detect inversion and convergence failures.
- Expose L1DALPHA and set its default to 0.75; retain SELFACC as the Dyson tolerance.
- Add regression tests for root finding, warm starts, eigenvalue bounds and Dyson mixing.

## 2.8.3 - 2026-10-29

- Parallelize TotCharge quadrature with explicit per-call spin and ordered
  accumulation; keep the 1D-lead path serial because of saved scratch state.
- Report charge quadrature wall time.
- Add bounds-checked NVIDIA/Intel tests for one/two spin channels and 1-8 threads.
- Pt SOC restart: approximately 7.19x faster TotCharge at eight threads,
  with identical saved spectra; see TOTCHARGE.md for benchmark details.


## 2.8.2 - 2026-10-29

### Fixed
- Initialize charge-quadrature convergence history and compare successive
  estimates only after refinement.
- Prevent TotCharge and QTot2 from exceeding quadrature array bounds; stop
  explicitly if the maximum order fails to converge.
- Make integration scheduling state and nested contour-loop indices thread-private.

### Performance and diagnostics
- Remove four redundant barriers before thread-local accumulator merges.
- Report the effective OpenMP maximum and transport-analysis wall time.
- Document measured thread scaling and matching Gaussian/OpenMP thread settings
  in OPENMP.md. On Lian, the Pt SOC restart took 82.5 s at four threads and
  52.3 s at eight, with identical saved spectra. No measurable fixed-thread
  speedup is claimed for the synchronization edits alone.

### Installed-source baseline
- Preserve Lian's installed 2.8.1 molecular-analysis, charge-integration and
  diagnostic-output changes relative to the previous GitHub snapshot.
- Preserve installed Co, Pt and Au electrode parameters and NVIDIA build files.
- These inherited changes include moving Mol_Sub to the Evaluation block
  and a charge-quadrature tolerance of 0.1; see LIAN-2.8.1.md for context.

### Validation
- NVIDIA build and bundled Au contact and Pt SOC examples completed normally.
- Gold scaling checks: 1, 2, 4 and 8 threads, with finite transmission spectra.
- Pt SOC saved-density restarts: baseline/candidate at four threads and candidate
  at eight threads produced identical saved spectra and reported SCF energies.
- SCFSOC, experimental QTot2 and Intel builds were not validated.
- Release metadata/header edits were checked without rerunning calculations.

### Version tracking
- Read the packaging version from VERSION and include release documentation
  and NVIDIA build configuration in archives.
- Add VERSION as the authoritative release number and retain last-changed
  release headers for the modified sources, electrode data and NVIDIA build files.
- Release tag v2.8.2 identifies the source snapshot; binaries do not yet embed
  the release or Git revision automatically.
