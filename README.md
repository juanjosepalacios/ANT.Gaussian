# ANT.Gaussian (3.3.3)

ANT.Gaussian09 combines Gaussian09 electronic-structure calculations with ANT’s Landauer and non-equilibrium Green’s function transport framework. This repository contains the Gaussian09 implementation; its repository name remains **ANT.Gaussian**.

## Website and documentation

Visit the [ANT website](https://juanjosepalacios.github.io/ANT/) for ANT.Gaussian09, ANT.Gaussian16 and the upcoming ANT.Crystal.

| Section | Online | Local copy |
| --- | --- | --- |
| Overview | [Read](https://juanjosepalacios.github.io/ANT/doc/ant_g03.html) | [Open](doc/website/doc/ant_g03.html) |
| Installation instructions | [Read](https://juanjosepalacios.github.io/ANT/doc/manual_1_g03.html) | [Open](doc/website/doc/manual_1_g03.html) |
| Keyword reference | [Read](https://juanjosepalacios.github.io/ANT/doc/manual_3_g03.html) | [Open](doc/website/doc/manual_3_g03.html) |
| Input files | [Read](https://juanjosepalacios.github.io/ANT/doc/input_files_g03.html) | [Open](doc/website/doc/input_files_g03.html) |
| Publication and citation | [Read](https://juanjosepalacios.github.io/ANT/doc/publications_g03.html) | [Open](doc/website/doc/publications_g03.html) |
| Example outputs | [Read](https://juanjosepalacios.github.io/ANT/doc/examples_g03.html) | [Open](doc/website/doc/examples_g03.html) |

To browse locally, open **[doc/website/start.html](doc/website/start.html)** in a web browser for the ANT.Gaussian09 documentation, or [doc/website/index.html](doc/website/index.html) for the ANT home page. No server is required. Bundled pages, figures and example inputs work offline; external repositories and package downloads require internet access. The local website is a snapshot of the ANT website, whose commit `doc/website/README.txt` records. Before each release, refresh it with `tools/sync-website.sh` (latest website) or `tools/sync-website.sh <ref>` (a website branch, tag or commit), review the changes and commit them, so that the copy in the release matches the website at that point.

ANT.Gaussian16 uses a separate Python/GauOpen interface and has its own installation, input-file and output-example pages. Its source repository remains private. The shared overview and keyword reference explain the relationship between both implementations.

## Version and source history

********************************************************************************
Release versions are recorded in VERSION. See CHANGELOG.md for release notes.
For exact source history use Git commits; release tags identify snapshots.
The master header in src/ANT.F90 records the current release. Changed source
files carry the release in which they last changed; unchanged modules retain
their existing headers. Record the commit and any uncommitted changes with
calculation results. Build-time Git metadata is not yet embedded in the binary.
********************************************************************************

## Periodic 1D leads in 2.8.4

Fermi levels are found exclusively by periodic band filling, independently
for each lead. Parallel generalized Bloch diagonalizations include every
coupling through NPC. ETA-broadened occupations and k-mesh refinement must
satisfy both CHARGEACC and FERMIACC. No lead charge-contour or lower-bound
search is performed. LEADBANDS writes the lead bands to Lead1Bands.dat and
Lead2Bands.dat.

For 1D leads, NATPC1 and NATPC2 specify atoms in the chosen repeated unit.
With NPC=1, this unit must be large enough that hopping and overlap to
second-neighbor units are negligible. The smallest primitive cell is not
sufficient when these couplings remain appreciable, even if the Dyson
solver converges. Increase NATPC to group primitive cells and verify
convergence of lead DOS and transmission with the repeated-unit size. NEMBED1/2 retain
their Bethe-lattice meaning. Older 1D inputs using NEMBED1/2 remain accepted
with a warning; conflicting old and new values are rejected.

The default Dyson mixing is L1DALPHA=0.75; override it in the .ant input.
SELFACC=1.0d-6 controls the mean absolute unmixed Dyson residual.
L1DALPHA is separate from density mixing ALPHA.
FERMIACC (eV) and CHARGEACC (electrons per primitive cell for 1D leads)
have input defaults of 1.0d-5. SCF accuracy adaptation can loosen these
targets; FULLACC retains input accuracy from the first cycle.

The device Fermi search uses [safeguarded Brent iteration](BRENT.md),
with a final charge check and density evaluation at the accepted root.

For an opt-in integration alternative, see [adaptive contour quadrature](ADAPTIVE_QUADRATURE.md).

See [band filling](BAND_FERMI.md),
[Dyson mixing benchmarks](DYSON_MIXING.md) and
[the keyword reference](doc/website/doc/keywords.txt). Historical release notes follow.

It works both with intel (ifx) and NVIDIA (PG) compilers. No need to maintain 
two versions.  Just set your enviroment variables.

********************************************************************************
                           For Intel installations:
********************************************************************************

Set the following environment variables in our .bashrc, .profile, .bash_profile:

export MKL_NUM_THREADS=1
ulimit -s unlimited
export OMP_STACKSIZE=2G (*)

* May a require larger value as your input system and basis sets become larger **
********************************************************************************
                              Release 2.8.1 
Main new Features:

- Molecular DFT+U selfconsistency
- Various attempts at making 1DLeads work, but are unsatisfying at this point
********************************************************************************
                              Release 2.8.0 
Main new Features:

- SOC implementation has beed revised and fixed. Now Yukawa potential actually works
- SOC keywords have been changed for clarity
- SCFSOC seems to work, at least if the magentization points in the z direction since
  the magnetic density matrix is real in this case.
********************************************************************************
                             Release 2.7.2                  
Main new Features:

- SCFSOC implementation only for the real part of the spin diagonal blocks (added by Wynand)
- Added feature to fully reverse the magnetization based on the Hamiltonian,
  not on the density matrix (not fully tested)
********************************************************************************
                             Release 2.7.1                  
Main new Features:

- Implementation of 1D electrodes (at least preliminary tests are satisfactory). 
  The 1D Hamiltonians H0, V1, S0, S1 are read from HD and SD. 
  Still to check with spin and SOC
- I had to recover previous implementations of MolMod, SpinOrbit and SpinRot (please check)
- I cleaned up modules from previous 1D stuff not used (geom.F90, atomdata.F90)
- Added the possibility of fixing the Fermi energy and let the charge be
- whatever it may be
********************************************************************************

