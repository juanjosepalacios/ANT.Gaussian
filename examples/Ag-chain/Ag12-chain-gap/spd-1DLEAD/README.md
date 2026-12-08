Ag chain (Ag12-chain-gap, 12 atoms, 6 A gap in the middle) between one-dimensional leads, LSDA, with
a minimal spd basis.

Each atom has one contracted s, p and d shell and an ECP with a 36-electron core (11 valence
electrons), given in the input through `gen` and `pseudo=read`.

## Running the example

The calculation runs in two steps that share the checkpoint `Ag12-chain-gap.chk`:

1. Run `Ag12-chain-gap.qc.gjf` with plain Gaussian (no ANT links). It runs quadratically convergent
   SCF to a loose threshold, `scf=(qc,maxcycle=512,conver=3) nosymm`, and writes
   `Ag12-chain-gap.chk`.
2. Run `Ag12-chain-gap.gjf` with `Ag12-chain-gap.ant`. It reads the starting orbitals from the
   checkpoint (`guess=read`) and does the ANT calculation with
   `scf=(maxcycle=300,conver=5,nodamp) nosymm`.

Both steps use `nosymm`, so Gaussian keeps the input orientation and atom order, which the 1D leads
rely on. Step 1 must end normally, because Gaussian writes the basis set to the checkpoint only
then. Step 2 overwrites the checkpoint, so run step 1 again before repeating step 2.

Step 2 also writes `P.Ag12-chain-gap.dat`. ANT reads that file at start-up as the initial density
matrix, so delete it before repeating step 2 from the checkpoint. It is not included here.

`.ant` settings: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 3` (a 3-atom, 9 A repeated unit),
`NPC = 1` (couplings only to the neighbouring unit), `PACC = 1.0d-7`, `CHARGEACC` and `FERMIACC`
1.0d-5, `ETA = 0.001` (eV; see Notes).

## Outputs

- `Ag12-chain-gap.qc.log`: step 1
- `Ag12-chain-gap.log`: step 2
- `T.Ag12-chain-gap.dat`: transmission for E - E_F = -3 to 3 eV in 0.01 eV steps, in units of
  e^2/h
- `T.Ag12-chain-gap.png`: plot of the transmission (log scale), shown below
- `T.Ag12-chain-gap.compare.png`: the same transmission against the earlier run with the default
  `ETA = 1.0D-10`, shown under Notes
- `Ag12-chain-gap.xyz`: empty; ANT writes no geometry with 1D leads

![Transmission](T.Ag12-chain-gap.png)

## Results

ANT.Gaussian 3.0.0 (commit 088e20c), Gaussian 09 D.01, NVIDIA HPC SDK build, 8 threads, 8 December
2026. The logs list the links of the scratch build used for the run.

| | Step 1 (QC) | Step 2 (ANT) |
|---|---|---|
| Basis functions | 108 | 108 |
| SCF energy (a.u.) | -467.324251 | -467.190918 |
| SCF cycles | 2 | 11 |
| Wall time | | 3 s |

| Quantity | Value |
|---|---|
| Lead Fermi energy (eV) | -5.8981 |
| Device Fermi energy (eV) | -6.0124 |
| T(E_F) (e^2/h) | 0.0631 |
| T at E_F - 1 eV / E_F + 1 eV (e^2/h) | 0.0005 / 0.035 |
| Unsuccessful density integrations | 4 (early cycles) |

The run terminates normally. The device Fermi search counts the 66 electrons of the 6 atoms between
the two lead units (atoms 4-9).

## Notes

- The transmission is 5e-8 or less below E - E_F = -1.05 eV and rises above it; through the 6 A
  gap it stays below 0.4 e^2/h up to E_F + 3 eV, except at a narrow peak near -0.71 eV.
- The leads are extracted from atoms 1-6 and 7-12. Only two units fit on each side, and the outer
  atom (1, 12) and the atom at the gap (6, 7) have on-site energies that differ by up to 0.17 eV
  from the others, so the extracted leads are only approximately periodic. A longer chain would give
  a cleaner lead.
- `ETA = 0.001` (eV) replaces the default 1.0D-10. With the default, the iterative Dyson solution of
  the 1D lead self-energy can fail on the real axis at band edges of the lead. Compared with the
  earlier run with the default value (below, grey), the transmission changes by a few percent away
  from band edges: T(E_F) = 0.0649 then. Below -1.05 eV it was about 1e-11 and is now up to 5e-8,
  and inside the narrow windows near -0.65 eV and +0.9 eV it is raised by orders of magnitude,
  because the broadening fills them in and the edges move by a few meV.

![Transmission with ETA = 1.0D-3 and 1.0D-10](T.Ag12-chain-gap.compare.png)

- The `.gjf` files use `%NProcShared=8`; change it to the number of cores available. Step 2
  substitutes links from `../../../../bin`.
