Ag chain (Ag12-chain, 12 atoms, uniform 3 A spacing) between one-dimensional leads, LSDA, with
a minimal spd basis.

Each atom has one contracted s, p and d shell and an ECP with a 36-electron core (11 valence
electrons), given in the input through `gen` and `pseudo=read`. Inputs and settings are those of
[../../Ag12-chain-gap/spd-1DLEAD](../../Ag12-chain-gap/spd-1DLEAD/README.md) with the gap closed.

## Running the example

The calculation runs in two steps that share the checkpoint `Ag12-chain.chk`:

1. Run `Ag12-chain.qc.gjf` with plain Gaussian (no ANT links):
   `scf=(qc,maxcycle=512,conver=3) nosymm`. It writes `Ag12-chain.chk`.
2. Run `Ag12-chain.gjf` with `Ag12-chain.ant`, starting from the checkpoint
   (`guess=read`) with `scf=(maxcycle=300,conver=5,nodamp) nosymm`.

Step 1 must end normally, because Gaussian writes the basis set to the checkpoint only then. Step 2
overwrites the checkpoint and writes `P.Ag12-chain.dat`, which ANT reads at start-up; delete
it and rerun step 1 before repeating step 2. It is not included here.

`.ant` settings: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 3`, `NPC = 1`, `PACC = 1.0d-7`,
`CHARGEACC` and `FERMIACC` 1.0d-5, `ETA = 0.001`.

## Outputs

- `Ag12-chain.qc.log`: step 1
- `Ag12-chain.log`: step 2
- `T.Ag12-chain.dat`: transmission for E - E_F = -3 to 3 eV in 0.01 eV steps, in units of
  e^2/h
- `T.Ag12-chain.png`: plot of the transmission (log scale), shown below
- `T.Ag12-chain.compare.png`: the same transmission against the earlier run with the default
  `ETA = 1.0D-10`, shown under Notes
- `Ag12-chain.xyz`: empty; ANT writes no geometry with 1D leads

![Transmission](T.Ag12-chain.png)

## Results

ANT.Gaussian 3.0.0 (commit 088e20c), Gaussian 09 D.01, NVIDIA HPC SDK build, 8 threads, 8 December
2026. The logs list the links of the scratch build used for the run.

| | Step 1 (QC) | Step 2 (ANT) |
|---|---|---|
| Basis functions | 108 | 108 |
| SCF energy (a.u.) | -467.343707 | -467.305989 |
| SCF cycles | 1 | 22 |
| Wall time | | 5 s |

| Quantity | Value |
|---|---|
| Lead Fermi energy (eV) | -5.0851 |
| Device Fermi energy (eV) | -5.1326 |
| T(E_F) (e^2/h) | 1.969 |
| T at E_F - 1 eV / E_F + 1 eV (e^2/h) | 3.129 / 1.766 |
| Unsuccessful density integrations | 5 (early cycles) |

The run terminates normally. Each atom holds 10.97-11.07 electrons (Mulliken).

## Notes

- T(E_F) = 1.97 e^2/h is close to one fully open spin-degenerate channel, G = 1 G0, as expected
  for a monovalent atomic chain. Across most of the window it stays close to 2.
- Two narrow windows have low transmission: E - E_F = -0.67 to -0.65 eV and +0.90 to +0.93 eV
  (minimum about 2e-3). They are most likely minigaps of the extracted lead, opened because the
  3-atom units taken from a 12-atom cluster are not exactly periodic; a perfect chain would have no
  gap there.
- Below E - E_F = -1.06 eV the transmission drops to 3e-4 or less, and to 1e-7 or less below
  -1.13 eV, as in Ag12-chain-gap, so this edge comes from the extracted lead bands, not from the
  gap. Two points there (-1.15 and -1.14 eV) are slightly negative, about -3e-8: numerical noise at
  this level, and the reason for the break in the log-scale plot.
- `ETA = 0.001` (eV) replaces the default 1.0D-10. With the default, the iterative Dyson solution of
  the 1D lead self-energy can fail on the real axis at band edges of the lead. Compared with the
  earlier run with the default value (below, grey), the transmission on the T = 2 plateaus
  (E - E_F = -0.55 to +0.8 eV and above +1.05 eV) changes by at most 2%: T(E_F) = 2.000 then.
  Between -0.95 and -0.75 eV it changes by up to 9%. Inside the minigaps and at the band edge it is
  raised by orders of magnitude (the minigaps then fell to 5e-11 and 3e-6), because the broadening
  fills them in and the edges move by a few meV.

![Transmission with ETA = 1.0D-3 and 1.0D-10](T.Ag12-chain.compare.png)

- Compared with [Ag12-chain-gap](../../Ag12-chain-gap/spd-1DLEAD/README.md) (T(E_F) = 0.063), the 6
  A gap reduces T(E_F) by a factor of about 30.
- The `.gjf` files use `%NProcShared=8`. Step 2 substitutes links from `../../../../bin`.
