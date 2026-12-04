(3,3) carbon nanotube, 6 unit cells (72 C atoms), between one-dimensional leads, LSDA, with a
minimal sp basis.

Each C has a 2-electron ECP (`ECP2CE`) and one s and one p shell of four primitives each, the C
basis of [../../../graphene/graphene-ribbon/sp-graphene](../../../graphene/graphene-ribbon/sp-graphene/README.md):
4 functions and 4 valence electrons per atom.

`.ant`: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 12` (one unit cell), `NPC = 1`, `CHARGEACC`
and `FERMIACC` 1.0d-4, `PACC = 1.0d-6`, `EW1 = -5`, `EW2 = 5`, `ETA = 0.001`, `ALPHA = 0.03`,
`NPULAY = 5`, `LEADBANDS`. Route: `lsda/gen pseudo=read nosymm pop=reg
Scf=(conver=5,maxcycle=200,nodamp)`, `%NProcShared=8`.

## Outputs

- `CNT33-6cells.log`
- `T.CNT33-6cells.dat`: transmission for E - E_F = -5 to 5 eV in 0.01 eV steps, in units of e^2/h
- `Lead1Bands.dat`, `Lead2Bands.dat`: lead bands E - E_F for k = 0 to pi/a (`LEADBANDS`)
- `T-bands.CNT33-6cells.png`: lead 1 bands and transmission on the same energy axis, shown below

![Lead bands and transmission](T-bands.CNT33-6cells.png)

## Results

ANT.Gaussian 3.3.3, Gaussian 09 D.01 (Intel ifx build with `-fp-speculation=safe`), 8 threads,
4 December 2026.

| Quantity | Value |
|---|---|
| Basis functions | 288 |
| SCF energy (a.u.) | -403.716202 |
| SCF cycles | 32 |
| Lead Fermi energy, lead 1 / lead 2 (eV) | -9.642 / -9.625 |
| Device Fermi energy (eV) | -9.174 |
| T(E_F) (e^2/h) | 3.18 |
| T at E_F - 1 eV / E_F - 0.5 eV / E_F + 0.5 eV / E_F + 1 eV (e^2/h) | 3.89 / 3.51 / 2.11 / 1.60 |
| Unsuccessful density integrations | 0 |
| Mulliken charge of the end cells (e) | +0.60 |

The run terminates normally in about 11 minutes.

## Notes

- Two pi bands cross at E_F near k = 0.56 pi/a, so T(E_F) could reach 4 e^2/h; it is 3.18, and
  the transmission is ragged and well below the band count above E_F.
- The device Fermi level is 0.47 eV above the leads'. `NPC = 2` on the same tube
  ([../sp-1DLEAD-NATPC12-NPC2](../sp-1DLEAD-NATPC12-NPC2/README.md)) removes this, but the 10-cell
  tube with `NPC = 2` ([../../CNT33-10cells](../../CNT33-10cells/README.md)) has the same 0.48 eV
  mismatch, so the main cause is more likely the lead on-site block H_0, read from the charged end
  cell (+0.60 e), than the missing second-neighbour couplings.
