(3,3) carbon nanotube, 6 unit cells (72 C atoms), between one-dimensional leads, LSDA, with a
minimal sp basis.

The basis and settings are those of [../sp-1DLEAD-NATPC12-NPC1](../sp-1DLEAD-NATPC12-NPC1/README.md)
except `NPC = 2`: the 12-atom lead unit is coupled over 2 cells. Each lead is then 2 cells
(24 atoms) and the device between them 2 cells.

`.ant`: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 12`, `NPC = 2`, `CHARGEACC` and `FERMIACC`
1.0d-4, `PACC = 1.0d-6`, `EW1 = -5`, `EW2 = 5`, `ETA = 0.001`, `ALPHA = 0.03`, `NPULAY = 5`,
`LEADBANDS`. Route: `lsda/gen pseudo=read nosymm pop=reg Scf=(conver=5,maxcycle=200,nodamp)`,
`%NProcShared=8`.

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
| SCF energy (a.u.) | -404.607241 |
| SCF cycles | 38 |
| Lead Fermi energy, lead 1 / lead 2 (eV) | -8.712 / -8.733 |
| Device Fermi energy (eV) | -8.840 |
| T(E_F) (e^2/h) | 3.93 |
| T at E_F - 1 eV / E_F - 0.5 eV / E_F + 0.5 eV / E_F + 1 eV (e^2/h) | 3.78 / 3.96 / 3.96 / 3.90 |
| Unsuccessful density integrations | 0 |
| Mulliken charge of the end cells (e) | +0.47 / +0.48 |

The run terminates normally in about 31 minutes.

## Notes

- The transmission is a clean staircase that follows the number of lead bands: about 2 e^2/h
  around E_F - 2 eV, 4 from -1.3 to +1.1 eV (the two pi bands crossing at E_F), then about 6 and 8.
- The device Fermi level is 0.12 eV below the leads', against 0.47 eV above with `NPC = 1`.
- To build H_0, H_1 and H_2, lead 1 reads cells 1-3 and lead 2 cells 4-6, so on this short tube
  both leads include the device cells, and lead and device match by construction. This, rather
  than `NPC = 2` itself, is most likely why the transmission is clean: the 10-cell tube with the
  same settings ([../../CNT33-10cells](../../CNT33-10cells/README.md)) is ragged, with T(E_F) = 3.35
  e^2/h and the device Fermi level 0.48 eV above the leads'.
