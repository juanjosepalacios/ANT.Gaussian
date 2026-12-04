(3,3) carbon nanotube, 10 unit cells (120 C atoms), between one-dimensional leads, LSDA, with a
minimal sp basis.

The basis and settings are those of
[../../CNT33-6cells/sp-1DLEAD-NATPC12-NPC2](../../CNT33-6cells/sp-1DLEAD-NATPC12-NPC2/README.md):
`ECP2CE` and one s and one p shell per C, `NATPC1 = NATPC2 = 12`, `NPC = 2`. Each lead is 2 cells
(24 atoms) and the device between them 6 cells (72 atoms). The lead blocks are read from cells
1-3 and 8-10, so unlike on the 6-cell tube they do not include the device.

`.ant`: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 12`, `NPC = 2`, `CHARGEACC` and `FERMIACC`
1.0d-4, `PACC = 1.0d-6`, `EW1 = -5`, `EW2 = 5`, `ETA = 0.001`, `ALPHA = 0.03`, `NPULAY = 5`,
`LEADBANDS`. Route: `lsda/gen pseudo=read nosymm pop=reg Scf=(conver=5,maxcycle=200,nodamp)`,
`%NProcShared=8`.

## Outputs

- `CNT33-10cells.log`
- `T.CNT33-10cells.dat`: transmission for E - E_F = -5 to 5 eV in 0.01 eV steps, in units of e^2/h
- `Lead1Bands.dat`, `Lead2Bands.dat`: lead bands E - E_F for k = 0 to pi/a (`LEADBANDS`)
- `T-bands.CNT33-10cells.png`: lead 1 bands and transmission on the same energy axis, shown below

![Lead bands and transmission](T-bands.CNT33-10cells.png)

## Results

ANT.Gaussian 3.3.3, Gaussian 09 D.01 (Intel ifx build with `-fp-speculation=safe`), 8 threads,
4 December 2026.

| Quantity | Value |
|---|---|
| Basis functions | 480 |
| SCF energy (a.u.) | -674.123641 |
| SCF cycles | 32 |
| Lead Fermi energy, lead 1 / lead 2 (eV) | -9.884 / -9.884 |
| Device Fermi energy (eV) | -9.403 |
| T(E_F) (e^2/h) | 3.35 |
| T at E_F - 1 eV / E_F - 0.5 eV / E_F + 0.5 eV / E_F + 1 eV (e^2/h) | 3.84 / 3.45 / 3.09 / 3.23 |
| Unsuccessful density integrations | 8 (cycles 2-11) |
| Mulliken charge of the end cells / middle cells (e) | +0.62 / +0.01 to +0.03 |

The run terminates normally in about 44 minutes.

## Notes

- The two pi bands cross at E_F near k = 0.54 pi/a, so T(E_F) could reach 4 e^2/h. As with
  `NPC = 1` on 6 cells, the transmission is ragged below the band count, and the device Fermi level
  is 0.48 eV above the leads'.
- Within 3 eV of E_F the lead bands differ by up to 0.29 eV from those of the 6-cell `NPC = 2` run,
  which reads its lead blocks from the same end cells of a shorter tube.
- The lead on-site block H_0 comes from the end cell, which carries +0.62 e; this is the most likely
  cause of the mismatch between leads and device.
