(3,3) carbon nanotube, 10 unit cells (120 C atoms), between one-dimensional leads, LSDA, with a
minimal sp basis.

The basis and settings are those of
[../sp-1DLEAD-NATPC12-NPC2](../sp-1DLEAD-NATPC12-NPC2/README.md) except the lead unit: here it is
2 unit cells (`NATPC1 = NATPC2 = 24`, a = 4.92 A) coupled to the next unit only (`NPC = 1`). Each
lead is again 2 cells (24 atoms) and the device 6 cells (72 atoms). The lead blocks are read from
cells 1-4 and 7-10: H_0 is cells 1-2 (or 9-10), H_1 their coupling to cells 3-4 (or 7-8).

`.ant`: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 24`, `NPC = 1`, `CHARGEACC` and `FERMIACC`
1.0d-4, `PACC = 1.0d-6`, `EW1 = -5`, `EW2 = 5`, `ETA = 0.001`, `ALPHA = 0.03`, `NPULAY = 5`,
`LEADBANDS`. Route: `lsda/gen pseudo=read nosymm pop=reg Scf=(conver=5,maxcycle=200,nodamp)`,
`%NProcShared=8`.

## Outputs

- `CNT33-10cells.log`
- `T.CNT33-10cells.dat`: transmission for E - E_F = -5 to 5 eV in 0.01 eV steps, in units of e^2/h
- `Lead1Bands.dat`, `Lead2Bands.dat`: the 96 lead bands E - E_F for k = 0 to pi/a, a = 4.92 A
  (`LEADBANDS`)
- `T-bands.CNT33-10cells.png`: lead 1 bands and transmission on the same energy axis, shown below

![Lead bands and transmission](T-bands.CNT33-10cells.png)

## Results

ANT.Gaussian 3.3.3, Gaussian 09 D.01 (Intel ifx build with `-fp-speculation=safe`), 8 threads,
4 December 2026.

| Quantity | Value |
|---|---|
| Basis functions | 480 |
| SCF energy (a.u.) | -673.959448 |
| SCF cycles | 37 |
| Lead Fermi energy, lead 1 / lead 2 (eV) | -9.489 / -9.491 |
| Device Fermi energy (eV) | -9.199 |
| T(E_F) (e^2/h) | 0.74 |
| T at E_F - 1 eV / E_F - 0.5 eV / E_F + 0.5 eV / E_F + 1 eV (e^2/h) | 3.86 / 2.52 / 3.18 / 3.54 |
| Unsuccessful density integrations | 34 |
| Mulliken charge of cells 1, 2 and the middle cells (e) | +0.59, +0.05, -0.01 to +0.02 |

The run terminates normally in about 38 minutes.

## Notes

- The 2-cell lead opens gaps where the one-cell bands fold back at the zone edge (k = pi/a). The
  two pi bands of the armchair tube meet there almost exactly at E_F, so one gap is -0.03 to
  +0.02 eV, right at E_F, and another -0.40 to +0.38 eV. T drops to 0.003 e^2/h at E - E_F =
  -0.02 eV and is 0.74 e^2/h at E_F. Away from E_F the transmission follows the `NATPC = 12`,
  `NPC = 2` run, including the 2 e^2/h plateau near E_F - 2 eV.
- The gaps come from the two cells of the extracted unit not being equal: H_0 holds the charged end
  cell (+0.59 e) and cell 2 (+0.05 e), so the lead is not periodic with the one-cell period. The
  same happens in the Au8 chain with a 2-atom unit
  ([../../../Au-chains/Au8-chain/s-1DLEAD-NATPC2-NPC1](../../../Au-chains/Au8-chain/s-1DLEAD-NATPC2-NPC1/README.md)).
- The device Fermi level is 0.29 eV above the leads', against 0.48 eV with `NATPC = 12`,
  `NPC = 2`: averaging the end cell with its neighbour in H_0 reduces the mismatch, but the
  broken periodicity costs more than it gains.

Comparison with [../sp-1DLEAD-NATPC12-NPC2](../sp-1DLEAD-NATPC12-NPC2/README.md), with the
one-cell bands folded into the 2-cell zone:

![NATPC = 24, NPC = 1 against NATPC = 12, NPC = 2](../T-bands.CNT33-10cells.NATPC.png)
