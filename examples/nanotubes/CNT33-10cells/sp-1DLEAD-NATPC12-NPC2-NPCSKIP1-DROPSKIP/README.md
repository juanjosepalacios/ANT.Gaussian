(3,3) carbon nanotube, 10 unit cells (120 C atoms), between one-dimensional leads, LSDA, with a
minimal sp basis. The lead blocks are read one cell in from each end (`NPCSKIP = 1`), and the
transmission is computed without those end cells (`DROPSKIP`).

The structure, basis and other settings are those of
[../sp-1DLEAD-NATPC12-NPC2](../sp-1DLEAD-NATPC12-NPC2/README.md): `ECP2CE` and one s and one p shell
per C, `NATPC1 = NATPC2 = 12`, `NPC = 2`. With `NPCSKIP = 1` the on-site block and the hoppings of
each lead come from cell 2 (cell 9) and its neighbours instead of the charged end cell. `DROPSKIP`
leaves the outermost cell at each end (orbitals 1-48 and 433-480) out of the transmission and
attaches the lead self-energies to cells 2 and 9; it does not change the SCF.

`.ant`: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 12`, `NPC = 2`, `NPCSKIP = 1`, `DROPSKIP`,
`CHARGEACC` and `FERMIACC` 1.0d-4, `PACC = 1.0d-6`, `EW1 = -5`, `EW2 = 5`, `ETA = 0.001`,
`ALPHA = 0.03`, `NPULAY = 5`, `LEADBANDS`. Route:
`lsda/gen pseudo=read nosymm pop=reg Scf=(conver=5,maxcycle=200,nodamp)`, `%NProcShared=8`.

## Outputs

- `CNT33-10cells.log`
- `T.CNT33-10cells.dat`: transmission for E - E_F = -5 to 5 eV in 0.01 eV steps, in units of e^2/h
- `Lead1Bands.dat`, `Lead2Bands.dat`: lead bands E - E_F for k = 0 to pi/a (`LEADBANDS`)
- `T-bands.CNT33-10cells.png`: lead 1 bands and transmission on the same energy axis, shown below

![Lead bands and transmission](T-bands.CNT33-10cells.png)

## Results

ANT.Gaussian 3.3.3, Gaussian 09 D.01, NVIDIA HPC SDK build, 8 December 2026, from scratch.

| Quantity | Value |
|---|---|
| Basis functions | 480 |
| SCF energy (a.u.) | -673.833406 |
| SCF cycles | 37 |
| Lead Fermi energy, lead 1 / lead 2 (eV) | -9.285 / -9.285 |
| Device Fermi energy (eV) | -9.107 |
| T(E_F) (e^2/h) | 3.89 |
| T at E_F - 1 eV / E_F - 0.5 eV / E_F + 0.5 eV / E_F + 1 eV (e^2/h) | 3.83 / 3.92 / 3.92 / 3.57 |
| Unsuccessful density integrations | 7 (cycles 3-11) |
| Mulliken charge of the end cells / middle cells (e) | +0.64 / -0.01 to +0.03 |

The run terminates normally in about 29 minutes, sharing the machine with another run.

## Notes

- Between -0.9 and +0.9 eV the transmission stays between 3.8 and 3.95 e^2/h, close to the 4 of
  the two pi bands, and from -2.25 to -1.35 eV between 1.98 and 1.99, the 2 of one band; the steps
  follow the band edges of the lead (left panel). The run without `DROPSKIP`, restarted from this
  density, oscillates between 1.4 and 3.9 e^2/h in the two-band window
  ([../sp-1DLEAD-NATPC12-NPC2-NPCSKIP1](../sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/README.md)).
- The device Fermi level is 0.18 eV above the leads', against 0.48 eV when the blocks come from the
  end cells.
- The end cells still carry +0.64 e; `NPCSKIP` keeps them in the device but out of the lead blocks.
