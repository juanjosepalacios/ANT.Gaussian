(3,3) carbon nanotube, 10 unit cells (120 C atoms), between one-dimensional leads, LSDA, with a
minimal sp basis. The lead blocks are read one cell in from each end (`NPCSKIP = 1`).

The structure, basis and other settings are those of
[../sp-1DLEAD-NATPC12-NPC2](../sp-1DLEAD-NATPC12-NPC2/README.md): `ECP2CE` and one s and one p shell
per C, `NATPC1 = NATPC2 = 12`, `NPC = 2`. With `NPCSKIP = 1` the on-site block and the hoppings of
each lead come from cell 2 (cell 9) and its neighbours instead of the charged end cell. The
transmission includes the whole tube; see
[../sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP](../sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/README.md)
for the same run with the end cells left out of it.

`.ant`: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 12`, `NPC = 2`, `NPCSKIP = 1`, `CHARGEACC`
and `FERMIACC` 1.0d-4, `PACC = 1.0d-6`, `EW1 = -5`, `EW2 = 5`, `ETA = 0.001`, `ALPHA = 0.03`,
`NPULAY = 5`, `LEADBANDS`. Route:
`lsda/gen pseudo=read nosymm pop=reg Scf=(conver=5,maxcycle=200,nodamp)`, `%NProcShared=8`.

## Outputs

- `CNT33-10cells.log`
- `T.CNT33-10cells.dat`: transmission for E - E_F = -5 to 5 eV in 0.01 eV steps, in units of e^2/h
- `Lead1Bands.dat`, `Lead2Bands.dat`: lead bands E - E_F for k = 0 to pi/a (`LEADBANDS`)
- `T-bands.CNT33-10cells.png`: lead 1 bands and transmission on the same energy axis, shown below

![Lead bands and transmission](T-bands.CNT33-10cells.png)

## Results

ANT.Gaussian 3.3.3, Gaussian 09 D.01, NVIDIA HPC SDK build, 8 December 2026. The run started from
the converged density of the `DROPSKIP` run (`P.CNT33-10cells.dat`, not included).

| Quantity | Value |
|---|---|
| Basis functions | 480 |
| SCF energy (a.u.) | -673.880300 |
| SCF cycles | 4 |
| Lead Fermi energy, lead 1 / lead 2 (eV) | -9.185 / -9.185 |
| Device Fermi energy (eV) | -9.051 |
| T(E_F) (e^2/h) | 3.01 |
| T at E_F - 1 eV / E_F - 0.5 eV / E_F + 0.5 eV / E_F + 1 eV (e^2/h) | 2.72 / 3.09 / 2.26 / 1.50 |
| Unsuccessful density integrations | 0 |
| Mulliken charge of the end cells / middle cells (e) | +0.61 / -0.01 to +0.03 |

The run terminates normally in about 6 minutes.

## Notes

- The device Fermi level is 0.13 eV above the leads', against 0.48 eV when the blocks come from the
  end cells.
- The transmission oscillates between 1.4 and 3.9 e^2/h where the leads have two bands: the
  charged end cells (+0.61 e) scatter the pi electrons between leads and device.
- The SCF energy is 0.047 a.u. below that of the `DROPSKIP` run although the settings that act on
  the SCF are the same. With these leads the energy is still drifting when the density meets the
  convergence criteria (the last cycles of the `DROPSKIP` run change it by 9 mHa each and the final
  one by 0.24 a.u.), so the two energies are not a test of `DROPSKIP`.
