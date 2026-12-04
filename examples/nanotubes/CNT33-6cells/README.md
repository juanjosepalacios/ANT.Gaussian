(3,3) armchair carbon nanotube, 6 unit cells (72 C atoms, 14.8 A long), between one-dimensional
leads, LSDA, with a minimal sp basis and a 2-electron ECP on every C (288 basis functions, 288
electrons).

Each subdirectory is one variation of the calculation for this structure, with its own inputs,
outputs and README. The files keep the name of the system, `CNT33-6cells`.

- [sp-1DLEAD-NATPC12-NPC1/](sp-1DLEAD-NATPC12-NPC1/README.md): 1-cell (12-atom) lead unit, coupled to
  the next cell only.
- [sp-1DLEAD-NATPC12-NPC2/](sp-1DLEAD-NATPC12-NPC2/README.md): the same unit coupled over 2 cells.

## Comparison

ANT.Gaussian 3.3.3, Gaussian 09 D.01 (Intel ifx build with `-fp-speculation=safe`), 8 threads,
4 December 2026.

| Variation | Leads | Lead E_F (eV) | Device E_F (eV) | T(E_F) (e^2/h) | SCF cycles | Wall time |
|---|---|---|---|---|---|---|
| [sp-1DLEAD-NATPC12-NPC1/](sp-1DLEAD-NATPC12-NPC1/README.md) | `NATPC = 12`, `NPC = 1` | -9.642 / -9.625 | -9.174 | 3.18 | 32 | 11 min |
| [sp-1DLEAD-NATPC12-NPC2/](sp-1DLEAD-NATPC12-NPC2/README.md) | `NATPC = 12`, `NPC = 2` | -8.712 / -8.733 | -8.840 | 3.93 | 38 | 31 min |

Both leads have the two pi bands of an armchair tube crossing at E_F near k = 0.56 pi/a, so at most
4 e^2/h at E_F. With `NPC = 2` the transmission follows the band count of the lead as a clean
staircase (about 2, 4, 6 and 8 e^2/h) and is 3.9-3.96 e^2/h within 1 eV of E_F. With `NPC = 1` it
is ragged and falls well below the band count above E_F (1.6 e^2/h at E_F + 1 eV), and the device
Fermi level is 0.47 eV above the leads' instead of 0.12 eV below. `NPC = 2` also moves the lead
bands by up to 0.67 eV within 3 eV of E_F (the top of the band that starts at k = 0 goes from +0.9
to +1.6 eV).

This comparison does not show that `NPC = 2` is needed. With `NPC = 2` on this short tube the
lead blocks are read from cells 1-3 and 4-6, which include the two device cells, so lead and device
match by construction. The same `NPC = 2` on
[../CNT33-10cells](../CNT33-10cells/README.md) is as ragged as `NPC = 1` here, with the device Fermi
level 0.48 eV above the leads'; see the comparison in [../README.md](../README.md).

![Lead bands and transmission, NPC = 1 and 2](T-bands.CNT33-6cells.NPC.png)

## Caveats

- The lead blocks H_0 ... H_NPC are read from the first NPC + 1 cells at each end of the tube, with
  H_0 from the outermost cell, where the cell charge is +0.5 to +0.6 e against 0.00 in the middle
  (Mulliken).
- Gaussian warns repeatedly that its DFT integration grid misses about 1.5 of 288 electrons
  (relative error 3e-3, tolerance 1e-3); `int=ultrafine` would remove the warning.
