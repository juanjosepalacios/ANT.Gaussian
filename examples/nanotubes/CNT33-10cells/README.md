(3,3) armchair carbon nanotube, 10 unit cells (120 C atoms, 24.6 A long), between one-dimensional
leads, LSDA, with a minimal sp basis and a 2-electron ECP on every C (480 basis functions, 480
electrons). The geometry is that of [../CNT33-6cells](../CNT33-6cells/README.md) with 4 more cells.

Each subdirectory is one variation of the calculation for this structure, with its own inputs,
outputs and README. The files keep the name of the system, `CNT33-10cells`.

- [sp-1DLEAD-NATPC12-NPC2/](sp-1DLEAD-NATPC12-NPC2/README.md): 1-cell (12-atom) lead unit coupled
  over 2 cells.
- [sp-1DLEAD-NATPC24-NPC1/](sp-1DLEAD-NATPC24-NPC1/README.md): 2-cell (24-atom) lead unit coupled to
  the next unit only.
- [sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/](sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/README.md): as
  `sp-1DLEAD-NATPC12-NPC2`, with the lead blocks read one cell in from each end (`NPCSKIP = 1`).
- [sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/](sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/README.md):
  the same, with the end cells left out of the transmission (`DROPSKIP`).

In all of them, each lead is 2 cells and the device 6 cells. See [../README.md](../README.md) for the
comparison with the 6-cell runs.

## Comparison

ANT.Gaussian 3.3.3, Gaussian 09 D.01 (Intel ifx build with `-fp-speculation=safe`), 8 threads,
4 December 2026.

| Variation | Lead E_F (eV) | Device E_F (eV) | Device - lead | T(E_F) (e^2/h) | SCF cycles | Wall time |
|---|---|---|---|---|---|---|
| [sp-1DLEAD-NATPC12-NPC2/](sp-1DLEAD-NATPC12-NPC2/README.md) | -9.884 / -9.884 | -9.403 | +0.48 eV | 3.35 | 32 | 44 min |
| [sp-1DLEAD-NATPC24-NPC1/](sp-1DLEAD-NATPC24-NPC1/README.md) | -9.489 / -9.491 | -9.199 | +0.29 eV | 0.74 | 37 | 38 min |

The 2-cell unit reaches as far as the 1-cell unit with `NPC = 2`, but the extracted unit is not
periodic with the one-cell period (H_0 holds the charged end cell and its neighbour), so its bands
open gaps where the one-cell bands fold back at the zone edge. For the armchair tube that is
almost exactly at E_F, and T(E_F) drops to 0.74 e^2/h.

![NATPC = 24, NPC = 1 against NATPC = 12, NPC = 2](T-bands.CNT33-10cells.NATPC.png)

## Lead blocks from the next-to-end cells

ANT.Gaussian 3.3.3, Gaussian 09 D.01, NVIDIA HPC SDK build, 8 threads, 8 December 2026. The
`NPCSKIP = 1` run without `DROPSKIP` restarted from the density of the one with it.

| Variation | Lead E_F (eV) | Device E_F (eV) | Device - lead | T(E_F) (e^2/h) | SCF cycles | Wall time |
|---|---|---|---|---|---|---|
| [sp-1DLEAD-NATPC12-NPC2/](sp-1DLEAD-NATPC12-NPC2/README.md) (`NPCSKIP = 0`) | -9.884 / -9.884 | -9.403 | +0.48 eV | 3.35 | 32 | 44 min |
| [sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/](sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/README.md) | -9.185 / -9.185 | -9.051 | +0.13 eV | 3.01 | 4 (restart) | 6 min |
| [sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/](sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/README.md) | -9.285 / -9.285 | -9.107 | +0.18 eV | 3.89 | 37 | 29 min |

The first row is the run of 4 December above (Intel build). Reading the lead blocks one cell in
brings the lead Fermi level to within 0.2 eV of the device's. The end cells still carry about
+0.6 e and scatter the pi electrons, so the transmission through the whole tube stays ragged;
leaving them out with `DROPSKIP` gives flat steps at 4 and 2 e^2/h.

![NPCSKIP = 0, NPCSKIP = 1, and NPCSKIP = 1 with DROPSKIP](T.CNT33-10cells.NPCSKIP.png)
