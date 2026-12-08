Carbon nanotubes between one-dimensional leads (`TYPE1 = TYPE2 = 1DLEAD`), LSDA.

Each subdirectory is one atomic structure, named after it; inside it, each subdirectory is one
variation of the calculation (basis, electrodes, settings), with its own inputs, outputs and
README. The files keep the name of the system.

- [CNT33-6cells/](CNT33-6cells/README.md): (3,3) armchair tube, 6 unit cells (72 C atoms)
  - [sp-1DLEAD-NATPC12-NPC1/](CNT33-6cells/sp-1DLEAD-NATPC12-NPC1/README.md): 1-cell lead unit
    coupled to the next cell only
  - [sp-1DLEAD-NATPC12-NPC2/](CNT33-6cells/sp-1DLEAD-NATPC12-NPC2/README.md): the same unit coupled
    over 2 cells
- [CNT33-10cells/](CNT33-10cells/README.md): the same tube with 10 unit cells (120 C atoms)
  - [sp-1DLEAD-NATPC12-NPC2/](CNT33-10cells/sp-1DLEAD-NATPC12-NPC2/README.md): 1-cell lead unit
    coupled over 2 cells
  - [sp-1DLEAD-NATPC24-NPC1/](CNT33-10cells/sp-1DLEAD-NATPC24-NPC1/README.md): 2-cell lead unit
    coupled to the next unit only
  - [sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/](CNT33-10cells/sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/README.md):
    1-cell lead unit coupled over 2 cells, lead blocks read one cell in from each end
  - [sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/](CNT33-10cells/sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/README.md):
    the same, with the end cells left out of the transmission

The `.gjf` files substitute links from `../../../../bin`; change this and `%NProcShared` to your
installation. ANT takes the job name from the title line of the `.gjf`, which matches the file
names.

## Geometry

The tubes are rolled from flat graphene with a C-C distance of 1.42 A: radius 2.034 A, unit cell
length a = 2.46 A along z, 12 atoms per cell in two rings of 6. The rolling keeps the arc length,
so the bonds are 1.39 A as chords. The atoms are listed cell by cell along z, which is the order
1D leads need: `NATPC1 = 12` takes the first cell, `NATPC2 = 12` the last.

All runs use a minimal sp basis with a 2-electron ECP on every C (4 functions and 4 valence
electrons per atom).

## Comparison

ANT.Gaussian 3.3.3, Gaussian 09 D.01 (Intel ifx build with `-fp-speculation=safe`), 8 threads,
4 December 2026.

| Run (`NATPC = 12` unless noted) | Lead E_F (eV) | Device E_F (eV) | Device - lead | T(E_F) (e^2/h) | SCF cycles | Wall time |
|---|---|---|---|---|---|---|
| [6 cells, `NPC = 1`](CNT33-6cells/sp-1DLEAD-NATPC12-NPC1/README.md) | -9.642 / -9.625 | -9.174 | +0.47 eV | 3.18 | 32 | 11 min |
| [6 cells, `NPC = 2`](CNT33-6cells/sp-1DLEAD-NATPC12-NPC2/README.md) | -8.712 / -8.733 | -8.840 | -0.12 eV | 3.93 | 38 | 31 min |
| [10 cells, `NPC = 2`](CNT33-10cells/sp-1DLEAD-NATPC12-NPC2/README.md) | -9.884 / -9.884 | -9.403 | +0.48 eV | 3.35 | 32 | 44 min |
| [10 cells, `NATPC = 24`, `NPC = 1`](CNT33-10cells/sp-1DLEAD-NATPC24-NPC1/README.md) | -9.489 / -9.491 | -9.199 | +0.29 eV | 0.74 | 37 | 38 min |
| [10 cells, `NPC = 2`, `NPCSKIP = 1`](CNT33-10cells/sp-1DLEAD-NATPC12-NPC2-NPCSKIP1/README.md) (*) | -9.185 / -9.185 | -9.051 | +0.13 eV | 3.01 | 4 (restart) | 6 min |
| [10 cells, `NPC = 2`, `NPCSKIP = 1`, `DROPSKIP`](CNT33-10cells/sp-1DLEAD-NATPC12-NPC2-NPCSKIP1-DROPSKIP/README.md) (*) | -9.285 / -9.285 | -9.107 | +0.18 eV | 3.89 | 37 | 29 min |

(*) NVIDIA HPC SDK build, 8 December 2026; the run without `DROPSKIP` restarted from the density of
the one with it.

The 12-atom leads have the two pi bands of an armchair tube crossing at E_F near k = 0.55 pi/a, so at most
4 e^2/h at E_F. Only the 6-cell `NPC = 2` run reaches it, with a clean staircase that follows the
band count of the lead; the 6-cell `NPC = 1` and the 10-cell `NPC = 2` runs are both ragged and
have the device Fermi level about 0.5 eV above the leads'.

The clean 6-cell `NPC = 2` result is mostly an artifact of the short tube, not of `NPC = 2`. ANT
reads the lead blocks H_0 ... H_NPC from the first NPC + 1 cells at each end, with H_0 from the
outermost cell. With `NPC = 2` on 6 cells, lead 1 reads cells 1-3 and lead 2 cells 4-6, so the
lead blocks are the device's own matrix elements and lead and device match by construction. On 10
cells the device (cells 3-8) is no longer part of the lead blocks, and the mismatch comes back.

The likely cause of the mismatch is H_0: the end cells carry a Mulliken charge of +0.6 e (0.00 to
+0.03 e in the middle cells), so the lead's on-site energies are shifted relative to the device.
Reading the lead blocks one cell further in (`NPCSKIP = 1`) brings the device Fermi level to
within 0.2 eV of the leads'. The end cells still carry +0.6 e and keep the transmission through
the whole tube ragged; leaving them out of the transmission as well (`DROPSKIP`) gives flat steps
at 4 and 2 e^2/h, with T(E_F) = 3.89 (see [CNT33-10cells](CNT33-10cells/README.md)).

A 2-cell lead unit (`NATPC = 24`, `NPC = 1`) on the 10-cell tube does not help: H_0 then holds the
end cell and its neighbour, which are not equal, so the extracted lead is not periodic with the
one-cell period and opens a gap at the zone edge. For the armchair tube that falls at E_F, and
T(E_F) drops to 0.74 e^2/h (see [CNT33-10cells](CNT33-10cells/README.md)).

![Lead bands and transmission of the three NATPC = 12 runs](T-bands.CNT33.png)
