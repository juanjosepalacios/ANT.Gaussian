Au12-chain (12 atoms on the z axis, 3 A spacing) between one-dimensional leads, LSDA, with the
LANL2DZ basis and ECP on all atoms (60-electron core, 19 valence electrons; 22 functions per atom,
264 in all).

These are the lead and accuracy settings that gave the flattest single-channel plateau in a scan
of `NATPC`, `NPC`, `NPCSKIP`, `DROPSKIP`, `ALIGN1D` and `ETA` on this chain (see Notes).

## Running the example

The calculation runs in two steps that share the checkpoint `Au12-chain.chk`:

1. Run `Au12-chain.qc.gjf` with plain Gaussian (no ANT links):
   `lsda/lanl2dz nosymm scf=(qc,conver=3,maxcycle=300)`. It writes `Au12-chain.chk`.
2. Run `Au12-chain.gjf` with `Au12-chain.ant`, starting from the checkpoint:
   `lsda/lanl2dz nosymm guess=read pop=min scf=(conver=5,maxcycle=200,nodamp)`.

Both steps use `nosymm`, so Gaussian keeps the input orientation and atom order, which the 1D leads
rely on. Step 2 writes `P.Au12-chain.dat`, which ANT reads at start-up; delete it and rerun step 1
before repeating step 2. It is not included here. The `.gjf` substitutes links from
`../../../../bin`; change this and `%NProcShared` to your installation.

`.ant` settings:

- leads: `TYPE1 = TYPE2 = 1DLEAD`, `NATPC1 = NATPC2 = 1`, `NPC = 3`, `ALIGN1D`
- accuracy: `CHARGEACC` and `FERMIACC` 1.0d-5, `PACC = 1.0d-7`, `ETA = 1.0d-4`, `NIP = 7`
- mixing: `ALPHA = 0.01`, `NPULAY = 5`, `SL = 0.01`
- output: `EW1 = -5`, `EW2 = 5`, `ESTEP = 0.01`, `LEADBANDS`

## Outputs

- `Au12-chain.qc.log`: step 1
- `Au12-chain.log`: step 2
- `T.Au12-chain.dat`: transmission for E - E_F = -5 to 5 eV in 0.01 eV steps, in units of e^2/h
- `Lead1Bands.dat`, `Lead2Bands.dat`: bands of the two extracted leads (identical), E - E_F
  against k from 0 to pi/a
- `T-bands.Au12-chain.png`: lead bands next to the transmission, shown below
- `T.Au12-chain.compare.png`: this run against the default `ETA = 1.0D-3` without `ALIGN1D` and
  against `NIP = 6`, shown under Notes
- `Au12-chain.xyz`: empty; ANT writes no geometry with 1D leads

![Lead bands and transmission](T-bands.Au12-chain.png)

## Results

ANT.Gaussian at commit 4e08e66 (the banner still reads 3.0.0), Gaussian 09 D.01, Intel oneAPI build
(`ifx`, MKL), 8 threads, 8 December 2026.

| Quantity | Value |
|---|---|
| SCF energy (a.u.) | -1627.517361 |
| SCF cycles | 39 |
| Lead Fermi energy, own band filling (eV) | -7.0335 |
| Device Fermi energy (eV) | -6.7917 |
| `ALIGN1D` shift of the leads (eV) | 0.2407 |
| T(E_F) (e^2/h) | 1.993 |
| T at E_F - 1 eV / E_F + 1 eV (e^2/h) | 1.995 / 1.991 |
| \|T - 2\| from E_F to E_F + 2 eV, mean / max | 0.014 / 0.039 |
| Unsuccessful density integrations | 52 (cycles 7-23; none in the last 16) |
| Mulliken charges, atoms 1-6 (symmetric) | -0.091, -0.004, +0.015, -0.009, +0.005, +0.012 |
| Wall time, step 2 | 183 s |

## Notes

- One open s channel: T stays at 2 e^2/h from -0.4 to +3.1 eV, apart from shallow wiggles of up to
  0.3 near +2.8 eV. The Au d bands lie from -1.7 to -0.9 eV, where T rises to about 6, with dips to
  zero near -0.9 and -0.57 eV between them and the s band. The s band carries T near 2 down to
  -3.1 eV. T vanishes below -3.36 eV and from +3.17 to about +4.6 eV.
- The comparison below shows what each setting adds to the plain `NATPC = 1`, `NPC = 3` run
  (`ETA = 1.0D-3`, no `ALIGN1D`, `NIP = 6`, grey). That run has T(E_F) = 1.932 and a dip to 1.6 just
  above the d bands. `ALIGN1D` and `ETA = 1.0D-4` with `NIP = 6` (green) give T(E_F) = 1.990, a mean
  \|T - 2\| of 0.007 from E_F to E_F + 2 eV and a maximum of 0.020. Its density, though, had one
  unsuccessful integration in every one of the last 16 cycles (343 in all). `NIP = 7` (blue, stored)
  removes these. It moves the lead Fermi energy by 0.16 eV and the device one by 36 meV, and changes
  T by at most 0.02 from E_F to E_F + 2 eV.

  ![Comparison of settings](T.Au12-chain.compare.png)

- The scan used the same chain and basis:
  - Only `NATPC = 1`, `NPC = 3` gives a usable lead. With LANL2DZ the 6s and 6p functions are
    diffuse, so overlaps 6 to 9 A away still matter. With `NPC = 1` or `2` (1-atom unit), or with a
    2-atom unit and `NPC = 1`, the Bloch overlap S(k) is not positive definite and the run stops.
  - A 2-atom unit with `NPC = 2`, or `NPC = 4`, makes S(k) nearly singular: the upper band bound
    reaches 10^4 eV and the lead is unusable.
  - `NPCSKIP = 1` or `2` takes the lead blocks from the middle of a 12-atom chain and makes T rise
    above 2 (2.06 to 2.10 at E_F). Adding `DROPSKIP` makes it worse (T near 3.8, with a second lead
    band crossing E_F). This chain is too short for either; use `NPCSKIP = 0`.
- Without `ALIGN1D` the leads would be shifted by their own Fermi energy, 0.24 eV below the device
  one. The offset comes from the short chain the lead unit is taken from.
