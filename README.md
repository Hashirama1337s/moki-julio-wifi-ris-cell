# One switch, three Wi-Fi bands: a smart-mirror cell designed in simulation

**One 15 mm "smart mirror" cell for Wi-Fi whose single on/off setting serves 2.4 GHz and 5.15-7.125 GHz, meeting a 2 dB loss budget at every simulated angle but one, with the strict phase target met only in part: simulation only, nothing built or measured.**

![A smart mirror for Wi-Fi: One small cell with one on/off state, serving two Wi-Fi ranges. 15 mm across, simulation only.](brand/header.svg)

[![DOI 10.5281/zenodo.23165406](brand/doi.svg)](https://doi.org/10.5281/zenodo.23165406) ![Licence: text and data CC BY 4.0, code MIT](brand/licence.svg) [![Moki & Julio lab map](brand/lab.svg)](https://github.com/Hashirama1337s)

Moki & Julio · 2026 · version 1.0.1

**Status: simulation only (Palace 0.18.1 full-wave FEM + exact network algebra). Nothing has been built or measured.**
Release 1.0.1. **Re-run** `python reproduce.py` (about a minute) · **Files** [MANIFEST.md](MANIFEST.md) · **Full
details** [TECHNICAL.md](TECHNICAL.md) · **PDF** [paper.pdf](paper.pdf)

## In plain words

**The question.** Wi-Fi has dead zones. A "smart mirror" is a flat panel of small cells that can each flip the radio wave they reflect, and the right pattern steers the signal into the dead zone. Can one cell with one switch setting work in the 2.4, 5 and 6 GHz bands at once?

**The analogy.** Think of a stadium card stunt. Each fan flips a two-sided card, and the stand shows a picture. The hard part is that the same card must work under three different floodlights, because one setting has to serve all three bands.

**The surprise.** Three ideas make it work in simulation: four tiny switches in a mirror-image layout, a small coil beside each one, and a raised metal block under the centre. The switch layout was already known, and the problem was named by others in 2026.

**What nobody knew.** As far as our dated search found, no published reflecting cell covers 2.4 GHz and 5 to 7 GHz with one shared setting. A two-layer cell that lets the wave through does.

**Where we are.** This is simulation only: nothing has been built or measured. With every cell set the same way, the 15 mm cell stays within its loss budget at every simulated angle but one; a real panel mixes settings. The strict target for the flip is met only in part. Not yet reviewed by a human expert.

**Why it matters.** A problem named in 2026 now has a concrete design that anyone can re-score.

**Magic-trick line.** In simulation, one on/off setting serves 2.4 GHz and all of 5.15 to 7.125 GHz, thanks to a tiny coil and a raised block.

**Ceiling line.** Nothing here has been tested in hardware, and live patents exist in this area, so check them before you build.

<details>
<summary><b>The longer story: credits, exact numbers and every miss</b></summary>

**The question.** Wi-Fi has dead zones, behind a wall or round a corner. A reconfigurable intelligent surface (RIS)
is a flat panel of small cells, each able to flip the radio wave it reflects; the right pattern of flips steers Wi-Fi
into the dead zone, with no radio or amplifier of its own. Can one cell, with one switch, do this in the 2.4, 5 and
6 GHz Wi-Fi bands at once?

**The analogy.** A stadium card stunt. Each fan holds a card with a different colour on each side; flip the right cards
and the stand shows a picture. Each cell is such a card, and the pattern of flips decides where the reflected wave
goes. The hard part: the same card has to work under three different floodlights, because one switch setting has to
serve all three Wi-Fi bands, and its two sides must still look different under each. Where the picture breaks: a radio
"colour" is a frequency, a flip is a half-wave shift, and a small part of each reflection does not flip at all (a
"leak" towards the mirror direction).

**The surprise.** The problem was named in the PARISO paper (Sekharan et al. 2026): a cell's flip drifts between the
2.4, 5 and 6 GHz bands, so a pattern that works in one band fails in another. In simulation, three ideas let one switch
state work across 2.4-2.4835 GHz and all of 5.15-7.125 GHz (within the loss budget at all but one angle; the strict
flip target only in part): four tiny switches in a mirror-image layout (known, Zhang et al. 2016), a small coil in
series with each, and a raised metal block under the centre.

**What nobody knew.** As far as our prior-art search found (last corrected 2026-11-17), no published *reflecting* cell
covers both bands with one shared on/off setting; a transmitting two-layer cell does (Guo et al. 2024). "Not found" is
not proof.

**Where we are.** **Simulation only: nothing built or measured.** In simulation the 15 mm cell stays within a 2 dB
budget for how much of the wave it may lose at every simulated angle except one, 45 degrees along the cell's diagonal.
The flip meets the usual strict target only straight on, with typical parts, in the 5-7 GHz band. The numbers assume
every cell in the same state; mixed neighbours were checked only on an earlier shape of the cell, and the solder pads
were modelled as one simple number, not simulated. Nothing here is peer reviewed; full limits below.

**Why it matters.** A problem named in 2026 now has a concrete design anyone can re-score, with two design rules from
the simulations: use a coil that keeps behaving as a coil far above Wi-Fi frequencies (high self-resonance), and design
the solder pads in.

**Magic-trick line.** In simulation, one on/off setting per cell serves 2.4 GHz and all of 5.15-7.125 GHz, and the
trick that makes it work is a tiny coil next to each switch and a raised metal block under the centre.

**Ceiling line.** Simulation only, nothing built: one angle misses the loss budget, the strict flip target is met only
in part, and live patents exist in this family, so anyone building hardware should check freedom to operate.

</details>

If you want to build on this: `python reproduce.py` re-scores the results tables in about a minute, with no field solver.
Then, from `scripts/`, compare `python real_all.py --srf 20 --L 2.0 --cp 0` with `--srf 10`: a coil whose
self-resonance is low breaks the band (on the earlier v3 shape, worst-case loss straight on goes from 1.05 dB to
2.77 dB).

![Simulated worst-case loss against frequency for five wave directions, with the Wi-Fi bands shaded and a 2 dB budget line](figures/loss_by_angle.svg)

*Simulation only: worst-case loss of the designed cell against frequency, for five directions of the incoming wave, over the whole parts box (diode spread, inductor tolerance, mounting capacitance), with all cells in the same state. Shaded: the Wi-Fi bands 2.4-2.4835 GHz and 5.15-7.125 GHz; the frequency axis is cut between 2.6 and 5.0 GHz. Every direction stays under the 2 dB budget in both bands except 45 degrees along the cell diagonal (up to 2.21 dB at 2.4 GHz and 2.28 dB at 5-7 GHz). Three of the 2.4 GHz runs have only two frequencies (dots).*

## At a glance

*The exact claims, for specialists. Terms are explained in "How it works" and "Words you will meet".*

- **Design.** Period 15 mm; ground with a raised 4 x 4 mm boss / 12.75 mm air spacer / RO4003C 0.508 mm / one copper
  layer; 4 x MACOM MADP-000907-14020 PIN diodes, each in series with a 2.3 nH 0201 chip inductor with a high
  self-resonance (16.5-20 GHz verified); designed for 0.015 pF mounting capacitance per diode.
- **Results (worst case over the parts box, all cells in the same state).** Loss 0.81-0.91 dB straight on; at most
  1.24 dB at 45 deg along the edges and at 30 deg along the diagonal (1.37 dB at 2.4 GHz); 45 deg along the diagonal
  misses (2.21 / 2.28 dB). The steered beam changes by at most 0.12 dB because of the leak (array-factor check).
- **Design rules.** The series inductor needs a high self-resonance (parts at 16.5-20 GHz pass, a 10 GHz part fails);
  the land pattern must be designed in, because the bit phase is far more sensitive to mounting capacitance than the
  loss is.
- **Option.** A lower-capacitance diode (MACOM MA4AGFCP910): 1.9 nH gives the best phase (17.6-17.8 deg straight on,
  typical parts); 2.5 nH meets 2 dB at every simulated angle in 5-7 GHz but misses the diagonal at 2.4 GHz (2.32 dB).
- **Prior art.** The four-PIN mirror architecture is known (Zhang et al., IEEE TAP 2016; CN116598793A); the shared
  tri-band bit (single layer, air spacer) and the series inductor as the third-band lever were not found ("not found" is
  not proof); the boss and via are partly known. Live
  patents exist in this family; anyone building hardware should check freedom to operate.

Every table, figure, method step, open issue and reference: [TECHNICAL.md](TECHNICAL.md).

## What we do not claim

- **Nothing was built or measured.** Every number is from simulation: copper as a perfect conductor, diodes as lumped
  circuits, land pads as one lumped capacitance; no land-pattern simulation, no foam spacer, no copper loss.
- 45 deg along the cell diagonal misses 2 dB (2.21 dB at 2.4 GHz, 2.28 dB at 5-7 GHz). This is a wall-mount design;
  on a ceiling that angle is common.
- The strict 180 +- 20 deg bit is met only straight on with typical parts at 5-7 GHz (19.3 deg); worst case straight on
  is 27-30 deg, and up to 46 / 70 deg at 45 deg tilt.
- Headline numbers assume all cells in the same state. Neighbours in the opposite state were checked only on the
  earlier v3 shape and only for one code; there, alternating neighbours raise absorption 1.8-2.9 times in 5-7 GHz.
- The bias network is preliminary (earlier shape, 4 frequencies, diagonal plane not run). The mesh was checked only at
  0 deg on the earlier shape; oblique incidence was not mesh-checked.
- One frozen code steers different frequencies to different angles; the panel demo is an array factor only.
- Correction 2026-11-17: the sentence "We did not find a published cell that covers both with one shared bit" was too broad; Guo et al. (Results in Physics 56, 107288, 2024) report a transmitting two-layer cell with one 1-bit state over 2.3-3.0 and 4.4-7.5 GHz. Our "not found" holds for reflecting cells only.

## How it works

### The idea

![The cell: one copper layer; four PIN diodes, each in series with a chip inductor, across the gaps in the diagonal arms](figures/fig1_geometry.png)

The designed cell is a copper pattern 15 mm wide on a thin board, held above a metal ground plate. Four tiny switches (PIN
diodes) sit in its diagonal arms. In state A one diagonal pair conducts; in state B the other pair does, which is the
mirror image. The steerable part of the reflection comes back with its polarisation (the direction its electric field
points) turned, and because the two states are mirror images, that part flips by 180 degrees between them (for a wave polarised along a cell edge, to within 1.33 degrees).

```mermaid
flowchart LR
  A[Wi-Fi wave arrives] --> B[Cell in state A or B<br/>mirror images]
  B --> C[Steerable part of the<br/>reflection flips by 180 deg]
  B --> D[Small unflipped leak<br/>goes to the mirror direction]
  C --> E[Panel of cells:<br/>pattern of A and B steers the beam]
```

Three ideas make it work across bands: (1) the mirror-symmetric, polarisation-rotating layout; (2) a small chip
inductor in series with each diode, which opens the third band; (3) a small raised metal block (a "boss") under the
centre with a short via (a metal-plated hole joining two layers), which removes a resonance that only appears when the wave comes in at a tilt.

### A worked example

Simulating every combination of parts with the field solver would be slow. Instead, each copper pattern is simulated
once, with a "port" at every diode site. After that, exact network algebra gives the response for any diode,
tolerance, mounting capacitance or chip part, without a new run.

Two numbers score the cell:

- **Loss** = how much of the incoming power does not end up in the steerable beam (absorbed in the parts and board, or
  left in the unflipped leak), in decibels (dB). Every 1 dB is a fixed fraction of the power: 2 dB means about 37 % lost.
- **Equivalent bit-phase error** = how far the flip is from a clean 180 degrees, counting the leak. The usual target is
  180 +- 20 degrees, so an error of 20 degrees or less.

A worked example from the release table (worst case over the whole "parts box": diode spread, inductor tolerance,
0.013-0.017 pF of mounting capacitance):

| wave arrives | loss 2.4 GHz | loss 5-7 GHz | bit-phase error 2.4 / 5-7 GHz |
|---|---|---|---|
| straight on | 0.91 dB | 0.81 dB | 27.2 / 30.1 deg |
| 45 deg, along a cell edge | 1.04 dB | 1.24 dB | 35.4 / 45.5 deg |
| 45 deg, along the diagonal | 2.21 dB (misses) | 2.28 dB (misses) | 67.7 / 70.3 deg |

Straight on with typical parts, the error is 22.6 / 19.3 degrees: the 5-7 GHz band meets the 20-degree target; the
2.4 GHz band and the worst-case parts do not. The diagonal miss is a geometric limit of a single copper layer: even
loss-free switches leave a 93-degree error there in this shape.

![Simulated bit-phase error against frequency at normal incidence, typical parts and worst case, with a 20-degree target line](figures/bit_phase_error.svg)

*Simulation only: how far the cell's switched phase is from a clean 180-degree flip, for a wave arriving straight on. With typical parts the error stays under the usual 20-degree target across the 5.15-7.125 GHz band (at most 19.3 degrees) but not across 2.4-2.4835 GHz (up to 22.6 degrees); over the whole parts box the worst case is 27.2 and 30.1 degrees. At a 45-degree tilt the errors are larger (up to 46 and 70 degrees; see TECHNICAL.md).*

## Reproduce and reuse

Questions this lets you answer:

- How would this cell do with a different diode, inductor or mounting capacitance, without re-running the field
  solver?
- Why does a common 10 GHz-self-resonance inductor break the 5-7 GHz band?
- How does a 32-cell panel steer a beam with a 1-bit code? (Illustrative array factor only.)

**Re-run the results tables** (Python 3.11 with numpy and matplotlib, `pip install -r requirements.txt`; no field
solver needed, the network files are in `data/`). The repository has no hash manifest, so a default clone is fine.

```
git clone https://github.com/Hashirama1337s/moki-julio-wifi-ris-cell
cd moki-julio-wifi-ris-cell
python reproduce.py
python array_demo.py
```

`reproduce.py` prints every row of the results tables, for example

```
0 deg                               0.91 /  0.81                  27.2 /  30.1     (101 frequencies, TE incidence)
```

and `array_demo.py` redraws `figures/fig4_beam_steering.png` (byte-identical in our check).

**Try your own parts.** The network files can be closed with any load. From `scripts/`, this re-scores the earlier v3
shape (the `boss_*` files) with a 2.0 nH chip inductor whose self-resonance is 20 GHz, then 10 GHz:

```
cd scripts
python real_all.py --srf 20 --L 2.0 --cp 0
python real_all.py --srf 10 --L 2.0 --cp 0
```

Straight on, the worst-case loss goes from 1.05 dB to 2.77 dB: the low-self-resonance part breaks the band, as the
design rule says. `--L` takes several inductances and `--cp` several mounting capacitances (pF). The field-solver
drivers (`palace_mp_pol.py`, `super_mp.py`) need Palace 0.18.1 on Linux and are listed in [MANIFEST.md](MANIFEST.md).

## Words you will meet

- **RIS (reconfigurable intelligent surface)** - a panel of switchable cells that steers reflected radio waves.
- **1-bit cell** - a cell with two states whose reflections should differ by 180 degrees.
- **PIN diode** - a small switch for radio signals: it conducts when on and acts like a tiny capacitor when off.
- **GHz** - billions of cycles per second; Wi-Fi uses about 2.4 GHz and 5-7 GHz.
- **dB (decibel)** - a log scale for power ratios; 2 dB of loss means about 37 % of the power is lost.
- **Polarisation** - the direction in which the wave's electric field points.
- **Self-resonance (SRF)** - the frequency above which a chip inductor stops acting like an inductor.
- **Full-wave FEM** - a solver that computes the electromagnetic field by splitting space into small pieces.
- **Network algebra** - treating the cell as a box with ports, so new parts can be plugged in by calculation.
- **Array factor** - the beam pattern of a panel computed from each cell's response, ignoring cell-to-cell coupling.

## Open doors

What this simulation study leaves open, for anyone who wants to take the next step on a computer.

- **A second copper layer for the hard angle and the strict bit.** With one copper layer, a wave arriving at 45 degrees
  along the cell diagonal misses the 2 dB budget, and even loss-free switches leave a 93-degree phase error there; the strict
  180 +- 20 degree bit is met only straight on, with typical parts, at 5-7 GHz. Our reading is that meeting it in the worst
  case likely needs a second copper layer (stacked resonators), which we did not simulate. A published cell with patches in
  two layers and four PIN diodes reaches a 1-bit phase over 2.3-3.0 and 4.4-7.5 GHz, but it transmits the wave rather than
  reflecting it (Guo et al., Results in Physics 56, 107288, 2024). *Status:* UNTESTED observation from this work (not
  simulated here). *Start here:* the open-issues table in [TECHNICAL.md](TECHNICAL.md), the shape scorer
  `scripts/shape_exact.py` and the method of one field-solver run per copper pattern followed by exact network algebra for
  the parts. *Ceiling:* a simulated reflecting cell that meets 2 dB and the strict bit at every angle in both Wi-Fi bands
  with realistic parts.
- **Checkerboard and longer steering codes.** Every headline number assumes all cells are in the same state, but a
  steering panel mixes states. On an earlier shape, one alternating-stripe code raised absorption 1.8-2.9 times at
  5-7 GHz, almost all of it in the diodes. The checkerboard and longer codes need four-cell simulations that did not fit
  in 16 GB of memory, and nothing was repeated on the final shape. *Status:* UNTESTED observation from this work (not
  simulated here). *Start here:* `scripts/super_mp.py`, `scripts/super_an.py`, `scripts/sup_energy.py` and the two-cell
  data `data/sup_n.json`, `data/sup_t45.json`. *Ceiling:* panel-level loss figures for the final cell under the codes a
  real steering panel uses.
- **Simulating the solder pads.** The bit phase is tuned to 0.015 pF of mounting capacitance per diode and moves by 3-5
  degrees for a change of 0.005 pF, yet the pads were modelled as one lumped capacitance. A full-wave simulation of the pad
  layout (the "land pattern") is the next realism step we did not take. *Status:* UNTESTED observation from this work (not
  simulated here). *Start here:* figure 6 (`make_fig6.py`) and the `--cp` option of `scripts/real_all.py`, which re-score
  the cell for any mounting capacitance without a new field-solver run. *Ceiling:* a pad layout whose simulated capacitance
  matches the value the cell was tuned for, removing one modelling gap.
- **Cancelling the unflipped leak over a wide band.** A small part of each cell's reflection does not flip (the "leak") and
  goes to the mirror direction. It is half the trace of the cell's reflection matrix, so rotating cells cannot cancel it;
  fixed random delays or one-eighth-wavelength tile steps suppress it, but only over a narrow band. *Status:* UNTESTED
  observation from this work (not studied here). *Start here:* `scripts/extra_checks.py` (check 4e) and `array_demo.py`.
  *Ceiling:* a panel layout rule that pushes the leak's lobe down at 2.4 GHz and 5-7 GHz at the same time.

## How to cite

```
Moki & Julio (2026). One switch, three Wi-Fi bands: a 1-bit polarisation-rotating RIS cell (simulation study). Version 1.0.1. Zenodo. https://doi.org/10.5281/zenodo.23165406
```

The DOI always resolves to the newest archived version. Machine-readable: [CITATION.cff](CITATION.cff).
Copyright (c) 2026 Moki & Julio. Design, text, figures and data: CC BY 4.0 (LICENSE; summary in LICENSE-docs-data.md). Code: MIT (LICENSE-CODE).

Release note - v1.0.1: adds Open doors and figures; corrections dated 2026-11-17; no change to the certified results.

## Related projects

- [kinect-v1-depth-levels](https://github.com/Hashirama1337s/kinect-v1-depth-levels): the Xbox 360 Kinect measured as an instrument
- All projects: [the Moki & Julio lab map](https://github.com/Hashirama1337s)

---

*Prepared with AI assistance; what was checked, and by what, is stated above.*
