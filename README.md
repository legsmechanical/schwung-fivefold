# Fivefold

A west coast wavefolder for [Schwung](https://github.com/charlesvestal/schwung) on Ableton Move: one
audio effect, one page of knobs.

The folding law is a circuit model of the classic five-cell parallel timbre folder, from F. Esqueda,
H. Pöntynen, V. Välimäki and J. D. Parker, ["Virtual Analog Buchla 259
Wavefolder"](https://www.dafx17.eca.ed.ac.uk/papers/DAFx17_paper_82.pdf), DAFx-17: five op-amp
folding cells side by side, each silent until the input passes its threshold, summed with a direct
path. Turn FOLD up and peaks fold back on themselves, one cell after another, so the harmonics
sweep and shift instead of simply piling up as they do in a clipper.

## Knobs

| Knob | Range | |
|---|---|---|
| FOLD | 0..100 % | Drive into the folder. 0 is the edge of the first fold; 100 is the circuit's full 10 V swing, all five cells folding |
| SYM | -100..+100 % | Offsets the wave before it folds. 0 folds both halves alike (odd harmonics only); away from 0 the halves fold apart and even harmonics come in |
| STAGE | 1..3 | Folders in series, each folding the last one's output again at the same FOLD. 2 and 3 go well past the original circuit |
| TRACK | 0..100 % | 100 drives every input into the folder as hard as a full-scale oscillator, then gives the sound its own envelope back, so a quiet note folds exactly like a loud one. 0 folds by input level, as the circuit does |
| TONE | 200..20000 Hz | A one-pole low-pass on the folded sound. 20000 = off, the default; 1330 Hz is the circuit's own output filter |
| LOW | 20..1000 Hz | Nothing below it is folded: the low end passes clean, through a phase-matched crossover. 20 = off |
| MIX | 0..100 % | Folded against dry |
| OUT | -24..+12 dB | Output level. Nothing limits the output |

FOLD and STAGE change the timbre, not the level: a folded wave's peaks stay at the input's and its
loudness within a few dB (with TRACK; at TRACK 0 the level follows the input, as in the circuit).
The correction is a table measured on the processing path itself (`tools/probe/comp_gen.c`).

Requires Schwung 1.5.0. Install it from the Schwung manager's module list, or build it yourself:

```bash
scripts/build.sh        # Docker, gcc 12.2.0 for aarch64
scripts/install.sh      # to move.local, the stock tree
```

## How it is built

- **The law** is the paper's eqs. 13-18, with each cell's threshold taken as the point where its
  output crosses zero (`b/a`), so the law is continuous; the thresholds as printed are rounded and
  would leave a step of up to 4 mV where a cell switches on.
- **Antialiasing** is second-order antiderivative antialiasing (ADAA2) at 8x oversampling with
  Kaiser halfband resamplers. The paper's own method (polyBLAMP) needs a known sinusoidal input;
  ADAA works on any audio. ADAA2 is evaluated segment by segment on the law's linear pieces, never
  by subtracting large antiderivatives, which falls apart for slow or quiet signals on an offset.
- **Measured aliasing**, non-harmonic energy below 16 kHz against the total, a 0.5 FS sine at full
  FOLD: one stage -94 to -109 dB, two stages -64 to -90 dB, three stages -44 to -65 dB (110 Hz to
  2.5 kHz fundamentals).
- **Cost** on the Move (Cortex-A72), one instance: about 4 % of a core with one stage, 6 % with three,
  about 7 % with LOW on.

`tests/run.sh` runs the suite (the law, its antiderivatives, harmonics, aliasing, TRACK, LOW, MIX,
DC, clicks, the host contract) and, with a Schwung checkout at `SCHWUNG_SRC`, upstream's own page
planner and the help-text fit check.

## License

MIT.
