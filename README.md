# 5Fold

A west coast wavefolder for [Schwung](https://github.com/charlesvestal/schwung) on Ableton Move,
modeled on the **Buchla 259**'s timbre circuit: five folding cells in parallel. Push a signal past a
cell's threshold and its peaks fold back on themselves, one cell after another, so the harmonics
sweep and shift as you turn it up instead of piling up the way a clipper's do.

One audio effect, one page of seven knobs in signal order, about half a percent of a core.

## Quick start

1. Put 5Fold on a track's FX slot.
2. Feed it something simple: a sine or triangle synth patch, a bass, a sub. Plain waves fold best.
3. Turn **FOLD** slowly from 0 to 100 and listen to the harmonics move.
4. Nudge **SYM** off center to bring in even harmonics, for a hollow, buzzier sound.
5. Too bright? Turn **TONE** down to about 41%: 1.3 kHz, the 259's own output filter.

## The knobs

| Knob | Range | What it does |
|---|---|---|
| IN | -12..+24 dB | Drive into the folder. FOLD is set for a synth peaking around -12 dBFS: turn IN up for a quieter one, down for a hotter one. It changes the folds, not the level |
| FOLD | 0..100 % | How hard the sound drives the folder. 0 is the edge of the first fold; 100 folds through all five cells |
| SYM | -100..+100 % | Offsets the wave before it folds. 0 gives odd harmonics only; away from 0 the two halves fold differently and even harmonics come in |
| TONE | 0..100 % | Low-pass on the folded sound. 100 % is open (the default); 41 % is 1.3 kHz, the 259's filter; 50 % is 2 kHz; 0 % is 200 Hz |
| LOW | 0..100 % | Everything below this frequency skips the folder and stays clean. 0 % is off; 41 % is 100 Hz, 59 % is 200 Hz, 100 % is 1 kHz |
| OUT | -24..+12 dB | Output level |
| MIX | 0..100 % | Dry against folded |

TONE and LOW are frequency knobs that sweep by pitch rather than by Hz: each detent is the same
musical interval (about a third of a semitone), so the whole knob is useful.

FOLD and IN change the timbre, not the volume: the folded sound leaves at about the level it came in,
peaks no higher. Louder playing folds more, and a note mellows as it fades, as on the hardware. A
sound too quiet to fold, like a synth's chorus hiss, passes at its own level.

## Starting points

| For | Try |
|---|---|
| Classic west coast lead | A sine or triangle in, FOLD 40-70, SYM 0, TONE 41 % |
| Brassy, hollow buzz | FOLD 60, SYM 30-50 |
| Bass that folds but keeps its weight | FOLD 50-80, LOW 45-60 % |
| Folds that open with the playing | Play softer and harder (or put velocity on the synth's level); raise IN if it barely folds |
| Grit on drums or a full mix | FOLD 20-40, MIX 30-50 |
| Moving timbre | Automate or modulate FOLD: sweeping it is the 259's signature sound |

## Tips

- **Simple sources fold best.** A sine shows every fold. A sawtooth or a dense chord is already
  full of harmonics and turns to noise quickly.
- **Nothing folds?** The source is quieter than FOLD expects: turn IN up.
- **SYM at high FOLD** changes the sound more than at low FOLD: small moves go a long way.
- **LOW keeps a mix together.** Folding a kick or a sub throws its energy upward and the bottom
  goes away; LOW lets the low end through untouched.
- 5Fold's help page on the Move explains each knob.

## Install

Requires Schwung 1.5.0. Install it from the Schwung manager's module list, or build it yourself:

```bash
scripts/build.sh        # Docker, gcc 12.2.0 for aarch64
scripts/install.sh      # to move.local, the stock tree
```

## Under the hood

Close to the circuit and light on the CPU, rather than a full model: Schwung runs on the Move's
Compute Module, and a stock Move's CM4 has little to spare.

- **The law** is the paper's eqs. 13-18, with each cell's threshold taken as the point where its
  output crosses zero (`b/a`), so the law is continuous; the thresholds as printed are rounded and
  would leave a step of up to 4 mV where a cell switches on. It is five compares a sample.
- **Antialiasing** is second-order antiderivative antialiasing (ADAA2) at 2x, through one 47-tap
  halfband each way (12 multiplies a sample). On one linear piece of the law, ADAA2 is the law at
  the mean of the last three samples, so the common case costs next to nothing; across a kink it
  integrates piece by piece, never by subtracting large antiderivatives. The paper's own method
  (polyBLAMP) needs a known sinusoidal input; ADAA works on any audio. It rolls the folded sound off
  gently at the top (-1.5 dB at 10 kHz).
- **Measured aliasing**, non-harmonic energy below 16 kHz against the total, a 0.5 FS sine:
  FOLD 100 -95 / -78 / -60 / -47 dB at 110 / 440 / 1002 / 2490 Hz; FOLD 60 -105 / -88 / -76 / -66.
  As clean as 4x with first-order ADAA, at half its cost.
- **Level** is restored for the drive the folder actually sees (FOLD x IN x the input's peak),
  so anything too quiet to fold (a chorus's hiss, a noise floor) leaves at the level it came in.
  The input's peak is held for 50 ms, read through a parabola on the samples around it: a
  follower that sags between peaks, or reads them where the samples happen to land, wobbles the
  gain into sidebands. When every peak of the last 25-50 ms is 6 dB under it, the sound has really
  stopped, and it falls in 5 ms.
- **Past 9.5 V** (IN and SYM can drive there) the law is held flat, so the output stays bounded.
- **TONE and LOW** are knob positions mapped to Hz exponentially, and smoothed as positions, so a
  sweep glides evenly in pitch.
- **Everything else** (LOW's crossover, TONE, DC, level) runs at 44.1 kHz; the dry and low
  bands are delayed to meet the folded path exactly (23 frames, 0.5 ms).
- **Cost**, one instance, measured on a CM5 Move: 0.6 % of a core, 0.75 % with LOW and TONE on. A
  CM4 is roughly 2x slower (an estimate; not measured).

`tests/run.sh` runs the suite (the law, harmonics, level, aliasing, dynamics, INPUT, hiss, alignment, LOW, MIX, DC,
clicks, the host contract) and, with a Schwung checkout at `SCHWUNG_SRC`, upstream's own page
planner and the help-text fit check.

The folding law is from F. Esqueda, H. Pöntynen, V. Välimäki and J. D. Parker, ["Virtual Analog
Buchla 259 Wavefolder"](https://www.dafx17.eca.ed.ac.uk/papers/DAFx17_paper_82.pdf), DAFx-17,
written fresh from the paper.

## License

MIT.
