# 5Fold — a west coast wavefolder (audio_fx)

Built 2026-12-14 from Josh's ask: *"a buchla-style aggressive wave folder"*. The law is the circuit
model in Esqueda, Pöntynen, Välimäki, Parker, "Virtual Analog Buchla 259 Wavefolder", DAFx-17
(eqs. 13-21), written fresh from the paper. Stereoid is the template for everything around the DSP.

Renamed Fivefold → **5Fold** (Josh, 2026-12-14) as a display name only: the id, the `.so`, the
install folder and the repo stay `fivefold`, so saved projects keep finding it.

## Shape

- `dsp/fivefold.{h,c}` — the effect. Interleaved stereo float in place, no host types.
- `src/fivefold_module.c` — the host contract only (audio_fx v2, int16, stringly params, state).
- `src/module.json` — ONE page of eight, in signal order (Josh, 2026-12-16: "roughly mirrors signal
  flow"): IN FOLD SYM TONE / LOW OUT MIX. TRACK was removed the same day (below).
- `tests/test_fivefold.c` — the laws measured on the output, plus the host contract.
  `tools/pages_check.mjs` runs upstream's validator and planner; `tools/check_help.mjs` measures help
  lines in pixels. Both need `SCHWUNG_SRC` (default `../schwung-current`).
- `dsp/fivefold_comp.h` — GENERATED level table (`tools/probe/comp_gen.c`). Regenerate it when the
  law, the band limits or the resamplers change; `test_level` fails if it no longer holds.
- `tools/probe/` — measurement programs (alias, level table, device bench). Not shipped.

## Rules that bite

- **CPU comes first** (Josh, 2026-12-14): "optimization and resource conservation is critical … cm4
  is constrained. i want it to sound musical and close." Close to the 259, not a full model. STAGE
  (folders in series) was cut: not on the 259, and it multiplied cost and aliasing. One path: 2x,
  ADAA2, one 47-tap halfband each way, everything else at 1x. 0.5-0.7 % of a CM5 core.
- **The test Move is a CM5** (Cortex-A76 @ 2.4 GHz), not a CM4 (A72 @ 1.5 GHz). Figures measured on
  it understate a stock Move's cost about 2x; earlier notes saying "A72" were wrong.
- **2x ADAA2 beats 4x ADAA1** on both counts: as clean or cleaner, at half the cost. ADAA2 on one
  linear piece is the law at the mean of three samples, so it costs no more than ADAA1 there.
- **TONE and LOW are knob % mapped to Hz exponentially** (Josh: "i want continuous params …
  scale in a useful musical way"; lists were refused). Neither host has a knob taper: a knob steps
  0.5 % of its range a detent, so a param declared in Hz steps evenly in Hz (100 Hz of TONE a
  detent). The cost is a % readout, not Hz; help and README give landmarks (TONE 41 % = 1.3 kHz,
  LOW 41 % = 100 Hz).
- **The level follower must not move on a steady tone.** It sets the folded path's gain; a 1 ms
  attack follower sagged between peaks and read them where the samples landed, and the wobble came
  out as sidebands 20 dB over the aliasing at 1 kHz. Instant attack, parabolic peak, 50 ms hold.
  `test_dynamics` checks 1002 Hz stays at -76 dB.

- **Quiet input must leave at its own level** (Josh, 2026-12-16: a Juno's chorus hiss "gets amped
  way up when 5fold is on the track"). Three causes, all fixed; `test_hiss` guards them:
  the level table was taken at FOLD's volts as if every input were full scale, so anything too
  quiet to fold got the whole makeup (+20 dB at FOLD 100, TRACK 0): it is now taken at the drive
  the folder actually sees (`log_drive`). The follower sat on a stopped note for ~0.4 s, so the
  hiss under it got the note's gain: when every peak of the last 25-50 ms is 6 dB under it, it
  now falls in 5 ms (half a period of 20 Hz always holds a peak, so steady and decaying tones never
  trip it). TRACK made it far worse (+40-50 dB at TRACK 50, full folds down to -60 dBFS).
- **TRACK is gone** (Josh, 2026-12-16, "do we even need track?" -> "remove it"). It drove every
  input to full swing; INPUT covers the real need (a quiet synth that will not fold), and the
  folder now responds to dynamics as the hardware does. Old states' `track=` is ignored.
- **FOLD is calibrated for -12 dBFS** (`FF_NOMINAL`): a sound peaking there swings the folder to
  FOLD's volts. Without TRACK, a full-scale calibration left a typical synth barely folding at the
  defaults. The level table is measured with a sine at FF_NOMINAL.
- **INPUT is drive, not level**: the gain back restores the input's own level, so it moves the
  folds only. Josh weighed a hardware-like level instead (fixed output scale, no makeup; branch
  `hardware-like`, 2026-12-16): it put a Juno's hiss 14 dB over the notes at the defaults, so he
  kept the level that follows the input. The gain is on the folded path only; dry and LOW never
  get any.
- **The law is held flat past 9.513 V** (`FF_RAIL`, the 6th segment), where the last cell's steep
  segment reaches the law's largest swing below it (3.39). INPUT +24 and SYM drive far past 10 V,
  where the paper's law grows without bound. SYM's offset is capped at half the rail, or a quiet
  note on SYM 100 at FOLD 100 sat on the flat and went silent.
- **ADAA2 must never subtract antiderivatives.** The textbook form `2 (D01 - D12) / (x0 - x2)` with
  `D = (F2(a) - F2(b)) / (a - b)` is ill-conditioned: F2 is ~800 at 10 V, and a 1e-4 V wobble on a
  10 V offset came out 100 V wrong. It hid from every alias test because a full swing keeps steps
  large; SYM on a quiet note, or the slow top of a bass note, would have hit it. The fix is in `fold_adaa`:
  one segment means the law at the mean of three inputs (exact), and across kinks D integrates F1
  piecewise from each cubic's own divided difference. `test_quiet_on_offset` guards it.
- **Thresholds are b/a, not the printed T.** The paper rounds T to four places; as printed the law
  steps by up to 4.2 mV (cell V5) where a cell switches on. `test_law` checks continuity exactly at
  each threshold.
- **Resamplers are polyphase**: symmetric tap pairs, the center phase a plain delay, a doubled ring
  buffer. Controls ramp per block. Measure on the device (`tools/probe/bench.c`), not the Mac: the
  Mac once said 1 % when the Move said 11 %.
- **The dry and low bands are delayed by `latency` (23 frames)** to meet the folded path;
  `test_alignment` catches a frame off (MIX 50 combs at 5 kHz, LOW's bands stop summing flat).
- **gcc 12.2 (aarch64) ICEs** vectorizing the test file's `fmax` reductions, even at `-O2`. The
  module builds fine at `-O3`; for an on-device test run, compile the test file with
  `-O2 -fno-tree-vectorize`.
- **No process-global state.** `create_instance` runs on the loader thread; the segment table lives
  in the instance.
- `-O3`, not `-Ofast`. Compiler pinned at gcc 12.2.0; `build.sh` reads the pin out of the `.so`.
- Install to the STOCK tree only (`schwung/modules/audio_fx/fivefold`); dbx-host's `audio_fx` is a
  symlink to it.
- **Level is held by a table, capped at the peak.** Uncorrected, the output fell 8 dB and more as
  FOLD rose. Matching loudness alone put a folded sine's peaks up to 7 dB over the input's,
  and the chain is int16, so the table restores loudness only as far as the peak allows.
- **TONE defaults to off** (the ask was "aggressive"); 1330 Hz, the circuit's own filter, is on the
  knob.
- Naming the Buchla 259 as the model is fine (Josh, 2026-12-14): README and help say so. The
  README is a quick use guide first (quick start, knobs, starting points, tips); the DSP notes sit
  under "Under the hood".

## Releasing

`src/module.json` version, then an ANNOTATED tag (`git tag -a v0.1.0`, the annotation is the release
notes) and push it. `.github/workflows/release.yml` tests in debian:bookworm, builds, checks the
tarball and the tag/version agreement, publishes, and commits `release.json` to `main`. Run
`tools/check_help.mjs` locally before tagging: it skips in CI.
