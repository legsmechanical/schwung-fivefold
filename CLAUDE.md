# Fivefold — a west coast wavefolder (audio_fx)

Built 2026-12-14 from Josh's ask: *"a buchla-style aggressive wave folder"*. The law is the circuit
model in Esqueda, Pöntynen, Välimäki, Parker, "Virtual Analog Buchla 259 Wavefolder", DAFx-17
(eqs. 13-21), written fresh from the paper. Stereoid is the template for everything around the DSP.

## Shape

- `dsp/fivefold.{h,c}` — the effect. Interleaved stereo float in place, no host types.
- `src/fivefold_module.c` — the host contract only (audio_fx v2, int16, stringly params, state).
- `src/module.json` — ONE page of eight: FOLD SYM STAGE TRACK / TONE LOW MIX OUT.
- `tests/test_fivefold.c` — the laws measured on the output, plus the host contract.
  `tools/pages_check.mjs` runs upstream's validator and planner; `tools/check_help.mjs` measures help
  lines in pixels. Both need `SCHWUNG_SRC` (default `../schwung-current`).
- `dsp/fivefold_comp.h` — GENERATED level table (`tools/probe/comp_gen.c`). Regenerate it when the
  law, the band limits or the resamplers change; `test_level` fails if it no longer holds.
- `tools/probe/` — measurement programs (alias, ADAA2 conditioning, device bench). Not shipped.

## Rules that bite

- **ADAA2 must never subtract antiderivatives.** The textbook form `2 (D01 - D12) / (x0 - x2)` with
  `D = (F2(a) - F2(b)) / (a - b)` is ill-conditioned: F2 is ~800 at 10 V, and a 1e-4 V wobble on a
  10 V offset came out 100 V wrong. It hid from every alias test because TRACK keeps steps large;
  SYM with TRACK 0, or the slow top of a bass note, would have hit it. The fix is in `fold_adaa`:
  one segment means the law at the mean of three inputs (exact), and across kinks D integrates F1
  piecewise from each cubic's own divided difference. `test_quiet_on_offset` guards it.
- **Thresholds are b/a, not the printed T.** The paper rounds T to four places; as printed the law
  steps by up to 4.2 mV (cell V5) where a cell switches on. `test_law` checks continuity exactly at
  each threshold.
- **The cost was the resamplers, not the folding.** Halfbands that test every tap for zero and
  `memmove` their history per sample cost half the budget. They are polyphase now: symmetric tap
  pairs, the center phase a plain delay, a doubled ring buffer. Controls smooth per input frame,
  not per 8x sample. Measure on the device (`tools/probe/bench.c`), not the Mac: the Mac said 1 %
  when the Move said 11 %.
- **gcc 12.2 (aarch64) ICEs** vectorizing the test file's `fmax` reduction at `-O3`. The module
  builds fine at `-O3`; for an on-device test run, compile the test file at `-O2`.
- **No process-global state.** `create_instance` runs on the loader thread; the segment table lives
  in the instance.
- A switched-on stage is PRIMED (its ADAA state and the band-limit filter feeding it settled at the
  current input) and fades in; stages above the last one heard do not run.
- `-O3`, not `-Ofast`. Compiler pinned at gcc 12.2.0; `build.sh` reads the pin out of the `.so`.
- Install to the STOCK tree only (`schwung/modules/audio_fx/fivefold`); dbx-host's `audio_fx` is a
  symlink to it.
- **Level is held by a table, capped at the peak.** Uncorrected, the output fell 8-23 dB as FOLD
  and STAGES rose. Matching loudness alone put a folded sine's peaks up to 7 dB over the input's,
  and the chain is int16, so the table restores loudness only as far as the peak allows.
- **TONE defaults to off** (the ask was "aggressive"); 1330 Hz, the circuit's own filter, is on the
  knob. At STAGE 3 it takes 12 dB off.
- The UI and help say "west coast" and "a classic timbre circuit", not the product's name; the paper
  is cited by its title in source and README.

## Releasing

`src/module.json` version, then an ANNOTATED tag (`git tag -a v0.1.0`, the annotation is the release
notes) and push it. `.github/workflows/release.yml` tests in debian:bookworm, builds, checks the
tarball and the tag/version agreement, publishes, and commits `release.json` to `main`. Run
`tools/check_help.mjs` locally before tagging: it skips in CI.
