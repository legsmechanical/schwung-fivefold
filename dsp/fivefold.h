/* fivefold.h — a wavefolder after a classic west coast timbre circuit.
 *
 * The folding law is the circuit model published in F. Esqueda, H. Pöntynen,
 * V. Välimäki and J. D. Parker, "Virtual Analog Buchla 259 Wavefolder",
 * Proc. DAFx-17, Edinburgh 2017: five op-amp folding cells in parallel beside
 * a direct path (their eqs. 13-18), and the circuit's one-pole low-pass as
 * TONE (eqs. 19-21). Nothing here is taken from anyone's code.
 *
 * Built to be cheap: the law is a handful of compares, so the cost is the
 * resampling, and that is held to one 2x halfband each way (12 multiplies a
 * sample). Everything else runs at the base rate. Second-order antiderivative
 * antialiasing (ADAA2) on the 2x signal: under -78 dB of aliasing to 440 Hz
 * and -60 dB at 1 kHz with FOLD full, as clean as 4x with ADAA1, at half the
 * cost.
 *
 * What this adds to the circuit, because an effect is fed arbitrary audio and
 * not a 5 V sine:
 *   - INPUT: drive into the folder, in dB, beside FOLD.
 *   - LOW: a crossover below which the signal is not folded at all.
 *   - level: the folded path leaves near the input's own loudness, whatever
 *     FOLD and INPUT do, without letting a folded sine peak above the input,
 *     and a sound too quiet to fold (a synth's hiss) at the level it came in.
 *
 * Interleaved stereo float at 44100 Hz, in place. No host types.
 */
#ifndef FIVEFOLD_H
#define FIVEFOLD_H

#define FF_SR            44100.0f   /* the folder runs at twice this */

#define FF_FOLD_MIN      0.0f      /* % */
#define FF_FOLD_MAX      100.0f
#define FF_SYM_MAX       100.0f    /* +/- % */
/* TONE and LOW are knob positions, 0..100 %, mapped to Hz exponentially: the
 * host steps a knob evenly, and an ear hears frequency by ratio, so every
 * detent moves the same musical interval (about a third of a semitone of
 * TONE, a fifth of LOW's). In Hz a detent was 100 Hz of TONE: 75 % of the
 * knob sat above 5 kHz, where a one-pole does almost nothing. */
#define FF_TONE_MIN      0.0f      /* % -> 200 Hz */
#define FF_TONE_MAX      100.0f    /* % = open: the filter is out */
#define FF_TONE_HZ_LO    200.0f
#define FF_TONE_HZ_HI    20000.0f
#define FF_TONE_259      1330.0f   /* Hz, the circuit's own: 1/(2 pi RF2 C), eq. 20 */
#define FF_LOW_MIN       0.0f      /* % = off */
#define FF_LOW_MAX       100.0f    /* % -> 1000 Hz */
#define FF_LOW_HZ_LO     20.0f
#define FF_LOW_HZ_HI     1000.0f
#define FF_IN_MIN        -12.0f    /* dB: drive into the folder */
#define FF_IN_MAX        24.0f
#define FF_OUT_MIN       -24.0f    /* dB */
#define FF_OUT_MAX       12.0f

/* FOLD maps to the circuit's input amplitude in volts, exponentially:
 * 0 % = 0.6 V, the first cell's threshold (below it the circuit is a plain
 * gain of 5, so any travel there would be dead), 50 % = 2.45 V, 100 % = 10 V,
 * the top of the range the paper sweeps (its Fig. 8). */
#define FF_VOLTS_MIN     0.6f
#define FF_VOLTS_MAX     10.0f
#define FF_COMP_N        33         /* level table: FOLD steps (log volts) */

/* V: past this the law is held flat. It is where the last cell's steep
 * segment reaches the law's largest swing anywhere below it (3.39, at 4.08 V),
 * so the folder's output is bounded however hard INPUT and SYM drive it. */
#define FF_RAIL          9.513f
#define FF_SEGS          6          /* the law's linear pieces: -6..6, the outer two the rail */
/* The level FOLD is set for: a sound peaking here swings the folder to
 * FOLD's volts (0.6 V at 0 %, 10 V at 100 %). -12 dBFS, about where a synth
 * plays; INPUT moves a hotter or quieter one to it. */
#define FF_NOMINAL       0.25f
#define FF_HB_MAXN       47         /* halfband taps (4k+3) */
#define FF_DLY           32         /* base-rate delay line, a power of 2 */

typedef struct {
    float fold;     /* %, 0..100 */
    float sym;      /* %, -100..100 */
    float tone;     /* knob %; FF_TONE_MAX = open */
    float low;      /* knob %; FF_LOW_MIN = off */
    float mix;      /* %, 0..100 */
    float in;       /* dB */
    float out;      /* dB */
} fivefold_params;

/* A halfband's state: a ring of its input history, stored twice over so a
 * read of the last n samples is one contiguous run from pos. */
typedef struct {
    int n, pos;
    float ring[2 * FF_HB_MAXN];
} ff_hb;

/* A halfband's taps: the nonzero off-center taps come in equal pairs, the
 * center tap is 1/2, every other tap is zero. */
typedef struct {
    int n, half;
    float g[FF_HB_MAXN / 4 + 1];
} ff_hbk;

typedef struct { float b0, b1, b2, a1, a2, z1, z2; } ff_biquad;

typedef struct {
    ff_hb up, dn;
    ff_biquad lp[2], hp[2];   /* LOW: LR4 = two Butterworth 2nds each side */
    float x1, x2;             /* ADAA: the last two oversampled inputs */
    int s1, s2;               /* their segments of the law */
    float h1, h2;             /* the follower: the last two samples, to read a peak */
    float dry[FF_DLY], lo[FF_DLY];   /* delayed to meet the folded path */
    float dc_x, dc_y, tone_z;
} ff_chan;

typedef struct {
    fivefold_params p;
    ff_chan ch[2];
    ff_hbk hb;
    float sl[2 * FF_SEGS + 1], of[2 * FF_SEGS + 1];   /* law = sl v + of, per segment */
    double al[2 * FF_SEGS + 1], be[2 * FF_SEGS + 1], ga[2 * FF_SEGS + 1];   /* F2 = al v^3 + be v^2 + ga v */
    float gback[FF_DLY];      /* the folded path's level, delayed with the signal */
    int dpos, latency;        /* base-rate frames through the resamplers */
    float s_volts, s_sym, s_mix, s_out, s_tone, s_low, s_login;
    float env, env_rel;       /* the input's peak follower */
    float log_env_at, log_env; /* logf(env), cached: env holds still most of the time */
    int hold, hold_n;
    float bk_cur, bk_prev;    /* peaks in this 25 ms bucket and the last */
    int bk_i, bk_n;
    float drop_rel;           /* the fast fall when the input has dropped away */
    float tone_b, tone_a, low_designed;
    int fresh;
} fivefold;

void fivefold_init(fivefold *f);
void fivefold_process(fivefold *f, float *lr, int frames);

/* exposed for the tests */
double fivefold_law(double v);              /* V'out for Vin, eqs. 13-18 */
float fivefold_volts(float fold);
/* TONE and LOW: knob % <-> Hz */
float fivefold_tone_hz(float pct);
float fivefold_low_hz(float pct);
float fivefold_tone_pct(float hz);
float fivefold_low_pct(float hz);           /* FOLD % -> circuit volts */

#endif
