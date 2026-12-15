/* fivefold.h — a wavefolder after a classic west coast timbre circuit.
 *
 * The folding law is the circuit model published in F. Esqueda, H. Pöntynen,
 * V. Välimäki and J. D. Parker, "Virtual Analog Buchla 259 Wavefolder",
 * Proc. DAFx-17, Edinburgh 2017: five op-amp folding cells in parallel beside
 * a direct path (their eqs. 13-18), then the circuit's one-pole low-pass
 * (eqs. 19-21). Nothing here is taken from anyone's code.
 *
 * What this adds to the circuit, because an effect is fed arbitrary audio and
 * not a 5 V sine:
 *   - antialiasing by second-order antiderivative antialiasing (ADAA2) on 8x
 *     oversampling. The paper's polyBLAMP needs the input to be a known
 *     sinusoid; ADAA works on any signal.
 *   - STAGES: up to three folders in series, each driven by FOLD again.
 *   - TRACK: an envelope normalizer that drives the folder as if every input
 *     were full scale, and puts the input's envelope back afterwards.
 *   - LOW: a crossover below which the signal is not folded at all.
 *   - TONE as a knob: the circuit's own 1.33 kHz is on it, off by default.
 *   - level: each stage's output is held at the input's RMS for a full-swing
 *     sine, so FOLD and STAGES change the timbre and not the loudness.
 *
 * Interleaved stereo float at 44100 Hz, in place. No host types.
 */
#ifndef FIVEFOLD_H
#define FIVEFOLD_H

#include <stdint.h>

#define FF_SR            44100.0
#ifndef FF_OS_LOG2
#define FF_OS_LOG2       3          /* oversampling = 2^this */
#endif
#define FF_OS            (1 << FF_OS_LOG2)
#define FF_SR_OS         (FF_SR * FF_OS)

#define FF_FOLD_MIN      0.0f      /* % */
#define FF_FOLD_MAX      100.0f
#define FF_SYM_MAX       100.0f    /* +/- % */
#define FF_STAGES_MAX    3
#define FF_TONE_MIN      200.0f    /* Hz */
#define FF_TONE_MAX      20000.0f  /* = off */
#define FF_TONE_259      1330.0f   /* the circuit's own: 1/(2 pi RF2 C), eq. 20 */
#define FF_LOW_MIN       20.0f     /* Hz, = off */
#define FF_LOW_MAX       1000.0f
#define FF_OUT_MIN       -24.0f    /* dB */
#define FF_OUT_MAX       12.0f

/* FOLD maps to the circuit's input amplitude in volts, exponentially:
 * 0 % = 0.6 V, the first cell's threshold (below it the circuit is a plain
 * gain of 5, so any travel there would be dead), 50 % = 2.45 V, 100 % = 10 V,
 * the top of the range the paper sweeps (its Fig. 8). */
#define FF_VOLTS_MIN     0.6
#define FF_VOLTS_MAX     10.0
#define FF_COMP_N        65         /* level table: FOLD steps (log volts) */

/* halfband FIR lengths (4k+3): 1x<->2x, 2x<->4x, 4x<->8x */
#define FF_HB_MAXN       79

typedef struct {
    float fold;     /* %, 0..100 */
    float sym;      /* %, -100..100 */
    int stages;     /* 1..3 */
    float track;    /* %, 0..100 */
    float tone;     /* Hz; FF_TONE_MAX = off */
    float low;      /* Hz; FF_LOW_MIN = off */
    float mix;      /* %, 0..100 */
    float out;      /* dB */
} fivefold_params;

/* A halfband's state: a ring of its input history, stored twice over so a
 * read of the last n samples is one contiguous run from pos. */
typedef struct {
    int n;                  /* history length */
    int pos;
    float ring[2 * FF_HB_MAXN];
} ff_hb;

/* A halfband's taps, as the filters use them: the nonzero off-center taps
 * come in equal pairs, the center tap is 1/2, every other tap is zero. */
typedef struct {
    int n, half;            /* n = 4k+3 taps; half = pairs */
    float g[FF_HB_MAXN / 4 + 1];
} ff_hbk;

typedef struct { double b0, b1, b2, a1, a2, z1, z2; } ff_biquad;

/* the law's second antiderivative on one linear segment: al x^3 + be x^2 + ga x */
typedef struct { double al, be, ga; } ff_seg;

typedef struct {
    ff_hb up[3], dn[3];
    ff_biquad lp[2], hp[2];   /* LR4 = two Butterworth 2nds each side */
    ff_biquad inter[FF_STAGES_MAX - 1];  /* band limit between stages */
    double x1[FF_STAGES_MAX], x2[FF_STAGES_MAX];  /* ADAA2: last two inputs per stage */
    int s1[FF_STAGES_MAX], s2[FF_STAGES_MAX];     /* their law segments */
    double D12[FF_STAGES_MAX];      /* F2[x1, x2] */
    double tone_z;            /* one-pole state */
    double dc_x, dc_y;        /* DC blocker */
} ff_chan;

typedef struct {
    fivefold_params p;
    ff_chan ch[2];
    /* halfband taps, shared by both channels; non-zero taps only */
    ff_hbk hb[3];
    ff_seg seg[11];           /* per law segment, -5..5 */
    /* smoothed controls (per input frame) */
    double s_volts, s_sym, s_track, s_mix, s_out, s_tone, s_low;
    double stage_w[FF_STAGES_MAX];  /* crossfade weight of each stage's output */
    double env;               /* TRACK's follower, both channels linked */
    double env_att, env_rel;
    double tone_b, tone_a;    /* current one-pole coefficients */
    double low_designed;      /* the corner the crossover was built for */
    int active;               /* stages running: up to the last one heard */
    int fresh;                /* first block: start AT the targets */
} fivefold;

void fivefold_init(fivefold *f);
void fivefold_process(fivefold *f, float *lr, int frames);

/* The circuit's static law and its antiderivative, exposed for the tests:
 * V'_out (eq. 18) in volts for an input in volts. */
double fivefold_law(double v);
double fivefold_law_integral(double v);
double fivefold_law_integral2(double v);

/* FOLD % -> circuit input amplitude in volts */
double fivefold_volts(float fold);

#endif
