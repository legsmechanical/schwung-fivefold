/* fivefold.c — see fivefold.h for what this is and where the law comes from. */
#include "fivefold.h"

#include <math.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---- the circuit -------------------------------------------------------
 *
 * Esqueda et al., DAFx-17, eqs. 13-17: each folding cell k is silent inside
 * a dead zone |Vin| <= T_k (the op-amp holds its node at ground) and linear
 * outside it, V_k = a_k Vin - b_k sgn(Vin). a_k and b_k are the paper's
 * evaluated resistor ratios, verbatim. The threshold is where the cell's
 * output crosses zero, T_k = b_k / a_k: the paper prints it rounded (0.6,
 * 1.8, 2.994, 4.08, 5.46), and taken as printed the law would step where a
 * cell switches on, by up to 4.2 mV at 4.08 V. A circuit has no such step.
 *
 * Eq. 18 sums them, with the direct path:
 *   V'_out = -12.000 V1 - 27.777 V2 - 21.428 V3 + 17.647 V4 + 36.363 V5 + 5 Vin
 *
 * Ordered by threshold, so a loop stops at the first cell not reached.
 */
static const double kA[5] = { 0.8333, 0.5743, 0.3768, 0.2673, 0.2829 };   /* V1 V4 V2 V5 V3 */
static const double kB[5] = { 0.5000, 1.0338, 1.1281, 1.0907, 1.5446 };
static const double kG[5] = { -12.000, 17.647, -27.777, 36.363, -21.428 };
/* the five cells' thresholds, then the rail (FF_RAIL): past it the law is
 * held where it got to, so INPUT and SYM can push the drive anywhere and the
 * output stays bounded */
static const float kT[6] = { 0.5000f / 0.8333f, 1.0338f / 0.5743f, 1.1281f / 0.3768f,
                             1.0907f / 0.2673f, 1.5446f / 0.2829f, FF_RAIL };
#define K_DIRECT 5.0

double fivefold_law(double v) {
    const double m = fabs(v), s = v < 0.0 ? -1.0 : 1.0;
    double y = K_DIRECT * v;
    for (int k = 0; k < 5 && m > kB[k] / kA[k]; k++) y += kG[k] * (kA[k] * v - kB[k] * s);
    return y;
}

float fivefold_tone_hz(float pct) {
    return FF_TONE_HZ_LO * powf(FF_TONE_HZ_HI / FF_TONE_HZ_LO, pct * 0.01f);
}
float fivefold_low_hz(float pct) {
    return FF_LOW_HZ_LO * powf(FF_LOW_HZ_HI / FF_LOW_HZ_LO, pct * 0.01f);
}
float fivefold_tone_pct(float hz) {
    return 100.0f * logf(hz / FF_TONE_HZ_LO) / logf(FF_TONE_HZ_HI / FF_TONE_HZ_LO);
}
float fivefold_low_pct(float hz) {
    return 100.0f * logf(hz / FF_LOW_HZ_LO) / logf(FF_LOW_HZ_HI / FF_LOW_HZ_LO);
}

float fivefold_volts(float fold) {
    float p = fold / 100.0f;
    p = p < 0.0f ? 0.0f : (p > 1.0f ? 1.0f : p);
    return FF_VOLTS_MIN * powf(FF_VOLTS_MAX / FF_VOLTS_MIN, p);
}

/* ---- the law, per linear segment, and its ADAA ---------------------------
 *
 * Segment j (-5..5) is the signed count of cells switched on; on it the law
 * is sl v + of. First-order ADAA outputs the MEAN of the law over the step
 * from the last input to this one. On one segment that is just the law at
 * the step's midpoint, exactly. Across kinks it is the length-weighted mean
 * of each piece's midpoint value. No antiderivative is ever subtracted, so
 * nothing cancels however small the step: float is enough.
 */
static inline int seg_of(float v) {
    const float m = fabsf(v);
    int n = 0;
    while (n < FF_SEGS && m > kT[n]) n++;
    return v < 0.0f ? -n : n;
}

static inline float seg_edge(int j) { return j >= 0 ? kT[j] : -kT[-j - 1]; }

static inline float seg_law(const fivefold *f, int j, float v) {
    return f->sl[j + FF_SEGS] * v + f->of[j + FF_SEGS];
}

/* ADAA2: y = 2 F2[x0, x1, x2]. On one segment F2 is a cubic and that is the
 * law at the mean of the three, exactly: the common case, in float. Across a
 * kink, each first difference F2[a, b] (the mean of F1 over [a, b]) is
 * integrated piece by piece from the cubics' own divided differences, in
 * double, and only the outer difference divides. Never by subtracting F2
 * values, which cancel to nothing. */
static inline double seg_dd(const fivefold *f, int j, double u, double w) {
    const int i = j + FF_SEGS;
    return f->al[i] * (u * u + u * w + w * w) + f->be[i] * (u + w) + f->ga[i];
}

static double adaa2_d(const fivefold *f, double a, int sa, double b, int sb) {
    if (sa == sb) return seg_dd(f, sa, a, b);
    if (sa > sb) { double t = a; a = b; b = t; int ts = sa; sa = sb; sb = ts; }
    double acc = 0.0, u = a;
    for (int j = sa; j < sb; j++) {
        const double w = seg_edge(j);
        acc += (w - u) * seg_dd(f, j, u, w);
        u = w;
    }
    acc += (b - u) * seg_dd(f, sb, u, b);
    return acc / (b - a);
}

static inline float fold_adaa(const fivefold *f, ff_chan *c, float x0) {
    const int s0 = seg_of(x0), s1 = c->s1, s2 = c->s2;
    const float x1 = c->x1, x2 = c->x2;
    float y;
    if (s0 == s1 && s1 == s2) {
        y = seg_law(f, s0, (x0 + x1 + x2) * (1.0f / 3.0f));
    } else if (fabsf(x0 - x2) > 1e-5f) {
        const double d01 = adaa2_d(f, x0, s0, x1, s1), d12 = adaa2_d(f, x1, s1, x2, s2);
        y = (float)(2.0 * (d01 - d12) / ((double)x0 - (double)x2));
    } else {
        const float m = (x0 + x1 + x2) * (1.0f / 3.0f);
        y = seg_law(f, seg_of(m), m);
    }
    c->x2 = x1; c->s2 = s1;
    c->x1 = x0; c->s1 = s0;
    return y;
}

/* ---- halfband resamplers ----------------------------------------------- */

static double bessel_i0(double x) {
    double sum = 1.0, term = 1.0;
    for (int k = 1; k < 40; k++) {
        term *= (x / (2.0 * k)) * (x / (2.0 * k));
        sum += term;
        if (term < 1e-12 * sum) break;
    }
    return sum;
}

/* Kaiser-windowed halfband, unity DC gain, kept as its pairs of nonzero
 * off-center taps: tap c +/- (2j+1) is g[j], the center is 1/2. */
static void hb_design(ff_hbk *k, int n, double beta) {
    const int c = (n - 1) / 2;
    double tmp[FF_HB_MAXN], sum = 0.0;
    for (int i = 0; i < n; i++) {
        const int d = i - c;
        double s;
        if (d == 0) s = 0.5;
        else if (d % 2 == 0) s = 0.0;
        else s = sin(M_PI * d / 2.0) / (M_PI * d);
        const double r = 2.0 * i / (n - 1) - 1.0;
        tmp[i] = s * bessel_i0(beta * sqrt(1.0 - r * r)) / bessel_i0(beta);
        sum += tmp[i];
    }
    k->n = n;
    k->half = (c + 1) / 2;
    for (int j = 0; j < k->half; j++) k->g[j] = (float)(tmp[c + 2 * j + 1] / sum);
}

static inline void ring_push(ff_hb *r, float x) {
    r->pos = r->pos ? r->pos - 1 : r->n - 1;
    r->ring[r->pos] = r->ring[r->pos + r->n] = x;
}

/* 1 in, 2 out: zero-stuffing then filtering with 2h. One phase meets only
 * the center tap (a delay); the other meets the pairs. */
static inline void hb_up(ff_hb *u, const ff_hbk *k, float x, float *out2) {
    ring_push(u, x);
    const float *h = u->ring + u->pos;
    const int H = k->half;
    float e = 0.0f;
    for (int j = 0; j < H; j++) e += k->g[j] * (h[H - 1 - j] + h[H + j]);
    out2[0] = 2.0f * e;
    out2[1] = h[H - 1];
}

/* 2 in, 1 out */
static inline float hb_down(ff_hb *d, const ff_hbk *k, float a, float b) {
    ring_push(d, a);
    ring_push(d, b);
    const float *h = d->ring + d->pos;
    const int c = (k->n - 1) / 2;
    float y = 0.5f * h[c];
    for (int j = 0; j < k->half; j++) y += k->g[j] * (h[c - 2 * j - 1] + h[c + 2 * j + 1]);
    return y;
}

/* ---- small filters, at the base rate ----------------------------------- */

static void bq_set(ff_biquad *b, double fc, int highpass) {
    const double w = 2.0 * M_PI * fc / FF_SR;
    const double cw = cos(w), al = sin(w) / (2.0 * 0.70710678118654752);
    const double a0 = 1.0 + al;
    const double b0 = highpass ? (1.0 + cw) / 2.0 : (1.0 - cw) / 2.0;
    b->b0 = (float)(b0 / a0);
    b->b1 = (float)((highpass ? -(1.0 + cw) : (1.0 - cw)) / a0);
    b->b2 = b->b0;
    b->a1 = (float)(-2.0 * cw / a0);
    b->a2 = (float)((1.0 - al) / a0);
}

static inline float bq_run(ff_biquad *b, float x) {
    const float y = b->b0 * x + b->z1;
    b->z1 = b->b1 * x - b->a1 * y + b->z2;
    b->z2 = b->b2 * x - b->a2 * y;
    return y;
}

/* ---- level -------------------------------------------------------------
 *
 * The folder's loudness falls by 8 dB and more as FOLD rises (a fold spreads
 * the energy into harmonics, and the peaks come back down). For a full-swing
 * wave that loss is a function of the drive alone, and the process loop
 * looks it up at the drive the folder actually sees (FOLD x INPUT x the
 * input's envelope). fivefold_comp.h holds the gain that restores
 * it, capped so a folded sine never peaks above the input (folds are spiky,
 * and the chain is int16). Measured on THIS processing path by
 * tools/probe/comp_gen.c: regenerate it when the law, the resamplers or the
 * band limits change; test_level checks it still holds.
 */
#define LOG_VMIN     (-0.5108256f)                  /* logf(FF_VOLTS_MIN) */
#define COMP_PER_LOG ((FF_COMP_N - 1) / 2.8134107f) /* 1 / logf(FF_VOLTS_MAX / FF_VOLTS_MIN) */

#ifdef FF_COMP_GEN
#define COMP(q) 1.0f     /* measuring: no correction but the direct-path scale */
#else
#include "fivefold_comp.h"
#define COMP(q) kComp[q]
#endif

/* The table's gain at a drive, given as log(volts). The direct-path scale
 * 1 / (5 min(V, 1)) is the caller's: below 1 V the circuit is nearly linear
 * with gain 5, and that is undone so a wave too small to fold leaves at the
 * level it came in. */
static inline float level_comp(float log_volts) {
    float pos = (log_volts - LOG_VMIN) * COMP_PER_LOG;
    pos = pos < 0.0f ? 0.0f : (pos > FF_COMP_N - 1 ? (float)(FF_COMP_N - 1) : pos);
    int q = (int)pos;
    if (q > FF_COMP_N - 2) q = FF_COMP_N - 2;
    return COMP(q) + (COMP(q + 1) - COMP(q)) * (pos - q);
}

/* ---- the effect --------------------------------------------------------- */

#define SMOOTH_MS   10.0
#define ENV_HOLD_MS 50.0
#define ENV_REL_MS  80.0
#define BUCKET_MS   25.0     /* half the longest period the follower holds still on (20 Hz) */
#define DROP_MS     5.0
#define ENV_MIN     1e-6f        /* keeps the log finite on silence */
#define LOG_DB      0.11512925f    /* ln(10) / 20 */
#define LOG_NOM     1.3862944f     /* logf(1 / FF_NOMINAL) */
/* SYM's offset is its share of the drive, up to half the rail: past that the
 * offset alone would sit a quiet note on the flat beyond the rail, and it
 * would come out silent (SYM 100 at FOLD 100). */
#define SYM_CAP     (0.5f * FF_RAIL)
static inline float sym_span(float v) { return v < SYM_CAP ? v : SYM_CAP; }

#define DC_HZ       10.0

#define HB_N     47        /* 12 nonzero tap pairs */
#define HB_BETA  7.0

void fivefold_init(fivefold *f) {
    memset(f, 0, sizeof *f);
    f->p.fold = 50.0f;
    f->p.sym = 0.0f;
    f->p.tone = FF_TONE_MAX;
    f->p.low = FF_LOW_MIN;
    f->p.mix = 100.0f;
    f->p.in = 0.0f;
    f->p.out = 0.0f;

    for (int j = -FF_SEGS; j <= FF_SEGS; j++) {
        const int m = j < 0 ? -j : j;
        const double s = j < 0 ? -1.0 : 1.0;
        double sl = K_DIRECT, of = 0.0;
        if (m == FF_SEGS) { sl = 0.0; of = fivefold_law(s * FF_RAIL); }   /* the rail: flat */
        else for (int k = 0; k < m; k++) { sl += kG[k] * kA[k]; of -= kG[k] * kB[k] * s; }
        f->sl[j + FF_SEGS] = (float)sl;
        f->of[j + FF_SEGS] = (float)of;
        /* F2 on this segment, with F1 continuous through every kink:
         * F1 = sl v^2/2 + of v + k1, F2 = sl v^3/6 + of v^2/2 + k1 v + k2 */
        f->al[j + FF_SEGS] = sl / 6.0;
        f->be[j + FF_SEGS] = of / 2.0;
    }
    /* k1 per segment: 0 in the middle, then carried out through each edge so
     * F1 is continuous; F1 is even, so the negative side mirrors */
    f->ga[FF_SEGS] = 0.0;
    for (int n = 1; n <= FF_SEGS; n++) {
        const double T = kT[n - 1];
        const double sa = f->sl[FF_SEGS + n - 1], oa = f->of[FF_SEGS + n - 1];
        const double sb = f->sl[FF_SEGS + n], ob = f->of[FF_SEGS + n];
        f->ga[FF_SEGS + n] = f->ga[FF_SEGS + n - 1] + 0.5 * (sa - sb) * T * T + (oa - ob) * T;
        f->ga[FF_SEGS - n] = f->ga[FF_SEGS + n];
    }

    /* Latency in base frames. The halfband delays by its center c = (n-1)/2
     * samples each way at 2x, less one where a pair is decimated, plus one
     * for ADAA2's own delay: 2c at 2x, c frames, a whole number. */
    hb_design(&f->hb, HB_N, HB_BETA);
    f->latency = (HB_N - 1) / 2;
    for (int c = 0; c < 2; c++) {
        f->ch[c].up.n = 2 * f->hb.half;
        f->ch[c].dn.n = HB_N;
    }

    f->env_rel = (float)exp(-1.0 / (ENV_REL_MS * 1e-3 * FF_SR));
    f->env = 0.0f;
    f->hold_n = (int)(ENV_HOLD_MS * 1e-3 * FF_SR);
    f->bk_n = (int)(BUCKET_MS * 1e-3 * FF_SR);
    f->drop_rel = (float)exp(-1.0 / (DROP_MS * 1e-3 * FF_SR));
    for (int i = 0; i < FF_DLY; i++) f->gback[i] = 1.0f;
    f->fresh = 1;
}

void fivefold_process(fivefold *f, float *lr, int frames) {
    const fivefold_params *p = &f->p;
    if (frames <= 0) return;

    /* targets */
    const float t_volts = fivefold_volts(p->fold);
    const float t_sym = p->sym / 100.0f;
    const float t_mix = p->mix / 100.0f;
    const float t_out = powf(10.0f, p->out / 20.0f);
    const float t_login = p->in * LOG_DB;

    /* Controls glide per block: one-pole toward the target over the block,
     * reached by a straight ramp across it. A 10 ms glide; no per-sample
     * transcendental anywhere. */
    const float kb = f->fresh ? 1.0f : (float)(1.0 - exp(-(double)frames / (SMOOTH_MS * 1e-3 * FF_SR)));
    if (f->fresh) {
        f->s_volts = t_volts; f->s_sym = t_sym;
        f->s_mix = t_mix; f->s_out = t_out; f->s_tone = p->tone; f->s_low = p->low;
        f->s_login = t_login;
    }
    const float v0 = f->s_volts, v1 = v0 + (t_volts - v0) * kb;
    const float sy0 = f->s_sym, sy1 = sy0 + (t_sym - sy0) * kb;
    const float mx0 = f->s_mix, mx1 = mx0 + (t_mix - mx0) * kb;
    const float ou0 = f->s_out, ou1 = ou0 + (t_out - ou0) * kb;
    f->s_volts = v1; f->s_sym = sy1; f->s_mix = mx1; f->s_out = ou1;
    const float inv = 1.0f / (float)frames;
    const float dv = (v1 - v0) * inv, dsy = (sy1 * sym_span(v1) - sy0 * sym_span(v0)) * inv;
    const float dmx = (mx1 - mx0) * inv, dou = (ou1 - ou0) * inv;
    /* volts glide in log, where the level table is indexed: FOLD maps to
     * volts exponentially, so this is the same glide */
    const float lv0 = logf(v0), dlv = (logf(v1) - lv0) * inv;
    const float li0 = f->s_login, li1 = li0 + (t_login - li0) * kb;
    f->s_login = li1;
    /* INPUT's gain, in log for the drive and linear for the signal, ramped
     * per block: no transcendental per sample for a knob */
    const float dli = (li1 - li0) * inv;
    const float gi0 = expf(li0 + LOG_NOM), dgi = (expf(li1 + LOG_NOM) - gi0) * inv;
    float g_in = gi0;
    float volts = v0, sym_v = sy0 * sym_span(v0), mix = mx0, out = ou0, log_v = lv0, log_in = li0;

    f->s_tone += (p->tone - f->s_tone) * kb;
    f->s_low += (p->low - f->s_low) * kb;
    /* Smoothed as knob positions, so a sweep glides evenly in pitch too */
    const int tone_on = f->s_tone < FF_TONE_MAX - 0.01f;
    if (tone_on) {
        /* eq. 21, prewarped so a high TONE lands where it says */
        const double wcT = 2.0 * tan(M_PI * fivefold_tone_hz(f->s_tone) / FF_SR);
        f->tone_b = (float)(wcT / (2.0 + wcT));
        f->tone_a = (float)((wcT - 2.0) / (wcT + 2.0));
    }
    const int low_on = f->s_low > FF_LOW_MIN + 0.01f;
    if (low_on && fabsf(f->s_low - f->low_designed) > 1e-4f) {
        const float hz = fivefold_low_hz(f->s_low);
        for (int c = 0; c < 2; c++)
            for (int s = 0; s < 2; s++) {
                bq_set(&f->ch[c].lp[s], hz, 0);
                bq_set(&f->ch[c].hp[s], hz, 1);
            }
        f->low_designed = f->s_low;
    }
    const float dc_r = (float)(1.0 - 2.0 * M_PI * DC_HZ / FF_SR);
    const int lat = f->latency;
    const int M = FF_DLY - 1;

    for (int i = 0; i < frames; i++) {
        volts += dv; sym_v += dsy; mix += dmx; out += dou; log_v += dlv; log_in += dli; g_in += dgi;
        const int w = f->dpos, r = (f->dpos - lat) & M;
        f->dpos = (f->dpos + 1) & M;

        float hi[2], lo[2];
        for (int c = 0; c < 2; c++) {
            ff_chan *ch = &f->ch[c];
            const float x = lr[2 * i + c];
            ch->dry[w] = x;
            if (low_on) {
                /* LR4: the two sides are in phase, and sum to an all-pass */
                lo[c] = bq_run(&ch->lp[1], bq_run(&ch->lp[0], x));
                hi[c] = bq_run(&ch->hp[1], bq_run(&ch->hp[0], x));
            } else {
                lo[c] = 0.0f;
                hi[c] = x;
            }
            ch->lo[w] = lo[c];
        }

        /* The level follower: one for both sides, so the image holds. Anything it
         * does to a steady tone, the folder hears as a change of timbre, so on
         * a steady tone it must not move at all:
         *   - each peak is read through the parabola on the three samples
         *     around it: a sampled peak falls short of the true one by a share
         *     that drifts with where the samples land (0.25 % at 1 kHz, about
         *     10 times a second), which came out as sidebands at -52 dB;
         *   - a peak is taken at once and HELD for 50 ms, longer than a period
         *     down to 20 Hz, so it never sags between peaks (a sag and snap
         *     back is a sawtooth on the drive). A peak within 0.5 % of the held
         *     one renews the hold; after it, an 80 ms release.
         *   - but when every peak of the last 25-50 ms sits 6 dB or more
         *     under the envelope, the input has really dropped away (a note
         *     stopped, a fast release), and the envelope falls to it in 5 ms,
         *     hold or not. Half a period of 20 Hz always holds a peak, so a
         *     steady or slowly decaying tone never trips it. Without it the
         *     envelope sat on a stopped note's level for ~0.4 s, and the
         *     folder drove whatever was left (a synth's hiss) at the note's
         *     level: a swell of hiss 12-21 dB up after every note. */
        float e = 0.0f;
        for (int c = 0; c < 2; c++) {
            ff_chan *ch = &f->ch[c];
            const float a = ch->h2, b = ch->h1, d = hi[c];
            float pk = fabsf(d);
            if ((b - a) * (b - d) > 0.0f) {          /* b was a peak */
                const float den = a - 2.0f * b + d;
                const float vtx = fabsf(b - 0.125f * (a - d) * (a - d) / den);
                if (vtx > pk) pk = vtx;
            }
            ch->h2 = b; ch->h1 = d;
            if (pk > e) e = pk;
        }
        if (e > f->bk_cur) f->bk_cur = e;
        if (++f->bk_i >= f->bk_n) { f->bk_prev = f->bk_cur; f->bk_cur = 0.0f; f->bk_i = 0; }
        const float recent = f->bk_cur > f->bk_prev ? f->bk_cur : f->bk_prev;
        if (e > f->env) { f->env = e; f->hold = f->hold_n; }
        else if (recent < 0.5f * f->env) {
            f->env *= f->drop_rel;
            if (f->env < recent) f->env = recent;
            f->hold = 0;
        }
        else if (e > 0.995f * f->env) f->hold = f->hold_n;
        else if (f->hold > 0) f->hold--;
        else f->env *= f->env_rel;
        /* The folder swings to volts * INPUT * env / FF_NOMINAL. The level table
         * restores the loudness for THAT drive, and env puts the input's
         * own level back, so the folded path leaves at the input's level
         * whatever FOLD and INPUT do: they change the folds, not the volume.
         * Taken at FOLD's volts alone, as if every input were full scale,
         * the table gave anything too quiet to fold the whole makeup: a
         * synth's chorus hiss came out up to 20 dB louder (2026-12-16). */
        const float env = f->env > ENV_MIN ? f->env : ENV_MIN;
        if (env != f->log_env_at) { f->log_env_at = env; f->log_env = logf(env); }
        const float log_drive = log_v + log_in + LOG_NOM + f->log_env;   /* volts the folder swings to */
        const float comp = level_comp(log_drive);
        f->gback[w] = log_drive < 0.0f ? comp / (K_DIRECT * volts * g_in)   /* linear: undo 5 V/V */
                                       : comp * env / K_DIRECT;
        const float g_out = f->gback[r];

        for (int c = 0; c < 2; c++) {
            ff_chan *ch = &f->ch[c];
            const float v = hi[c] * g_in * volts + sym_v;
            float y;
            float u[2];
            hb_up(&ch->up, &f->hb, v, u);
            const float y0 = fold_adaa(f, ch, u[0]);
            const float y1 = fold_adaa(f, ch, u[1]);
            y = hb_down(&ch->dn, &f->hb, y0, y1);
            y *= g_out;
            /* DC: SYM puts some there by design */
            const float dcy = y - ch->dc_x + dc_r * ch->dc_y;
            ch->dc_x = y; ch->dc_y = dcy; y = dcy;
            if (tone_on) {
                const float ty = f->tone_b * y + ch->tone_z;
                ch->tone_z = f->tone_b * y - f->tone_a * ty;
                y = ty;
            }
            const float wet = ch->lo[r] + y;
            lr[2 * i + c] = (ch->dry[r] * (1.0f - mix) + wet * mix) * out;
        }
    }
    f->fresh = 0;
}
