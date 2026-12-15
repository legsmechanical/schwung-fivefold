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
 * Per cell, outside its dead zone, with s = sgn(v), m = |v|:
 *   law   G (a v - b s)
 *   F1    G (a m^2/2 - b m + C),            C = b T - a T^2 / 2
 *   F2    s G (a m^3/6 - b m^2/2 + C m + D), D = -a T^3/6 + b T^2/2 - C T
 * so each is 0 at the threshold and the integrals are continuous. Folded
 * into one table, ordered by threshold so a loop stops at the first cell
 * the input does not reach.
 */
typedef struct {
    double T, la, lb;            /* law: la v - lb s */
    double q2, q1, q0;           /* F1: (q2 m + q1) m + q0 */
    double c3, c2, c1, c0;       /* F2: s (((c3 m + c2) m + c1) m + c0) */
} ff_cell;

#define CELL_C(A, B, T) ((B) * (T) - 0.5 * (A) * (T) * (T))
#define CELL(A, B, G) CELL_T(A, B, (B) / (A), G)
#define CELL_T(A, B, T, G) { (T), (G) * (A), (G) * (B), \
    0.5 * (G) * (A), -(G) * (B), (G) * CELL_C(A, B, T), \
    (G) * (A) / 6.0, -0.5 * (G) * (B), (G) * CELL_C(A, B, T), \
    (G) * (-(A) * (T) * (T) * (T) / 6.0 + 0.5 * (B) * (T) * (T) - CELL_C(A, B, T) * (T)) }

static const ff_cell kCell[5] = {
    CELL(0.8333, 0.5000, -12.000),   /* V1, T 0.6000 */
    CELL(0.5743, 1.0338,  17.647),   /* V4, T 1.8001 */
    CELL(0.3768, 1.1281, -27.777),   /* V2, T 2.9939 */
    CELL(0.2673, 1.0907,  36.363),   /* V5, T 4.0804 */
    CELL(0.2829, 1.5446, -21.428),   /* V3, T 5.4599 */
};
#define K_DIRECT 5.0

double fivefold_law(double v) {
    const double m = fabs(v), s = v < 0.0 ? -1.0 : 1.0;
    double y = K_DIRECT * v;
    for (int k = 0; k < 5 && m > kCell[k].T; k++) y += kCell[k].la * v - kCell[k].lb * s;
    return y;
}

double fivefold_law_integral(double v) {
    const double m = fabs(v);
    double F = 0.5 * K_DIRECT * v * v;
    for (int k = 0; k < 5 && m > kCell[k].T; k++) F += (kCell[k].q2 * m + kCell[k].q1) * m + kCell[k].q0;
    return F;
}

double fivefold_law_integral2(double v) {
    const double m = fabs(v), s = v < 0.0 ? -1.0 : 1.0;
    double P = 0.0;
    for (int k = 0; k < 5 && m > kCell[k].T; k++)
        P += ((kCell[k].c3 * m + kCell[k].c2) * m + kCell[k].c1) * m + kCell[k].c0;
    return K_DIRECT * v * v * v / 6.0 + s * P;
}

double fivefold_volts(float fold) {
    const double p = fold / 100.0;
    return FF_VOLTS_MIN * pow(FF_VOLTS_MAX / FF_VOLTS_MIN, p < 0 ? 0 : (p > 1 ? 1 : p));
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
 * the center tap (a delay); the other meets the pairs. History: 2*half. */
static void hb_up(ff_hb *u, const ff_hbk *k, float x, float *out2) {
    ring_push(u, x);
    const float *h = u->ring + u->pos;
    const int H = k->half;
    float e = 0.0f;
    for (int j = 0; j < H; j++) e += k->g[j] * (h[H - 1 - j] + h[H + j]);
    out2[0] = 2.0f * e;
    out2[1] = h[H - 1];
}

/* 2 in, 1 out. History: n. */
static float hb_down(ff_hb *d, const ff_hbk *k, const float *in2) {
    ring_push(d, in2[0]);
    ring_push(d, in2[1]);
    const float *h = d->ring + d->pos;
    const int c = (k->n - 1) / 2;
    float y = 0.5f * h[c];
    for (int j = 0; j < k->half; j++) y += k->g[j] * (h[c - 2 * j - 1] + h[c + 2 * j + 1]);
    return y;
}

/* ---- small filters ------------------------------------------------------ */

static void bq_set(ff_biquad *b, double fc, int highpass) {
    const double w = 2.0 * M_PI * fc / FF_SR_OS;
    const double cw = cos(w), al = sin(w) / (2.0 * 0.70710678118654752);
    const double a0 = 1.0 + al;
    if (highpass) {
        b->b0 = (1.0 + cw) / 2.0 / a0; b->b1 = -(1.0 + cw) / a0; b->b2 = b->b0;
    } else {
        b->b0 = (1.0 - cw) / 2.0 / a0; b->b1 = (1.0 - cw) / a0; b->b2 = b->b0;
    }
    b->a1 = -2.0 * cw / a0;
    b->a2 = (1.0 - al) / a0;
}

static inline double bq_run(ff_biquad *b, double x) {
    const double y = b->b0 * x + b->z1;
    b->z1 = b->b1 * x - b->a1 * y + b->z2;
    b->z2 = b->b2 * x - b->a2 * y;
    return y;
}

/* ---- the effect --------------------------------------------------------- */

#define SMOOTH_MS   10.0
#define ENV_ATT_MS  1.0
#define ENV_REL_MS  80.0
#define ENV_FLOOR   1e-3     /* -60 dBFS: TRACK will not lift anything quieter */
#define DC_HZ       10.0
#define INTER_HZ    18000.0  /* between stages: the audio band and no more */     /* volts: below this step, the law at the midpoint */


static double stage_weight_target(int stages, int k) { return (stages == k + 1) ? 1.0 : 0.0; }

/* ---- ADAA2 -------------------------------------------------------------
 *
 * Second-order antiderivative antialiasing (Bilbao, Esqueda, Parker,
 * Välimäki, "Antiderivative antialiasing for memoryless nonlinearities",
 * IEEE SPL 2017): y = 2 F2[x0, x1, x2], the second divided difference of the
 * law's second antiderivative.
 *
 * Never by subtracting F2 values: at 10 V, F2 is ~800, and two nested
 * divided differences of it over a small step leave nothing but rounding (a
 * 1e-4 V wobble on a 10 V offset came out 100 V wrong). Instead the law is
 * taken as what it is, linear between kinks, so F2 is a cubic per segment:
 *   - three inputs in one segment: F2[x0,x1,x2] of a cubic is exact and cheap,
 *     alpha (x0 + x1 + x2) + beta, i.e. the law at their mean
 *   - otherwise each first difference D = F2[a, b], the mean of F1 over
 *     [a, b], is integrated segment by segment from the cubics' own divided
 *     differences, which carry no cancellation at any step size; only the
 *     outer difference divides, and a span too small to divide by is a span
 *     too small to alias, so it takes the law at the mean.
 *
 * Segments are numbered by signed cell count: -5..5, 0 the dead zone of
 * every cell around 0. Per segment, F2(x) = alpha x^3 + beta x^2 + gamma x + c.
 */
#define SEGS 5
#define ADAA2_SPAN 1e-6      /* volts: below this, x0 - x2 is not divided by */

/* per instance (filled by init): no process-global state to race over */
static void seg_table(ff_seg *kSeg) {
    for (int n = -SEGS; n <= SEGS; n++) {
        const int m = n < 0 ? -n : n;
        const double s = n < 0 ? -1.0 : 1.0;
        double c3 = 0, c2 = 0, c1 = 0;
        for (int k = 0; k < m; k++) { c3 += kCell[k].c3; c2 += kCell[k].c2; c1 += kCell[k].c1; }
        /* s (c3 m^3 + c2 m^2 + c1 m) with m = s x */
        kSeg[n + SEGS].al = K_DIRECT / 6.0 + c3;
        kSeg[n + SEGS].be = s * c2;
        kSeg[n + SEGS].ga = c1;
    }
}

static inline int seg_of(double x) {
    const double m = fabs(x);
    int n = 0;
    while (n < SEGS && m > kCell[n].T) n++;
    return x < 0.0 ? -n : n;
}

/* the edge between segment j and j + 1 */
static inline double seg_edge(int j) { return j >= 0 ? kCell[j].T : -kCell[-j - 1].T; }

/* F2[u, w] on one segment: the cubic's divided difference, = F1 when u == w */
static inline double seg_dd(const ff_seg *kSeg, int j, double u, double w) {
    const ff_seg *g = &kSeg[j + SEGS];
    return g->al * (u * u + u * w + w * w) + g->be * (u + w) + g->ga;
}

/* F2[a, b], the mean of F1 over [a, b] */
static double adaa2_d(const ff_seg *kSeg, double a, int sa, double b, int sb) {
    if (sa == sb) return seg_dd(kSeg, sa, a, b);
    if (sa > sb) { double t = a; a = b; b = t; int ts = sa; sa = sb; sb = ts; }
    double acc = 0.0, u = a;
    for (int j = sa; j < sb; j++) {
        const double w = seg_edge(j);
        acc += (w - u) * seg_dd(kSeg, j, u, w);
        u = w;
    }
    acc += (b - u) * seg_dd(kSeg, sb, u, b);
    return acc / (b - a);
}

static inline double fold_adaa(const ff_seg *kSeg, ff_chan *c, int k, double x0) {
    const double x1 = c->x1[k], x2 = c->x2[k];
    const int s0 = seg_of(x0), s1 = c->s1[k], s2 = c->s2[k];
    const double D01 = adaa2_d(kSeg, x0, s0, x1, s1);
    double y;
    if (s0 == s1 && s1 == s2) {
        const ff_seg *g = &kSeg[s0 + SEGS];
        y = 2.0 * (g->al * (x0 + x1 + x2) + g->be);
    } else if (fabs(x0 - x2) > ADAA2_SPAN) {
        y = 2.0 * (D01 - c->D12[k]) / (x0 - x2);
    } else {
        y = fivefold_law((x0 + x1 + x2) * (1.0 / 3.0));
    }
    c->x2[k] = x1; c->s2[k] = s1;
    c->x1[k] = x0; c->s1[k] = s0;
    c->D12[k] = D01;
    return y;
}

/* A stage switched on starts as if its input had been sitting at x: its
 * first output is the law at x, with nothing to ring. */
static void fold_prime(ff_chan *c, int k, double x) {
    c->x1[k] = c->x2[k] = x;
    c->s1[k] = c->s2[k] = seg_of(x);
    c->D12[k] = fivefold_law_integral(x);   /* F2[x, x] = F1(x) */
}

/* The folder's loudness swings by 10 dB and more as FOLD and STAGES move
 * (a fold spreads the energy into harmonics, much of it, at three stages,
 * above the audio band). With TRACK the folder always sees a full-swing wave
 * at the FOLD voltage, so that loudness is a function of FOLD and the stage.
 * fivefold_comp.h holds the gain that restores it, capped so a folded sine
 * never peaks above the input (folds are spiky: matching loudness alone put
 * peaks up to 7 dB over, and the chain is int16). Measured on THIS processing
 * path (a full-swing 220 Hz sine, TRACK 0, TONE and LOW off, so the band
 * limits count) by
 * tools/probe/comp_gen.c. Regenerate it when the law, the band limits or the
 * resamplers change; test_level checks it still holds. */
#ifdef FF_COMP_GEN
static const float kComp[FF_STAGES_MAX][FF_COMP_N] = { { 0 } };
#define COMP(s, q) 1.0
#else
#include "fivefold_comp.h"
#define COMP(s, q) kComp[s][q]
#endif

/* 1x<->2x carries the audio band's edge and needs the taps; each later
 * stage has a wider transition and needs fewer. */
static const int kHbN[3] = { 79, 23, 11 };
static const double kHbBeta[3] = { 8.0, 7.0, 7.0 };

void fivefold_init(fivefold *f) {
    memset(f, 0, sizeof *f);
    f->p.fold = 50.0f;
    f->p.sym = 0.0f;
    f->p.stages = 1;
    f->p.track = 100.0f;
    f->p.tone = FF_TONE_MAX;
    f->p.low = FF_LOW_MIN;
    f->p.mix = 100.0f;
    f->p.out = 0.0f;
    for (int l = 0; l < FF_OS_LOG2; l++) hb_design(&f->hb[l], kHbN[l], kHbBeta[l]);
    for (int c = 0; c < 2; c++) {
        for (int l = 0; l < FF_OS_LOG2; l++) {
            f->ch[c].up[l].n = 2 * f->hb[l].half;
            f->ch[c].dn[l].n = kHbN[l];
        }
        for (int s = 0; s < FF_STAGES_MAX - 1; s++) bq_set(&f->ch[c].inter[s], INTER_HZ, 0);
    }
    f->env_att = exp(-1.0 / (ENV_ATT_MS * 1e-3 * FF_SR_OS));
    f->env_rel = exp(-1.0 / (ENV_REL_MS * 1e-3 * FF_SR_OS));
    f->env = ENV_FLOOR;
    f->stage_w[0] = 1.0;
    f->active = 1;
    f->fresh = 1;
    seg_table(f->seg);
    for (int c = 0; c < 2; c++)
        for (int s = 0; s < FF_STAGES_MAX; s++) fold_prime(&f->ch[c], s, 0.0);
}

void fivefold_process(fivefold *f, float *lr, int frames) {
    const fivefold_params *p = &f->p;
    const int stages = p->stages < 1 ? 1 : (p->stages > FF_STAGES_MAX ? FF_STAGES_MAX : p->stages);

    /* targets */
    const double t_volts = fivefold_volts(p->fold);
    const double t_sym = p->sym / 100.0;
    const double t_track = p->track / 100.0;
    const double t_mix = p->mix / 100.0;
    const double t_out = pow(10.0, p->out / 20.0);
    const double t_tone = p->tone;
    const double t_low = p->low;

    /* the controls step once per input frame: a 10 ms glide in 23 us steps */
    const double k = 1.0 - exp(-1.0 / (SMOOTH_MS * 1e-3 * FF_SR));
    if (f->fresh) {
        f->s_volts = t_volts; f->s_sym = t_sym; f->s_track = t_track;
        f->s_mix = t_mix; f->s_out = t_out; f->s_tone = t_tone; f->s_low = t_low;
        for (int s = 0; s < FF_STAGES_MAX; s++) f->stage_w[s] = stage_weight_target(stages, s);
    }

    /* The two corner frequencies move per block, smoothed per block: a
     * coefficient set per sample would cost a cos/sin each. */
    const double kb = 1.0 - exp(-(double)frames / (SMOOTH_MS * 1e-3 * FF_SR));
    if (!f->fresh) {
        f->s_tone += (t_tone - f->s_tone) * kb;
        f->s_low += (t_low - f->s_low) * kb;
    }
    const int tone_on = f->s_tone < FF_TONE_MAX - 1.0;
    if (tone_on) {
        /* eq. 21, prewarped so a high TONE lands where it says */
        const double wcT = 2.0 * tan(M_PI * f->s_tone / FF_SR_OS);
        f->tone_b = wcT / (2.0 + wcT);
        f->tone_a = (wcT - 2.0) / (wcT + 2.0);
    }
    const int low_on = f->s_low > FF_LOW_MIN + 0.5;
    if (low_on && fabs(f->s_low - f->low_designed) > 1e-3) {
        for (int c = 0; c < 2; c++)
            for (int s = 0; s < 2; s++) {
                bq_set(&f->ch[c].lp[s], f->s_low, 0);
                bq_set(&f->ch[c].hp[s], f->s_low, 1);
            }
        f->low_designed = f->s_low;
    }
    const double dc_r = 1.0 - 2.0 * M_PI * DC_HZ / FF_SR_OS;

    for (int i = 0; i < frames; i++) {
        float u[2][FF_OS];
        for (int c = 0; c < 2; c++) {
            float a[FF_OS], b[FF_OS];
            float *cur = a, *nxt = b;
            int n = 1;
            cur[0] = lr[2 * i + c];
            for (int l = 0; l < FF_OS_LOG2; l++, n *= 2) {
                for (int q = 0; q < n; q++) hb_up(&f->ch[c].up[l], &f->hb[l], cur[q], &nxt[2 * q]);
                float *t = cur; cur = nxt; nxt = t;
            }
            memcpy(u[c], cur, sizeof u[c]);
        }

        if (f->fresh) f->fresh = 0;
        else {
            f->s_volts += (t_volts - f->s_volts) * k;
            f->s_sym += (t_sym - f->s_sym) * k;
            f->s_track += (t_track - f->s_track) * k;
            f->s_mix += (t_mix - f->s_mix) * k;
            f->s_out += (t_out - f->s_out) * k;
        }
        /* Only the stages up to the last one still heard run. A change of
         * STAGES crossfades between live outputs; a stage switched on is
         * primed first, and its weight rises from 0 anyway. */
        int need = 1;
        for (int s = 0; s < FF_STAGES_MAX; s++) {
            f->stage_w[s] += (stage_weight_target(stages, s) - f->stage_w[s]) * k;
            if (s + 1 == stages || f->stage_w[s] > 1e-6) need = s + 1 > need ? s + 1 : need;
            else f->stage_w[s] = 0.0;
        }
        int was = f->active;
        f->active = need;

        const double volts = f->s_volts;
        /* below 1 V the circuit is nearly linear with gain 5: scale so FOLD
         * at its bottom is unity gain, and from 1 V up the folded swing (a
         * few volts) lands near full scale */
        const double oscale = 1.0 / (K_DIRECT * (volts < 1.0 ? volts : 1.0));
        const double sym_v = f->s_sym * volts;
        double comp[FF_STAGES_MAX];
        {
            double pos = log(volts / FF_VOLTS_MIN) / log(FF_VOLTS_MAX / FF_VOLTS_MIN) * (FF_COMP_N - 1);
            pos = pos < 0.0 ? 0.0 : (pos > FF_COMP_N - 1 ? FF_COMP_N - 1 : pos);
            int q = (int)pos;
            if (q > FF_COMP_N - 2) q = FF_COMP_N - 2;
            const double fr = pos - q;
            for (int s = 0; s < FF_STAGES_MAX; s++)
                comp[s] = COMP(s, q) + (COMP(s, q + 1) - COMP(s, q)) * fr;
        }

        float o[2][FF_OS];
        for (int j = 0; j < FF_OS; j++) {
            double hi[2], lo[2];
            for (int c = 0; c < 2; c++) {
                const double x = u[c][j];
                if (low_on) {
                    ff_chan *ch = &f->ch[c];
                    lo[c] = bq_run(&ch->lp[1], bq_run(&ch->lp[0], x));
                    /* LR4: the two sides are in phase, and sum to an all-pass */
                    hi[c] = bq_run(&ch->hp[1], bq_run(&ch->hp[0], x));
                } else {
                    lo[c] = 0.0;
                    hi[c] = x;
                }
            }

            /* TRACK: one follower for both sides, so the image holds */
            const double e = fmax(fabs(hi[0]), fabs(hi[1]));
            f->env = e > f->env ? e + (f->env - e) * f->env_att : e + (f->env - e) * f->env_rel;
            const double env = f->env > ENV_FLOOR ? f->env : ENV_FLOOR;
            const double g_in = 1.0 + f->s_track * (1.0 / env - 1.0);
            const double g_back = 1.0 + f->s_track * (env - 1.0);

            for (int c = 0; c < 2; c++) {
                ff_chan *ch = &f->ch[c];
                double v = hi[c] * g_in * volts + sym_v;
                double y = 0.0;
                for (int s = 0; s < need; s++) {
                    if (s >= was) fold_prime(ch, s, v);
                    const double ys = fold_adaa(f->seg, ch, s, v);
                    y += f->stage_w[s] * comp[s] * ys;
                    /* The next folder sees the folded wave at +/- volts again,
                     * band-limited first: a folder multiplies bandwidth, and
                     * a second one fed the first's full spectrum would fold
                     * content far past what 8x oversampling can hold. */
                    if (s + 1 < need) {
                        const double nx = ys * oscale * volts;
                        if (s + 1 >= was) {   /* the filter into a new stage: settled at nx */
                            ff_biquad *b = &ch->inter[s];
                            b->z1 = nx * (1.0 - b->b0);
                            b->z2 = nx * (b->b2 - b->a2);
                        }
                        v = bq_run(&ch->inter[s], nx);
                    }
                }
                y *= oscale * g_back;
                /* DC: SYM puts some there by design */
                const double dcy = y - ch->dc_x + dc_r * ch->dc_y;
                ch->dc_x = y; ch->dc_y = dcy; y = dcy;
                if (tone_on) {
                    const double ty = f->tone_b * y + ch->tone_z;
                    ch->tone_z = f->tone_b * y - f->tone_a * ty;
                    y = ty;
                }
                const double wet = lo[c] + y;
                o[c][j] = (float)((u[c][j] * (1.0 - f->s_mix) + wet * f->s_mix) * f->s_out);
            }
            was = need;   /* primed, both channels: once */
        }

        for (int c = 0; c < 2; c++) {
            float *cur = o[c];
            for (int l = FF_OS_LOG2 - 1, n = FF_OS / 2; l >= 0; l--, n /= 2)
                for (int q = 0; q < n; q++) cur[q] = hb_down(&f->ch[c].dn[l], &f->hb[l], &cur[2 * q]);
            lr[2 * i + c] = cur[0];
        }
    }
}

#ifdef FF_PROBE
double fivefold_adaa_probe(const fivefold *f, ff_chan *c, int k, double x) { return fold_adaa(f->seg, c, k, x); }
#endif
