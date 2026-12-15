/* _GNU_SOURCE is the one feature macro that is additive on both glibc and
 * Darwin under -std=c11 (M_PI and friends). */
#define _GNU_SOURCE

/*
 * Fivefold's laws, measured on its output.
 *   - the static law IS the paper's eqs. 13-18 (spot values, odd symmetry,
 *     continuity at every threshold), and its two antiderivatives are
 *     antiderivatives
 *   - FOLD 0 is unity gain and clean: below the first threshold the circuit
 *     is a plain gain of 5, and the output scale takes that back out
 *   - folding brightens: the spectral centroid climbs with FOLD
 *   - the level holds: peaks at the input's, loudness within a few dB
 *   - SYM 0 makes odd harmonics only (the law is odd); SYM off 0 adds evens
 *   - aliasing below 16 kHz, for 1, 2 and 3 stages at full FOLD
 *   - TRACK 100 folds a quiet note exactly as it folds a loud one, at the
 *     quiet note's level; TRACK 0 does not
 *   - DRY LOW passes the band below it untouched and unfolded
 *   - MIX 0 is the input (through the resampler), OUT is a gain
 *   - a quiet note on SYM's offset stays clean (ADAA2's conditioning)
 *   - SYM's DC never reaches the output, and silence stays silence
 *   - changing STAGES or FOLD mid-note does not click
 *   - nothing goes non-finite at the corners of the knob space
 *   - the module: knobs clamp, read back, survive a state round trip
 */
#include "../dsp/fivefold.h"
#include "../shared/audio_fx_api_v2.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>

audio_fx_api_v2_t *move_audio_fx_init_v2(const host_api_v1_t *host);

static int failures = 0, checks = 0;
#define CHECK(cond, ...) do { \
    checks++; \
    if (!(cond)) { failures++; printf("  FAIL %s:%d: ", __FILE__, __LINE__); printf(__VA_ARGS__); printf("\n"); } \
} while (0)

#define SR   44100
#define LEN  SR                 /* 1 s */
#define AN   (SR / 2)           /* analysis window: the last 0.5 s, 2 Hz bins */
#define PI   3.14159265358979

static float buf[2 * LEN];
static double hann[AN];

/* ---- signals and analysis ---------------------------------------------- */

static void sine(float *x, int n, double hz, double amp) {
    for (int i = 0; i < n; i++) x[2 * i] = x[2 * i + 1] = (float)(amp * sin(2 * PI * hz * i / SR));
}

static void run(fivefold *f, float *x, int n) {
    for (int o = 0; o < n; o += 128) fivefold_process(f, x + 2 * o, n - o < 128 ? n - o : 128);
}

/* the analysis window: the last AN frames of buf, left channel */
static const float *tail(void) { return buf + 2 * (LEN - AN); }

/* Hann-windowed DFT power at bin b (2 Hz per bin), left channel */
static double bin_power(const float *t, int b) {
    double re = 0, im = 0, c = 1, s = 0;
    const double cd = cos(2 * PI * b / AN), sd = sin(2 * PI * b / AN);
    for (int i = 0; i < AN; i++) {
        const double x = hann[i] * t[2 * i];
        re += x * c; im -= x * s;
        const double c2 = c * cd - s * sd; s = s * cd + c * sd; c = c2;
    }
    return re * re + im * im;
}

/* amplitude of a bin-centerd tone (Hann: coherent gain 1/2) */
static double tone_amp(const float *t, double hz) {
    return 2.0 * sqrt(bin_power(t, (int)lrint(hz / 2.0))) / (0.5 * AN);
}

static double db(double x) { return 20.0 * log10(x > 1e-30 ? x : 1e-30); }

/* non-harmonic power below lim Hz against all power below it, in dB */
static double alias_db(const float *t, double hz, double lim) {
    const int H = (int)lrint(hz / 2.0);
    double tot = 0, bad = 0;
    for (int b = 1; b < lim / 2; b++) {
        const double p = bin_power(t, b);
        tot += p;
        const int d = b % H;
        if (d > 2 && d < H - 2) bad += p;
    }
    return 10.0 * log10((bad > 1e-300 ? bad : 1e-300) / tot);
}

static double centroid(const float *t, double hz) {
    double num = 0, den = 0;
    for (int m = 1; m * hz < 20000; m++) {
        const double a = tone_amp(t, m * hz);
        num += m * hz * a * a; den += a * a;
    }
    return num / den;
}

static void fresh(fivefold *f) {
    fivefold_init(f);
    f->p.tone = FF_TONE_MAX;   /* the default; the tests look at the folder */
}

/* ---- the law ------------------------------------------------------------ */

static void test_law(void) {
    printf("the law (eqs. 13-18)\n");
    /* inside the first dead zone: only the direct path, 5 Vin */
    CHECK(fabs(fivefold_law(0.3) - 1.5) < 1e-12, "law(0.3) = %g, want 1.5", fivefold_law(0.3));
    /* 1 V: cell 1 only. 5 - 12 (0.8333 - 0.5) */
    CHECK(fabs(fivefold_law(1.0) - (5.0 - 12.0 * (0.8333 - 0.5))) < 1e-12, "law(1) = %g", fivefold_law(1.0));
    /* 10 V: every cell, from eqs. 13-17 written out */
    const double v = 10.0;
    const double want = -12.000 * (0.8333 * v - 0.5000) - 27.777 * (0.3768 * v - 1.1281)
                      - 21.428 * (0.2829 * v - 1.5446) + 17.647 * (0.5743 * v - 1.0338)
                      + 36.363 * (0.2673 * v - 1.0907) + 5.0 * v;
    CHECK(fabs(fivefold_law(v) - want) < 1e-9, "law(10) = %.6f, want %.6f", fivefold_law(v), want);
    static const double T[5] = { 0.5 / 0.8333, 1.0338 / 0.5743, 1.1281 / 0.3768, 1.0907 / 0.2673, 1.5446 / 0.2829 };
    double odd = 0, jump = 0, d1 = 0, d2 = 0;
    for (int k = 0; k < 5; k++)   /* exactly at each threshold, both sides */
        jump = fmax(jump, fabs(fivefold_law(T[k] * (1 + 1e-12)) - fivefold_law(T[k] * (1 - 1e-12))));
    for (double x = 0.0005; x < 11; x += 0.0011) {
        int near = 0;
        for (int k = 0; k < 5; k++) near |= fabs(x - T[k]) < 1e-5;
        odd = fmax(odd, fabs(fivefold_law(x) + fivefold_law(-x)));
        jump = fmax(jump, fabs(fivefold_law(x + 1e-9) - fivefold_law(x - 1e-9)));
        const double n1 = (fivefold_law_integral(x + 1e-6) - fivefold_law_integral(x - 1e-6)) / 2e-6;
        const double n2 = (fivefold_law_integral2(x + 1e-5) - fivefold_law_integral2(x - 1e-5)) / 2e-5;
        if (!near) d1 = fmax(d1, fabs(n1 - fivefold_law(x)));
        d2 = fmax(d2, fabs(n2 - fivefold_law_integral(x)));
    }
    CHECK(odd < 1e-12, "the law is not odd: %g", odd);
    /* continuous: each cell switches on where its output crosses 0. The
     * bound is the steepest segment's slope (~5.3) across the 2e-9 probe
     * gap, with room; the old printed thresholds stepped by up to 4.2e-3. */
    CHECK(jump < 2e-8, "the law jumps by %g somewhere", jump);
    CHECK(d1 < 1e-5, "F1' != f by %g", d1);
    CHECK(d2 < 1e-5, "F2' != F1 by %g", d2);
}

/* ---- the effect --------------------------------------------------------- */

static void test_unity(void) {
    printf("FOLD 0 is unity and clean\n");
    fivefold f; fresh(&f);
    f.p.fold = 0; f.p.track = 0;
    sine(buf, LEN, 1000, 0.1);   /* 0.06 V into the circuit: under every threshold */
    run(&f, buf, LEN);
    const double a = tone_amp(tail(), 1000);
    CHECK(fabs(db(a / 0.1)) < 0.05, "gain at 1 kHz %.3f dB", db(a / 0.1));
    CHECK(db(tone_amp(tail(), 3000) / a) < -90, "3rd harmonic %.1f dB", db(tone_amp(tail(), 3000) / a));
}

static void test_brightens(void) {
    printf("folding brightens with FOLD\n");
    double c[3];
    const float folds[3] = { 0, 50, 100 };
    for (int k = 0; k < 3; k++) {
        fivefold f; fresh(&f); f.p.fold = folds[k];
        sine(buf, LEN, 220, 0.5);
        run(&f, buf, LEN);
        c[k] = centroid(tail(), 220);
    }
    printf("    centroid: FOLD 0 %.0f Hz, 50 %.0f Hz, 100 %.0f Hz\n", c[0], c[1], c[2]);
    CHECK(c[1] > 3.0 * c[0] && c[2] > c[1], "centroid does not climb: %.0f %.0f %.0f", c[0], c[1], c[2]);
}

static void test_symmetry(void) {
    printf("SYM 0 is odd harmonics only; SYM adds evens\n");
    fivefold f; fresh(&f); f.p.fold = 80;
    sine(buf, LEN, 220, 0.5);
    run(&f, buf, LEN);
    double odd = 0, even = 0;
    for (int m = 1; m < 40; m++) {
        const double a = tone_amp(tail(), 220.0 * m);
        if (m & 1) odd = fmax(odd, a); else even = fmax(even, a);
    }
    CHECK(db(even / odd) < -100, "SYM 0: strongest even harmonic %.1f dB", db(even / odd));
    fresh(&f); f.p.fold = 80; f.p.sym = 40;
    sine(buf, LEN, 220, 0.5);
    run(&f, buf, LEN);
    odd = even = 0;
    for (int m = 1; m < 40; m++) {
        const double a = tone_amp(tail(), 220.0 * m);
        if (m & 1) odd = fmax(odd, a); else even = fmax(even, a);
    }
    CHECK(db(even / odd) > -20, "SYM 40: strongest even harmonic only %.1f dB", db(even / odd));
}

static void test_aliasing(void) {
    printf("aliasing below 16 kHz, full FOLD\n");
    /* measured (8x, ADAA2): 1 stage -88..-103 dB, 2 stages -64..-84, 3 stages
     * -44..-64. The limits leave a few dB. */
    const double limit[4] = { 0, -80, -58, -40 };
    const double hz[3] = { 110, 1002, 2490 };
    for (int st = 1; st <= 3; st++)
        for (int q = 0; q < 3; q++) {
            fivefold f; fresh(&f); f.p.fold = 100; f.p.stages = st;
            sine(buf, LEN, hz[q], 0.5);
            run(&f, buf, LEN);
            const double a = alias_db(tail(), hz[q], 16000);
            printf("    %d stage(s) %5.0f Hz: %6.1f dB\n", st, hz[q], a);
            CHECK(a < limit[st], "%d stage(s) at %.0f Hz: %.1f dB, limit %.0f", st, hz[q], a, limit[st]);
        }
}

static double h3_over_h1(float level, float track, double *h1) {
    fivefold f; fresh(&f); f.p.fold = 60; f.p.track = track;
    sine(buf, LEN, 220, level);
    run(&f, buf, LEN);
    *h1 = tone_amp(tail(), 220);
    return db(tone_amp(tail(), 660) / *h1);
}

static void test_level(void) {
    printf("level holds as FOLD and STAGES move (TRACK 100)\n");
    /* peaks at the input's (the table caps them there for its 220 Hz sine),
     * loudness within a few dB of it; measured at other pitches too */
    const double hz[3] = { 110, 440, 880 };
    double pk_hi = -99, pk_lo = 99, rms_lo = 99, raw_lo = 99;
    for (int st = 1; st <= 3; st++)
        for (int q = 0; q <= 4; q++)
            for (int h = 0; h < 3; h++) {
                fivefold f; fresh(&f); f.p.stages = st; f.p.fold = 25.0f * q;
                sine(buf, LEN, hz[h], 0.5);
                run(&f, buf, LEN);
                double pk = 0, ss = 0;
                for (int i = 0; i < AN; i++) { pk = fmax(pk, fabs(tail()[2 * i])); ss += tail()[2 * i] * tail()[2 * i]; }
                const double pdb = db(pk / 0.5), rdb = 10 * log10(ss / AN / 0.125);
                pk_hi = fmax(pk_hi, pdb); pk_lo = fmin(pk_lo, pdb); rms_lo = fmin(rms_lo, rdb);
                if (h == 0 && st < 3) raw_lo = fmin(raw_lo, rdb);
            }
    printf("    peak %+.1f..%+.1f dB, loudness down to %+.1f dB (1-2 stages at 110 Hz: %+.1f)\n",
           pk_lo, pk_hi, rms_lo, raw_lo);
    /* Without the table: down to -23 dB. Three stages at 880 Hz lose more to
     * the band limit, as a fold that fine has most of its energy above it. */
    CHECK(pk_hi < 2.0, "peaks rise %+.1f dB over the input", pk_hi);
    CHECK(pk_lo > -6.0, "peaks fall to %+.1f dB", pk_lo);
    CHECK(raw_lo > -4.0, "1-2 stages at 110 Hz: loudness falls to %+.1f dB", raw_lo);
    CHECK(rms_lo > -12.0, "loudness falls to %+.1f dB", rms_lo);
}

static void test_track(void) {
    printf("TRACK folds by shape, not level\n");
    double loud1, quiet1;
    const double loud = h3_over_h1(1.0f, 100, &loud1);
    const double quiet = h3_over_h1(1.0f / 16, 100, &quiet1);   /* -24 dB */
    CHECK(fabs(loud - quiet) < 0.5, "TRACK 100: h3/h1 %.2f dB loud, %.2f dB quiet", loud, quiet);
    CHECK(fabs(db(loud1 / quiet1) - 24.08) < 0.5, "TRACK 100: level gap %.2f dB, want 24", db(loud1 / quiet1));
    const double loud0 = h3_over_h1(1.0f, 0, &loud1);
    const double quiet0 = h3_over_h1(1.0f / 16, 0, &quiet1);
    CHECK(fabs(loud0 - quiet0) > 10, "TRACK 0: h3/h1 %.2f vs %.2f dB, should differ", loud0, quiet0);
}

static void test_low(void) {
    printf("DRY LOW passes the low band clean\n");
    fivefold f; fresh(&f); f.p.fold = 100; f.p.low = 300;
    for (int i = 0; i < LEN; i++)
        buf[2 * i] = buf[2 * i + 1] = (float)(0.3 * sin(2 * PI * 60 * i / SR) + 0.3 * sin(2 * PI * 3000 * i / SR));
    run(&f, buf, LEN);
    const double a60 = tone_amp(tail(), 60);
    CHECK(fabs(db(a60 / 0.3)) < 0.3, "60 Hz moved %.2f dB", db(a60 / 0.3));
    /* 60 Hz harmonics: what folding the low band would make */
    const double h = fmax(tone_amp(tail(), 180), tone_amp(tail(), 300));
    CHECK(db(h / a60) < -50, "60 Hz grew harmonics: %.1f dB", db(h / a60));
    /* and the top WAS folded */
    CHECK(db(tone_amp(tail(), 9000) / 0.3) > -40, "3 kHz did not fold: 3rd at %.1f dB",
          db(tone_amp(tail(), 9000) / 0.3));
}

static void test_mix_out(void) {
    printf("MIX 0 is the input; OUT is a gain\n");
    fivefold f; fresh(&f); f.p.fold = 100; f.p.mix = 0;
    sine(buf, LEN, 1000, 0.5);
    run(&f, buf, LEN);
    const double a = tone_amp(tail(), 1000);
    CHECK(fabs(db(a / 0.5)) < 0.02, "MIX 0: 1 kHz at %.3f dB", db(a / 0.5));
    CHECK(alias_db(tail(), 1000, 20000) < -90, "MIX 0 is not clean");
    fresh(&f); f.p.fold = 0; f.p.track = 0; f.p.out = 6;
    sine(buf, LEN, 1000, 0.1);
    run(&f, buf, LEN);
    CHECK(fabs(db(tone_amp(tail(), 1000) / 0.1) - 6) < 0.05, "OUT +6: %.3f dB", db(tone_amp(tail(), 1000) / 0.1));
}

/* ADAA2 by subtracting antiderivatives fell apart here: a quiet note rides a
 * 10 V offset in steps of ~1e-5 V, and two nested differences of an F2 near
 * 800 left only rounding (100 V of it). */
static void test_quiet_on_offset(void) {
    printf("a quiet note on SYM's offset stays clean\n");
    const float syms[3] = { 30, 100, -100 };
    for (int q = 0; q < 3; q++) {
        fivefold f; fresh(&f); f.p.fold = 100; f.p.sym = syms[q]; f.p.track = 0;
        sine(buf, LEN, 110, 0.001);   /* -60 dBFS */
        run(&f, buf, LEN);
        double peak = 0;
        for (int i = 0; i < AN; i++) peak = fmax(peak, fabs(tail()[2 * i]));
        const double a = alias_db(tail(), 110, 16000);
        printf("    SYM %4.0f: peak %.2e, non-harmonic %.1f dB\n", syms[q], peak, a);
        CHECK(peak < 0.05, "SYM %.0f: a -60 dBFS note peaks at %g", syms[q], peak);
        CHECK(a < -80, "SYM %.0f: non-harmonic %.1f dB", syms[q], a);
    }
}

static void test_dc_and_silence(void) {
    printf("SYM's DC is blocked; silence stays silence\n");
    fivefold f; fresh(&f); f.p.fold = 100; f.p.sym = 100;
    sine(buf, LEN, 220, 0.5);
    run(&f, buf, LEN);
    double mean = 0;
    for (int i = 0; i < AN; i++) mean += tail()[2 * i];
    mean /= AN;
    CHECK(fabs(mean) < 1e-3, "DC under SYM 100: %g", mean);
    /* SYM's offset leaves through TRACK's gain, which falls with the 80 ms
     * release, and a DC blocker passes some of a moving DC: it is gone once
     * the follower reaches its floor, ~0.5 s */
    memset(buf, 0, sizeof buf);
    run(&f, buf, LEN);
    double peak = 0;
    for (int i = LEN - SR / 4; i < LEN; i++) peak = fmax(peak, fabs(buf[2 * i]));
    CHECK(peak < 1e-6, "0.75 s after the note stops: %g", peak);
    fresh(&f);
    memset(buf, 0, sizeof buf);
    run(&f, buf, LEN);
    peak = 0;
    for (int i = 0; i < LEN * 2; i++) peak = fmax(peak, fabs(buf[i]));
    CHECK(peak == 0.0, "silence in, %g out", peak);
}

/* largest sample-to-sample step in [a, b) frames, left channel */
static double max_step(int a, int b) {
    double m = 0;
    for (int i = a + 1; i < b; i++) m = fmax(m, fabs(buf[2 * i] - buf[2 * (i - 1)]));
    return m;
}

static void test_no_clicks(void) {
    printf("changing STAGES or FOLD mid-note does not click\n");
    const int half = LEN / 2;
    for (int dir = 0; dir < 2; dir++) {
        fivefold f; fresh(&f); f.p.fold = 70; f.p.stages = dir ? 3 : 1;
        sine(buf, LEN, 110, 0.5);
        run(&f, buf, half);
        f.p.stages = dir ? 1 : 3;
        run(&f, buf + 2 * half, LEN - half);
        const double before = max_step(half - SR / 10, half);
        const double after = max_step(half + SR / 10, LEN);
        const double across = max_step(half, half + SR / 10);
        CHECK(across < 1.2 * fmax(before, after), "STAGES %d->%d: step %.4f across, %.4f/%.4f either side",
              dir ? 3 : 1, dir ? 1 : 3, across, before, after);
    }
    /* A FOLD sweep passes through every timbre between its ends, and the
     * level table lifts some of those more than either end: the bound is the
     * steepest steady state on the way, not the end point. */
    double steady = 0;
    for (int q = 0; q <= 20; q++) {
        fivefold g; fresh(&g); g.p.fold = 5.0f * q;
        sine(buf, LEN / 4, 110, 0.5);
        run(&g, buf, LEN / 4);
        steady = fmax(steady, max_step(LEN / 8, LEN / 4));
    }
    fivefold f; fresh(&f); f.p.fold = 0;
    sine(buf, LEN, 110, 0.5);
    run(&f, buf, half);
    f.p.fold = 100;
    run(&f, buf + 2 * half, LEN - half);
    const double across = max_step(half, half + SR / 10);
    CHECK(across < 1.2 * steady, "FOLD 0->100: step %.4f across, steadiest bound %.4f", across, steady);
}

static void test_corners(void) {
    printf("no NaN at the corners of the knob space\n");
    const float fold[2] = { 0, 100 }, sym[3] = { -100, 0, 100 }, tone[2] = { FF_TONE_MIN, FF_TONE_MAX };
    const float low[2] = { FF_LOW_MIN, FF_LOW_MAX }, track[2] = { 0, 100 };
    int bad = 0;
    for (int a = 0; a < 2; a++) for (int b = 0; b < 3; b++) for (int s = 1; s <= 3; s++)
    for (int t = 0; t < 2; t++) for (int l = 0; l < 2; l++) for (int r = 0; r < 2; r++) {
        fivefold f; fivefold_init(&f);
        f.p.fold = fold[a]; f.p.sym = sym[b]; f.p.stages = s; f.p.tone = tone[t];
        f.p.low = low[l]; f.p.track = track[r]; f.p.out = FF_OUT_MAX;
        /* a full-scale square: the hardest edges there are */
        for (int i = 0; i < SR / 10; i++) buf[2 * i] = buf[2 * i + 1] = ((i / 50) & 1) ? 1.0f : -1.0f;
        run(&f, buf, SR / 10);
        for (int i = 0; i < SR / 5; i++) if (!isfinite(buf[i])) { bad++; break; }
    }
    CHECK(bad == 0, "%d corner(s) went non-finite", bad);
}

/* ---- the module --------------------------------------------------------- */

static void test_module(void) {
    printf("module contract\n");
    audio_fx_api_v2_t *api = move_audio_fx_init_v2(NULL);
    CHECK(api && api->api_version == AUDIO_FX_API_VERSION_2, "api version");
    void *I = api->create_instance(".", "");
    char v[256];
    api->get_param(I, "fold", v, sizeof v);
    CHECK(!strcmp(v, "50"), "default fold reads %s", v);
    api->set_param(I, "fold", "250");
    api->get_param(I, "fold", v, sizeof v);
    CHECK(!strcmp(v, "100"), "fold clamps to %s", v);
    api->set_param(I, "tone", "nonsense");
    api->get_param(I, "tone", v, sizeof v);
    CHECK(!strcmp(v, "20000"), "a non-number moved tone to %s", v);
    api->set_param(I, "stages", "2.6");
    api->get_param(I, "stages", v, sizeof v);
    CHECK(!strcmp(v, "3"), "stages 2.6 reads %s", v);
    api->set_param(I, "stages", "0");
    api->get_param(I, "stages", v, sizeof v);
    CHECK(!strcmp(v, "1"), "stages clamps to %s", v);
    CHECK(api->get_param(I, "nope", v, sizeof v) < 0, "an unknown key answered");
    api->set_param(I, "sym", "-33");
    api->set_param(I, "low", "250");
    api->set_param(I, "out", "-3.5");
    char st[512];
    CHECK(api->get_param(I, "state", st, sizeof st) > 0, "state");
    void *J = api->create_instance(".", "");
    api->set_param(J, "state", st);
    char st2[512];
    api->get_param(J, "state", st2, sizeof st2);
    CHECK(!strcmp(st, st2), "state round trip:\n    %s\n    %s", st, st2);
    printf("    state: %s\n", st);
    int16_t blk[2 * 128];
    for (int i = 0; i < 128; i++) blk[2 * i] = blk[2 * i + 1] = (int16_t)(20000 * sin(2 * PI * 440 * i / SR));
    api->process_block(J, blk, 128);
    api->destroy_instance(I);
    api->destroy_instance(J);
}

static void bench(void) {
    fivefold f; fivefold_init(&f);
    for (int st = 1; st <= 3; st += 2) {
        f.p.stages = st; f.p.low = 150;
        sine(buf, LEN, 110, 0.5);
        const clock_t c0 = clock();
        for (int r = 0; r < 5; r++) run(&f, buf, LEN);
        const double s = (double)(clock() - c0) / CLOCKS_PER_SEC;
        printf("    cost, %d stage(s), this machine: %.2f%% of one core\n", st, 100.0 * s / 5.0);
    }
}

int main(void) {
    for (int i = 0; i < AN; i++) hann[i] = 0.5 - 0.5 * cos(2 * PI * i / AN);
    test_law();
    test_unity();
    test_brightens();
    test_symmetry();
    test_aliasing();
    test_level();
    test_track();
    test_low();
    test_mix_out();
    test_quiet_on_offset();
    test_dc_and_silence();
    test_no_clicks();
    test_corners();
    test_module();
    bench();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
