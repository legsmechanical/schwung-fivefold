/* _GNU_SOURCE is the one feature macro that is additive on both glibc and
 * Darwin under -std=c11 (M_PI and friends). */
#define _GNU_SOURCE

/*
 * 5Fold's laws, measured on its output.
 *   - the static law IS the paper's eqs. 13-18 (spot values, odd symmetry,
 *     continuity at every threshold)
 *   - FOLD 0 is unity gain and clean: below the first threshold the circuit
 *     is a plain gain of 5, and the output scale takes that back out
 *   - folding brightens: the spectral centroid climbs with FOLD
 *   - the level holds: peaks at the input's, loudness within a few dB
 *   - SYM 0 makes odd harmonics only (the law is odd); SYM off 0 adds evens
 *   - aliasing below 16 kHz, at full FOLD and below
 *   - TRACK 100 folds a quiet note exactly as it folds a loud one, at the
 *     quiet note's level, and holds still on a steady tone; TRACK 0 folds by
 *     level
 *   - the dry and low bands meet the folded path in time
 *   - LOW passes the band below it untouched and unfolded
 *   - MIX 0 is the input, OUT is a gain
 *   - a quiet note on SYM's offset stays clean (ADAA2's conditioning)
 *   - SYM's DC never reaches the output, and silence stays silence
 *   - moving FOLD mid-note does not click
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

/* amplitude of a bin-centered tone (Hann: coherent gain 1/2) */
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

static void fresh(fivefold *f) { fivefold_init(f); }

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
    double odd = 0, jump = 0;
    for (int k = 0; k < 5; k++)   /* exactly at each threshold, both sides */
        jump = fmax(jump, fabs(fivefold_law(T[k] * (1 + 1e-12)) - fivefold_law(T[k] * (1 - 1e-12))));
    for (double x = 0.0005; x < 11; x += 0.0011) {
        odd = fmax(odd, fabs(fivefold_law(x) + fivefold_law(-x)));
        jump = fmax(jump, fabs(fivefold_law(x + 1e-9) - fivefold_law(x - 1e-9)));
    }
    CHECK(odd < 1e-12, "the law is not odd: %g", odd);
    /* continuous: each cell switches on where its output crosses 0. The
     * bound is the steepest segment's slope (~5.3) across the 2e-9 probe
     * gap, with room; the printed thresholds stepped by up to 4.2e-3. */
    CHECK(jump < 2e-8, "the law jumps by %g somewhere", jump);
}

/* ---- the effect --------------------------------------------------------- */

static void test_unity(void) {
    printf("FOLD 0 is unity and clean\n");
    fivefold f; fresh(&f);
    f.p.fold = 0; f.p.track = 0;
    sine(buf, LEN, 1000, 0.1);   /* 0.06 V into the circuit: under every threshold */
    run(&f, buf, LEN);
    const double a = tone_amp(tail(), 1000);
    /* ADAA2 at 2x is a 3-tap average for a linear law: -0.09 dB at 1 kHz */
    CHECK(fabs(db(a / 0.1)) < 0.15, "gain at 1 kHz %.3f dB", db(a / 0.1));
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

static void test_level(void) {
    printf("level holds as FOLD moves (TRACK 100)\n");
    const double hz[3] = { 110, 440, 880 };
    double pk_hi = -99, pk_lo = 99, rms_lo = 99;
    for (int q = 0; q <= 10; q++)
        for (int h = 0; h < 3; h++) {
            fivefold f; fresh(&f); f.p.fold = 10.0f * q;
            sine(buf, LEN, hz[h], 0.5);
            run(&f, buf, LEN);
            double pk = 0, ss = 0;
            for (int i = 0; i < AN; i++) { pk = fmax(pk, fabs(tail()[2 * i])); ss += tail()[2 * i] * tail()[2 * i]; }
            const double pdb = db(pk / 0.5), rdb = 10 * log10(ss / AN / 0.125);
            pk_hi = fmax(pk_hi, pdb); pk_lo = fmin(pk_lo, pdb); rms_lo = fmin(rms_lo, rdb);
        }
    printf("    peak %+.1f..%+.1f dB, loudness down to %+.1f dB\n", pk_lo, pk_hi, rms_lo);
    /* without the table the loudness fell 8 dB by FOLD 25 */
    CHECK(pk_hi < 1.5, "peaks rise %+.1f dB over the input", pk_hi);
    CHECK(pk_lo > -3.0, "peaks fall to %+.1f dB", pk_lo);
    CHECK(rms_lo > -5.0, "loudness falls to %+.1f dB", rms_lo);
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
    printf("aliasing below 16 kHz\n");
    /* measured (2x, ADAA2): FOLD 100 -95/-79/-60/-48 dB at 110/440/1002/2490
     * Hz, FOLD 60 -105/-88/-76/-66. The limits leave a few dB. */
    const float fold[2] = { 60, 100 };
    const double hz[4] = { 110, 440, 1002, 2490 };
    const double limit[2][4] = { { -100, -84, -72, -62 }, { -90, -75, -56, -44 } };
    for (int k = 0; k < 2; k++)
        for (int q = 0; q < 4; q++) {
            fivefold f; fresh(&f); f.p.fold = fold[k];
            sine(buf, LEN, hz[q], 0.5);
            run(&f, buf, LEN);
            const double a = alias_db(tail(), hz[q], 16000);
            printf("    FOLD %3.0f %5.0f Hz: %6.1f dB\n", fold[k], hz[q], a);
            CHECK(a < limit[k][q], "FOLD %.0f at %.0f Hz: %.1f dB, limit %.0f", fold[k], hz[q], a, limit[k][q]);
        }
}

static double h3_over_h1(float level, float track, double *h1) {
    fivefold f; fresh(&f); f.p.fold = 60; f.p.track = track;
    sine(buf, LEN, 220, level);
    run(&f, buf, LEN);
    *h1 = tone_amp(tail(), 220);
    return db(tone_amp(tail(), 660) / *h1);
}

static void test_track(void) {
    printf("TRACK folds by shape, not level, and holds still\n");
    double loud1, quiet1;
    const double loud = h3_over_h1(1.0f, 100, &loud1);
    const double quiet = h3_over_h1(1.0f / 16, 100, &quiet1);   /* -24 dB */
    CHECK(fabs(loud - quiet) < 0.5, "TRACK 100: h3/h1 %.2f dB loud, %.2f dB quiet", loud, quiet);
    CHECK(fabs(db(loud1 / quiet1) - 24.08) < 0.5, "TRACK 100: level gap %.2f dB, want 24", db(loud1 / quiet1));
    const double loud0 = h3_over_h1(1.0f, 0, &loud1);
    const double quiet0 = h3_over_h1(1.0f / 16, 0, &quiet1);
    CHECK(fabs(loud0 - quiet0) > 10, "TRACK 0: h3/h1 %.2f vs %.2f dB, should differ", loud0, quiet0);
    /* The follower must not move on a steady tone: a sampled peak that
     * drifts with where the samples land (1002 Hz: 44.01 samples a period)
     * came out as sidebands 20 dB over the aliasing. TRACK 100 must be as
     * clean as TRACK 0 at the same drive. */
    double a[2];
    for (int t = 0; t < 2; t++) {
        fivefold f; fresh(&f); f.p.fold = 60; f.p.track = t ? 100.0f : 0.0f;
        /* TRACK 0 at full scale drives exactly what TRACK 100 does */
        sine(buf, LEN, 1002, t ? 0.25 : 1.0);
        run(&f, buf, LEN);
        a[t] = alias_db(tail(), 1002, 16000);
    }
    printf("    1002 Hz, FOLD 60: TRACK 0 %.1f dB, TRACK 100 %.1f dB\n", a[0], a[1]);
    CHECK(a[1] < a[0] + 3.0, "TRACK adds %.1f dB of sidebands", a[1] - a[0]);
}

/* the gain of a 5 kHz tone through FOLD 0 at MIX 50: dry and wet in time add
 * to ~(1 + wet)/2; a frame apart they comb */
static void test_alignment(void) {
    printf("dry and low bands meet the folded path in time\n");
    fivefold f; fresh(&f); f.p.fold = 0; f.p.track = 0; f.p.mix = 50;
    sine(buf, LEN, 5000, 0.1);
    run(&f, buf, LEN);
    const double g = tone_amp(tail(), 5000) / 0.1;
    printf("    MIX 50, 5 kHz: %.4f\n", g);
    CHECK(g > 0.97, "dry + wet at 5 kHz: %.4f (out of time?)", g);
    /* LOW: the bands are an LR4 pair, so in time they sum to an all-pass */
    fresh(&f); f.p.fold = 0; f.p.track = 0; f.p.low = fivefold_low_pct(400);
    double worst = 0;
    const double hz[3] = { 200, 400, 800 };
    for (int k = 0; k < 3; k++) {
        fresh(&f); f.p.fold = 0; f.p.track = 0; f.p.low = fivefold_low_pct(400);
        sine(buf, LEN, hz[k], 0.1);
        run(&f, buf, LEN);
        worst = fmax(worst, fabs(db(tone_amp(tail(), hz[k]) / 0.1)));
    }
    printf("    LOW 400, 200..800 Hz: within %.3f dB\n", worst);
    CHECK(worst < 0.2, "LOW's bands do not sum flat: %.3f dB", worst);
}

/* TONE and LOW sweep by ratio: the host steps a knob evenly (0.5 % a
 * detent), so every detent must be the same musical interval. Off is the end
 * of the knob, and leaving it is seamless. */
static void test_tapers(void) {
    printf("TONE and LOW sweep evenly in pitch\n");
    CHECK(fabs(fivefold_tone_hz(0) - 200) < 0.01 && fabs(fivefold_tone_hz(100) - 20000) < 1,
          "TONE ends: %g..%g Hz", fivefold_tone_hz(0), fivefold_tone_hz(100));
    CHECK(fabs(fivefold_low_hz(0) - 20) < 0.01 && fabs(fivefold_low_hz(100) - 1000) < 0.1,
          "LOW ends: %g..%g Hz", fivefold_low_hz(0), fivefold_low_hz(100));
    double rmin = 1e9, rmax = 0, worst = 0;
    for (float p = 0; p < 100; p += 0.5f) {
        const double r = fivefold_tone_hz(p + 0.5f) / fivefold_tone_hz(p);
        rmin = fmin(rmin, r); rmax = fmax(rmax, r);
        worst = fmax(worst, fabs(fivefold_tone_pct(fivefold_tone_hz(p)) - p));
        worst = fmax(worst, fabs(fivefold_low_pct(fivefold_low_hz(p)) - p));
    }
    CHECK(rmax / rmin < 1.0001, "TONE's detents are not one interval: %g..%g", rmin, rmax);
    CHECK(worst < 1e-3, "%% <-> Hz does not round trip: %g", worst);
    printf("    a detent: TONE %.2f semitones, LOW %.2f\n", 12 * log2(rmin),
           12 * log2(fivefold_low_hz(50.5f) / fivefold_low_hz(50)));
    /* the first detent off LOW's "off" crosses over at ~20 Hz: nothing moves */
    fivefold f; fresh(&f); f.p.fold = 80;
    sine(buf, LEN, 110, 0.5);
    run(&f, buf, LEN / 2);
    f.p.low = 0.5f;
    run(&f, buf + LEN, LEN / 2);
    const double a = tone_amp(tail(), 330);
    fresh(&f); f.p.fold = 80;
    sine(buf, LEN, 110, 0.5);
    run(&f, buf, LEN);
    CHECK(fabs(db(a / tone_amp(tail(), 330))) < 0.2, "LOW off -> 0.5 %%: 3rd harmonic moved %.2f dB",
          db(a / tone_amp(tail(), 330)));
}

static void test_low(void) {
    printf("LOW passes the low band clean\n");
    fivefold f; fresh(&f); f.p.fold = 100; f.p.low = fivefold_low_pct(300);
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
    CHECK(fabs(db(a / 0.5)) < 0.01, "MIX 0: 1 kHz at %.3f dB", db(a / 0.5));
    CHECK(alias_db(tail(), 1000, 20000) < -90, "MIX 0 is not clean");
    fresh(&f); f.p.fold = 0; f.p.track = 0; f.p.out = 6;
    sine(buf, LEN, 1000, 0.1);
    run(&f, buf, LEN);
    CHECK(fabs(db(tone_amp(tail(), 1000) / 0.1) - 6) < 0.15, "OUT +6: %.3f dB", db(tone_amp(tail(), 1000) / 0.1));
}

/* INPUT is drive: at TRACK 0 it moves the folds and not the level (the
 * gain back restores the input's own); at TRACK 100 it does nothing, as
 * TRACK sets the drive itself. */
static void test_input(void) {
    printf("INPUT drives the folder at TRACK 0, not the level; nothing at TRACK 100\n");
    double cen[3];
    const float in[3] = { -12, 0, 12 };
    for (int k = 0; k < 3; k++) {
        fivefold f; fresh(&f); f.p.fold = 60; f.p.track = 0; f.p.in = in[k];
        sine(buf, LEN, 220, 0.5);
        run(&f, buf, LEN);
        cen[k] = centroid(tail(), 220);
    }
    printf("    TRACK 0: centroid %.0f / %.0f / %.0f Hz at INPUT -12 / 0 / +12\n", cen[0], cen[1], cen[2]);
    CHECK(cen[1] > 1.5 * cen[0] && cen[2] > 1.2 * cen[1], "INPUT does not drive the folds: %.0f %.0f %.0f", cen[0], cen[1], cen[2]);
    double rms[3];
    for (int k = 0; k < 3; k++) {
        fivefold f; fresh(&f); f.p.fold = 60; f.p.track = 0; f.p.in = in[k];
        sine(buf, LEN, 220, 0.5);
        run(&f, buf, LEN);
        double ss = 0;
        for (int i = 0; i < AN; i++) ss += tail()[2 * i] * tail()[2 * i];
        rms[k] = 10 * log10(ss / AN / (0.5 * 0.5 / 2));
    }
    printf("    TRACK 0: loudness %+.1f / %+.1f / %+.1f dB\n", rms[0], rms[1], rms[2]);
    for (int k = 0; k < 3; k++) CHECK(fabs(rms[k]) < 5.0, "INPUT %.0f moves the level %+.1f dB", in[k], rms[k]);
    double t100[2];
    for (int k = 0; k < 2; k++) {
        fivefold f; fresh(&f); f.p.fold = 60; f.p.in = k ? 12.0f : -12.0f;
        sine(buf, LEN, 220, 0.3);
        run(&f, buf, LEN);
        t100[k] = tone_amp(tail(), 220);
    }
    CHECK(fabs(db(t100[1] / t100[0])) < 0.05, "INPUT moves TRACK 100 by %.3f dB", db(t100[1] / t100[0]));
}

/* A synth's own low noise (a chorus's hiss) must leave at the level it came
 * in. The level table restored a full-scale wave's loudness to everything,
 * so hiss too quiet to fold got the whole makeup (+20 dB at FOLD 100,
 * TRACK 0); TRACK's lift and gain back were blended linearly, which at
 * TRACK 50 left the hiss 18 dB up; and TRACK lifted anything down to
 * -60 dBFS into full folds. Here: a note, then -55 dBFS dark hiss. */
static void test_hiss(void) {
    printf("a synth's hiss leaves at its own level\n");
    static float in[2 * LEN];
    unsigned seed = 1;
    double lp = 0;
    const double c = exp(-2 * M_PI * 2000 / SR);
    for (int i = 0; i < LEN; i++) {
        seed = seed * 1664525u + 1013904223u;
        lp = c * lp + (1 - c) * ((seed >> 8) / 8388608.0 - 1.0);
        float x = (float)(lp * 0.0079);
        if (i < SR / 4) x += 0.35f * sinf(2 * M_PI * 220 * i / SR);
        in[2 * i] = in[2 * i + 1] = x;
    }
    double ss_in = 0;
    for (int i = LEN / 2; i < LEN; i++) ss_in += (double)in[2 * i] * in[2 * i];
    const float fold[3] = { 25, 50, 100 }, track[3] = { 0, 50, 100 };
    double worst = -99;
    for (int k = 0; k < 3; k++)
        for (int t = 0; t < 3; t++) {
            if (fold[k] == 100 && track[t] == 100) continue;   /* folds even this: by design */
            fivefold f; fresh(&f); f.p.fold = fold[k]; f.p.track = track[t];
            memcpy(buf, in, sizeof in);
            run(&f, buf, LEN);
            double ss = 0;
            for (int i = LEN / 2; i < LEN; i++) ss += (double)buf[2 * i] * buf[2 * i];
            const double up = 10 * log10(ss / ss_in);
            if (up > worst) worst = up;
            CHECK(fabs(up) < 1.5, "FOLD %.0f TRACK %.0f: hiss %+.1f dB", fold[k], track[t], up);
        }
    printf("    -55 dBFS hiss after a note: at most %+.1f dB\n", worst);
}

/* ADAA2 by subtracting antiderivatives fell apart here: a quiet note rides a
 * 10 V offset in steps of ~1e-5 V, and two nested differences of an F2 near
 * 800 left only rounding. The offsets sit between kinks (5 V, 10 V): a tiny
 * wobble ACROSS a kink is a rectifier, with real harmonics that alias. */
static void test_quiet_on_offset(void) {
    printf("a quiet note on SYM's offset stays clean\n");
    const float syms[3] = { 50, 100, -100 };
    for (int q = 0; q < 3; q++) {
        fivefold f; fresh(&f); f.p.fold = 100; f.p.sym = syms[q]; f.p.track = 0;
        sine(buf, LEN, 110, 0.001);   /* -60 dBFS */
        run(&f, buf, LEN);
        double peak = 0;
        for (int i = 0; i < AN; i++) peak = fmax(peak, fabs(tail()[2 * i]));
        const double a = alias_db(tail(), 110, 16000);
        printf("    SYM %4.0f: peak %.2e, non-harmonic %.1f dB\n", syms[q], peak, a);
        CHECK(peak < 0.05, "SYM %.0f: a -60 dBFS note peaks at %g", syms[q], peak);
        CHECK(a < -70, "SYM %.0f: non-harmonic %.1f dB", syms[q], a);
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
    /* SYM's offset leaves through TRACK's gain, which holds 50 ms and then
     * falls with the 80 ms release, and a DC blocker passes some of a moving
     * DC: it is gone once the follower reaches its floor */
    memset(buf, 0, sizeof buf);
    run(&f, buf, LEN);
    double peak = 0;
    for (int i = LEN - SR / 4; i < LEN; i++) peak = fmax(peak, fabs(buf[2 * i]));
    CHECK(peak < 1e-5, "0.75 s after the note stops: %g", peak);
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
    printf("moving FOLD mid-note does not click\n");
    const int half = LEN / 2;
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
    for (int a = 0; a < 2; a++) for (int b = 0; b < 3; b++)
    for (int t = 0; t < 2; t++) for (int l = 0; l < 2; l++) for (int r = 0; r < 2; r++) {
        fivefold f; fivefold_init(&f);
        f.p.fold = fold[a]; f.p.sym = sym[b]; f.p.tone = tone[t];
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
    CHECK(!strcmp(v, "100"), "a non-number moved tone to %s", v);
    CHECK(api->get_param(I, "nope", v, sizeof v) < 0, "an unknown key answered");
    CHECK(api->get_param(I, "stages", v, sizeof v) < 0, "a removed key answered");
    api->set_param(I, "sym", "-33");
    api->set_param(I, "low", "50");
    api->set_param(I, "out", "-3.5");
    char st[512];
    CHECK(api->get_param(I, "state", st, sizeof st) > 0, "state");
    void *J = api->create_instance(".", "");
    api->set_param(J, "state", st);
    char st2[512];
    api->get_param(J, "state", st2, sizeof st2);
    CHECK(!strcmp(st, st2), "state round trip:\n    %s\n    %s", st, st2);
    printf("    state: %s\n", st);
    /* an old state blob with the removed knob still loads the rest */
    api->set_param(J, "state", "fold=70;sym=0;stages=3;track=100;tone=100;low=0;mix=100;out=0");
    api->get_param(J, "fold", v, sizeof v);
    CHECK(!strcmp(v, "70"), "a state with stages=3 set fold to %s", v);
    int16_t blk[2 * 128];
    for (int i = 0; i < 128; i++) blk[2 * i] = blk[2 * i + 1] = (int16_t)(20000 * sin(2 * PI * 440 * i / SR));
    api->process_block(J, blk, 128);
    api->destroy_instance(I);
    api->destroy_instance(J);
}

static void bench(void) {
    fivefold f; fivefold_init(&f);
    f.p.low = fivefold_low_pct(150); f.p.tone = fivefold_tone_pct(FF_TONE_259);
    sine(buf, LEN, 110, 0.5);
    const clock_t c0 = clock();
    for (int r = 0; r < 5; r++) run(&f, buf, LEN);
    const double s = (double)(clock() - c0) / CLOCKS_PER_SEC;
    printf("    cost, LOW and TONE on, this machine: %.2f%% of one core\n", 100.0 * s / 5.0);
}

int main(void) {
    for (int i = 0; i < AN; i++) hann[i] = 0.5 - 0.5 * cos(2 * PI * i / AN);
    test_law();
    test_unity();
    test_brightens();
    test_level();
    test_symmetry();
    test_aliasing();
    test_track();
    test_alignment();
    test_tapers();
    test_low();
    test_mix_out();
    test_quiet_on_offset();
    test_hiss();
    test_input();
    test_dc_and_silence();
    test_no_clicks();
    test_corners();
    test_module();
    bench();
    printf("%d checks, %d failures\n", checks, failures);
    return failures ? 1 : 0;
}
