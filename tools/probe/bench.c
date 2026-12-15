/* Cost per instance, as a share of one core. Build for aarch64 in fivefold-builder
 * and run on the Move: the Mac is no guide. */
#define _GNU_SOURCE
#include "../../dsp/fivefold.h"
#include <math.h>
#include <stdio.h>
#include <time.h>
static float buf[2 * 128];
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + t.tv_nsec * 1e-9; }
static double cost(float fold, int low, int track, int tone) {
    fivefold f; fivefold_init(&f); f.p.fold = fold; f.p.low = low > 0 ? fivefold_low_pct(low) : FF_LOW_MIN; f.p.track = track; f.p.tone = tone < 20000 ? fivefold_tone_pct(tone) : FF_TONE_MAX;
    const int blocks = 44100 * 3 / 128; double ph = 0, best = 1e9;
    for (int rep = 0; rep < 3; rep++) {
        const double t0 = now();
        for (int b = 0; b < blocks; b++) {
            for (int i = 0; i < 128; i++) { buf[2 * i] = buf[2 * i + 1] = 0.5f * sinf(ph); ph += 2 * M_PI * 220 / 44100; }
            fivefold_process(&f, buf, 128);
        }
        const double t = (now() - t0) / (blocks * 128 / 44100.0);
        if (t < best) best = t;
    }
    return 100 * best;
}
int main(void) {
    printf("fold 50, defaults            : %5.2f%%\n", cost(50, 20, 100, 20000));
    printf("fold 100, track 0            : %5.2f%%\n", cost(100, 20, 0, 20000));
    printf("fold 100, low 150, tone 1330 : %5.2f%%\n", cost(100, 150, 100, 1330));
}
