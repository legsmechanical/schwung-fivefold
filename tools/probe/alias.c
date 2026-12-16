/* Non-harmonic energy below 16 kHz against the total, sine at FF_NOMINAL (FOLD's full drive),
 * TONE off, per FOLD and fundamental.
 *   cc -O2 tools/probe/alias.c dsp/fivefold.c -o /tmp/alias -lm && /tmp/alias */
#define _GNU_SOURCE
#include "../../dsp/fivefold.h"
#include <math.h>
#include <stdio.h>
#define N 44100
#define AN (N / 2)
static float buf[2 * N];
static double w[AN];
int main(void) {
    for (int i = 0; i < AN; i++) w[i] = 0.5 - 0.5 * cos(2 * M_PI * i / AN);
    const double fr[] = { 110, 440, 1002, 2490 };
    const float folds[] = { 30, 60, 100 };
    for (int fi = 0; fi < 3; fi++) {
        printf("fold %3.0f:", folds[fi]);
        for (int q = 0; q < 4; q++) {
            fivefold f; fivefold_init(&f); f.p.fold = folds[fi]; f.p.tone = FF_TONE_MAX;
            const double hz = fr[q];
            for (int i = 0; i < N; i++) buf[2 * i] = buf[2 * i + 1] = (float)(FF_NOMINAL * sin(2 * M_PI * hz * i / 44100));
            for (int o = 0; o < N; o += 128) fivefold_process(&f, buf + 2 * o, N - o < 128 ? N - o : 128);
            const float *t = buf + 2 * (N - AN);
            double tot = 0, bad = 0; const int H = (int)(hz / 2 + 0.5);
            for (int b = 1; b < 16000 / 2; b++) {
                double re = 0, im = 0, c = 1, s = 0; const double cd = cos(2 * M_PI * b / AN), sd = sin(2 * M_PI * b / AN);
                for (int i = 0; i < AN; i++) { const double x = w[i] * t[2 * i]; re += x * c; im -= x * s; const double c2 = c * cd - s * sd; s = s * cd + c * sd; c = c2; }
                const double p = re * re + im * im; tot += p;
                const int d = b % H; if (d > 2 && d < H - 2) bad += p;
            }
            printf("  %5.0fHz %6.1f dB", hz, 10 * log10(fmax(bad, 1e-30) / tot));
        }
        printf("\n");
    }
}
