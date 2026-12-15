/* ADAA2 rounding: a slow, quiet wobble around each kink, against the plain law.
 *   cc -O2 -DFF_PROBE tools/probe/cond.c dsp/fivefold.c -o /tmp/cond -lm && /tmp/cond */
#define _GNU_SOURCE
#include "../../dsp/fivefold.h"
#include <math.h>
#include <stdio.h>
double fivefold_adaa_probe(const fivefold *f, ff_chan *c, int k, double x);
/* Run one stage's ADAA directly on a slow, quiet wobble around an offset and
 * report the worst deviation from the plain law (delayed one sample), which
 * for an input this slow is all rounding. */
int main(void) {
    const double offs[] = { 0.6, 1.8, 2.994, 4.08, 5.46 };
    const double amps[] = { 1e-2, 1e-3, 1e-4, 1e-5 };
    for (int o = 0; o < 5; o++) {
        printf("offset %5.1f V:", offs[o]);
        for (int q = 0; q < 4; q++) {
            fivefold f; fivefold_init(&f);
            f.p.fold = 100; f.p.track = 0; f.p.sym = 0; f.p.tone = FF_TONE_MAX;
            double worst = 0;
            double x1 = offs[o], x2 = offs[o];
            ff_chan *c = &f.ch[0];
            fivefold_adaa_probe(&f, c, 0, x1); fivefold_adaa_probe(&f, c, 0, x1); fivefold_adaa_probe(&f, c, 0, x1);
            for (int i = 0; i < 352800; i++) {
                const double x = offs[o] + amps[q] * sin(2 * M_PI * 100.0 * i / 352800.0);
                const double y = fivefold_adaa_probe(&f, c, 0, x);
                const double ref = fivefold_law(x1);   /* ADAA2: ~1 sample late */
                (void)x2;
                if (i > 10) worst = fmax(worst, fabs(y - ref));
                x2 = x1; x1 = x;
            }
            (void)x2;
            printf("  amp %.0e: %8.1e", amps[q], worst);
        }
        printf("\n");
    }
}
