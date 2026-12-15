/* Non-harmonic energy below 16 kHz, per stage count and fundamental, 0.5 FS sine.
 *   cc -O2 tools/probe/alias.c dsp/fivefold.c -o /tmp/alias -lm && /tmp/alias */
#include "../../dsp/fivefold.h"
#include <math.h>
#include <stdio.h>
#define N (44100)
static float buf[2*N]; static double w[N/2];
/* non-harmonic energy below LIM Hz vs total energy, Hann, n = 22050 (2 Hz bins) */
int main(){ int n=N/2; for(int i=0;i<n;i++) w[i]=0.5-0.5*cos(2*M_PI*i/n);
 double fr[]={110,440,1002,2490}; double LIM=16000;
 for(int st=1;st<=3;st++) for(int fi=0;fi<2;fi++){ double fold=fi?100:60; printf("st%d fold%3.0f:",st,fold);
 for(int q=0;q<4;q++){ fivefold f; fivefold_init(&f); f.p.fold=fold; f.p.stages=st; f.p.tone=FF_TONE_MAX; double hz=fr[q];
  for(int i=0;i<N;i++) buf[2*i]=buf[2*i+1]=0.5*sin(2*M_PI*hz*i/44100); for(int o=0;o<N;o+=128) fivefold_process(&f,buf+2*o,128);
  const float*t=buf+2*(N/2); double tot=0,bad=0; int H=(int)(hz/2+0.5);
  for(int b=1;b<LIM/2;b++){ double re=0,im=0, ph=2*M_PI*b/n; double c=1,s=0, cd=cos(ph), sd=sin(ph);
    for(int i=0;i<n;i++){ double x=w[i]*t[2*i]; re+=x*c; im-=x*s; double c2=c*cd-s*sd; s=s*cd+c*sd; c=c2; }
    double p=re*re+im*im; tot+=p; int d=b%H; if(d>2 && d<H-2) bad+=p; }
  printf("  %5.0fHz %6.1f dB",hz,10*log10(fmax(bad,1e-30)/tot)); } printf("\n"); } }
