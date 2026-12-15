/* Cost per instance, as a share of one core. Build for aarch64 in fivefold-builder
 * and run on the Move: the Mac is no guide (1 % there was 11 % on the device). */
#define _GNU_SOURCE
#include "../../dsp/fivefold.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
static float buf[2*128];
static double now(void){ struct timespec t; clock_gettime(CLOCK_MONOTONIC,&t); return t.tv_sec+t.tv_nsec*1e-9; }
static double cost(int st, int low, int track, int tone){
  fivefold f; fivefold_init(&f); f.p.stages=st; f.p.low=low; f.p.track=track; f.p.tone=tone;
  int blocks = 44100*3/128; double ph=0, best=1e9;
  for(int rep=0;rep<3;rep++){ double t0=now();
   for(int b=0;b<blocks;b++){ for(int i=0;i<128;i++){ buf[2*i]=buf[2*i+1]=0.5f*sinf(ph); ph+=2*M_PI*220/44100; } fivefold_process(&f,buf,128); }
   double t=(now()-t0)/(blocks*128/44100.0); if(t<best) best=t; }
  return 100*best; }
int main(){
  printf("st1 low-off track100 tone-on : %5.2f%%\n", cost(1,20,100,1330));
  printf("st1 low-off track0   tone-off: %5.2f%%\n", cost(1,20,0,20000));
  printf("st1 low150  track100 tone-on : %5.2f%%\n", cost(1,150,100,1330));
  printf("st3 low-off track100 tone-on : %5.2f%%\n", cost(3,20,100,1330));
  printf("st3 low150  track100 tone-on : %5.2f%%\n", cost(3,150,100,1330));
}
