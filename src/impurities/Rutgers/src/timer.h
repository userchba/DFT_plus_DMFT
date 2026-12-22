// @Copyright 2007 Kristjan Haule
// 
#ifndef __TIMER__
#define __TIMER__
#include <ctime>
#include <cstdio>
#include <cstdlib>

#ifdef _TIME
class Timer{ // Wall time. It is called several times in each Monte Carlo step, hence it should not need a system call.
  timespec starttime;
  double elapsed_time;          // elapsed time in seconds
public:
  Timer() : elapsed_time(0) {}
  void reset() {elapsed_time=0;}
  void start() {clock_gettime(CLOCK_MONOTONIC, &starttime);}
  void stop() {
    timespec endtime;
    clock_gettime(CLOCK_MONOTONIC, &endtime);
    elapsed_time += double(endtime.tv_sec - starttime.tv_sec) + double(endtime.tv_nsec - starttime.tv_nsec)*1e-9;
  }
  double elapsed() const { return elapsed_time; }
};
#else
class Timer{
public:
  Timer() {};
  void reset() {};
  void start() {};
  void stop() {};
  double elapsed() {return 0.0;}
};
#endif

#endif /* __TIMER__ */
