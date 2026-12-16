#ifndef FDTCC_WINDOWS_H
#define FDTCC_WINDOWS_H

#include "waveform.h"

int native_windows_active(void);
float *native_window(const char *, WaveHeader *, double, double);

#endif
