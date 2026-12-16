#include "waveform.h"
#include "windows.h"
#include <math.h>
#include <string.h>
static WaveReader waveform_reader = NULL;
void fdtcc_set_reader(WaveReader reader) { waveform_reader = reader; }
float *fdtcc_alloc_samples(int count)
{
    if (count <= 0) return NULL;
    return malloc((size_t)count * sizeof(float));
}
float *read_waveform(const char *path, WaveHeader *header, double begin, double end)
{
    memset(header, 0, sizeof(*header));
    if (!isfinite(begin) || !isfinite(end) || end <= begin)
        return NULL;
    if (native_windows_active())
        return native_window(path, header, begin, end);
    if (!waveform_reader)
        return NULL;
    return waveform_reader(path, begin, end, &header->delta, &header->npts);
}
