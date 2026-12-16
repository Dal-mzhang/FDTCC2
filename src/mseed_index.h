#ifndef FDTCC_MSEED_INDEX_H
#define FDTCC_MSEED_INDEX_H

#include <stdint.h>

/* Public fields of the MSRecord returned by ObsPy 1.4.2's bundled libmseed 2.
   Only libmseed allocates or frees this object. Python verifies the layout
   against ObsPy's ctypes definitions before the first native call. */
typedef struct {
    unsigned char *record;
    int reclen;
    unsigned char *fsdh;
    void *blkts, *Blkt100, *Blkt1000, *Blkt1001;
    int sequence_number;
    char network[11], station[11], location[11], channel[11];
    char dataquality;
    int64_t starttime;
    double samprate;
    int64_t samplecnt;
    int8_t encoding, byteorder;
    void *datasamples;
    int64_t numsamples;
    char sampletype;
    void *ststate;
} FdtccMSRecord;

#endif
