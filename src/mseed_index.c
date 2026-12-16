/* One pass over MiniSEED 2 headers with the libmseed shipped by ObsPy.
   Each channel only retains one short batch of offsets and sample ends.
   The caller appends these to its compact, in-memory RecordRun arrays. */
#include "mseed_index.h"
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>

#define DATA_OFFSET 44
#define BATCH 256

int fdtcc_mseed_abi(const size_t *layout, size_t n)
{
#define FIELD(name) offsetof(FdtccMSRecord, name), sizeof(((FdtccMSRecord *)0)->name)
    static const size_t expected[] = {
        sizeof(FdtccMSRecord), sizeof(off_t), DATA_OFFSET, sizeof(uint16_t),
        FIELD(record), FIELD(reclen), FIELD(fsdh), FIELD(network), FIELD(station),
        FIELD(location), FIELD(channel), FIELD(starttime), FIELD(samprate),
        FIELD(samplecnt), FIELD(encoding), FIELD(byteorder), FIELD(datasamples),
        FIELD(numsamples), FIELD(sampletype)
    };
#undef FIELD
    return n == sizeof(expected)/sizeof(*expected) &&
           memcmp(layout, expected, sizeof expected) == 0;
}

typedef int (*ReadRecord)(void **, FdtccMSRecord **, const char *, int, off_t *,
                          int *, int8_t, int8_t, int8_t);
typedef int (*SelectChannel)(const char *, const char *, const char *, const char *);
typedef int (*StoreBatch)(int, int, int64_t, double, int, int, int, int,
                          size_t, const uint64_t *, const uint64_t *);

typedef struct {
    int64_t start;
    double rate;
    int size, encoding, order, offset, first;
    uint64_t count;
    size_t used;
    uint64_t offsets[BATCH], ends[BATCH];
} Run;

typedef struct Channel {
    char network[11], station[11], location[11], channel[11];
    int slot;
    Run *run;
    struct Channel *next;
} Channel;

static int matches(const Channel *c, const FdtccMSRecord *r)
{
    return !strcmp(c->network, r->network) && !strcmp(c->station, r->station) &&
           !strcmp(c->location, r->location) && !strcmp(c->channel, r->channel);
}

static int flush(Channel *channel, StoreBatch store)
{
    Run *r = channel->run;
    if (!r || !r->used)
        return 1;
    int ok = store(channel->slot, r->first, r->start, r->rate, r->size,
                   r->encoding, r->order, r->offset, r->used, r->offsets, r->ends);
    r->used = 0;
    r->first = 0;
    return ok;
}

/* Validate raw floating-point payloads without allocating decoded traces.
   memcpy also handles unaligned data starts. The FLOAT64 limit is halfway
   between FLT_MAX and 2^128, where conversion to float rounds to infinity. */
static int valid_payload(const FdtccMSRecord *rec, int offset)
{
    int width;
    switch (rec->encoding) {
    case 1: width = 2; break;
    case 3: case 4: width = 4; break;
    case 5: width = 8; break;
    default: return 1;  /* Compressed records are decoded only on demand. */
    }
    if (offset < 48 || offset >= rec->reclen ||
        rec->samplecnt > (rec->reclen - offset) / width)
        return 0;
    if (rec->encoding < 4)
        return 1;
    const unsigned char *p = rec->record + offset;
    const uint16_t order = 0x0100;
    int swap = (rec->byteorder != 0) != (*(const unsigned char *)&order != 0);
    if (width == 4) {
        for (int64_t i = 0; i < rec->samplecnt; i++, p += 4) {
            uint32_t bits;
            memcpy(&bits, p, 4);
            if (swap) bits = __builtin_bswap32(bits);
            if ((bits & 0x7f800000U) == 0x7f800000U)
                return 0;
        }
    } else {
        for (int64_t i = 0; i < rec->samplecnt; i++, p += 8) {
            uint64_t bits;
            double sample;
            memcpy(&bits, p, 8);
            if (swap) bits = __builtin_bswap64(bits);
            memcpy(&sample, &bits, 8);
            if (!isfinite(sample) || fabs(sample) >= 0x1.ffffffp127)
                return 0;
        }
    }
    return 1;
}

const char *fdtcc_mseed_scan(ReadRecord read_record, const char *path,
                             uint64_t length, double delta, SelectChannel select_id,
                             StoreBatch store, uint64_t *position)
{
    void *handle = NULL;
    FdtccMSRecord *rec = NULL;
    off_t pos = 0;
    const char *error = NULL;
    Channel *channels = NULL, *current = NULL;
    uint64_t expected = 0;
#define FAIL(message) do { error = (message); goto done; } while (0)
    for (;;) {
        *position = expected;
        int status = read_record(&handle, &rec, path, -1, &pos, NULL, 0, 0, 0);
        if (status == 1)  /* MS_ENDOFFILE */
            break;
        if (status || !rec || pos < 0 || (uint64_t)pos != expected ||
            rec->reclen < 48 || (uint64_t)rec->reclen > length - expected ||
            rec->samplecnt < 0)
            FAIL("Invalid MiniSEED record");
        expected += rec->reclen;
        if (!rec->samplecnt)
            continue;
        if (!current || !matches(current, rec)) {
            for (current = channels; current; current = current->next) {
                if (matches(current, rec))
                    break;
            }
            if (!current) {
                current = calloc(1, sizeof *current);
                if (!current)
                    FAIL("Allocating MiniSEED channel");
                current->next = channels;
                channels = current;
                memcpy(current->network, rec->network, 10);
                memcpy(current->station, rec->station, 10);
                memcpy(current->location, rec->location, 10);
                memcpy(current->channel, rec->channel, 10);
                current->slot = select_id(current->network, current->station,
                                          current->location, current->channel);
                if (current->slot < 0)
                    FAIL("Invalid MiniSEED identifiers");
                if (current->slot) {
                    current->run = calloc(1, sizeof(Run));
                    if (!current->run)
                        FAIL("Allocating MiniSEED index batch");
                }
            }
        }
        Run *r = current->run;
        if (!r)
            continue;
        if (!isfinite(rec->samprate) || rec->samprate <= 0 ||
            fabs(1 / rec->samprate - delta) > 1e-5 * delta)
            FAIL("Incompatible sample interval");
        if (!rec->fsdh || !rec->record)
            FAIL("Missing MiniSEED header or payload");
        uint16_t offset;
        memcpy(&offset, rec->fsdh + DATA_OFFSET, sizeof offset);
        if (!valid_payload(rec, offset))
            FAIL("Truncated, nonfinite or float32-overflow MiniSEED samples");

        /* starttime is in libmseed microseconds. Match RecordRun.continues
           using the original run start, including for interleaved channels. */
        double elapsed_ns = (double)(rec->starttime - r->start) * 1000.;
        if (r->size != rec->reclen || r->rate != rec->samprate ||
            fabs(elapsed_ns * r->rate / 1e9 - r->count) > 0.01) {
            if (!flush(current, store))
                FAIL("Storing MiniSEED index");
            r->start = rec->starttime;
            r->rate = rec->samprate;
            r->size = rec->reclen;
            r->encoding = rec->encoding;
            r->order = rec->byteorder;
            r->offset = offset;
            r->count = 0;
            r->first = 1;
        } else if (r->encoding != rec->encoding || r->order != rec->byteorder ||
                   r->offset != offset) {
            r->encoding = -1;  /* Use libmseed for heterogeneous records. */
        }
        r->count += rec->samplecnt;
        r->offsets[r->used] = pos;
        r->ends[r->used++] = r->count;
        if (r->used == BATCH && !flush(current, store))
            FAIL("Storing MiniSEED index");
    }
    if (expected != length)
        FAIL("Incomplete MiniSEED record");
    for (current = channels; current; current = current->next) {
        if (!flush(current, store))
            FAIL("Storing MiniSEED index");
    }
done:
    read_record(&handle, &rec, NULL, -1, NULL, NULL, 0, 0, 0);
    while (channels) {
        current = channels;
        channels = current->next;
        free(current->run);
        free(current);
    }
#undef FAIL
    return error;
}
