
/* Borrow a read-only channel index for the duration of one worker run.
   The arrays and paths are pinned by python/native_windows.py. No Python
   interpreter lock is needed to locate, read or decode a window. */
#define _POSIX_C_SOURCE 200809L
#include "windows.h"
#include "mseed_index.h"
#include <errno.h>
#include <fcntl.h>
#include <limits.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>
#include <unistd.h>

enum { SAC_HEADER = 632, MAX_RECORDS = 2048, BUCKETS = 4096 };

typedef struct {
    const char *path;
    int64_t first, end, origin;   /* half-open span and original sample zero */
    const uint64_t *offsets, *ends;
    size_t records;              /* zero identifies a SAC file */
    int fd, size, swap, encoding, data_offset;
} Span;

typedef struct {
    char name[64];
    double start, rate;
    size_t first, count;
} Channel;

typedef struct {
    uint64_t reads, missing, outside, gap, decodes, hits, peak;
    char error[512];
} Statistics;

typedef int (*ParseRecord)(char *, int, FdtccMSRecord **, int, int8_t, int8_t);
typedef void (*FreeRecord)(FdtccMSRecord **);
typedef void (*LogMessage)(const char *);
typedef void (*SetupLogging)(LogMessage, LogMessage);

typedef struct Entry {
    const uint64_t *run;
    size_t index, bytes;
    float *samples;
    struct Entry *next, *older, *newer;
} Entry;

static struct {
    const Channel *channels;
    const Span *spans;
    size_t nchannel;
    ParseRecord parse;
    FreeRecord release;
    Statistics *stats;
    size_t limit, bytes, used;
    Entry *oldest, *newest, *available, *map[BUCKETS];
    Entry entries[MAX_RECORDS];
} reader;

/* The kernel finishes outstanding work after an I/O failure. The worker
   checks this first error before publishing either output. */
static void fail(const char *message, const char *path)
{
    #pragma omp critical(fdtcc_window_failure)
    {
        if (!reader.stats->error[0])
            snprintf(reader.stats->error, sizeof(reader.stats->error),
                     "%s: %s", message, path);
    }
}

static void diagnostic(const char *message)
{
    if (reader.stats && strncmp(message, "ERROR:", 6) == 0)
        fail("MiniSEED decoder", message);
    else
        fputs(message, stderr);
}

static void ignore_log(const char *message) { (void)message; }

int fdtcc_begin_windows(const Channel *channels, size_t nchannel,
                        const Span *spans, Statistics *stats, size_t cache_limit,
                        ParseRecord parse, FreeRecord release, SetupLogging setup,
                        size_t channel_size, size_t span_size, size_t stats_size)
{
    if (reader.stats || !channels || !nchannel || !spans || !stats ||
        channel_size != sizeof(Channel) || span_size != sizeof(Span) ||
        stats_size != sizeof(Statistics))
        return -1;
    reader.channels = channels;
    reader.nchannel = nchannel;
    reader.spans = spans;
    reader.stats = stats;
    reader.limit = cache_limit;
    reader.parse = parse;
    reader.release = release;
    if (setup)
        setup(diagnostic, ignore_log);
    return 0;
}

int native_windows_active(void) { return reader.stats != NULL; }

void fdtcc_end_windows(void)
{
    for (size_t i = 0; i < reader.used; ++i)
        free(reader.entries[i].samples);
    memset(&reader, 0, sizeof(reader));
}

/* Positional reads let threads share descriptors without disturbing each
   other's file position. A short read in an indexed file is a hard error. */
static int read_at(int fd, void *dest, size_t length, uint64_t pos)
{
    char *p = dest;
    while (length) {
        ssize_t got = pread(fd, p, length, (off_t)pos);
        if (got < 0 && errno == EINTR) continue;
        if (got <= 0) return 0;
        length -= (size_t)got;
        p += got;
        pos += (size_t)got;
    }
    return 1;
}

static void swap32(void *value)
{
    uint32_t raw;
    memcpy(&raw, value, sizeof(raw));
    raw = __builtin_bswap32(raw);
    memcpy(value, &raw, sizeof(raw));
}

static int read_float32(int fd, uint64_t pos, float *out, size_t n, int swap)
{
    if (!read_at(fd, out, sizeof(*out) * n, pos)) return 0;
    if (swap)
        for (size_t i = 0; i < n; ++i) swap32(out + i);
    return 1;
}

/* Validate all samples, including data outside the requested windows. */
int fdtcc_check_sac(int fd, size_t count, int swap)
{
    uint32_t words[16384];
    uint32_t mask = 0x7f800000U;
    if (swap) mask = __builtin_bswap32(mask);
    for (size_t i = 0; i < count; ) {
        size_t n = count - i < 16384 ? count - i : 16384;
        if (!read_at(fd, words, n * sizeof(*words), SAC_HEADER + 4 * i))
            return -1;
        unsigned bad = 0;
        for (size_t j = 0; j < n; ++j)
            bad |= (words[j] & mask) == mask;
        if (bad) return 0;
        i += n;
    }
    return 1;
}

/* Specialized paths for uniform numeric runs. Indexing supplies the actual
   payload offset and byte order from the record headers. Mixed runs and
   compressed formats use ObsPy's own libmseed decoder. */
static int decode_numeric(int fd, const Span *s, uint64_t pos, float *out, size_t n)
{
    int code = s->encoding;
    size_t width = code == 1 ? 2 : code == 5 ? 8 : 4;
    if (s->data_offset < 48 || s->data_offset > s->size ||
        n > (size_t)(s->size - s->data_offset) / width)
        return 0;
    pos += s->data_offset;
    if (code == 4)
        return read_float32(fd, pos, out, n, s->swap);
    unsigned char *raw = malloc(width * n);
    if (!raw) return 0;
    int ok = read_at(fd, raw, width * n, pos);
    for (size_t i = 0; ok && i < n; ++i) {
        const unsigned char *p = raw + width * i;
        if (code == 1) {
            uint16_t word;
            memcpy(&word, p, sizeof(word));
            out[i] = (int16_t)(s->swap ? __builtin_bswap16(word) : word);
        } else if (code == 3) {
            uint32_t word;
            memcpy(&word, p, sizeof(word));
            out[i] = (int32_t)(s->swap ? __builtin_bswap32(word) : word);
        } else {
            uint64_t word;
            double d;
            memcpy(&word, p, sizeof(word));
            if (s->swap) word = __builtin_bswap64(word);
            memcpy(&d, &word, sizeof(d));
            out[i] = (float)d;
        }
    }
    free(raw);
    return ok;
}

static int decode_other(int fd, const Span *s, uint64_t pos, float *out, size_t n)
{
    if (!reader.parse || !reader.release) return 0;
    char *raw = malloc((size_t)s->size);
    if (!raw || !read_at(fd, raw, (size_t)s->size, pos)) {
        free(raw);
        return 0;
    }
    int ok = 0;
    /* libmseed 2 shares unpack settings and logging state. Hold this lock
       only while using its decoder, never during file I/O or filtering. */
    #pragma omp critical(fdtcc_libmseed)
    {
        FdtccMSRecord *record = NULL;
        int status = reader.parse(raw, s->size, &record, s->size, 1, 0);
        if (status == 0 && record && record->datasamples &&
            record->numsamples == (int64_t)n) {
            void *data = record->datasamples;
            ok = 1;
            switch (record->sampletype) {
            case 'f': memcpy(out, data, n * sizeof(float)); break;
            case 'i':
                for (size_t i = 0; i < n; ++i) out[i] = ((int32_t *)data)[i];
                break;
            case 'd':
                for (size_t i = 0; i < n; ++i) out[i] = (float)((double *)data)[i];
                break;
            default: ok = 0;
            }
        }
        if (record) reader.release(&record);
    }
    free(raw);
    return ok;
}

static size_t bucket(const uint64_t *run, size_t index)
{
    return (((uintptr_t)run >> 4) ^ index) % BUCKETS;
}

static void unlink_entry(Entry *e)
{
    if (e->older) e->older->newer = e->newer;
    else reader.oldest = e->newer;
    if (e->newer) e->newer->older = e->older;
    else reader.newest = e->older;
}

static void mark_used(Entry *e)
{
    e->older = reader.newest;
    e->newer = NULL;
    if (reader.newest) reader.newest->newer = e;
    else reader.oldest = e;
    reader.newest = e;
}

static Entry *lookup(const uint64_t *run, size_t index)
{
    Entry *e = reader.map[bucket(run, index)];
    while (e && (e->run != run || e->index != index)) e = e->next;
    return e;
}

/* Cache entries use the address of an immutable run's offsets array and the
   record number. Aliased channels share that array and therefore the cache. */
static void save_record(const uint64_t *run, size_t index, float *samples, size_t bytes)
{
    ++reader.stats->decodes;
    if (bytes > reader.limit || lookup(run, index)) {
        free(samples);  /* another thread may already have filled this entry */
        return;
    }
    while (reader.bytes + bytes > reader.limit ||
           (!reader.available && reader.used == MAX_RECORDS)) {
        Entry *old = reader.oldest;
        unlink_entry(old);
        Entry **link = &reader.map[bucket(old->run, old->index)];
        while (*link != old) link = &(*link)->next;
        *link = old->next;
        reader.bytes -= old->bytes;
        free(old->samples);
        old->samples = NULL;
        old->next = reader.available;
        reader.available = old;
    }
    Entry *slot = reader.available;
    if (slot) reader.available = slot->next;
    else slot = &reader.entries[reader.used++];
    size_t key = bucket(run, index);
    *slot = (Entry){run, index, bytes, samples, reader.map[key], NULL, NULL};
    reader.map[key] = slot;
    mark_used(slot);
    reader.bytes += bytes;
    if (reader.bytes > reader.stats->peak)
        reader.stats->peak = reader.bytes;
}

static int read_records(const Span *s, int *fd, int64_t first, size_t count, float *out)
{
    size_t lo = 0, hi = s->records;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (s->ends[mid] <= (uint64_t)first) lo = mid + 1;
        else hi = mid;
    }
    for (size_t r = lo; count; ++r) {
        if (r >= s->records) return 0;
        uint64_t start = r ? s->ends[r - 1] : 0;
        size_t n = s->ends[r] - start, skip = (uint64_t)first - start;
        if (skip >= n || n > INT_MAX) return 0;
        size_t take = n - skip < count ? n - skip : count;
        int hit = 0;
        #pragma omp critical(fdtcc_record_cache)
        {
            Entry *e = lookup(s->offsets, r);
            if (e) {
                memcpy(out, e->samples + skip, take * sizeof(float));
                unlink_entry(e);
                mark_used(e);
                ++reader.stats->hits;
                hit = 1;
            }
        }
        if (!hit) {
            if (*fd < 0) *fd = open(s->path, O_RDONLY);
            if (*fd < 0) return 0;
            float *data = malloc(n * sizeof(*data));
            if (!data) return 0;
            uint64_t pos = s->offsets[r];
            int code = s->encoding;
            int ok = (code == 1 || code == 3 || code == 4 || code == 5)
                   ? decode_numeric(*fd, s, pos, data, n)
                   : decode_other(*fd, s, pos, data, n);
            if (!ok) {
                free(data);
                return 0;
            }
            memcpy(out, data + skip, take * sizeof(float));
            #pragma omp critical(fdtcc_record_cache)
            save_record(s->offsets, r, data, n * sizeof(float));
        }
        first += take;
        count -= take;
        out += take;
    }
    return 1;
}

static int read_span(const Span *s, int64_t first, size_t count, float *out)
{
    int fd = s->fd, ok;
    if (s->records) {
        ok = read_records(s, &fd, first, count, out);
    } else {
        if (fd < 0) fd = open(s->path, O_RDONLY);
        ok = fd >= 0 && read_float32(fd, SAC_HEADER + 4 * (uint64_t)first, out, count, s->swap);
    }
    if (s->fd < 0 && fd >= 0) close(fd);
    return ok;
}

float *native_window(const char *name, WaveHeader *header, double begin, double end)
{
    size_t lo = 0, hi = reader.nchannel;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (strcmp(reader.channels[mid].name, name) < 0) lo = mid + 1;
        else hi = mid;
    }
    if (lo == reader.nchannel || strcmp(reader.channels[lo].name, name)) {
        #pragma omp atomic update
        reader.stats->missing++;
        return NULL;
    }
    const Channel *ch = &reader.channels[lo];
    const Span *parts = reader.spans + ch->first;
    int64_t first = llrint((begin - ch->start) * ch->rate);
    int64_t count = llrint((end - begin) * ch->rate);
    if (first < 0 || count < 1 || count > INT_MAX ||
        count > parts[ch->count - 1].end - first) {
        #pragma omp atomic update
        reader.stats->outside++;
        return NULL;
    }
    lo = 0;
    hi = ch->count;
    while (lo < hi) {
        size_t mid = lo + (hi - lo) / 2;
        if (parts[mid].end <= first) lo = mid + 1;
        else hi = mid;
    }
    float *out = fdtcc_alloc_samples((int)count);
    if (!out) {
        fail("Cannot allocate waveform window", name);
        return NULL;
    }
    int64_t stop = first + count;
    for (int64_t at = first; at < stop; ++lo) {
        if (lo == ch->count || parts[lo].first > at) {
            #pragma omp atomic update
            reader.stats->gap++;
            free(out);
            return NULL;
        }
        const Span *s = &parts[lo];
        int64_t right = stop < s->end ? stop : s->end;
        if (!read_span(s, at - s->origin, (size_t)(right - at), out + (at - first))) {
            fail("Cannot read or decode indexed waveform", s->path);
            free(out);
            return NULL;
        }
        at = right;
    }
    #pragma omp atomic update
    reader.stats->reads++;
    header->delta = (float)(1.0 / ch->rate);
    header->npts = (int)count;
    return out;
}
