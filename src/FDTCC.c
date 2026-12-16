/*-----------------Fast double-difference cross-correlation (FDTCC)-----------
                           Min Liu & Miao Zhang
                       m.liu@dal.ca & miao.zhang@dal.ca
                             Dalhouise University         
                                 Nov. 15 2019		

# FDTCC2 revision (2026): Miao Zhang, with assistance from Codex.
# Create dt.cc from daily or event-cut SAC and MiniSEED samples supplied in memory.
#
#  -------|-----------|------------------|------
#             (wb)   pick      (wa)
#
# For P phase CC, if your "wa" is larger than 0.9*(ts-tp), it will be replaced 
# by 0.9*(ts-tp) to make sure you don't include S phase.
# For S phase CC, if your "wb" is larger than 0.5*(ts-tp), it will be replaced
# by 0.5*(ts-tp) to make sure you don't include P phase.
---------------------------------------------------------------------------*/
#include "waveform.h"
#include <math.h>
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#define MAX_STATIONS 120
#define OUTPUT "dt.cc"
#define SAC_BANDPASS "BP"
#define SAC_BUTTERWORTH "BU"

typedef struct event_pair {
    int event1;
    int event2;
    int index[2];

} PAIR;

typedef struct stationinfo {
    float stlo;
    float stla;
    char net[5];
    char sta[8];
    char comp[4];
    float elev;
} STATION;

typedef struct eventinfo {
    char date[10];
    char time[10];
    double sec;
    float evlo;
    float evla;
    float evdp;
    int event;
} EVENT;

typedef struct phases {
    char sta[10];
    char phase[5];
    float time;
} PHASE;

typedef struct phaseinfo {
    int count, capacity;
    PHASE* pa;
} PHASEINF;

typedef struct ttable {
    double gdist;
    double dep;
    double ptime;
    double stime;
    double prayp;
    double srayp;
    double phslow;
    double shslow;
    char pphase[10];
    char sphase[10];
} TTT;

void Transfer_sec(EVENT*, int);

void ddistaz(double, double, double, double, double*);
static double component_snr(const float *wave, float before, float after);
void taper(float*, int, float, float);
void rtrend(float*, int);
static void prepare_bandpass(float *wave, int npts);
void xapiir(float*, int, char*, double, double, int, char*, double, double, double, int);

TTT* TB;
STATION* ST;
PAIR* PO;
EVENT* EVE;
PHASEINF* PIN;

// globe parameters
int NP = 1700000;
int NS = MAX_STATIONS;
int NE = 30000;
int np; // number of event pairs
int ns; // number of stations
int ne; // number of events
int ntb = 100000; // number of lines in ttt
float wb;
float wa;
float wf;
float wbs;
float was;
float wfs;
float delta = 0.01;
float threshold = 0.5;
float trx;
float tdx;
float tdh;
float trh;
float thre_SNR = 1.0;
float thre_shift = 1.5;

typedef struct {
    int id, index;
} EventIndex;

static int compare_ids(const void *a, const void *b)
{
    const EventIndex *left = a, *right = b;
    return (left->id > right->id) - (left->id < right->id);
}

static int event_index(const EventIndex *catalog, int id)
{
    EventIndex key = {id, 0};
    const EventIndex *found = bsearch(&key, catalog, ne, sizeof key, compare_ids);
    return found ? found->index : -1;
}

static int grid_columns, grid_rows;

static int configure_grid(int count)
{
    if (count <= 0 || !isfinite(tdx) || !isfinite(tdh))
        return 0;
    grid_columns = 1;
    while (grid_columns < count && TB[grid_columns].dep == TB[0].dep)
        grid_columns++;
    if (count % grid_columns != 0)
        return 0;
    grid_rows = count / grid_columns;
    for (int i = 0; i < count; i++) {
        double distance = TB[0].gdist + (i % grid_columns) * (double)tdx;
        double depth = TB[0].dep + (i / grid_columns) * (double)tdh;
        if (!isfinite(TB[i].gdist) || !isfinite(TB[i].dep) ||
            fabs(TB[i].gdist - distance) > 0.001 * tdx ||
            fabs(TB[i].dep - depth) > 0.001 * tdh)
            return 0;
    }
    return 1;
}

static int grid_index(double distance, double depth)
{
    /* Some REAL tables start one distance step from zero. Use the first
       node and its travel-time derivative for that near-source interval. */
    double last_distance = TB[grid_columns - 1].gdist;
    double last_depth = TB[(grid_rows - 1) * grid_columns].dep;
    if (!isfinite(distance) || !isfinite(depth) ||
        distance < fmax(0.0, TB[0].gdist - tdx) - 0.001 * tdx ||
        distance > last_distance + 0.001 * tdx ||
        depth < TB[0].dep - 0.001 * tdh || depth > last_depth + 0.001 * tdh) {
        fprintf(stderr, "Outside travel-time grid: distance %.5f degrees, depth %.3f km\n",
                distance, depth);
        exit(EXIT_FAILURE);
    }
    int col = (int)lround(fmax(0.0, (distance - TB[0].gdist) / tdx));
    int row = (int)lround((depth - TB[0].dep) / tdh);
    return row * grid_columns + col;
}

static float *read_arrival(const char *path, double pick, float before, float after,
                           float low, float high, double *snr)
{
    *snr = -1;
    WaveHeader hd;
    float *wave = read_waveform(path, &hd, pick - before - 1, pick + after + 1);
    if (!wave)
        return NULL;
    /* Largest possible sample index is in the full correlation window. */
    int last = (int)(1 / delta) + (int)((before + after) / delta - 0.5);
    if (fabs(hd.delta - delta) > 1e-5 * delta || hd.npts <= last || hd.npts < 2) {
        fprintf(stderr, "Skipping %s: incompatible sample interval or too few samples\n", path);
        free(wave);
        return NULL;
    }
    /* Require finite samples throughout the cut, including the filter padding. */
    for (int i = 0; i < hd.npts; i++) {
        if (!isfinite(wave[i])) {
            free(wave);
            return NULL;
        }
    }
    if (low > 0 && high > 0) {
        prepare_bandpass(wave, hd.npts);
        size_t bytes = sizeof(*wave) * hd.npts;
        float *snr_wave = malloc(bytes);
        if (!snr_wave) {
            perror("Allocating SNR waveform");
            exit(EXIT_FAILURE);
        }
        memcpy(snr_wave, wave, bytes);
        /* The forward-only filter avoids backward ringing in the pre-pick noise. */
        xapiir(snr_wave, hd.npts, SAC_BUTTERWORTH, 0, 0, 2, SAC_BANDPASS, low, high, hd.delta, 1);
        *snr = component_snr(snr_wave, before, after);
        free(snr_wave);
        xapiir(wave, hd.npts, SAC_BUTTERWORTH, 0, 0, 4, SAC_BANDPASS, low, high, hd.delta, 2);
    } else {
        *snr = component_snr(wave, before, after);
    }
    return wave;
}

/* One slot per active event and station. S on Z is read only if a pair needs it. */
enum { P_Z, EAST, NORTH, S_Z, COMPONENTS };
typedef struct {
    float p, s;
    float *wave[COMPONENTS];
    double snr[COMPONENTS];
    int need_z;
} Arrival;

typedef enum {
    ACCEPTED, MISSING, INVALID_SNR, LOW_SNR, BAD_PICKS, ZERO_ENERGY,
    EXCESS_SHIFT, LOW_CC, REASONS
} Decision;

static const char *reason_names[REASONS] = {
    "accepted", "no_shared_coverage", "undefined_snr", "below_snr",
    "invalid_phase_order", "zero_energy", "excess_differential_time", "below_cc"
};

typedef struct {
    Decision decision;
    const char *components;
    double snr1, snr2, cc;
    float dt;
} Measurement;

/* At most MAX_STATIONS station-pairs per block. Each thread formats its
   own text before entering the ordered section, even for large catalogs. */
typedef struct {
    long counts[2][REASONS];
    size_t cc_len, report_len;
    char cc[MAX_STATIONS * (32 + 2 * 80) + 1];
    char report[2 * MAX_STATIONS * 192 + 1];
} OutputBlock;

static long long measurement_count;

long long fdtcc_measurement_count(void)
{
    return measurement_count;
}

static size_t bytes_per_event(int stations, double interval, double p_width, double s_width)
{
    size_t p_samples = (size_t)ceil((p_width + 2) / interval) + 1;
    size_t s_samples = (size_t)ceil((s_width + 2) / interval) + 1;
    return stations * (sizeof(Arrival) + (p_samples + 3 * s_samples) * sizeof(float));
}

static size_t window_budget = 128 * 1024 * 1024;
static int report_measurements = 1;

/* Configure this worker from the validated inputs and estimate its C allocations.
   One complete pair must fit even for unusually large analysis windows. */
size_t fdtcc_configure(size_t budget, int events, int stations, int pairs,
                       int table_rows, size_t picks, double interval,
                       double p_width, double s_width, int details)
{
    window_budget = budget;
    report_measurements = details;
    if (stations > 0 && stations <= MAX_STATIONS) NS = stations;
    if (events > 0 && events <= 30000) NE = events;
    if (table_rows > 0 && table_rows <= 100000) ntb = table_rows;
    if (pairs > 0 && pairs <= 1700000) NP = pairs;
    size_t per_event = bytes_per_event(stations, interval, p_width, s_width);
    size_t slots = budget / per_event;
    if (slots < 2) slots = 2;
    if (slots > (size_t)events) slots = events;
    size_t metadata = events * (sizeof(EVENT) + sizeof(PHASEINF) + 2 * sizeof(int))
                    + pairs * sizeof(PAIR) + stations * sizeof(STATION)
                    + table_rows * sizeof(TTT) + (2 * picks + 16 * events) * sizeof(PHASE);
    size_t scratch = (size_t)omp_get_max_threads() *
        (sizeof(OutputBlock) + sizeof(float) *
         (size_t)ceil((fmax(p_width, s_width) + 2) / interval));
    return slots * per_event + metadata + scratch;
}

static void pick_times(Arrival *arrival, int event, int station)
{
    const STATION *st = &ST[station];
    const EVENT *ev = &EVE[event];
    double distance;
    ddistaz(st->stla, st->stlo, ev->evla, ev->evlo, &distance);
    const TTT *node = &TB[grid_index(distance, ev->evdp)];
    double dx = distance - node->gdist, dz = ev->evdp - node->dep;
    arrival->p = node->ptime + dx * node->prayp + dz * node->phslow;
    arrival->s = node->stime + dx * node->srayp + dz * node->shslow;
    for (int i = 0; i < PIN[event].count; ++i) {
        const PHASE *pick = &PIN[event].pa[i];
        if (strcmp(pick->sta, st->sta) != 0)
            continue;
        if (pick->phase[0] == 'P')
            arrival->p = pick->time;
        else if (pick->phase[0] == 'S')
            arrival->s = pick->time;
    }
}

static void load_component(Arrival *arrival, int event, int station, int component,
                           int event_cut, float low, float high)
{
    const STATION *st = &ST[station];
    const EVENT *ev = &EVE[event];
    char folder[16], path[64];
    if (event_cut)
        snprintf(folder, sizeof folder, "%d", ev->event);
    else
        snprintf(folder, sizeof folder, "%s", ev->date);
    snprintf(path, sizeof path, "waves/%s/%s.%s.%.2s%c", folder, st->net, st->sta,
             st->comp, "ZENZ"[component]);
    int is_p = component == P_Z;
    double pick = (event_cut ? 0.0 : ev->sec) + (is_p ? arrival->p : arrival->s);
    arrival->wave[component] = read_arrival(path, pick, is_p ? wb : wbs, is_p ? wa : was,
                                            low, high, &arrival->snr[component]);
}

static int shared_horizontal(const Arrival *a, const Arrival *b)
{
    return (a->wave[EAST] && b->wave[EAST]) || (a->wave[NORTH] && b->wave[NORTH]);
}

/* Accumulate independent lags side by side so SIMD needs no reassociation
   of a dot product. For negative lags the right trace is the shifted one.
   The common prefix is safe to read across all lanes, even for a partial
   final group. Each lag then consumes its own remaining samples in order. */
enum { LAG_GROUP = 16 };

static inline void lag_sums(const float *shifted, const float *fixed, int length,
                            int lanes, double norm, double *sums)
{
    double dot[LAG_GROUP] = {0};
    int common = length - (LAG_GROUP - 1);
    if (common < 0 || lanes == 1)
        common = 0;
#if (defined(__clang__) && __clang_major__ >= 8) || (defined(__GNUC__) && __GNUC__ >= 9)
    /* Two adjacent lags per vector. memcpy permits unaligned loads from
       the existing float arrays without violating C aliasing rules. */
    typedef float FloatPair __attribute__((vector_size(8)));
    typedef double DoublePair __attribute__((vector_size(16)));
    DoublePair acc[LAG_GROUP / 2] = {0};
    for (int t = 0; t < common; ++t) {
        double sample = fixed[t];
        for (int k = 0; k < LAG_GROUP / 2; ++k) {
            FloatPair values;
            memcpy(&values, shifted + t + 2 * k, sizeof values);
            acc[k] += __builtin_convertvector(values, DoublePair) * sample;
        }
    }
    memcpy(dot, acc, sizeof acc);
#else
    for (int t = 0; t < common; ++t) {
        double sample = fixed[t];
        #pragma omp simd
        for (int k = 0; k < LAG_GROUP; ++k)
            dot[k] += (double)shifted[t + k] * sample;
    }
#endif
    for (int k = 0; k < lanes; ++k) {
        for (int t = common; t < length - k; ++t)
            dot[k] += (double)shifted[t + k] * fixed[t];
        sums[k] += dot[k] / norm;
    }
}

/* Both phases use full-window normalization and a signed dot product at
   each lag. Combine horizontal correlations before taking the magnitude. */
static Measurement measure(const Arrival *a, const Arrival *b, int phase_s)
{
    Measurement result = {.decision = MISSING};
    int components[2], count = 0;
    if (!phase_s) {
        if (!a->wave[P_Z] || !b->wave[P_Z])
            return result;
        components[count++] = P_Z;
    } else {
        if (a->wave[EAST] && b->wave[EAST])
            components[count++] = EAST;
        if (a->wave[NORTH] && b->wave[NORTH])
            components[count++] = NORTH;
        if (!count && a->wave[S_Z] && b->wave[S_Z])
            components[count++] = S_Z;
        if (!count)
            return result;
    }
    static const char *names[] = {"Z", "E", "N", "Z"};
    result.components = count == 2 ? "EN" : names[components[0]];
    for (int c = 0; c < count; ++c) {
        int channel = components[c];
        if (a->snr[channel] < 0 || b->snr[channel] < 0) {
            result.decision = INVALID_SNR;
            return result;
        }
        result.snr1 += a->snr[channel];
        result.snr2 += b->snr[channel];
    }
    result.snr1 /= count;
    result.snr2 /= count;
    if ((float)result.snr1 <= thre_SNR || (float)result.snr2 <= thre_SNR) {
        result.decision = LOW_SNR;
        return result;
    }
    float separation = a->s - a->p;
    if (separation <= 0) {
        result.decision = BAD_PICKS;
        return result;
    }
    float before = phase_s ? wbs : wb, after = phase_s ? was : wa;
    float shift = phase_s ? wfs : wf;
    int first = (int)(1 / delta);
    if (phase_s && before > 0.5 * separation) {
        first += (int)((before - 0.5 * separation) / delta - 0.5);
        before = 0.5 * separation;
    }
    if (!phase_s && after > 0.9 * separation)
        after = 0.9 * separation;
    if (shift > 0.5 * (before + after))
        shift = 0.5 * (before + after);
    int limit = (int)(shift / delta);
    int last = (int)((before + after) / delta - 0.5);
    const float *left[2], *right[2];
    double norm[2];
    for (int c = 0; c < count; ++c) {
        left[c] = a->wave[components[c]] + first;
        right[c] = b->wave[components[c]] + first;
        double aa = 0, bb = 0;
        for (int t = 0; t <= last; ++t) {
            aa += (double)left[c][t] * left[c][t];
            bb += (double)right[c][t] * right[c][t];
        }
        if (aa == 0 || bb == 0) {
            result.decision = ZERO_ENERGY;
            return result;
        }
        norm[c] = sqrt(aa) * sqrt(bb);
    }
    float best_shift = 0;
    for (int lag = -limit; lag <= limit; ) {
        int lanes = lag < 0 ? -lag : limit - lag + 1;
        if (lanes > LAG_GROUP) lanes = LAG_GROUP;
        int offset = lag < 0 ? -lag - lanes + 1 : lag;
        double sums[LAG_GROUP] = {0};
        for (int c = 0; c < count; ++c) {
            const float *shifted = lag < 0 ? right[c] : left[c];
            const float *fixed = lag < 0 ? left[c] : right[c];
            lag_sums(shifted + offset, fixed, last + 1 - offset, lanes, norm[c], sums);
        }
        /* Compare in ascending signed lag order to preserve ties. */
        for (int k = 0; k < lanes; ++k) {
            double cc = fabs(sums[lag < 0 ? lanes - 1 - k : k] / count);
            if (cc > result.cc) {
                result.cc = cc;
                best_shift = (lag + k + limit) * delta - limit * delta;
            }
        }
        lag += lanes;
    }
    result.dt = (phase_s ? a->s - b->s : a->p - b->p) + best_shift;
    if (fabs(result.dt) > thre_shift)
        result.decision = EXCESS_SHIFT;
    else if (result.cc <= 0 || result.cc < threshold)
        result.decision = LOW_CC;
    else
        result.decision = ACCEPTED;
    return result;
}

typedef struct {
    FILE *cc, *report;
    long counts[2][REASONS];
    int failed;
} Output;

static int valid_measurement(const Measurement *row)
{
    if (!isfinite(row->dt) || !isfinite(row->cc) ||
        !isfinite(row->snr1) || !isfinite(row->snr2))
        return 0;
    /* Match validation of the printed coefficient. Only the boundaries
       need rounding, e.g. a positive correlation may print as 0.00. */
    if (row->cc < 0.01 || row->cc > 1.0) {
        char text[32];
        int n = snprintf(text, sizeof text, "%.2f", row->cc);
        if (n < 0 || (size_t)n >= sizeof text) return 0;
        double printed = strtod(text, NULL);
        return printed > 0 && printed <= 1;
    }
    return 1;
}

static int format_block(OutputBlock *block, const Arrival *arrivals, const int *slot,
                        int first, int stop)
{
    memset(block->counts, 0, sizeof block->counts);
    block->cc_len = block->report_len = 0;
    for (int i = first; i < stop; ++i) {
        const PAIR *pair = &PO[i];
        const Arrival *a = arrivals + slot[pair->index[0]] * ns;
        const Arrival *b = arrivals + slot[pair->index[1]] * ns;
        size_t room = sizeof block->cc - block->cc_len;
        int n = snprintf(block->cc + block->cc_len, room, "#\t%d\t%d\t0\n",
                         pair->event1, pair->event2);
        if (n < 0 || (size_t)n >= room) return 0;
        block->cc_len += n;
        for (int j = 0; j < 2 * ns; ++j) {
            int phase = j % 2, station = j / 2;
            Measurement row = measure(&a[station], &b[station], phase);
            block->counts[phase][row.decision]++;
            if (row.decision != ACCEPTED)
                continue;
            if (!valid_measurement(&row)) {
                fprintf(stderr, "Invalid kernel output for pair %d %d at %s %c\n",
                        pair->event1, pair->event2, ST[station].sta, "PS"[phase]);
                return 0;
            }
            const char *name = ST[station].sta;
            char label = "PS"[phase];
            room = sizeof block->cc - block->cc_len;
            n = snprintf(block->cc + block->cc_len, room, "%5s %10.4f %10.2lf %3c\n",
                         name, row.dt, row.cc, label);
            if (n < 0 || (size_t)n >= room) return 0;
            block->cc_len += n;
            if (!report_measurements)
                continue;
            /* Station codes are restricted to letters, digits and underscores. */
            room = sizeof block->report - block->report_len;
            n = snprintf(block->report + block->report_len, room,
                    "%s{\"event1\":%d,\"event2\":%d,\"station\":\"%s\",\"phase\":\"%c\","
                    "\"components\":\"%s\",\"snr1\":%.10g,\"snr2\":%.10g}",
                    block->report_len ? ",\n" : "", pair->event1, pair->event2,
                    name, label, row.components, row.snr1, row.snr2);
            if (n < 0 || (size_t)n >= room) return 0;
            block->report_len += n;
        }
    }
    return 1;
}

static int write_block(Output *output, const OutputBlock *block)
{
    if (fwrite(block->cc, 1, block->cc_len, output->cc) != block->cc_len)
        return 0;
    if (block->report_len) {
        if ((output->counts[0][ACCEPTED] || output->counts[1][ACCEPTED]) &&
            fputs(",\n", output->report) == EOF)
            return 0;
        if (fwrite(block->report, 1, block->report_len, output->report) != block->report_len)
            return 0;
    }
    for (int phase = 0; phase < 2; ++phase)
        for (int i = 0; i < REASONS; ++i)
            output->counts[phase][i] += block->counts[phase][i];
    return 1;
}

static void process_batch(Output *output, Arrival *arrivals, const int *events,
                          const int *slot, int count, int first, int stop,
                          int event_cut, float low, float high)
{
    int size = count * ns;
    #pragma omp parallel for
    for (int i = 0; i < size; ++i) {
        int event = events[i / ns], station = i % ns;
        pick_times(&arrivals[i], event, station);
        for (int c = P_Z; c <= NORTH; ++c)
            load_component(&arrivals[i], event, station, c, event_cut, low, high);
    }
    for (int i = first; i < stop; ++i) {
        Arrival *a = arrivals + slot[PO[i].index[0]] * ns;
        Arrival *b = arrivals + slot[PO[i].index[1]] * ns;
        for (int j = 0; j < ns; ++j) {
            if (!shared_horizontal(&a[j], &b[j]))
                a[j].need_z = b[j].need_z = 1;
        }
    }
    #pragma omp parallel for
    for (int i = 0; i < size; ++i) {
        if (arrivals[i].need_z)
            load_component(&arrivals[i], events[i / ns], i % ns, S_Z, event_cut, low, high);
    }
    /* Small batches still distribute pairs among threads. Only the final
       writes and reduction of counters need to follow dt.ct order. */
    int block_size = (stop - first) / omp_get_max_threads() / 4;
    if (block_size < 1) block_size = 1;
    if (block_size > MAX_STATIONS / ns) block_size = MAX_STATIONS / ns;
    #pragma omp parallel
    {
        OutputBlock *block = malloc(sizeof *block);
        #pragma omp for ordered schedule(dynamic, 1)
        for (int i = first; i < stop; i += block_size) {
            int end = i + block_size < stop ? i + block_size : stop;
            int ready = block && format_block(block, arrivals, slot, i, end);
            #pragma omp ordered
            {
                if (!ready || (!output->failed && !write_block(output, block)))
                    output->failed = 1;
            }
        }
        free(block);
    }
    for (int i = 0; i < size; ++i)
        for (int c = 0; c < COMPONENTS; ++c)
            free(arrivals[i].wave[c]);
}

static int correlate_pairs(int event_cut, float low, float high)
{
    size_t per_event = bytes_per_event(ns, delta, wb + wa, wbs + was);
    size_t capacity = window_budget / per_event;
    if (capacity < 2) capacity = 2;
    if (capacity > (size_t)ne) capacity = ne;
    int *events = malloc(capacity * sizeof *events);
    int *slot = malloc(ne * sizeof *slot);
    Output output = {.cc = fopen(OUTPUT, "w"), .report = fopen("dt.cc.json", "w")};
    int success = 0;
    if (!slot || !events || !output.cc || !output.report) {
        perror("Preparing FDTCC batch");
        goto done;
    }
    for (int i = 0; i < ne; ++i)
        slot[i] = -1;
    fputc('{', output.report);
    if (report_measurements)
        fputs("\"measurements\":[\n", output.report);
    int batches = 0;
    for (int first = 0; first < np; ) {
        int stop = first, count = 0;
        while (stop < np) {
            int a = PO[stop].index[0], b = PO[stop].index[1];
            if ((size_t)(count + (slot[a] < 0) + (slot[b] < 0)) > capacity)
                break;
            for (int side = 0; side < 2; ++side) {
                int event = PO[stop].index[side];
                if (slot[event] < 0) {
                    slot[event] = count;
                    events[count++] = event;
                }
            }
            ++stop;
        }
        Arrival *arrivals = calloc((size_t)count * ns, sizeof *arrivals);
        if (!arrivals) {
            perror("Allocating FDTCC arrival windows");
            goto done;
        }
        process_batch(&output, arrivals, events, slot, count, first, stop, event_cut, low, high);
        free(arrivals);
        for (int i = 0; i < count; ++i)
            slot[events[i]] = -1;
        first = stop;
        ++batches;
        if (output.failed || ferror(output.cc) || ferror(output.report))
            goto done;
    }
    if (report_measurements)
        fputs("],", output.report);
    fprintf(output.report, "\"batches\":%d,\"rejections\":{", batches);
    for (int phase = 0; phase < 2; ++phase) {
        fprintf(output.report, "%s\"%c\":{", phase ? "," : "", "PS"[phase]);
        for (int i = 1; i < REASONS; ++i)
            fprintf(output.report, "%s\"%s\":%ld", i > 1 ? "," : "", reason_names[i],
                    output.counts[phase][i]);
        fputc('}', output.report);
    }
    fputs("}}", output.report);
    success = !ferror(output.cc) && !ferror(output.report);
done:
    if (output.cc && fclose(output.cc)) success = 0;
    if (output.report && fclose(output.report)) success = 0;
    free(events);
    free(slot);
    if (!success)
        fprintf(stderr, "Cannot complete FDTCC output\n");
    else
        measurement_count = output.counts[0][ACCEPTED] + output.counts[1][ACCEPTED];
    return success ? EXIT_SUCCESS : EXIT_FAILURE;
}

int fdtcc_main(int argc, char** argv)
{
    measurement_count = 0;
    FILE *fp1;
    int i, error = 0;
    float low = -1, high = -1;
    char lines[500], flag[10];
    char staDir[100], tttDir[100], eveDir[100], dctDir[100],
        paDir[100];
    float jk, jk1, jk2, jk3;
    int ID_event;
    int k = 0;
    int f = -3;
    int ife = 0, ifd = 0, ifp = 0;
    extern int np, ne, ns, ntb;
    extern float threshold, delta, trx, tdx, trh, tdh, wa, wb, wf, was, wbs, wfs;

    // read parametets
    for (i = 1; !error && i < argc; i++) {
        if (argv[i][0] == '-') {
            switch (argv[i][1]) {
            case 'C':
                error = sscanf(&argv[i][2], "%d/%d/%d", &ife, &ifd, &ifp) != 3;
                break;
            case 'W':
                sscanf(&argv[i][2], "%f/%f/%f/%f/%f/%f", &wb, &wa, &wf, &wbs, &was,
                    &wfs);
                break;
            case 'D':
                sscanf(&argv[i][2], "%f/%f/%f/%f", &delta, &threshold, &thre_SNR,
                    &thre_shift);
                break;
            case 'G':
                sscanf(&argv[i][2], "%f/%f/%f/%f", &trx, &trh, &tdx, &tdh);
                break;
            case 'B':
                sscanf(&argv[i][2], "%f/%f", &low, &high);
                break;
            case 'F':
                sscanf(&argv[i][2], "%d", &f);
                break;
            default:
                error = 1;
                break;
            }
        }
    }

    if (argc < 10 || (ife && argc < 11) || (ifd && argc < 12) ||
        (ifp && argc < 13) || error || !(delta > 0) || !isfinite(delta) ||
        !(tdx > 0) || !(tdh > 0) || !(wb >= 0 && wa >= 0 && wbs >= 0 && was >= 0 && wf >= 0 && wfs >= 0)) {
        fprintf(stderr, "Usage:  Fast double-difference cross-correlation (FDTCC) \n");
        fprintf(stderr, "        Create the dt.cc file for hypoDD, tomoDD, Growclust, etc.");
        fprintf(stderr, "(Authors: Min Liu & Miao Zhang)\n");
        fprintf(stderr,
            "	FDTCC -C(ife/ifd/ifp) -W(wb/wa/wf/wbs/was/wfs) "
            "-D(delta/threshold/thre_SNR/thre_shift)\n"
            "        -G(trx/trh/tdx/tdh) -B(low/high) -F(f)\n");
        fprintf(stderr, "                   "
                        "-------------------explanation------------------\n");
        fprintf(stderr, "	-C: specify the path of event.sel, dt.ct and "
                        "phase.dat (1: yes, 0: default names)\n");
        fprintf(stderr, "	-W: waveform window length before and after "
                        "picks and their maximum shift length\n");
        fprintf(stderr, "	-D: sampling interval, CC threshold, SNR threshold, max arrival time diff of the pick pair\n");
        fprintf(stderr, "	-G: ranges and grids in horizontal direction and depth (in traveltime table)\n");
        fprintf(stderr, "	-F: waveform layout (0: continuous data; 1: event segments)\n");
        fprintf(stderr, "	-B: waveform bandpass filtering (e.g., 2/8; "
                        "-1/-1: no filter applied).\n");
        fprintf(stderr, "        Place binary SAC or MiniSEED 2 files in YYYYMMDD or event-ID folders.\n");
        exit(-1);
    }
    strcpy(staDir, argv[7]);
    strcpy(tttDir, argv[8]);
    if (ife == 1)
        strcpy(eveDir, argv[10]);
    else
        strcpy(eveDir, "./event.sel");
    if (ifd == 1)
        strcpy(dctDir, argv[11]);
    else
        strcpy(dctDir, "./dt.ct");
    if (ifp == 1)
        strcpy(paDir, argv[12]);
    else
        strcpy(paDir, "./phase.dat");
    // read observed event pairs (dt.ct)
    int capacity = 0;
    PO = NULL;
    if ((fp1 = fopen(dctDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open dt.ct\n");
        exit(-1);
    }
    k = 0;
    while (fgets(lines, sizeof lines, fp1) != NULL) {
        if (sscanf(lines, "%9s", flag) != 1)
            continue;
        if (strcmp(flag, "#") == 0) {
            if (k == capacity && k < NP) {
                capacity = capacity ? capacity * 2 : 128;
                if (capacity > NP) capacity = NP;
                PAIR *pairs = realloc(PO, (size_t)capacity * sizeof *pairs);
                if (!pairs) {
                    perror("Allocating FDTCC event pairs");
                    fclose(fp1);
                    free(PO);
                    return EXIT_FAILURE;
                }
                PO = pairs;
            }
            if (k >= NP || sscanf(lines, "%*s %d %d", &PO[k].event1, &PO[k].event2) != 2) {
                fprintf(stderr, "Invalid or excess pair in dt.ct\n");
                return EXIT_FAILURE;
            }
            k++;
        } else {
            /* Pair headers select the events. Observed times come from phase.dat. */
            char station[10], phase[5];
            float arrival1, arrival2, weight;
            if (k == 0 || sscanf(lines, "%9s %f %f %f %4s", station, &arrival1,
                                 &arrival2, &weight, phase) != 5) {
                fprintf(stderr, "Invalid observation in dt.ct\n");
                return EXIT_FAILURE;
            }
        }
    }
    fclose(fp1);
    np = k;
    printf("	FDTCC reads %d event-pairs\n", np);
    // read stations (REAL format)
    if ((fp1 = fopen(staDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open stations\n");
        exit(-1);
    }
    ST = (STATION*)malloc(sizeof(STATION) * NS);
    if (!ST) {
        perror("Allocating stations");
        return EXIT_FAILURE;
    }
    k = 0;
    while (fgets(lines, 100, fp1) != NULL) {
        if (k >= NS || sscanf(lines, "%f %f %4s %7s %3s %f", &ST[k].stlo, &ST[k].stla, ST[k].net,
            ST[k].sta, ST[k].comp, &ST[k].elev) != 6) {
            fprintf(stderr, "Invalid or excess station in station file\n");
            return EXIT_FAILURE;
        }
        k++;
    }
    ns = k;
    fclose(fp1);
    printf("	FDTCC reads %d stations\n", k);
    // read event information (event.sel)
    if ((fp1 = fopen(eveDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open event.sel\n");
        exit(-1);
    }
    EVE = (EVENT*)malloc(sizeof(EVENT) * NE);
    if (!EVE) {
        perror("Allocating events");
        return EXIT_FAILURE;
    }

    k = 0;
    while (fgets(lines, 100, fp1) != NULL) {
        if (k >= NE || sscanf(lines, "%9s %9s %f %f %f %f %f %f %f %d", EVE[k].date, EVE[k].time,
            &EVE[k].evla, &EVE[k].evlo, &EVE[k].evdp, &jk, &jk1, &jk2, &jk3,
            &EVE[k].event) != 10) {
            fprintf(stderr, "Invalid or excess event in catalog\n");
            return EXIT_FAILURE;
        }
        if (EVE[k].evdp > trh) {
            fprintf(stderr, "event out of the travel-time table, please update it\n");
            fprintf(stderr,
                "	maximum distance and depth are %f and %f, respectively\n", trx,
                trh);
            exit(-1);
        }
        k++;
    }
    ne = k;
    printf("	FDTCC reads %d events\n", k);
    Transfer_sec(EVE, ne);
    fclose(fp1);
    fp1 = NULL;
    EventIndex *catalog = calloc(ne, sizeof *catalog);
    PIN = calloc(ne, sizeof *PIN);
    if (ne && (!catalog || !PIN))
        goto catalog_error;
    for (i = 0; i < ne; i++)
        catalog[i] = (EventIndex){EVE[i].event, i};
    qsort(catalog, ne, sizeof *catalog, compare_ids);
    for (i = 1; i < ne; i++) {
        if (catalog[i].id == catalog[i - 1].id) {
            fprintf(stderr, "Duplicate catalog event ID %d\n", catalog[i].id);
            goto catalog_error;
        }
    }
    for (i = 0; i < np; i++) {
        PO[i].index[0] = event_index(catalog, PO[i].event1);
        PO[i].index[1] = event_index(catalog, PO[i].event2);
        if (PO[i].index[0] < 0 || PO[i].index[1] < 0) {
            fprintf(stderr, "Pair %d %d refers to an event missing from event.sel\n",
                    PO[i].event1, PO[i].event2);
            goto catalog_error;
        }
    }
    fp1 = fopen(paDir, "r");
    if (!fp1) {
        perror(paDir);
        goto catalog_error;
    }
    int index = -1;
    while (fgets(lines, sizeof lines, fp1)) {
        if (sscanf(lines, "%9s", flag) != 1)
            continue;
        if (strcmp(flag, "#") == 0) {
            if (sscanf(lines, "%*s %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %*f %d", &ID_event) != 1) {
                fprintf(stderr, "Invalid phase header in %s\n", paDir);
                goto catalog_error;
            }
            index = event_index(catalog, ID_event);
        } else if (index >= 0) {
            PHASEINF *picks = &PIN[index];
            if (picks->count == picks->capacity) {
                int capacity = picks->capacity ? 2 * picks->capacity : 16;
                PHASE *items = realloc(picks->pa, capacity * sizeof *items);
                if (!items)
                    goto catalog_error;
                picks->pa = items;
                picks->capacity = capacity;
            }
            PHASE *pick = &picks->pa[picks->count];
            if (sscanf(lines, "%9s %f %*f %4s", pick->sta, &pick->time, pick->phase) != 3) {
                fprintf(stderr, "Invalid pick for event %d\n", ID_event);
                goto catalog_error;
            }
            picks->count++;
        }
    }
    fclose(fp1);
    free(catalog);
    // read tt table (REAL format)
    if ((fp1 = fopen(tttDir, "r")) == NULL) {
        fprintf(stderr, "Unable to open tttDir\n");
        exit(-1);
    }
    TB = (TTT*)malloc(sizeof(TTT) * ntb);
    if (!TB) {
        perror("Allocating travel times");
        return EXIT_FAILURE;
    }
    k = 0;
    while (fgets(lines, 300, fp1) != NULL) {
        if (k >= ntb || sscanf(lines, "%lf %lf %lf %lf %lf %lf %lf %lf %9s %9s", &TB[k].gdist,
            &TB[k].dep, &TB[k].ptime, &TB[k].stime, &TB[k].prayp, &TB[k].srayp,
            &TB[k].phslow, &TB[k].shslow, TB[k].pphase, TB[k].sphase) != 10) {
            fprintf(stderr, "Invalid or excess travel-time table row\n");
            return EXIT_FAILURE;
        }
        if (!isfinite(TB[k].ptime) || !isfinite(TB[k].stime) ||
            !isfinite(TB[k].prayp) || !isfinite(TB[k].srayp) ||
            !isfinite(TB[k].phslow) || !isfinite(TB[k].shslow)) {
            fprintf(stderr, "Nonfinite travel-time table value\n");
            return EXIT_FAILURE;
        }
        k++;
    }
    fclose(fp1);
    if (!configure_grid(k)) {
        fprintf(stderr, "Invalid travel-time grid or spacing does not match -G\n");
        return EXIT_FAILURE;
    }
    printf("	FDTCC reads %d travel-times\n", k);

    int status = correlate_pairs(f, low, high);
    free(PO);
    free(ST);
    free(EVE);
    free(TB);
    for (i = 0; i < ne; i++)
        free(PIN[i].pa);
    free(PIN);
    return status;

catalog_error:
    if (fp1)
        fclose(fp1);
    free(catalog);
    if (PIN) {
        for (i = 0; i < ne; i++)
            free(PIN[i].pa);
        free(PIN);
    }
    free(EVE);
    free(PO);
    free(ST);
    return EXIT_FAILURE;
}

// transfer hms to sec
void Transfer_sec(EVENT* EVE, int ne)
{
    int i;
    int h, m, s, ms;
    for (i = 0; i < ne; i++) {
        switch (strlen(EVE[i].time)) {
        case 1:
            sscanf(EVE[i].time, "%1d", &ms);
            EVE[i].sec = ((double)((ms))) / 100.0;
            break;
        case 2:
            sscanf(EVE[i].time, "%2d", &ms);
            EVE[i].sec = ((double)(ms)) / 100.0;
            break;
        case 3:
            sscanf(EVE[i].time, "%1d%2d", &s, &ms);
            EVE[i].sec = ((double)((s)*100 + ms)) / 100.0;
            break;
        case 4:
            sscanf(EVE[i].time, "%2d%2d", &s, &ms);
            EVE[i].sec = ((double)((s)*100 + ms)) / 100;
            break;
        case 5:
            sscanf(EVE[i].time, "%1d%2d%2d", &m, &s, &ms);
            EVE[i].sec = ((double)((m * 60 + s) * 100 + ms)) / 100;
            break;
        case 6:
            sscanf(EVE[i].time, "%2d%2d%2d", &m, &s, &ms);
            EVE[i].sec = ((double)((m * 60 + s) * 100 + ms)) / 100;
            break;
        case 7:
            sscanf(EVE[i].time, "%1d%2d%2d%2d", &h, &m, &s, &ms);
            EVE[i].sec = ((double)((h * 3600 + m * 60 + s) * 100 + ms)) / 100;
            break;
        case 8:
            sscanf(EVE[i].time, "%2d%2d%2d%2d", &h, &m, &s, &ms);
            EVE[i].sec = ((double)((h * 3600 + m * 60 + s) * 100 + ms)) / 100;
            break;
        default:
            printf("Wrong time point\n");
            break;
        }
    }
}

/* * Modified by M. Zhang
c Subroutine to calculate the Great Circle Arc distance
c    between two sets of geographic coordinates
c
c Given:  stalat => Latitude of first point (+N, -S) in degrees
c         stalon => Longitude of first point (+E, -W) in degrees
c         evtlat => Latitude of second point
c         evtlon => Longitude of second point
c
c Returns:  delta => Great Circle Arc distance in degrees
c           az    => Azimuth from pt. 1 to pt. 2 in degrees
c           baz   => Back Azimuth from pt. 2 to pt. 1 in degrees
c
c If you are calculating station-epicenter pairs, pt. 1 is the station
c
c Equations take from Bullen, pages 154, 155
c
c T. Owens, September 19, 1991
c           Sept. 25 -- fixed az and baz calculations
c
  P. Crotwell, Setember 27, 1994
            Converted to c to fix annoying problem of fortran giving wrong
               answers if the input doesn't contain a decimal point.
*/
void ddistaz(double stalat, double stalon, double evtlat, double evtlon,
    double* delta)
{
    // double stalat, stalon, evtlat, evtlon;
    // double delta, az, baz;
    double scolat, slon, ecolat, elon;
    double a, b, c, d, e, aa, bb, cc, dd, ee, g, gg, h, hh, k, kk;
    double rhs1, rhs2, sph, rad, del, daz, az, dbaz, pi, piby2;
    /*
     stalat = atof(argv[1]);
     stalon = atof(argv[2]);
     evtlat = atof(argv[3]);
     evtlon = atof(argv[4]);
  */
    pi = 3.141592654;
    piby2 = pi / 2.0;
    rad = 2. * pi / 360.0;
    sph = 1.0 / 298.257;

    scolat = piby2 - atan((1. - sph) * (1. - sph) * tan(stalat * rad));
    ecolat = piby2 - atan((1. - sph) * (1. - sph) * tan(evtlat * rad));
    slon = stalon * rad;
    elon = evtlon * rad;
    a = sin(scolat) * cos(slon);
    b = sin(scolat) * sin(slon);
    c = cos(scolat);
    d = sin(slon);
    e = -cos(slon);
    g = -c * e;
    h = c * d;
    k = -sin(scolat);
    aa = sin(ecolat) * cos(elon);
    bb = sin(ecolat) * sin(elon);
    cc = cos(ecolat);
    dd = sin(elon);
    ee = -cos(elon);
    gg = -cc * ee;
    hh = cc * dd;
    kk = -sin(ecolat);
    del = acos(fmax(-1.0, fmin(1.0, a * aa + b * bb + c * cc)));
    *delta = del / rad; // delta
}

/* Negative means undefined and always rejects the selected arrival. */
static double component_snr(const float *wave, float before, float after)
{
    int signal_count = (int)(after / delta - 0.5);
    int noise_count = (int)(before / delta - 0.5);
    if (!wave || signal_count <= 0 || noise_count <= 0)
        return -1;
    wave += (int)(1 / delta);
    double noise = 0, signal = 0;
    for (int j = 0; j < noise_count; j++)
        noise += (double)wave[j] * wave[j];
    wave += noise_count;
    for (int j = 0; j < signal_count; j++)
        signal += (double)wave[j] * wave[j];
    if (noise == 0 || !isfinite(noise) || !isfinite(signal))
        return -1;
    return (signal / signal_count) / (noise / noise_count);
}

//hanning taper before bandpass filter
void taper(float* yarray, int nlen, float start, float end)
{
    float ang, cs;
    int m1, m2, m3, m4, m5;
    int i, j, k, xi;

    m1 = (int)(nlen * start + 0.5);
    m2 = m1 + 1;

    m3 = (int)(nlen * end + 0.5);
    if (m1 <= 0 || m3 <= 0)
        return;
    ang = 3.1415926 / (float)(m1);

    for (i = 0; i <= m1; i++) {
        xi = i;
        cs = (1 - cos(xi * ang)) / 2.0;
        yarray[i] = yarray[i] * cs;
    }

    m5 = nlen - m3 - 1;
    m4 = m5 + 1;
    ang = 3.1415926 / (float)(m3);

    for (k = m2; k <= m5; k++) {
        yarray[k] = yarray[k];
    }
    for (j = m4; j < nlen; j++) {
        xi = j + 1 - nlen;
        cs = (1 - cos(xi * ang)) / 2.0;
        yarray[j] = yarray[j] * cs;
    }
}

/* remove trend a*i + b */
void rtrend(float* y, int n)
{
    int i;
    double a, b, a11, a12, a22, y1, y2;
    y1 = y2 = 0.;
    for (i = 0; i < n; i++) {
        y1 += i * y[i];
        y2 += y[i];
    }
    a12 = 0.5 * n * (n - 1);
    a11 = a12 * (2 * n - 1) / 3.;
    a22 = n;
    b = a11 * a22 - a12 * a12;
    a = (a22 * y1 - a12 * y2) / b;
    b = (a11 * y2 - a12 * y1) / b;
    for (i = 0; i < n; i++) {
        y[i] = y[i] - a * i - b;
    }
}

/* Apply the same mean removal, detrend and taper to both filter inputs. */
static void prepare_bandpass(float *wave, int npts)
{
    float sum = 0.0;
    for (int j = 0; j < npts; j++)
        sum += wave[j];
    for (int j = 0; j < npts; j++)
        wave[j] -= sum / npts;
    rtrend(wave, npts);
    float fraction = npts < 20000 ? 0.01f : 0.0001f;
    taper(wave, npts, fraction, fraction);
}
