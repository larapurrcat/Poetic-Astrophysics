/* Optional, only for speed. LAL works out a wave overtone by overtone and hands back the sum. measure.py needs the overtones apart, so without this file it asks LAL
   four times. This listens in while LAL adds them up and notes the sum after each one, so that a single call is enough. The waves are LAL's own either way.

   gcc -O2 -shared -fPIC -o split_waves.so split_waves.c
   LD_PRELOAD=$PWD/split_waves.so python measure.py ... */
#define _GNU_SOURCE
#include <complex.h>
#include <dlfcn.h>
#include <link.h>
#include <string.h>

typedef struct { char other[120]; struct { unsigned length; double complex *data; } *data; } series;    /* LAL's COMPLEX16FrequencySeries */
enum { MOST = 8 };
static series *sums[2];                          /* LAL's running sums, plus and cross */
static double complex *notes;                    /* [overtone][plus or cross][note] */
static size_t length;
static int listening, made, taken, overtone, names[MOST];

static int match(struct dl_phdr_info *info, size_t size, void *want) {
    const char **w = want;
    if (strstr(info->dlpi_name, w[0])) w[1] = info->dlpi_name;
    return 0;
}

static void *original(const char *file, const char *function) {
    const char *w[2] = {file, 0};
    dl_iterate_phdr(match, w);
    return dlsym(dlopen(w[1], RTLD_LAZY | RTLD_NOLOAD), function);
}

void listen_start(double complex *buffer, size_t n) { notes = buffer; length = n; made = taken = overtone = 0; listening = 1; }

int listen_stop(int *out) { listening = 0; memcpy(out, names, sizeof names); return taken; }

/* LAL calls this for every overtone except the main one (2, 2) */
int IMRPhenomXHMGenerateFDOneMode(void *wave, void *f, void *pair, unsigned l, unsigned m, void *settings) {
    static int (*f0)(void *, void *, void *, unsigned, unsigned, void *);
    if (!f0) f0 = original("/_lalsimulation", "IMRPhenomXHMGenerateFDOneMode");
    overtone = 10 * l + m;
    return f0(wave, f, pair, l, m, settings);
}

/* The first two series are the sums. After that, LAL makes one for each overtone ... */
void *XLALCreateCOMPLEX16FrequencySeries(const char *name, const void *epoch, double first, double step, const void *unit, size_t n) {
    static void *(*f0)(const char *, const void *, double, double, const void *, size_t);
    if (!f0) f0 = original("/liblal-", "XLALCreateCOMPLEX16FrequencySeries");
    void *s = f0(name, epoch, first, step, unit, n);
    if (listening && made < 2) sums[made++] = s;
    else if (listening && !overtone) overtone = 22;
    return s;
}

/* ... and throws it away as soon as it has been added */
void XLALDestroyCOMPLEX16FrequencySeries(void *s) {
    static void (*f0)(void *);
    if (!f0) f0 = original("/liblal-", "XLALDestroyCOMPLEX16FrequencySeries");
    if (listening && overtone && taken < MOST) {
        for (int i = 0; i < 2; i++) memcpy(notes + (2 * taken + i) * length, sums[i]->data->data, length * sizeof *notes);
        names[taken++] = overtone;
        overtone = 0;
    }
    f0(s);
}
