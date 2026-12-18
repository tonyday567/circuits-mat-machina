/* Probe: how many OS threads does Accelerate's cblas_dgemm actually run on?
 *
 * Accelerate dispatches through libdispatch. The workers are ordinary Mach
 * threads inside the calling process, so proc_pidinfo(PROC_PIDLISTTHREADS)
 * sees them. A sampler pthread polls that count while a long dgemm loop holds
 * the library busy, and reports the distribution of counts observed while
 * busy. Main-thread-only baseline is sampled before the loop.
 *
 * Build: clang -O2 -o probe-threads probe-threads.c -framework Accelerate
 * Run:   ./probe-threads <n> <seconds>
 */
#include <Accelerate/Accelerate.h>
#include <libproc.h>
#include <pthread.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/types.h>
#include <unistd.h>

#define MAXBUF 4096

static volatile int busy = 0;
static pid_t self;
static int observed[MAXBUF];
static int n_observed = 0;

static int thread_count(void)
{
    uint64_t ids[MAXBUF];
    int written = proc_pidinfo(self, PROC_PIDLISTTHREADS, 0, ids, sizeof(ids));
    if (written <= 0)
        return -1;
    return written / (int)sizeof(uint64_t);
}

static void *sampler(void *arg)
{
    (void)arg;
    while (1) {
        int c = thread_count();
        if (busy && c > 0 && n_observed < MAXBUF) {
            observed[n_observed++] = c;
        }
        if (!busy && c > 0)
            observed[n_observed++] = -c; /* baseline sample, negative marker */
        usleep(20000);
        if (!busy)
            continue;
    }
    return NULL;
}

int main(int argc, char **argv)
{
    int n = argc > 1 ? atoi(argv[1]) : 2048;
    double seconds = argc > 2 ? atof(argv[2]) : 5.0;
    self = getpid();

    double *a = malloc(sizeof(double) * (size_t)n * n);
    double *b = malloc(sizeof(double) * (size_t)n * n);
    double *c = malloc(sizeof(double) * (size_t)n * n);
    if (!a || !b || !c) {
        fprintf(stderr, "alloc failed\n");
        return 1;
    }
    for (size_t i = 0; i < (size_t)n * n; i++) {
        a[i] = (double)((i % 7) - 3) / 4.0;
        b[i] = (double)((i % 5) - 2) / 2.0;
    }

    /* warm the library so its pool exists before the baseline is taken */
    cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, a, n, b, n, 0.0, c, n);

    printf("n=%d seconds=%.1f baseline_threads=%d\n", n, seconds, thread_count());
    fflush(stdout);

    /* baseline samples */
    for (int i = 0; i < 20; i++) {
        int cc = thread_count();
        if (n_observed < MAXBUF && cc > 0)
            observed[n_observed++] = -cc;
        usleep(20000);
    }

    pthread_t t;
    pthread_create(&t, NULL, sampler, NULL);

    busy = 1;
    struct timespec t0, t1;
    clock_gettime(CLOCK_MONOTONIC, &t0);
    long calls = 0;
    for (;;) {
        cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasNoTrans, n, n, n, 1.0, a, n, b, n, 0.0, c, n);
        calls++;
        clock_gettime(CLOCK_MONOTONIC, &t1);
        double el = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
        if (el >= seconds)
            break;
    }
    busy = 0;

    double el = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) / 1e9;
    double gflops = (2.0 * n * n * n * (double)calls) / el / 1e9;
    printf("calls=%ld elapsed=%.3f dgemm_gflops=%.2f\n", calls, el, gflops);
    printf("observed_thread_counts:");
    for (int i = 0; i < n_observed; i++)
        printf(" %d", observed[i]);
    printf("\n");
    printf("c[0]=%.3f c[last]=%.3f check=%.3f\n", c[0], c[(size_t)n * n - 1], a[0] * b[0]);
    return 0;
}
