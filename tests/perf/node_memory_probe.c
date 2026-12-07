/*
 * node_memory_probe measures the rate at which the threads of a computer read and
 * rewrite memory that does not fit their caches, for tests/perf/node_field_table.sh.
 *
 *   node_memory_probe <plane bytes> <planes a thread> <shift> <passes>
 *
 * Each thread first writes a block of its own, <planes a thread> planes of <plane bytes>,
 * so that the pages of the block lie on the NUMA node of the thread. Thread t then works
 * on the block of thread t + <shift>, modulo the number of threads. With a shift of 0 a
 * thread works on memory of its own node. With the threads bound in the order socket,
 * node, cache, core, a shift of the threads of one node gives memory of the next node,
 * and a shift of half the threads gives memory of the other socket.
 *
 * Two rates are printed in GB/s, summed over the threads: read, a sum over the block,
 * and update, each element of the block multiplied in place, which reads and writes it.
 * The bytes of the update are counted once. The binding of the threads is the caller's
 * (OMP_PLACES, OMP_PROC_BIND).
 *
 * One pass over a block is a function that is not inlined. With the loop over the
 * passes around the loop over the block in one function, GCC at -O3 joined two passes of
 * the update into one sweep of the memory, and the rate printed was twice the true one.
 */
#include <omp.h>
#include <stdio.h>
#include <stdlib.h>

__attribute__((noinline)) static double pass_read(const double *work, size_t n)
{
    double sum = 0.0;
    #pragma omp simd reduction(+: sum)
    for (size_t i = 0; i < n; i++) sum += work[i];
    return sum;
}

__attribute__((noinline)) static void pass_update(double *work, size_t n)
{
    #pragma omp simd
    for (size_t i = 0; i < n; i++) work[i] *= 1.0000001;
}

int main(int argc, char **argv)
{
    if (argc != 5) {
        fprintf(stderr, "usage: %s <plane bytes> <planes a thread> <shift> <passes>\n", argv[0]);
        return 2;
    }
    size_t plane = (size_t) atol(argv[1]) / sizeof(double);
    size_t planes = (size_t) atol(argv[2]);
    int shift = atoi(argv[3]);
    int passes = atoi(argv[4]);
    int threads = omp_get_max_threads();
    size_t block = plane * planes;
    double *a = malloc(sizeof(double) * block * (size_t) threads);
    if (a == NULL || block == 0 || passes < 1) {
        fprintf(stderr, "bad arguments, or no memory for %zu bytes\n", sizeof(double) * block * (size_t) threads);
        return 1;
    }

    /* First touch: the block of a thread is written by that thread. */
    #pragma omp parallel
    {
        double *mine = a + block * (size_t) omp_get_thread_num();
        for (size_t i = 0; i < block; i++) mine[i] = 1.0;
    }

    double total = 0.0;
    double t_read = omp_get_wtime();
    #pragma omp parallel reduction(+: total)
    {
        double *work = a + block * (size_t) ((omp_get_thread_num() + shift) % threads);
        for (int pass = 0; pass < passes; pass++) total += pass_read(work, block);
    }
    t_read = omp_get_wtime() - t_read;

    double t_update = omp_get_wtime();
    #pragma omp parallel
    {
        double *work = a + block * (size_t) ((omp_get_thread_num() + shift) % threads);
        for (int pass = 0; pass < passes; pass++) pass_update(work, block);
    }
    t_update = omp_get_wtime() - t_update;

    double gb = 1e-9 * (double) sizeof(double) * (double) block * (double) threads * (double) passes;
    printf("threads %d shift %d plane %zu B planes %zu read %.1f GB/s update %.1f GB/s check %.6e\n",
           threads, shift, plane * sizeof(double), planes, gb / t_read, gb / t_update,
           total / ((double) block * (double) threads * (double) passes));
    free(a);
    return 0;
}
