// Simple STREAM-style triad to measure sustained memory bandwidth of YOUR machine.
// The number feeds the performance model in 04_Baseline_Performance.
// Build: g++ -O2 stream_triad.cpp -o stream_triad      Run: ./stream_triad
#include <chrono>
#include <cstdio>
#include <vector>
int main() {
    const size_t N = 40'000'000;            // 3 arrays x 320 MB -> far larger than any cache
    std::vector<double> a(N, 1.0), b(N, 2.0), c(N, 0.0);
    double best = 1e30;
    for (int r = 0; r < 5; ++r) {
        auto t0 = std::chrono::steady_clock::now();
        for (size_t i = 0; i < N; ++i) c[i] = a[i] + 3.0 * b[i];
        double t = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        if (t < best) best = t;
        a[r] = c[N - 1 - r];                // keep the compiler honest
    }
    // triad moves 3 x 8 bytes per element (+8 for write-allocate on most CPUs)
    printf("best time %.4f s   bandwidth %.2f GB/s (24 B/elem)   %.2f GB/s (32 B/elem incl. write-allocate)\n",
           best, 24.0 * N / best / 1e9, 32.0 * N / best / 1e9);
    printf("checksum %.1f\n", c[12345] + a[0]);
    return 0;
}
