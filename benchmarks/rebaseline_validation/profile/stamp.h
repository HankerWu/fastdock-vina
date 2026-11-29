#include <cstdio>
#include <cstring>
#include <ctime>

static void stage_stamp(const char* name) {
    struct timespec wall, cpu;
    clock_gettime(CLOCK_MONOTONIC, &wall);
    clock_gettime(CLOCK_PROCESS_CPUTIME_ID, &cpu);
    // Process image high-water mark. The external wait4 peak can also
    // include the forked Python runner footprint before exec.
    long hwm = -1;
    if (FILE* f = std::fopen("/proc/self/status", "r")) {
        char buf[256];
        while (std::fgets(buf, sizeof(buf), f)) {
            if (std::sscanf(buf, "VmHWM: %ld kB", &hwm) == 1) break;
        }
        std::fclose(f);
    }
    std::fprintf(stderr, "\nSTAGE %s %lld %lld %ld\n", name,
                 (long long)wall.tv_sec * 1000000000 + wall.tv_nsec,
                 (long long)cpu.tv_sec * 1000000000 + cpu.tv_nsec, hwm);
}
