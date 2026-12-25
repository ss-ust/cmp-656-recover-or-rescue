/* mte_lab.c - user-space ARM MTE measurements for the CMP656 project.
 *
 * Build: aarch64-linux-gnu-gcc -march=armv8.5-a+memtag -O2 -static mte_lab.c -o mte_lab
 * Run under: qemu-aarch64-static ./mte_lab <mode> ...
 *
 * Modes
 *   dump  <include_mask_hex> <n> <outfile>
 *         Execute IRG n times on one granule and write each 4-bit tag as one byte.
 *   retry <include_mask_hex> <policy> <trials> <max_attempts> <outfile>
 *         End-to-end use-after-free retry experiment with real synchronous
 *         tag-check faults. For each trial: tag a granule with T0 and keep a
 *         stale pointer carrying T0 ("free"). Then repeat "reallocate" (IRG a new
 *         tag, STG it to the granule) and "access through the stale pointer".
 *         A tag mismatch raises SIGSEGV/SEGV_MTESERR, which the handler turns
 *         into a recovery (siglongjmp) and the next attempt. A matching tag means
 *         the stale access went undetected (MTE bypass). The number of attempts
 *         until bypass is written as uint16 (0 = no bypass within max_attempts).
 *         policy: plain       - new tag from IRG with the process tag mask only
 *                 exclprev    - IRG additionally excludes the granule's previous tag
 */
#define _GNU_SOURCE
#include <setjmp.h>
#include <signal.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/mman.h>
#include <sys/prctl.h>

#ifndef PROT_MTE
#define PROT_MTE 0x20
#endif
#ifndef PR_SET_TAGGED_ADDR_CTRL
#define PR_SET_TAGGED_ADDR_CTRL 55
#endif
#ifndef PR_TAGGED_ADDR_ENABLE
#define PR_TAGGED_ADDR_ENABLE (1UL << 0)
#endif
#ifndef PR_MTE_TCF_SYNC
#define PR_MTE_TCF_SYNC (1UL << 1)
#endif
#ifndef PR_MTE_TAG_SHIFT
#define PR_MTE_TAG_SHIFT 3
#endif
#ifndef SEGV_MTESERR
#define SEGV_MTESERR 9
#endif

static inline void *irg(void *p, uint64_t excl) {
    void *out;
    __asm__ __volatile__("irg %0, %1, %2" : "=r"(out) : "r"(p), "r"(excl));
    return out;
}
static inline void stg(void *p) { __asm__ __volatile__("stg %0, [%0]" : : "r"(p) : "memory"); }
static inline unsigned tag_of(void *p) { return (unsigned)(((uintptr_t)p >> 56) & 0xf); }
static inline void *with_tag(void *p, unsigned t) {
    return (void *)(((uintptr_t)p & ~(0xfULL << 56)) | ((uintptr_t)t << 56));
}

static sigjmp_buf jb;
static volatile sig_atomic_t last_code;
static void on_segv(int sig, siginfo_t *si, void *uc) {
    (void)sig; (void)uc;
    last_code = si->si_code;
    siglongjmp(jb, 1);
}

static void setup(unsigned long include_mask) {
    if (prctl(PR_SET_TAGGED_ADDR_CTRL,
              PR_TAGGED_ADDR_ENABLE | PR_MTE_TCF_SYNC | (include_mask << PR_MTE_TAG_SHIFT), 0, 0, 0)) {
        perror("prctl"); exit(1);
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: see source\n"); return 2; }
    void *page = mmap(NULL, 4096, PROT_READ | PROT_WRITE | PROT_MTE, MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    if (page == MAP_FAILED) { perror("mmap(PROT_MTE)"); return 1; }

    if (!strcmp(argv[1], "dump") && argc == 5) {
        unsigned long mask = strtoul(argv[2], 0, 16);
        long n = atol(argv[3]);
        setup(mask);
        unsigned char *buf = malloc(n);
        for (long i = 0; i < n; i++) buf[i] = (unsigned char)tag_of(irg(page, 0));
        FILE *f = fopen(argv[4], "wb"); fwrite(buf, 1, n, f); fclose(f);
        return 0;
    }

    if (!strcmp(argv[1], "retry") && argc == 7) {
        unsigned long mask = strtoul(argv[2], 0, 16);
        int exclprev = !strcmp(argv[3], "exclprev");
        long trials = atol(argv[4]);
        int maxk = atoi(argv[5]);
        setup(mask);
        struct sigaction sa; memset(&sa, 0, sizeof sa);
        sa.sa_sigaction = on_segv; sa.sa_flags = SA_SIGINFO | SA_NODEFER;
        sigaction(SIGSEGV, &sa, 0);

        uint16_t *out = calloc(trials, sizeof(uint16_t));
        long other_faults = 0;
        for (long t = 0; t < trials; t++) {
            /* allocate: tag granule with T0, keep stale pointer */
            void *obj = irg(page, 0);
            stg(obj);
            void *stale = obj;
            unsigned prev = tag_of(obj);
            volatile int attempt = 0;
            /* free + reallocate + access, until bypass or budget exhausted */
            while (attempt < maxk) {
                attempt++;
                uint64_t ex = exclprev ? (1ULL << prev) : 0;
                void *fresh = irg(page, ex);
                stg(fresh);
                prev = tag_of(fresh);
                if (sigsetjmp(jb, 1) == 0) {
                    volatile uint8_t v = *(volatile uint8_t *)stale;  /* stale (UAF) access */
                    (void)v;
                    out[t] = (uint16_t)attempt;  /* no fault: tag matched, access undetected */
                    break;
                } else {
                    if (last_code != SEGV_MTESERR) other_faults++;
                    /* recovery: fault caught, continue with the next attempt */
                }
            }
        }
        FILE *f = fopen(argv[6], "wb"); fwrite(out, sizeof(uint16_t), trials, f); fclose(f);
        if (other_faults) fprintf(stderr, "warning: %ld non-MTE faults\n", other_faults);
        return 0;
    }
    fprintf(stderr, "bad arguments\n");
    return 2;
}
