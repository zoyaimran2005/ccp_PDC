/* serial.c -- SmogCast serial baseline.
   Build: gcc -O2 -std=c11 -o serial serial.c -lm
   Run:   ./serial n members stats.txt        e.g. ./serial 120 32 mine_S.txt
   Also writes hotspots.csv (top 20 cells each hour) and probmap.csv (1 km map). */
#define _POSIX_C_SOURCE 199309L
#include <time.h>
#include "smog_common.h"

#define NTOP 20
#define NMAP 120                      /* 1 km map: 120 x 120 blocks */

typedef struct { double c; int i, j; } Hot;

static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + 1e-9 * t.tv_nsec;
}

static void *alloc_zero(size_t count, size_t size) {
    void *p = calloc(count, size);
    if (!p) { fprintf(stderr, "out of memory\n"); exit(1); }
    return p;
}

/* One time step: read only from C, write only to Cn (double buffering). */
static void step(const double *restrict C, double *restrict Cn, const double *restrict S,
                 int n, double dx, double dt, double u, double v) {
    int w = n + 2;
    double dx2 = dx * dx;
    for (int j = 1; j <= n; j++) {
        for (int i = 1; i <= n; i++) {
            size_t k = (size_t)j * w + i;
            double c = C[k];
            double D  = KDIFF * (C[k + 1] + C[k - 1] + C[k + w] + C[k - w] - 4.0 * c) / dx2;
            double Ax = u > 0 ? u * (c - C[k - 1]) / dx : u * (C[k + 1] - c) / dx;  /* upwind */
            double Ay = v > 0 ? v * (c - C[k - w]) / dx : v * (C[k + w] - c) / dx;
            Cn[k] = c + dt * (D - Ax - Ay - LAMBDA * c + S[k]);
        }
    }
}

/* Keep the NTOP largest cells, sorted from high to low. */
static void top_cells(const double *C, int n, Hot *top) {
    int w = n + 2;
    for (int r = 0; r < NTOP; r++) top[r] = (Hot){ -1.0, 0, 0 };
    for (int j = 1; j <= n; j++) {
        for (int i = 1; i <= n; i++) {
            double c = C[(size_t)j * w + i];
            if (c <= top[NTOP - 1].c) continue;
            int r = NTOP - 1;
            while (r > 0 && top[r - 1].c < c) { top[r] = top[r - 1]; r--; }
            top[r] = (Hot){ c, i, j };
        }
    }
}

int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "usage: %s n members stats.txt\n", argv[0]); return 2; }
    int n = atoi(argv[1]), members = atoi(argv[2]);
    if (n < NMAP || n % NMAP != 0 || members < 1 || members > 32) {
        fprintf(stderr, "n must be a multiple of 120, members 1..32\n");
        return 2;
    }

    double t_start = now(), t_stencil = 0, t_host = 0, t_stats = 0;
    Grid g = make_grid(n);
    int w = n + 2, block = n / NMAP;
    size_t cells = (size_t)w * w;

    double *C    = alloc_zero(cells, sizeof *C);
    double *Cn   = alloc_zero(cells, sizeof *Cn);
    double *S    = alloc_zero(cells, sizeof *S);
    double *peak = alloc_zero(cells, sizeof *peak);
    int *count150 = alloc_zero(NMAP * NMAP, sizeof *count150);
    int *count250 = alloc_zero(NMAP * NMAP, sizeof *count250);

    FILE *out = fopen(argv[3], "w");
    FILE *hot = fopen("hotspots.csv", "w");
    if (!out || !hot) { perror("cannot open output"); return 1; }
    fprintf(hot, "member,hour,rank,i,j,pm25\n");
    long prob_sum = 0;

    for (int m = 0; m < members; m++) {
        for (size_t k = 0; k < cells; k++) { C[k] = Cn[k] = CBG; peak[k] = 0.0; }

        for (int h = 0; h < HOURS; h++) {
            double u, v, t0 = now();
            wind(m, h, &u, &v);
            fill_source(S, n, n, 1, g.dx, h);
            set_ghosts(C,  n, n, 1, 1, h);
            set_ghosts(Cn, n, n, 1, 1, h);

            double t1 = now();
            for (int s = 0; s < g.steps_per_hour; s++) {
                step(C, Cn, S, n, g.dx, g.dt, u, v);
                double *tmp = C; C = Cn; Cn = tmp;
            }

            double t2 = now();
            Stats st;
            stats_zero(&st);
            accum_stats(C, n, n, 1, g.dx, &st);
            write_stats(out, m, h + 1, &st, n, g.dx);
            Hot top[NTOP];
            top_cells(C, n, top);
            for (int r = 0; r < NTOP; r++)
                fprintf(hot, "%d,%d,%d,%d,%d,%.6f\n", m, h + 1, r + 1, top[r].i, top[r].j, top[r].c);
            for (size_t k = 0; k < cells; k++) if (C[k] > peak[k]) peak[k] = C[k];
            double t3 = now();

            t_host += t1 - t0; t_stencil += t2 - t1; t_stats += t3 - t2;
        }

        /* cells above 250, and 1 km blocks where any cell went above 150 / 250 */
        double t0 = now();
        for (int bj = 0; bj < NMAP; bj++) {
            for (int bi = 0; bi < NMAP; bi++) {
                double worst = 0.0;
                for (int j = bj * block + 1; j <= (bj + 1) * block; j++)
                    for (int i = bi * block + 1; i <= (bi + 1) * block; i++) {
                        double p = peak[(size_t)j * w + i];
                        prob_sum += p > TAU2;
                        if (p > worst) worst = p;
                    }
                count150[bj * NMAP + bi] += worst > TAU1;
                count250[bj * NMAP + bi] += worst > TAU2;
            }
        }
        t_stats += now() - t0;
    }

    fprintf(out, "# prob_sum %ld\n", prob_sum);
    fclose(out);
    fclose(hot);

    FILE *map = fopen("probmap.csv", "w");
    if (!map) { perror("probmap.csv"); return 1; }
    fprintf(map, "x_km,y_km,p_over_150,p_over_250\n");
    for (int bj = 0; bj < NMAP; bj++)
        for (int bi = 0; bi < NMAP; bi++)
            fprintf(map, "%.1f,%.1f,%.4f,%.4f\n", bi + 0.5, bj + 0.5,
                    (double)count150[bj * NMAP + bi] / members,
                    (double)count250[bj * NMAP + bi] / members);
    fclose(map);

    printf("n=%d members=%d total=%.3f stencil=%.3f source_ghost=%.3f stats_output=%.3f s\n",
           n, members, now() - t_start, t_stencil, t_host, t_stats);
    free(C); free(Cn); free(S); free(peak); free(count150); free(count250);
    return 0;
}
