#define _XOPEN_SOURCE 600
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define MEAN_SERVICE_MIN 5.0
#define PILOT 40
#define PRECISION 0.05
#define FLOOR_MIN 0.05
static const double RHO[4] = {0.50, 0.70, 0.85, 0.95};
static const int K[3] = {2, 4, 6};
static const double T_HOURS[3] = {4.0, 7.0, 10.0};

#ifndef SEED
#define SEED 1
#endif
#define FIRST_LENGTH 5000
#define MAX_DOUBLINGS 5

typedef struct {
    unsigned short state[3];
} Stream;

static Stream make_stream(int number)
{
    Stream s = {{SEED, (unsigned short)number, (unsigned short)(number >> 16)}};
    return s;
}

static double exponential(Stream *s, double rate)
{
    return -log(1.0 - erand48(s->state)) / rate;
}

static double erlang_c_wait(int k, double lambda, double mu)
{
    double a = lambda / mu, term = 1.0, sum = 1.0;
    for (int n = 1; n < k; n++) {
        term *= a / n;
        sum += term;
    }
    double last = term * a / k * k / (k - a);
    double C = last / (sum + last);
    return C / (k * mu - lambda);
}

#define NMAX 300
static double exact_day_wait(int k, double lambda, double mu, double T, double *curve, int points)
{
    static double p[NMAX + 1], change[NMAX + 1];
    for (int n = 0; n <= NMAX; n++) p[n] = 0.0;
    p[0] = 1.0;
    if (curve)
        for (int c = 0; c < points; c++) curve[c] = 0.0;
    long steps = (long)ceil(T * 100.0 * (lambda + k * mu));
    double h = T / steps, total = 0.0;
    for (long s = 0; s < steps; s++) {
        for (int n = 0; n <= NMAX; n++) {
            double in = (n > 0 ? lambda * p[n - 1] : 0.0) + (n < NMAX ? fmin(n + 1, k) * mu * p[n + 1] : 0.0);
            double out = ((n < NMAX ? lambda : 0.0) + fmin(n, k) * mu) * p[n];
            change[n] = in - out;
        }
        for (int n = 0; n <= NMAX; n++) p[n] += h * change[n];
        double wait_now = 0.0;
        for (int n = k; n <= NMAX; n++) wait_now += p[n] * (n - k + 1) / (k * mu);
        total += wait_now * h;
        if (curve) curve[(int)((s + 0.5) * h / T * points)] += wait_now * h / (T / points);
    }
    return total / T;
}

typedef struct {
    double busy;
    double last_departure;
} Day;

static long simulate(int k, double lambda, double mu, double T, long n_max, Stream *arr, Stream *srv,
                     double **arrival, double **wait, long *capacity, Day *day)
{
    double busy_until[8];
    for (int i = 0; i < k; i++) busy_until[i] = INFINITY;
    long arrived = 0, started = 0;
    double busy = 0.0, last = 0.0;
    double next_arrival = exponential(arr, lambda);
    if (next_arrival > T) next_arrival = INFINITY;
    for (;;) {
        int g = 0;
        for (int i = 1; i < k; i++)
            if (busy_until[i] < busy_until[g]) g = i;
        if (isinf(next_arrival) && isinf(busy_until[g])) break;
        if (next_arrival <= busy_until[g]) {
            double now = next_arrival;
            if (arrived == *capacity) {
                *capacity *= 2;
                *arrival = realloc(*arrival, *capacity * sizeof(double));
                *wait = realloc(*wait, *capacity * sizeof(double));
            }
            (*arrival)[arrived++] = now;
            for (int i = 0; i < k; i++)
                if (isinf(busy_until[i])) {
                    (*wait)[started++] = 0.0;
                    double s = exponential(srv, mu);
                    busy += s;
                    busy_until[i] = now + s;
                    break;
                }
            next_arrival = now + exponential(arr, lambda);
            if (next_arrival > T || arrived == n_max) next_arrival = INFINITY;
        } else {
            double now = busy_until[g];
            last = now;
            if (started < arrived) {
                (*wait)[started] = now - (*arrival)[started];
                started++;
                double s = exponential(srv, mu);
                busy += s;
                busy_until[g] = now + s;
            } else {
                busy_until[g] = INFINITY;
            }
        }
    }
    if (day) {
        day->busy = busy;
        day->last_departure = last;
    }
    return arrived;
}

static double t_975(long df)
{
    double z = 1.959964;
    return z + (z * z * z + z) / (4.0 * df) + (5 * pow(z, 5) + 16 * pow(z, 3) + 3 * z) / (96.0 * df * df);
}

static double epsilon(double mean)
{
    return fmax(PRECISION * mean, FLOOR_MIN / 60.0);
}

typedef struct {
    double mean, half_width;
    long needed;
} Estimate;

static Estimate estimate(const double *w, const double *c, long n)
{
    double sum_w = 0.0, sum_c = 0.0, ss = 0.0;
    for (long i = 0; i < n; i++) {
        sum_w += w[i];
        sum_c += c[i];
    }
    double mean = sum_w / sum_c, mean_c = sum_c / n;
    for (long i = 0; i < n; i++) ss += (w[i] - mean * c[i]) * (w[i] - mean * c[i]);
    double s = sqrt(ss / (n - 1)) / mean_c, t = t_975(n - 1);
    Estimate e = {mean, t * s / sqrt((double)n), (long)ceil(pow(t * s / epsilon(mean), 2))};
    return e;
}

static double half_width(const double *x, long n)
{
    double sum = 0.0, ss = 0.0;
    for (long i = 0; i < n; i++) sum += x[i];
    double mean = sum / n;
    for (long i = 0; i < n; i++) ss += (x[i] - mean) * (x[i] - mean);
    return t_975(n - 1) * sqrt(ss / (n - 1)) / sqrt((double)n);
}

static double mean_of(const double *x, long n)
{
    double sum = 0.0;
    for (long i = 0; i < n; i++) sum += x[i];
    return sum / n;
}

static int ascending(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double percentile(double *x, long n, double p)
{
    qsort(x, n, sizeof(double), ascending);
    long r = (long)ceil(p * n);
    if (r < 1) r = 1;
    return x[r - 1];
}

static long mser5(const double *batch, long b)
{
    long best_d = 0;
    double best = INFINITY;
    for (long d = 0; d <= b - 5; d++) {
        double sum = 0.0, sq = 0.0;
        long m = b - d;
        for (long j = d; j < b; j++) {
            sum += batch[j];
            sq += batch[j] * batch[j];
        }
        double score = (sq - sum * sum / m) / ((double)m * m);
        if (score < best) {
            best = score;
            best_d = d;
        }
    }
    return best_d;
}

static void stage1_check1(FILE *csv)
{
    double mu = 60.0 / MEAN_SERVICE_MIN;
    long cap = 1024;
    double *arrival = malloc(cap * sizeof(double)), *wait = malloc(cap * sizeof(double));
    printf("STAGE 1 - CHECK 1: a bank that never closes. Does the DES find the Erlang C wait?\n");
    printf(" rho  k  customers/run  cut  runs   DES (min)           Erlang C (min)  same?\n");
    fprintf(csv, "rho,k,run_length,cut_customers,runs,des_min,half_width_min,erlang_c_min,same\n");
    int stream = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++) {
            int k = K[j];
            double lambda = RHO[i] * k * mu, erlang = erlang_c_wait(k, lambda, mu);
            Stream arr = make_stream(stream++), srv = make_stream(stream++);
            long L = FIRST_LENGTH, b, d = 0;
            double *batches = NULL, *average = NULL;
            for (int doubling = 0; doubling <= MAX_DOUBLINGS; doubling++, L *= 2) {
                b = L / 5;
                batches = realloc(batches, PILOT * b * sizeof(double));
                average = realloc(average, b * sizeof(double));
                for (long x = 0; x < b; x++) average[x] = 0.0;
                for (int r = 0; r < PILOT; r++) {
                    simulate(k, lambda, mu, INFINITY, L, &arr, &srv, &arrival, &wait, &cap, NULL);
                    for (long x = 0; x < b; x++) {
                        double s = 0.0;
                        for (int c = 0; c < 5; c++) s += wait[5 * x + c];
                        batches[r * b + x] = s / 5.0;
                        average[x] += s / 5.0 / PILOT;
                    }
                }
                d = mser5(average, b);
                if (d < b / 2) {
                    break;
                }
                if (doubling == MAX_DOUBLINGS) {
                    fprintf(stderr,
                            "Warm-up not validated: rho=%.2f, k=%d, "
                            "L=%ld, cut=%ld customers\n",
                            RHO[i], k, L, 5 * d);
                    exit(EXIT_FAILURE);
                }
            }
            long n = 0, room = PILOT;
            double *means = malloc(room * sizeof(double)), *ones = malloc(room * sizeof(double));
            for (int r = 0; r < PILOT; r++) {
                double s = 0.0;
                for (long x = d; x < b; x++) s += batches[r * b + x];
                means[n] = s / (b - d);
                ones[n++] = 1.0;
            }
            Estimate e = estimate(means, ones, n);
            while (e.half_width > epsilon(e.mean)) {
                long target = e.needed > n ? e.needed : n + 1;
                if (target > room) {
                    room = target;
                    means = realloc(means, room * sizeof(double));
                    ones = realloc(ones, room * sizeof(double));
                }
                while (n < target) {
                    simulate(k, lambda, mu, INFINITY, L, &arr, &srv, &arrival, &wait, &cap, NULL);
                    double s = 0.0;
                    for (long c = 5 * d; c < 5 * b; c++) s += wait[c];
                    means[n] = s / (5 * (b - d));
                    ones[n++] = 1.0;
                }
                e = estimate(means, ones, n);
            }
            int same = fabs(e.mean - erlang) <= e.half_width;
            printf(" %.2f %d  %8ld     %5ld  %4ld   %7.3f +/- %5.3f    %7.3f         %s\n", RHO[i], k, L, 5 * d, n,
                   60 * e.mean, 60 * e.half_width, 60 * erlang, same ? "yes" : "NO");
            fprintf(csv, "%.2f,%d,%ld,%ld,%ld,%.5f,%.5f,%.5f,%s\n", RHO[i], k, L, 5 * d, n, 60 * e.mean,
                    60 * e.half_width, 60 * erlang, same ? "yes" : "no");
            free(batches);
            free(average);
            free(means);
            free(ones);
        }
    free(arrival);
    free(wait);
}

typedef struct {
    long days;
    Estimate wait;
    double daily_means;
    double queue, queue_hw;
    double util, util_hw;
    double overtime, overtime_hw;
    double p90, p95;
} Days;

static Days replicate_days(int k, double lambda, double mu, double T, Stream *arr, Stream *srv,
                           double **arrival, double **wait, long *cap, double *slot_sum, double *slot_count, int slots)
{
    long n = 0, room = PILOT, pooled = 0, pool_room = 4096;
    double *day_w = malloc(room * sizeof(double)), *day_c = malloc(room * sizeof(double));
    double *day_mean = malloc(room * sizeof(double)), *queue = malloc(room * sizeof(double));
    double *util = malloc(room * sizeof(double)), *over = malloc(room * sizeof(double));
    double *all = malloc(pool_room * sizeof(double));
    Estimate e = {0.0, INFINITY, PILOT};
    while (n < PILOT || e.half_width > epsilon(e.mean)) {
        long target = n < PILOT ? PILOT : (e.needed > n ? e.needed : n + 1);
        if (target > room) {
            room = target;
            day_w = realloc(day_w, room * sizeof(double));
            day_c = realloc(day_c, room * sizeof(double));
            day_mean = realloc(day_mean, room * sizeof(double));
            queue = realloc(queue, room * sizeof(double));
            util = realloc(util, room * sizeof(double));
            over = realloc(over, room * sizeof(double));
        }
        while (n < target) {
            Day day;
            long c = simulate(k, lambda, mu, T, -1, arr, srv, arrival, wait, cap, &day);
            double s = 0.0;
            if (pooled + c > pool_room) {
                while (pooled + c > pool_room) pool_room *= 2;
                all = realloc(all, pool_room * sizeof(double));
            }
            for (long x = 0; x < c; x++) {
                s += (*wait)[x];
                all[pooled++] = (*wait)[x];
                if (slot_sum) {
                    int slot = (int)((*arrival)[x] / T * slots);
                    slot_sum[slot] += (*wait)[x];
                    slot_count[slot] += 1.0;
                }
            }
            double D = fmax(T, day.last_departure);
            day_w[n] = s;
            day_c[n] = (double)c;
            day_mean[n] = c > 0 ? s / c : 0.0;
            queue[n] = s / D;
            util[n] = day.busy / (k * D);
            over[n] = fmax(0.0, day.last_departure - T);
            n++;
        }
        e = estimate(day_w, day_c, n);
    }
    Days r = {n, e, mean_of(day_mean, n), mean_of(queue, n), half_width(queue, n), mean_of(util, n),
              half_width(util, n), mean_of(over, n), half_width(over, n), 0.0, 0.0};
    r.p90 = percentile(all, pooled, 0.90);
    r.p95 = percentile(all, pooled, 0.95);
    free(day_w);
    free(day_c);
    free(day_mean);
    free(queue);
    free(util);
    free(over);
    free(all);
    return r;
}

static void stage1_check2(FILE *csv)
{
    double mu = 60.0 / MEAN_SERVICE_MIN;
    long cap = 1024;
    double *arrival = malloc(cap * sizeof(double)), *wait = malloc(cap * sizeof(double));
    printf("\nSTAGE 1 - CHECK 2: a real day (opens empty). Does the DES find the exact wait?\n");
    printf(" rho  k   T  days   DES (min)          exact (min)  same?\n");
    fprintf(csv, "rho,k,T,days,des_min,half_width_min,exact_min,same\n");
    int stream = 1000;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++)
            for (int m = 0; m < 3; m++) {
                int k = K[j];
                double T = T_HOURS[m], lambda = RHO[i] * k * mu;
                double exact = exact_day_wait(k, lambda, mu, T, NULL, 0);
                Stream arr = make_stream(stream++), srv = make_stream(stream++);
                Days r = replicate_days(k, lambda, mu, T, &arr, &srv, &arrival, &wait, &cap, NULL, NULL, 0);
                int same = fabs(r.wait.mean - exact) <= r.wait.half_width;
                printf(" %.2f %d %3.0f  %4ld   %7.3f +/- %5.3f    %7.3f      %s\n", RHO[i], k, T, r.days,
                       60 * r.wait.mean, 60 * r.wait.half_width, 60 * exact, same ? "yes" : "NO");
                fprintf(csv, "%.2f,%d,%.0f,%ld,%.5f,%.5f,%.5f,%s\n", RHO[i], k, T, r.days, 60 * r.wait.mean,
                        60 * r.wait.half_width, 60 * exact, same ? "yes" : "no");
            }
    free(arrival);
    free(wait);
}

static void stage2(FILE *csv, FILE *curve_csv)
{
    double mu = 60.0 / MEAN_SERVICE_MIN;
    long cap = 1024;
    double *arrival = malloc(cap * sizeof(double)), *wait = malloc(cap * sizeof(double));
    Days all[36];
    printf("\nSTAGE 2 (RQ1): relative error of Erlang C for a real day, (formula - DES)/DES\n");
    printf(" rho  k   T  days   DES (min)          Erlang C (min)  (formula-DES)/DES\n");
    fprintf(csv, "rho,k,T,days,des_min,half_width_min,erlang_c_min,formula_minus_des_over_des_pct,exact_min,"
                 "formula_minus_exact_over_exact_pct,mean_of_daily_means_min,queue_length,queue_length_hw,utilization,"
                 "utilization_hw,overtime_min,overtime_hw_min,p90_min,p95_min\n");
    int stream = 1000, row = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++)
            for (int m = 0; m < 3; m++, row++) {
                int k = K[j];
                double T = T_HOURS[m], lambda = RHO[i] * k * mu;
                double erlang = erlang_c_wait(k, lambda, mu);
                int example = (RHO[i] == 0.85 && k == 2 && T == 7.0);
                int slots = (int)(T * mu);
                double exact_curve[200], slot_sum[200] = {0}, slot_count[200] = {0};
                double exact = exact_day_wait(k, lambda, mu, T, example ? exact_curve : NULL, slots);
                Stream arr = make_stream(stream++), srv = make_stream(stream++);
                Days r = replicate_days(k, lambda, mu, T, &arr, &srv, &arrival, &wait, &cap,
                                        example ? slot_sum : NULL, example ? slot_count : NULL, slots);
                all[row] = r;
                double error = 100.0 * (erlang - r.wait.mean) / r.wait.mean;
                double error_exact = 100.0 * (erlang - exact) / exact;
                printf(" %.2f %d %3.0f  %4ld   %7.3f +/- %5.3f    %7.3f         %+7.1f%%\n", RHO[i], k, T, r.days,
                       60 * r.wait.mean, 60 * r.wait.half_width, 60 * erlang, error);
                fprintf(csv, "%.2f,%d,%.0f,%ld,%.5f,%.5f,%.5f,%.3f,%.5f,%.3f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n",
                        RHO[i], k, T, r.days, 60 * r.wait.mean, 60 * r.wait.half_width, 60 * erlang, error,
                        60 * exact, error_exact, 60 * r.daily_means, r.queue, r.queue_hw, r.util, r.util_hw,
                        60 * r.overtime, 60 * r.overtime_hw, 60 * r.p90, 60 * r.p95);
                if (example) {
                    fprintf(curve_csv, "minute,exact_wait_min,des_wait_min,erlang_c_min\n");
                    for (int s = 0; s < slots; s++)
                        fprintf(curve_csv, "%.1f,%.5f,%.5f,%.5f\n", (s + 0.5) * 60.0 * T / slots, 60 * exact_curve[s],
                                60 * slot_sum[s] / slot_count[s], 60 * erlang);
                }
            }
    printf("\nSTAGE 2: the other measures of the review (mean over the days +/- 95%% half-width;"
           " P90/P95 over the waits of all customers)\n");
    printf(" rho  k   T  queue length     utilization      overtime (min)    P90 wait  P95 wait (min)\n");
    row = 0;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++)
            for (int m = 0; m < 3; m++, row++) {
                Days r = all[row];
                printf(" %.2f %d %3.0f  %6.3f +/- %5.3f  %5.3f +/- %5.3f  %6.2f +/- %5.2f   %7.2f  %7.2f\n", RHO[i],
                       K[j], T_HOURS[m], r.queue, r.queue_hw, r.util, r.util_hw, 60 * r.overtime,
                       60 * r.overtime_hw, 60 * r.p90, 60 * r.p95);
            }
    free(arrival);
    free(wait);
}

int main(void)
{
    FILE *a = fopen("stage1_check1.csv", "w"), *b = fopen("stage1_check2.csv", "w");
    FILE *c = fopen("stage2.csv", "w"), *d = fopen("example_day_curve.csv", "w");
    stage1_check1(a);
    stage1_check2(b);
    stage2(c, d);
    fclose(a);
    fclose(b);
    fclose(c);
    fclose(d);
    return 0;
}
