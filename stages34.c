#define main baseline_main
#include "baseline.c"
#undef main

#define T_STAGE34 7.0

typedef enum { EXPONENTIAL, GAMMA, LOGNORMAL, TRIANGULAR } Law;
static const char *LAW_NAME[4] = {"exponential", "gamma", "lognormal", "triangular"};

typedef struct {
    Law law;
    double cv2;
    double shape, scale;
    double m, sigma;
    double a, c, b;
} Service;

static Service make_service(Law law, double cv2, double mean)
{
    Service s = {law, cv2, 0, 0, 0, 0, 0, 0, 0};
    if (law == EXPONENTIAL) s.cv2 = 1.0;
    if (law == GAMMA) {
        s.shape = 1.0 / cv2;
        s.scale = mean * cv2;
    }
    if (law == LOGNORMAL) {
        s.sigma = sqrt(log(1.0 + cv2));
        s.m = log(mean) - 0.5 * s.sigma * s.sigma;
    }
    if (law == TRIANGULAR) {
        s.a = 0.0 / 60.0;
        s.c = 3.2 / 60.0;
        s.b = 11.8 / 60.0;
    }
    return s;
}

static double uniform(Stream *s) { return 1.0 - erand48(s->state); }

static double normal(Stream *s)
{
    double u1 = uniform(s), u2 = uniform(s);
    return sqrt(-2.0 * log(u1)) * cos(2.0 * 3.14159265358979323846 * u2);
}

static double gamma_unit(Stream *s, double shape)
{
    if (shape < 1.0) return gamma_unit(s, shape + 1.0) * pow(uniform(s), 1.0 / shape);
    double d = shape - 1.0 / 3.0, c = 1.0 / sqrt(9.0 * d);
    for (;;) {
        double z = normal(s), v = 1.0 + c * z;
        if (v <= 0.0) continue;
        v = v * v * v;
        double u = uniform(s);
        if (log(u) < 0.5 * z * z + d - d * v + d * log(v)) return d * v;
    }
}

static double service_time(Stream *srv, const Service *law, double mu)
{
    switch (law->law) {
    case EXPONENTIAL:
        return exponential(srv, mu);
    case GAMMA:
        return law->scale * gamma_unit(srv, law->shape);
    case LOGNORMAL:
        return exp(law->m + law->sigma * normal(srv));
    case TRIANGULAR: {
        double u = erand48(srv->state), f = (law->c - law->a) / (law->b - law->a);
        if (u < f) return law->a + sqrt(u * (law->b - law->a) * (law->c - law->a));
        return law->b - sqrt((1.0 - u) * (law->b - law->a) * (law->b - law->c));
    }
    }
    return 0.0;
}

static long simulate_law(int k, double lambda, double mu, const Service *law, double T, Stream *arr, Stream *srv,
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
                    double s = service_time(srv, law, mu);
                    busy += s;
                    busy_until[i] = now + s;
                    break;
                }
            next_arrival = now + exponential(arr, lambda);
            if (next_arrival > T) next_arrival = INFINITY;
        } else {
            double now = busy_until[g];
            last = now;
            if (started < arrived) {
                (*wait)[started] = now - (*arrival)[started];
                started++;
                double s = service_time(srv, law, mu);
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

static Days replicate_law(int k, double lambda, double mu, const Service *law, double T, Stream *arr, Stream *srv,
                          double **arrival, double **wait, long *cap)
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
            long c = simulate_law(k, lambda, mu, law, T, arr, srv, arrival, wait, cap, &day);
            double s = 0.0;
            if (pooled + c > pool_room) {
                while (pooled + c > pool_room) pool_room *= 2;
                all = realloc(all, pool_room * sizeof(double));
            }
            for (long x = 0; x < c; x++) {
                s += (*wait)[x];
                all[pooled++] = (*wait)[x];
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

static void header(FILE *csv)
{
    fprintf(csv, "stage,law,cv2,rho,k,T,days,des_min,half_width_min,erlang_c_min,mgk_min,"
                 "erlang_c_error_pct,mgk_error_pct,queue_length,queue_length_hw,utilization,utilization_hw,"
                 "overtime_min,overtime_hw_min,p90_min,p95_min\n");
}

static void scenario(int stage, const Service *law, double rho, int k, int *stream, FILE *csv,
                     double **arrival, double **wait, long *cap)
{
    double mu = 60.0 / MEAN_SERVICE_MIN, lambda = rho * k * mu, T = T_STAGE34;
    double ec = erlang_c_wait(k, lambda, mu);
    double mg = ec * (1.0 + law->cv2) / 2.0;
    Stream arr = make_stream((*stream)++), srv = make_stream((*stream)++);
    Days r = replicate_law(k, lambda, mu, law, T, &arr, &srv, arrival, wait, cap);
    double e_ec = 100.0 * (ec - r.wait.mean) / r.wait.mean, e_mg = 100.0 * (mg - r.wait.mean) / r.wait.mean;
    printf(" %-11s %4.2f  %.2f %d  %5ld  %7.3f +/- %5.3f   %7.3f   %7.3f   %+8.1f%%  %+8.1f%%\n", LAW_NAME[law->law],
           law->cv2, rho, k, r.days, 60 * r.wait.mean, 60 * r.wait.half_width, 60 * ec, 60 * mg, e_ec, e_mg);
    fprintf(csv, "%d,%s,%.2f,%.2f,%d,%.0f,%ld,%.5f,%.5f,%.5f,%.5f,%.3f,%.3f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n",
            stage, LAW_NAME[law->law], law->cv2, rho, k, T, r.days, 60 * r.wait.mean, 60 * r.wait.half_width, 60 * ec,
            60 * mg, e_ec, e_mg, r.queue, r.queue_hw, r.util, r.util_hw, 60 * r.overtime, 60 * r.overtime_hw,
            60 * r.p90, 60 * r.p95);
}

static void check_samplers(FILE *csv)
{
    const Law laws[7] = {GAMMA, GAMMA, GAMMA, GAMMA, LOGNORMAL, TRIANGULAR, LOGNORMAL};
    const double cv2s[7] = {0.25, 0.5, 1.5, 2.0, 0.25, 0.25, 1.5};
    double mean = MEAN_SERVICE_MIN / 60.0;
    printf("CONTROL 1: service-time samplers (1,000,000 draws each; target mean 5 min)\n");
    printf(" law         target C²    sample mean (min)   sample C²\n");
    fprintf(csv, "law,target_cv2,sample_mean_min,sample_cv2\n");
    for (int i = 0; i < 7; i++) {
        Service s = make_service(laws[i], cv2s[i], mean);
        Stream st = make_stream(9000 + i);
        double sum = 0.0, sq = 0.0;
        long N = 1000000;
        for (long j = 0; j < N; j++) {
            double x = service_time(&st, &s, 60.0 / MEAN_SERVICE_MIN);
            sum += x;
            sq += x * x;
        }
        double m = sum / N, v = sq / N - m * m;
        printf(" %-11s   %4.2f        %8.4f            %7.4f\n", LAW_NAME[s.law], s.cv2, 60 * m, v / (m * m));
        fprintf(csv, "%s,%.2f,%.5f,%.5f\n", LAW_NAME[s.law], s.cv2, 60 * m, v / (m * m));
    }
    printf(" (triangular(0, 3.2, 11.8) min: exact C² = 0.248, because the parameters of the review are rounded)\n");
}

static void check_exponential(FILE *csv, double **arrival, double **wait, long *cap)
{
    double mu = 60.0 / MEAN_SERVICE_MIN, mean = MEAN_SERVICE_MIN / 60.0;
    Service law = make_service(EXPONENTIAL, 1.0, mean);
    printf("\nCONTROL 2: exponential service with the streams of Stage 2 (T = 7 h) gives the Stage 2 results of baseline.c\n");
    printf(" rho  k   days   DES (min)          baseline.c (min)  identical?\n");
    fprintf(csv, "rho,k,days,des_min,baseline_days,baseline_des_min,identical\n");
    int all = 1;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++) {
            int k = K[j], number = 1000 + 2 * (i * 9 + j * 3 + 1);
            double lambda = RHO[i] * k * mu;
            Stream a1 = make_stream(number), s1 = make_stream(number + 1);
            Stream a2 = make_stream(number), s2 = make_stream(number + 1);
            Days mine = replicate_law(k, lambda, mu, &law, T_STAGE34, &a1, &s1, arrival, wait, cap);
            Days base = replicate_days(k, lambda, mu, T_STAGE34, &a2, &s2, arrival, wait, cap, NULL, NULL, 0);
            int same = mine.days == base.days && mine.wait.mean == base.wait.mean && mine.p95 == base.p95;
            all &= same;
            printf(" %.2f %d  %5ld  %7.3f +/- %5.3f   %5ld  %7.3f      %s\n", RHO[i], k, mine.days, 60 * mine.wait.mean,
                   60 * mine.wait.half_width, base.days, 60 * base.wait.mean, same ? "yes" : "NO");
            fprintf(csv, "%.2f,%d,%ld,%.5f,%ld,%.5f,%s\n", RHO[i], k, mine.days, 60 * mine.wait.mean, base.days,
                    60 * base.wait.mean, same ? "yes" : "no");
        }
    if (!all) {
        fprintf(stderr, "Control 2 failed: the procedures of stages34.c differ from baseline.c\n");
        exit(EXIT_FAILURE);
    }
}
#define TARGET 0.8

static double mmk_wait_tail(int k, double lambda, double mu, double tau, double *mean)
{
    double a = lambda / mu, rho = a / k;
    if (rho >= 1.0) {
        if (mean) *mean = INFINITY;
        return 1.0;
    }
    double term = 1.0, sum = 1.0;
    for (int n = 1; n < k; n++) {
        term *= a / n;
        sum += term;
    }
    double term_k = term * a / k;
    double p0 = 1.0 / (sum + term_k / (1.0 - rho));
    double x = k * mu * tau;
    double poisson = exp(-x), cumulative = 0.0;
    double pn = p0 * term_k, tail = 0.0, m = 0.0;
    for (long q = k; q < k + 2000000L; q++) {
        long need = q - k + 1;
        cumulative += poisson;
        poisson *= x / need;
        tail += pn * fmin(1.0, cumulative);
        m += pn * need / (k * mu);
        pn *= rho;
        if (pn < 1e-16 && need > x + 50) break;
    }
    if (mean) *mean = m;
    return tail;
}

static int formula_tellers(double lambda, double mu, double tau_h)
{
    int k = (int)floor(lambda / mu) + 1;
    while (mmk_wait_tail(k, lambda, mu, tau_h, NULL) > 1.0 - TARGET) k++;
    return k;
}

#ifndef STAGES34_LIBRARY
int main(void)
{
    long cap = 1024;
    double *arrival = malloc(cap * sizeof(double)), *wait = malloc(cap * sizeof(double));
    double mean = MEAN_SERVICE_MIN / 60.0;
    FILE *chk = fopen("service_check.csv", "w"), *s3 = fopen("stage3.csv", "w"), *s4 = fopen("stage4.csv", "w");
    check_samplers(chk);
    fclose(chk);
    FILE *ce = fopen("control_exponential.csv", "w");
    check_exponential(ce, &arrival, &wait, &cap);
    fclose(ce);

    const double CV2[4] = {0.25, 0.5, 1.5, 2.0};
    printf("\nSTAGE 3 (RQ2): service variability, gamma service, T = 7 h. Relative error (formula - DES)/DES\n");
    printf(" law         C²    rho  k   days   DES (min)          EC (min)  M/G/k (min)  EC error  M/G/k error\n");
    header(s3);
    int stream = 3000;
    for (int c = 0; c < 4; c++)
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 3; j++) {
                Service law = make_service(GAMMA, CV2[c], mean);
                scenario(3, &law, RHO[i], K[j], &stream, s3, &arrival, &wait, &cap);
            }
    fclose(s3);

    printf("\nSTAGE 4 (RQ2): distributional shape, T = 7 h (the gamma cases are in Stage 3)\n");
    printf(" law         C²    rho  k   days   DES (min)          EC (min)  M/G/k (min)  EC error  M/G/k error\n");
    header(s4);
    stream = 4000;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++) {
            Service ln025 = make_service(LOGNORMAL, 0.25, mean), tri = make_service(TRIANGULAR, 0.25, mean);
            Service ln15 = make_service(LOGNORMAL, 1.5, mean);
            scenario(4, &ln025, RHO[i], K[j], &stream, s4, &arrival, &wait, &cap);
            scenario(4, &tri, RHO[i], K[j], &stream, s4, &arrival, &wait, &cap);
            scenario(4, &ln15, RHO[i], K[j], &stream, s4, &arrival, &wait, &cap);
        }
    fclose(s4);
    free(arrival);
    free(wait);
    return 0;
}
#endif
