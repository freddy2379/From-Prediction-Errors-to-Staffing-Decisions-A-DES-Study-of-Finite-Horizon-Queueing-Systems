#define STAGES34_LIBRARY
#include "stages34.c"

#define PEAK_START 2.5
#define PEAK_END 4.5
static const double P_LEVELS[3] = {1.2, 1.6, 2.0};
static const char *PERIOD_NAME[3] = {"before peak", "peak", "after peak"};
static const double PERIOD_START[3] = {0.0, PEAK_START, PEAK_END}, PERIOD_END[3] = {PEAK_START, PEAK_END, T_STAGE34};

static double rate_factor(int j, double p) { return j == 1 ? p : (7.0 - 2.0 * p) / 5.0; }

static int period_of(double t) { return t < PEAK_START ? 0 : (t < PEAK_END ? 1 : 2); }

static double expected_share(int j, double p) { return rate_factor(j, p) * (PERIOD_END[j] - PERIOD_START[j]) / 7.0; }

static double next_arrival_time(Stream *arr, double now, double lambda_bar, double p)
{
    for (;;) {
        int j = period_of(now);
        double rate = rate_factor(j, p) * lambda_bar;
        double t = now + exponential(arr, rate);
        if (j == 2 || t < PERIOD_END[j] || rate_factor(j + 1, p) == rate_factor(j, p)) return t;
        now = PERIOD_END[j];
    }
}

static long simulate_tv(int k, double lambda_bar, double p, double mu, const Service *law, double T, Stream *arr,
                        Stream *srv, double **arrival, double **wait, long *capacity, Day *day)
{
    double busy_until[8];
    for (int i = 0; i < k; i++) busy_until[i] = INFINITY;
    long arrived = 0, started = 0;
    double busy = 0.0, last = 0.0;
    double next_arrival = next_arrival_time(arr, 0.0, lambda_bar, p);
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
            next_arrival = next_arrival_time(arr, now, lambda_bar, p);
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

typedef struct {
    Days day;
    Estimate period[3];
    double share[3];
} DaysTV;

static DaysTV replicate_tv(int k, double lambda_bar, double p, double mu, const Service *law, double T, Stream *arr,
                           Stream *srv, double **arrival, double **wait, long *cap, double *slot_sum,
                           double *slot_count, int slots, int per_period)
{
    long n = 0, room = PILOT, pooled = 0, pool_room = 4096;
    double *day_w = malloc(room * sizeof(double)), *day_c = malloc(room * sizeof(double));
    double *day_mean = malloc(room * sizeof(double)), *queue = malloc(room * sizeof(double));
    double *util = malloc(room * sizeof(double)), *over = malloc(room * sizeof(double));
    double *per_w[3], *per_c[3];
    for (int j = 0; j < 3; j++) {
        per_w[j] = malloc(room * sizeof(double));
        per_c[j] = malloc(room * sizeof(double));
    }
    double *all = malloc(pool_room * sizeof(double));
    Estimate e = {0.0, INFINITY, PILOT}, ep[3] = {{0.0, INFINITY, PILOT}, {0.0, INFINITY, PILOT}, {0.0, INFINITY, PILOT}};
    int done = 0;
    while (!done) {
        long target = PILOT;
        if (n >= PILOT) {
            target = n + 1;
            if (e.half_width > epsilon(e.mean) && e.needed > target) target = e.needed;
            if (per_period)
                for (int j = 0; j < 3; j++)
                    if (ep[j].half_width > epsilon(ep[j].mean) && ep[j].needed > target) target = ep[j].needed;
        }
        if (target > room) {
            room = target;
            day_w = realloc(day_w, room * sizeof(double));
            day_c = realloc(day_c, room * sizeof(double));
            day_mean = realloc(day_mean, room * sizeof(double));
            queue = realloc(queue, room * sizeof(double));
            util = realloc(util, room * sizeof(double));
            over = realloc(over, room * sizeof(double));
            for (int j = 0; j < 3; j++) {
                per_w[j] = realloc(per_w[j], room * sizeof(double));
                per_c[j] = realloc(per_c[j], room * sizeof(double));
            }
        }
        while (n < target) {
            Day day;
            long c = simulate_tv(k, lambda_bar, p, mu, law, T, arr, srv, arrival, wait, cap, &day);
            double s = 0.0;
            for (int j = 0; j < 3; j++) per_w[j][n] = per_c[j][n] = 0.0;
            if (pooled + c > pool_room) {
                while (pooled + c > pool_room) pool_room *= 2;
                all = realloc(all, pool_room * sizeof(double));
            }
            for (long x = 0; x < c; x++) {
                s += (*wait)[x];
                all[pooled++] = (*wait)[x];
                int j = period_of((*arrival)[x]);
                per_w[j][n] += (*wait)[x];
                per_c[j][n] += 1.0;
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
        done = n >= PILOT && e.half_width <= epsilon(e.mean);
        if (per_period)
            for (int j = 0; j < 3; j++) {
                ep[j] = estimate(per_w[j], per_c[j], n);
                done = done && ep[j].half_width <= epsilon(ep[j].mean);
            }
    }
    DaysTV r;
    Days d = {n, e, mean_of(day_mean, n), mean_of(queue, n), half_width(queue, n), mean_of(util, n),
              half_width(util, n), mean_of(over, n), half_width(over, n), 0.0, 0.0};
    d.p90 = percentile(all, pooled, 0.90);
    d.p95 = percentile(all, pooled, 0.95);
    r.day = d;
    double total = 0.0;
    for (long i = 0; i < n; i++) total += day_c[i];
    for (int j = 0; j < 3; j++) {
        r.period[j] = estimate(per_w[j], per_c[j], n);
        double cj = 0.0;
        for (long i = 0; i < n; i++) cj += per_c[j][i];
        r.share[j] = cj / total;
        free(per_w[j]);
        free(per_c[j]);
    }
    free(day_w);
    free(day_c);
    free(day_mean);
    free(queue);
    free(util);
    free(over);
    free(all);
    return r;
}

static void scenario5(double p, const Service *law, double rho, int k, int *stream, FILE *periods, FILE *days,
                      FILE *curve, double **arrival, double **wait, long *cap)
{
    double mu = 60.0 / MEAN_SERVICE_MIN, lambda_bar = rho * k * mu, T = T_STAGE34;
    Stream arr = make_stream((*stream)++), srv = make_stream((*stream)++);
    int example = curve && law->law == EXPONENTIAL && rho == 0.70 && k == 2;
    int slots = (int)(T * mu);
    double slot_sum[200] = {0}, slot_count[200] = {0};
    DaysTV r = replicate_tv(k, lambda_bar, p, mu, law, T, &arr, &srv, arrival, wait, cap,
                            example ? slot_sum : NULL, example ? slot_count : NULL, slots, 1);
    Days d = r.day;
    fprintf(days, "%.1f,%s,%.2f,%.2f,%d,%ld,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f,%.5f\n", p,
            LAW_NAME[law->law], law->cv2, rho, k, d.days, 60 * d.wait.mean, 60 * d.wait.half_width, d.queue,
            d.queue_hw, d.util, d.util_hw, 60 * d.overtime, 60 * d.overtime_hw, 60 * d.p90, 60 * d.p95);
    double ec_period[3];
    for (int j = 0; j < 3; j++) {
        double lambda_j = rate_factor(j, p) * lambda_bar, rho_j = lambda_j / (k * mu);
        double des = r.period[j].mean, hw = r.period[j].half_width;
        int steady = rho_j < 1.0;
        ec_period[j] = steady ? erlang_c_wait(k, lambda_j, mu) : NAN;
        if (steady) {
            double ec = ec_period[j], mg = ec * (1.0 + law->cv2) / 2.0;
            double e_ec = 100.0 * (ec - des) / des, e_mg = 100.0 * (mg - des) / des;
            printf(" %.1f %-11s %.2f %d  %-11s  rho_j=%.3f  %5ld  %7.3f +/- %5.3f  %8.3f  %8.3f  %+8.1f%%  %+8.1f%%\n", p,
                   LAW_NAME[law->law], rho, k, PERIOD_NAME[j], rho_j, d.days, 60 * des, 60 * hw, 60 * ec, 60 * mg, e_ec,
                   e_mg);
            fprintf(periods, "%.1f,%s,%.2f,%.2f,%d,%s,%.1f,%.1f,%.3f,%.4f,yes,%.4f,%.4f,%ld,%.5f,%.5f,%.5f,%.5f,%.3f,%.3f\n",
                    p, LAW_NAME[law->law], law->cv2, rho, k, PERIOD_NAME[j], PERIOD_START[j], PERIOD_END[j],
                    rate_factor(j, p), rho_j, r.share[j], expected_share(j, p), d.days, 60 * des, 60 * hw, 60 * ec,
                    60 * mg, e_ec, e_mg);
        } else {
            printf(" %.1f %-11s %.2f %d  %-11s  rho_j=%.3f  %5ld  %7.3f +/- %5.3f   no steady state (rho_j >= 1)\n", p,
                   LAW_NAME[law->law], rho, k, PERIOD_NAME[j], rho_j, d.days, 60 * des, 60 * hw);
            fprintf(periods, "%.1f,%s,%.2f,%.2f,%d,%s,%.1f,%.1f,%.3f,%.4f,no,%.4f,%.4f,%ld,%.5f,%.5f,,,,\n", p,
                    LAW_NAME[law->law], law->cv2, rho, k, PERIOD_NAME[j], PERIOD_START[j], PERIOD_END[j],
                    rate_factor(j, p), rho_j, r.share[j], expected_share(j, p), d.days, 60 * des, 60 * hw);
        }
    }
    if (example)
        for (int s = 0; s < slots; s++) {
            double minute = (s + 0.5) * 60.0 * T / slots;
            double ec = ec_period[period_of(minute / 60.0)];
            if (isnan(ec))
                fprintf(curve, "%.1f,%.1f,%.5f,NA\n", p, minute, 60 * slot_sum[s] / slot_count[s]);
            else
                fprintf(curve, "%.1f,%.1f,%.5f,%.5f\n", p, minute, 60 * slot_sum[s] / slot_count[s], 60 * ec);
        }
}

static void check_no_peak(FILE *csv, double **arrival, double **wait, long *cap)
{
    double mu = 60.0 / MEAN_SERVICE_MIN, mean = MEAN_SERVICE_MIN / 60.0;
    Service law = make_service(EXPONENTIAL, 1.0, mean);
    printf("CONTROL 3: p = 1 (no peak), exponential service, streams of Stage 2 (T = 7 h): same results as baseline.c\n");
    printf(" rho  k   days   DES (min)          baseline.c (min)  identical?\n");
    fprintf(csv, "rho,k,days,des_min,baseline_days,baseline_des_min,identical\n");
    int all = 1;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++) {
            int k = K[j], number = 1000 + 2 * (i * 9 + j * 3 + 1);
            double lambda = RHO[i] * k * mu;
            Stream a1 = make_stream(number), s1 = make_stream(number + 1);
            Stream a2 = make_stream(number), s2 = make_stream(number + 1);
            DaysTV mine = replicate_tv(k, lambda, 1.0, mu, &law, T_STAGE34, &a1, &s1, arrival, wait, cap, NULL, NULL, 0,
                                       0);
            Days base = replicate_days(k, lambda, mu, T_STAGE34, &a2, &s2, arrival, wait, cap, NULL, NULL, 0);
            int same = mine.day.days == base.days && mine.day.wait.mean == base.wait.mean && mine.day.p95 == base.p95;
            all &= same;
            printf(" %.2f %d  %5ld  %7.3f +/- %5.3f   %5ld  %7.3f      %s\n", RHO[i], k, mine.day.days,
                   60 * mine.day.wait.mean, 60 * mine.day.wait.half_width, base.days, 60 * base.wait.mean,
                   same ? "yes" : "NO");
            fprintf(csv, "%.2f,%d,%ld,%.5f,%ld,%.5f,%s\n", RHO[i], k, mine.day.days, 60 * mine.day.wait.mean, base.days,
                    60 * base.wait.mean, same ? "yes" : "no");
        }
    if (!all) {
        fprintf(stderr, "Control 3 failed: the procedures of stage5.c differ from baseline.c\n");
        exit(EXIT_FAILURE);
    }
}

#ifndef STAGE5_LIBRARY
int main(void)
{
    long cap = 1024;
    double *arrival = malloc(cap * sizeof(double)), *wait = malloc(cap * sizeof(double));
    double mean = MEAN_SERVICE_MIN / 60.0;
    FILE *c3 = fopen("control_no_peak.csv", "w");
    check_no_peak(c3, &arrival, &wait, &cap);
    fclose(c3);

    FILE *periods = fopen("stage5_periods.csv", "w"), *days = fopen("stage5_days.csv", "w");
    FILE *curve = fopen("stage5_example_curve.csv", "w");
    fprintf(periods, "p,law,cv2,rho,k,period,start_h,end_h,rate_factor,rho_period,steady_state,customer_share,"
                     "expected_share,days,des_min,half_width_min,erlang_c_min,mgk_min,erlang_c_error_pct,"
                     "mgk_error_pct\n");
    fprintf(days, "p,law,cv2,rho,k,days,des_day_min,half_width_min,queue_length,queue_length_hw,utilization,"
                  "utilization_hw,overtime_min,overtime_hw_min,p90_min,p95_min\n");
    fprintf(curve, "p,minute,des_wait_min,erlang_c_period_min\n");
    printf("\nSTAGE 5 (RQ2): time-varying demand, T = 7 h, peak 11:30-13:30. Formulas applied per period (pointwise"
           " stationary approach)\n");
    printf("   p law          rho k  period       rho_j        days  DES (min)        EC (min)  M/G/k (min)  EC error"
           "  M/G/k error\n");
    Service services[2] = {make_service(EXPONENTIAL, 1.0, mean), make_service(LOGNORMAL, 1.5, mean)};
    int stream = 5000;
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 2; b++)
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 3; j++)
                    scenario5(P_LEVELS[a], &services[b], RHO[i], K[j], &stream, periods, days, curve, &arrival,
                              &wait, &cap);
    fclose(periods);
    fclose(days);
    fclose(curve);
    free(arrival);
    free(wait);
    return 0;
}
#endif
