#define STAGE5_LIBRARY
#include "stage5.c"

#define KMAX_DES 48
static const double TAU[3] = {5.0, 2.5, 10.0};
static const double PERIOD_LENGTH[3] = {2.5, 2.0, 2.5};

static long simulate_staffed(const int kv[3], double lambda_bar, double p, double mu, const Service *law, double T,
                             Stream *arr, Stream *srv, double **arrival, double **wait, long *capacity)
{
    double busy_until[KMAX_DES];
    int kmax = kv[0];
    for (int j = 1; j < 3; j++)
        if (kv[j] > kmax) kmax = kv[j];
    for (int i = 0; i < kmax; i++) busy_until[i] = INFINITY;
    int kcur = kv[0], change = 1;
    long arrived = 0, started = 0;
    double next_arrival = next_arrival_time(arr, 0.0, lambda_bar, p);
    if (next_arrival > T) next_arrival = INFINITY;
    for (;;) {
        int g = 0;
        for (int i = 1; i < kmax; i++)
            if (busy_until[i] < busy_until[g]) g = i;
        if (isinf(next_arrival) && isinf(busy_until[g])) break;
        double next_change = change < 3 ? PERIOD_START[change] : INFINITY;
        if (next_change <= next_arrival && next_change <= busy_until[g]) {
            double now = next_change;
            kcur = kv[change++];
            for (int i = 0; i < kcur; i++)
                if (isinf(busy_until[i]) && started < arrived) {
                    (*wait)[started] = now - (*arrival)[started];
                    started++;
                    busy_until[i] = now + service_time(srv, law, mu);
                }
        } else if (next_arrival <= busy_until[g]) {
            double now = next_arrival;
            if (arrived == *capacity) {
                *capacity *= 2;
                *arrival = realloc(*arrival, *capacity * sizeof(double));
                *wait = realloc(*wait, *capacity * sizeof(double));
            }
            (*arrival)[arrived++] = now;
            for (int i = 0; i < kcur; i++)
                if (isinf(busy_until[i])) {
                    (*wait)[started++] = 0.0;
                    busy_until[i] = now + service_time(srv, law, mu);
                    break;
                }
            next_arrival = next_arrival_time(arr, now, lambda_bar, p);
            if (next_arrival > T) next_arrival = INFINITY;
        } else {
            double now = busy_until[g];
            if (g < kcur && started < arrived) {
                (*wait)[started] = now - (*arrival)[started];
                started++;
                busy_until[g] = now + service_time(srv, law, mu);
            } else {
                busy_until[g] = INFINITY;
            }
        }
    }
    return arrived;
}

static void staffed_days(const int kv[3], double lambda_bar, double p, double mu, const Service *law, int base, long n,
                         double tau_h, double **cust, double **good, double **arrival, double **wait, long *cap)
{
    Stream arr = make_stream(base), srv = make_stream(base + 1);
    for (long d = 0; d < n; d++) {
        long c = simulate_staffed(kv, lambda_bar, p, mu, law, T_STAGE34, &arr, &srv, arrival, wait, cap);
        for (int j = 0; j < 3; j++) cust[j][d] = good[j][d] = 0.0;
        for (long x = 0; x < c; x++) {
            int j = period_of((*arrival)[x]);
            cust[j][d] += 1.0;
            good[j][d] += (*wait)[x] <= tau_h;
        }
    }
}

#define P_MAX_DAYS_PEAK 100000

typedef struct {
    double p, hw;
} Share6;

static int near6(Share6 s) { return !isnan(s.p) && fabs(s.p - TARGET) <= s.hw; }

static long need6(Share6 s, long n, long cap_days)
{
    if (!near6(s)) return 0;
    double gap = fabs(s.p - TARGET);
    if (gap <= 0.0) return cap_days;
    double need = 1.1 * n * (s.hw / gap) * (s.hw / gap);
    return need > cap_days ? cap_days : (long)ceil(need);
}

typedef struct {
    int k[3];
    Share6 share[3], below[3];
    int repaired;
    int k_const;
    double const_share[3];
} PeakStaffing;

static void schedule_shares(const int kv[3], double lambda_bar, double p, double mu, const Service *law, int base, long n,
                            double tau_h, Share6 out[3], double **arrival, double **wait, long *cap)
{
    double *cust[3], *good[3];
    for (int j = 0; j < 3; j++) {
        cust[j] = malloc(n * sizeof(double));
        good[j] = malloc(n * sizeof(double));
    }
    staffed_days(kv, lambda_bar, p, mu, law, base, n, tau_h, cust, good, arrival, wait, cap);
    for (int j = 0; j < 3; j++) {
        Estimate e = estimate(good[j], cust[j], n);
        out[j].p = e.mean;
        out[j].hw = e.half_width;
        free(cust[j]);
        free(good[j]);
    }
}

static PeakStaffing peak_kD(double lambda_bar, double p, double mu, const Service *law, int base, long n, double tau_h,
                            double **arrival, double **wait, long *cap)
{
    double *cust[3], *good[3];
    for (int j = 0; j < 3; j++) {
        cust[j] = malloc(n * sizeof(double));
        good[j] = malloc(n * sizeof(double));
    }
    PeakStaffing r;
    int kv[3] = {1, 1, 1};
    for (int j = 0; j < 3; j++) {
        r.below[j].p = r.below[j].hw = NAN;
        for (kv[j] = 1; kv[j] <= KMAX_DES; kv[j]++) {
            for (int l = j + 1; l < 3; l++) kv[l] = kv[j];
            staffed_days(kv, lambda_bar, p, mu, law, base, n, tau_h, cust, good, arrival, wait, cap);
            Estimate e = estimate(good[j], cust[j], n);
            if (e.mean >= TARGET) break;
            r.below[j].p = e.mean;
            r.below[j].hw = e.half_width;
        }
        if (kv[j] > KMAX_DES) {
            fprintf(stderr, "more than %d tellers needed\n", KMAX_DES);
            exit(EXIT_FAILURE);
        }
    }

    r.repaired = 0;
    for (;;) {
        staffed_days(kv, lambda_bar, p, mu, law, base, n, tau_h, cust, good, arrival, wait, cap);
        int failing = -1;
        for (int j = 0; j < 3 && failing < 0; j++)
            if (estimate(good[j], cust[j], n).mean < TARGET) failing = j;
        if (failing < 0) break;
        kv[failing]++;
        r.repaired++;
    }
    for (int j = 0; j < 3; j++) {
        Estimate e = estimate(good[j], cust[j], n);
        r.k[j] = kv[j];
        r.share[j].p = e.mean;
        r.share[j].hw = e.half_width;
    }

    for (r.k_const = 1; r.k_const <= KMAX_DES; r.k_const++) {
        int kc[3] = {r.k_const, r.k_const, r.k_const}, ok = 1;
        staffed_days(kc, lambda_bar, p, mu, law, base, n, tau_h, cust, good, arrival, wait, cap);
        for (int j = 0; j < 3; j++) {
            r.const_share[j] = estimate(good[j], cust[j], n).mean;
            ok = ok && r.const_share[j] >= TARGET;
        }
        if (ok) break;
    }
    for (int j = 0; j < 3; j++) {
        free(cust[j]);
        free(good[j]);
    }
    return r;
}

static const char *category(int same, int meets, double dTH)
{
    if (same) return "same";
    if (!meets) return "insufficient";
    return dTH > 0.0 ? "additional" : "meets_with_fewer_or_equal";
}

static void one_period(FILE *out)
{
    FILE *in = fopen("stage6_kD.csv", "r");
    if (!in) {
        fprintf(stderr, "stage6_kD.csv not found: run stage6_kD first\n");
        exit(EXIT_FAILURE);
    }
    char line[1024];
    double mu = 60.0 / MEAN_SERVICE_MIN, worst = 0.0;
    if (!fgets(line, sizeof line, in)) exit(EXIT_FAILURE);
    fprintf(out, "stage,law,cv2,rho,k,T,tau_min,days,days_mean_rule,extended,k_F,P_formula_at_kF,k_D,P_DES_at_kD,"
                 "P_DES_at_kD_hw,P_DES_at_kD_minus_1,P_DES_at_kD_minus_1_hw,P_DES_at_kF,P_DES_at_kF_hw,kF_meets_target,"
                 "unresolved,category,delta_TH\n");
    printf("STAGES 2-4 (one period): k^F (Erlang C) vs k^D (DES); Delta TH = (k^F - k^D) T teller-hours per day;\n"
           "the Erlang C staffing k^F is evaluated with the DES on the same days\n");
    while (fgets(line, sizeof line, in)) {
        char law[32], kD_text[32], border[8], extended[8];
        int stage, k, kF_file;
        double cv2, rho, T, tau;
        long days, days_mean;
        double v[8], pf, pf_hw;
        if (sscanf(line,
                   "%d,%31[^,],%lf,%lf,%d,%lf,%lf,%ld,%31[^,],%lf,%lf,%lf,%lf,%lf,%lf,%lf,%lf,%7[^,],%ld,%7[^,],%d,%lf,%lf",
                   &stage, law, &cv2, &rho, &k, &T, &tau, &days, kD_text, &v[0], &v[1], &v[2], &v[3], &v[4], &v[5],
                   &v[6], &v[7], border, &days_mean, extended, &kF_file, &pf, &pf_hw) != 23) {
            fprintf(stderr, "cannot read: %s", line);
            exit(EXIT_FAILURE);
        }
        int kD = atoi(kD_text);
        double lambda = rho * k * mu, m;
        int kF = formula_tellers(lambda, mu, tau / 60.0);
        if (kF != kF_file) {
            fprintf(stderr, "k_F differs between stage6_kD.csv and stage6\n");
            exit(EXIT_FAILURE);
        }
        double tail = mmk_wait_tail(kF, lambda, mu, tau / 60.0, &m);
        double check = fabs(m - erlang_c_wait(kF, lambda, mu)) / erlang_c_wait(kF, lambda, mu);
        if (check > worst) worst = check;
        double dTH = (kF - kD) * T;
        int meets = pf >= TARGET;
        const char *cat = category(kF == kD, meets, dTH);
        printf(" %d %-11s %.2f %.2f %d %4.1f tau=%4.1f  days=%6ld  k_F=%d (Erlang C P=%.3f, DES P=%.4f+/-%.4f)  k_D=%d  "
               "dTH=%+5.1f  %s%s\n",
               stage, law, cv2, rho, k, T, tau, days, kF, 1.0 - tail, pf, pf_hw, kD, dTH, cat,
               border[0] == 'y' ? " (unresolved)" : "");
        fprintf(out, "%d,%s,%.2f,%.2f,%d,%.0f,%.1f,%ld,%ld,%s,%d,%.4f,%d,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%s,%s,%.1f\n",
                stage, law, cv2, rho, k, T, tau, days, days_mean, extended, kF, 1.0 - tail, kD, v[0], v[1], v[2], v[3],
                pf, pf_hw, meets ? "yes" : "no", border, cat, dTH);
    }
    fclose(in);
    printf("CONTROL: mean of the waiting-time distribution vs Erlang C wait, largest relative difference = %.1e\n",
           worst);
    if (worst > 1e-6) {
        fprintf(stderr, "control failed\n");
        exit(EXIT_FAILURE);
    }
}

static long peak_days_needed(const PeakStaffing *s, const Share6 ec[3], long n, int *near)
{
    long need = 0;
    *near = 0;
    for (int j = 0; j < 3; j++) {
        Share6 c[3] = {s->share[j], s->below[j], ec[j]};
        for (int x = 0; x < 3; x++)
            if (near6(c[x])) {
                *near = 1;
                long m = need6(c[x], n, P_MAX_DAYS_PEAK);
                if (m > need) need = m;
            }
    }
    return need;
}

int main(void)
{
    long cap = 1024;
    double *arrival = malloc(cap * sizeof(double)), *wait = malloc(cap * sizeof(double));
    FILE *single = fopen("stage6_decision.csv", "w");
    one_period(single);
    fclose(single);

    double mu = 60.0 / MEAN_SERVICE_MIN, mean = MEAN_SERVICE_MIN / 60.0;
    Service services[2] = {make_service(EXPONENTIAL, 1.0, mean), make_service(LOGNORMAL, 1.5, mean)};
    FILE *peak = fopen("stage6_peak.csv", "w");
    fprintf(peak, "p,law,cv2,rho,k,tau_min,days,days_mean_rule,extended,kF_before,kF_peak,kF_after,kD_before,kD_peak,"
                  "kD_after,P_before,P_before_hw,P_peak,P_peak_hw,P_after,P_after_hw,PF_before,PF_before_hw,PF_peak,"
                  "PF_peak_hw,PF_after,PF_after_hw,kF_meets_target,unresolved,repaired_tellers,category,delta_TH,"
                  "kF_constant,kD_constant,delta_TH_constant,Pbelow_before,Pbelow_before_hw,Pbelow_peak,Pbelow_peak_hw,"
                  "Pbelow_after,Pbelow_after_hw\n");
    printf("\nSTAGE 5 SCENARIOS (peak 11:30-13:30): tellers per period (before, peak, after); "
           "Delta TH = sum_j (k^F_j - k^D_j) L_j;\nPF = share served within tau by the Erlang C schedule in the DES\n");
    for (int a = 0; a < 3; a++)
        for (int b = 0; b < 2; b++)
            for (int i = 0; i < 4; i++)
                for (int j = 0; j < 3; j++) {
                    int k = K[j], base = 5000 + 2 * (((a * 2 + b) * 4 + i) * 3 + j);
                    double p = P_LEVELS[a], lambda_bar = RHO[i] * k * mu;
                    Stream s1 = make_stream(base), s2 = make_stream(base + 1);
                    DaysTV r = replicate_tv(k, lambda_bar, p, mu, &services[b], T_STAGE34, &s1, &s2, &arrival, &wait,
                                            &cap, NULL, NULL, 0, 1);
                    long n_mean = r.day.days;
                    for (int t = 0; t < 3; t++) {
                        double tau_h = TAU[t] / 60.0, dTH = 0.0;
                        int kF[3];
                        for (int l = 0; l < 3; l++) kF[l] = formula_tellers(rate_factor(l, p) * lambda_bar, mu, tau_h);
                        long n = n_mean;
                        int near = 0, near_first = -1;
                        PeakStaffing s;
                        Share6 ec[3];
                        for (;;) {
                            s = peak_kD(lambda_bar, p, mu, &services[b], base, n, tau_h, &arrival, &wait, &cap);
                            schedule_shares(kF, lambda_bar, p, mu, &services[b], base, n, tau_h, ec, &arrival, &wait,
                                            &cap);
                            long need = peak_days_needed(&s, ec, n, &near);
                            if (near_first < 0) near_first = near;
                            if (!near || n >= P_MAX_DAYS_PEAK) break;
                            long next = 2 * n > need ? 2 * n : need;
                            n = next > P_MAX_DAYS_PEAK ? P_MAX_DAYS_PEAK : next;
                        }
                        int same = 1, meets = 1;
                        for (int l = 0; l < 3; l++) {
                            dTH += (kF[l] - s.k[l]) * PERIOD_LENGTH[l];
                            same = same && kF[l] == s.k[l];
                            meets = meets && ec[l].p >= TARGET;
                        }
                        const char *cat = category(same, meets, dTH);
                        int kF_const = kF[0];
                        for (int l = 1; l < 3; l++)
                            if (kF[l] > kF_const) kF_const = kF[l];
                        double dTH_const = (kF_const - s.k_const) * T_STAGE34;
                        printf(" p=%.1f %-11s %.2f %d tau=%4.1f days=%6ld (%5ld)  k_F=(%d,%d,%d)  k_D=(%d,%d,%d)  "
                               "P=(%.3f,%.3f,%.3f)  PF=(%.3f,%.3f,%.3f)  dTH=%+5.1f  %s%s%s  constant: k_F=%d k_D=%d "
                               "dTH=%+5.1f\n",
                               p, LAW_NAME[services[b].law], RHO[i], k, TAU[t], n, n_mean, kF[0], kF[1], kF[2], s.k[0],
                               s.k[1], s.k[2], s.share[0].p, s.share[1].p, s.share[2].p, ec[0].p, ec[1].p, ec[2].p, dTH,
                               cat, near ? " (unresolved)" : "", s.repaired ? " (repaired)" : "", kF_const, s.k_const,
                               dTH_const);
                        fprintf(peak, "%.1f,%s,%.2f,%.2f,%d,%.1f,%ld,%ld,%s,%d,%d,%d,%d,%d,%d,%.4f,%.4f,%.4f,%.4f,%.4f,"
                                      "%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%s,%d,%s,%.1f,%d,%d,%.1f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f\n",
                                p, LAW_NAME[services[b].law], services[b].cv2, RHO[i], k, TAU[t], n, n_mean,
                                near_first ? "yes" : "no", kF[0], kF[1], kF[2], s.k[0], s.k[1], s.k[2], s.share[0].p,
                                s.share[0].hw, s.share[1].p, s.share[1].hw, s.share[2].p, s.share[2].hw, ec[0].p,
                                ec[0].hw, ec[1].p, ec[1].hw, ec[2].p, ec[2].hw, meets ? "yes" : "no",
                                near ? "yes" : "no", s.repaired, cat, dTH, kF_const, s.k_const, dTH_const, s.below[0].p,
                                s.below[0].hw, s.below[1].p, s.below[1].hw, s.below[2].p, s.below[2].hw);
                        fflush(stdout);
                    }
                }
    fclose(peak);
    free(arrival);
    free(wait);
    return 0;
}
