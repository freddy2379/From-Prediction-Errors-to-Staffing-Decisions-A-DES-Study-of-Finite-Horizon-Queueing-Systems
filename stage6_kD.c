#define STAGES34_LIBRARY
#include "stages34.c"

#define K_MAX 8
#define P_MAX_DAYS 100000
static const double TAU_MIN[3] = {5.0, 2.5, 10.0};

typedef struct {
    double p, hw;
} Share;

static void days_with_k(int kk, double lambda, double mu, const Service *law, double T, int base, long n,
                        double *customers, double **good_out, double **arrival, double **wait, long *cap)
{
    Stream arr = make_stream(base), srv = make_stream(base + 1);
    for (long d = 0; d < n; d++) {
        long c = simulate_law(kk, lambda, mu, law, T, &arr, &srv, arrival, wait, cap, NULL);
        customers[d] = (double)c;
        for (int t = 0; t < 3; t++) {
            long ok = 0;
            for (long x = 0; x < c; x++) ok += (*wait)[x] <= TAU_MIN[t] / 60.0;
            good_out[t][d] = (double)ok;
        }
    }
}

static Share share_of(const double *good, const double *customers, long n)
{
    Estimate e = estimate(good, customers, n);
    Share s = {e.mean, e.half_width};
    return s;
}

static int near_target(Share s) { return !isnan(s.p) && fabs(s.p - TARGET) <= s.hw; }

static long days_needed(Share s, long n)
{
    if (!near_target(s)) return 0;
    double gap = fabs(s.p - TARGET);
    if (gap <= 0.0) return P_MAX_DAYS;
    double need = 1.1 * n * (s.hw / gap) * (s.hw / gap);
    return need > P_MAX_DAYS ? P_MAX_DAYS : (long)ceil(need);
}

typedef struct {
    int kD[3];
    Share all[3][K_MAX + 1], paired[3];
} Search;

static Search search_kD(double lambda, double mu, const Service *law, double T, int base, long n, int k,
                        const int kF[3], double **arrival, double **wait, long *cap)
{
    Search r;
    double *cust = malloc(n * sizeof(double)), *prev_cust = malloc(n * sizeof(double));
    double *good[3], *prev[3], *diff = malloc(n * sizeof(double));
    for (int t = 0; t < 3; t++) {
        good[t] = malloc(n * sizeof(double));
        prev[t] = malloc(n * sizeof(double));
        r.kD[t] = 0;
        r.paired[t].p = r.paired[t].hw = NAN;
        for (int kk = 0; kk <= K_MAX; kk++) r.all[t][kk].p = r.all[t][kk].hw = NAN;
    }
    int last = k;
    for (int t = 0; t < 3; t++)
        if (kF[t] > last) last = kF[t];
    for (int kk = 1; kk <= K_MAX; kk++) {
        days_with_k(kk, lambda, mu, law, T, base, n, cust, good, arrival, wait, cap);
        int all_found = 1;
        for (int t = 0; t < 3; t++) {
            r.all[t][kk] = share_of(good[t], cust, n);
            if (r.kD[t] == 0 && r.all[t][kk].p >= TARGET) {
                r.kD[t] = kk;
                if (kk > 1) {
                    for (long d = 0; d < n; d++) diff[d] = good[t][d] - prev[t][d];
                    r.paired[t] = share_of(diff, cust, n);
                }
            }
            all_found &= r.kD[t] > 0;
        }
        if (all_found && kk >= last) break;
        for (long d = 0; d < n; d++) prev_cust[d] = cust[d];
        for (int t = 0; t < 3; t++)
            for (long d = 0; d < n; d++) prev[t][d] = good[t][d];
    }
    free(cust);
    free(prev_cust);
    free(diff);
    for (int t = 0; t < 3; t++) {
        free(good[t]);
        free(prev[t]);
    }
    return r;
}

static long decisive_days(const Search *r, const int kF[3], long n, int *near)
{
    long need = 0;
    *near = 0;
    for (int t = 0; t < 3; t++) {
        int cand[3] = {r->kD[t], r->kD[t] - 1, kF[t]};
        for (int c = 0; c < 3; c++) {
            if (cand[c] < 1 || cand[c] > K_MAX) continue;
            Share s = r->all[t][cand[c]];
            if (near_target(s)) {
                *near = 1;
                long m = days_needed(s, n);
                if (m > need) need = m;
            }
        }
    }
    return need;
}

static void scenario6(FILE *csv, int stage, const Service *law, double rho, int k, double T, int base,
                      double **arrival, double **wait, long *cap)
{
    double mu = 60.0 / MEAN_SERVICE_MIN, lambda = rho * k * mu;
    int kF[3];
    for (int t = 0; t < 3; t++) kF[t] = formula_tellers(lambda, mu, TAU_MIN[t] / 60.0);

    Stream a0 = make_stream(base), s0 = make_stream(base + 1);
    Days d0 = replicate_law(k, lambda, mu, law, T, &a0, &s0, arrival, wait, cap);
    long n_mean = d0.days, n = n_mean;
    int near_first = 0, near = 0;
    Search r = search_kD(lambda, mu, law, T, base, n, k, kF, arrival, wait, cap);
    decisive_days(&r, kF, n, &near_first);
    for (;;) {
        long need = decisive_days(&r, kF, n, &near);
        if (!near || n >= P_MAX_DAYS) break;
        long next = 2 * n > need ? 2 * n : need;
        if (next > P_MAX_DAYS) next = P_MAX_DAYS;
        n = next;
        r = search_kD(lambda, mu, law, T, base, n, k, kF, arrival, wait, cap);
    }

    for (int t = 0; t < 3; t++) {
        int kD = r.kD[t];
        Share at = kD ? r.all[t][kD] : (Share){NAN, NAN};
        Share below = kD > 1 ? r.all[t][kD - 1] : (Share){NAN, NAN};
        Share original = r.all[t][k];
        Share atF = kF[t] <= K_MAX ? r.all[t][kF[t]] : (Share){NAN, NAN};
        int border = kD > 0 && (near_target(at) || near_target(below) || near_target(atF));
        printf(" %d %-11s %4.2f %.2f %d %4.1f  tau=%4.1f  days=%6ld (%5ld)  k_D=%s%d  P(k_D)=%.4f+/-%.4f  "
               "P(k_D-1)=%.4f+/-%.4f  k_F=%d  P(k_F)=%.4f+/-%.4f %s\n",
               stage, LAW_NAME[law->law], law->cv2, rho, k, T, TAU_MIN[t], n, n_mean, kD ? "" : ">",
               kD ? kD : K_MAX, at.p, at.hw, below.p, below.hw, kF[t], atF.p, atF.hw,
               border ? "unresolved" : "");
        char kd_text[24];
        if (kD) snprintf(kd_text, sizeof kd_text, "%d", kD);
        else snprintf(kd_text, sizeof kd_text, "more than %d", K_MAX);
        fprintf(csv, "%d,%s,%.2f,%.2f,%d,%.0f,%.1f,%ld,%s,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%.4f,%s,%ld,%s,%d,%.4f,%.4f\n",
                stage, LAW_NAME[law->law], law->cv2, rho, k, T, TAU_MIN[t], n, kd_text, at.p, at.hw, below.p,
                below.hw, r.paired[t].p, r.paired[t].hw, original.p, original.hw, border ? "yes" : "no", n_mean,
                near_first ? "yes" : "no", kF[t], atF.p, atF.hw);
    }
}

int main(void)
{
    long cap = 1024;
    double *arrival = malloc(cap * sizeof(double)), *wait = malloc(cap * sizeof(double));
    double mean = MEAN_SERVICE_MIN / 60.0;
    FILE *csv = fopen("stage6_kD.csv", "w");
    fprintf(csv, "stage,law,cv2,rho,k,T,tau_min,days,k_D,P_at_kD,P_at_kD_hw,P_at_kD_minus_1,P_at_kD_minus_1_hw,"
                 "paired_difference,paired_difference_hw,P_at_k,P_at_k_hw,borderline,days_mean_rule,extended,"
                 "k_F,P_at_kF,P_at_kF_hw\n");
    printf("STAGE 6 (part): k^D = smallest number of tellers for which the DES meets P(W_Q <= tau) >= 0.8;\n"
           "days are added until no 95%% interval of P at k^D - 1, k^D or k^F contains 0.8 (at most %d days)\n",
           P_MAX_DAYS);
    int base = 1000;
    Service expo = make_service(EXPONENTIAL, 1.0, mean);
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++)
            for (int m = 0; m < 3; m++, base += 2)
                scenario6(csv, 2, &expo, RHO[i], K[j], T_HOURS[m], base, &arrival, &wait, &cap);
    base = 3000;
    const double CV2[4] = {0.25, 0.5, 1.5, 2.0};
    for (int c = 0; c < 4; c++)
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 3; j++, base += 2) {
                Service g = make_service(GAMMA, CV2[c], mean);
                scenario6(csv, 3, &g, RHO[i], K[j], T_STAGE34, base, &arrival, &wait, &cap);
            }
    base = 4000;
    for (int i = 0; i < 4; i++)
        for (int j = 0; j < 3; j++) {
            Service laws[3] = {make_service(LOGNORMAL, 0.25, mean), make_service(TRIANGULAR, 0.25, mean),
                               make_service(LOGNORMAL, 1.5, mean)};
            for (int l = 0; l < 3; l++, base += 2)
                scenario6(csv, 4, &laws[l], RHO[i], K[j], T_STAGE34, base, &arrival, &wait, &cap);
        }
    fclose(csv);
    free(arrival);
    free(wait);
    return 0;
}
