#define main baseline_main
#include "baseline.c"
#undef main
#include <string.h>

#define MAXROWS 400
#define MAXCOLS 64
#define NF 7
static const char *FACTOR[NF] = {"rho", "k", "T", "C2", "p", "lognormal", "triangular"};

typedef struct {
    int n;
    double x[MAXROWS][NF], y[MAXROWS];
} Data;

static double code(double v, double lo, double hi) { return -1.0 + 2.0 * (v - lo) / (hi - lo); }

static void add_row(Data *d, double rho, int k, double T, double cv2, double p, const char *law, double y)
{
    double *x = d->x[d->n];
    x[0] = code(rho, 0.50, 0.95);
    x[1] = code(k, 2, 6);
    x[2] = code(T, 4, 10);
    x[3] = code(cv2, 0.25, 2.0);
    x[4] = code(p, 1.0, 2.0);
    x[5] = strcmp(law, "lognormal") == 0;
    x[6] = strcmp(law, "triangular") == 0;
    d->y[d->n++] = y;
}

typedef struct {
    int ncol, nrow;
    char head[40][48];
    char cell[MAXROWS * 3][40][48];
} Csv;

static int split(char *line, char out[][48])
{
    int n = 0;
    char *s = line;
    for (;;) {
        char *c = strchr(s, ',');
        size_t len = c ? (size_t)(c - s) : strcspn(s, "\r\n");
        if (len > 47) len = 47;
        memcpy(out[n], s, len);
        out[n][len] = 0;
        n++;
        if (!c) break;
        s = c + 1;
    }
    return n;
}

static Csv *read_csv(const char *name)
{
    FILE *f = fopen(name, "r");
    if (!f) {
        fprintf(stderr, "%s not found\n", name);
        exit(EXIT_FAILURE);
    }
    Csv *c = calloc(1, sizeof(Csv));
    char line[2048];
    if (!fgets(line, sizeof line, f)) exit(EXIT_FAILURE);
    c->ncol = split(line, c->head);
    while (fgets(line, sizeof line, f) && c->nrow < MAXROWS * 3) split(line, c->cell[c->nrow++]);
    fclose(f);
    return c;
}

static const char *get(const Csv *c, int r, const char *col)
{
    for (int j = 0; j < c->ncol; j++)
        if (strcmp(c->head[j], col) == 0) return c->cell[r][j];
    fprintf(stderr, "column %s not found\n", col);
    exit(EXIT_FAILURE);
}
static double num(const Csv *c, int r, const char *col) { return atof(get(c, r, col)); }

typedef struct {
    int p;
    char name[MAXCOLS][32];
    double b[MAXCOLS], se[MAXCOLS];
    double r2, adj_r2, rmse;
    int dropped;
    char dropped_names[512];
} Fit;

static Fit fit_metamodel(const Data *d)
{
    static double X[MAXCOLS][MAXROWS], Q[MAXCOLS][MAXROWS];
    char names[MAXCOLS][32];
    int ncol = 0, n = d->n;
    for (int r = 0; r < n; r++) X[0][r] = 1.0;
    strcpy(names[ncol++], "intercept");
    for (int m = 0; m < NF; m++) {
        for (int r = 0; r < n; r++) X[ncol][r] = d->x[r][m];
        strcpy(names[ncol++], FACTOR[m]);
    }
    for (int m = 0; m < NF; m++)
        for (int l = m + 1; l < NF; l++) {
            for (int r = 0; r < n; r++) X[ncol][r] = d->x[r][m] * d->x[r][l];
            snprintf(names[ncol++], 32, "%s x %s", FACTOR[m], FACTOR[l]);
        }

    static double R[MAXCOLS][MAXCOLS];
    int keep[MAXCOLS], p = 0;
    Fit f;
    f.dropped = 0;
    f.dropped_names[0] = 0;
    for (int c = 0; c < ncol; c++) {
        double v[MAXROWS], norm0 = 0.0, norm = 0.0;
        for (int r = 0; r < n; r++) {
            v[r] = X[c][r];
            norm0 += v[r] * v[r];
        }
        double rcol[MAXCOLS];
        for (int q = 0; q < p; q++) {
            double dot = 0.0;
            for (int r = 0; r < n; r++) dot += Q[q][r] * v[r];
            rcol[q] = dot;
            for (int r = 0; r < n; r++) v[r] -= dot * Q[q][r];
        }
        for (int r = 0; r < n; r++) norm += v[r] * v[r];
        if (norm0 == 0.0 || sqrt(norm) < 1e-8 * sqrt(norm0)) {
            f.dropped++;
            if (strlen(f.dropped_names) + strlen(names[c]) + 3 < sizeof f.dropped_names) {
                if (f.dropped_names[0]) strcat(f.dropped_names, "; ");
                strcat(f.dropped_names, names[c]);
            }
            continue;
        }
        norm = sqrt(norm);
        for (int q = 0; q < p; q++) R[q][p] = rcol[q];
        R[p][p] = norm;
        for (int q = p + 1; q < MAXCOLS; q++) R[q][p] = 0.0;
        for (int r = 0; r < n; r++) Q[p][r] = v[r] / norm;
        keep[p++] = c;
    }

    double qy[MAXCOLS], b[MAXCOLS];
    for (int q = 0; q < p; q++) {
        qy[q] = 0.0;
        for (int r = 0; r < n; r++) qy[q] += Q[q][r] * d->y[r];
    }
    for (int q = p - 1; q >= 0; q--) {
        double s = qy[q];
        for (int l = q + 1; l < p; l++) s -= R[q][l] * b[l];
        b[q] = s / R[q][q];
    }
    double ybar = 0.0, rss = 0.0, tss = 0.0;
    for (int r = 0; r < n; r++) ybar += d->y[r];
    ybar /= n;
    for (int r = 0; r < n; r++) {
        double yhat = 0.0;
        for (int q = 0; q < p; q++) yhat += b[q] * X[keep[q]][r];
        rss += (d->y[r] - yhat) * (d->y[r] - yhat);
        tss += (d->y[r] - ybar) * (d->y[r] - ybar);
    }
    double sigma2 = rss / (n - p);

    static double Ri[MAXCOLS][MAXCOLS];
    for (int c = 0; c < p; c++)
        for (int q = p - 1; q >= 0; q--) {
            double s = (q == c);
            for (int l = q + 1; l < p; l++) s -= R[q][l] * Ri[l][c];
            Ri[q][c] = s / R[q][q];
        }
    f.p = p;
    for (int q = 0; q < p; q++) {
        double v = 0.0;
        for (int l = 0; l < p; l++) v += Ri[q][l] * Ri[q][l];
        f.b[q] = b[q];
        f.se[q] = sqrt(sigma2 * v);
        strcpy(f.name[q], names[keep[q]]);
    }
    f.r2 = 1.0 - rss / tss;
    f.adj_r2 = 1.0 - (rss / (n - p)) / (tss / (n - 1));
    f.rmse = sqrt(sigma2);
    return f;
}

static void report(FILE *csv, const char *key, const char *model, const Data *d, const Fit *f)
{
    int order[MAXCOLS], m = 0;
    for (int q = 1; q < f->p; q++) order[m++] = q;
    for (int a = 0; a < m; a++)
        for (int b = a + 1; b < m; b++)
            if (fabs(f->b[order[b]]) > fabs(f->b[order[a]])) {
                int t = order[a];
                order[a] = order[b];
                order[b] = t;
            }
    double t = t_975(d->n - f->p);
    printf("\nMETAMODEL: %s  (%d scenarios, %d terms kept, R² = %.3f, adjusted R² = %.3f, residual sd = %.2f)\n", model,
           d->n, f->p, f->r2, f->adj_r2, f->rmse);
    printf(" terms that cannot be estimated with the staged design (removed): %s\n",
           f->dropped ? f->dropped_names : "none");
    printf(" intercept = %.2f\n rank  term                         coefficient    95%% half-width   significant\n",
           f->b[0]);
    fprintf(csv, "%s,intercept,0,%.4f,%.4f,%s,%d,%.4f,%.4f\n", key, f->b[0], t * f->se[0],
            fabs(f->b[0]) > t * f->se[0] ? "yes" : "no", d->n, f->r2, f->adj_r2);
    for (int a = 0; a < m; a++) {
        int q = order[a];
        int sig = fabs(f->b[q]) > t * f->se[q];
        printf(" %3d   %-26s %+10.3f      %8.3f        %s\n", a + 1, f->name[q], f->b[q], t * f->se[q], sig ? "yes" : "no");
        fprintf(csv, "%s,%s,%d,%.4f,%.4f,%s,%d,%.4f,%.4f\n", key, f->name[q], a + 1, f->b[q], t * f->se[q],
                sig ? "yes" : "no", d->n, f->r2, f->adj_r2);
    }
}

int main(void)
{
    FILE *csv = fopen("stage7_metamodel.csv", "w");
    fprintf(csv, "model,term,rank,coefficient,half_width_95,significant,scenarios,r2,adj_r2\n");
    Csv *s2 = read_csv("stage2.csv"), *s3 = read_csv("stage3.csv"), *s4 = read_csv("stage4.csv");
    static Data ec, mg;
    for (int r = 0; r < s2->nrow; r++) {
        double e = num(s2, r, "formula_minus_des_over_des_pct");
        add_row(&ec, num(s2, r, "rho"), (int)num(s2, r, "k"), num(s2, r, "T"), 1.0, 1.0, "gamma", e);
        add_row(&mg, num(s2, r, "rho"), (int)num(s2, r, "k"), num(s2, r, "T"), 1.0, 1.0, "gamma", e);
    }
    Csv *s34[2] = {s3, s4};
    for (int f = 0; f < 2; f++)
        for (int r = 0; r < s34[f]->nrow; r++) {
            const Csv *c = s34[f];
            add_row(&ec, num(c, r, "rho"), (int)num(c, r, "k"), num(c, r, "T"), num(c, r, "cv2"), 1.0,
                    get(c, r, "law"), num(c, r, "erlang_c_error_pct"));
            add_row(&mg, num(c, r, "rho"), (int)num(c, r, "k"), num(c, r, "T"), num(c, r, "cv2"), 1.0,
                    get(c, r, "law"), num(c, r, "mgk_error_pct"));
        }
    Fit fe = fit_metamodel(&ec), fm = fit_metamodel(&mg);
    report(csv, "EC_error", "Erlang C relative error (%), Stages 2-4", &ec, &fe);
    report(csv, "MG_error", "M/G/k relative error (%), Stages 2-4", &mg, &fm);

    Csv *d6 = read_csv("stage6_decision.csv"), *p6 = read_csv("stage6_peak.csv");
    const double TAUS[3] = {5.0, 2.5, 10.0};
    for (int t = 0; t < 3; t++) {
        static Data dth;
        dth.n = 0;
        for (int r = 0; r < d6->nrow; r++)
            if (num(d6, r, "tau_min") == TAUS[t])
                add_row(&dth, num(d6, r, "rho"), (int)num(d6, r, "k"), num(d6, r, "T"), num(d6, r, "cv2"), 1.0,
                        get(d6, r, "law"), num(d6, r, "delta_TH"));
        for (int r = 0; r < p6->nrow; r++)
            if (num(p6, r, "tau_min") == TAUS[t])
                add_row(&dth, num(p6, r, "rho"), (int)num(p6, r, "k"), 7.0, num(p6, r, "cv2"), num(p6, r, "p"),
                        get(p6, r, "law"), num(p6, r, "delta_TH"));
        Fit fd = fit_metamodel(&dth);
        char model[96], key[32];
        snprintf(model, sizeof model, "Delta TH (teller-hours per day), Stages 2-5, tau = %.1f min", TAUS[t]);
        snprintf(key, sizeof key, "DTH_tau_%.1f", TAUS[t]);
        report(csv, key, model, &dth, &fd);
    }
    fclose(csv);
    return 0;
}
