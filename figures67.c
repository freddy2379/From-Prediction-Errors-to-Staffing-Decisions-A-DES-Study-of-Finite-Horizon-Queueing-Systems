#define main figures_main
#include "figures.c"
#undef main

typedef struct {
    int rows, cols;
    char head[40][64];
    char (*cell)[40][64];
} Big;

static Big read_big(const char *name)
{
    Big t = {0, 0, {{0}}, NULL};
    FILE *f = fopen(name, "r");
    if (!f) {
        printf("cannot open %s: run ./stage6 and ./stage7 first\n", name);
        exit(1);
    }
    char line[2048];
    int room = 0;
    while (fgets(line, sizeof line, f)) {
        line[strcspn(line, "\r\n")] = 0;
        char cells[40][64];
        int col = 0;
        const char *start = line;
        for (const char *c = line;; c++)
            if (*c == ',' || *c == 0) {
                int len = (int)(c - start);
                snprintf(cells[col], 64, "%.*s", len < 63 ? len : 63, start);
                col++;
                if (*c == 0 || col == 40) break;
                start = c + 1;
            }
        if (t.cols == 0) {
            t.cols = col;
            memcpy(t.head, cells, sizeof cells);
            continue;
        }
        if (t.rows == room) {
            room = room ? 2 * room : 256;
            t.cell = realloc(t.cell, room * sizeof *t.cell);
        }
        memcpy(t.cell[t.rows++], cells, sizeof cells);
    }
    fclose(f);
    return t;
}

static const char *cell(const Big *t, int r, const char *name)
{
    for (int c = 0; c < t->cols; c++)
        if (strcmp(t->head[c], name) == 0) return t->cell[r][c];
    printf("column %s not found\n", name);
    exit(1);
}

static const double OVER[3] = {0.063, 0.259, 0.506}, SAME[3] = {0.80, 0.80, 0.80};

static void stacked_bar(cairo_t *cr, double x0, double y, double width, double height, const int n[3], int total)
{
    const double *c[3] = {ORANGE, SAME, OVER};
    double x = x0;
    for (int s = 0; s < 3; s++) {
        double w = width * n[s] / total;
        color(cr, c[s]);
        cairo_rectangle(cr, x, y, w, height);
        cairo_fill(cr);
        if (n[s] > 0) {
            char l[16];
            snprintf(l, sizeof l, "%d", n[s]);
            if (s == 2) cairo_set_source_rgb(cr, 1, 1, 1);
            else color(cr, INK);
            if (w > 22) text(cr, x + w / 2, y + height / 2 + 6, l, 15, 0.5, 1);
        }
        x += w;
    }
}

static void figure10(void)
{
    Big d = read_big("stage6_decision.csv"), p = read_big("stage6_peak.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1800, 700, &cr);
    color(cr, INK);
    text(cr, 900, 40, "Stage 6 (RQ3): does Erlang C recommend the same number of tellers as the DES?"
                      "  Target: 80% of customers wait at most 5 min", 22, 0.5, 1);
    text(cr, 900, 70, "Number of scenarios in which Erlang C recommends fewer, the same number of, or more tellers"
                      " than the DES reference", 15, 0.5, 0);

    const char *left_label[4] = {"Stage 2: finite day, exponential", "Stage 3: variability C² (gamma)",
                                 "Stage 4: shape (lognormal, triangular)", "Stage 5: lunch peak (whole day)"};
    int left[4][3] = {{0}}, left_total[4] = {0};
    for (int r = 0; r < d.rows; r++) {
        if (strcmp(cell(&d, r, "tau_min"), "5.0") != 0) continue;
        int g = atoi(cell(&d, r, "stage")) - 2;
        double v = atof(cell(&d, r, "delta_TH"));
        left[g][v < 0 ? 0 : (v == 0 ? 1 : 2)]++;
        left_total[g]++;
    }
    for (int r = 0; r < p.rows; r++) {
        if (strcmp(cell(&p, r, "tau_min"), "5.0") != 0) continue;
        double v = atof(cell(&p, r, "delta_TH"));
        left[3][v < 0 ? 0 : (v == 0 ? 1 : 2)]++;
        left_total[3]++;
    }
    color(cr, INK);
    text(cr, 60, 140, "(a) By stage: sign of the staffing disagreement Delta TH", 18, 0.0, 1);
    for (int g = 0; g < 4; g++) {
        char l[96];
        snprintf(l, sizeof l, "%s (%d)", left_label[g], left_total[g]);
        color(cr, INK);
        text(cr, 60, 195 + g * 120, l, 15, 0.0, 0);
        stacked_bar(cr, 60, 210 + g * 120, 760, 46, left[g], left_total[g]);
    }

    const char *period[3] = {"before", "peak", "after"};
    const char *right_label[3] = {"Before the peak (9:00-11:30)", "During the peak (11:30-13:30)",
                                  "After the peak (13:30-16:00)"};
    int right[3][3] = {{0}}, right_total[3] = {0};
    for (int r = 0; r < p.rows; r++) {
        if (strcmp(cell(&p, r, "tau_min"), "5.0") != 0) continue;
        for (int j = 0; j < 3; j++) {
            char f[32], g[32];
            snprintf(f, sizeof f, "kF_%s", period[j]);
            snprintf(g, sizeof g, "kD_%s", period[j]);
            int diff = atoi(cell(&p, r, f)) - atoi(cell(&p, r, g));
            right[j][diff < 0 ? 0 : (diff == 0 ? 1 : 2)]++;
            right_total[j]++;
        }
    }
    color(cr, INK);
    text(cr, 960, 140, "(b) Stage 5, period by period (72 scenarios)", 18, 0.0, 1);
    for (int j = 0; j < 3; j++) {
        color(cr, INK);
        text(cr, 960, 195 + j * 120, right_label[j], 15, 0.0, 0);
        stacked_bar(cr, 960, 210 + j * 120, 760, 46, right[j], right_total[j]);
    }

    const double *c[3] = {ORANGE, SAME, OVER};
    const char *name[3] = {"Erlang C: fewer tellers", "same number of tellers",
                           "Erlang C: more tellers"};
    for (int k = 0; k < 3; k++) {
        color(cr, c[k]);
        cairo_rectangle(cr, 960 + 0 * k, 590 + k * 34, 26, 20);
        cairo_fill(cr);
        color(cr, INK);
        text(cr, 996, 606 + k * 34, name[k], 15, 0.0, 0);
    }
    save_image(s, cr, "fig10_stage6_decision.png");
    free(d.cell);
    free(p.cell);
}

static void coefficient_panel(cairo_t *cr, const Big *m, const char *model, double left, double top, const char *title,
                              double xmax, double step, int terms)
{
    color(cr, INK);
    text(cr, left - 230, top - 30, title, 18, 0.0, 1);
    Plot p = {cr, left, top, 520, terms * 52.0, -xmax, xmax, 0, terms};

    char l[32];
    for (double x = -xmax; x <= xmax + 1e-9; x += step) {
        cairo_set_source_rgb(cr, 0.91, 0.91, 0.91);
        cairo_set_line_width(cr, 1);
        cairo_move_to(cr, px(&p, x), top);
        cairo_line_to(cr, px(&p, x), top + p.height);
        cairo_stroke(cr);
        snprintf(l, sizeof l, step < 1 ? "%+.1f" : "%+.0f", x);
        if (fabs(x) < 1e-9) snprintf(l, sizeof l, "0");
        color(cr, INK);
        text(cr, px(&p, x), top + p.height + 20, l, 12, 0.5, 0);
    }
    cairo_set_source_rgb(cr, 0.4, 0.4, 0.4);
    cairo_set_line_width(cr, 1.5);
    cairo_move_to(cr, px(&p, 0), top);
    cairo_line_to(cr, px(&p, 0), top + p.height);
    cairo_stroke(cr);
    int shown = 0;
    for (int r = 0; r < m->rows && shown < terms; r++) {
        if (strcmp(cell(m, r, "model"), model) != 0 || strcmp(cell(m, r, "term"), "intercept") == 0) continue;
        double b = atof(cell(m, r, "coefficient")), h = atof(cell(m, r, "half_width_95"));
        int sig = strcmp(cell(m, r, "significant"), "yes") == 0;
        double y = top + (shown + 0.5) * 52.0;
        if (sig) color(cr, BLUE);
        else cairo_set_source_rgb(cr, 0.75, 0.84, 0.95);
        double x0 = px(&p, 0), x1 = px(&p, b);
        cairo_rectangle(cr, fmin(x0, x1), y - 15, fabs(x1 - x0), 30);
        cairo_fill(cr);
        color(cr, INK);
        cairo_set_line_width(cr, 1.6);
        double lo = px(&p, fmax(-xmax, b - h)), hi = px(&p, fmin(xmax, b + h));
        cairo_move_to(cr, lo, y);
        cairo_line_to(cr, hi, y);
        cairo_move_to(cr, lo, y - 6);
        cairo_line_to(cr, lo, y + 6);
        cairo_move_to(cr, hi, y - 6);
        cairo_line_to(cr, hi, y + 6);
        cairo_stroke(cr);
        char name[80];
        char term[64];
        int o = 0;
        for (const char *c = cell(m, r, "term"); *c && o < 60; c++) {
            if (*c == 'C' && c[1] == '2') {
                term[o++] = 'C';
                term[o++] = (char)0xC2;
                term[o++] = (char)0xB2;
                c++;
                continue;
            }
            term[o++] = *c;
        }
        term[o] = 0;
        snprintf(name, sizeof name, "%d. %s", shown + 1, term);
        text(cr, left - 12, y + 5, name, 14, 1.0, 0);
        shown++;
    }
    char r2[64] = "";
    for (int r = 0; r < m->rows; r++)
        if (strcmp(cell(m, r, "model"), model) == 0) {
            snprintf(r2, sizeof r2, "R² = %.2f (%s scenarios)", atof(cell(m, r, "r2")), cell(m, r, "scenarios"));
            break;
        }
    color(cr, INK);
    text(cr, left + 260, top + p.height + 48, r2, 14, 0.5, 0);
}

static void figure11(void)
{
    Big m = read_big("stage7_metamodel.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1800, 650, &cr);
    color(cr, INK);
    text(cr, 900, 40, "Stage 7: what drives the prediction error and the staffing disagreement? Metamodel,"
                      " factors coded from -1 (lowest) to +1 (highest level)", 21, 0.5, 1);
    text(cr, 900, 70, "8 largest coefficients; dark bar: significant (95% interval does not contain 0);"
                      " light bar: not significant; black line: 95% interval", 15, 0.5, 0);
    coefficient_panel(cr, &m, "EC_error", 330, 150,
                      "(a) Relative error of Erlang C (percentage points)", 80, 20, 8);
    coefficient_panel(cr, &m, "DTH_tau_5.0", 1220, 150,
                      "(b) Staffing disagreement Delta TH (teller-hours per day), tau = 5 min", 2.5, 0.5, 8);
    save_image(s, cr, "fig11_stage7_metamodel.png");
    free(m.cell);
}

#ifndef FIGURES67_LIBRARY
int main(void)
{
    figure10();
    figure11();
    return 0;
}
#endif
