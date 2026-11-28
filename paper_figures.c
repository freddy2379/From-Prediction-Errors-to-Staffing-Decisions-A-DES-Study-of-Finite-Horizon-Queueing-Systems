#define FIGURES67_LIBRARY
#include "figures67.c"

static double FS = 31, TS = 28;

static const double LIGHT[3] = {0.55, 0.75, 0.95}, DARK[3] = {0.04, 0.18, 0.42};
static const double RHO_COLOR[4][3] = {{0.62, 0.80, 0.97}, {0.33, 0.60, 0.90}, {0.13, 0.40, 0.75}, {0.04, 0.16, 0.40}};

static void axes(const Plot *p, double ystep, const char *yfmt, const char *ylabel, const char *xlabel)
{
    cairo_t *cr = p->cr;
    char l[32];
    for (double y = ceil(p->ymin / ystep - 1e-9) * ystep; y <= p->ymax + 1e-9; y += ystep) {
        cairo_set_source_rgb(cr, 0.90, 0.90, 0.90);
        cairo_set_line_width(cr, 1.5);
        cairo_move_to(cr, p->left, py(p, y));
        cairo_line_to(cr, p->left + p->width, py(p, y));
        cairo_stroke(cr);
        snprintf(l, sizeof l, yfmt, fabs(y) < 1e-9 ? 0.0 : y);
        color(cr, INK);
        text(cr, p->left - 10, py(p, y) + TS / 3, l, TS, 1.0, 0);
    }
    cairo_set_source_rgb(cr, 0.45, 0.45, 0.45);
    cairo_set_line_width(cr, 2);
    cairo_move_to(cr, p->left, p->top);
    cairo_line_to(cr, p->left, p->top + p->height);
    cairo_line_to(cr, p->left + p->width, p->top + p->height);
    cairo_stroke(cr);
    color(cr, INK);
    if (xlabel) text(cr, p->left + p->width / 2, p->top + p->height + 2.2 * FS, xlabel, FS, 0.5, 0);
    if (ylabel) {
        cairo_save(cr);
        cairo_translate(cr, p->left - 2.6 * TS, p->top + p->height / 2);
        cairo_rotate(cr, -M_PI / 2);
        text(cr, 0, 0, ylabel, FS, 0.5, 0);
        cairo_restore(cr);
    }
}

static void tick(const Plot *p, double x, const char *label)
{
    color(p->cr, INK);
    text(p->cr, px(p, x), p->top + p->height + 1.1 * FS, label, TS, 0.5, 0);
}

static void line_style(cairo_t *cr, const double c[3], double width, int dashed)
{
    color(cr, c);
    cairo_set_line_width(cr, width);
    double dash[2] = {18, 10};
    cairo_set_dash(cr, dash, dashed ? 2 : 0, 0);
}

static void curve(const Plot *p, const double *x, const double *y, int n, const double c[3], double width, int dashed)
{
    line_style(p->cr, c, width, dashed);
    int pen = 0;
    for (int i = 0; i < n; i++) {
        if (isnan(y[i])) {
            pen = 0;
            continue;
        }
        if (!pen) cairo_move_to(p->cr, px(p, x[i]), py(p, y[i]));
        else cairo_line_to(p->cr, px(p, x[i]), py(p, y[i]));
        pen = 1;
    }
    cairo_stroke(p->cr);
    cairo_set_dash(p->cr, NULL, 0, 0);
}

static void key(cairo_t *cr, double x, double y, const double c[3], int kind, const char *label)
{
    if (kind <= 1) {
        line_style(cr, c, 5, kind);
        cairo_move_to(cr, x, y - FS / 3);
        cairo_line_to(cr, x + 60, y - FS / 3);
        cairo_stroke(cr);
        cairo_set_dash(cr, NULL, 0, 0);
    } else if (kind == 2) {
        color(cr, c);
        cairo_arc(cr, x + 30, y - FS / 3, 9, 0, 2 * M_PI);
        cairo_fill(cr);
    } else {
        color(cr, c);
        cairo_rectangle(cr, x + 12, y - FS * 0.8, 36, FS * 0.8);
        cairo_fill(cr);
    }
    color(cr, INK);
    text(cr, x + 75, y, label, FS, 0.0, 0);
}

static void panel_label(cairo_t *cr, double x, double y, const char *s) { color(cr, INK); text(cr, x, y, s, FS, 0.0, 1); }

static void paper_example_day(void)
{
    Table t = read_csv("example_day_curve.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1050, 600, &cr);
    Plot p = {cr, 125, 25, 895, 480, 0, 7, 0, 15};
    axes(&p, 3, "%.0f", "Mean wait (min)", "Arrival time (hours after opening)");
    for (int h = 0; h <= 7; h++) {
        char l[8];
        snprintf(l, 8, "%d", h);
        tick(&p, h, l);
    }
    double x[MAX_ROWS], exact[MAX_ROWS], ec[2] = {value(&t, 0, "erlang_c_min"), value(&t, 0, "erlang_c_min")},
                                          ex[2] = {0, 7};
    for (int r = 0; r < t.rows; r++) {
        x[r] = value(&t, r, "minute") / 60.0;
        exact[r] = value(&t, r, "exact_wait_min");
    }
    curve(&p, ex, ec, 2, GREY, 5, 1);
    curve(&p, x, exact, t.rows, BLUE, 6, 0);
    for (int r = 0; r < t.rows; r++) dot(&p, x[r], value(&t, r, "des_wait_min"), 7, ORANGE);
    key(cr, 520, 330, GREY, 1, "Erlang C");
    key(cr, 520, 375, BLUE, 0, "exact (empty start)");
    key(cr, 520, 420, ORANGE, 2, "DES");
    save_image(s, cr, "paper_fig_example_day.png");
}

static void paper_stage2(void)
{
    Table t = read_csv("stage2.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1050, 640, &cr);
    const double rhos[4] = {0.50, 0.70, 0.85, 0.95};
    const char *rl[4] = {".50", ".70", ".85", ".95"};
    for (int panel = 0; panel < 2; panel++) {
        Plot p = {cr, 130 + panel * 485, 70, 400, 420, 0.45, 1.0, 0, 270};
        axes(&p, 50, "%.0f", panel == 0 ? "Error of Erlang C (%)" : NULL, NULL);
        for (int i = 0; i < 4; i++) tick(&p, rhos[i], rl[i]);
        panel_label(cr, p.left + 10, 45, panel == 0 ? "(a) T = 7 h" : "(b) k = 2");
        for (int g = 0; g < 3; g++) {
            double x[4], y[4];
            int n = 0;
            for (int r = 0; r < t.rows; r++) {
                int k = (int)value(&t, r, "k");
                double T = value(&t, r, "T");
                int ok = panel == 0 ? (T == 7.0 && k == 2 * (g + 1)) : (k == 2 && T == 4.0 + 3.0 * g);
                if (!ok) continue;
                x[n] = value(&t, r, "rho");
                y[n++] = value(&t, r, "formula_minus_exact_over_exact_pct");
            }
            const double *c = g == 0 ? LIGHT : (g == 1 ? BLUE : DARK);
            curve(&p, x, y, n, c, 6, 0);
            for (int i = 0; i < n; i++) dot(&p, x[i], y[i], 8, c);
        }
        const char *lab[2][3] = {{"k = 2", "k = 4", "k = 6"}, {"T = 4 h", "T = 7 h", "T = 10 h"}};
        for (int g = 0; g < 3; g++)
            key(cr, p.left + 15, 125 + g * 42, g == 0 ? LIGHT : (g == 1 ? BLUE : DARK), 0, lab[panel][g]);
    }
    color(cr, INK);
    text(cr, 545, 615, "Utilization rho", FS, 0.5, 0);
    save_image(s, cr, "paper_fig_stage2.png");
}

static void paper_stage3(void)
{
    Table s3 = read_csv("stage3.csv"), s2 = read_csv("stage2.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(2150, 640, &cr);
    const double C2[5] = {0.25, 0.5, 1.0, 1.5, 2.0};
    const char *col[2] = {"erlang_c_error_pct", "mgk_error_pct"};
    const char *title[2] = {"(a) Erlang C (ignores C²)", "(b) Two-moment M/G/k"};
    const double rhos[4] = {0.50, 0.70, 0.85, 0.95};
    for (int panel = 0; panel < 2; panel++) {
        Plot p = {cr, 150 + panel * 1060, 70, 900, 430, 0.1, 2.15, -50, 200};
        axes(&p, 50, "%.0f", panel == 0 ? "Error of the approximation (%)" : NULL, "Service variability C²");
        for (int c = 0; c < 5; c++) {
            char l[16];
            snprintf(l, sizeof l, "%g", C2[c]);
            tick(&p, C2[c], l);
        }
        line_style(cr, GREY, 2.5, 0);
        cairo_move_to(cr, p.left, py(&p, 0));
        cairo_line_to(cr, p.left + p.width, py(&p, 0));
        cairo_stroke(cr);
        panel_label(cr, p.left + 10, 45, title[panel]);
        for (int i = 0; i < 4; i++) {
            double x[5], y[5];
            for (int c = 0; c < 5; c++) {
                x[c] = C2[c];
                y[c] = NAN;
                if (C2[c] == 1.0) {
                    for (int r = 0; r < s2.rows; r++)
                        if (fabs(value(&s2, r, "rho") - rhos[i]) < 1e-6 && (int)value(&s2, r, "k") == 4 &&
                            value(&s2, r, "T") == 7.0)
                            y[c] = value(&s2, r, "formula_minus_des_over_des_pct");
                } else
                    for (int r = 0; r < s3.rows; r++)
                        if (fabs(value(&s3, r, "rho") - rhos[i]) < 1e-6 && (int)value(&s3, r, "k") == 4 &&
                            fabs(value(&s3, r, "cv2") - C2[c]) < 1e-6)
                            y[c] = value(&s3, r, col[panel]);
            }
            curve(&p, x, y, 5, RHO_COLOR[i], 6, 0);
            for (int c = 0; c < 5; c++) dot(&p, x[c], y[c], 8, RHO_COLOR[i]);
        }
    }
    const char *lab[4] = {"rho = 0.50", "rho = 0.70", "rho = 0.85", "rho = 0.95"};
    for (int i = 0; i < 4; i++) key(cr, 465 + (i % 2) * 275, 100 + (i / 2) * 42, RHO_COLOR[i], 0, lab[i]);
    save_image(s, cr, "paper_fig_stage3.png");
}

static void paper_stage5_day(void)
{
    Big t = read_big("stage5_example_curve.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1050, 600, &cr);
    Plot p = {cr, 125, 25, 895, 480, 0, 7, 0, 55};

    cairo_set_source_rgb(cr, 0.94, 0.94, 0.94);
    cairo_rectangle(cr, px(&p, 2.5), p.top, px(&p, 4.5) - px(&p, 2.5), p.height);
    cairo_fill(cr);
    axes(&p, 10, "%.0f", "Mean wait (min)", "Arrival time (hour of the day)");
    const char *hours[8] = {"9", "10", "11", "12", "13", "14", "15", "16"};
    for (int h = 0; h <= 7; h++) tick(&p, h, hours[h]);
    color(cr, INK);
    text(cr, px(&p, 3.5), p.top + 40, "peak", FS, 0.5, 1);
    const char *ps[3] = {"1.2", "1.6", "2.0"};
    const double *c[3] = {LIGHT, BLUE, DARK};
    for (int a = 0; a < 3; a++) {
        double x[200], des[200], ec[200];
        int n = 0;
        for (int r = 0; r < t.rows && n < 200; r++) {
            if (strcmp(cell(&t, r, "p"), ps[a]) != 0) continue;
            x[n] = atof(cell(&t, r, "minute")) / 60.0;
            des[n] = atof(cell(&t, r, "des_wait_min"));
            const char *e = cell(&t, r, "erlang_c_period_min");
            ec[n++] = strcmp(e, "NA") == 0 ? NAN : atof(e);
        }
        curve(&p, x, ec, n, c[a], 4, 1);
        curve(&p, x, des, n, c[a], 6, 0);
    }
    key(cr, 150, 70, LIGHT, 0, "p = 1.2");
    key(cr, 150, 112, BLUE, 0, "p = 1.6");
    key(cr, 150, 154, DARK, 0, "p = 2.0");
    key(cr, 150, 196, INK, 1, "Erlang C");
    save_image(s, cr, "paper_fig_stage5_day.png");
    free(t.cell);
}

static void bar(cairo_t *cr, double x0, double y, double width, double height, const int n[3], int total)
{
    const double *c[3] = {ORANGE, SAME, OVER};
    double x = x0;
    for (int s = 0; s < 3; s++) {
        double w = width * n[s] / total;
        color(cr, c[s]);
        cairo_rectangle(cr, x, y, w, height);
        cairo_fill(cr);
        if (n[s] > 0 && w > 40) {
            char l[16];
            snprintf(l, sizeof l, "%d", n[s]);
            if (s == 2) cairo_set_source_rgb(cr, 1, 1, 1);
            else color(cr, INK);
            text(cr, x + w / 2, y + height / 2 + FS / 3, l, FS, 0.5, 1);
        }
        x += w;
    }
}

static void paper_stage6(void)
{
    Big d = read_big("stage6_decision.csv"), p = read_big("stage6_peak.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(2150, 600, &cr);
    int left[4][3] = {{0}}, lt[4] = {0}, right[3][3] = {{0}}, rt[3] = {0};
    for (int r = 0; r < d.rows; r++) {
        if (strcmp(cell(&d, r, "tau_min"), "5.0") != 0) continue;
        int g = atoi(cell(&d, r, "stage")) - 2;
        double v = atof(cell(&d, r, "delta_TH"));
        left[g][v < 0 ? 0 : (v == 0 ? 1 : 2)]++;
        lt[g]++;
    }
    const char *period[3] = {"before", "peak", "after"};
    for (int r = 0; r < p.rows; r++) {
        if (strcmp(cell(&p, r, "tau_min"), "5.0") != 0) continue;
        double v = atof(cell(&p, r, "delta_TH"));
        left[3][v < 0 ? 0 : (v == 0 ? 1 : 2)]++;
        lt[3]++;
        for (int j = 0; j < 3; j++) {
            char f[32], g[32];
            snprintf(f, sizeof f, "kF_%s", period[j]);
            snprintf(g, sizeof g, "kD_%s", period[j]);
            int diff = atoi(cell(&p, r, f)) - atoi(cell(&p, r, g));
            right[j][diff < 0 ? 0 : (diff == 0 ? 1 : 2)]++;
            rt[j]++;
        }
    }
    panel_label(cr, 30, 45, "(a) Whole day, by stage");
    const char *ll[4] = {"Stage 2: finite day", "Stage 3: variability C²", "Stage 4: shape", "Stage 5: lunch peak"};
    for (int g = 0; g < 4; g++) {
        color(cr, INK);
        text(cr, 410, 112 + g * 95, ll[g], FS, 1.0, 0);
        bar(cr, 430, 75 + g * 95, 600, 58, left[g], lt[g]);
    }
    panel_label(cr, 1110, 45, "(b) Stage 5, period by period");
    const char *rl[3] = {"before the peak", "during the peak", "after the peak"};
    for (int j = 0; j < 3; j++) {
        color(cr, INK);
        text(cr, 1440, 112 + j * 95, rl[j], FS, 1.0, 0);
        bar(cr, 1460, 75 + j * 95, 600, 58, right[j], rt[j]);
    }
    key(cr, 1110, 395, ORANGE, 3, "Erlang C: fewer tellers");
    key(cr, 1110, 440, SAME, 3, "same number of tellers");
    key(cr, 1110, 485, OVER, 3, "Erlang C: more tellers");
    save_image(s, cr, "paper_fig_stage6.png");
    free(d.cell);
    free(p.cell);
}

static void coefficients(cairo_t *cr, const Big *m, const char *model, double left, double xmax, double step,
                         const char *fmt, const char *title, const char *xlabel)
{
    const int terms = 6;
    Plot p = {cr, left, 75, 640, terms * 68.0, -xmax, xmax, 0, terms};
    panel_label(cr, left - 330, 45, title);
    char l[32];
    for (double x = ceil(-xmax / step - 1e-9) * step; x <= xmax + 1e-9; x += step) {
        cairo_set_source_rgb(cr, 0.90, 0.90, 0.90);
        cairo_set_line_width(cr, 1.5);
        cairo_move_to(cr, px(&p, x), p.top);
        cairo_line_to(cr, px(&p, x), p.top + p.height);
        cairo_stroke(cr);
        snprintf(l, sizeof l, fmt, x);
        if (fabs(x) < 1e-9) snprintf(l, sizeof l, "0");
        color(cr, INK);
        text(cr, px(&p, x), p.top + p.height + 1.1 * FS, l, TS, 0.5, 0);
    }
    color(cr, INK);
    text(cr, left + 320, p.top + p.height + 2.3 * FS, xlabel, FS, 0.5, 0);
    line_style(cr, INK, 2, 0);
    cairo_move_to(cr, px(&p, 0), p.top);
    cairo_line_to(cr, px(&p, 0), p.top + p.height);
    cairo_stroke(cr);
    int shown = 0;
    for (int r = 0; r < m->rows && shown < terms; r++) {
        if (strcmp(cell(m, r, "model"), model) != 0 || strcmp(cell(m, r, "term"), "intercept") == 0) continue;
        double b = atof(cell(m, r, "coefficient")), h = atof(cell(m, r, "half_width_95"));
        int sig = strcmp(cell(m, r, "significant"), "yes") == 0;
        double y = p.top + (shown + 0.5) * 68.0;
        if (sig) color(cr, BLUE);
        else cairo_set_source_rgb(cr, 0.75, 0.84, 0.95);
        double x0 = px(&p, 0), x1 = px(&p, b);
        cairo_rectangle(cr, fmin(x0, x1), y - 20, fabs(x1 - x0), 40);
        cairo_fill(cr);
        line_style(cr, INK, 3, 0);
        double lo = px(&p, fmax(-xmax, b - h)), hi = px(&p, fmin(xmax, b + h));
        cairo_move_to(cr, lo, y);
        cairo_line_to(cr, hi, y);
        cairo_move_to(cr, lo, y - 9);
        cairo_line_to(cr, lo, y + 9);
        cairo_move_to(cr, hi, y - 9);
        cairo_line_to(cr, hi, y + 9);
        cairo_stroke(cr);
        char name[64];
        const char *src = cell(m, r, "term");
        int o = 0;
        for (const char *c = src; *c && o < 60; c++) {
            if (*c == 'C' && c[1] == '2') {
                name[o++] = 'C';
                name[o++] = (char)0xC2;
                name[o++] = (char)0xB2;
                c++;
                continue;
            }
            name[o++] = *c;
        }
        name[o] = 0;
        text(cr, left - 15, y + FS / 3, name, FS, 1.0, 0);
        shown++;
    }
}

static double match_error(const Big *t, const char *column, double law_cv2, const char *law, double rho, int k,
                          double T)
{
    for (int r = 0; r < t->rows; r++) {
        if (law && strcmp(cell(t, r, "law"), law) != 0) continue;
        if (law && fabs(atof(cell(t, r, "cv2")) - law_cv2) > 1e-9) continue;
        if (fabs(atof(cell(t, r, "rho")) - rho) > 1e-9 || atoi(cell(t, r, "k")) != k) continue;
        if (T > 0 && fabs(atof(cell(t, r, "T")) - T) > 1e-9) continue;
        return atof(cell(t, r, column));
    }
    printf("no matching error for %s rho=%.2f k=%d\n", law ? law : "exponential", rho, k);
    exit(1);
}

static void marker(const Plot *p, double x, double y, int kind, const double c[3], double r, double alpha)
{
    double X = px(p, x), Y = py(p, y);
    cairo_set_source_rgba(p->cr, c[0], c[1], c[2], alpha);
    if (kind == 0) cairo_arc(p->cr, X, Y, r, 0, 2 * M_PI);
    else if (kind == 1) cairo_rectangle(p->cr, X - r, Y - r, 2 * r, 2 * r);
    else {
        cairo_move_to(p->cr, X, Y - 1.2 * r);
        cairo_line_to(p->cr, X + 1.1 * r, Y + 0.8 * r);
        cairo_line_to(p->cr, X - 1.1 * r, Y + 0.8 * r);
        cairo_close_path(p->cr);
    }
    cairo_fill(p->cr);
}

static void scatter_panel(cairo_t *cr, Plot p, int xstep, double lx, double ly, int *total, int *zero)
{
    Big d = read_big("stage6_decision.csv"), pk = read_big("stage6_peak.csv"), s2 = read_big("stage2.csv"),
        s3 = read_big("stage3.csv"), s4 = read_big("stage4.csv"), s5 = read_big("stage5_periods.csv");
    axes(&p, 1, " ", NULL, "Error of Erlang C in the mean wait (%)");
    for (int x = -100; x <= 250; x += xstep) {
        char l[16];
        snprintf(l, sizeof l, "%d", x);
        tick(&p, x, l);
    }
    const double MID[3] = {0.17, 0.47, 0.83};
    int n = 0, count[3] = {0, 0, 0};
    *total = *zero = 0;
    for (int r = 0; r < d.rows; r++) {
        if (strcmp(cell(&d, r, "tau_min"), "5.0") != 0) continue;
        int stage = atoi(cell(&d, r, "stage"));
        double rho = atof(cell(&d, r, "rho")), cv2 = atof(cell(&d, r, "cv2"));
        int k = atoi(cell(&d, r, "k"));
        double e = stage == 2 ? match_error(&s2, "formula_minus_des_over_des_pct", 0, NULL, rho, k, atof(cell(&d, r, "T")))
                              : match_error(stage == 3 ? &s3 : &s4, "erlang_c_error_pct", cv2, cell(&d, r, "law"), rho, k, 0);
        int diff = atoi(cell(&d, r, "k_F")) - atoi(cell(&d, r, "k_D"));
        double jitter = ((n * 37) % 11 - 5) * 0.055;
        marker(&p, e, diff + jitter, 0, MID, 7, 0.45);
        count[diff + 1]++;
        n++;
        (*total)++;
        *zero += diff == 0;
    }
    const char *period[3] = {"before", "peak", "after"}, *pname[3] = {"before peak", "peak", "after peak"};
    for (int r = 0; r < pk.rows; r++) {
        if (strcmp(cell(&pk, r, "tau_min"), "5.0") != 0) continue;
        for (int j = 0; j < 3; j++) {
            for (int q = 0; q < s5.rows; q++) {
                if (fabs(atof(cell(&s5, q, "p")) - atof(cell(&pk, r, "p"))) > 1e-9) continue;
                if (strcmp(cell(&s5, q, "law"), cell(&pk, r, "law")) != 0) continue;
                if (fabs(atof(cell(&s5, q, "rho")) - atof(cell(&pk, r, "rho"))) > 1e-9) continue;
                if (atoi(cell(&s5, q, "k")) != atoi(cell(&pk, r, "k"))) continue;
                if (strcmp(cell(&s5, q, "period"), pname[j]) != 0) continue;
                if (strcmp(cell(&s5, q, "steady_state"), "yes") != 0) break;
                char f[32], g[32];
                snprintf(f, sizeof f, "kF_%s", period[j]);
                snprintf(g, sizeof g, "kD_%s", period[j]);
                int diff = atoi(cell(&pk, r, f)) - atoi(cell(&pk, r, g));
                double e = atof(cell(&s5, q, "erlang_c_error_pct"));
                double jitter = ((n * 37) % 11 - 5) * 0.055;
                marker(&p, fmax(-100.0, e), diff + jitter, 0, MID, 7, 0.45);
                count[diff + 1]++;
                n++;
                (*total)++;
                *zero += diff == 0;
                break;
            }
        }
    }
    cairo_set_source_rgb(cr, 0.45, 0.45, 0.45);
    cairo_set_line_width(cr, 1.5);
    cairo_move_to(cr, px(&p, 0), p.top);
    cairo_line_to(cr, px(&p, 0), p.top + p.height);
    cairo_stroke(cr);
    const char *row[3] = {"Erlang C: one fewer", "same number", "Erlang C: one more"};
    for (int g = 0; g < 3; g++) {
        char l[48];
        snprintf(l, sizeof l, "%s (%d)", row[g], count[g]);
        color(cr, INK);
        text(cr, p.left - 12, py(&p, g - 1) + TS / 3, l, TS, 1.0, 0);
    }
    (void)lx;
    (void)ly;
    free(d.cell);
    free(pk.cell);
    free(s2.cell);
    free(s3.cell);
    free(s4.cell);
    free(s5.cell);
}

static void paper_scatter(void)
{
    cairo_t *cr;
    cairo_surface_t *s = new_image(1050, 600, &cr);
    Plot p = {cr, 400, 25, 610, 450, -100, 275, -1.5, 1.5};
    int total, zero;
    scatter_panel(cr, p, 100, 0, 0, &total, &zero);
    printf("scatter: %d points, %d with k_F = k_D\n", total, zero);
    save_image(s, cr, "paper_fig_scatter.png");
}

static void paper_stage7(void)
{
    Big m = read_big("stage7_metamodel.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(3150, 600, &cr);
    FS = 38;
    TS = 34;
    coefficients(cr, &m, "EC_error", 360, 80, 40, "%+.0f", "(a) Error of Erlang C (%)", "coefficient (percentage points)");
    coefficients(cr, &m, "DTH_tau_5.0", 1440, 2.5, 1.0, "%+.0f", "(b) Staffing disagreement (tau = 5 min)",
                 "coefficient (teller-hours per day)");
    panel_label(cr, 2190, 45, "(c) Prediction error and staffing");
    Plot p = {cr, 2560, 75, 460, 408, -100, 275, -1.5, 1.5};
    int total, zero;
    scatter_panel(cr, p, 100, 0, 0, &total, &zero);
    save_image(s, cr, "paper_fig_stage7.png");
    FS = 31;
    TS = 28;
    free(m.cell);
}

int main(void)
{
    paper_example_day();
    paper_stage2();
    paper_stage3();
    paper_stage5_day();
    paper_stage6();
    paper_stage7();
    paper_scatter();
    return 0;
}
