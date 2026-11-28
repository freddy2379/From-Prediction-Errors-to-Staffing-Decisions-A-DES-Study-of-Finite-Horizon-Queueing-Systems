#define main figures_main
#include "figures.c"
#undef main

static const double RHO_COLOR[4][3] = {{0.60, 0.78, 0.96}, {0.33, 0.60, 0.90}, {0.13, 0.40, 0.75}, {0.04, 0.18, 0.42}};
static const double LAW_COLOR[3][3] = {{0.165, 0.471, 0.839}, {0.922, 0.408, 0.204}, {0.20, 0.60, 0.33}};
static const double RHOS[4] = {0.50, 0.70, 0.85, 0.95};
static const int KS3[3] = {2, 4, 6};

static int same(double a, double b) { return fabs(a - b) < 1e-6; }

static void figure6(void)
{
    Table t3 = read_csv("stage3.csv"), t2 = read_csv("stage2.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1700, 1180, &cr);
    color(cr, INK);
    text(cr, 850, 40, "Stage 3 (RQ2): service variability, gamma service, T = 7 h. Relative error (approximation - DES)/DES", 21,
         0.5, 1);
    text(cr, 850, 68, "C² = 1 is the exponential case of Stage 2 (same day length); there, Erlang C and M/G/k are equal",
         14, 0.5, 0);
    const char *row_title[2] = {"Erlang C (ignores C²)", "Two-moment M/G/k: W_EC (1 + C²) / 2"};
    const char *column_name[2] = {"erlang_c_error_pct", "mgk_error_pct"};
    const double CV[5] = {0.25, 0.5, 1.0, 1.5, 2.0};
    for (int row = 0; row < 2; row++)
        for (int panel = 0; panel < 3; panel++) {
            Plot p = {cr, 110 + panel * 530, 140 + row * 520, 440, 400, 0.1, 2.15, -40, 260};
            char title[64];
            snprintf(title, 64, "%s, k = %d", row == 0 ? "Erlang C" : "M/G/k", KS3[panel]);
            color(cr, INK);
            text(cr, p.left + p.width / 2, p.top - 14, title, 16, 0.5, 1);
            y_axis(&p, 40, "%.0f");
            hline(&p, 0, GREY, 1.5, 0);
            for (int c = 0; c < 5; c++) {
                char l[16];
                snprintf(l, 16, "%g", CV[c]);
                x_tick(&p, CV[c], l, 12);
            }
            for (int i = 0; i < 4; i++) {
                double x[5], y[5];
                int n = 0;
                for (int c = 0; c < 5; c++) {
                    double e = NAN;
                    if (same(CV[c], 1.0)) {
                        for (int r = 0; r < t2.rows; r++)
                            if (same(value(&t2, r, "rho"), RHOS[i]) && (int)value(&t2, r, "k") == KS3[panel] &&
                                (int)value(&t2, r, "T") == 7)
                                e = value(&t2, r, "formula_minus_des_over_des_pct");
                    } else {
                        for (int r = 0; r < t3.rows; r++)
                            if (same(value(&t3, r, "rho"), RHOS[i]) && (int)value(&t3, r, "k") == KS3[panel] &&
                                same(value(&t3, r, "cv2"), CV[c]))
                                e = value(&t3, r, column_name[row]);
                    }
                    x[n] = CV[c];
                    y[n++] = e;
                }
                polyline(&p, x, y, n, RHO_COLOR[i], 2.5);
                for (int c = 0; c < n; c++) {
                    if (same(x[c], 1.0)) square(&p, x[c], y[c], 5, RHO_COLOR[i]);
                    else dot(&p, x[c], y[c], 5.5, RHO_COLOR[i]);
                }
            }
            if (panel == 0) {
                color(cr, INK);
                text(cr, 110, p.top - 40, row_title[row], 17, 0.0, 1);
            }
            color(cr, INK);
            text(cr, p.left + p.width / 2, p.top + p.height + 40, "squared coefficient of variation C²", 13, 0.5, 0);
        }
    vertical_text(cr, 40, 340, "(Erlang C - DES) / DES  (%)", 15);
    vertical_text(cr, 40, 860, "(M/G/k - DES) / DES  (%)", 15);
    for (int i = 0; i < 4; i++) {
        char l[32];
        snprintf(l, 32, "rho = %.2f", RHOS[i]);
        legend_line(cr, 1250, 160 + 25 * i, RHO_COLOR[i], 0, l);
    }
    legend_line(cr, 1250, 265, INK, 3, "C² = 1: Stage 2 (exponential)");
    save_image(s, cr, "fig6_stage3_variability.png");
}

static void figure7(void)
{
    Table t3 = read_csv("stage3.csv"), t4 = read_csv("stage4.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1700, 760, &cr);
    color(cr, INK);
    text(cr, 850, 40, "Stage 4 (RQ2): same mean (5 min) and same C², different shapes. Relative error of M/G/k, T = 7 h",
         21, 0.5, 1);
    text(cr, 850, 68, "M/G/k gives the same value for every shape, so the dots differ only through the DES (shape or noise)."
                      " Bar = error over the 95% interval of the DES", 14, 0.5, 0);
    const double CVS[2] = {0.25, 1.5};
    const char *laws[2][3] = {{"gamma", "lognormal", "triangular"}, {"gamma", "lognormal", ""}};
    const int nlaws[2] = {3, 2};
    for (int panel = 0; panel < 2; panel++) {
        Plot p = {cr, 110 + panel * 800, 120, 740, 450, -0.5, 11.5, -40, 260};
        char title[64];
        snprintf(title, 64, "C² = %g", CVS[panel]);
        color(cr, INK);
        text(cr, p.left + p.width / 2, 105, title, 17, 0.5, 1);
        y_axis(&p, 40, "%.0f");
        hline(&p, 0, GREY, 1.5, 0);
        int pos = 0;
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 3; j++, pos++) {
                char l[32];
                snprintf(l, 32, "%.2f / %d", RHOS[i], KS3[j]);
                x_tick_vertical(&p, pos, l);
                for (int g = 0; g < nlaws[panel]; g++) {
                    const Table *t = g == 0 ? &t3 : &t4;
                    for (int r = 0; r < t->rows; r++)
                        if (strcmp(t->cell[r][column(t, "law")], laws[panel][g]) == 0 &&
                            same(value(t, r, "cv2"), CVS[panel]) && same(value(t, r, "rho"), RHOS[i]) &&
                            (int)value(t, r, "k") == KS3[j]) {
                            double des = value(t, r, "des_min"), hw = value(t, r, "half_width_min");
                            double mg = value(t, r, "mgk_min"), x = pos + (g - (nlaws[panel] - 1) / 2.0) * 0.22;
                            error_bar(&p, x, 100 * (mg / (des + hw) - 1), 100 * (mg / (des - hw) - 1), LAW_COLOR[g]);
                            dot(&p, x, value(t, r, "mgk_error_pct"), 5, LAW_COLOR[g]);
                        }
                }
            }
        color(cr, INK);
        text(cr, p.left + p.width / 2, 690, "Scenario: utilization rho / tellers k", 14, 0.5, 0);
        for (int g = 0; g < nlaws[panel]; g++)
            legend_line(cr, p.left + 20, 150 + 25 * g, LAW_COLOR[g], 2, laws[panel][g]);
    }
    vertical_text(cr, 40, 345, "(M/G/k - DES) / DES  (%)", 15);
    save_image(s, cr, "fig7_stage4_shape.png");
}

int main(void)
{
    figure6();
    figure7();
    return 0;
}
