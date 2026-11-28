#define main figures_main
#include "figures.c"
#undef main

static int split(const char *line, char cells[MAX_COLS][32])
{
    int col = 0;
    const char *start = line;
    for (const char *c = line;; c++)
        if (*c == ',' || *c == 0) {
            int len = (int)(c - start);
            snprintf(cells[col], 32, "%.*s", len < 31 ? len : 31, start);
            col++;
            if (*c == 0 || col == MAX_COLS) break;
            start = c + 1;
        }
    return col;
}

static Table read_csv_where(const char *name, const char *key, const char *wanted)
{
    Table t = {0};
    FILE *f = fopen(name, "r");
    if (!f) {
        printf("cannot open %s: run ./stage5 first\n", name);
        exit(1);
    }
    char line[1024], cells[MAX_COLS][32];
    int keycol = -1, header = 1;
    while (fgets(line, sizeof line, f)) {
        line[strcspn(line, "\r\n")] = 0;
        int n = split(line, cells);
        if (header) {
            t.cols = n;
            for (int c = 0; c < n; c++) {
                snprintf(t.head[c], 64, "%s", cells[c]);
                if (strcmp(cells[c], key) == 0) keycol = c;
            }
            if (keycol < 0) {
                printf("column %s not found\n", key);
                exit(1);
            }
            header = 0;
            continue;
        }
        if (strcmp(cells[keycol], wanted) != 0) continue;
        if (t.rows == MAX_ROWS) {
            printf("too many rows in %s for %s = %s\n", name, key, wanted);
            exit(1);
        }
        memcpy(t.cell[t.rows++], cells, sizeof cells);
    }
    fclose(f);
    return t;
}

static const double P_COLOR[3][3] = {{0.55, 0.75, 0.95}, {0.165, 0.471, 0.839}, {0.04, 0.18, 0.42}};
static const char *P_TEXT[3] = {"1.2", "1.6", "2.0"};
static const char *PERIODS[3] = {"before peak", "peak", "after peak"};
static const double RHO5[4] = {0.50, 0.70, 0.85, 0.95};
static const int K5[3] = {2, 4, 6};

static void figure8(void)
{
    cairo_t *cr;
    cairo_surface_t *s = new_image(1500, 820, &cr);
    Plot p = {cr, 110, 100, 1340, 560, 0, 7, 0, 55};
    color(cr, INK);
    text(cr, 750, 40, "Stage 5: 2 tellers, mean utilization 70%, exponential service, peak 11:30-13:30", 22, 0.5, 1);
    text(cr, 750, 70, "solid = DES mean wait by time of arrival; dashed = Erlang C applied per period (pointwise"
                      " stationary); no dashed line where rho_j >= 1", 14, 0.5, 0);
    cairo_set_source_rgb(cr, 0.95, 0.95, 0.95);
    cairo_rectangle(cr, px(&p, 2.5), p.top, px(&p, 4.5) - px(&p, 2.5), p.height);
    cairo_fill(cr);
    y_axis(&p, 5, "%.0f");
    const char *clock[8] = {"9:00", "10:00", "11:00", "12:00", "13:00", "14:00", "15:00", "16:00"};
    for (int h = 0; h <= 7; h++) x_tick(&p, h, clock[h], 13);
    color(cr, INK);
    text(cr, px(&p, 3.5), p.top + 22, "peak", 14, 0.5, 1);
    const double start[3] = {0.0, 2.5, 4.5}, end[3] = {2.5, 4.5, 7.0};
    for (int a = 0; a < 3; a++) {
        Table t = read_csv_where("stage5_example_curve.csv", "p", P_TEXT[a]);
        double x[MAX_ROWS], y[MAX_ROWS];
        for (int r = 0; r < t.rows; r++) {
            x[r] = value(&t, r, "minute") / 60.0;
            y[r] = value(&t, r, "des_wait_min");
        }
        polyline(&p, x, y, t.rows, P_COLOR[a], 2.5);
        for (int j = 0; j < 3; j++)
            for (int r = 0; r < t.rows; r++)
                if (x[r] >= start[j] && x[r] < end[j]) {
                    if (strcmp(t.cell[r][column(&t, "erlang_c_period_min")], "NA") != 0) {
                        double fx[2] = {start[j], end[j]}, fy[2];
                        fy[0] = fy[1] = value(&t, r, "erlang_c_period_min");
                        double dash[2] = {8, 5};
                        cairo_set_dash(cr, dash, 2, 0);
                        polyline(&p, fx, fy, 2, P_COLOR[a], 2.5);
                        cairo_set_dash(cr, dash, 0, 0);
                    }
                    break;
                }
    }
    color(cr, INK);
    text(cr, 750, 715, "Time of arrival during the day", 15, 0.5, 0);
    vertical_text(cr, 40, 380, "Mean wait of a customer (min)", 15);
    for (int a = 0; a < 3; a++) {
        char l[48];
        snprintf(l, 48, "peak height p = %s", P_TEXT[a]);
        legend_line(cr, 1130, 130 + 26 * a, P_COLOR[a], 0, l);
    }
    legend_line(cr, 1130, 208, INK, 1, "Erlang C per period");
    save_image(s, cr, "fig8_stage5_example_day.png");
}

static void figure9(void)
{
    const char *law[2] = {"exponential", "lognormal"}, *col[2] = {"erlang_c_error_pct", "mgk_error_pct"};
    Table t[2] = {read_csv_where("stage5_periods.csv", "law", law[0]),
                  read_csv_where("stage5_periods.csv", "law", law[1])};
    cairo_t *cr;
    cairo_surface_t *s = new_image(1800, 1150, &cr);
    color(cr, INK);
    text(cr, 900, 40, "Stage 5 (RQ2): relative error of the approximations applied per period, (approximation - DES)/DES,"
                      " T = 7 h", 22, 0.5, 1);
    int unstable = 0, total = 0;
    for (int g = 0; g < 2; g++)
        for (int r = 0; r < t[g].rows; r++, total++)
            unstable += strcmp(t[g].cell[r][column(&t[g], "steady_state")], "no") == 0;
    char sub[220];
    snprintf(sub, sizeof sub, "DES = mean wait of the customers who arrive in the period. Periods with rho_j >= 1"
                              " (no steady state) are not plotted: %d of %d", unstable, total);
    text(cr, 900, 68, sub, 14, 0.5, 0);
    const char *row_title[2] = {"Erlang C, exponential service", "M/G/k, lognormal service (C² = 1.5)"};
    const double ymin[3] = {-40, -40, -100}, ymax[3] = {200, 120, 40}, step[3] = {40, 40, 20};
    for (int row = 0; row < 2; row++)
        for (int j = 0; j < 3; j++) {
            Plot p = {cr, 110 + j * 570, 150 + row * 500, 500, 360, -0.5, 11.5, ymin[j], ymax[j]};
            color(cr, INK);
            text(cr, p.left + p.width / 2, p.top - 12, PERIODS[j], 16, 0.5, 1);
            if (j == 0) text(cr, 110, p.top - 42, row_title[row], 17, 0.0, 1);
            y_axis(&p, step[j], "%.0f");
            hline(&p, 0, GREY, 1.5, 0);
            int pos = 0;
            for (int i = 0; i < 4; i++)
                for (int kk = 0; kk < 3; kk++, pos++) {
                    char l[32];
                    snprintf(l, 32, "%.2f / %d", RHO5[i], K5[kk]);
                    x_tick_vertical(&p, pos, l);
                    for (int a = 0; a < 3; a++)
                        for (int r = 0; r < t[row].rows; r++) {
                            const Table *u = &t[row];
                            if (strcmp(u->cell[r][column(u, "period")], PERIODS[j]) == 0 &&
                                strcmp(u->cell[r][column(u, "p")], P_TEXT[a]) == 0 &&
                                fabs(value(u, r, "rho") - RHO5[i]) < 1e-6 && (int)value(u, r, "k") == K5[kk] &&
                                strcmp(u->cell[r][column(u, "steady_state")], "yes") == 0)
                                dot(&p, pos + (a - 1) * 0.22, value(u, r, col[row]), 5, P_COLOR[a]);
                        }
                }
        }
    vertical_text(cr, 40, 330, "(Erlang C - DES) / DES  (%)", 15);
    vertical_text(cr, 40, 830, "(M/G/k - DES) / DES  (%)", 15);
    color(cr, INK);
    text(cr, 900, 1130, "Scenario: mean utilization rho / tellers k", 15, 0.5, 0);
    for (int a = 0; a < 3; a++) {
        char l[32];
        snprintf(l, 32, "p = %s", P_TEXT[a]);
        legend_line(cr, 1380 + 120 * a, 100, P_COLOR[a], 2, l);
    }
    save_image(s, cr, "fig9_stage5_period_errors.png");
}

int main(void)
{
    figure8();
    figure9();
    return 0;
}
