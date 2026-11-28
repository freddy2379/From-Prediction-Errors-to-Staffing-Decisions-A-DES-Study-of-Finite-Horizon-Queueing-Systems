#include <cairo.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_ROWS 128
#define MAX_COLS 32
typedef struct {
    int rows, cols;
    char head[MAX_COLS][64];
    char cell[MAX_ROWS][MAX_COLS][32];
} Table;

static Table read_csv(const char *name)
{
    Table t = {0};
    FILE *f = fopen(name, "r");
    if (!f) {
        printf("cannot open %s: run ./baseline first\n", name);
        exit(1);
    }
    char line[1024];
    int row = -1;
    while (fgets(line, sizeof line, f) && row < MAX_ROWS) {
        line[strcspn(line, "\r\n")] = 0;
        int col = 0;
        for (char *p = strtok(line, ","); p && col < MAX_COLS; p = strtok(NULL, ","), col++) {
            if (row < 0) snprintf(t.head[col], 64, "%s", p);
            else snprintf(t.cell[row][col], 32, "%s", p);
        }
        if (row < 0) t.cols = col;
        row++;
    }
    t.rows = row;
    fclose(f);
    return t;
}

static int column(const Table *t, const char *name)
{
    for (int c = 0; c < t->cols; c++)
        if (strcmp(t->head[c], name) == 0) return c;
    printf("column %s not found\n", name);
    exit(1);
}

static double value(const Table *t, int row, const char *name)
{
    return atof(t->cell[row][column(t, name)]);
}

typedef struct {
    cairo_t *cr;
    double left, top, width, height;
    double xmin, xmax, ymin, ymax;
} Plot;

static const double BLUE[3] = {0.165, 0.471, 0.839}, ORANGE[3] = {0.922, 0.408, 0.204};
static const double GREY[3] = {0.54, 0.54, 0.54}, INK[3] = {0.2, 0.2, 0.2};
static const double SHADE[3][3] = {{0.427, 0.655, 0.925}, {0.165, 0.471, 0.839}, {0.063, 0.259, 0.506}};

static double px(const Plot *p, double x) { return p->left + (x - p->xmin) / (p->xmax - p->xmin) * p->width; }
static double py(const Plot *p, double y) { return p->top + (p->ymax - y) / (p->ymax - p->ymin) * p->height; }

static void color(cairo_t *cr, const double c[3]) { cairo_set_source_rgb(cr, c[0], c[1], c[2]); }

static void text(cairo_t *cr, double x, double y, const char *s, double size, double align, int bold)
{
    cairo_select_font_face(cr, "DejaVu Sans", CAIRO_FONT_SLANT_NORMAL,
                           bold ? CAIRO_FONT_WEIGHT_BOLD : CAIRO_FONT_WEIGHT_NORMAL);
    cairo_set_font_size(cr, size);
    cairo_text_extents_t e;
    cairo_text_extents(cr, s, &e);
    cairo_move_to(cr, x - align * e.x_advance, y);
    cairo_show_text(cr, s);
}

static void vertical_text(cairo_t *cr, double x, double y, const char *s, double size)
{
    cairo_save(cr);
    cairo_translate(cr, x, y);
    cairo_rotate(cr, -M_PI / 2);
    color(cr, INK);
    text(cr, 0, 0, s, size, 0.5, 0);
    cairo_restore(cr);
}

static cairo_surface_t *new_image(int w, int h, cairo_t **cr)
{
    cairo_surface_t *s = cairo_image_surface_create(CAIRO_FORMAT_RGB24, w, h);
    *cr = cairo_create(s);
    cairo_set_source_rgb(*cr, 1, 1, 1);
    cairo_paint(*cr);
    return s;
}

static void save_image(cairo_surface_t *s, cairo_t *cr, const char *name)
{
    cairo_surface_write_to_png(s, name);
    cairo_destroy(cr);
    cairo_surface_destroy(s);
    printf("written: %s\n", name);
}

static void y_axis(const Plot *p, double step, const char *format)
{
    cairo_t *cr = p->cr;
    char label[32];
    for (double y = ceil(p->ymin / step) * step; y <= p->ymax + 1e-9; y += step) {
        cairo_set_source_rgb(cr, 0.91, 0.91, 0.91);
        cairo_set_line_width(cr, 1);
        cairo_move_to(cr, p->left, py(p, y));
        cairo_line_to(cr, p->left + p->width, py(p, y));
        cairo_stroke(cr);
        snprintf(label, sizeof label, format, fabs(y) < 1e-9 ? 0.0 : y);
        color(cr, INK);
        text(cr, p->left - 6, py(p, y) + 4, label, 11, 1.0, 0);
    }
    cairo_set_source_rgb(cr, 0.6, 0.6, 0.6);
    cairo_move_to(cr, p->left, p->top);
    cairo_line_to(cr, p->left, p->top + p->height);
    cairo_line_to(cr, p->left + p->width, p->top + p->height);
    cairo_stroke(cr);
}

static void x_tick(const Plot *p, double x, const char *label, double size)
{
    cairo_t *cr = p->cr;
    cairo_set_source_rgb(cr, 0.91, 0.91, 0.91);
    cairo_set_line_width(cr, 1);
    cairo_move_to(cr, px(p, x), p->top);
    cairo_line_to(cr, px(p, x), p->top + p->height);
    cairo_stroke(cr);
    color(cr, INK);
    text(cr, px(p, x), p->top + p->height + 16, label, size, 0.5, 0);
}

static void x_tick_vertical(const Plot *p, double x, const char *label)
{
    cairo_t *cr = p->cr;
    cairo_save(cr);
    cairo_translate(cr, px(p, x) + 4, p->top + p->height + 8);
    cairo_rotate(cr, -M_PI / 2);
    color(cr, INK);
    text(cr, 0, 0, label, 9, 1.0, 0);
    cairo_restore(cr);
}

static void hline(const Plot *p, double y, const double c[3], double width, int dashed)
{
    cairo_t *cr = p->cr;
    color(cr, c);
    cairo_set_line_width(cr, width);
    double dash[2] = {8, 5};
    cairo_set_dash(cr, dash, dashed ? 2 : 0, 0);
    cairo_move_to(cr, p->left, py(p, y));
    cairo_line_to(cr, p->left + p->width, py(p, y));
    cairo_stroke(cr);
    cairo_set_dash(cr, dash, 0, 0);
}

static void dot(const Plot *p, double x, double y, double r, const double c[3])
{
    color(p->cr, c);
    cairo_arc(p->cr, px(p, x), py(p, y), r, 0, 2 * M_PI);
    cairo_fill(p->cr);
}

static void square(const Plot *p, double x, double y, double r, const double c[3])
{
    color(p->cr, c);
    cairo_rectangle(p->cr, px(p, x) - r, py(p, y) - r, 2 * r, 2 * r);
    cairo_fill(p->cr);
}

static void error_bar(const Plot *p, double x, double low, double high, const double c[3])
{
    cairo_t *cr = p->cr;
    color(cr, c);
    cairo_set_line_width(cr, 1.6);
    cairo_move_to(cr, px(p, x), py(p, low));
    cairo_line_to(cr, px(p, x), py(p, high));
    cairo_move_to(cr, px(p, x) - 4, py(p, low));
    cairo_line_to(cr, px(p, x) + 4, py(p, low));
    cairo_move_to(cr, px(p, x) - 4, py(p, high));
    cairo_line_to(cr, px(p, x) + 4, py(p, high));
    cairo_stroke(cr);
}

static void polyline(const Plot *p, const double *x, const double *y, int n, const double c[3], double width)
{
    cairo_t *cr = p->cr;
    color(cr, c);
    cairo_set_line_width(cr, width);
    for (int i = 0; i < n; i++) {
        if (i == 0) cairo_move_to(cr, px(p, x[i]), py(p, y[i]));
        else cairo_line_to(cr, px(p, x[i]), py(p, y[i]));
    }
    cairo_stroke(cr);
}

static void legend_line(cairo_t *cr, double x, double y, const double c[3], int kind, const char *label)
{
    color(cr, c);
    cairo_set_line_width(cr, 2.5);
    double dash[2] = {8, 5};
    if (kind == 0 || kind == 1) {
        cairo_set_dash(cr, dash, kind == 1 ? 2 : 0, 0);
        cairo_move_to(cr, x, y - 4);
        cairo_line_to(cr, x + 28, y - 4);
        cairo_stroke(cr);
        cairo_set_dash(cr, dash, 0, 0);
    } else if (kind == 2) {
        cairo_arc(cr, x + 14, y - 4, 4.5, 0, 2 * M_PI);
        cairo_fill(cr);
    } else {
        cairo_rectangle(cr, x + 10, y - 8.5, 9, 9);
        cairo_fill(cr);
    }
    color(cr, INK);
    text(cr, x + 36, y, label, 12, 0.0, 0);
}

static void figure1(void)
{
    Table t = read_csv("example_day_curve.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1500, 800, &cr);
    Plot p = {cr, 110, 90, 1340, 560, 0, 7, 0, 15};
    color(cr, INK);
    text(cr, 750, 45, "2 tellers, 85% busy, 7-hour day: the wait grows from 0 and never reaches Erlang C", 22, 0.5, 1);
    y_axis(&p, 2, "%.0f");
    for (int h = 0; h <= 7; h++) {
        char l[8];
        snprintf(l, 8, "%d", h);
        x_tick(&p, h, l, 13);
    }
    double x[MAX_ROWS], exact[MAX_ROWS];
    for (int r = 0; r < t.rows; r++) {
        x[r] = value(&t, r, "minute") / 60.0;
        exact[r] = value(&t, r, "exact_wait_min");
    }
    hline(&p, value(&t, 0, "erlang_c_min"), GREY, 3, 1);
    polyline(&p, x, exact, t.rows, BLUE, 3.5);
    for (int r = 0; r < t.rows; r++) dot(&p, x[r], value(&t, r, "des_wait_min"), 5, ORANGE);
    color(cr, INK);
    text(cr, 750, 715, "Time of arrival during the day (hours after opening)", 15, 0.5, 0);
    vertical_text(cr, 40, 370, "Mean wait of a customer (min)", 15);
    text(cr, 750, 440, "Average over the day: 9.8 min (exact)", 16, 0.5, 0);
    text(cr, 750, 465, "Erlang C: 13.0 min, i.e. (approximation - exact)/exact = +33%", 16, 0.5, 0);
    legend_line(cr, 870, 560, GREY, 1, "Erlang C (bank open forever)");
    legend_line(cr, 870, 588, BLUE, 0, "Exact result, day that starts empty");
    legend_line(cr, 870, 616, ORANGE, 2, "DES (our C program)");
    save_image(s, cr, "fig1_example_day.png");
}

static void figure2(void)
{
    Table t = read_csv("stage1_check1.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1500, 700, &cr);
    Plot p = {cr, 110, 110, 1350, 460, -0.5, t.rows - 0.5, -10, 10};
    int same = 0;
    for (int r = 0; r < t.rows; r++) same += strcmp(t.cell[r][column(&t, "same")], "yes") == 0;
    char title[160];
    snprintf(title, sizeof title, "Stage 1, check 1: a bank that never closes. The DES finds Erlang C in %d of %d cases",
             same, t.rows);
    color(cr, INK);
    text(cr, 750, 45, title, 21, 0.5, 1);
    text(cr, 750, 78, "dot = DES, bar = 95% interval; the bar crosses the line 0 when DES and Erlang C agree", 15, 0.5, 0);
    y_axis(&p, 2.5, "%.1f");
    hline(&p, 0, GREY, 2, 0);
    for (int r = 0; r < t.rows; r++) {
        double ec = value(&t, r, "erlang_c_min");
        double d = 100 * (value(&t, r, "des_min") / ec - 1), h = 100 * value(&t, r, "half_width_min") / ec;
        char l[32];
        snprintf(l, 32, "rho=%s k=%s", t.cell[r][column(&t, "rho")], t.cell[r][column(&t, "k")]);
        x_tick(&p, r, l, 11);
        error_bar(&p, r, d - h, d + h, BLUE);
        dot(&p, r, d, 6, BLUE);
    }
    vertical_text(cr, 40, 340, "(DES - Erlang C) / Erlang C  (%)", 15);
    save_image(s, cr, "fig2_stage1_check1.png");
}

static void figure3(void)
{
    Table t = read_csv("stage1_check2.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1700, 760, &cr);
    Plot p = {cr, 110, 110, 1560, 450, -0.5, t.rows - 0.5, -60, 25};
    int same = 0;
    for (int r = 0; r < t.rows; r++) same += strcmp(t.cell[r][column(&t, "same")], "yes") == 0;
    char title[160];
    snprintf(title, sizeof title, "Stage 1, check 2: a real day. The DES finds the exact wait in %d of %d cases",
             same, t.rows);
    color(cr, INK);
    text(cr, 850, 45, title, 21, 0.5, 1);
    text(cr, 850, 78, "dot = DES (mean wait of a customer), bar = 95% interval; the bar crosses 0 when DES and exact agree",
         15, 0.5, 0);
    y_axis(&p, 20, "%.0f");
    hline(&p, 0, GREY, 2, 0);
    for (int r = 0; r < t.rows; r++) {
        double ex = value(&t, r, "exact_min");
        double d = 100 * (value(&t, r, "des_min") / ex - 1), h = 100 * value(&t, r, "half_width_min") / ex;
        char l[32];
        snprintf(l, 32, "%s / %s / %s", t.cell[r][column(&t, "rho")], t.cell[r][column(&t, "k")],
                 t.cell[r][column(&t, "T")]);
        x_tick_vertical(&p, r, l);
        error_bar(&p, r, d - h, d + h, BLUE);
        dot(&p, r, d, 5.5, BLUE);
    }
    vertical_text(cr, 40, 335, "(DES - exact) / exact  (%)", 15);
    color(cr, INK);
    text(cr, 850, 745, "Scenario: utilization rho / tellers k / day length T (hours)", 15, 0.5, 0);
    save_image(s, cr, "fig3_stage1_check2.png");
}

static void figure4(void)
{
    Table t = read_csv("stage2.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1700, 720, &cr);
    color(cr, INK);
    text(cr, 850, 40, "Stage 2 (RQ1): relative error of Erlang C for finite-horizon operation (lines: vs exact value; dots: vs DES)", 21, 0.5, 1);
    text(cr, 850, 68, "at rho = 0.50 with 4 or 6 tellers, waits last less than a minute, so the DES dots are less precise (0.05-min floor)",
         14, 0.5, 0);
    const int KS[3] = {2, 4, 6}, TS[3] = {4, 7, 10};
    for (int panel = 0; panel < 3; panel++) {
        Plot p = {cr, 110 + panel * 530, 115, 450, 475, 0.45, 1.0, -10, 300};
        char title[32];
        snprintf(title, 32, "k = %d tellers", KS[panel]);
        color(cr, INK);
        text(cr, p.left + p.width / 2, 100, title, 16, 0.5, 1);
        y_axis(&p, 40, "%.0f");
        hline(&p, 0, GREY, 1.5, 0);
        x_tick(&p, 0.50, "0.50", 12);
        x_tick(&p, 0.70, "0.70", 12);
        x_tick(&p, 0.85, "0.85", 12);
        x_tick(&p, 0.95, "0.95", 12);
        for (int m = 0; m < 3; m++) {
            double x[4], line[4];
            int n = 0;
            for (int r = 0; r < t.rows; r++)
                if ((int)value(&t, r, "k") == KS[panel] && (int)value(&t, r, "T") == TS[m]) {
                    x[n] = value(&t, r, "rho");
                    line[n] = value(&t, r, "formula_minus_exact_over_exact_pct");
                    dot(&p, x[n], value(&t, r, "formula_minus_des_over_des_pct"), 6, SHADE[m]);
                    n++;
                }
            polyline(&p, x, line, n, SHADE[m], 2);
            char l[16];
            snprintf(l, 16, "%d h", TS[m]);
            color(cr, INK);
            text(cr, px(&p, x[n - 1]) + 10, py(&p, line[n - 1]) + 4, l, 12, 0.0, 0);
        }
        color(cr, INK);
        text(cr, p.left + p.width / 2, 640, "utilization rho", 14, 0.5, 0);
    }
    vertical_text(cr, 40, 350, "relative error of Erlang C (%)", 15);
    legend_line(cr, 1240, 150, SHADE[2], 2, "dots = DES");
    legend_line(cr, 1240, 175, SHADE[2], 0, "line = exact result");
    legend_line(cr, 1240, 200, SHADE[0], 0, "T = 4 h");
    legend_line(cr, 1240, 225, SHADE[1], 0, "T = 7 h");
    legend_line(cr, 1240, 250, SHADE[2], 0, "T = 10 h");
    save_image(s, cr, "fig4_stage2_formula_error.png");
}

static void figure5(void)
{
    Table t = read_csv("stage2.csv");
    cairo_t *cr;
    cairo_surface_t *s = new_image(1700, 720, &cr);
    Plot p = {cr, 110, 90, 1560, 450, -0.5, t.rows - 0.5, -45, 15};
    color(cr, INK);
    text(cr, 850, 45, "Same simulated days, two ways to average, compared with the exact value", 21, 0.5, 1);
    y_axis(&p, 10, "%.0f");
    hline(&p, 0, GREY, 2, 0);
    for (int r = 0; r < t.rows; r++) {
        double ex = value(&t, r, "exact_min");
        char l[32];
        snprintf(l, 32, "%s / %s / %s", t.cell[r][column(&t, "rho")], t.cell[r][column(&t, "k")],
                 t.cell[r][column(&t, "T")]);
        x_tick_vertical(&p, r, l);
        square(&p, r, 100 * (value(&t, r, "mean_of_daily_means_min") / ex - 1), 5, ORANGE);
        dot(&p, r, 100 * (value(&t, r, "des_min") / ex - 1), 5.5, BLUE);
    }
    vertical_text(cr, 40, 315, "Difference with exact (%)", 15);
    legend_line(cr, 1050, 470, BLUE, 2, "all waits / all customers (used in baseline.c)");
    legend_line(cr, 1050, 497, ORANGE, 3, "average of the daily averages (control only)");
    color(cr, INK);
    text(cr, 850, 705, "Scenario: utilization rho / tellers k / day length T (hours)", 15, 0.5, 0);
    save_image(s, cr, "fig5_two_averages.png");
}

int main(void)
{
    figure1();
    figure2();
    figure3();
    figure4();
    figure5();
    return 0;
}
