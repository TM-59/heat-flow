/* Straight fins against the closed forms (S04 and S05 of docs/theory/02-fins.md), which are
 * written out here, independently of src/fin.c. */
#include "../src/fin.h"
#include "check.h"

#include <math.h>

enum { CELLS = 50, FINE = 1600, LENGTHS = 7 };

static const double ML[LENGTHS] = {0.1, 0.3, 0.7, 1, 2, 3, 5}; /* m L */

/* An aluminium pin of 5 mm diameter in air, long enough for the given m L; Bi of the tip is the
 * film coefficient on the tip over k m. */
static Fin pin(double ml, double tip)
{
    const double d = 0.005, k = 200, h = 40, m = sqrt(4 * h / (k * d)), pi = acos(-1);
    return (Fin){ml / m, pi * d * d / 4, pi * d, k, h, tip * k * m};
}

/* sqrt(h P k A) theta_b (sinh + H cosh) / (cosh + H sinh) at m L, H = h_tip / (k m). */
static double closed_form(const Fin *f, double theta_base)
{
    double m = sqrt(f->h * f->perimeter / (f->conductivity * f->area)), x = m * f->length;
    double tip = f->h_tip / (f->conductivity * m);
    return sqrt(f->h * f->perimeter * f->conductivity * f->area) * theta_base *
           (sinh(x) + tip * cosh(x)) / (cosh(x) + tip * sinh(x));
}

/* S04: insulated tip, m L from 0.1 to 5, on 50 cells. */
static void test_fin_heat_rate(void)
{
    double err = 0, eta = 0, temp = 0, theta[CELLS];
    int compared = 0;
    for (int i = 0; i < LENGTHS; i++) {
        Fin f = pin(ML[i], 0);
        double q;
        if (fin_solve(&f, 80, CELLS, &q, theta) != 0) {
            continue;
        }
        err = worse(err, fabs(q / closed_form(&f, 80) - 1));
        eta = worse(eta, fabs(fin_efficiency(&f, CELLS) / (tanh(ML[i]) / ML[i]) - 1));
        for (int c = 0; c < CELLS; c++) {
            double left = ML[i] * (1 - (c + 0.5) / CELLS);
            temp = worse(temp, fabs(theta[c] / 80 - cosh(left) / cosh(ML[i])));
        }
        compared++;
    }
    CHECK(compared == LENGTHS);
    CHECK_LE(err, 0.005);
    CHECK_LE(eta, 0.005);
    CHECK_LE(temp, 0.005);
}

/* S05: a tip that gives off heat; the last value is that of a held tip in the limit. */
static void test_fin_tip(void)
{
    static const double tips[4] = {0.05, 0.5, 1, 20};
    double err = 0, theta[CELLS];
    int compared = 0;
    for (int i = 0; i < LENGTHS; i++) {
        for (int t = 0; t < 4; t++) {
            Fin f = pin(ML[i], tips[t]);
            double q;
            if (fin_solve(&f, 80, CELLS, &q, theta) == 0) {
                err = worse(err, fabs(q / closed_form(&f, 80) - 1));
                compared++;
            }
        }
    }
    CHECK(compared == 4 * LENGTHS);
    CHECK_LE(err, 0.005);
}

/* The error falls with the square of the cell size. */
static void test_fin_convergence(void)
{
    static double theta[FINE];
    Fin f = pin(2, 0.5);
    double last = NAN, low = INFINITY, high = 0;
    int compared = 0;
    for (int cells = 25; cells <= FINE; cells *= 2) {
        double q = NAN;
        compared += fin_solve(&f, 80, cells, &q, theta) == 0;
        double e = fabs(q / closed_form(&f, 80) - 1);
        if (cells > 25) {
            double order = log2(last / e);
            low = -worse(-low, -order);
            high = worse(high, order);
        }
        last = e;
    }
    printf("  order of the error: %.4f to %.4f\n", low, high);
    CHECK(compared == 7);
    CHECK(low >= 1.9 && high <= 2.1);
}

static void test_fin_refusals(void)
{
    Fin good = pin(1, 0), bad = good, cold = good;
    double q, theta[4];
    CHECK(fin_solve(&good, 80, 4, &q, theta) == 0);
    CHECK(fin_solve(&good, 80, 0, &q, theta) == -1 && fin_solve(&good, NAN, 4, &q, theta) == -1);
    bad.length = 0;
    CHECK(fin_solve(&bad, 80, 4, &q, theta) == -1 && isnan(fin_efficiency(&bad, 4)));
    bad = good;
    bad.h_tip = -1;
    CHECK(fin_solve(&bad, 80, 4, &q, theta) == -1);
    cold.h = 0;
    CHECK(fin_solve(&cold, 80, 4, &q, theta) == 0 && fabs(q) < 1e-12 && isnan(fin_efficiency(&cold, 4)));
}

int main(void)
{
    RUN(test_fin_heat_rate);
    RUN(test_fin_tip);
    RUN(test_fin_convergence);
    RUN(test_fin_refusals);
    CHECK_DONE();
}
