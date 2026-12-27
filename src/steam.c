/* Water and steam by the IAPWS Industrial Formulation 1997 (IF97), regions 1, 2 and 4.
 * The coefficients are those of the release IAPWS R7-97(2012). */
#include "steam.h"

#include <math.h>
#include <stddef.h>

typedef struct {
    int i, j;
    double n;
} Term;

static const double R = 461.526; /* J/(kg K) */

/* Region 1: gamma = sum n (7.1 - pi)^i (tau - 1.222)^j, pi = p / 16.53 MPa, tau = 1386 K / T. */
static const Term REGION1[] = {
    {0, -2, 0.14632971213167}, {0, -1, -0.84548187169114}, {0, 0, -3.756360367204},
    {0, 1, 3.3855169168385}, {0, 2, -0.95791963387872}, {0, 3, 0.15772038513228},
    {0, 4, -0.016616417199501}, {0, 5, 0.00081214629983568}, {1, -9, 0.00028319080123804},
    {1, -7, -0.00060706301565874}, {1, -1, -0.018990068218419}, {1, 0, -0.032529748770505},
    {1, 1, -0.021841717175414}, {1, 3, -5.283835796993e-05}, {2, -3, -0.00047184321073267},
    {2, 0, -0.00030001780793026}, {2, 1, 4.7661393906987e-05}, {2, 3, -4.4141845330846e-06},
    {2, 17, -7.2694996297594e-16}, {3, -4, -3.1679644845054e-05}, {3, 0, -2.8270797985312e-06},
    {3, 6, -8.5205128120103e-10}, {4, -5, -2.2425281908e-06}, {4, -2, -6.5171222895601e-07},
    {4, 10, -1.4341729937924e-13}, {5, -8, -4.0516996860117e-07}, {8, -11, -1.2734301741641e-09},
    {8, -6, -1.7424871230634e-10}, {21, -29, -6.8762131295531e-19},
    {23, -31, 1.4478307828521e-20}, {29, -38, 2.6335781662795e-23},
    {30, -39, -1.1947622640071e-23}, {31, -40, 1.8228094581404e-24},
    {32, -41, -9.3537087292458e-26}};

/* Region 2, ideal gas part: ln(pi) + sum n tau^j, pi = p / 1 MPa, tau = 540 K / T. */
static const Term REGION2_IDEAL[] = {
    {0, 0, -9.6927686500217}, {0, 1, 10.086655968018}, {0, -5, -0.005608791128302},
    {0, -4, 0.071452738081455}, {0, -3, -0.40710498223928}, {0, -2, 1.4240819171444},
    {0, -1, -4.383951131945}, {0, 2, -0.28408632460772}, {0, 3, 0.021268463753307}};

/* Region 2, residual part: sum n pi^i (tau - 0.5)^j. */
static const Term REGION2_RESIDUAL[] = {
    {1, 0, -0.0017731742473213}, {1, 1, -0.017834862292358}, {1, 2, -0.045996013696365},
    {1, 3, -0.057581259083432}, {1, 6, -0.05032527872793}, {2, 1, -3.3032641670203e-05},
    {2, 2, -0.00018948987516315}, {2, 4, -0.0039392777243355}, {2, 7, -0.043797295650573},
    {2, 36, -2.6674547914087e-05}, {3, 0, 2.0481737692309e-08}, {3, 1, 4.3870667284435e-07},
    {3, 3, -3.227767723857e-05}, {3, 6, -0.0015033924542148}, {3, 35, -0.040668253562649},
    {4, 1, -7.8847309559367e-10}, {4, 2, 1.2790717852285e-08}, {4, 3, 4.8225372718507e-07},
    {5, 7, 2.2922076337661e-06}, {6, 3, -1.6714766451061e-11}, {6, 16, -0.0021171472321355},
    {6, 35, -23.895741934104}, {7, 0, -5.905956432427e-18}, {7, 11, -1.2621808899101e-06},
    {7, 25, -0.038946842435739}, {8, 8, 1.1256211360459e-11}, {8, 36, -8.2311340897998},
    {9, 13, 1.9809712802088e-08}, {10, 4, 1.0406965210174e-19}, {10, 10, -1.0234747095929e-13},
    {10, 14, -1.0018179379511e-09}, {16, 29, -8.0882908646985e-11}, {16, 50, 0.10693031879409},
    {18, 57, -0.33662250574171}, {20, 20, 8.9185845355421e-25}, {20, 35, 3.0629316876232e-13},
    {20, 48, -4.2002467698208e-06}, {21, 21, -5.9056029685639e-26}, {22, 53, 3.7826947613457e-06},
    {23, 39, -1.2768608934681e-15}, {24, 26, 7.3087610595061e-29}, {24, 40, 5.5414715350778e-17},
    {24, 58, -9.436970724121e-07}};

/* Region 4, the boiling line. */
static const double BOILING[10] = {
    1167.0521452767,   -724213.16703206,   -17.073846940092, 12020.82470247,    -3232555.0322333,
    14.91510861353,    -4823.2657361591,   405113.40542057,  -0.23855557567849, 650.17534844798};

/* A dimensionless Gibbs function and its derivatives with respect to pi and tau. */
typedef struct {
    double g, pi, tau;
} Gibbs;

/* Adds sum n x^i y^j; dx is d x / d pi. */
static void add_terms(const Term *t, size_t count, double x, double y, double dx, Gibbs *g)
{
    for (size_t k = 0; k < count; k++) {
        double xi = pow(x, t[k].i), yj = pow(y, t[k].j);
        g->g += t[k].n * xi * yj;
        g->pi += t[k].i ? t[k].n * t[k].i * pow(x, t[k].i - 1) * dx * yj : 0;
        g->tau += t[k].j ? t[k].n * t[k].j * xi * pow(y, t[k].j - 1) : 0;
    }
}

static Steam from_gibbs(const Gibbs *g, double p, double t, double pi, double tau, double x)
{
    return (Steam){p, t, pi * g->pi * R * t / p, tau * g->tau * R * t, R * (tau * g->tau - g->g), x};
}

static Steam region1(double p, double t)
{
    double pi = p / 16.53e6, tau = 1386 / t;
    Gibbs g = {0, 0, 0};
    add_terms(REGION1, sizeof REGION1 / sizeof *REGION1, 7.1 - pi, tau - 1.222, -1, &g);
    return from_gibbs(&g, p, t, pi, tau, 0);
}

static Steam region2(double p, double t)
{
    double pi = p / 1e6, tau = 540 / t;
    Gibbs g = {log(pi), 1 / pi, 0};
    add_terms(REGION2_IDEAL, sizeof REGION2_IDEAL / sizeof *REGION2_IDEAL, 1, tau, 0, &g);
    add_terms(REGION2_RESIDUAL, sizeof REGION2_RESIDUAL / sizeof *REGION2_RESIDUAL, pi, tau - 0.5, 1, &g);
    return from_gibbs(&g, p, t, pi, tau, 1);
}

double steam_saturation_pressure(double t)
{
    if (!(t >= 273.15 && t <= 647.096)) {
        return NAN;
    }
    const double *n = BOILING;
    double u = t + n[8] / (t - n[9]);
    double a = u * u + n[0] * u + n[1], b = n[2] * u * u + n[3] * u + n[4];
    double c = n[5] * u * u + n[6] * u + n[7];
    return 1e6 * pow(2 * c / (sqrt(b * b - 4 * a * c) - b), 4);
}

double steam_saturation_temperature(double p)
{
    if (!(p >= 611.2126 && p <= 22.064e6)) {
        return NAN;
    }
    const double *n = BOILING;
    double u = pow(p / 1e6, 0.25);
    double e = u * u + n[2] * u + n[5], f = n[0] * u * u + n[3] * u + n[6];
    double g = n[1] * u * u + n[4] * u + n[7];
    double d = 2 * g / (-f - sqrt(f * f - 4 * e * g));
    return 0.5 * (n[9] + d - sqrt((n[9] + d) * (n[9] + d) - 4 * (n[8] + n[9] * d)));
}

int steam_state(double p, double t, Steam *state)
{
    if (!state || !(p > 0 && p <= 100e6) || !(t >= 273.15 && t <= 1073.15)) {
        return -1;
    }
    if (t <= 623.15) {
        *state = p > steam_saturation_pressure(t) ? region1(p, t) : region2(p, t);
        return 0;
    }
    /* Above 623.15 K region 2 ends at this pressure and the critical region 3 begins. */
    double edge = 1e6 * (348.05185628969 + t * (-1.1671859879975 + t * 1.0192970039326e-3));
    if (t < 863.15 && p > edge) {
        return -1;
    }
    *state = region2(p, t);
    return 0;
}

int steam_saturated(double p, Steam *liquid, Steam *vapour)
{
    double t = steam_saturation_temperature(p);
    if (!liquid || !vapour || !(t <= 623.15)) {
        return -1;
    }
    *liquid = region1(p, t);
    *vapour = region2(p, t);
    return 0;
}

/* h or s of a state. */
static double value(const Steam *s, int entropy)
{
    return entropy ? s->s : s->h;
}

static int find(double p, double want, int entropy, Steam *state)
{
    Steam f, g, m;
    if (!state || !isfinite(want) || steam_saturated(p, &f, &g) != 0) {
        return -1;
    }
    double low = value(&f, entropy), high = value(&g, entropy);
    if (want >= low && want <= high) {
        double x = (want - low) / (high - low);
        *state = (Steam){p, f.t, f.v + x * (g.v - f.v), f.h + x * (g.h - f.h), f.s + x * (g.s - f.s), x};
        return 0;
    }
    /* Both rise with the temperature within one phase. */
    const int liquid = want < low;
    double lo = liquid ? 273.15 : f.t, hi = liquid ? f.t : 1073.15;
    Steam ends[2] = {liquid ? region1(p, lo) : g, liquid ? f : region2(p, hi)};
    if (want < value(&ends[0], entropy) || want > value(&ends[1], entropy)) {
        return -1;
    }
    for (int i = 0; i < 60; i++) {
        double mid = 0.5 * (lo + hi);
        m = liquid ? region1(p, mid) : region2(p, mid);
        *(value(&m, entropy) < want ? &lo : &hi) = mid;
    }
    *state = liquid ? region1(p, hi) : region2(p, hi);
    return 0;
}

int steam_at_entropy(double p, double s, Steam *state)
{
    return find(p, s, 1, state);
}

int steam_at_enthalpy(double p, double h, Steam *state)
{
    return find(p, h, 0, state);
}
