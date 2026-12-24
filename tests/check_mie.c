/* Compare the library with the reference values in the files on the command line.
 *
 * The exit status is 1 if anything is wrong.  See published.txt for the format.
 */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "mie_array.h"
#include "mie_complex.h"
#include "mie_cylinder.h"
#include "mie_lobatto.h"
#include "mie.h"

static int checks = 0, failures = 0;

static void check(const char *where, const char *what, double value, double wanted, double tolerance)
{
    checks++;
    if (fabs(value - wanted) <= tolerance) return;	/* also fails for nan */
    failures++;
    printf("FAIL %s: %s is %.10g but should be %.10g\n", where, what, value, wanted);
}

/* read numbers after the first character, with nan for a dash */
static int numbers(const char *line, double *v, int most)
{
    char copy[512], *word;
    int n = 0;

    strncpy(copy, line + 1, sizeof(copy) - 1);
    copy[sizeof(copy) - 1] = '\0';
    for (word = strtok(copy, " \n"); word != NULL && n < most; word = strtok(NULL, " \n"))
	v[n++] = strcmp(word, "-") == 0 ? NAN : atof(word);
    return n;
}

static void check_file(const char *name, int relative)
{
    static const char *names[4] = {"qext", "qsca", "qback", "g"};
    static const char *parts[4] = {"S1.re", "S1.im", "S2.re", "S2.im"};
    char line[512], where[600];
    double v[9], q[4], s[4], mu, tol;
    int i, before = checks;
    FILE *f = fopen(name, "r");

    if (f == NULL) {
	printf("could not open %s\n", name);
	exit(1);
    }

    while (fgets(line, sizeof(line), f) != NULL) {
	if (line[0] == '#' || line[0] == '\n') continue;
	line[strcspn(line, "\r\n")] = '\0';
	sprintf(where, "%.60s", line);

	if (line[0] == 'Q' && numbers(line, v, 9) == 8) {
	    ez_Mie_Full(v[0], v[1], v[2], 0, NULL, NULL, NULL, NULL, NULL, &q[0], &q[1], &q[2], &q[3]);
	    for (i = 0; i < 4; i++) {
		if (isnan(v[3 + i])) continue;
		tol = v[7];
		if (relative) tol *= i < 3 ? fabs(v[3 + i]) : 1;
		check(where, names[i], q[i], v[3 + i], tol);
	    }
	} else if (line[0] == 'A' && numbers(line, v, 9) == 5) {
	    ez_Mie_Full(v[0], v[1], v[2], 0, NULL, NULL, NULL, NULL, NULL, &q[0], &q[1], &q[2], &q[3]);
	    check(where, "qabs", q[0] - q[1], v[3], v[4]);
	} else if (line[0] == 'S' && numbers(line, v, 9) == 9) {
	    double size = sqrt((v[4] * v[4] + v[5] * v[5] + v[6] * v[6] + v[7] * v[7]) / 2);
	    mu = v[3];
	    ez_Mie_Full(v[0], v[1], v[2], 1, &mu, &s[0], &s[1], &s[2], &s[3], &q[0], &q[1], &q[2], &q[3]);
	    for (i = 0; i < 4; i++)
		check(where, parts[i], s[i], v[4 + i], relative ? v[8] * size : v[8]);
	} else {
	    printf("FAIL cannot understand <%s> in %s\n", line, name);
	    failures++;
	}
    }
    fclose(f);
    if (checks == before) {
	printf("FAIL there are no reference values in %s\n", name);
	failures++;
    }
}

/* three ways to find the logarithmic derivative */
static void check_derivative(void)
{
    struct c_complex z = c_set(62 * 1.28, -62 * 1.37), y, *D = new_carray(50);

    check("Lentz_Dn", "D_9(1)", Lentz_Dn(c_set(1.0, 0.0), 9).re, 9.95228198, 1e-8);
    y = Lentz_Dn(z, 10);
    check("Lentz_Dn", "D_10.re", y.re, 0.004087, 1e-6);
    check("Lentz_Dn", "D_10.im", y.im, 1.000262, 1e-6);
    Dn_up(z, 50, D);
    check("Dn_up", "D_10.re", D[10].re, 0.004087, 1e-6);
    check("Dn_up", "D_10.im", D[10].im, 1.000262, 1e-6);
    Dn_down(z, 50, D);
    check("Dn_down", "D_10.re", D[10].re, 0.004087, 1e-6);
    check("Dn_down", "D_10.im", D[10].im, 1.000262, 1e-6);
    y = Lentz_Dn(z, 49);
    check("Dn_down", "last D.re", D[49].re, y.re, 1e-12);
    check("Dn_down", "last D.im", D[49].im, y.im, 1e-12);
    free_carray(D);
}

/* n points integrate x^k exactly when k <= 2n-3 */
static void check_lobatto(void)
{
    double x[9], w[9], sum;
    int i, k;

    Lobatto(-1.0, 1.0, x, w, 9);
    for (k = 0; k <= 15; k++) {
	sum = 0;
	for (i = 0; i < 9; i++) sum += w[i] * pow(x[i], k);
	check("Lobatto", "integral of x^k", sum, k % 2 ? 0.0 : 2.0 / (k + 1), 1e-12);
    }
}

/* cylinders at normal incidence; the efficiencies were calculated separately from
 * equations 8.30 and 8.32 in Bohren and Huffman with 30 digits (mpmath) */
static void check_cylinder(void)
{
    const double pi = 3.14159265358979;
    static const double cases[3][4] = {	/* x, m, parallel, perpendicular */
	{0.5, 1.33, 0.09564522305, 0.02256370507},
	{5.21281966857, 1.55, 2.097164476, 1.927819417},
	{20.0, 1.5, 1.483740232, 1.478380639}
    };
    struct c_complex t1[1], t2[1], t3[1], extpar, extper;
    double theta[1] = {0.0}, scapar, scaper;
    int i;

    for (i = 0; i < 3; i++) {
	const double *c = cases[i];
	MieCylinder(c[0], c_set(c[1], 0.0), pi / 2, theta, 1, t1, t2, t3, &extpar, &extper, &scapar, &scaper);
	check("MieCylinder", "qscpar", scapar, c[2], 1e-6);
	check("MieCylinder", "qscper", scaper, c[3], 1e-6);
	check("MieCylinder", "qexpar", extpar.re, c[2], 1e-6);
	check("MieCylinder", "qexper", extper.re, c[3], 1e-6);
    }
}

int main(int argc, char **argv)
{
    int i;

    for (i = 1; i < argc; i++)
	check_file(argv[i], strstr(argv[i], "miepython") != NULL);
    check_derivative();
    check_lobatto();
    check_cylinder();

    printf("%d values checked, %d wrong\n", checks, failures);
    return failures > 0;
}
