@** A driver program for spherical Mie scattering.

This program is intended to provide a convenient means for
calculating Mie scattering parameters.  The sphere, the medium, and the
wavelength are described by command-line options, and the results are 
written to |stdout| or to a file.

The index of refraction of the sphere and the wavelength in vacuum are
divided by the index of refraction of the medium before the calculation.

@ The real program is here
@(mie_main.c@>=

@<the include files@>@;
@<print version function@>@;
@<print usage function@>@;
@<option functions@>@;

int main (int argc, char **argv){

    @<Declare Mie variables@>@;

    @<Handle options@>@;

    for (k=0; k<n_lambda; k++) {
        double lambda0 = lambda_vac;
        if (n_lambda>1)
            lambda0 += k * (lambda_vac_last - lambda_vac) / (n_lambda-1);

        @<Allocate angle based arrays@>@;
        @<Print header@>@;

        mm.re = m.re/n_medium;
        mm.im = m.im/n_medium;
        lambda = lambda0 / n_medium;
        x = 2 * pi * radius * n_medium / lambda0;

        Mie (x, mm, mu, nangles, s1, s2, &qext, &qsca, &qback, &g);
        if (qsca < 0) {
            fprintf(stderr, "mie: the size parameter %g is too large (the limit is 20000)\n", x);
            exit(1);
        }

        @<Print summary@>@;
        @<Print phase function@>@;
        @<Free angle based arrays@>@;
    }
    return 0;
}


@ @<the include files@>=

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "mie_array.h"
#include "mie_complex.h"
#include "mie.h"
#include "mygetopt.h"
#include "version.h"

extern char *optarg;
extern int   optind;

@ Variables.

@<Declare Mie variables@>=

#define UNINITIALIZED -99
char *g_out_name = NULL;
double pi=3.14159265358979;

double area;
long i, k;
struct c_complex m, mm;

struct c_complex *s1 = NULL;
struct c_complex *s2 = NULL;
double *parallel = NULL;
double *perpen = NULL;
double *phasefn = NULL;
double *mu = NULL;

double x, qext, qsca, qback, g;

double radius  = 0.525;
double lambda_vac  = 0.6328;
double lambda_vac_last  = UNINITIALIZED;
double lambda  = 0.6328;
long  nangles  = 0;
long  n_lambda  = 1;
double density = 1;
double n_medium = 1.0;
m.re = 1.55;
m.im = 0.00;


@ These functions convert the value of an option to a number.  Anything that
is not entirely a number is an error, so a typing mistake cannot be 
mistaken for a result.

@<option functions@>=
static void option_error(int option, char *text, char *wanted)
{
    fprintf(stderr, "mie: -%c %s is not %s\n", option, text, wanted);
    exit(1);
}

static double number_option(int option, char *text)
{
    char *end;
    double value = strtod(text, &end);
    if (end == text || *end != '\0' || value != value || fabs(value) > 1e300) 
        option_error(option, text, "a number");
    return value;
}

static double positive_option(int option, char *text)
{
    double value = number_option(option, text);
    if (value <= 0) option_error(option, text, "a positive number");
    return value;
}

static long count_option(int option, char *text, long smallest)
{
    double value = number_option(option, text);
    if (value < smallest || value > 1e6 || value != floor(value)) 
        option_error(option, text, smallest ? "a positive integer" : "an integer that is not negative");
    return (long) value;
}

@ use |my_getopt| to process options.

@<Handle options@>=
{
    int c;  /* |char| is unsigned on some computers and would never equal |EOF| */
    while ((c = my_getopt(argc, argv, "h?qvm:l:L:n:r:i:o:d:p:P:")) != EOF) {
        switch (c) {

            case 'r':
                radius = positive_option('r', optarg);
                break;

            case 'm':
                n_medium = positive_option('m', optarg);
                break;

            case 'n':
                m.re = positive_option('n', optarg);
                break;

            case 'l':
                lambda_vac = positive_option('l', optarg);
                break;

            case 'L':
                lambda_vac_last = positive_option('L', optarg);
                break;

            case 'i':  /* the sign does not matter */
                m.im = -fabs(number_option('i', optarg));
                break;

            case 'p':
                nangles = count_option('p', optarg, 0);
                break;

            case 'P':
                n_lambda = count_option('P', optarg, 1);
                break;

            case 'd':
                density = number_option('d', optarg);
                if (density < 0) option_error('d', optarg, "a number that is not negative");
                break;

            case 'o':
                g_out_name = optarg;
                break;

            case 'q':
                break;  /* nothing is written to |stderr| except errors */

            case 'v':
                print_version();
                break;

            case 'h':
                print_usage(0);
                break;

            default:
                print_usage(1);
                break;
        }
    }

    argc -= optind;
    argv += optind;

    if (argc > 0) {
        fprintf(stderr, "No file support.  Sorry.\n");
        exit(1);
    }

    if (g_out_name!=NULL) {
        if (freopen(g_out_name,"w",stdout)==NULL) {
            fprintf(stderr, "Could not open file <%s> for output", g_out_name);
            exit(1);
        }
    }

    if (lambda_vac_last != UNINITIALIZED && n_lambda == 1) {
        n_lambda = 11;
    }

    if (lambda_vac_last == UNINITIALIZED)
        lambda_vac_last = lambda_vac;
}

@   @<Allocate angle based arrays@>=
  if (nangles>0) {
      mu = new_darray (nangles);
      for (i=0;i<nangles;i++)
        mu[i] = cos(2*pi/nangles*i);

      parallel = new_darray (nangles);
      perpen = new_darray (nangles);
      phasefn = new_darray (nangles);
      s1 = new_carray (nangles);
      s2 = new_carray (nangles);
  }

@   @<Free angle based arrays@>=
  if (nangles>0) {
      free_darray(mu);
      free_darray(parallel);
      free_darray(perpen);
      free_darray(phasefn);
      free_carray(s1);
      free_carray(s2);
  }


@ Print a header then the angles.  Make sure everything lines up.

@<Print header@>=
    if (k == 0) {
        printf("# Mie Scattering                # Version %s\n", Version);
        printf("# Oregon Medical Laser Center   # https://omlc.org/software/mie\n");
        printf("# by Scott Prahl                # scott.prahl@@oit.edu\n");
        printf("#\n");
    }

@ @<Print summary@>=
{
    double mut, mus,musp;

    area = pi * radius * radius;
    mut = density*qext*area*1000;
    mus = density*qsca*area*1000;
    musp = mus *(1.0 - g);

    if (k == 0) {
        printf("# radius     \t%9.5f\t [microns]     (sphere radius)\n",radius);
        printf("# n_medium   \t%9.5f\t [---]         (refractive index of medium)\n",n_medium);
        printf("# n_real     \t%9.5f\t [---]         (refractive index of sphere)\n",m.re);
        printf("# n_imag     \t%9.5f\t [---]         (absorption of sphere)\n",m.im);
        printf("# lambda_vac \t%9.5f\t [microns]     (wavelength in vacuum)\n",lambda0);
        printf("# density    \t%9.5f\t [#/micron^3]  (spheres per cubic micron)\n",density);
        printf("#\n");
        printf("# lambda \t  g     \t  Qsca   \t  Qext   \t  Qback  \t  mu_s  \t   mu_s' \t  mu_t\n");
    }

    if (n_lambda == 1) {
        printf("# lambda     \t%9.5f\t [microns]     (wavelength in medium)\n",lambda);
        printf("# X          \t%9.5f\t [---]         (size parameter)\n",x);
        printf("# g          \t%9.5g\t [---]         (average cosine of phase function)\n",g);
        printf("# Qsca       \t%9.5g\t [---]         (scattering efficiency)\n",qsca);
        printf("# Qext       \t%9.5g\t [---]         (extinction efficiency)\n",qext);
        printf("# Qback      \t%9.5g\t [---]         (backscattering efficiency)\n",qback);
        printf("# Csca       \t%9.5g\t [micron^2]    (scattering cross section)\n",qsca*area);
        printf("# Cext       \t%9.5g\t [micron^2]    (extinction cross section)\n",qext*area);
        printf("# Cback      \t%9.5g\t [micron^2]    (backscattering cross section)\n",qback*area);
        printf("# mu_s       \t%9.5g\t [1/mm]        (scattering coefficient)\n",mus);
        printf("# mu_s'      \t%9.5g\t [1/mm]        (reduced scattering coefficient)\n",musp);
        printf("# mu_t       \t%9.5g\t [1/mm]        (total attenuation coefficient)\n",mut);
    } else {
        printf("%9.5f\t",lambda0);
        printf("%9.5f\t",g);
        printf("%9.5f\t",qsca);
        printf("%9.5f\t",qext);
        printf("%9.5f\t",qback);
        printf("%9.2f\t",mus);
        printf("%9.2f\t",musp);
        printf("%9.2f\n",mut);
    }
}

@ @<Print phase function@>=
    if (nangles>0) {
        int j;
        double max_natural, max_perpen, max_parallel;

        for (i = 0; i < nangles; ++i) {
            parallel[i] = c_norm (s2[i]) / (x*x * qsca) / pi;
            perpen[i]   = c_norm (s1[i]) / (x*x * qsca) / pi;
            phasefn[i] = (parallel[i] + perpen[i]) / 2.0;
        }

        max_natural = phasefn[0];
        max_perpen  = perpen[0];
        max_parallel= parallel[0];

        for (i = 0; i < nangles; ++i) {
            if (phasefn[i]  > max_natural)  max_natural  = phasefn[i];
            if (parallel[i] > max_parallel) max_parallel = parallel[i];
            if (perpen[i]   > max_perpen)   max_perpen   = perpen[i];
        }

        printf("#\n");
        printf("#   The second column is normalized so that the integral of it over \n");
        printf("#   4*pi steradians will be unity.  The average of the 3rd & 4th\n");
        printf("#   columns is the second.  The next three columns are normalized\n");
        printf("#   to the value at 0 degrees. \n");
        printf("#\n");
        printf("#       natural      = (|S1|^2+|S2|^2)/2*1/(pi X^2 Qsca)\n");
        printf("#       perpen       = |S1|^2/(pi X^2 Qsca)\n");
        printf("#       parallel     = |S2|^2/(pi X^2 Qsca)\n");
        printf("#       polarization = (|S1|^2-|S2|^2)/(|S1|^2+|S2|^2)\n");
        printf("#       S33          =  Real(S2 * S1^*)\n");
        printf("#       S34          = -Imag(S2 * S1^*)\n");
        printf("#\n");

        printf("##theta\t natural \t perpen \t parallel");
        printf("\t natural \t perpen \t parallel\t polarization \t   S33   \t   S34\n");
        for (j = 0; j < nangles; j++) {
            double angle,d,polar,s33,s34;
            struct c_complex t;

            i = j + nangles / 2 + 1;
            if (i >= nangles) i -= nangles;

            if (i <= nangles / 2)
                angle = 180.0/pi*acos(mu[i]);
            else
                angle = -180.0/pi*acos(mu[i]);

            t     = c_mul(s2[i],c_conj(s1[i]));
            d     = (c_norm(s1[i])+c_norm(s2[i]))/2.0;
            polar = (c_norm(s1[i])-c_norm(s2[i]))/2.0/d;
            s33   = (t.re)/d;
            s34   = -(t.im)/d;
            printf("%6.3f\t%8.5f\t%8.5f\t%8.5f",
                   angle,phasefn[i],perpen[i],parallel[i]);
            printf("\t% 6.5f\t% 6.5f\t% 6.5f",
                   phasefn[i]/max_natural,
                   perpen[i]/max_perpen,
                   parallel[i]/max_parallel);
            printf("\t% 8.5f\t% 8.5f\t% 8.5f\n", polar, s33, s34);
        }
    }

@ @<print version function@>=

static void print_version(void)
{
    fprintf(stderr, "mie %s\n\n",Version);
    fprintf(stderr, "Copyright 1997-2026 Scott Prahl\n");
    fprintf(stderr, "BSD 3-Clause License.  There is NO warranty; see the LICENSE file.\n");
    exit(0);
}

@ @<print usage function@>=
static void print_usage(int status)
{
    fprintf(stderr, "mie %s\n\n",Version);
    fprintf(stderr, "Calculates spherical Mie scattering phase function\n\n");
    fprintf(stderr, "Usage:\n");
    fprintf(stderr, "    mie [-l lambda] [-r radius] [-n index] ");
    fprintf(stderr, "[-i imag index] [-d density] [-p phase angles]\n\n");
    fprintf(stderr, "Options:\n");
    fprintf(stderr, "    -o filename           # explicitly specify filename for output\n");
    fprintf(stderr, "    -q                    # quiet --- omit output to stderr\n\n");
    fprintf(stderr, "    -d  density           # density (spheres/micron^3)  [default=1.000]\n");
    fprintf(stderr, "    -i  imag_index        # imag index, either sign     [default=0.000]\n");
    fprintf(stderr, "    -l  lambda_vac        # wavelength in vacuum        [default=0.6328]\n");
    fprintf(stderr, "    -L  last_lambda       # last wavelength in vacuum   [default=none ]\n");
    fprintf(stderr, "    -m  index_of_medium   # refractive index of medium  [default=1.000]\n");
    fprintf(stderr, "    -n  real_index        # real index of refraction    [default=1.550]\n");
    fprintf(stderr, "    -p  num_of_angles     # number of angles            [default=0    ]\n");
    fprintf(stderr, "    -P  num_of_lambda     # number of wavelengths       [default=11 with -L]\n");
    fprintf(stderr, "    -r  radius            # sphere radius [microns]     [default=0.525]\n\n");
    fprintf(stderr, "    -h                    # display help\n");
    fprintf(stderr, "    -v                    # version information\n\n");
    fprintf(stderr, "Examples:\n");
    fprintf(stderr, "    mie -p 40         # Bohren & Huffman Appendix A\n");
    fprintf(stderr, "    mie -m 1 -n 1.33 -p 40 -r 0.525\n");
    fprintf(stderr, "    mie -l 0.500 -L 0.600 -m 1.33 -n 1.55 -r 0.525\n\n");

    fprintf(stderr, "Report bugs to scott.prahl@@oit.edu\n\n");
    exit(status);
}
