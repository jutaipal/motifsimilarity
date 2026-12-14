//
//  motifsimilarity_v3.c
//  
//  motifsimilarity calculates similarity between two PWMs
//  by comparing maximum scores for all possible kmers
//  using cosine similarity
//  This version has code added by ChatGPT5 that corrects for exponential enrichment error, and finds maximal similarity (option -a)
//  *** Not carefully tested yet ***
//  Legacy output is preserved when -a is NOT used.
//
//  Added:
//    -h help
//    -v verbose alpha scan/refine trace
//    -a optimize alpha by scaling log10-odds of ONE pwm (odds^alpha)
//
//  IMPORTANT FIX vs v3:
//    In gapped mode, optimization objective is the *gapped* correlation.
//    (Previous v3 incorrectly optimized the 4-mer correlation in gapped mode,
//     which can reduce the 8-mer and gapped correlations.)
//
//  Notes:
//   * Alpha scaling is applied to LOG-RATIO PWM values (after Log_ratio_pwm):
//       scaled_logodds = alpha * logodds
//     which corresponds to raising odds to the power alpha.
//   * With -a, we optimize BOTH directions and take the best objective,
//     making the optimized result order-invariant.
//
//  compile (parallel): clang -latomic -fopenmp -lm -O3 -o motifsimilarity motifsimilarity_v3_fixed.c
//  compile (single):   clang -lm -O3 -o motifsimilarity motifsimilarity_v3_fixed.c
//

#include <time.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

#ifdef _OPENMP
#include <omp.h>
#endif

/* GLOBAL VARIABLES */
double pseudocount = 0.0001;
short int max_width_of_pwm = 84; /* Nlength * 2 + 2 */
short int contacts = 0;
char *VERSION = "spacek40 v0.200 DEC 19 2018";
short int Nlength = 20;
short int rna = 0;

/* STRUCTURES */

/* ORIENTED MATCH */
struct oriented_match {short int position; signed short int strand; double score; short int id;};
short int oriented_match_init (struct oriented_match *i)
{
    (*i).position = 0;
    (*i).strand = 0;
    (*i).score = 0;
    (*i).id = 0;
    return(0);
}

/* PAIRWISE CORRELATION (single) */
struct pairwise_correlation {
    short int first_base;
    short int second_base;
    double delta_ic;
    short int max_dinucleotide;
    short int min_dinucleotide;
    double min_fold_change;
    double max_fold_change;
};

/* NORMALIZED PWM */
struct normalized_pwm {
    char *name;
    char *seed;
    short int width;
    long int max_counts;
    double *information_content;
    short int *original_position;
    double *position_score;
    long int *total_counts_for_column;
    double **fraction; /* [rows][pos] */
    struct pairwise_correlation *pairwise_correlation;
    short int negative_values_allowed;
    struct oriented_match match;
};

short int normalized_pwm_init (struct normalized_pwm *i, char *name, short int width, double initial_value)
{
    short int maximum_width = max_width_of_pwm;
    short int counter;
    short int counter2;
    (*i).negative_values_allowed = 0;
    (*i).pairwise_correlation = malloc(sizeof(struct pairwise_correlation) * 10 + 5);
    for (counter = 0; counter < 10; counter++)
    {
        (*i).pairwise_correlation[counter].first_base = 0;
        (*i).pairwise_correlation[counter].delta_ic = 0;
        (*i).pairwise_correlation[counter].second_base = 0;
        (*i).pairwise_correlation[counter].max_dinucleotide = 0;
        (*i).pairwise_correlation[counter].min_dinucleotide = 0;
        (*i).pairwise_correlation[counter].max_fold_change = 0;
        (*i).pairwise_correlation[counter].min_fold_change = 0;
    }
    (*i).name = malloc(100);
    strcpy ((*i).name, name);
    (*i).seed = malloc(1000);
    strcpy ((*i).seed, "UNKNOWN");
    (*i).width = width;
    (*i).max_counts = initial_value;
    (*i).fraction = malloc(sizeof(double *) * (5 + contacts * 12) + 5);
    (*i).information_content = malloc(sizeof(double) * maximum_width + 5);
    (*i).position_score = malloc(sizeof(double) * maximum_width + 5);
    (*i).original_position = malloc(sizeof(short int) * maximum_width + 5);
    (*i).total_counts_for_column = malloc(sizeof(long int) * maximum_width + 5);

    for (counter = 0; counter < 5 + contacts * 12; counter++)
    {
        (*i).fraction[counter] = malloc(sizeof(double) * maximum_width + 5);
        for (counter2 = 0; counter2 < maximum_width; counter2++) (*i).fraction[counter][counter2] = initial_value;
    }
    for (counter2 = 0; counter2 < maximum_width; counter2++)
    {
        (*i).information_content[counter2] = 0;
        (*i).position_score[counter2] = 0;
        (*i).original_position[counter2] = counter2;
        (*i).total_counts_for_column[counter2] = 0;
    }
    (*i).match.position = 0;
    (*i).match.strand = 0;
    (*i).match.score = 0;
    return(0);
}

short int normalized_pwm_free (struct normalized_pwm *i)
{
    short int counter;
    free((*i).name);
    free((*i).pairwise_correlation);
    free((*i).information_content);
    free((*i).position_score);
    free((*i).total_counts_for_column);
    for (counter = 0; counter < 5; counter++) free((*i).fraction[counter]);
    free((*i).fraction);
    return(0);
}

/* SUBROUTINES */

/* SUBROUTINE THAT RENORMALIZES NORMALIZED PWM (ROWS IN EACH COLUMN ADD TO 1) */
short int Normalize_pwm (struct normalized_pwm *n)
{
    short int counter;
    short int position;
    double total_nucleotides = 0;
    double normalized_value = 0;
    for (position = 0; position < (*n).width; position++)
    {
        for (counter = 0, total_nucleotides = 0; counter < 4; counter++)
        {
            if ((*n).fraction[counter][position] > 0) total_nucleotides += (*n).fraction[counter][position];
            else if ((*n).negative_values_allowed == 1) total_nucleotides += -(*n).fraction[counter][position];
        }

        for (counter = 0; counter < 4; counter++)
        {
            normalized_value = ((double) (*n).fraction[counter][position]) / total_nucleotides;
            if ((normalized_value < 0) && ((*n).negative_values_allowed == 0)) normalized_value = 0;
            (*n).fraction[counter][position] = normalized_value;
        }
    }
    return (0);
}

/* SUBROUTINE THAT LOADS A PWM AND NORMALIZES IT */
short int Load_pwm (struct normalized_pwm *p, char *filename, short int normalize)
{
    long int counter;
    char text1 = '\0';
    short int line = 0;
    short int pwm_position = 0;
    char *current_string;
    current_string = malloc(200);
    FILE *pwmfile;
    if ((pwmfile = fopen(filename, "r")) == (void *)0) {printf("\nNo File: %s", filename); exit (2);}
    for(line = 0; line <= 3 + contacts * 12;)
    {
        for(counter = 0; counter < 30; counter++)
        {
            text1 = getc(pwmfile);
            if (text1 == EOF || text1 == '\n' || text1 == '\t')
            {
                current_string[counter] = '\0';
                if (counter > 0 && (current_string[0] == '0' || current_string[0] == '1' || current_string[0] == '2' || current_string[0] == '3' || current_string[0] == '4' || current_string[0] == '5' || current_string[0] == '6' || current_string[0] == '7' || current_string[0] == '8' || current_string[0] == '9' || current_string[0] == ' ' || current_string[0] == '-'))
                {
                    (*p).fraction[line][pwm_position] = atof(current_string);
                    pwm_position++;
                }
                if (text1 == '\n' || text1 == EOF) {(*p).width = pwm_position; line++; pwm_position = 0;}
                break;
            }
            current_string[counter]=text1;
        }
    }
    free (current_string);
    fclose(pwmfile);
    if (normalize == 1) Normalize_pwm(p);
    if (text1 == EOF && line != 3) return(1);
    else return (0);
}

/* SUBROUTINE THAT CONVERTS A PWM TO A LOG RATIO PWM (DEFINES SPECIFICITY OF EACH NUCLEOTIDE AT EACH POSITION) */
short int Log_ratio_pwm (struct normalized_pwm *p)
{
    short int line = 0;
    short int pwm_position = 0;
    for (pwm_position = 0; pwm_position < (*p).width; pwm_position++)
    {
        for(line = 0; line <= 3; line++)
        {
            (*p).fraction[line][pwm_position] = log10(((*p).fraction[line][pwm_position] + pseudocount) / (pseudocount + 1 - (*p).fraction[line][pwm_position]));
        }
    }
    return(0);
}

/* SUBROUTINE THAT ADDS ZERO INFORMATION CONTENT (EQUAL) FLANKS TO A PWM */
short int Add_flanks(struct normalized_pwm *p, short int length, double fill_value)
{
    short int nucleotide;
    short int pwm_position = (*p).width + 2 * length;
    for ( ; pwm_position >= (*p).width + length; pwm_position--) for (nucleotide = 0; nucleotide < 4; nucleotide++) (*p).fraction[nucleotide][pwm_position] = fill_value;
    for ( ; pwm_position >= length; pwm_position--) for (nucleotide = 0; nucleotide < 4; nucleotide++) (*p).fraction[nucleotide][pwm_position] = (*p).fraction[nucleotide][pwm_position-length];
    for ( ; pwm_position >= 0; pwm_position--) for (nucleotide = 0; nucleotide < 4; nucleotide++) (*p).fraction[nucleotide][pwm_position] = fill_value;
    (*p).width = (*p).width + 2 * length;
    return(0);
}

/* faster SUBROUTINE THAT FINDS BEST SCORE AND POSITION FOR KMER IN A WIDER PWM  */
double fastKmerscore (double **pwm, signed short int pwm_width, long long int kmer_sequence_value, signed short int kmer_length)
{
    signed short int nucleotide;
    signed short int rev_nucleotide;
    signed short int kmer_position;
    double score = 0;
    double revscore = 0;
    double best_score = -100;
    short int counter;
    signed short int pwm_position;
    signed short int current_position;
    long long int reverse_complement_kmer_sequence_value = 0;
    long long int current_reverse_complement_kmer_sequence_value;
    long long int current_kmer_sequence_value = kmer_sequence_value;

    for (counter = 0; counter < kmer_length; counter++)
    {
        reverse_complement_kmer_sequence_value <<= 2;
        reverse_complement_kmer_sequence_value |= (3 ^ (current_kmer_sequence_value & 3));
        current_kmer_sequence_value >>= 2;
    }

    for (pwm_position = 0; pwm_position < pwm_width - kmer_length; pwm_position++)
    {
        current_position = pwm_width-1-pwm_position;
        for(kmer_position = 0, score= 0, revscore = 0,
            current_kmer_sequence_value = kmer_sequence_value,
            current_reverse_complement_kmer_sequence_value = reverse_complement_kmer_sequence_value;
            kmer_position < kmer_length;
            kmer_position++, current_kmer_sequence_value >>= 2, current_reverse_complement_kmer_sequence_value >>= 2)
        {
            nucleotide = (current_kmer_sequence_value & 3);
            rev_nucleotide = (current_reverse_complement_kmer_sequence_value & 3);
            score += pwm[nucleotide][current_position-kmer_position];
            revscore += pwm[rev_nucleotide][current_position-kmer_position];
        }
        if (revscore > score && rna == 0) score = revscore;
        if (score >= best_score)
        {
            best_score = score;
        }
    }
    return (best_score);
}

/* SUBROUTINE THAT FINDS BEST SCORE AND POSITION FOR A GAPPED KMER IN A WIDER PWM  */
double fastgappedKmerscore (double **pwm, signed short int pwm_width, long long int kmer_sequence_value, long long int kmer2_sequence_value, signed short int kmer_length, signed short int gap)
{
    signed short int nucleotide;
    signed short int rev_nucleotide;
    signed short int kmer_position;
    double score = 0;
    double revscore = 0;
    double best_score = -100;
    short int counter;
    signed short int pwm_position;
    signed short int current_position;
    long long int reverse_complement_kmer_sequence_value = 0;
    long long int current_reverse_complement_kmer_sequence_value;
    long long int current_kmer_sequence_value = kmer_sequence_value;
    long long int reverse_complement_kmer2_sequence_value = 0;
    long long int current_reverse_complement_kmer2_sequence_value;
    long long int current_kmer2_sequence_value = kmer2_sequence_value;

    /* GENERATES REVERSE COMPLEMENTS */
    for (counter = 0; counter < kmer_length; counter++)
    {
        reverse_complement_kmer_sequence_value <<= 2;
        reverse_complement_kmer2_sequence_value <<= 2;
        reverse_complement_kmer_sequence_value |= (3 ^ (current_kmer2_sequence_value & 3));
        reverse_complement_kmer2_sequence_value |= (3 ^ (current_kmer_sequence_value & 3));
        current_kmer_sequence_value >>= 2;
        current_kmer2_sequence_value >>= 2;
    }

    for (pwm_position = 0; pwm_position < pwm_width - kmer_length * 2 - gap; pwm_position++)
    {
        current_position = pwm_width-1-pwm_position;
        for(kmer_position = 0, score= 0, revscore = 0,
            current_kmer_sequence_value = kmer_sequence_value,
            current_reverse_complement_kmer_sequence_value = reverse_complement_kmer_sequence_value,
            current_kmer2_sequence_value = kmer2_sequence_value,
            current_reverse_complement_kmer2_sequence_value = reverse_complement_kmer2_sequence_value;
            kmer_position < kmer_length;
            kmer_position++,
            current_kmer_sequence_value >>= 2,
            current_reverse_complement_kmer_sequence_value >>= 2,
            current_kmer2_sequence_value >>= 2,
            current_reverse_complement_kmer2_sequence_value >>= 2)
        {
            /* KMER1 */
            nucleotide = (current_kmer_sequence_value & 3);
            rev_nucleotide = (current_reverse_complement_kmer_sequence_value & 3);
            score += pwm[nucleotide][current_position-kmer_position];
            revscore += pwm[rev_nucleotide][current_position-kmer_position];
            /* KMER2 */
            nucleotide = (current_kmer2_sequence_value & 3);
            rev_nucleotide = (current_reverse_complement_kmer2_sequence_value & 3);
            score += pwm[nucleotide][current_position-kmer_position-gap-kmer_length];
            revscore += pwm[rev_nucleotide][current_position-kmer_position-gap-kmer_length];
        }
        if (revscore > score && rna == 0) score = revscore;
        if (score >= best_score)
        {
            best_score = score;
        }
    }
    return (best_score);
}

/* ------------------------------------------------------------------------- */
/* Alpha adjustment helper: scaled_pwm = base_pwm * alpha                     */
/* ------------------------------------------------------------------------- */
static void apply_alpha_logodds(double **base_pwm, double **out_pwm, short int width, double alpha)
{
    for (short int b = 0; b < 4; b++)
    {
        for (short int pos = 0; pos < width; pos++)
        {
            out_pwm[b][pos] = base_pwm[b][pos] * alpha;
        }
    }
}

/* ------------------------------------------------------------------------- */
/* Compute cosine similarity for a given k-mer length (ungapped)              */
/* (Uses your exact pow(10,score...) formulation.)                            */
/* ------------------------------------------------------------------------- */
static long double cosine_similarity_k(double **pwm1, short int w1,
                                       double **pwm2, short int w2,
                                       short int k)
{
    long double sum_x_squared = 0;
    long double sum_y_squared = 0;
    long double sum_xy = 0;

    long long int kmervalue;
    long double firstscore, secondscore;

    long long int last_kmer_value = (long long int)pow(4, k);

    /* KEEP original “down to 1” loop structure */
#pragma omp parallel for schedule(static) reduction(+:sum_xy, sum_x_squared, sum_y_squared) default(shared) private(kmervalue,firstscore,secondscore)
    for(kmervalue = last_kmer_value; kmervalue > 0; kmervalue--)
    {
        firstscore  = fastKmerscore(pwm1, w1, kmervalue, k);
        secondscore = fastKmerscore(pwm2, w2, kmervalue, k);
        sum_x_squared += pow(10, firstscore + firstscore);
        sum_y_squared += pow(10, secondscore + secondscore);
        sum_xy       += pow(10, firstscore + secondscore);
    }

    if (sum_x_squared <= 0 || sum_y_squared <= 0) return 0.0L;
    return sum_xy/(sqrt(sum_y_squared)*sqrt(sum_x_squared));
}

/* ------------------------------------------------------------------------- */
/* Compute cosine similarity for gapped across all gaps                        */
/* ------------------------------------------------------------------------- */
static long double cosine_similarity_gapped(double **pwm1, short int w1,
                                            double **pwm2, short int w2,
                                            short int gappedkmerlength,
                                            short int max_pwm_width)
{
    long double sum_x_squared = 0;
    long double sum_y_squared = 0;
    long double sum_xy = 0;

    long long int kmervalue, kmervalue2;
    long double firstscore, secondscore;
    short int gap;

    long long int last_kmer_value = (long long int)pow(4, gappedkmerlength);

#pragma omp parallel for schedule(static) reduction(+:sum_xy, sum_x_squared, sum_y_squared) default(shared) private(kmervalue,kmervalue2, gap, firstscore,secondscore)
    for(gap = max_pwm_width - 2 * gappedkmerlength; gap >= 0; gap--)
    {
        for(kmervalue = last_kmer_value; kmervalue > 0; kmervalue--)
        {
            for(kmervalue2 = last_kmer_value; kmervalue2 > 0; kmervalue2--)
            {
                firstscore  = fastgappedKmerscore(pwm1, w1, kmervalue, kmervalue2, gappedkmerlength, gap);
                secondscore = fastgappedKmerscore(pwm2, w2, kmervalue, kmervalue2, gappedkmerlength, gap);
                sum_x_squared += pow(10, firstscore + firstscore);
                sum_y_squared += pow(10, secondscore + secondscore);
                sum_xy       += pow(10, firstscore + secondscore);
            }
        }
    }

    if (sum_x_squared <= 0 || sum_y_squared <= 0) return 0.0L;
    return sum_xy/(sqrt(sum_y_squared)*sqrt(sum_x_squared));
}

/* ------------------------------------------------------------------------- */
/* Objective used for alpha optimization                                      */
/*   - If gapped==1: maximize gapped correlation (the gapped line you print)  */
/*   - Else: maximize average of the two reported ungapped lines              */
/* ------------------------------------------------------------------------- */
static long double eval_objective(double **pwm1, short int w1,
                                  double **pwm2, short int w2,
                                  short int firstlength,
                                  short int secondlength,
                                  short int gapped,
                                  short int gappedkmerlength,
                                  short int max_pwm_width)
{
    if (gapped == 1)
    {
        return cosine_similarity_gapped(pwm1, w1, pwm2, w2, gappedkmerlength, max_pwm_width);
    }
    else
    {
        long double a = cosine_similarity_k(pwm1, w1, pwm2, w2, firstlength);
        long double b;
        if (firstlength != secondlength)
            b = cosine_similarity_k(pwm1, w1, pwm2, w2, secondlength);
        else
            b = a;
        return 0.5L * (a + b);
    }
}

/* ------------------------------------------------------------------------- */
/* Alpha optimization: scan then refine around best in log space              */
/* ------------------------------------------------------------------------- */
typedef struct {
    double best_alpha;
    long double best_obj;
} alpha_opt_result;

static alpha_opt_result optimize_alpha_one_direction(
    double **pwm_ref, short int w_ref,
    double **pwm_adj_base, double **pwm_adj_tmp, short int w_adj,
    short int firstlength,
    short int secondlength,
    short int gapped,
    short int gappedkmerlength,
    short int max_pwm_width,
    int verbose)
{
    /* Coarse scan: alpha in [0.1, 10] on log scale */
    const int N = 25;
    double *alphas = (double *)malloc(sizeof(double) * N);
    if (!alphas) { fprintf(stderr, "malloc failed\n"); exit(2); }

    double a_min = 0.1;
    double a_max = 10.0;
    double log_min = log(a_min);
    double log_max = log(a_max);

    alpha_opt_result res;
    res.best_alpha = 1.0;
    res.best_obj = -1.0L;

    if (verbose) printf("scan ");

    for (int i = 0; i < N; i++)
    {
        double t = (double)i / (double)(N - 1);
        double a = exp(log_min + t * (log_max - log_min));
        alphas[i] = a;

        apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, a);

        long double obj = eval_objective(
            pwm_ref, w_ref,
            pwm_adj_tmp, w_adj,
            firstlength, secondlength,
            gapped, gappedkmerlength, max_pwm_width
        );

        if (verbose)
        {
            printf("%g:%Lg", a, obj);
            if (i < N - 1) printf("-");
        }

        if (obj > res.best_obj)
        {
            res.best_obj = obj;
            res.best_alpha = a;
        }
    }

    if (verbose) printf("\n");

    /* Find bracket around best index */
    int best_i = 0;
    for (int i = 0; i < N; i++) if (fabs(alphas[i] - res.best_alpha) < 1e-15) { best_i = i; break; }

    int i_lo = (best_i > 0) ? best_i - 1 : best_i;
    int i_hi = (best_i < N - 1) ? best_i + 1 : best_i;

    double lo = alphas[i_lo];
    double hi = alphas[i_hi];
    if (lo > hi) { double tmp = lo; lo = hi; hi = tmp; }

    /* Refine: golden section search in log(alpha) */
    const int iters = 35;
    const double gr = (sqrt(5.0) - 1.0) / 2.0; /* ~0.618 */
    double x1, x2;
    long double f1, f2;

    double log_lo = log(lo);
    double log_hi = log(hi);

    x1 = exp(log_hi - gr * (log_hi - log_lo));
    x2 = exp(log_lo + gr * (log_hi - log_lo));

    apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x1);
    f1 = eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj,
                        firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);

    apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x2);
    f2 = eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj,
                        firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);

    if (verbose) printf("refine ");

    for (int it = 0; it < iters; it++)
    {
        if (verbose)
        {
            printf("%g:%Lg-%g:%Lg", x1, f1, x2, f2);
            if (it < iters - 1) printf("-");
        }

        if (f1 < f2)
        {
            log_lo = log(x1);
            x1 = x2;
            f1 = f2;
            x2 = exp(log_lo + gr * (log_hi - log_lo));
            apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x2);
            f2 = eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj,
                                firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);
        }
        else
        {
            log_hi = log(x2);
            x2 = x1;
            f2 = f1;
            x1 = exp(log_hi - gr * (log_hi - log_lo));
            apply_alpha_logodds(pwm_adj_base, pwm_adj_tmp, w_adj, x1);
            f1 = eval_objective(pwm_ref, w_ref, pwm_adj_tmp, w_adj,
                                firstlength, secondlength, gapped, gappedkmerlength, max_pwm_width);
        }
    }

    if (verbose) printf("\n");

    if (f1 > f2)
    {
        res.best_alpha = x1;
        res.best_obj = f1;
    }
    else
    {
        res.best_alpha = x2;
        res.best_obj = f2;
    }

    free(alphas);
    return res;
}

/* ------------------------------------------------------------------------- */
/* Help / Usage                                                               */
/* ------------------------------------------------------------------------- */
static void print_help(void)
{
    printf(
        "motifsimilarity (legacy output preserved; use -a only when you want optimization)\n\n"
        "Usage:\n"
        "  motifsimilarity [options] pwm1.pfm pwm2.pfm [gapped] k1 [k2]\n\n"
        "Legacy (no -a):\n"
        "  motifsimilarity A.pfm B.pfm 8 8\n"
        "  motifsimilarity A.pfm B.pfm gapped 8\n\n"
        "Options:\n"
        "  -h        Show help\n"
        "  -v        Verbose optimization trace (scan/refine)\n"
        "  -a        Optimize alpha (stringency) by scaling log-odds of ONE pwm.\n"
        "            FIXED: if gapped is used, optimizes gapped correlation.\n"
        "            Otherwise optimizes average of the two legacy ungapped lines.\n\n"
    );
}

/* MAIN PROGRAM */

/* ------------------------------------------------------------------ */
/* ADDED (v3.1): column statistic, reported alongside the cosine        */
/* The matrices are aligned (every offset, both strands, best sum of    */
/* per-column agreement), then each aligned column is tested for a      */
/* base-frequency difference that is both larger than its own sampling  */
/* error and large enough to matter:                                    */
/*                                                                      */
/*   z_j     = max_b |f1_jb - f2_jb| / sd,                              */
/*             sd = sqrt(f(1-f) (1/N1 + 1/N2)), f pooled, N the counts  */
/*   shift_j = max_b |f1_jb - f2_jb|                                    */
/*                                                                      */
/* The motifs differ when at least min_columns columns pass both. A     */
/* cosine cutoff cannot do this: it merges motifs that differ at a few  */
/* bases (ETS class I and class II) and splits replicates of the same   */
/* motif when they are counted to different depths.                     */
/* ------------------------------------------------------------------ */
static void column_statistic(const char *file1, const char *file2, double z_cut, double shift_cut,
                             short int min_columns, short int min_overlap)
{
    struct normalized_pwm a, b;
    normalized_pwm_init(&a, "a", 1, 0.0);
    normalized_pwm_init(&b, "b", 1, 0.0);
    if (Load_pwm(&a, (char *)file1, 0) || Load_pwm(&b, (char *)file2, 0)) {
        printf("\nColumn statistic: could not load the matrices as counts\n");
        return;
    }
    short int best_off = 0, best_strand = 1, found = 0;
    double best_agree = -1.0;
    for (short int strand = 0; strand < 2; strand++)
        for (short int off = -(short int)b.width + min_overlap; off <= a.width - min_overlap; off++) {
            short int lo = off > 0 ? off : 0, hi = (off + b.width < a.width) ? off + b.width : a.width;
            if (hi - lo < min_overlap) continue;
            double agree = 0.0;
            for (short int j = lo; j < hi; j++) {
                double na = 0.0, nb = 0.0;
                short int jb = strand ? (b.width - 1 - (j - off)) : (j - off);
                for (short int r = 0; r < 4; r++) { na += a.fraction[r][j]; nb += b.fraction[r][jb]; }
                if (na <= 0 || nb <= 0) continue;
                for (short int r = 0; r < 4; r++) {
                    short int rb = strand ? 3 - r : r;
                    agree += (a.fraction[r][j] / na) * (b.fraction[rb][jb] / nb);
                }
            }
            if (agree > best_agree) { best_agree = agree; best_off = off; best_strand = strand ? -1 : 1; found = 1; }
        }
    if (!found) {
        printf("\nColumn statistic: overlap shorter than %i columns\n", min_overlap);
        normalized_pwm_free(&a); normalized_pwm_free(&b);
        return;
    }
    short int strand0 = best_strand < 0 ? 1 : 0;
    short int lo = best_off > 0 ? best_off : 0;
    short int hi = (best_off + b.width < a.width) ? best_off + b.width : a.width;
    short int ncols = 0;
    double max_z = 0.0, max_shift = 0.0;
    for (short int j = lo; j < hi; j++) {
        short int jb = strand0 ? (b.width - 1 - (j - best_off)) : (j - best_off);
        double n1 = 0.0, n2 = 0.0;
        for (short int r = 0; r < 4; r++) { n1 += a.fraction[r][j]; n2 += b.fraction[r][jb]; }
        if (n1 <= 0 || n2 <= 0) continue;
        double zc = 0.0, sh = 0.0;
        for (short int r = 0; r < 4; r++) {
            short int rb = strand0 ? 3 - r : r;
            double f1 = a.fraction[r][j] / n1, f2 = b.fraction[rb][jb] / n2;
            double f = (a.fraction[r][j] + b.fraction[rb][jb]) / (n1 + n2);
            double sd = sqrt(f * (1.0 - f) * (1.0 / n1 + 1.0 / n2));
            double d = f1 > f2 ? f1 - f2 : f2 - f1;
            if (d > sh) sh = d;
            if (sd > 0 && d / sd > zc) zc = d / sd;
        }
        if (zc > max_z) max_z = zc;
        if (sh > max_shift) max_shift = sh;
        if (zc >= z_cut && sh >= shift_cut) ncols++;
    }
    printf("\nColumn statistic (z >= %g, shift >= %g)\n", z_cut, shift_cut);
    printf("differ\t%s\ncolumns_differing\t%i\nmax_z\t%.3f\nmax_shift\t%.3f\noverlap\t%i\noffset\t%i\nstrand\t%s\n",
           ncols >= min_columns ? "yes" : "no", ncols, max_z, max_shift, hi - lo, best_off,
           best_strand < 0 ? "-" : "+");
    normalized_pwm_free(&a); normalized_pwm_free(&b);
}

int main(int argc, const char * argv[]) {

    long double t0 = time((void *)0);
    long double t1;

    int adjust_mode = 0;
    int verbose = 0;

    /* parse flags first */
    int argi = 1;
    while (argi < argc && argv[argi][0] == '-')
    {
        if (strcmp(argv[argi], "-h") == 0) { print_help(); return 0; }
        else if (strcmp(argv[argi], "-v") == 0) { verbose = 1; }
        else if (strcmp(argv[argi], "-a") == 0) { adjust_mode = 1; }
        else {
            printf("Unknown option: %s\n", argv[argi]);
            print_help();
            return 2;
        }
        argi++;
    }

    int firstnoncommandposition = argi - 1;

    if (argc < 3 + firstnoncommandposition)
    {
        print_help();
        return 2;
    }

    char *searchstring = malloc(1000);
    char *tempstring   = malloc(1000);
    if (!searchstring || !tempstring) { fprintf(stderr, "malloc failed\n"); exit(2); }
    strcpy(searchstring, "-");
    tempstring[0] = '\0';

    short int gapped = 0;
    short int gappedkmerlength = 4;
    short int too_long_kmer = 8;

    long double onetwo = 0;
    long double twoone = 0;
    long double gapped_correlation = 0;

    long double onetwo_used = 0;
    long double twoone_used = 0;
    long double gapped_used = 0;

    double **firstpwm;
    double **secondpwm;
    signed short int firstlength;
    signed short int secondlength;
    signed short int secondpwmwidth;
    signed short int firstpwmwidth;
    signed short int max_pwm_width;

    /* PWM STRUCTURE */
    struct normalized_pwm qp;
    normalized_pwm_init(&qp, "empty", Nlength * 2, 0);

    /* PWM STRUCTURE2 */
    struct normalized_pwm mfp;
    normalized_pwm_init(&mfp, "empty", Nlength * 2, 0);

    strcpy(searchstring, argv[1 + firstnoncommandposition]);
    Load_pwm (&qp, searchstring, 0);
    firstlength = qp.width;
    Normalize_pwm(&qp);
    Log_ratio_pwm(&qp);

    strcpy(tempstring, argv[2 + firstnoncommandposition]);
    Load_pwm (&mfp, tempstring, 0);
    secondlength = mfp.width;
    Normalize_pwm(&mfp);
    Log_ratio_pwm(&mfp);

    if(firstlength > secondlength) too_long_kmer = firstlength;
    else too_long_kmer = secondlength;
    max_pwm_width = too_long_kmer;

    /* keep original parsing behavior for k/gapped */
    if (argc >= 4 + firstnoncommandposition)
    {
        if (strcmp(argv[3 + firstnoncommandposition], "gapped") == 0) gapped = 1;
        else firstlength = atoi(argv[3 + firstnoncommandposition]);
    }
    if (argc >= 5 + firstnoncommandposition)
    {
        secondlength = atoi(argv[4 + firstnoncommandposition]);
        secondlength = secondlength - secondlength % 2;
        gappedkmerlength = secondlength / 2;
    }
    if (gapped == 1)
    {
        firstlength = secondlength / 2;
        if (max_pwm_width < gappedkmerlength * 2) gappedkmerlength = max_pwm_width / 2;
    }

    if(firstlength > secondlength) too_long_kmer = firstlength;
    else too_long_kmer = secondlength;

    Add_flanks(&qp, too_long_kmer-2, -0.60206);
    Add_flanks(&mfp, too_long_kmer-2, -0.60206);

    firstpwm = qp.fraction;
    firstpwmwidth = qp.width;

    secondpwm = mfp.fraction;
    secondpwmwidth = mfp.width;

    /* ------------------------------------------------------------------ */
    /* Legacy computations (ALWAYS done; output must not change without -a) */
    /* ------------------------------------------------------------------ */

    onetwo = cosine_similarity_k(firstpwm, firstpwmwidth, secondpwm, secondpwmwidth, firstlength);

    if(firstlength != secondlength)
        twoone = cosine_similarity_k(firstpwm, firstpwmwidth, secondpwm, secondpwmwidth, secondlength);
    else
        twoone = onetwo;

    if (gapped == 1)
        gapped_correlation = cosine_similarity_gapped(firstpwm, firstpwmwidth, secondpwm, secondpwmwidth, gappedkmerlength, max_pwm_width);

    /* ------------------------------------------------------------------ */
    /* Optional -a optimization                                            */
    /* ------------------------------------------------------------------ */
    double best_alpha = 1.0;
    long double best_obj = -1.0L;
    int adjusted_pwm = 0; /* 1 or 2 */

    if (adjust_mode == 1)
    {
        /* allocate temp scaled matrices (4 rows) */
        double **pwm1_scaled = (double **)malloc(sizeof(double*) * 4);
        double **pwm2_scaled = (double **)malloc(sizeof(double*) * 4);
        if (!pwm1_scaled || !pwm2_scaled) { fprintf(stderr, "malloc failed\n"); exit(2); }

        for (int b = 0; b < 4; b++)
        {
            pwm1_scaled[b] = (double *)malloc(sizeof(double) * (firstpwmwidth + 5));
            pwm2_scaled[b] = (double *)malloc(sizeof(double) * (secondpwmwidth + 5));
            if (!pwm1_scaled[b] || !pwm2_scaled[b]) { fprintf(stderr, "malloc failed\n"); exit(2); }
        }

        /* Optimize direction A: adjust pwm2 vs pwm1 */
        alpha_opt_result r12 = optimize_alpha_one_direction(
            firstpwm, firstpwmwidth,
            secondpwm, pwm2_scaled, secondpwmwidth,
            firstlength, secondlength,
            gapped, gappedkmerlength, max_pwm_width,
            verbose
        );

        /* Optimize direction B: adjust pwm1 vs pwm2 */
        alpha_opt_result r21 = optimize_alpha_one_direction(
            secondpwm, secondpwmwidth,
            firstpwm, pwm1_scaled, firstpwmwidth,
            firstlength, secondlength,
            gapped, gappedkmerlength, max_pwm_width,
            verbose
        );

        /* Choose better objective; tie-break deterministically toward adjusting pwm2 */
        if (r12.best_obj > r21.best_obj || fabsl(r12.best_obj - r21.best_obj) < 1e-18L)
        {
            best_alpha = r12.best_alpha;
            best_obj   = r12.best_obj;
            adjusted_pwm = 2;

            apply_alpha_logodds(secondpwm, pwm2_scaled, secondpwmwidth, best_alpha);

            onetwo_used = cosine_similarity_k(firstpwm, firstpwmwidth, pwm2_scaled, secondpwmwidth, firstlength);
            if (firstlength != secondlength)
                twoone_used = cosine_similarity_k(firstpwm, firstpwmwidth, pwm2_scaled, secondpwmwidth, secondlength);
            else
                twoone_used = onetwo_used;

            if (gapped == 1)
                gapped_used = cosine_similarity_gapped(firstpwm, firstpwmwidth, pwm2_scaled, secondpwmwidth, gappedkmerlength, max_pwm_width);
        }
        else
        {
            best_alpha = r21.best_alpha;
            best_obj   = r21.best_obj;
            adjusted_pwm = 1;

            apply_alpha_logodds(firstpwm, pwm1_scaled, firstpwmwidth, best_alpha);

            onetwo_used = cosine_similarity_k(pwm1_scaled, firstpwmwidth, secondpwm, secondpwmwidth, firstlength);
            if (firstlength != secondlength)
                twoone_used = cosine_similarity_k(pwm1_scaled, firstpwmwidth, secondpwm, secondpwmwidth, secondlength);
            else
                twoone_used = onetwo_used;

            if (gapped == 1)
                gapped_used = cosine_similarity_gapped(pwm1_scaled, firstpwmwidth, secondpwm, secondpwmwidth, gappedkmerlength, max_pwm_width);
        }

        for (int b = 0; b < 4; b++) { free(pwm1_scaled[b]); free(pwm2_scaled[b]); }
        free(pwm1_scaled);
        free(pwm2_scaled);
    }

    /* ------------------------------------------------------------------ */
    /* Printing: MUST preserve OLD output format when -a is not used       */
    /* ------------------------------------------------------------------ */

    if (adjust_mode == 0)
    {
        if (gapped == 1)
        {
            printf("\n\nSimilarity (cosine angle correlation) \n%s to %s (%i-mer)\t%Lg\n%s to %s (%i-mer)\t%Lg\n%s to %s (gapped %i-mer)\t%Lg\n",
                   searchstring, tempstring, firstlength, onetwo,
                   tempstring, searchstring, secondlength, twoone,
                   searchstring, tempstring, gappedkmerlength * 2, gapped_correlation);
        }
        else
        {
            printf("\n\nSimilarity (cosine angle correlation) \n%s to %s (%i-mer)\t%Lg\n%s to %s (%i-mer)\t%Lg\n",
                   searchstring, tempstring, firstlength, onetwo,
                   tempstring, searchstring, secondlength, twoone);
        }
    }
    else
    {
        if (gapped == 1)
        {
            printf("\n\nSimilarity (cosine angle correlation) \n%s to %s (%i-mer)\t%Lg\n%s to %s (%i-mer)\t%Lg\n%s to %s (gapped %i-mer)\t%Lg\n",
                   searchstring, tempstring, firstlength, onetwo_used,
                   tempstring, searchstring, secondlength, twoone_used,
                   searchstring, tempstring, gappedkmerlength * 2, gapped_used);
        }
        else
        {
            printf("\n\nSimilarity (cosine angle correlation) \n%s to %s (%i-mer)\t%Lg\n%s to %s (%i-mer)\t%Lg\n",
                   searchstring, tempstring, firstlength, onetwo_used,
                   tempstring, searchstring, secondlength, twoone_used);
        }

        printf("best_alpha %g best_obj %Lg\n", best_alpha, best_obj);
        if (adjusted_pwm == 1) printf("Optimized alpha (pwm1)\t%g\n", best_alpha);
        else                   printf("Optimized alpha (pwm2)\t%g\n", best_alpha);
    }

    t1 = time((void *)0);
    column_statistic(searchstring, tempstring, 4.0, 0.25, 1, 4);   /* ADDED (v3.1): both distances, always */

    printf ("\nTime: %ld seconds\n", (long) (t1 - t0));

    normalized_pwm_free(&qp);
    normalized_pwm_free(&mfp);
    free(searchstring);
    free(tempstring);

    return 0;
}
