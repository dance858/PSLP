#ifndef TEST_PARALLEL_ROWS_H
#define TEST_PARALLEL_ROWS_H

#include "Debugger.h"
#include "Matrix.h"
#include "PSLP_API.h"
#include "Parallel_rows.h"
#include "radix_sort.h"
#include "thread_pool.h"

#include "math.h"
#include "minunit.h"
#include "test_macros.h"
#include <stdio.h>

static int counter_parallel_rows = 0;

/* Test that rows with the same sparsity pattern are given the same sparsity ID.
    A_in = [1, 0, 0, 1, 0]
           [0, 1, 0, 1, 0]
           [1, 1, 0, 1, 0]
           [0, 1, 0, 1, 0]
           [1, 0, 0, 1, 0]
 */
static char *test_1_parallel_rows()
{
    double Ax[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 3, 1, 3, 0, 1, 3, 1, 3, 0, 3};
    int Ap[] = {0, 2, 4, 7, 9, 11};
    int nnz = 11;
    int n_rows = 5;
    int n_cols = 5;

    Matrix *A = matrix_new(Ax, Ai, Ap, n_rows, n_cols, nnz);
    RowTag row_tags[] = {R_TAG_NONE, R_TAG_NONE, R_TAG_NONE, R_TAG_NONE, R_TAG_NONE};
    int sparsity_IDs[5];
    int coeff_hashes[5];
    compute_supp_and_coeff_hash(A, row_tags, sparsity_IDs, coeff_hashes,
                                R_TAG_INACTIVE);

    mu_assert("error", (sparsity_IDs[0] == sparsity_IDs[4] &&
                        sparsity_IDs[1] == sparsity_IDs[3]));

    free_matrix(A);
    return 0;
}

/* Test that rows with the same NORMALIZED coefficients in the same order
        are given the same hash value.
    A_in = [   1,   0,   0,  2,    0]
           [   0,   1,   0, -1,    0]
           [-0.5,   0,  -1,  0,    0]
           [ 0.7,   0,   0,  0,  1.4]
           [  -3,   3,   0,  0,    0]
           [   1,   0,   0,  3,    0]
 */
static char *test_2_parallel_rows()
{
    double Ax[] = {1, 2, 1, -1, -0.5, -1, 0.7, 1.4, -3, 3, 1, 3};
    int Ai[] = {0, 3, 1, 3, 0, 2, 0, 4, 0, 1, 0, 3};
    int Ap[] = {0, 2, 4, 6, 8, 10, 12};
    int nnz = 12;
    int n_rows = 6;
    int n_cols = 5;

    Matrix *A = matrix_new(Ax, Ai, Ap, n_rows, n_cols, nnz);
    RowTag row_tags[] = {R_TAG_NONE, R_TAG_NONE, R_TAG_NONE,
                         R_TAG_NONE, R_TAG_NONE, R_TAG_NONE};
    int sparsity_IDs[6];
    int coeff_hashes[6];
    compute_supp_and_coeff_hash(A, row_tags, sparsity_IDs, coeff_hashes,
                                R_TAG_INACTIVE);

    mu_assert("error", (coeff_hashes[0] == coeff_hashes[2] &&
                        coeff_hashes[0] == coeff_hashes[3] &&
                        coeff_hashes[1] == coeff_hashes[4]));
    free_matrix(A);
    return 0;
}

/* Test that two groups of parallel rows are found.
    A_in = [   5/8,           0,      0,            15/8,    0]
           [   0,      sqrt(50),      0,    2 * sqrt(50),    0]
           [   0,             1,      0,               3,    0]
           [0,          -sqrt(5),     0,     -2 * sqrt(5),   0]
           [-3/4,             0,      0,             -9/4,   0]
 */
static char *test_3_parallel_rows()
{
    double Ax[] = {5.0 / 8, 15.0 / 8, sqrt(50),     2 * sqrt(50), 1,
                   3,       -sqrt(5), -2 * sqrt(5), -3.0 / 4,     -9.0 / 4};
    int Ai[] = {0, 3, 1, 3, 1, 3, 1, 3, 0, 3};
    int Ap[] = {0, 2, 4, 6, 8, 10};
    int nnz = 10;
    int n_rows = 5;
    int n_cols = 5;

    Matrix *A = matrix_new(Ax, Ai, Ap, n_rows, n_cols, nnz);
    RowTag row_tags[] = {R_TAG_NONE, R_TAG_NONE, R_TAG_NONE, R_TAG_NONE, R_TAG_NONE};

    iVec *group_start = iVec_new(10);
    int parallel_rows[5];
    int sparsity_IDs[5];
    int coeff_hashes[5];
    int radix_aux[5];

    find_parallel_rows(A, row_tags, group_start, parallel_rows, sparsity_IDs,
                       coeff_hashes, R_TAG_INACTIVE, radix_aux, NULL);

    int parallel_rows_correct[] = {0, 4, 1, 3};
    int group_start_correct[] = {0, 2, 4};
    mu_assert("error", ARRAYS_EQUAL_INT(parallel_rows_correct, parallel_rows, 4));
    mu_assert("error", group_start->len == 3);
    mu_assert("error", ARRAYS_EQUAL_INT(group_start_correct, group_start->data, 3));

    free_matrix(A);
    iVec_free(group_start);
    return 0;
}

int compare_ints(const void *a, const void *b)
{
    int arg1 = *(const int *) a;
    int arg2 = *(const int *) b;

    if (arg1 < arg2)
    {
        return -1;
    }

    if (arg1 > arg2)
    {
        return 1;
    }
    return 0;
}

/* Test that several groups of parallel rows are found */
static char *test_4_parallel_rows()
{
    int n_rows = 1000;
    int n_cols = 2000;
    double density = 0.1;
    Matrix *A = random_matrix_new(n_rows, n_cols, density);
    int jump = 50;

    // room for the replaced rows to grow
    int new_alloc = 2 * A->n_alloc;
    A->x = (double *) ps_realloc(A->x, new_alloc, sizeof(double));
    A->i = (int *) ps_realloc(A->i, new_alloc, sizeof(int));
    A->n_alloc = new_alloc;
    srand(1337);

    // -------------------------------------------------------------------
    //               create first group of parallel rows
    // -------------------------------------------------------------------
    int start1 = 0;
    int *cols1 = A->i + A->p[start1].start;
    double *vals1 = A->x + A->p[start1].start;
    int len1 = A->p[start1].end - A->p[start1].start;

    for (int i = 1; i < 8; ++i)
    {
        double ratio = (double) (rand() - rand()) / RAND_MAX;
        replace_row_A(A, start1 + i * jump, ratio, vals1, cols1, len1);
    }

    // -------------------------------------------------------------------
    //               create second group of parallel rows
    // -------------------------------------------------------------------
    int start2 = 10;
    int *cols2 = A->i + A->p[start2].start;
    double *vals2 = A->x + A->p[start2].start;
    int len2 = A->p[start2].end - A->p[start2].start;

    for (int i = 1; i < 8; ++i)
    {
        double ratio = (double) (rand() - rand()) / RAND_MAX;
        replace_row_A(A, start2 + i * jump, ratio, vals2, cols2, len2);
    }

    // -------------------------------------------------------------------
    //               create third group of parallel rows
    // -------------------------------------------------------------------
    int start3 = 20;
    int *cols3 = A->i + A->p[start3].start;
    double *vals3 = A->x + A->p[start3].start;
    int len3 = A->p[start3].end - A->p[start3].start;

    for (int i = 1; i < 8; ++i)
    {
        double ratio = (double) (rand() - rand()) / RAND_MAX;
        replace_row_A(A, start3 + i * jump, ratio, vals3, cols3, len3);
    }

    RowTag row_tags[1000];
    for (int i = 0; i < 1000; ++i)
    {
        row_tags[i] = R_TAG_NONE;
    }
    iVec *group_start = iVec_new(10);
    int parallel_rows[1000];
    int sparsity_IDs[1000];
    int coeff_hashes[1000];
    int radix_aux[1000];

    find_parallel_rows(A, row_tags, group_start, parallel_rows, sparsity_IDs,
                       coeff_hashes, R_TAG_INACTIVE, radix_aux, NULL);

    mu_assert("error group_starts len", group_start->len == 4);
    int group_start_correct[] = {0, 8, 16, 24};
    mu_assert("error group_starts data",
              ARRAYS_EQUAL_INT(group_start_correct, group_start->data, 4));

    // Below we verify that the answer is correct. We need to sort and do some
    // hacking because the rows appears in a different order on mac compared to
    // linux.)

    int first_group_correct[] = {0, 50, 100, 150, 200, 250, 300, 350};
    int second_group_correct[] = {10, 60, 110, 160, 210, 260, 310, 360};
    int third_group_correct[] = {20, 70, 120, 170, 220, 270, 320, 370};
    int sorted[8];

    // check that first 8 entries of parallell rows corresponds to one of the
    // groups above
    for (int i = 0; i < 8; ++i)
    {
        sorted[i] = parallel_rows[i];
    }
    qsort(sorted, 8, sizeof(int), compare_ints);

    if (sorted[0] == 0)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, first_group_correct, 8));
    }
    else if (sorted[0] == 10)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, second_group_correct, 8));
    }
    else
    {
        assert(sorted[0] == 20);
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, third_group_correct, 8));
    }

    // check that next 8 entries of parallell rows corresponds to one of the
    // groups above
    for (int i = 0; i < 8; ++i)
    {
        sorted[i] = parallel_rows[i + 8];
    }
    qsort(sorted, 8, sizeof(int), compare_ints);

    if (sorted[0] == 0)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, first_group_correct, 8));
    }
    else if (sorted[0] == 10)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, second_group_correct, 8));
    }
    else
    {
        assert(sorted[0] == 20);
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, third_group_correct, 8));
    }

    // check that next 8 entries of parallell rows corresponds to one of the
    // groups above
    for (int i = 0; i < 8; ++i)
    {
        sorted[i] = parallel_rows[i + 16];
    }
    qsort(sorted, 8, sizeof(int), compare_ints);

    if (sorted[0] == 0)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, first_group_correct, 8));
    }
    else if (sorted[0] == 10)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, second_group_correct, 8));
    }
    else
    {
        assert(sorted[0] == 20);
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, third_group_correct, 8));
    }

    free_matrix(A);
    iVec_free(group_start);
    return 0;
}

/* Test that several groups of parallel rows are found, while some are
   manually marked as inactive */
static char *test_5_parallel_rows()
{
    int n_rows = 1000;
    int n_cols = 2000;
    double density = 0.1;
    Matrix *A = random_matrix_new(n_rows, n_cols, density);
    int jump = 50;

    // room for the replaced rows to grow
    int new_alloc = 2 * A->n_alloc;
    A->x = (double *) ps_realloc(A->x, new_alloc, sizeof(double));
    A->i = (int *) ps_realloc(A->i, new_alloc, sizeof(int));
    A->n_alloc = new_alloc;
    srand(1337);

    // -------------------------------------------------------------------
    //               create first group of parallel rows
    // -------------------------------------------------------------------
    int start1 = 0;
    int *cols1 = A->i + A->p[start1].start;
    double *vals1 = A->x + A->p[start1].start;
    int len1 = A->p[start1].end - A->p[start1].start;

    for (int i = 1; i < 8; ++i)
    {
        double ratio = (double) (rand() - rand()) / RAND_MAX;
        replace_row_A(A, start1 + i * jump, ratio, vals1, cols1, len1);
    }

    // -------------------------------------------------------------------
    //               create second group of parallel rows
    // -------------------------------------------------------------------
    int start2 = 10;
    int *cols2 = A->i + A->p[start2].start;
    double *vals2 = A->x + A->p[start2].start;
    int len2 = A->p[start2].end - A->p[start2].start;

    for (int i = 1; i < 8; ++i)
    {
        double ratio = (double) (rand() - rand()) / RAND_MAX;
        replace_row_A(A, start2 + i * jump, ratio, vals2, cols2, len2);
    }

    // -------------------------------------------------------------------
    //               create third group of parallel rows
    // -------------------------------------------------------------------
    int start3 = 20;
    int *cols3 = A->i + A->p[start3].start;
    double *vals3 = A->x + A->p[start3].start;
    int len3 = A->p[start3].end - A->p[start3].start;

    for (int i = 1; i < 8; ++i)
    {
        double ratio = (double) (rand() - rand()) / RAND_MAX;
        replace_row_A(A, start3 + i * jump, ratio, vals3, cols3, len3);
    }

    RowTag row_tags[1000];
    for (int i = 0; i < 1000; ++i)
    {
        row_tags[i] = R_TAG_NONE;
    }
    iVec *group_start = iVec_new(10);
    int parallel_rows[1000] = {0};
    int sparsity_IDs[1000] = {0};
    int coeff_hashes[1000] = {0};
    int radix_aux[1000];

    row_tags[0] = R_TAG_INACTIVE;
    row_tags[200] = R_TAG_INACTIVE;
    row_tags[360] = R_TAG_INACTIVE;
    row_tags[310] = R_TAG_INACTIVE;

    find_parallel_rows(A, row_tags, group_start, parallel_rows, sparsity_IDs,
                       coeff_hashes, R_TAG_INACTIVE, radix_aux, NULL);

    mu_assert("error group_starts len", group_start->len == 4);
    // int group_start_correct[] = {0, 8, 14, 20};
    // mu_assert("error group_starts data",
    //           ARRAYS_EQUAL_INT(group_start_correct, group_start->data, 4));

    int first_group_correct[] = {10, 60, 110, 160, 210, 260};
    int second_group_correct[] = {20, 70, 120, 170, 220, 270, 320, 370};
    int third_group_correct[] = {50, 100, 150, 250, 300, 350};

    // figure out length of the groups
    int len_group1 = group_start->data[1] - group_start->data[0];
    int len_group2 = group_start->data[2] - group_start->data[1];
    int len_group3 = group_start->data[3] - group_start->data[2];

    int sorted[8];

    // check that first entries of parallell rows corresponds to one of the
    // groups above
    for (int i = 0; i < len_group1; ++i)
    {
        sorted[i] = parallel_rows[i];
    }
    qsort(sorted, len_group1, sizeof(int), compare_ints);

    if (sorted[0] == 10)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, first_group_correct, 6));
    }
    else if (sorted[0] == 20)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, second_group_correct, 8));
    }
    else
    {
        assert(sorted[0] == 50);
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, third_group_correct, 6));
    }

    // check that next entries of parallell rows corresponds to one of the
    // groups above
    for (int i = 0; i < len_group2; ++i)
    {
        sorted[i] = parallel_rows[i + len_group1];
    }
    qsort(sorted, len_group2, sizeof(int), compare_ints);

    if (sorted[0] == 10)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, first_group_correct, 6));
    }
    else if (sorted[0] == 20)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, second_group_correct, 8));
    }
    else
    {
        assert(sorted[0] == 50);
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, third_group_correct, 6));
    }

    // check that next entries of parallell rows corresponds to one of the
    // groups above
    for (int i = 0; i < len_group3; ++i)
    {
        sorted[i] = parallel_rows[i + len_group1 + len_group2];
    }
    qsort(sorted, len_group3, sizeof(int), compare_ints);

    if (sorted[0] == 10)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, first_group_correct, 6));
    }
    else if (sorted[0] == 20)
    {
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, second_group_correct, 8));
    }
    else
    {
        assert(sorted[0] == 50);
        mu_assert("error first group",
                  ARRAYS_EQUAL_INT(sorted, third_group_correct, 6));
    }

    free_matrix(A);
    iVec_free(group_start);
    return 0;
}

/*  Infeasible problem   (similar to test10 old code)
    min.   [0 0] x
    s.t.   x1 + x2 = 2
           -3x1 + 4x2 <= 0
           2x1 + 2x2 <= 3
*/
static char *test_6_parallel_rows()
{
    double Ax[] = {1, 1, -3, 4, 2, 2};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {2, -INF, -INF};
    double rhs[] = {2, 0, 3};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem  (similar to test 11 old code)
    min.   [0 0] x
    s.t.   x1 + x2 = 2
           -3x1 + 4x2 <= 0
           -2x1 - 2x2 <= -5
*/
static char *test_7_parallel_rows()
{
    double Ax[] = {1, 1, -3, 4, -2, -2};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {2, -INF, -INF};
    double rhs[] = {2, 0, -5};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem  (similar to test 12 old code)
    min.   [0 0] x
    s.t.   x1 + x2 = 2
           -3x1 + 4x2 <= 0
           2x1 + 2x2 >= 5
*/
static char *test_8_parallel_rows()
{
    double Ax[] = {1, 1, -3, 4, 2, 2};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {2, -INF, 5};
    double rhs[] = {2, 0, INF};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem  (similar to test 13 old code)
    min.   [0 0] x
    s.t.   x1 + x2 = 2
           -3x1 + 4x2 <= 0
           -2x1 - 2x2 >= -2
*/
static char *test_9_parallel_rows()
{
    double Ax[] = {1, 1, -3, 4, -2, -2};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {2, -INF, -2};
    double rhs[] = {2, 0, INF};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem  (similar to test 14 old code)
    min.   [0 0] x
    s.t.   x1 + x2 <= 1
           -3x1 + 4x2 <= 0
           x1 + x2 = 2
*/
static char *test_10_parallel_rows()
{
    double Ax[] = {1, 1, -3, 4, 1, 1};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {-INF, -INF, 2};
    double rhs[] = {1, 0, 2};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem  (similar to test 15 old code)
    min.   [0 0] x
    s.t.   -x1 - x2 <= -3
           -3x1 + 4x2 <= 0
           x1 + x2 = 2
*/
static char *test_11_parallel_rows()
{
    double Ax[] = {-1, -1, -3, 4, 1, 1};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {-INF, -INF, 2};
    double rhs[] = {-3, 0, 2};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem  (similar to test 16 old code)
    min.   [0 0] x
    s.t.   x1 + x2 >= 3
           -3x1 + 4x2 <= 0
           x1 + x2 = 2
*/
static char *test_12_parallel_rows()
{
    double Ax[] = {1, 1, -3, 4, 1, 1};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {3, -INF, 2};
    double rhs[] = {INF, 0, 2};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem  (similar to test 17 old code)
    min.   [0 0] x
    s.t.   -x1 - x2 >= -1
           -3x1 + 4x2 <= 0
           x1 + x2 = 2
*/
static char *test_13_parallel_rows()
{
    double Ax[] = {-1, -1, -3, 4, 1, 1};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    double lhs[] = {-1, -INF, 2};
    double rhs[] = {INF, 0, 2};
    double lbs[] = {0, 0};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Remaining row is an equality  (similar to test 18 old code)
    min. c x
    s.t.            random constraint
          -3q1 b1 <= q1 * a @ x <= 2 q1 b1
                         a @ x  =      b1
                    q2 * a @ x  =   q2 b1
                    q3 * a @ x  =   q3 b1
                    random constraint
*/
static char *test_14_parallel_rows()
{

    // -----------------------------------------------
    //            build A matrix with brute force
    // -----------------------------------------------
    double row0_vals[] = {2, 1, -3, 4, -5};
    int row0_cols[] = {0, 1, 2, 3, 4};

    double ax[3] = {1.3, 2.1, -1.7};
    double ai[3] = {0, 1, 3};
    double b1 = 1.4;

    double row1_vals[3];
    double row3_vals[3];
    double row4_vals[3];
    int row1_cols[3];
    int row3_cols[3];
    int row4_cols[3];

    double q1 = 1.2;
    double q2 = -1.3;
    double q3 = 1.5;

    int i;
    for (i = 0; i < 3; ++i)
    {
        row1_vals[i] = q1 * ax[i];
        row3_vals[i] = q2 * ax[i];
        row4_vals[i] = q3 * ax[i];
        row1_cols[i] = ai[i];
        row3_cols[i] = ai[i];
        row4_cols[i] = ai[i];
    }

    double row5_vals[] = {1, 1.1, 1, 1};
    int row5_cols[] = {0, 1, 2, 4};

    int nnz = 5 + 3 + 3 + 3 + 3 + 4;
    int n_rows = 6;
    int n_cols = 5;

    double Ax[5 + 3 + 3 + 3 + 3 + 4];
    int Ai[5 + 3 + 3 + 3 + 3 + 4];
    int Ap[7];

    Ap[0] = 0;
    for (i = 0; i < 5; ++i)
    {
        Ax[i] = row0_vals[i];
        Ai[i] = row0_cols[i];
    }
    Ap[1] = Ap[0] + 5;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[1] + i] = row1_vals[i];
        Ai[Ap[1] + i] = row1_cols[i];
    }
    Ap[2] = Ap[1] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[2] + i] = ax[i];
        Ai[Ap[2] + i] = ai[i];
    }
    Ap[3] = Ap[2] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[3] + i] = row3_vals[i];
        Ai[Ap[3] + i] = row3_cols[i];
    }
    Ap[4] = Ap[3] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[4] + i] = row4_vals[i];
        Ai[Ap[4] + i] = row4_cols[i];
    }
    Ap[5] = Ap[4] + 3;

    for (i = 0; i < 4; ++i)
    {
        Ax[Ap[5] + i] = row5_vals[i];
        Ai[Ap[5] + i] = row5_cols[i];
    }
    Ap[6] = Ap[5] + 4;

    // -----------------------------------------------
    //               begin test
    // -----------------------------------------------
    double lhs[] = {-2.1, -3 * q1 * b1, b1, q2 * b1, q3 * b1, -INF};
    double rhs[] = {3.1, 2 * q1 * b1, b1, q2 * b1, q3 * b1, 5};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {INF, INF, INF, INF, INF};
    double c[] = {0, 0, 0, 0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status != INFEASIBLE);
    problem_clean(prob);

    // check A matrix
    double Ax_correct[] = {row0_vals[0], row0_vals[1], row0_vals[2], row0_vals[3],
                           row0_vals[4], row3_vals[0], row3_vals[1], row3_vals[2],
                           row5_vals[0], row5_vals[1], row5_vals[2], row5_vals[3]};

    int Ai_correct[] = {row0_cols[0], row0_cols[1], row0_cols[2], row0_cols[3],
                        row0_cols[4], ai[0],        ai[1],        ai[2],
                        row5_cols[0], row5_cols[1], row5_cols[2], row5_cols[3]};
    int Ap_correct[] = {0, 5, 8, 12};

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax_correct, A->x, 12));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai_correct, A->i, 12));
    mu_assert("rows", check_row_starts(A, Ap_correct));

    // check row tags
    RowTag row_tags_correct[] = {R_TAG_NONE, R_TAG_EQ, R_TAG_LHS_INF};
    mu_assert("error row tags",
              ARRAYS_EQUAL_ROWTAG(row_tags_correct, constraints->row_tags, 3));

    // check lhs and rhs
    double lhs_correct[] = {-2.1, q2 * b1, -INF};
    double rhs_correct[] = {3.1, q2 * b1, 5};
    mu_assert("error lhs", ARRAYS_EQUAL_DOUBLE(lhs_correct, constraints->lhs, 3));
    mu_assert("error rhs", ARRAYS_EQUAL_DOUBLE(rhs_correct, constraints->rhs, 3));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Remaining row is an inequality  (similar to test 19 old code)
    min. c x
    s.t.            random constraint
                    random constraint
                         a @ x  <= 10
                3  <=  2 * a @ x   <=  22
               -18 <= -2 * a @ x
                    random constraint

    After presolve we should have random constraint, random constraint,
    1.5 <= a @ x <= 9 (or something equivalent), random constraint
*/
static char *test_15_parallel_rows()
{

    // -----------------------------------------------
    //            build A matrix with brute force
    // -----------------------------------------------
    double row0_vals[] = {2, 1, -3, 4, -5};
    int row0_cols[] = {0, 1, 2, 3, 4};

    double ax[3] = {1.3, 2.1, -1.7};
    double ai[3] = {0, 1, 3};

    double row1_vals[3];
    double row3_vals[3];
    double row4_vals[3];
    int row1_cols[3];
    int row3_cols[3];
    int row4_cols[3];

    double q1 = 1.2;
    double q2 = 2;
    double q3 = -2;

    int i;
    for (i = 0; i < 3; ++i)
    {
        row1_vals[i] = q1 * ax[i] + i;
        row3_vals[i] = q2 * ax[i];
        row4_vals[i] = q3 * ax[i];
        row1_cols[i] = ai[i];
        row3_cols[i] = ai[i];
        row4_cols[i] = ai[i];
    }

    double row5_vals[] = {1, 1.1, 1, 1};
    int row5_cols[] = {0, 1, 2, 4};

    int nnz = 5 + 3 + 3 + 3 + 3 + 4;
    int n_rows = 6;
    int n_cols = 5;

    double Ax[5 + 3 + 3 + 3 + 3 + 4];
    int Ai[5 + 3 + 3 + 3 + 3 + 4];
    int Ap[7];

    Ap[0] = 0;
    for (i = 0; i < 5; ++i)
    {
        Ax[i] = row0_vals[i];
        Ai[i] = row0_cols[i];
    }
    Ap[1] = Ap[0] + 5;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[1] + i] = row1_vals[i];
        Ai[Ap[1] + i] = row1_cols[i];
    }
    Ap[2] = Ap[1] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[2] + i] = ax[i];
        Ai[Ap[2] + i] = ai[i];
    }
    Ap[3] = Ap[2] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[3] + i] = row3_vals[i];
        Ai[Ap[3] + i] = row3_cols[i];
    }
    Ap[4] = Ap[3] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[4] + i] = row4_vals[i];
        Ai[Ap[4] + i] = row4_cols[i];
    }
    Ap[5] = Ap[4] + 3;

    for (i = 0; i < 4; ++i)
    {
        Ax[Ap[5] + i] = row5_vals[i];
        Ai[Ap[5] + i] = row5_cols[i];
    }
    Ap[6] = Ap[5] + 4;

    // -----------------------------------------------
    //               begin test
    // -----------------------------------------------
    double lhs[] = {-2.1, -1, -INF, 3, -18, -INF};
    double rhs[] = {3.1, 3, 10, 22, INF, 5};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {INF, INF, INF, INF, INF};
    double c[] = {0, 0, 0, 0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status != INFEASIBLE);
    problem_clean(prob);

    // check A matrix
    double Ax_correct[] = {row0_vals[0], row0_vals[1], row0_vals[2], row0_vals[3],
                           row0_vals[4], row1_vals[0], row1_vals[1], row1_vals[2],
                           2 * ax[0],    2 * ax[1],    2 * ax[2],    row5_vals[0],
                           row5_vals[1], row5_vals[2], row5_vals[3]};

    int Ai_correct[] = {row0_cols[0], row0_cols[1], row0_cols[2], row0_cols[3],
                        row0_cols[4], row1_cols[0], row1_cols[1], row1_cols[2],
                        ai[0],        ai[1],        ai[2],        row5_cols[0],
                        row5_cols[1], row5_cols[2], row5_cols[3]};
    int Ap_correct[] = {0, 5, 8, 11, 15};

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax_correct, A->x, 15));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai_correct, A->i, 15));
    mu_assert("rows", check_row_starts(A, Ap_correct));

    // check row tags
    RowTag row_tags_correct[] = {R_TAG_NONE, R_TAG_NONE, R_TAG_NONE, R_TAG_LHS_INF};
    mu_assert("error row tags",
              ARRAYS_EQUAL_ROWTAG(row_tags_correct, constraints->row_tags, 4));

    // check lhs and rhs
    double lhs_correct[] = {-2.1, -1, 3, -INF};
    double rhs_correct[] = {3.1, 3, 18, 5};
    mu_assert("error lhs", ARRAYS_EQUAL_DOUBLE(lhs_correct, constraints->lhs, 4));
    mu_assert("error rhs", ARRAYS_EQUAL_DOUBLE(rhs_correct, constraints->rhs, 4));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Remaining row is an inequality  (similar to test 20 old code)
    min. c x
    s.t.            random constraint
                    random constraint
                3  <=  2 * a @ x   <=  22
               -18 <= -2 * a @ x
                           a @ x   <= 10
                    random constraint

    After presolve we should have random constraint, random constraint,
    1.5 <= a @ x <= 9 (or something equivalent), random constraint
*/
static char *test_16_parallel_rows()
{

    // -----------------------------------------------
    //            build A matrix with brute force
    // -----------------------------------------------
    double row0_vals[] = {2, 1, -3, 4, -5};
    int row0_cols[] = {0, 1, 2, 3, 4};

    double ax[3] = {1.3, 2.1, -1.7};
    double ai[3] = {0, 1, 3};

    double row1_vals[3];
    double row3_vals[3];
    double row2_vals[3];
    int row1_cols[3];
    int row3_cols[3];
    int row2_cols[3];

    int i;
    for (i = 0; i < 3; ++i)
    {
        row1_vals[i] = 1.2 * ax[i] + i;
        row2_vals[i] = 2 * ax[i];
        row3_vals[i] = -2 * ax[i];
        row1_cols[i] = ai[i];
        row2_cols[i] = ai[i];
        row3_cols[i] = ai[i];
    }

    double row5_vals[] = {1, 1.1, 1, 1};
    int row5_cols[] = {0, 1, 2, 4};

    int nnz = 5 + 3 + 3 + 3 + 3 + 4;
    int n_rows = 6;
    int n_cols = 5;

    double Ax[5 + 3 + 3 + 3 + 3 + 4];
    int Ai[5 + 3 + 3 + 3 + 3 + 4];
    int Ap[7];

    Ap[0] = 0;
    for (i = 0; i < 5; ++i)
    {
        Ax[i] = row0_vals[i];
        Ai[i] = row0_cols[i];
    }
    Ap[1] = Ap[0] + 5;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[1] + i] = row1_vals[i];
        Ai[Ap[1] + i] = row1_cols[i];
    }
    Ap[2] = Ap[1] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[2] + i] = row2_vals[i];
        Ai[Ap[2] + i] = row2_cols[i];
    }
    Ap[3] = Ap[2] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[3] + i] = row3_vals[i];
        Ai[Ap[3] + i] = row3_cols[i];
    }
    Ap[4] = Ap[3] + 3;

    for (i = 0; i < 3; ++i)
    {
        Ax[Ap[4] + i] = ax[i];
        Ai[Ap[4] + i] = ai[i];
    }
    Ap[5] = Ap[4] + 3;

    for (i = 0; i < 4; ++i)
    {
        Ax[Ap[5] + i] = row5_vals[i];
        Ai[Ap[5] + i] = row5_cols[i];
    }
    Ap[6] = Ap[5] + 4;

    // -----------------------------------------------
    //               begin test
    // -----------------------------------------------
    double lhs[] = {-2.1, -1, 3, -18, -INF, -INF};
    double rhs[] = {3.1, 3, 22, INF, 10, 5};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {INF, INF, INF, INF, INF};
    double c[] = {0, 0, 0, 0, 0};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status != INFEASIBLE);
    problem_clean(prob);

    // check A matrix
    double Ax_correct[] = {row0_vals[0], row0_vals[1], row0_vals[2], row0_vals[3],
                           row0_vals[4], row1_vals[0], row1_vals[1], row1_vals[2],
                           -2 * ax[0],   -2 * ax[1],   -2 * ax[2],   row5_vals[0],
                           row5_vals[1], row5_vals[2], row5_vals[3]};

    int Ai_correct[] = {row0_cols[0], row0_cols[1], row0_cols[2], row0_cols[3],
                        row0_cols[4], row1_cols[0], row1_cols[1], row1_cols[2],
                        ai[0],        ai[1],        ai[2],        row5_cols[0],
                        row5_cols[1], row5_cols[2], row5_cols[3]};
    int Ap_correct[] = {0, 5, 8, 11, 15};

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax_correct, A->x, 15));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai_correct, A->i, 15));
    mu_assert("rows", check_row_starts(A, Ap_correct));

    // check row tags
    RowTag row_tags_correct[] = {R_TAG_NONE, R_TAG_NONE, R_TAG_NONE, R_TAG_LHS_INF};
    mu_assert("error row tags",
              ARRAYS_EQUAL_ROWTAG(row_tags_correct, constraints->row_tags, 4));

    // check lhs and rhs
    double lhs_correct[] = {-2.1, -1, -18, -INF};
    double rhs_correct[] = {3.1, 3, -3, 5};
    mu_assert("error lhs", ARRAYS_EQUAL_DOUBLE(lhs_correct, constraints->lhs, 4));
    mu_assert("error rhs", ARRAYS_EQUAL_DOUBLE(rhs_correct, constraints->rhs, 4));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/*  Infeasible problem. The row that contradicts the equality is not the first
    one in the bin, so it is only caught if the sides accumulated before the
    equality becomes the remaining row are checked against it.
    min.   [0 0 0] x
    s.t.   0 <= x1 + x2 + x3 <= 5
           0 <= x1 + x2 + x3 <= 20
                x1 + x2 + x3 = 10
*/
static char *test_17_parallel_rows()
{
    double Ax[] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 2, 0, 1, 2, 0, 1, 2};
    int Ap[] = {0, 3, 6, 9};
    int nnz = 9;
    int n_rows = 3;
    int n_cols = 3;

    double lhs[] = {0, 0, 10};
    double rhs[] = {5, 20, 10};
    double lbs[] = {0, 0, 0};
    double ubs[] = {100, 100, 100};
    double c[] = {0, 0, 0};

    Settings *stgs = default_settings();
    stgs->lp_fold = false; /* The fold would merge the three equal columns. */
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("error", status == INFEASIBLE);
    problem_clean(prob);

    mu_assert("error Ax", ARRAYS_EQUAL_DOUBLE(Ax, A->x, nnz));
    mu_assert("error Ai", ARRAYS_EQUAL_INT(Ai, A->i, nnz));
    mu_assert("rows", check_row_starts(A, Ap));

    PS_FREE(stgs);
    DEBUG(run_debugger(constraints, false));
    free_presolver(presolver);
    return 0;
}

/* Test 18: with more rows than the parallel sort's threshold, all of them
   sharing their key with other rows, the sort runs on the pool. The groups
   must not depend on the pool. */
static char *test_18_parallel_rows()
{
    int m = PARALLEL_SORT_THRESHOLD + 20000, n = 1000, nnz = 2 * m;
    int *Ap = (int *) malloc(((size_t) m + 1) * sizeof(int));
    int *Ai = (int *) malloc((size_t) nnz * sizeof(int));
    double *Ax = (double *) malloc((size_t) nnz * sizeof(double));
    for (int i = 0; i < m; i++)
    {
        /* rows 2k and 2k + 1 share the support; the second is twice the first */
        int col = (i / 2) % (n - 1);
        double scale = 1.0 + (double) (i % 2);
        Ap[i] = 2 * i;
        Ai[2 * i] = col;
        Ai[2 * i + 1] = col + 1;
        Ax[2 * i] = scale;
        Ax[2 * i + 1] = 2.0 * scale;
    }
    Ap[m] = nnz;
    Matrix *A = matrix_new(Ax, Ai, Ap, (size_t) m, (size_t) n, (size_t) nnz);
    RowTag *row_tags = (RowTag *) malloc((size_t) m * sizeof(RowTag));
    for (int i = 0; i < m; i++)
    {
        row_tags[i] = R_TAG_NONE;
    }
    int *reference = (int *) malloc((size_t) m * sizeof(int));
    int *parallel_rows = (int *) malloc((size_t) m * sizeof(int));
    int *sparsity_IDs = (int *) malloc((size_t) m * sizeof(int));
    int *coeff_hashes = (int *) malloc((size_t) m * sizeof(int));
    int *radix_aux = (int *) malloc((size_t) m * sizeof(int));

    iVec *reference_starts = iVec_new(10);
    find_parallel_rows(A, row_tags, reference_starts, reference, sparsity_IDs,
                       coeff_hashes, R_TAG_INACTIVE, radix_aux, NULL);
    mu_assert("groups found", reference_starts->len > 1);
    size_t n_sorted = (size_t) reference_starts->data[reference_starts->len - 1];
    mu_assert("sorted rows in range", n_sorted <= (size_t) m);

    int workers[] = {0, 1, 3};
    for (size_t w = 0; w < sizeof(workers) / sizeof(int); w++)
    {
        ThreadPool *pool = thread_pool_new(workers[w]);
        iVec *starts = iVec_new(10);
        find_parallel_rows(A, row_tags, starts, parallel_rows, sparsity_IDs,
                           coeff_hashes, R_TAG_INACTIVE, radix_aux, pool);
        mu_assert("same number of groups", starts->len == reference_starts->len);
        mu_assert("same group starts", memcmp(starts->data, reference_starts->data,
                                              starts->len * sizeof(int)) == 0);
        mu_assert("same row order",
                  memcmp(parallel_rows, reference, n_sorted * sizeof(int)) == 0);
        iVec_free(starts);
        thread_pool_free(pool);
    }

    iVec_free(reference_starts);
    free(radix_aux);
    free(coeff_hashes);
    free(sparsity_IDs);
    free(parallel_rows);
    free(reference);
    free(row_tags);
    free_matrix(A);
    free(Ax);
    free(Ai);
    free(Ap);
    return 0;
}

/* An equality parallel to an inequality whose scaled side differs only by
   rounding:
       x + y + z >= 0.1
       3x + 3y + 3z = 0.3        x, y, z >= 0
   0.3 * (1/3) is 0.09999999999999999 < 0.1 and 0.1 * 3 is 0.30000000000000004
   > 0.3, so an exact comparison of the sides declares the pair infeasible.
   The costs differ so that the fold does not merge the columns first. The
   inequality comes first: the check before the swap is exercised. */
static char *test_19_parallel_rows_eq_ineq_rounding()
{
    double Ax[] = {1, 1, 1, 3, 3, 3};
    int Ai[] = {0, 1, 2, 0, 1, 2};
    int Ap[] = {0, 3, 6};
    double lhs[] = {0.1, 0.3};
    double rhs[] = {INF, 0.3};
    double lbs[] = {0, 0, 0};
    double ubs[] = {INF, INF, INF};
    double c[] = {1, 2, 3}; /* distinct, or the fold merges the three columns */

    Settings *stgs = default_settings();
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 2, 3, 6, lhs, rhs, lbs, ubs, c, stgs);
    PresolveStatus status = run_presolver(presolver);
    mu_assert("feasible", (status & INFEASIBLE) == 0);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* The same pair with the equality first: the main comparison is exercised. */
static char *test_20_parallel_rows_eq_ineq_rounding_swapped()
{
    double Ax[] = {3, 3, 3, 1, 1, 1};
    int Ai[] = {0, 1, 2, 0, 1, 2};
    int Ap[] = {0, 3, 6};
    double lhs[] = {0.3, 0.1};
    double rhs[] = {0.3, INF};
    double lbs[] = {0, 0, 0};
    double ubs[] = {INF, INF, INF};
    double c[] = {1, 2, 3}; /* distinct, or the fold merges the three columns */

    Settings *stgs = default_settings();
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 2, 3, 6, lhs, rhs, lbs, ubs, c, stgs);
    PresolveStatus status = run_presolver(presolver);
    mu_assert("feasible", (status & INFEASIBLE) == 0);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Two parallel equalities with large sides that agree up to rounding:
       x + y + z = 1e9
       3x + 3y + 3z = 3e9 + 3e-5        x, y, z >= 0
   The scaled sides differ by 1e-5, which is 1e-14 relative to the sides, so
   the pair is not infeasible. The costs differ so that the fold does not merge
   the columns first. */
static char *test_21_parallel_rows_eq_eq_large_sides()
{
    double Ax[] = {1, 1, 1, 3, 3, 3};
    int Ai[] = {0, 1, 2, 0, 1, 2};
    int Ap[] = {0, 3, 6};
    double lhs[] = {1e9, 3e9 + 3e-5};
    double rhs[] = {1e9, 3e9 + 3e-5};
    double lbs[] = {0, 0, 0};
    double ubs[] = {INF, INF, INF};
    double c[] = {1, 2, 3}; /* distinct, or the fold merges the three columns */

    Settings *stgs = default_settings();
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 2, 3, 6, lhs, rhs, lbs, ubs, c, stgs);
    PresolveStatus status = run_presolver(presolver);
    mu_assert("feasible", (status & INFEASIBLE) == 0);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* The rows (1, 1e-3) and (1, 1.0003e-3) are not parallel: their second
   entries differ by 0.03%, although the difference is below 1e-6 in absolute
   terms. */
static char *test_22_parallel_rows_small_entry_not_parallel()
{
    double Ax[] = {1, 1e-3, 1, 1.0003e-3};
    int Ai[] = {0, 1, 0, 1};
    int Ap[] = {0, 2, 4};

    Matrix *A = matrix_new(Ax, Ai, Ap, 2, 2, 4);
    RowTag row_tags[] = {R_TAG_NONE, R_TAG_NONE};

    iVec *group_start = iVec_new(10);
    int parallel_rows[2];
    int sparsity_IDs[2];
    int coeff_hashes[2];
    int radix_aux[2];

    find_parallel_rows(A, row_tags, group_start, parallel_rows, sparsity_IDs,
                       coeff_hashes, R_TAG_INACTIVE, radix_aux, NULL);

    mu_assert("not grouped", group_start->len == 1);

    free_matrix(A);
    iVec_free(group_start);
    return 0;
}

/* The rows (1e6, 2e6) and (1e6, 2e6 + 0.5) are parallel: they agree to 2.5e-7
   relative, although the difference is 0.5 in absolute terms. */
static char *test_23_parallel_rows_large_coeffs_parallel()
{
    double Ax[] = {1e6, 2e6, 1e6, 2e6 + 0.5};
    int Ai[] = {0, 1, 0, 1};
    int Ap[] = {0, 2, 4};

    Matrix *A = matrix_new(Ax, Ai, Ap, 2, 2, 4);
    RowTag row_tags[] = {R_TAG_NONE, R_TAG_NONE};

    iVec *group_start = iVec_new(10);
    int parallel_rows[2];
    int sparsity_IDs[2];
    int coeff_hashes[2];
    int radix_aux[2];

    find_parallel_rows(A, row_tags, group_start, parallel_rows, sparsity_IDs,
                       coeff_hashes, R_TAG_INACTIVE, radix_aux, NULL);

    mu_assert("grouped", group_start->len == 2 && group_start->data[1] == 2);

    free_matrix(A);
    iVec_free(group_start);
    return 0;
}

/* Index of the only active row, or -1 when there is not exactly one. */
static int only_active_row(const Constraints *constraints, int n_rows)
{
    int row = -1;
    for (int i = 0; i < n_rows; ++i)
    {
        if (!HAS_TAG(constraints->row_tags[i], R_TAG_INACTIVE))
        {
            if (row != -1)
            {
                return -1;
            }
            row = i;
        }
    }
    return row;
}

/* Runs parallel rows on rows that are all x1 + x2. One row must be left, an
   equality at 'side', listed once among the doubleton rows. */
static char *check_rows_merge_to_equality(int n_rows, double *lhs, double *rhs,
                                          double side)
{
    double Ax[] = {1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 2 * n_rows;
    int n_cols = 2;
    double lbs[] = {-INF, -INF};
    double ubs[] = {INF, INF};
    double c[] = {0, 0};

    Settings *stgs = default_settings();
    stgs->lp_fold = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Constraints *constraints = presolver->prob->constraints;
    PresolveStatus status = remove_parallel_rows(constraints);
    mu_assert("not infeasible", status != INFEASIBLE);

    int row = only_active_row(constraints, n_rows);
    mu_assert("one row left", row != -1);
    mu_assert("lhs <= rhs", constraints->lhs[row] <= constraints->rhs[row]);
    mu_assert("equality tag", HAS_TAG(constraints->row_tags[row], R_TAG_EQ));
    mu_assert("lhs == rhs", constraints->lhs[row] == constraints->rhs[row]);
    mu_assert("side", ABS(constraints->lhs[row] - side) <= 1e-9 * MAX(1.0, side));

    const iVec *dton_rows = constraints->state->dton_rows;
    int n_listed = 0;
    for (size_t i = 0; i < dton_rows->len; ++i)
    {
        n_listed += (dton_rows->data[i] == row);
    }
    mu_assert("listed once as a doubleton row", n_listed == 1);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Test 24: the sides cross by 5e-4, inside the infeasibility tolerance at
   1000. The row that stays must be an equality.
        x1 + x2 <= 1000
        x1 + x2 >= 1000.0005 */
static char *test_24_parallel_rows_sides_cross()
{
    double lhs[] = {-INF, 1000.0005};
    double rhs[] = {1000, INF};
    return check_rows_merge_to_equality(2, lhs, rhs, 1000.00025);
}

/* Test 25: test 24 with the rows in the other order. */
static char *test_25_parallel_rows_sides_cross_swapped()
{
    double lhs[] = {1000.0005, -INF};
    double rhs[] = {INF, 1000};
    return check_rows_merge_to_equality(2, lhs, rhs, 1000.00025);
}

/* Test 26: the second row stays and takes both new sides, which cross by
   0.7e-6. The problem is not infeasible.
             x1 + x2 <= 5e-7
        0 <= x1 + x2 <= 10
             x1 + x2 >= 1.2e-6 */
static char *test_26_parallel_rows_both_sides_within_tol()
{
    double lhs[] = {-INF, 0, 1.2e-6};
    double rhs[] = {5e-7, 10, INF};
    return check_rows_merge_to_equality(3, lhs, rhs, 8.5e-7);
}

/* Test 27: test 26 with the new lhs 8e-7. The row is listed once among the
   doubleton rows. */
static char *test_27_parallel_rows_equality_once()
{
    double lhs[] = {-INF, 0, 8e-7};
    double rhs[] = {5e-7, 10, INF};
    return check_rows_merge_to_equality(3, lhs, rhs, 6.5e-7);
}

/* Negative normalized coefficients must enter the hash. Rows 0 and 1 differ
   only in a negative coefficient and must not collide; row 2 is parallel to
   row 0 and must get the same hash.
    A_in = [ 1,   -1]
           [ 1, -0.5]
           [-2,    2]
 */
static char *test_28_parallel_rows_hash_negative_coeffs()
{
    double Ax[] = {1, -1, 1, -0.5, -2, 2};
    int Ai[] = {0, 1, 0, 1, 0, 1};
    int Ap[] = {0, 2, 4, 6};
    int nnz = 6;
    int n_rows = 3;
    int n_cols = 2;

    Matrix *A = matrix_new(Ax, Ai, Ap, n_rows, n_cols, nnz);
    RowTag row_tags[] = {R_TAG_NONE, R_TAG_NONE, R_TAG_NONE};
    int sparsity_IDs[3];
    int coeff_hashes[3];
    compute_supp_and_coeff_hash(A, row_tags, sparsity_IDs, coeff_hashes,
                                R_TAG_INACTIVE);

    mu_assert("error", coeff_hashes[0] != coeff_hashes[1]);
    mu_assert("error", coeff_hashes[0] == coeff_hashes[2]);
    free_matrix(A);
    return 0;
}

static const char *all_tests_parallel_rows()
{
    mu_run_test(test_1_parallel_rows, counter_parallel_rows);
    mu_run_test(test_2_parallel_rows, counter_parallel_rows);
    mu_run_test(test_3_parallel_rows, counter_parallel_rows);
    mu_run_test(test_4_parallel_rows, counter_parallel_rows);
    mu_run_test(test_5_parallel_rows, counter_parallel_rows);
    mu_run_test(test_6_parallel_rows, counter_parallel_rows);
    mu_run_test(test_7_parallel_rows, counter_parallel_rows);
    mu_run_test(test_8_parallel_rows, counter_parallel_rows);
    mu_run_test(test_9_parallel_rows, counter_parallel_rows);
    mu_run_test(test_10_parallel_rows, counter_parallel_rows);
    mu_run_test(test_11_parallel_rows, counter_parallel_rows);
    mu_run_test(test_12_parallel_rows, counter_parallel_rows);
    mu_run_test(test_13_parallel_rows, counter_parallel_rows);
    mu_run_test(test_14_parallel_rows, counter_parallel_rows);
    mu_run_test(test_15_parallel_rows, counter_parallel_rows);
    mu_run_test(test_16_parallel_rows, counter_parallel_rows);
    mu_run_test(test_17_parallel_rows, counter_parallel_rows);
    mu_run_test(test_18_parallel_rows, counter_parallel_rows);
    mu_run_test(test_19_parallel_rows_eq_ineq_rounding, counter_parallel_rows);
    mu_run_test(test_20_parallel_rows_eq_ineq_rounding_swapped,
                counter_parallel_rows);
    mu_run_test(test_21_parallel_rows_eq_eq_large_sides, counter_parallel_rows);
    mu_run_test(test_22_parallel_rows_small_entry_not_parallel,
                counter_parallel_rows);
    mu_run_test(test_23_parallel_rows_large_coeffs_parallel, counter_parallel_rows);
    mu_run_test(test_24_parallel_rows_sides_cross, counter_parallel_rows);
    mu_run_test(test_25_parallel_rows_sides_cross_swapped, counter_parallel_rows);
    mu_run_test(test_26_parallel_rows_both_sides_within_tol, counter_parallel_rows);
    mu_run_test(test_27_parallel_rows_equality_once, counter_parallel_rows);
    mu_run_test(test_28_parallel_rows_hash_negative_coeffs, counter_parallel_rows);

    return 0;
}

int test_parallel_rows()
{
    const char *result = all_tests_parallel_rows();
    if (result != 0)
    {
        printf("%s\n", result);
        printf("parallel_rows: TEST FAILED!\n");
    }
    else
    {
        printf("parallel_rows: ALL TESTS PASSED\n");
    }
    printf("parallel_rows: Tests run: %d\n", counter_parallel_rows);
    return result == 0;
}

#endif // TEST_PARALLEL_ROWS_H
