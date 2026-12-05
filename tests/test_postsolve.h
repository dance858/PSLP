#ifndef TEST_POSTSOLVE_H
#define TEST_POSTSOLVE_H

#include "CoreTransformations.h"
#include "Numerics.h"
#include "PSLP_API.h"
#include "PSLP_sol.h"

#include "SimpleReductions.h"
#include "kkt.h"
#include "minunit.h"
#include <stdio.h>

#define POSTSOLVE_TOL_FEAS 1e-6
static int counter_postsolve = 0;

/*  Singleton equality row.
    min. [-1       1    -1       1    -1      2    -0.2   0.7]
    s.t.     [ 0.1   0.2  -0.3    -0.1   0.4   -0.4     0.1   0.3]  = 0.5
             [   0     0     1       0     0      0       0     0]  = 3
     -2 <=   [  0.3   0.5  -0.6    -0.3   0.2   -0.2     0.4   0.1]  <= 2
                    -10  <=  x <= 10
*/
static char *test_0_postsolve()
{
    double Ax[] = {0.1, 0.2, -0.3, -0.1, 0.4,  -0.4, 0.1,  0.3, 0,
                   1,   0.3, 0.5,  -0.6, -0.3, 0.2,  -0.2, 0.4, 0.1};
    int Ai[] = {0, 1, 2, 3, 4, 5, 6, 7, 0, 2, 0, 1, 2, 3, 4, 5, 6, 7};
    int Ap[] = {0, 8, 10, 18};
    int nnz = 18;
    int n_rows = 3;
    int n_cols = 8;

    double lhs[] = {0.5, 3, -2};
    double rhs[] = {0.5, 3, 2};
    double lbs[] = {-10, -10, -10, -10, -10, -10, -10, -10};
    double ubs[] = {10, 10, 10, 10, 10, 10, 10, 10};
    double c[] = {-1, 1, -1, 1, -1, 2, -0.2, 0.7};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    // calling before presolve must be a no-op that keeps the original problem
    free_presolver_reduced_problem(presolver);
    mu_assert("free before presolve must not touch the problem",
              constraints->A != NULL && constraints->AT != NULL);

    run_presolver(presolver);
    mu_assert("transpose should be released after presolve",
              constraints->AT == NULL);
    Work *work = prob->constraints->state->work;
    mu_assert("presolve scratch should be released after presolve",
              work->iwork_n_cols == NULL && work->int_vec == NULL &&
                  work->radix_aux == NULL && work->pool == NULL &&
                  work->mappings != NULL);
    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // should be able to call it multiple times
    free_presolver_reduced_problem(presolver);
    free_presolver_reduced_problem(presolver);
    mu_assert("reduced matrix should be released", constraints->A == NULL);
    mu_assert("reduced problem buffers should be released",
              presolver->reduced_prob->Ax == NULL &&
                  presolver->reduced_prob->Ap == NULL);

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {10., -10., -10., 2.71428571, -10., -6.85714286, -10.};
    double y[] = {-2.57142857, 0.14285714};
    double z[] = {-0.78571429, 1.44285714, 0.78571429, 0., 1., 0., 1.45714286};
    double obj = 0.0;
    mu_assert("postsolve should succeed", postsolve(presolver, x, y, z));

    // check that the primal solution to the original problem is correct
    double correct_x[] = {10., -10., 3., -10., 2.71428571, -10., -6.85714286, -10.};
    double correct_y[] = {-2.57142857, -1.68571429, 0.14285714};
    double correct_z[] = {-0.78571429, 1.44285714, 0., 0.78571429,
                          0.,          1.,         0., 1.45714286};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Singleton equality row and doubleton row.
    min. [-1       1    -1       1    -1      2    -0.2   0.7]
    s.t.     [ 0.1   0.2  -0.3    -0.1   0.4   -0.4     0.1   0.3]  = 0.5
             [   0     0     1       0     0      0       0     0]  = 3
             [   0     0     0       1     1      0       0     0]  = 4
     -2 <=   [  0.3   0.5  -0.6    -0.3   0.2   -0.2     0.4   0.1]  <= 2
                    -10  <=  x <= 10
*/
static char *test_1_postsolve()
{
    double Ax[] = {0.1, 0.2, -0.3, -0.1, 0.4,  -0.4, 0.1,  0.3, 1,  1,
                   1,   0.3, 0.5,  -0.6, -0.3, 0.2,  -0.2, 0.4, 0.1};
    int Ai[] = {0, 1, 2, 3, 4, 5, 6, 7, 2, 3, 4, 0, 1, 2, 3, 4, 5, 6, 7};
    int Ap[] = {0, 8, 9, 11, 19};
    int nnz = 19;
    int n_rows = 4;
    int n_cols = 8;

    double lhs[] = {0.5, 3, 4, -2};
    double rhs[] = {0.5, 3, 4, 2};
    double lbs[] = {-10, -10, -10, -10, -10, -10, -10, -10};
    double ubs[] = {10, 10, 10, 10, 10, 10, 10, 10};
    double c[] = {-1, 1, -1, 1, -1, 2, -0.2, 0.7};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    // stgs->ston_cols = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {10, -10, 0.5333333, -10, 0.6666666, -10};
    double y[] = {-4.66666667, 0.66666667};
    double z[] = {-0.73333333, 1.6, 0., 0.26666667, 0., 2.03333333};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {10, -10, 3, 0.5333333, 3.4666666, -10, 0.6666666, -10};
    double correct_y[] = {-4.66666667, -2., 0.73333333, 0.66666667};
    double correct_z[] = {-0.73333333, 1.6, 0., 0., 0., 0.26666667, 0., 2.03333333};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Another singleton equality row test. */
static char *test_singleton_eq()
{
    double Ax[] = {1.0, -1, 2, 3, 1, 2, -3, 5, 7, 9, 5, 2, -1, 3, 4, 6};
    int Ai[] = {0, 1, 2, 3, 4, 0, 1, 2, 3, 4, 2, 0, 1, 2, 3, 4};
    int Ap[] = {0, 5, 10, 11, 16};
    int nnz = 16;
    int n_rows = 4;
    int n_cols = 5;

    double lhs[] = {2.0, 3, 1, 4};
    double rhs[] = {2.0, 3, 1, 4};
    double lbs[] = {-5.0, -5, -5, -5, -5};
    double ubs[] = {5.0, 5, 5, 5, 5};
    double c[] = {1.0, 2, -1, 3, -2};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    stgs->primal_propagation = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {5., -2.525, -1.8875, -0.2625};
    double y[] = {3.0625, -2.8125, 3.375};
    double z[] = {-3.1875, 0., 0., 0., 0.};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {5., -2.525, 0.2, -1.8875, -0.2625};
    double correct_y[] = {3.0625, -2.8125, -0.6375, 3.375};
    double correct_z[] = {-3.1875, 0., 0., 0., 0.};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Singleton equality row and doubleton row with implied bound active.
    min. [-1       1    -1       1    -1      2    -0.2   0.7]
    s.t.     [ 0.1   0.2  -0.3    -0.1   0.4   -0.4     0.1   0.3]  = 0.5
             [   0     0     1       0     0      0       0     0]  = 3
             [   0     0     0       1     1      0       0     0]  = 4
     -2 <=   [  0.3   0.5  -0.6    -0.3   0.2   -0.2     0.4   0.1]  <= 2
                    -10  <=  x <= 10
*/
static char *test_1_postsolve_implied_bound_active()
{
    double Ax[] = {0.1, 0.2, -0.3, -0.1, 0.4,  -0.4, 0.1,  0.3, 1,  1,
                   1,   0.3, 0.5,  -0.6, -0.3, 0.2,  -0.2, 0.4, 0.1};
    int Ai[] = {0, 1, 2, 3, 4, 5, 6, 7, 2, 3, 4, 0, 1, 2, 3, 4, 5, 6, 7};
    int Ap[] = {0, 8, 9, 11, 19};
    int nnz = 19;
    int n_rows = 4;
    int n_cols = 8;

    double lhs[] = {0.5, 3, 4, -2};
    double rhs[] = {0.5, 3, 4, 2};
    double lbs[] = {-10, -10, -10, -10, -10, -10, -10, -10};
    double ubs[] = {10, 10, 10, 10, 4.0 - 8.0 / 5.0, 10, 10, 10};
    double c[] = {-1, 1, -1, 1, -1, 2, -0.2, 0.7};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {10.0, -10.0, 1.6, -10.0, 6.0, -10.0};
    double y[] = {-2.0, 0.0};
    double z[] = {-0.8, 1.4, 1.0, 1.2, 0.0, 1.3};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {10., -10., 3., 1.6, 2.4, -10., 6., -10.};
    double correct_y[] = {-2., -1.6, 0.8, 0.0};
    double correct_z[] = {-0.8, 1.4, 0., 0., -1., 1.2, 0., 1.3};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Singleton inequality row */
static char *test_singleton_ineq_row()
{
    double Ax[] = {1, 1, 1, 1};
    int Ai[] = {0, 0, 1, 2};
    int Ap[] = {0, 1, 4};
    int nnz = 4;
    int n_rows = 2;
    int n_cols = 3;

    double lhs[] = {4.0, 5};
    double rhs[] = {INF, INF};
    double lbs[] = {-1.0, 0, 0};
    double ubs[] = {INF, INF, INF};
    double c[] = {3.0, 1, 2};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {4.0, 1.0, 0.0};
    double y[] = {1.0};
    double z[] = {2.0, 0.0, 1.0};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {4.0, 1.0, 0.0};
    double correct_y[] = {2.0, 1.0};
    double correct_z[] = {0.0, 0.0, 1.0};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Two free column singletons in different equality constraints

        min. [1 1 -1 3 2]x
        s.t.[-1,  0,  2,  3, 4  ]     [2]
            [ 0, -1,  5,  6, 7  ] x = [5]
            [ 0,  0,  8,  9, 10 ]     [6]
            [ 0,  0, 11, 12, 13 ]     [8]
             x3, x4, x5 >= 0
             x1, x2 free
*/
static char *test_2_postsolve()
{
    double Ax[] = {-1, 2, 3, 4, -1, 5, 6, 7, 8, 9, 10, 11, 12, 13};
    int Ai[] = {0, 2, 3, 4, 1, 2, 3, 4, 2, 3, 4, 2, 3, 4};
    int Ap[] = {0, 4, 8, 11, 14};
    int nnz = 14;
    int n_rows = 4;
    int n_cols = 5;

    double lhs[] = {2, 5, 6, 8};
    double rhs[] = {2, 5, 6, 8};
    double lbs[] = {-INF, -INF, 0, 0, 0};
    double ubs[] = {INF, INF, INF, INF, INF};
    double c[] = {1, 1, -1, 3, 2};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->primal_propagation = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {0.33333333, 0.0, 0.33333333};
    double y[] = {10.83333333, -7.33333333};
    double z[] = {0.0, 2.5, 0.0};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {0.0, -1.0, 0.33333333, 0.0, 0.33333333};
    double correct_y[] = {-1.0, -1.0, 10.83333333, -7.33333333};
    double correct_z[] = {0.0, 0.0, 0.0, 2.5, 0.0};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Example 10 in test_ston, but modified to be feasible */
static char *test_implied_free_col_ston_in_inequality_postsolve()
{
    double Ax[] = {3.0, 5, 2, -1, 1, -3, -2, -2, 1};
    int Ai[] = {0, 2, 3, 0, 1, 3, 0, 2, 3};
    int Ap[] = {0, 3, 6, 9};
    int nnz = 9;
    int n_rows = 3;
    int n_cols = 4;

    double lhs[] = {-INF, 8, -INF};
    double rhs[] = {5.0, 10, 6};
    double lbs[] = {0.0, 8, 0.0, 0.0};
    double ubs[] = {INF, INF, INF, INF};
    double c[] = {1.0, 2, -4, -3};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->primal_propagation = false;
    stgs->parallel_cols = false;
    stgs->dual_fix = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {0., 1., 0.};
    double y[] = {-0.8, 0.};
    double z[] = {5.4, 0., 4.6};
    double obj = 0.0;

    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {0., 8., 1., 0.};
    double correct_y[] = {-0.8, 2., 0.};
    double correct_z[] = {5.4, 0., 0., 4.6};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Column singleton x0 in a one-sided <= row whose upper part is active at an
   optimal solution ("upper part active" branch of process_colston_ineq):
       min. -x0 + 2 x1
       s.t.  x0 + x1 <= 1,   0 <= x0 <= 1,   0 <= x1 <= 1.
   The upper bound of x0 coincides with the bound implied by the row, which
   makes the optimal dual degenerate: x = (1, 0) is optimal for every
   y in [-1, 0]. Postsolve must return a multiplier of the sign that the
   original <= row admits, i.e. y <= 0. */
static char *test_colston_ineq_upper_active_dual_sign()
{
    double Ax[] = {1.0, 1.0};
    int Ai[] = {0, 1};
    int Ap[] = {0, 2};
    int nnz = 2;
    int n_rows = 1;
    int n_cols = 2;

    double lhs[] = {-INF};
    double rhs[] = {1.0};
    double lbs[] = {0.0, 0.0};
    double ubs[] = {1.0, 1.0};
    double c[] = {-1.0, 2.0};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->ston_cols = true;
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    mu_assert("colston ineq upper active: problem should be solved by presolve",
              presolver->reduced_prob->m == 0 && presolver->reduced_prob->n == 0);

    // the reduced problem is empty, so the reduced solution is empty
    double x[1], y[1], z[1];
    postsolve(presolver, x, y, z);

    double correct_x[] = {1.0, 0.0};
    double correct_y[] = {-1.0};
    double correct_z[] = {0.0, 3.0};

    mu_assert("colston ineq upper active: wrong sign on the multiplier of a "
              "<= row",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Mirror of the test above for a >= row ("lower part active" branch):
       min.  x0 - 2 x1
       s.t.  x0 + x1 >= 1,   0 <= x0 <= 1,   0 <= x1 <= 1.
   x = (0, 1) is optimal for every y in [0, 1]; postsolve must return y >= 0. */
static char *test_colston_ineq_lower_active_dual_sign()
{
    double Ax[] = {1.0, 1.0};
    int Ai[] = {0, 1};
    int Ap[] = {0, 2};
    int nnz = 2;
    int n_rows = 1;
    int n_cols = 2;

    double lhs[] = {1.0};
    double rhs[] = {INF};
    double lbs[] = {0.0, 0.0};
    double ubs[] = {1.0, 1.0};
    double c[] = {1.0, -2.0};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->ston_cols = true;
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    mu_assert("colston ineq lower active: problem should be solved by presolve",
              presolver->reduced_prob->m == 0 && presolver->reduced_prob->n == 0);

    double x[1], y[1], z[1];
    postsolve(presolver, x, y, z);

    double correct_x[] = {0.0, 1.0};
    double correct_y[] = {1.0};
    double correct_z[] = {0.0, -3.0};

    mu_assert("colston ineq lower active: wrong sign on the multiplier of a "
              ">= row",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Example 12 in test_ston, simple dual fix to lower bound */
static char *test_col_ston_dual_fix()
{
    double Ax[] = {3.0, -1, -6, 3, -2, 5, -1, 4, 3, 4};
    int Ai[] = {0, 2, 3, 0, 1, 2, 3, 0, 2, 3};
    int Ap[] = {0, 3, 7, 10};
    int nnz = 10;
    int n_rows = 3;
    int n_cols = 4;

    double lhs[] = {-INF, 0, -INF};
    double rhs[] = {0.0, INF, 5};
    double lbs[] = {0.0, 1, 0, 0};
    double ubs[] = {INF, INF, INF, INF};
    double c[] = {4.0, 1, -2, 7};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->primal_propagation = false;
    stgs->parallel_cols = false;
    stgs->dual_fix = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {0., 1.66666667, 0.};
    double y[] = {0., 0., -0.66666667};
    double z[] = {6.66666667, 0., 9.66666667};
    double obj = 0.0;

    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {0., 1., 1.66666667, 0.};
    double correct_y[] = {0., 0., -0.66666667};
    double correct_z[] = {6.66666667, 1., 0., 9.66666667};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Chain of column singletons, so order in postsolve matters */
static char *test_3_postsolve()
{
    double Ax[] = {1.0, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 1, 3, 3, 3, 3,
                   3,   3, 3, 3, 3, 1, 4, 4, 4, 4, 4, 4, 4, 4, 1, 1,
                   1,   1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 2, 3, 4,  5,  6, 7, 8, 9, 10, 1, 2, 3,  4, 5,
                6, 7, 8, 9, 10, 2,  3, 4, 5, 6, 7,  8, 9, 10, 3, 4,
                5, 6, 7, 8, 9,  10, 3, 4, 5, 6, 7,  8, 9, 10};
    int Ap[] = {0, 11, 21, 30, 38, 46};
    int nnz = 46;
    int n_rows = 5;
    int n_cols = 11;

    double lhs[] = {5.0, 4, 3, 1, 2};
    double rhs[] = {5.0, 4, 3, 1, 2};
    double lbs[] = {-INF, -INF, -INF, 0, 0, 0, 0, 0, 0, 0, -INF};
    double ubs[] = {INF, INF, INF, 1, 2, 3, 4, 3, 6, 7, 8};
    double c[] = {1.0, 1, 1.03, -5, 2.3, 3.1, -2, 1.05, -3, 4, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->primal_propagation = false;
    stgs->parallel_cols = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {1., 0., 0., 4., 0., 6., 0., -10.};
    double y[] = {-0.12, -6.};
    double z[] = {0., 1.3, 2.1, -3., 0.05, -4., 3., 0.};
    double obj = 0.0;

    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {-3., 4., -1., 1., 0., 0., 4., 0., 6., 0., -10.};
    double correct_y[] = {1., -1., 2.03, -0.12, -6.};
    double correct_z[] = {0., 0., 0., 0., 1.3, 2.1, -3., 0.05, -4., 3., 0.};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* One variable fixed to infinity

    min. [1      -2        1        0        3]x

    s.t  [2       3       -4        0        3]      = 7
         [1      -1        1        1        2]      <= 7
         [2       1        3        -1       4]      >= 3
             -10 <=  x1, x2, x3, x5 <= 10
            -INF <=  x4 <= 10
*/
static char *test_4_postsolve()
{
    double Ax[] = {2, 3, -4, 3, 1, -1, 1, 1, 2, 2, 1, 3, -1, 4};
    int Ai[] = {0, 1, 2, 4, 0, 1, 2, 3, 4, 0, 1, 2, 3, 4};
    int Ap[] = {0, 4, 9, 14};
    int nnz = 14;
    int n_rows = 3;
    int n_cols = 5;

    double lhs[] = {7, -INF, 3};
    double rhs[] = {7, 7, INF};
    double lbs[] = {-10, -10, -10, -INF, -10};
    double ubs[] = {10, 10, 10, 10, 10};
    double c[] = {1, -2, 1, 0, 3};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->primal_propagation = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {-10, 10, -6.75, -10};
    double y[] = {-0.25};
    double z[] = {1.5, -1.25, 0., 3.75};
    double obj = 0.0;

    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {-10.0, 10.0, -6.75, -73.25, -10.0};
    double correct_y[] = {-0.25, 0., 0.};
    double correct_z[] = {1.5, -1.25, 0., 0., 3.75};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Parallel columns and several other reductions

     min. [2  3  -4  -3  -6   6   3   1]x
    s.t. [1  1  -2   1   2   3  -1   5
          0  0   0   0   0   0   0   1
         -2  2   4  -2  -4  -6   2   2
          0  0   0   0   0   0   0   3
          3  3  -6   3   6   9  -3   4
          4  0  -8   4   8  12  -4   5
         -2  4   4  -2  -4  -6   2   6
          0  7   0   0   0   0   0   7
          0  5   0   0   0   0   0   8
          0  6   0   0   0   0   0   9]x <= [10 1 20 1 30 40 20 70 50 60]
          -i <= x <= i
*/
static char *test_6_postsolve()
{
    double Ax[] = {1, 1,  -2, 1, 2,  3,  -1, 5, 1,  -2, 2, 4,  -2, -4, -6, 2,
                   2, 3,  3,  3, -6, 3,  6,  9, -3, 4,  4, -8, 4,  8,  12, -4,
                   5, -2, 4,  4, -2, -4, -6, 2, 6,  7,  7, 5,  8,  6,  9};
    int Ai[] = {0, 1, 2, 3, 4, 5, 6, 7, 7, 0, 1, 2, 3, 4, 5, 6,
                7, 7, 0, 1, 2, 3, 4, 5, 6, 7, 0, 2, 3, 4, 5, 6,
                7, 0, 1, 2, 3, 4, 5, 6, 7, 1, 7, 1, 7, 1, 7};
    int Ap[] = {0, 8, 9, 17, 18, 26, 33, 41, 43, 45, 47};
    int nnz = 47;
    int n_rows = 10;
    int n_cols = 8;

    double lhs[] = {-INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF};
    double rhs[] = {10, 1, 20, 1, 30, 40, 20, 70, 50, 60};
    double lbs[] = {-1, -2, -3, -4, -5, -6, -7, -8};
    double ubs[] = {1, 2, 3, 4, 5, 6, 7, 8};
    double c[] = {2, 3, -4, -3, -6, 6, 3, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    // with dual reductions and domain propagation enabled we reduce the problem
    // much more. Would be interesting to add this test again with those
    // reductions enabled
    stgs->dual_fix = false;
    stgs->primal_propagation = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    // construct optimal primal solution to reduced problem (computed offline).
    double x[] = {-2., 10.5, -(8.0 + 1.0 / 3.0), -8.};
    double y[] = {0., 0., 0., 0., 0., 0., 0., 0.};
    double z[] = {3., -6., 6., 1.};
    double obj = 0.0;

    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {-1.0, -2.0, 3.0, 4.0, 5.0, -6.0, -7.0, -8.0};
    double correct_y[] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double correct_z[] = {2., 3., -4., -3., -6., 6., 3., 1.};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* same as test 6 but with domain propagation active */
static char *test_7_postsolve()
{
    double Ax[] = {1, 1,  -2, 1, 2,  3,  -1, 5, 1,  -2, 2, 4,  -2, -4, -6, 2,
                   2, 3,  3,  3, -6, 3,  6,  9, -3, 4,  4, -8, 4,  8,  12, -4,
                   5, -2, 4,  4, -2, -4, -6, 2, 6,  7,  7, 5,  8,  6,  9};
    int Ai[] = {0, 1, 2, 3, 4, 5, 6, 7, 7, 0, 1, 2, 3, 4, 5, 6,
                7, 7, 0, 1, 2, 3, 4, 5, 6, 7, 0, 2, 3, 4, 5, 6,
                7, 0, 1, 2, 3, 4, 5, 6, 7, 1, 7, 1, 7, 1, 7};
    int Ap[] = {0, 8, 9, 17, 18, 26, 33, 41, 43, 45, 47};
    int nnz = 47;
    int n_rows = 10;
    int n_cols = 8;

    double lhs[] = {-INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF};
    double rhs[] = {10, 1, 20, 1, 30, 40, 20, 70, 50, 60};
    double lbs[] = {-1, -2, -3, -4, -5, -6, -7, -8};
    double ubs[] = {1, 2, 3, 4, 5, 6, 7, 8};
    double c[] = {2, 3, -4, -3, -6, 6, 3, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    // with dual reduction enabled we reduce the problem much more.
    // Would be interesting to add this test again with that reductions enabled
    stgs->dual_fix = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {-2., 10.5, -(8.0 + 1.0 / 3.0), -8.};
    double y[] = {0., 0., 0., 0., 0.};
    double z[] = {3., -6., 6., 1.};
    double obj = 0.0;

    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {-1.0, -2.0, 3.0, 4.0, 5.0, -6.0, -7.0, -8.0};
    double correct_y[] = {0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0};
    double correct_z[] = {2., 3., -4., -3., -6., 6., 3., 1.};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Doubleton row.
    min. [2 -1 -1 3 2]
    s.t.     [ 2     1       -1        3     2]  = 0.5
             [ 1    -2        0        0     0]  = 3
             [ 1,    4,       0,       3,    1]  = 4
                    0  <=  x2, x3, x4, x5
*/
static char *test_8_postsolve()
{
    double Ax[] = {2, 1, -1, 3, 2, 1, -2, 1, 4, 3, 1};
    int Ai[] = {0, 1, 2, 3, 4, 0, 1, 0, 1, 3, 4};
    int Ap[] = {0, 5, 7, 11};
    int nnz = 11;
    int n_rows = 3;
    int n_cols = 5;

    double lhs[] = {2, -1, 4};
    double rhs[] = {2, -1, 4};
    double lbs[] = {-INF, 0, 0, 0, 0};
    double ubs[] = {INF, INF, INF, INF, INF};
    double c[] = {2, -1, -1, 3, 2};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    stgs->ston_cols = false;
    stgs->primal_propagation = false;
    stgs->dual_fix = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // optimal solution of the reduced problem (x2 = (x1 + 1)/2 eliminated;
    // computed offline)
    double x[] = {0.66666667, 0.16666667, 0., 0.};
    double y[] = {1., -0.33333333};
    double z[] = {0., 0., 1., 0.33333333};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {0.66666667, 0.83333333, 0.16666667, 0., 0.};
    double correct_y[] = {1., 0.33333333, -0.33333333};
    double correct_z[] = {0., 0., 0., 1., 0.33333333};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Parallel rows.
    min. [1 1.1 1.2]
    s.t.     [ 1 1 1] >= 1
             [ 2 2 2] >= 4
             [ -3 -3 -3]  <= -9
                0 <= x1, x2, x3
*/
static char *test_9_postsolve()
{
    double Ax[] = {1.0, 1.0, 1.0, 2.0, 2.0, 2.0, -3.0, -3.0, -3.0};
    int Ai[] = {0, 1, 2, 0, 1, 2, 0, 1, 2};
    int Ap[] = {0, 3, 6, 9};
    int nnz = 9;
    int n_rows = 3;
    int n_cols = 3;

    double lhs[] = {1, 4, -INF};
    double rhs[] = {INF, INF, -9};
    double lbs[] = {0, 0, 0};
    double ubs[] = {INF, INF, INF};
    double c[] = {1.0, 1.1, 1.2};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->primal_propagation = false;
    stgs->parallel_cols = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {3., 0., 0.};
    double y[] = {0.5};
    double z[] = {0., 0.1, 0.2};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {3., 0., 0.};
    double correct_y[] = {0., 0., -0.33333333};
    double correct_z[] = {0., 0.1, 0.2};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* implied bound active at optimal solution together with original bound*/
static char *test_pathological_ston_one()
{
    double Ax[] = {1.0, 1, 2, 3, 4, -1, -5};
    int Ai[] = {0, 1, 2, 3, 1, 2, 3};
    int Ap[] = {0, 1, 4, 7};
    int nnz = 7;
    int n_rows = 3;
    int n_cols = 4;

    double lhs[] = {-INF, 3, 4};
    double rhs[] = {3.0, 3, 4};
    double lbs[] = {3.0, -5, -5, -5};
    double ubs[] = {INF, 5, 5, 5};
    double c[] = {1.0, 2, 3, -4};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    stgs->primal_propagation = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {3.64705882, -5., 3.11764706};
    double y[] = {-0.35294118, 0.58823529};
    double z[] = {0., 4.29411765, 0.};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {3., 3.64705882, -5., 3.11764706};
    double correct_y[] = {0., -0.35294118, 0.58823529};
    double correct_z[] = {1., 0., 4.29411765, 0.};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* implied bound active at optimal solution together with original bound*/
static char *test_pathological_ston_two()
{
    double Ax[] = {1.0, 1, 2, 3, 4, -1, -5};
    int Ai[] = {0, 1, 2, 3, 1, 2, 3};
    int Ap[] = {0, 1, 4, 7};
    int nnz = 7;
    int n_rows = 3;
    int n_cols = 4;

    double lhs[] = {-INF, 3, 4};
    double rhs[] = {3.0, 3, 4};
    double lbs[] = {3.0, -5, -5, -5};
    double ubs[] = {INF, 5, 5, 5};
    double c[] = {-2.0, 2, 3, -4};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    stgs->primal_propagation = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {3.64705882, -5., 3.11764706};
    double y[] = {-0.35294118, 0.58823529};
    double z[] = {0., 4.29411765, 0.};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {3., 3.64705882, -5., 3.11764706};
    double correct_y[] = {-2., -0.35294118, 0.58823529};
    double correct_z[] = {0., 0., 4.29411765, 0.};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* fix col to positive inf */
static char *test_fix_col_inf()
{
    double Ax[] = {1.0, 1, 1, 2, 2, 1, 1, 1, 2, 1};
    int Ai[] = {0, 1, 2, 0, 1, 2, 0, 2, 0, 2};
    int Ap[] = {0, 3, 6, 8, 10};
    int nnz = 10;
    int n_rows = 4;
    int n_cols = 3;
    double lhs[] = {1, 3, 1, 2};
    double rhs[] = {INF, INF, INF, INF};
    double lbs[] = {-1.0, -INF, 0.5};
    double ubs[] = {INF, INF, INF};
    double c[] = {1.0, 0, 2};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_true(stgs);
    stgs->parallel_cols = false;
    stgs->primal_propagation = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    run_presolver(presolver);

    Mapping *maps = prob->constraints->state->work->mappings;
    int *rows_map = maps->rows;
    int *cols_map = maps->cols;

    // construct optimal primal solution to reduced problem (computed offline)
    double x[] = {0.75, 0.5};
    double y[] = {0.0, 0.5};
    double z[] = {0.0, 1.5};
    double obj = 0.0;
    mu_assert("reduced point is not optimal",
              is_kkt_point(presolver->reduced_prob, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    // check that the primal solution to the original problem is correct
    double correct_x[] = {0.75, 0.5, 0.5};
    double correct_y[] = {0.0, 0.0, 0.0, 0.5};
    double correct_z[] = {0.0, 0.0, 1.5};

    mu_assert("postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Dual fix to -inf in the same pass as finite fixes.
    min. [0  1  1] x
    s.t. [1  1  0] x <= 10
         [1  0  1] x <= 4
    x1 free, x2 in [3, 5], x3 in [1, 2]
    The dual fix puts x2 and x3 at their lower bounds and x1 at -inf, all
    in one pass. Postsolve must take the finite fixes into account when it
    picks x1: the optimum it should give is x = (3, 3, 1). */
static char *test_fix_col_inf_same_pass_finite_fix()
{
    double Ax[] = {1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 2};
    int Ap[] = {0, 2, 4};
    int nnz = 4;
    int n_rows = 2;
    int n_cols = 3;

    double lhs[] = {-INF, -INF};
    double rhs[] = {10, 4};
    double lbs[] = {-INF, 3, 1};
    double ubs[] = {INF, 5, 2};
    double c[] = {0, 1, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dual_fix = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected everything removed", red->m == 0 && red->n == 0);

    double x[1] = {0};
    double y[1] = {0};
    double z[1] = {0};
    postsolve(presolver, x, y, z);

    double correct_x[] = {3, 3, 1};
    double correct_y[] = {0, 0};
    double correct_z[] = {0, 1, 1};
    mu_assert("fix col inf with same-pass finite fixes postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Dual fix to -inf of a column that is also in a free row.
    min. [0  1] x
    s.t. -inf <= [-1  1] x <= inf
                 [ 1  1] x <= 10
    x1 free, x2 in [3, 5]
    The free row puts no lock on x1, so the dual fix puts x1 at -inf. The
    free row has no finite side to compute x1 from: postsolve must use the
    second row only, which gives x = (7, 3). */
static char *test_fix_col_inf_free_row()
{
    double Ax[] = {-1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1};
    int Ap[] = {0, 2, 4};
    int nnz = 4;
    int n_rows = 2;
    int n_cols = 2;

    double lhs[] = {-INF, -INF};
    double rhs[] = {INF, 10};
    double lbs[] = {-INF, 3};
    double ubs[] = {INF, 5};
    double c[] = {0, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dual_fix = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected everything removed", red->m == 0 && red->n == 0);

    double x[1] = {0};
    double y[1] = {0};
    double z[1] = {0};
    postsolve(presolver, x, y, z);

    double correct_x[] = {7, 3};
    double correct_y[] = {0, 0};
    double correct_z[] = {0, 1};
    mu_assert("fix col inf with a free row postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Dual fix to -inf of a free column whose only row is a free row.
    min. [0  1] x
    s.t. -inf <= [1  1] x <= inf
    x1 free, x2 in [3, 5]
    Postsolve has no row and no bound to compute x1 from and sets it to 0. */
static char *test_fix_col_inf_only_free_row()
{
    double Ax[] = {1, 1};
    int Ai[] = {0, 1};
    int Ap[] = {0, 2};
    int nnz = 2;
    int n_rows = 1;
    int n_cols = 2;

    double lhs[] = {-INF};
    double rhs[] = {INF};
    double lbs[] = {-INF, 3};
    double ubs[] = {INF, 5};
    double c[] = {0, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dual_fix = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected everything removed", red->m == 0 && red->n == 0);

    double x[1] = {0};
    double y[1] = {0};
    double z[1] = {0};
    postsolve(presolver, x, y, z);

    double correct_x[] = {0, 3};
    double correct_y[] = {0};
    double correct_z[] = {0, 1};
    mu_assert("fix col inf with only a free row postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Dual fix with two columns to -inf in a shared row, in the same pass as
    finite fixes, one of them to zero.
    min. [0  0  1  1  -1] x
    s.t. [1  1  1  1  -1] x <= 10
         [1  0  1  0  -1] x <= 4
         [0  1  2  1   0] x <= 3
    x1, x2 free, x3 in [1, 2], x4 in [0, 1], x5 in [2, 3]
    The dual fix puts x3 = 1, x4 = 0, x5 = 3 and x1, x2 at -inf. Postsolve
    undoes x2 first (treating x1 as zero), x2 = min(12, 1) = 1, then
    x1 = min(12 - 1, 6) = 6. */
static char *test_fix_col_inf_same_pass_two_inf()
{
    double Ax[] = {1, 1, 1, 1, -1, 1, 1, -1, 1, 2, 1};
    int Ai[] = {0, 1, 2, 3, 4, 0, 2, 4, 1, 2, 3};
    int Ap[] = {0, 5, 8, 11};
    int nnz = 11;
    int n_rows = 3;
    int n_cols = 5;

    double lhs[] = {-INF, -INF, -INF};
    double rhs[] = {10, 4, 3};
    double lbs[] = {-INF, -INF, 1, 0, 2};
    double ubs[] = {INF, INF, 2, 1, 3};
    double c[] = {0, 0, 1, 1, -1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dual_fix = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected everything removed", red->m == 0 && red->n == 0);

    double x[1] = {0};
    double y[1] = {0};
    double z[1] = {0};
    postsolve(presolver, x, y, z);

    double correct_x[] = {6, 1, 1, 0, 3};
    double correct_y[] = {0, 0, 0};
    double correct_z[] = {0, 0, 1, 1, -1};
    mu_assert("fix col inf with two inf columns postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Parallel-column dual postsolve: z_k = ratio * z_j is an exact identity.

    min. [1  2  0.1] x
    s.t. -20 <= [1  2  1] x <= 20
         -40 <= [3  6  1] x <= 40
    x1 in [0, 3], x2 in [0, 5], x3 in [-10, 10] */
static char *test_parallel_col_dual_identity()
{
    double Ax[] = {1, 2, 1, 3, 6, 1};
    int Ai[] = {0, 1, 2, 0, 1, 2};
    int Ap[] = {0, 3, 6};
    int nnz = 6;
    int n_rows = 2;
    int n_cols = 3;

    double lhs[] = {-20, -40};
    double rhs[] = {20, 40};
    double lbs[] = {0, 0, -10};
    double ubs[] = {3, 5, 10};
    double c[] = {1, 2, 0.1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->parallel_cols = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);

    // reduced problem: the merged column (box [0, 13]) and x3. The point is
    // not optimal (it only exercises the identity), so no KKT check here.
    double x[] = {7, 10};
    double y[] = {0.3, 0.1};
    double z[] = {0.4, -0.3};
    postsolve(presolver, x, y, z);

    double correct_x[] = {0, 3.5, 10};
    double correct_y[] = {0.3, 0.1};
    double correct_z[] = {0.4, 0.8, -0.3};

    mu_assert("parallel col dual identity error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Parallel columns where only the kept column has a finite bound.
    min. [1  1  0  0] x
    s.t. [1  1  1   0] x = 8
         [1  1  0  -1] x = 2
    x1 in [5, inf), x2 free, x3, x4 in [0, inf)
    Columns 1 and 2 merge into a free column, so the kept column's tags turn
    infinite. Postsolve must still split the merged value against the kept
    column's own bound: the optimum is x = (5, -3, 6, 0). */
static char *test_parallel_col_kept_bound()
{
    double Ax[] = {1, 1, 1, 1, 1, -1};
    int Ai[] = {0, 1, 2, 0, 1, 3};
    int Ap[] = {0, 3, 6};
    int nnz = 6;
    int n_rows = 2;
    int n_cols = 4;

    double lhs[] = {8, 2};
    double rhs[] = {8, 2};
    double lbs[] = {5, -INF, 0, 0};
    double ubs[] = {INF, INF, INF, INF};
    double c[] = {1, 1, 0, 0};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->parallel_cols = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected one parallel column removed", red->m == 2 && red->n == 3);

    // optimal reduced point: merged column 2, x3 = 6, x4 = 0
    double x[] = {2, 6, 0};
    double y[] = {0, 1};
    double z[] = {0, 0, 1};
    mu_assert("reduced point is not optimal",
              is_kkt_point(red, x, y, z, POSTSOLVE_TOL_FEAS));
    postsolve(presolver, x, y, z);

    double correct_x[] = {5, -3, 6, 0};
    double correct_y[] = {0, 1};
    double correct_z[] = {0, 0, 0, 1};
    mu_assert("parallel col kept bound postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Checks that every postsolved multiplier has a sign its original bound or
    side allows: no positive z on an infinite lb, no negative z on an infinite
    ub, and the same for y with the row sides. */
static char *check_dual_signs(const ProblemData *orig, const double *y,
                              const double *z)
{
    for (size_t i = 0; i < orig->m; ++i)
    {
        mu_assert("positive row dual without a finite lhs",
                  !(y[i] > POSTSOLVE_TOL_FEAS && IS_NEG_INF(orig->lhs[i])));
        mu_assert("negative row dual without a finite rhs",
                  !(y[i] < -POSTSOLVE_TOL_FEAS && IS_POS_INF(orig->rhs[i])));
    }

    for (size_t j = 0; j < orig->n; ++j)
    {
        mu_assert("positive bound dual without a finite lb",
                  !(z[j] > POSTSOLVE_TOL_FEAS && IS_NEG_INF(orig->lbs[j])));
        mu_assert("negative bound dual without a finite ub",
                  !(z[j] < -POSTSOLVE_TOL_FEAS && IS_POS_INF(orig->ubs[j])));
    }

    return 0;
}

/*  Singleton inequality row with an approximate reduced solution.
    min. [2  1] x
    s.t. [2  0] x >= 1e5
         [1  1] x >= 6e4
         x0 free, 0 <= x1 <= 1e5
    The singleton row becomes the bound x0 >= 5e4 and is deleted. The reduced
    problem has the unique optimum x = (5e4, 1e4), y = 1, z = (1, 0): the new
    bound is active with multiplier 1. The reduced point here is scaled by
    (1 + 2e-10), as a first-order solver's may be, so x0 misses the bound by
    1e-5: more than FEAS_TOL, though 2e-10 relative. Postsolve must still hand
    z0 to the deleted row (y0 = 1 / 2), since x0 has no lower bound in the
    original problem and a positive z0 there is dual infeasible. */
static char *test_ston_row_bound_dual_approximate_solution()
{
    double Ax[] = {2, 1, 1};
    int Ai[] = {0, 0, 1};
    int Ap[] = {0, 1, 3};
    int nnz = 3;
    int n_rows = 2;
    int n_cols = 2;

    double lhs[] = {1e5, 6e4};
    double rhs[] = {INF, INF};
    double lbs[] = {-INF, 0};
    double ubs[] = {INF, 1e5};
    double c[] = {2, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected the singleton row removed", red->m == 1 && red->n == 2);
    mu_assert("expected the bound x0 >= 5e4", IS_EQUAL_FEAS_TOL(red->lbs[0], 5e4));

    double scale = 1 + 2e-10;
    double x[] = {5e4 * scale, 1e4 * scale};
    double y[] = {1};
    double z[] = {1, 0};
    postsolve(presolver, x, y, z);

    double *y_orig = presolver->sol->y;
    double *z_orig = presolver->sol->z;
    char *msg = check_dual_signs(&orig, y_orig, z_orig);
    if (msg)
    {
        return msg;
    }

    mu_assert("bound dual not handed to the singleton row",
              IS_EQUAL_FEAS_TOL(y_orig[0], 0.5));

    KKTResiduals res;
    kkt_residuals(&orig, presolver->sol->x, y_orig, z_orig, &res);
    mu_assert("postsolved duals do not satisfy A^T y + z = c",
              res.dual_res_rel <= 1e-12);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Singleton inequality row whose implied bound is inactive, with an
    approximate reduced dual.
    min. [2  1] x
    s.t. [2  0] x <= 1e5
         [1  1] x >= 6e4
         x0 free, 0 <= x1 <= 1e5
    The singleton row becomes the bound x0 <= 5e4 and is deleted. The reduced
    point has x0 = 1e4, far from that bound, and z0 = -1e-3, as an inexact
    solver may return. x0 is free in the original problem, so z0 cannot stay
    on the column: postsolve hands it to the deleted row whatever the distance
    to the bound, y0 = z0 / 2 = -5e-4 and z0 = 0. The postsolved point is then
    dual feasible, and the complementarity error |z0| * 4e4 of the reduced
    point is carried over as it is. */
static char *test_ston_row_bound_dual_inactive_bound()
{
    double Ax[] = {2, 1, 1};
    int Ai[] = {0, 0, 1};
    int Ap[] = {0, 1, 3};
    int nnz = 3;
    int n_rows = 2;
    int n_cols = 2;

    double lhs[] = {-INF, 6e4};
    double rhs[] = {1e5, INF};
    double lbs[] = {-INF, 0};
    double ubs[] = {INF, 1e5};
    double c[] = {2, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected the singleton row removed", red->m == 1 && red->n == 2);
    mu_assert("expected the bound x0 <= 5e4", IS_EQUAL_FEAS_TOL(red->ubs[0], 5e4));

    double x[] = {1e4, 5e4};
    double y[] = {1};
    double z[] = {-1e-3, 0};
    postsolve(presolver, x, y, z);

    mu_assert("inactive bound dual not handed to the singleton row",
              presolver->sol->y[0] == -5e-4);
    mu_assert("bound dual kept on a free column", presolver->sol->z[0] == 0.0);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Same problem as test_ston_row_bound_dual_inactive_bound, but the reduced
    point misses the active bound x0 <= 5e4 by 2e-5 relative and z0 = -100 is a
    real multiplier, as from a first-order solver at a loose tolerance. z0 must
    be handed to the deleted row: y0 = -50 and z0 = 0. */
static char *test_ston_row_bound_dual_near_active_bound()
{
    double Ax[] = {2, 1, 1};
    int Ai[] = {0, 0, 1};
    int Ap[] = {0, 1, 3};
    int nnz = 3;
    int n_rows = 2;
    int n_cols = 2;

    double lhs[] = {-INF, 6e4};
    double rhs[] = {1e5, INF};
    double lbs[] = {-INF, 0};
    double ubs[] = {INF, 1e5};
    double c[] = {2, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected the singleton row removed", red->m == 1 && red->n == 2);
    mu_assert("expected the bound x0 <= 5e4", IS_EQUAL_FEAS_TOL(red->ubs[0], 5e4));

    double x[] = {5e4 - 1.0, 1e4};
    double y[] = {1};
    double z[] = {-100, 0};
    postsolve(presolver, x, y, z);

    mu_assert("active bound dual not handed to the singleton row",
              IS_EQUAL_FEAS_TOL(presolver->sol->y[0], -50.0));
    mu_assert("bound dual kept after the transfer", presolver->sol->z[0] == 0.0);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Implied bound from primal propagation with an approximate reduced solution.
    min. [3  -1] x
    s.t. [1   1] x >= 1e5
         x0 <= 1e5, 0 <= x1 <= 5e4
    Propagation derives x0 >= 1e5 - 5e4 = 5e4 from the row (x0 needs a finite
    ub for the row to have a finite max activity, which propagation requires;
    its lb stays infinite in the original problem, which is what the test is
    about). The reduced
    problem keeps the row and has the optimum x = (5e4, 5e4) with the duals
    y = 0, z = (3, -1): the implied bound is active with multiplier 3 and the
    row is tight with a zero multiplier (an active implied bound makes the row
    tight at the other columns' bounds, so the point is degenerate by nature).
    The reduced point is scaled by (1 + 2e-10) as in the singleton-row test.
    Postsolve must still hand z0 to the row, y0 = 3 and z1 = -1 - 3 = -4, since
    x0 has no lower bound in the original problem. */
static char *test_propagation_bound_dual_approximate_solution()
{
    double Ax[] = {1, 1};
    int Ai[] = {0, 1};
    int Ap[] = {0, 2};
    int nnz = 2;
    int n_rows = 1;
    int n_cols = 2;

    double lhs[] = {1e5};
    double rhs[] = {INF};
    double lbs[] = {-INF, 0};
    double ubs[] = {1e5, 5e4};
    double c[] = {3, -1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->primal_propagation = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected the row kept", red->m == 1 && red->n == 2);
    mu_assert("expected the implied bound x0 >= 5e4",
              IS_EQUAL_FEAS_TOL(red->lbs[0], 5e4));

    double scale = 1 + 2e-10;
    double x[] = {5e4 * scale, 5e4 * scale};
    double y[] = {0};
    double z[] = {3, -1};
    postsolve(presolver, x, y, z);

    double *y_orig = presolver->sol->y;
    double *z_orig = presolver->sol->z;
    char *msg = check_dual_signs(&orig, y_orig, z_orig);
    if (msg)
    {
        return msg;
    }

    mu_assert("bound dual not handed to the row that implied it",
              IS_EQUAL_FEAS_TOL(y_orig[0], 3.0) &&
                  IS_EQUAL_FEAS_TOL(z_orig[1], -4.0));

    KKTResiduals res;
    kkt_residuals(&orig, presolver->sol->x, y_orig, z_orig, &res);
    mu_assert("postsolved duals do not satisfy A^T y + z = c",
              res.dual_res_rel <= 1e-12);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Parallel rows with an approximate reduced solution.
    min. [1     2     3]
    s.t.      [ 1000   1000   1000]  <= 1e5
              [-2000  -2000  -2000]  <= -1.6e5
              [    1     -1      0]  <= 30
              [    0      1     -1]  <= 20
              [    1      0      1]  <= 70
                         0 <= x <= 100
    Rows 0 and 1 are parallel and one of them is removed. In the reduced
    problem the kept row has both sides, x = (160/3, 70/3, 10/3) and its dual
    is 2 / a (a = its coefficient), on the side that came from the removed row
    if row 0 is kept. The reduced point here is scaled by (1 + 2e-10), as a
    first-order solver's may be, so the kept row misses that side by 1.6e-5:
    more than FEAS_TOL, though about 2e-10 relative. Postsolve must still
    leave every row dual with a sign its sides allow: neither row has a
    finite lhs, so neither may end up with a positive dual.
*/
static char *test_parallel_rows_dual_approximate_solution()
{
    double Ax[] = {1000, 1000, 1000, -2000, -2000, -2000, 1, -1, 1, -1, 1, 1};
    int Ai[] = {0, 1, 2, 0, 1, 2, 0, 1, 1, 2, 0, 2};
    int Ap[] = {0, 3, 6, 8, 10, 12};
    int nnz = 12;
    int n_rows = 5;
    int n_cols = 3;

    double lhs[] = {-INF, -INF, -INF, -INF, -INF};
    double rhs[] = {1e5, -1.6e5, 30, 20, 70};
    double lbs[] = {0, 0, 0};
    double ubs[] = {100, 100, 100};
    double c[] = {1, 2, 3};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->parallel_rows = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected one parallel row removed", red->m == 4 && red->n == 3);

    // optimal reduced point, scaled by (1 + 2e-10); the kept parallel row is
    // reduced row 0 with coefficient a, the other rows keep their order
    double a = red->Ax[red->Ap[0]];
    double scale = 1 + 2e-10;
    double x[] = {160.0 / 3 * scale, 70.0 / 3 * scale, 10.0 / 3 * scale};
    double y[] = {2 / a, -1, -1, 0};
    double z[] = {0, 0, 0};
    postsolve(presolver, x, y, z);

    double *y_orig = presolver->sol->y;
    for (int i = 0; i < n_rows; ++i)
    {
        mu_assert("positive row dual without a finite lhs",
                  !(y_orig[i] > POSTSOLVE_TOL_FEAS && IS_NEG_INF(lhs[i])));
        mu_assert("negative row dual without a finite rhs",
                  !(y_orig[i] < -POSTSOLVE_TOL_FEAS && IS_POS_INF(rhs[i])));
    }

    KKTResiduals res;
    kkt_residuals(&orig, presolver->sol->x, y_orig, presolver->sol->z, &res);
    mu_assert("postsolved duals do not satisfy A^T y + z = c",
              res.dual_res_rel <= 1e-12);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/*  Parallel rows where both sides of the kept row come from the removed row.
    min. [1  1] x
    s.t.   0 <= [1  1] x <= 100
          10 <= [1  1] x <= 50
          0 <= x <= 100
    The kept row takes both sides of the other one, so the pair has an
    LHS_CHANGE and an RHS_CHANGE record. At the optimum the lhs 10 is active
    with y = 1, which must end up on the row the side came from. */
static char *test_parallel_rows_both_sides_moved()
{
    double Ax[] = {1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1};
    int Ap[] = {0, 2, 4};
    int nnz = 4;
    int n_rows = 2;
    int n_cols = 2;

    double lhs[] = {0, 10};
    double rhs[] = {100, 50};
    double lbs[] = {0, 0};
    double ubs[] = {100, 100};
    double c[] = {1, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->parallel_rows = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    run_presolver(presolver);
    ProblemData *red = presolver->reduced_prob;
    mu_assert("expected one parallel row removed", red->m == 1 && red->n == 2);
    mu_assert("expected both sides on the kept row",
              IS_EQUAL_FEAS_TOL(red->lhs[0], 10) &&
                  IS_EQUAL_FEAS_TOL(red->rhs[0], 50));

    double x[] = {10, 0};
    double y[] = {1};
    double z[] = {0, 0};
    postsolve(presolver, x, y, z);

    double correct_x[] = {10, 0};
    double correct_y[] = {0, 1};
    double correct_z[] = {0, 0};
    mu_assert("both-sides parallel rows postsolve error",
              is_solution_correct(presolver->sol->x, correct_x, presolver->sol->y,
                                  correct_y, presolver->sol->z, correct_z, n_rows,
                                  n_cols, POSTSOLVE_TOL_FEAS));
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, POSTSOLVE_TOL_FEAS));

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

static const char *all_tests_postsolve()
{
    mu_run_test(test_0_postsolve, counter_postsolve);
    mu_run_test(test_1_postsolve, counter_postsolve);
    mu_run_test(test_1_postsolve_implied_bound_active, counter_postsolve);
    mu_run_test(test_singleton_ineq_row, counter_postsolve);
    mu_run_test(test_2_postsolve, counter_postsolve);
    mu_run_test(test_implied_free_col_ston_in_inequality_postsolve,
                counter_postsolve);
    mu_run_test(test_colston_ineq_upper_active_dual_sign, counter_postsolve);
    mu_run_test(test_colston_ineq_lower_active_dual_sign, counter_postsolve);
    mu_run_test(test_col_ston_dual_fix, counter_postsolve);
    mu_run_test(test_3_postsolve, counter_postsolve);
    mu_run_test(test_4_postsolve, counter_postsolve);
    mu_run_test(test_6_postsolve, counter_postsolve);
    mu_run_test(test_7_postsolve, counter_postsolve);
    mu_run_test(test_8_postsolve, counter_postsolve);

/* we skip test 9 on windows due to different parallel row being kept */
#if !defined(_WIN32)
    mu_run_test(test_9_postsolve, counter_postsolve);
#endif
    mu_run_test(test_singleton_eq, counter_postsolve);
    mu_run_test(test_pathological_ston_one, counter_postsolve);
    mu_run_test(test_pathological_ston_two, counter_postsolve);
    mu_run_test(test_fix_col_inf, counter_postsolve);
    mu_run_test(test_fix_col_inf_same_pass_finite_fix, counter_postsolve);
    mu_run_test(test_fix_col_inf_same_pass_two_inf, counter_postsolve);
    mu_run_test(test_fix_col_inf_free_row, counter_postsolve);
    mu_run_test(test_fix_col_inf_only_free_row, counter_postsolve);
    mu_run_test(test_parallel_col_dual_identity, counter_postsolve);
    mu_run_test(test_parallel_col_kept_bound, counter_postsolve);
    mu_run_test(test_ston_row_bound_dual_approximate_solution, counter_postsolve);
    mu_run_test(test_ston_row_bound_dual_inactive_bound, counter_postsolve);
    mu_run_test(test_ston_row_bound_dual_near_active_bound, counter_postsolve);
    mu_run_test(test_propagation_bound_dual_approximate_solution, counter_postsolve);
    mu_run_test(test_parallel_rows_dual_approximate_solution, counter_postsolve);
    mu_run_test(test_parallel_rows_both_sides_moved, counter_postsolve);
    //        all tests above pass

    return 0;
}

int test_postsolve()
{
    const char *result = all_tests_postsolve();
    if (result != 0)
    {
        printf("%s\n", result);
        printf("postsolve: TEST FAILED!\n");
    }
    else
    {
        printf("postsolve: ALL TESTS PASSED\n");
    }
    printf("postsolve: Tests run: %d\n", counter_postsolve);
    return result == 0;
}

#endif
