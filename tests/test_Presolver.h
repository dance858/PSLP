#ifndef TEST_PRESOLVER_H
#define TEST_PRESOLVER_H

#include "Constraints.h"
#include "Debugger.h"
#include "PSLP_API.h"

#include "Problem.h"
#include "Workspace.h"
#include "minunit.h"
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static int counter_presolver = 0;

/* Test presolver init and free for memory leaks (if valgrind doesn't find any
   leaks the programme should be leak-free when executing regularly without any
   memory allocation failures, because all memory is allocated when initializing
   the presolver) */
static char *test_00_presolver()
{
    double Ax[] = {2, 1, -1, 3, 2, 1, -2, 1, 4, 3, 1};
    int Ai[] = {0, 1, 2, 3, 4, 0, 1, 0, 1, 3, 4};
    int Ap[] = {0, 5, 7, 11};
    int nnz = 11;
    int n_rows = 3;
    int n_cols = 5;
    double lhs[] = {2, -1, 4};
    double rhs[] = {2, -1, 4};
    double lbs[] = {0.4, 0, 0, 0, 0};
    double ubs[] = {0.6, INF, INF, INF, INF};
    double c[] = {2, -1, -1, 3, 2};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);

    mu_assert("Presolver initialization failed", presolver != NULL);
    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

// afiro - just test that it runs (we implement this so we can have a similar
// C++ test later)
static char *test_01_presolver()
{
    double Ax[] = {
        -1.,   1.,    1.,    -1.06, 1.,    1.,    -1.,   1.4,   -1.,   -1.,   -1.,
        -1.,   1.,    1.,    -1.06, -1.06, -0.96, -0.86, 1.,    1.,    -1.,   1.,
        -1.,   1.,    -1.,   1.,    -1.,   -1.,   1.,    1.,    1.,    -0.43, 1.,
        1.,    -1.,   1.4,   -0.43, -0.43, -0.39, -0.37, 1.,    1.,    1.,    1.,
        1.,    -1.,   1.,    1.,    1.,    -1.,   1.,    -1.,   1.,    -1.,   1.,
        -1.,   2.364, 2.386, 2.408, 2.429, -1.,   2.191, 2.219, 2.249, 2.279, -1.,
        0.109, -1.,   0.109, 0.108, 0.108, 0.107, 0.301, -1.,   0.301, 0.313, 0.313,
        0.326, -1.,   1.,    1.,    1.,    1.};
    int Ai[] = {0,  1,  2,  0,  3,  0,  1,  12, 4,  5,  6,  7,  12, 13, 4,  5,  6,
                7,  14, 4,  8,  5,  9,  6,  10, 7,  11, 15, 16, 17, 18, 15, 19, 15,
                16, 28, 20, 21, 22, 23, 30, 20, 21, 22, 23, 28, 29, 31, 20, 24, 21,
                25, 22, 26, 23, 27, 8,  9,  10, 11, 18, 24, 25, 26, 27, 2,  15, 13,
                20, 21, 22, 23, 0,  17, 4,  5,  6,  7,  29, 3,  19, 14, 30};
    int Ap[] = {0,  3,  5,  6,  8,  14, 19, 21, 23, 25, 27, 31, 33, 34,
                36, 41, 48, 50, 52, 54, 56, 65, 67, 72, 74, 79, 81, 83};
    int nnz = 83;
    int n_rows = 27;
    int n_cols = 32;
    double lhs[] = {0.,   0.,   -INF, -INF, 0.,   0.,   -INF, -INF, -INF,
                    -INF, 0.,   0.,   -INF, -INF, 0.,   44.,  -INF, -INF,
                    -INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF};
    double rhs[] = {0., 0.,  80.,  0., 0., 0., 80., 0., 0., 0., 0., 0.,   500., 0.,
                    0., 44., 500., 0., 0., 0., 0.,  0., 0., 0., 0., 310., 300.};
    double lbs[] = {0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.,
                    0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0., 0.};
    double ubs[] = {INF, INF, INF, INF, INF, INF, INF, INF, INF, INF, INF,
                    INF, INF, INF, INF, INF, INF, INF, INF, INF, INF, INF,
                    INF, INF, INF, INF, INF, INF, INF, INF, INF, INF};
    double c[] = {0., -0.4,  0., 0., 0., 0.,   0.,    0., 0., 0., 0.,
                  0., -0.32, 0., 0., 0., -0.6, 0.,    0., 0., 0., 0.,
                  0., 0.,    0., 0., 0., 0.,   -0.48, 0., 0., 10.};

    Settings *stgs = default_settings();
    stgs->parallel_rows = false;
    stgs->parallel_cols = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("Presolver initialization failed", presolver != NULL);

    run_presolver(presolver);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* A column that is both empty (no entries in A) and fixed (lb == ub) must
   contribute c * x to the objective offset exactly once. Previously
   remove_variables_with_close_bounds fixed it and remove_empty_cols fixed it
   again, doubling its contribution (Netlib 80bau3b has 107 such columns). */
static char *test_02_presolver()
{
    // min -x0 - x1 + 7 x2  s.t.  x0 + 2 x1 <= 4,  3 x0 + x1 <= 6,
    //                             0 <= x0, x1 <= 10,  x2 = 3 (empty column)
    double Ax[] = {1, 2, 3, 1};
    int Ai[] = {0, 1, 0, 1};
    int Ap[] = {0, 2, 4};
    int nnz = 4;
    int n_rows = 2;
    int n_cols = 3;
    double lhs[] = {-INF, -INF};
    double rhs[] = {4, 6};
    double lbs[] = {0, 0, 3};
    double ubs[] = {10, 10, 3};
    double c[] = {-1, -1, 7};

    Settings *stgs = default_settings();
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("Presolver initialization failed", presolver != NULL);

    run_presolver(presolver);

    mu_assert("empty fixed column not removed", presolver->reduced_prob->n == 2);
    mu_assert("objective offset of empty fixed column counted more than once",
              fabs(presolver->reduced_prob->obj_offset - 21.0) < 1e-12);

    // the reduced problem's optimum is x = (1.6, 1.2); postsolve must put the
    // fixed column back at its bound
    double x[] = {1.6, 1.2};
    double y[] = {-0.4, -0.2};
    double z[] = {0, 0};
    postsolve(presolver, x, y, z);
    mu_assert("postsolved value of empty fixed column", presolver->sol->x[2] == 3.0);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

// An empty column with negative cost and no upper bound is unbounded.
static char *test_03_presolver()
{
    double Ax[] = {1};
    int Ai[] = {0};
    int Ap[] = {0, 1};
    int nnz = 1;
    int n_rows = 1;
    int n_cols = 2;
    double lhs[] = {1};
    double rhs[] = {INF};
    double lbs[] = {0, 0};
    double ubs[] = {10, INF};
    double c[] = {1, -1};

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("Presolver initialization failed", presolver != NULL);

    PresolveStatus status = run_presolver(presolver);
    mu_assert("Expected infeasible or unbounded status", status == UNBNDORINFEAS);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Columns with close bounds are fixed at an integral bound when there is one,
   else at the midpoint. */
static char *test_04_presolver()
{
    // min x0 + x1 + x2 + x3  s.t.  x0 + x1 + x2 + x3 <= 5
    double Ax[] = {1, 1, 1, 1};
    int Ai[] = {0, 1, 2, 3};
    int Ap[] = {0, 4};
    int nnz = 4;
    int n_rows = 1;
    int n_cols = 4;
    double lhs[] = {-INF};
    double rhs[] = {5};
    double lbs[] = {0, 1 - 1e-7, 0.3, 0};
    double ubs[] = {1e-7, 1, 0.3 + 5e-7, 10};
    double c[] = {1, 1, 1, 1};
    double mid = 0.5 * (0.3 + (0.3 + 5e-7));

    Settings *stgs = default_settings();
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("Presolver initialization failed", presolver != NULL);

    mu_assert("reduced", run_presolver(presolver) == REDUCED);
    mu_assert("offset of the three fixed columns",
              fabs(presolver->reduced_prob->obj_offset - (1 + mid)) < 1e-12);

    // x3 = 0 is optimal whether or not it survived the presolve
    double x[] = {0};
    double y[] = {0};
    double z[] = {1};
    postsolve(presolver, x, y, z);
    mu_assert("integral lower bound kept", presolver->sol->x[0] == 0.0);
    mu_assert("integral upper bound kept", presolver->sol->x[1] == 1.0);
    mu_assert("midpoint otherwise", presolver->sol->x[2] == mid);
    mu_assert("free column", presolver->sol->x[3] == 0.0);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* True when two presolved problems are identical. */
static bool same_presolved_problem(const ProblemData *a, const ProblemData *b)
{
    return a->m == b->m && a->n == b->n && a->nnz == b->nnz &&
           a->obj_offset == b->obj_offset &&
           memcmp(a->Ap, b->Ap, (a->m + 1) * sizeof(int)) == 0 &&
           memcmp(a->Ai, b->Ai, a->nnz * sizeof(int)) == 0 &&
           memcmp(a->Ax, b->Ax, a->nnz * sizeof(double)) == 0 &&
           memcmp(a->lhs, b->lhs, a->m * sizeof(double)) == 0 &&
           memcmp(a->rhs, b->rhs, a->m * sizeof(double)) == 0 &&
           memcmp(a->c, b->c, a->n * sizeof(double)) == 0 &&
           memcmp(a->lbs, b->lbs, a->n * sizeof(double)) == 0 &&
           memcmp(a->ubs, b->ubs, a->n * sizeof(double)) == 0;
}

/* Any thread setting, automatic, out of range or not, gives the same reduced
   problem. */
static char *test_05_presolver()
{
    /* x0 + x1 <= 4 three times over (two of them parallel copies), an
       equality and an inequality that keep the columns. */
    double Ax[] = {1, 1, 2, 2, 1, 1, 1, 1, -1, -1};
    int Ai[] = {0, 1, 0, 1, 2, 3, 1, 2, 0, 1};
    int Ap[] = {0, 2, 4, 6, 8, 10};
    int nnz = 10;
    int n_rows = 5;
    int n_cols = 4;
    double lhs[] = {-INF, -INF, 2, 1, -4};
    double rhs[] = {4, 10, 2, INF, INF};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {5, 5, 5, 5};
    double c[] = {1, 2, 3, 4};

    Settings *stgs = default_settings();
    mu_assert("automatic by default", stgs->n_threads == 0);
    Presolver *reference =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("reference presolver", reference != NULL);
    mu_assert("reference reduced", run_presolver(reference) == REDUCED);

    int counts[] = {1, 2, 3, -5, 1000};
    for (size_t t = 0; t < sizeof(counts) / sizeof(int); t++)
    {
        stgs->n_threads = counts[t];
        Presolver *presolver = new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs,
                                             rhs, lbs, ubs, c, stgs);
        mu_assert("presolver", presolver != NULL);
        mu_assert("reduced", run_presolver(presolver) == REDUCED);
        mu_assert("same reduced problem for every thread count",
                  same_presolved_problem(presolver->reduced_prob,
                                         reference->reduced_prob));
        free_presolver(presolver);
    }

    PS_FREE(stgs);
    free_presolver(reference);
    return 0;
}

/*  min x0 + x1 + x2  s.t.  1 <= x0 + x1 + x2 <= 10,  -2 <= x0 - x1 <= 2,
    x2 = 3,  0 <= x <= 5. The last row is a singleton with lhs = rhs; its tag
    is overwritten with R_TAG_CONE after initialisation, which is the state a
    cone row of dimension one has once cone rows flow through. The guarded
    explorers must leave the row and its column alone, and in a Debug build
    the singleton-row, row-tag and propagation invariants must accept it. The
    test does not reach the guards of column singletons, activities, empty
    rows and implied freeness; an API-level test with cone blocks follows. */
static char *test_06_presolver()
{
    double Ax[] = {1, 1, 1, 1, -1, 1};
    int Ai[] = {0, 1, 2, 0, 1, 2};
    int Ap[] = {0, 3, 5, 6};
    double lhs[] = {1, -2, 3};
    double rhs[] = {10, 2, 3};
    double lbs[] = {0, 0, 0};
    double ubs[] = {5, 5, 5};
    double c[] = {1, 1, 1};

    Settings *stgs = default_settings();
    stgs->verbose = false;
    stgs->lp_fold = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 3, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("Presolver initialization failed", presolver != NULL);

    Constraints *constraints = presolver->prob->constraints;
    RESET_TAG(constraints->row_tags[2], R_TAG_CONE);
    PresolveStatus status = run_presolver(presolver);

    mu_assert("cone row made the problem infeasible", status != INFEASIBLE);
    mu_assert("cone row deleted",
              !HAS_TAG(constraints->row_tags[2], R_TAG_INACTIVE));
    mu_assert("cone row column touched",
              !HAS_TAG(constraints->col_tags[2], C_TAG_INACTIVE));
    mu_assert("cone row missing from the reduced problem",
              presolver->reduced_prob->m == 3 && presolver->reduced_prob->n == 3);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* More rows or columns than an int can index are rejected. */
static char *test_07_presolver()
{
    double Ax[] = {1};
    int Ai[] = {0};
    int Ap[] = {0, 1};
    double lhs[] = {0};
    double rhs[] = {1};
    double lbs[] = {0};
    double ubs[] = {1};
    double c[] = {1};
    const size_t too_many = (size_t) INT_MAX + 1;

    Settings *stgs = default_settings();
    stgs->verbose = false;
    mu_assert("too many rows should be rejected",
              new_presolver(Ax, Ai, Ap, too_many, 1, 1, lhs, rhs, lbs, ubs, c,
                            stgs) == NULL);
    mu_assert("too many columns should be rejected",
              new_presolver(Ax, Ai, Ap, 1, too_many, 1, lhs, rhs, lbs, ubs, c,
                            stgs) == NULL);

    PS_FREE(stgs);
    return 0;
}

/* The same LP given with int row pointers and with 64-bit row pointers. The
   reduced problems agree, each returns its row pointers in the field its
   input used, and postsolve gives the same point (for the 64-bit one after
   the reduced problem is freed). */
static char *test_08_presolver()
{
    /* Three dense inequalities in x0, x1, x2, and x3 fixed by a singleton row. */
    double Ax[] = {1, 1, 1, 1, 1, -1, 2, 2, 1, -1, 1};
    int Ai[] = {0, 1, 2, 3, 0, 1, 2, 0, 1, 2, 3};
    int Ap[] = {0, 4, 7, 10, 11};
    int64_t Ap64[] = {0, 4, 7, 10, 11};
    double lhs[] = {-INF, -2, -INF, 1};
    double rhs[] = {5, INF, 3, 1};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {5, 5, 5, 5};
    double c[] = {-1, -2, -3, 1};

    Settings *stgs = default_settings();
    stgs->verbose = false;
    ProblemData problem = {.Ax = Ax,
                           .Ai = Ai,
                           .Ap = Ap,
                           .m = 4,
                           .n = 4,
                           .nnz = 11,
                           .lhs = lhs,
                           .rhs = rhs,
                           .c = c,
                           .lbs = lbs,
                           .ubs = ubs};
    Presolver *narrow = new_presolver_from_problem(&problem, stgs);
    problem.Ap = NULL;
    problem.Ap64 = Ap64;
    Presolver *wide = new_presolver_from_problem(&problem, stgs);
    mu_assert("presolvers", narrow != NULL && wide != NULL);
    mu_assert("reduced", run_presolver(narrow) == REDUCED);
    mu_assert("reduced with 64-bit row pointers", run_presolver(wide) == REDUCED);

    const ProblemData *a = narrow->reduced_prob;
    const ProblemData *b = wide->reduced_prob;
    mu_assert("int row pointers out", a->Ap != NULL && a->Ap64 == NULL);
    mu_assert("64-bit row pointers out", b->Ap == NULL && b->Ap64 != NULL);
    mu_assert("sizes", a->m > 0 && a->m == b->m && a->n == b->n && a->nnz == b->nnz);
    for (size_t i = 0; i <= a->m; ++i)
    {
        mu_assert("row pointers", (int64_t) a->Ap[i] == b->Ap64[i]);
    }
    mu_assert("entries", memcmp(a->Ai, b->Ai, a->nnz * sizeof(int)) == 0 &&
                             memcmp(a->Ax, b->Ax, a->nnz * sizeof(double)) == 0);

    double x[4] = {1, 2, 3, 4};
    double y[4] = {-1, 1, -2, 2};
    double z[4] = {-1, 1, -2, 2};
    free_presolver_reduced_problem(wide);
    mu_assert("released", wide->reduced_prob->Ap64 == NULL);
    mu_assert("postsolve", postsolve(narrow, x, y, z) && postsolve(wide, x, y, z));
    mu_assert("same point",
              memcmp(narrow->sol->x, wide->sol->x, 4 * sizeof(double)) == 0 &&
                  memcmp(narrow->sol->y, wide->sol->y, 4 * sizeof(double)) == 0 &&
                  memcmp(narrow->sol->z, wide->sol->z, 4 * sizeof(double)) == 0);
    free_presolver(narrow);
    free_presolver(wide);

    /* More than INT_MAX entries need the 64-bit row pointers. Nothing is
       read before the size is refused. */
    problem.Ap = Ap;
    problem.Ap64 = NULL;
    problem.nnz = (size_t) INT_MAX + 1;
    mu_assert("too many entries for int row pointers",
              new_presolver_from_problem(&problem, stgs) == NULL);
    problem.Ap = NULL;
    problem.nnz = 11;
    mu_assert("no row pointers", new_presolver_from_problem(&problem, stgs) == NULL);

    PS_FREE(stgs);
    return 0;
}

static const char *all_tests_presolver()
{
    mu_run_test(test_00_presolver, counter_presolver);
    mu_run_test(test_01_presolver, counter_presolver);
    mu_run_test(test_02_presolver, counter_presolver);
    mu_run_test(test_03_presolver, counter_presolver);
    mu_run_test(test_04_presolver, counter_presolver);
    mu_run_test(test_05_presolver, counter_presolver);
    mu_run_test(test_06_presolver, counter_presolver);
    mu_run_test(test_07_presolver, counter_presolver);
    mu_run_test(test_08_presolver, counter_presolver);
    return 0;
}

int test_presolver()
{
    const char *result = all_tests_presolver();
    if (result != 0)
    {
        printf("%s\n", result);
        printf("presolver: TEST FAILED!\n");
    }
    else
    {
        printf("presolver: ALL TESTS PASSED\n");
    }
    printf("presolver: Tests run: %d\n", counter_presolver);
    return result == 0;
}

#endif // TEST_PRESOLVER_H
