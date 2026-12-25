#ifndef TEST_SUBSTITUTION_H
#define TEST_SUBSTITUTION_H

#include "Constraints.h"
#include "DtonsEq_internal.h"
#include "Matrix.h"
#include "PSLP_API.h"
#include "Problem.h"
#include "RowEdits.h"
#include "State.h"
#include "Substitution.h"
#include "Tags.h"
#include "Workspace.h"
#include "glbopts.h"
#include "minunit.h"
#include "test_Constraints.h"

// Test 1: a round of two substitutions that updates AT in place
// Test 2: the same round through a rebuild of AT
// Test 3: composing a chain and a cycle, and a late substitution
// Test 4: composing a tree and a tail into a cycle

static int counter_substitution = 0;

/* Row i of A is exactly (cols, vals, len). */
static bool subst_row_is(const Constraints *constraints, int i, const int *cols,
                         const double *vals, int len)
{
    const Matrix *A = constraints->A;
    int64_t start = A->p[i].start;
    if (constraints->state->row_sizes[i] != len || row_range_length(A->p[i]) != len)
    {
        return false;
    }
    for (int q = 0; q < len; ++q)
    {
        if (A->i[start + q] != cols[q] || A->x[start + q] != vals[q])
        {
            return false;
        }
    }
    return true;
}

/* The round x1 = 1 - x0 (from r0) and x2 = 2 - 2 x0 (from r1) on
     r0:   x0 +   x1             = 1
     r1: 2 x0        + x2        = 2
     r2:   x0 +   x1 + x2 + x3  <= 5    becomes -2 x0 + x3 <= 2
     r3:          x1 + x2 + x3   = 4    becomes -3 x0 + x3 = 1 (fill-in)
     r4: 2 x0 + 2 x1      + x3  >= 1    becomes x3 >= -1 (x0 cancels)
   with the objective x0 + 2 x1 + 3 x2 + 4 x3. */
static char *substitution_case(double rebuild_frac)
{
    double Ax[] = {1, 1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 1};
    int Ai[] = {0, 1, 0, 2, 0, 1, 2, 3, 1, 2, 3, 0, 1, 3};
    int Ap[] = {0, 2, 4, 8, 11, 14};
    double lhs[] = {1, 2, -INF, 4, 1};
    double rhs[] = {1, 2, 5, 4, INF};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 2, 3, 4};
    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 5, 4, 14, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    const State *state = constraints->state;
    const Matrix *AT = constraints->AT;
    SubstRound *round = state->work->dton->round;
    constraints->row_edits.rebuild_frac = rebuild_frac;

    subst_round_init(round, state->work);
    mu_assert("reserve", subst_reserve(constraints, round, 2));
    mu_assert("x1 pushed", subst_push(round, 1, 0, 0, -1.0, 1.0) == 0);
    mu_assert("x2 pushed", subst_push(round, 2, 0, 1, -2.0, 2.0) == 1);
    mu_assert("columns indexed",
              round->subst_of_col[1] == 0 && round->subst_of_col[2] == 1);
    int old_index[2];
    mu_assert("nothing dropped", subst_compose(round, old_index) == 0);
    mu_assert("x0 is the target",
              subst_is_target(round, 0) && !subst_is_target(round, 3));

    /* the preview of a row leaves A alone */
    mu_assert("preview shift",
              subst_accumulate_row(round, constraints->A, 4) == 2.0);
    mu_assert("preview x0 cancelled", !subst_keeps_entry(&round->acc, 0) &&
                                          subst_keeps_entry(&round->acc, 3));
    mu_assert("A untouched", state->row_sizes[4] == 3);

    subst_apply(prob, round);
    mu_assert("executed path", constraints->row_edits.merge == (rebuild_frac > 0.0));

    /* rows */
    mu_assert("r0 and r1 dropped",
              HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE) &&
                  HAS_TAG(constraints->row_tags[1], R_TAG_INACTIVE));
    mu_assert("r2",
              subst_row_is(constraints, 2, (int[]) {0, 3}, (double[]) {-2, 1}, 2));
    mu_assert("r3",
              subst_row_is(constraints, 3, (int[]) {0, 3}, (double[]) {-3, 1}, 2));
    mu_assert("r4", subst_row_is(constraints, 4, (int[]) {3}, (double[]) {1}, 1));
    mu_assert("r2 sides", constraints->rhs[2] == 2.0);
    mu_assert("r3 sides", constraints->lhs[3] == 1.0 && constraints->rhs[3] == 1.0);
    mu_assert("r4 sides", constraints->lhs[4] == -1.0);
    mu_assert("r3 is a new doubleton equality",
              state->dton_rows->data[state->dton_rows->len - 1] == 3);
    mu_assert("r4 is a new singleton row",
              state->ston_rows->len == 1 && state->ston_rows->data[0] == 4);

    /* columns */
    mu_assert("nnz", constraints->A->nnz == 5 && AT->nnz == 5);
    mu_assert("x0 in AT", at_col_is(AT, 0, (int[]) {2, 3}, (double[]) {-2, -3}, 2));
    mu_assert("x3 in AT",
              at_col_is(AT, 3, (int[]) {2, 3, 4}, (double[]) {1, 1, 1}, 3));
    mu_assert("x1 and x2 inactive",
              HAS_TAG(constraints->col_tags[1], C_TAG_INACTIVE) &&
                  HAS_TAG(constraints->col_tags[2], C_TAG_INACTIVE));
    mu_assert("x0 size", state->col_sizes[0] == 2);

    /* objective */
    mu_assert("costs", prob->obj->c[0] == -7.0 && prob->obj->c[1] == 0.0 &&
                           prob->obj->c[2] == 0.0 && prob->obj->c[3] == 4.0);
    mu_assert("offset", prob->obj->offset == 8.0);

    /* the round is empty */
    mu_assert("no substitutions left", round->n_substs == 0);
    for (int j = 0; j < 4; ++j)
    {
        mu_assert("column maps reset",
                  round->subst_of_col[j] == -1 && !subst_is_target(round, j));
    }

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

static char *test_1_substitution()
{
    return substitution_case(1e9);
}

static char *test_2_substitution()
{
    return substitution_case(0.0);
}

/* The chain x1 -> x2 -> x3 and the cycle x4 -> x5 -> x4, whose substitution
   pushed last is dropped (not the one of the larger row r3). Then x0 is substituted
   late onto x6. Only the round is used: the rows of A are placeholders. */
static char *test_3_substitution()
{
    double Ax[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 2, 3, 3, 4, 5, 5, 6};
    int Ap[] = {0, 2, 4, 6, 9, 11};
    double lhs[] = {-INF, -INF, -INF, -INF, -INF};
    double rhs[] = {10, 10, 10, 10, 10};
    double lbs[] = {0, 0, 0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10, 10, 10};
    double c[] = {1, 1, 1, 1, 1, 1, 1};
    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 5, 7, 11, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Constraints *constraints = presolver->prob->constraints;
    const State *state = constraints->state;
    SubstRound *round = state->work->dton->round;
    const Substitution *substs;

    subst_round_init(round, state->work);
    mu_assert("reserve", subst_reserve(constraints, round, 5));
    subst_push(round, 1, 2, 0, 2.0, 1.0);  /* x1 = 1 + 2 x2 */
    subst_push(round, 4, 5, 3, 1.0, 0.0);  /* x4 = x5 */
    subst_push(round, 2, 3, 1, -1.0, 3.0); /* x2 = 3 - x3 */
    subst_push(round, 5, 4, 2, 1.0, 0.0);  /* x5 = x4, dropped */

    int old_index[4];
    mu_assert("one dropped", subst_compose(round, old_index) == 1);
    mu_assert("three kept", round->n_substs == 3 && round->n_composed == 3);
    mu_assert("renumbered in order",
              old_index[0] == 0 && old_index[1] == 1 && old_index[2] == 2);
    substs = round->substs;
    mu_assert("kept columns",
              substs[0].k == 1 && substs[1].k == 4 && substs[2].k == 2);
    mu_assert("columns indexed",
              round->subst_of_col[1] == 0 && round->subst_of_col[4] == 1 &&
                  round->subst_of_col[2] == 2 && round->subst_of_col[5] == -1);

    /* x1 = 1 + 2 (3 - x3) = 7 - 2 x3 */
    mu_assert("x1 composed", substs[0].target == 3 && substs[0].mult == -2.0 &&
                                 substs[0].shift == 7.0 && substs[0].row == 0);
    mu_assert("x2 kept", substs[2].target == 3 && substs[2].mult == -1.0 &&
                             substs[2].shift == 3.0);
    mu_assert("x4 onto the column of the dropped one",
              substs[1].target == 5 && substs[1].mult == 1.0);
    for (int j = 0; j < 7; ++j)
    {
        mu_assert("targets x3 and x5",
                  subst_is_target(round, j) == (j == 3 || j == 5));
    }

    /* x2 comes before x1, which was pushed onto it */
    mu_assert("order",
              round->order[0] == 2 && round->order[1] == 0 && round->order[2] == 1);

    mu_assert("late", subst_push_late(round, 0, 6, 4, 0.5, 0.0) == 3);
    mu_assert("late comes last", round->order[3] == 3 && round->n_substs == 4 &&
                                     round->n_composed == 3);
    mu_assert("x6 is a target now", subst_is_target(round, 6));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A tree, x1 -> x3 and x2 -> x3 -> x4, and a tail into a cycle,
   x5 -> x6 -> x7 -> x6: the walk from x5 reaches x7 last, so the substitution
   of x7 is dropped and x5 and x6 end at x7. Only the round is used: the rows
   of A are placeholders. */
static char *test_4_substitution()
{
    double Ax[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 2, 3, 3, 4, 4, 5, 6, 7};
    int Ap[] = {0, 2, 4, 6, 8, 10, 12};
    double lhs[] = {-INF, -INF, -INF, -INF, -INF, -INF};
    double rhs[] = {10, 10, 10, 10, 10, 10};
    double lbs[] = {0, 0, 0, 0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10, 10, 10, 10};
    double c[] = {1, 1, 1, 1, 1, 1, 1, 1};
    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 6, 8, 12, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Constraints *constraints = presolver->prob->constraints;
    const State *state = constraints->state;
    SubstRound *round = state->work->dton->round;

    subst_round_init(round, state->work);
    mu_assert("reserve", subst_reserve(constraints, round, 6));
    subst_push(round, 1, 3, 0, 2.0, 0.0);  /* x1 = 2 x3 */
    subst_push(round, 2, 3, 1, 3.0, 1.0);  /* x2 = 1 + 3 x3 */
    subst_push(round, 3, 4, 2, -1.0, 1.0); /* x3 = 1 - x4 */
    subst_push(round, 5, 6, 3, 2.0, 0.0);  /* x5 = 2 x6 */
    subst_push(round, 6, 7, 4, 3.0, 1.0);  /* x6 = 1 + 3 x7 */
    subst_push(round, 7, 6, 5, 1.0, 0.0);  /* x7 = x6, dropped */

    int old_index[6];
    mu_assert("one dropped", subst_compose(round, old_index) == 1);
    mu_assert("five kept", round->n_substs == 5 && round->n_composed == 5);
    for (int idx = 0; idx < 5; ++idx)
    {
        mu_assert("indices kept", old_index[idx] == idx);
    }
    mu_assert("x7 stays", round->subst_of_col[7] == -1);

    const Substitution *substs = round->substs;
    mu_assert("x1 = 2 - 2 x4", substs[0].target == 4 && substs[0].mult == -2.0 &&
                                   substs[0].shift == 2.0);
    mu_assert("x2 = 4 - 3 x4", substs[1].target == 4 && substs[1].mult == -3.0 &&
                                   substs[1].shift == 4.0);
    mu_assert("x3 kept", substs[2].target == 4 && substs[2].mult == -1.0);
    mu_assert("x5 = 2 + 6 x7", substs[3].target == 7 && substs[3].mult == 6.0 &&
                                   substs[3].shift == 2.0);
    mu_assert("x6 kept", substs[4].target == 7 && substs[4].mult == 3.0);
    for (int j = 0; j < 8; ++j)
    {
        mu_assert("targets x4 and x7",
                  subst_is_target(round, j) == (j == 4 || j == 7));
    }

    /* every substitution comes after the one it was pushed onto */
    int rank[5];
    for (int ii = 0; ii < 5; ++ii)
    {
        rank[round->order[ii]] = ii;
    }
    mu_assert("order", rank[2] < rank[0] && rank[2] < rank[1] && rank[4] < rank[3]);
    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

static const char *all_tests_substitution()
{
    mu_run_test(test_1_substitution, counter_substitution);
    mu_run_test(test_2_substitution, counter_substitution);
    mu_run_test(test_3_substitution, counter_substitution);
    mu_run_test(test_4_substitution, counter_substitution);
    return 0;
}

int test_substitution()
{
    const char *result = all_tests_substitution();
    if (result != 0)
    {
        printf("%s\n", result);
        printf("substitution: TEST FAILED!\n");
    }
    else
    {
        printf("substitution: ALL TESTS PASSED\n");
    }
    printf("substitution: Tests run: %d\n", counter_substitution);
    return result == 0;
}

#endif // TEST_SUBSTITUTION_H
