#ifndef TEST_DTON_H
#define TEST_DTON_H

#include "Debugger.h"
#include "DtonsEq_internal.h"
#include "PSLP_API.h"

#include "Activity.h"
#include "Binary_search.h"
#include "Constraints.h"
#include "Matrix.h"
#include "PSLP_sol.h"
#include "Postsolver.h"
#include "Problem.h"
#include "State.h"
#include "Workspace.h"
#include "debug_macros.h"
#include "kkt.h"
#include "minunit.h"
#include "u16Vec.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int counter_dton = 0;

/* The substitution of column k (must be claimed in the current round). */
static const Substitution *dton_subst(const DtonWorkspace *dton_work, int k)
{
    assert(dton_work->round->subst_of_col[k] >= 0);
    return dton_work->round->substs + dton_work->round->subst_of_col[k];
}

/* The claim of column k (must be claimed in the current round). */
static const DtonClaim *dton_claim_of(const DtonWorkspace *dton_work, int k)
{
    assert(dton_work->round->subst_of_col[k] >= 0);
    return dton_work->claims + dton_work->round->subst_of_col[k];
}

/* The place of column k's substitution in the order of the composed round. */
static int dton_rank(const DtonWorkspace *dton_work, int k)
{
    const SubstRound *round = dton_work->round;
    assert(round->subst_of_col[k] >= 0);
    int rank = 0;
    while (round->order[rank] != round->subst_of_col[k])
    {
        rank++;
    }
    return rank;
}

/* Workspace lifecycle: allocated with the presolver, sized by the problem, freed
 * with the presolver (run under ASAN in CI). */
static char *test_dton_workspace()
{
    // x0 + x1 = 1 (doubleton equality), x0 + x1 + x2 <= 4
    double Ax[] = {1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2};
    int Ap[] = {0, 2, 5};
    int nnz = 5;
    int n_rows = 2;
    int n_cols = 3;

    double lhs[] = {1, -INF};
    double rhs[] = {1, 4};
    double lbs[] = {0, 0, 0};
    double ubs[] = {10, 10, 10};
    double c[] = {1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Work *work = presolver->prob->constraints->state->work;
    mu_assert("dton workspace must be allocated", work->dton != NULL);
    mu_assert("workspace n_rows mismatch", work->dton->round->n_rows == n_rows);
    mu_assert("workspace n_cols mismatch", work->dton->round->n_cols == n_cols);

    run_presolver(presolver);
    mu_assert("dton workspace must be freed after presolve", work->dton == NULL);
    free_presolver(presolver);

    stgs->dton_eq = false;
    presolver =
        new_presolver(Ax, Ai, Ap, n_rows, n_cols, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    work = presolver->prob->constraints->state->work;
    mu_assert("dton workspace must not be allocated", work->dton == NULL);

    free_presolver(presolver);
    PS_FREE(stgs);
    dton_workspace_free(NULL); // must tolerate NULL
    return 0;
}

static char *test_dton_choose_subst()
{
    // equal column sizes: the larger coefficient, 1 on a tie
    double v12[] = {1.0, 2.0};
    double v21[] = {2.0, 1.0};
    double vhuge[] = {1e9, 1.0};
    double vtiny[] = {1e-9, 1.0};
    double v11[] = {1.0, -1.0};
    mu_assert("larger c1", dton_choose_subst(v12, 3, 3) == 1);
    mu_assert("larger c0", dton_choose_subst(v21, 3, 3) == 0);
    mu_assert("huge pivot substituted", dton_choose_subst(vhuge, 3, 3) == 0);
    mu_assert("tiny pivot avoided", dton_choose_subst(vtiny, 3, 3) == 1);
    mu_assert("equal magnitude and size: c1", dton_choose_subst(v11, 3, 3) == 1);
    mu_assert("singletons: c1", dton_choose_subst(v11, 1, 1) == 1);

    // different sizes: the sparser column, whatever the coefficients
    mu_assert("sparser c0 beats larger c1", dton_choose_subst(v12, 1, 5) == 0);
    mu_assert("sparser c0 by one", dton_choose_subst(v12, 2, 3) == 0);
    mu_assert("sparser c1 beats larger c0", dton_choose_subst(v21, 5, 1) == 1);
    mu_assert("sparser c1 by one", dton_choose_subst(v21, 3, 2) == 1);
    mu_assert("huge dense coefficient vetoes sparse c1",
              dton_choose_subst(vhuge, 5, 1) == 0);
    mu_assert("sparser c0, equal magnitude", dton_choose_subst(v11, 1, 5) == 0);
    mu_assert("sparser c1, equal magnitude", dton_choose_subst(v11, 5, 1) == 1);
    mu_assert("huge sparse pivot", dton_choose_subst(vhuge, 1, 5) == 0);

    // the pivot veto: a sparse coefficient below DTON_PIVOT_RATIO times the
    // dense one hands the elimination to the denser column
    double vtiny_neg[] = {-1e-9, 1.0};
    double vtiny_c1[] = {1.0, 1e-9};
    double vedge[] = {DTON_PIVOT_RATIO, 1.0};
    double vbelow[] = {0.999 * DTON_PIVOT_RATIO, 1.0};
    mu_assert("tiny sparse c0 vetoed", dton_choose_subst(vtiny, 1, 5) == 1);
    mu_assert("sign ignored", dton_choose_subst(vtiny_neg, 1, 5) == 1);
    mu_assert("tiny sparse c1 vetoed", dton_choose_subst(vtiny_c1, 5, 1) == 0);
    mu_assert("ratio exactly at the threshold: no veto",
              dton_choose_subst(vedge, 1, 5) == 0);
    mu_assert("ratio just below: veto", dton_choose_subst(vbelow, 1, 5) == 1);
    mu_assert("tiny dense coefficient: no veto",
              dton_choose_subst(vtiny, 5, 1) == 1);

    return 0;
}

/* Two doubleton rows choosing the same substituted column: the first
   claims it, the second is deferred (no orientation flip). */
static char *test_dton_claim_conflict()
{
    // r0: 3 x0 + x1 = 1, r1: 5 x0 + x2 = 2, r2: x1 + x2 <= 10 (pad)
    double Ax[] = {3, 1, 5, 1, 1, 1};
    int Ai[] = {0, 1, 0, 2, 1, 2};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, 2, -INF};
    double rhs[] = {1, 2, 10};
    double lbs[] = {0, 0, 0};
    double ubs[] = {10, 10, 10};
    double c[] = {1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 3, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    DtonWorkspace *dton_work = dton_workspace_new(3, 3);
    dton_workspace_init(dton_work, presolver->prob->constraints->state->work);
    iVec *dton_rows = presolver->prob->constraints->state->dton_rows;
    mu_assert("claim", dton_claim(presolver->prob, dton_work));

    mu_assert("one column claimed", dton_work->round->n_substs == 1);
    mu_assert("x0 claimed", dton_work->round->substs[0].k == 0);
    mu_assert("x0 owned by r0", dton_subst(dton_work, 0)->row == 0);
    mu_assert("record owner", dton_work->round->substs[0].row == 0);
    mu_assert("x0 stays into x1", dton_claim_of(dton_work, 0)->j == 1);
    mu_assert("record stay col", dton_work->claims[0].j == 1);
    mu_assert("direct mult", dton_subst(dton_work, 0)->mult == -1.0 / 3.0);
    mu_assert("direct shift", dton_subst(dton_work, 0)->shift == 1.0 / 3.0);
    mu_assert("loser deferred", dton_rows->len == 1 && dton_rows->data[0] == 1);

    dton_compose(dton_work);
    mu_assert("still one eliminated", dton_work->round->n_substs == 1);
    mu_assert("composed target", dton_subst(dton_work, 0)->target == 1);
    mu_assert("composed mult", dton_subst(dton_work, 0)->mult == -1.0 / 3.0);
    mu_assert("composed shift", dton_subst(dton_work, 0)->shift == 1.0 / 3.0);
    mu_assert("order", dton_rank(dton_work, 0) == 0);
    mu_assert("compose defers nothing here", dton_rows->len == 1);

    dton_workspace_free(dton_work);
    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Chain x0 -> x1 -> x2: r0 eliminates x0 into x1 (sparser column), r1
   eliminates x1 into x2 (larger coefficient); composition maps both onto
   the final survivor x2 with hand-computed maps and depths. */
static char *test_dton_chain_depth2()
{
    // r0: x0 + x1 = 1, r1: 2 x1 + x2 = 4, r2: x2 + x3 <= 10 (pad)
    double Ax[] = {1, 1, 2, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 2, 3};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, 4, -INF};
    double rhs[] = {1, 4, 10};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    DtonWorkspace *dton_work = dton_workspace_new(3, 4);
    dton_workspace_init(dton_work, presolver->prob->constraints->state->work);
    iVec *dton_rows = presolver->prob->constraints->state->dton_rows;
    mu_assert("claim", dton_claim(presolver->prob, dton_work));

    mu_assert("two columns claimed", dton_work->round->n_substs == 2);
    mu_assert("no deferrals", dton_rows->len == 0);
    mu_assert("x0 -> x1", dton_claim_of(dton_work, 0)->j == 1);
    mu_assert("x1 -> x2", dton_claim_of(dton_work, 1)->j == 2);

    dton_compose(dton_work);

    // x1 = -0.5 x2 + 2, depth 0
    mu_assert("x1 target", dton_subst(dton_work, 1)->target == 2);
    mu_assert("x1 mult", dton_subst(dton_work, 1)->mult == -0.5);
    mu_assert("x1 shift", dton_subst(dton_work, 1)->shift == 2.0);
    mu_assert("x1 comes first", dton_rank(dton_work, 1) == 0);

    // x0 = -x1 + 1 = 0.5 x2 - 1, depth 1
    mu_assert("x0 target", dton_subst(dton_work, 0)->target == 2);
    mu_assert("x0 mult", dton_subst(dton_work, 0)->mult == 0.5);
    mu_assert("x0 shift", dton_subst(dton_work, 0)->shift == -1.0);
    mu_assert("x0 comes after its target x1", dton_rank(dton_work, 0) == 1);

    mu_assert("both survive composition", dton_work->round->n_substs == 2);
    mu_assert("compose defers nothing", dton_rows->len == 0);

    dton_workspace_free(dton_work);
    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A 2-cycle x0 -> x1 -> x0: the walk from x0 reaches the claim of x1 (by
   r1) last, so that one is dropped and the remaining link composes onto the
   now-surviving x1. The round leaves r1 as a singleton row. */
static char *test_dton_cycle_break()
{
    // r0: 2 x0 + x1 = 0 (claims x0), r1: x0 + 2 x1 = 0 (claims x1)
    double Ax[] = {2, 1, 1, 2};
    int Ai[] = {0, 1, 0, 1};
    int Ap[] = {0, 2, 4};
    double lhs[] = {0, 0};
    double rhs[] = {0, 0};
    double lbs[] = {0, 0};
    double ubs[] = {10, 10};
    double c[] = {1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 2, 2, 4, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    DtonWorkspace *dton_work = dton_workspace_new(2, 2);
    dton_workspace_init(dton_work, presolver->prob->constraints->state->work);
    iVec *dton_rows = presolver->prob->constraints->state->dton_rows;
    mu_assert("claim", dton_claim(presolver->prob, dton_work));

    mu_assert("both columns claimed", dton_work->round->n_substs == 2);
    mu_assert("cycle x0 -> x1", dton_claim_of(dton_work, 0)->j == 1);
    mu_assert("cycle x1 -> x0", dton_claim_of(dton_work, 1)->j == 0);
    mu_assert("no claim deferrals", dton_rows->len == 0);

    dton_compose(dton_work);

    mu_assert("one column survives the break", dton_work->round->n_substs == 1);
    mu_assert("x0 stays eliminated", dton_work->round->substs[0].k == 0);
    mu_assert("x1 un-eliminated", dton_work->round->subst_of_col[1] < 0);
    mu_assert("x0 composes onto x1", dton_subst(dton_work, 0)->target == 1);
    mu_assert("x0 mult", dton_subst(dton_work, 0)->mult == -0.5);
    mu_assert("x0 shift", dton_subst(dton_work, 0)->shift == 0.0);
    mu_assert("order", dton_rank(dton_work, 0) == 0);

    /* the rest of the round: r1 = x0 + 2 x1 becomes 1.5 x1 = 0 */
    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    const State *state = constraints->state;
    const Matrix *A = constraints->A;
    dton_cascade(prob, dton_work);
    mu_assert("bounds", dton_transfer_bounds(prob, dton_work) == UNCHANGED);
    mu_assert("records", dton_record(prob, dton_work) == UNCHANGED);
    subst_apply(prob, dton_work->round);
    mu_assert("r0 left", HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE));
    mu_assert("r1 is a singleton row", state->row_sizes[1] == 1 &&
                                           A->i[A->p[1].start] == 1 &&
                                           A->x[A->p[1].start] == 1.5);
    mu_assert("r1 on the singleton worklist",
              state->ston_rows->len == 1 && state->ston_rows->data[0] == 1);
    mu_assert("no doubleton row left", dton_rows->len == 0);

    dton_workspace_free(dton_work);
    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A doubleton with unequal coefficients is eliminated through its large
   coefficient: x0 = (1 - x1) / 1e3, never x1 = 1 - 1e3 x0. */
static char *test_dton_pivot_large()
{
    // 1e3 x0 + x1 = 1
    double Ax[] = {1e3, 1};
    int Ai[] = {0, 1};
    int Ap[] = {0, 2};
    double lhs[] = {1};
    double rhs[] = {1};
    double lbs[] = {0, 0};
    double ubs[] = {10, 10};
    double c[] = {1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 1, 2, 2, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    DtonWorkspace *dton_work = dton_workspace_new(1, 2);
    dton_workspace_init(dton_work, presolver->prob->constraints->state->work);
    iVec *dton_rows = presolver->prob->constraints->state->dton_rows;
    mu_assert("claim", dton_claim(presolver->prob, dton_work));

    mu_assert("one claim", dton_work->round->n_substs == 1 && dton_rows->len == 0);
    mu_assert("x0 substituted", dton_subst(dton_work, 0)->k == 0 &&
                                    dton_claim_of(dton_work, 0)->j == 1);
    mu_assert("multiplier -1e-3", dton_subst(dton_work, 0)->mult == -1e-3);

    dton_workspace_free(dton_work);
    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A doubleton whose coefficients differ by more than 1 / DTON_REJECT_RATIO is
   not eliminated: the row and both columns stay, and the row stays on the
   worklist. */
static char *test_dton_reject_ratio()
{
    // the choice: -1 below the ratio, whichever entry is the small one
    double vhuge[] = {1e9, 1.0};
    double vtiny[] = {-1.0, 1e-9};
    double vbelow[] = {0.999 * DTON_REJECT_RATIO, 1.0};
    double vabove[] = {1.001 * DTON_REJECT_RATIO, 1.0};
    mu_assert("huge c0 rejected",
              dton_choose_subst_qp(vhuge, 3, 3, false, false, false, false) == -1);
    mu_assert("tiny c1 rejected",
              dton_choose_subst_qp(vtiny, 3, 3, false, false, false, false) == -1);
    mu_assert("ratio just below: rejected",
              dton_choose_subst_qp(vbelow, 3, 3, false, false, false, false) == -1);
    mu_assert("ratio just above: eliminated through the large coefficient",
              dton_choose_subst_qp(vabove, 3, 3, false, false, false, false) == 1);

    // r0: 1e9 x0 + x1 = 1
    // r1: x0 + x1 + x2 <= 10 (pad so no column is a singleton)
    double Ax[] = {1e9, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2};
    int Ap[] = {0, 2, 5};
    double lhs[] = {1, -INF};
    double rhs[] = {1, 10};
    double lbs[] = {0, 0, 0};
    double ubs[] = {10, 10, 10};
    double c[] = {1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 2, 3, 5, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    const State *state = constraints->state;

    PresolveStatus status = remove_dton_eq_rows(prob);
    mu_assert("returns UNCHANGED", status == UNCHANGED);

    mu_assert("row stays", !HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE) &&
                               state->row_sizes[0] == 2);
    mu_assert("columns stay",
              !HAS_TAG(constraints->col_tags[0] | constraints->col_tags[1],
                       C_TAG_INACTIVE) &&
                  state->col_sizes[0] == 2 && state->col_sizes[1] == 2);
    mu_assert("bounds untouched",
              constraints->bounds[0].lb == 0 && constraints->bounds[0].ub == 10 &&
                  constraints->bounds[1].lb == 0 && constraints->bounds[1].ub == 10);
    mu_assert("matrix untouched", constraints->A->nnz == 5);
    mu_assert("row stays on the worklist",
              state->dton_rows->len == 1 && state->dton_rows->data[0] == 0);

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Simplest full round: one doubleton whose substituted column appears in
   no other row. Bounds transfer onto the stay column, the owner row and
   the substituted column deactivate, the objective folds, and the stay
   column's size transition lands in ston_cols. */
static char *test_dton_eliminate_isolated()
{
    // r0: 2 x0 + x1 = 2 with x0 in [0.4, 0.6]  =>  x1 in [0.8, 1.2]
    // r1: x1 + x2 <= 10 (pad so x1 is not a singleton)
    double Ax[] = {2, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2};
    int Ap[] = {0, 2, 4};
    double lhs[] = {2, -INF};
    double rhs[] = {2, 10};
    double lbs[] = {0.4, 0, 0};
    double ubs[] = {0.6, 10, 10};
    double c[] = {1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 2, 3, 4, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;

    PresolveStatus status = remove_dton_eq_rows(prob);
    mu_assert("returns UNCHANGED", status == UNCHANGED);

    // bounds moved onto the stay column, its own bounds untouched
    mu_assert("stay lb tightened", constraints->bounds[1].lb == 0.8);
    mu_assert("stay ub tightened", constraints->bounds[1].ub == 1.2);
    mu_assert("subst bounds untouched",
              constraints->bounds[0].lb == 0.4 && constraints->bounds[0].ub == 0.6);

    // owner row and substituted column are gone
    mu_assert("owner row inactive",
              HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE));
    mu_assert("subst col inactive",
              HAS_TAG(constraints->col_tags[0], C_TAG_INACTIVE));
    mu_assert("nnz drops by the owner row", constraints->A->nnz == 2);
    mu_assert("row size inactive",
              constraints->state->row_sizes[0] == SIZE_INACTIVE_ROW);
    mu_assert("col size inactive",
              constraints->state->col_sizes[0] == SIZE_INACTIVE_COL);

    // objective: x0 = (2 - x1)/2 => c.x = 0.5 x1 + x2 + ... + 1
    mu_assert("obj stay coeff", prob->obj->c[1] == 0.5);
    mu_assert("obj subst zeroed", prob->obj->c[0] == 0.0);
    mu_assert("obj offset", prob->obj->offset == 1.0);

    // the stay column shrank 2 -> 1: singleton-column worklist
    mu_assert("stay col size", constraints->state->col_sizes[1] == 1);
    mu_assert("stay col pushed to ston_cols",
              iVec_contains(constraints->state->ston_cols, 1));

    mu_assert("worklist empty", constraints->state->dton_rows->len == 0);

    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Substitution into other rows: fill-in in one row, an in-place merge
   that turns another row into a new doubleton candidate, side shifts
   respecting infinite sides, and a second round that consumes the new
   candidate. Hand-computed end state. */
static char *test_dton_apply_substitution()
{
    // r0: 2 x0 + x1 = 4          (round 1 eliminates x0 = 2 - 0.5 x1)
    // r1: 3 x0 + x2 + x3 <= 6    (fill-in of x1; rhs shifts by 6)
    // r2: 2 x0 + 3 x1 + 4 x4 = 9 (merge: becomes 2 x1 + 4 x4 = 5, a new
    //                             doubleton; round 2 eliminates x4)
    // r3: x1 + x3 <= 10          (untouched)
    double Ax[] = {2, 1, 3, 1, 1, 2, 3, 4, 1, 1};
    int Ai[] = {0, 1, 0, 2, 3, 0, 1, 4, 1, 3};
    int Ap[] = {0, 2, 5, 8, 10};
    double lhs[] = {4, -INF, 9, -INF};
    double rhs[] = {4, 6, 9, 10};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10};
    double c[] = {1, 1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 4, 5, 10, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    remove_dton_eq_rows(prob);

    // rows r0 and r2 eliminated, columns x0 and x4 eliminated
    mu_assert("r0 inactive", HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE));
    mu_assert("r2 inactive", HAS_TAG(constraints->row_tags[2], R_TAG_INACTIVE));
    mu_assert("x0 inactive", HAS_TAG(constraints->col_tags[0], C_TAG_INACTIVE));
    mu_assert("x4 inactive", HAS_TAG(constraints->col_tags[4], C_TAG_INACTIVE));
    mu_assert("final nnz", A->nnz == 5);

    // r1 = -1.5 x1 + x2 + x3 <= 0 (fill-in at the front, sorted)
    mu_assert("r1 length", constraints->state->row_sizes[1] == 3);
    mu_assert("r1 cols", A->i[A->p[1].start] == 1 && A->i[A->p[1].start + 1] == 2 &&
                             A->i[A->p[1].start + 2] == 3);
    mu_assert("r1 vals", A->x[A->p[1].start] == -1.5 &&
                             A->x[A->p[1].start + 1] == 1.0 &&
                             A->x[A->p[1].start + 2] == 1.0);
    mu_assert("r1 rhs shifted", constraints->rhs[1] == 0.0);
    mu_assert("r1 lhs stays -inf", constraints->lhs[1] == -INF);

    // r3 untouched
    mu_assert("r3 length", constraints->state->row_sizes[3] == 2);
    mu_assert("r3 rhs", constraints->rhs[3] == 10.0);

    // bounds chained across the two rounds: round 1 gives x1 <= 4, round
    // 2 tightens x1 <= 2.5 from x4's bounds through 2 x1 + 4 x4 = 5
    mu_assert("x1 lb", constraints->bounds[1].lb == 0.0);
    mu_assert("x1 ub", constraints->bounds[1].ub == 2.5);

    // objective: c[x1] = 1 - 0.5 - 0.5 = 0, offset = 2 + 1.25 = 3.25
    mu_assert("obj x1", prob->obj->c[1] == 0.0);
    mu_assert("obj x0 zeroed", prob->obj->c[0] == 0.0);
    mu_assert("obj x4 zeroed", prob->obj->c[4] == 0.0);
    mu_assert("obj offset", prob->obj->offset == 3.25);

    // col sizes against the rebuilt AT
    mu_assert("x1 size", constraints->state->col_sizes[1] == 2);
    mu_assert("x2 size", constraints->state->col_sizes[2] == 1);
    mu_assert("x3 size", constraints->state->col_sizes[3] == 2);

    mu_assert("worklist empty", constraints->state->dton_rows->len == 0);

    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Cancellation policy: a substituted contribution that cancels an
   existing entry to (near) zero drops the entry, while a tiny coefficient
   the substitution never touched is kept verbatim. */
static char *test_dton_cancellation()
{
    // r0: x0 + 2 x1 = 0          (eliminates x1 = -0.5 x0: x0 and x1 both
    //                             sit in three rows, the coefficient decides)
    // r1: 0.5 x0 + x1 + x2 <= 5  (x0 entry cancels: 0.5 - 0.5 = 0 -> dropped)
    // r2: x1 + 1e-12 x3 + x4 <= 7 (tiny untouched x3 entry must survive)
    // r3: x0 + x4 <= 10          (gives x0 its third row; untouched)
    double Ax[] = {1, 2, 0.5, 1, 1, 1, 1e-12, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2, 1, 3, 4, 0, 4};
    int Ap[] = {0, 2, 5, 8, 10};
    double lhs[] = {0, -INF, -INF, -INF};
    double rhs[] = {0, 5, 7, 10};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10};
    double c[] = {0, 0, 0, 0, 0};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 4, 5, 10, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;

    remove_dton_eq_rows(prob);

    mu_assert("x1 inactive", HAS_TAG(constraints->col_tags[1], C_TAG_INACTIVE));
    mu_assert("r0 inactive", HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE));

    // r1 collapsed to the single x2 entry and joined the singleton rows
    mu_assert("r1 shrank to 1", constraints->state->row_sizes[1] == 1);
    mu_assert("r1 keeps x2 only", A->i[A->p[1].start] == 2);
    mu_assert("r1 rhs unshifted", constraints->rhs[1] == 5.0);
    mu_assert("r1 in ston_rows", iVec_contains(constraints->state->ston_rows, 1));

    // r2: x1 mapped onto x0 (fill -0.5), the tiny untouched x3 entry stays
    mu_assert("r2 length", constraints->state->row_sizes[2] == 3);
    mu_assert("r2 cols", A->i[A->p[2].start] == 0 && A->i[A->p[2].start + 1] == 3 &&
                             A->i[A->p[2].start + 2] == 4);
    mu_assert("r2 fill value", A->x[A->p[2].start] == -0.5);
    mu_assert("r2 tiny entry kept", A->x[A->p[2].start + 1] == 1e-12);

    mu_assert("final nnz", A->nnz == 6);

    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* The two cost terms of a doubleton equality cancel on the row, and the
   residue of the floating-point update must be snapped to zero.
       min 0.7 x0 - 0.07 x1 + x2 + x3
       10 x0 - x1 = 0,  x0 + x2 >= 1,  x1 + x3 >= 0
   x0 and x1 free, x2 and x3 nonnegative. The objective equals x2 + x3 on
   the feasible set and the optimal value is 0. Substituting x0 = 0.1 x1
   leaves c1 = -1.4e-17, which the dual fix used to read as a descent
   direction of the free x1 and return UNBNDORINFEAS. */
static char *test_dton_cost_cancellation()
{
    double Ax[] = {10, -1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 2, 1, 3};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {0, 1, 0};
    double rhs[] = {0, INF, INF};
    double lbs[] = {-INF, -INF, 0, 0};
    double ubs[] = {INF, INF, INF, INF};
    double c[] = {0.7, -0.07, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    remove_dton_eq_rows(prob);
    mu_assert("x0 inactive",
              HAS_TAG(prob->constraints->col_tags[0], C_TAG_INACTIVE));
    mu_assert("c1 snapped to zero", prob->obj->c[1] == 0.0);

    free_presolver(presolver);
    PS_FREE(stgs);

    stgs = default_settings();
    presolver = new_presolver(Ax, Ai, Ap, 3, 4, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    PresolveStatus status = run_presolver(presolver);
    mu_assert("bounded LP declared unbounded or infeasible", status == REDUCED);

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A chain that eliminates the entire matrix: three doubletons claim
   x0 -> x1, x2 -> x1,
   x3 -> x2, every row is an owner row, and the survivor column x1 ends
   empty. */
static char *test_dton_chain_empties_matrix()
{
    // r0: x0 + x1 = 1, r1: x1 + x2 = 1, r2: x2 + x3 = 1
    double Ax[] = {1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 2, 3};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, 1, 1};
    double rhs[] = {1, 1, 1};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {1, 1, 1, 1};
    double c[] = {1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;

    remove_dton_eq_rows(prob);

    mu_assert("matrix fully eliminated", constraints->A->nnz == 0);
    for (int r = 0; r < 3; ++r)
    {
        mu_assert("all rows inactive",
                  HAS_TAG(constraints->row_tags[r], R_TAG_INACTIVE));
    }
    mu_assert("x0 inactive", HAS_TAG(constraints->col_tags[0], C_TAG_INACTIVE));
    mu_assert("x2 inactive", HAS_TAG(constraints->col_tags[2], C_TAG_INACTIVE));
    mu_assert("x3 inactive", HAS_TAG(constraints->col_tags[3], C_TAG_INACTIVE));
    mu_assert("survivor active", !HAS_TAG(constraints->col_tags[1], C_TAG_INACTIVE));
    mu_assert("survivor empty", constraints->state->col_sizes[1] == 0);
    mu_assert("survivor in empty_cols",
              iVec_contains(constraints->state->empty_cols, 1));

    // x0 = 1 - x1, x2 = 1 - x1, x3 = x1: objective folds to 2 + 0 * x1
    mu_assert("obj survivor", prob->obj->c[1] == 0.0);
    mu_assert("obj offset", prob->obj->offset == 2.0);

    mu_assert("worklist empty", constraints->state->dton_rows->len == 0);

    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Within-round chain: bound transfer must run deepest link first and
   read the intermediate column's bounds LIVE. r0: x0 + x1 = 1 claims
   x0 -> x1 (sparser column); r1: 2 x1 + x2 = 4 claims x1 -> x2 (larger
   coefficient; the r2 pad keeps x2 non-singleton). Depth-descending
   transfer: x0 in [0,1] gives x1 in [0,1], and the UPDATED x1 bounds give
   x2 = 4 - 2 x1 in [2, 4]. A stale snapshot of x1's claim-time bounds
   [-5,5] would give [-6, 14] instead. */
static char *test_dton_chain_bounds_live()
{
    double Ax[] = {1, 1, 2, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 2, 3};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, 4, -INF};
    double rhs[] = {1, 4, 10};
    double lbs[] = {0, -5, -5, 0};
    double ubs[] = {1, 5, 5, 10};
    double c[] = {0, 0, 0, 0};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;

    remove_dton_eq_rows(prob);

    // intermediate column x1 tightened by the deeper link (deactivation
    // does not reset bounds)
    mu_assert("x1 lb", constraints->bounds[1].lb == 0.0);
    mu_assert("x1 ub", constraints->bounds[1].ub == 1.0);

    // survivor x2 tightened from x1's LIVE bounds
    mu_assert("x2 lb", constraints->bounds[2].lb == 2.0);
    mu_assert("x2 ub", constraints->bounds[2].ub == 4.0);

    mu_assert("x0 inactive", HAS_TAG(constraints->col_tags[0], C_TAG_INACTIVE));
    mu_assert("x1 inactive", HAS_TAG(constraints->col_tags[1], C_TAG_INACTIVE));

    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Tag-liveness variant: x1 starts with an INFINITE lower bound. The
   deeper link's update_lb(x1, 0) clears C_TAG_LB_INF; the shallower
   link's x2 upper-bound update happens only if it reads x1's tag LIVE
   (a stale claim-time snapshot tag would skip the branch entirely). */
static char *test_dton_chain_bounds_live_tags()
{
    double Ax[] = {1, 1, 2, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 2, 3};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, 4, -INF};
    double rhs[] = {1, 4, 10};
    double lbs[] = {0, -INF, -5, 0};
    double ubs[] = {1, 5, 5, 10};
    double c[] = {0, 0, 0, 0};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;

    remove_dton_eq_rows(prob);

    // deeper link: x1 gets lb 0 (clearing its inf tag) and ub 1
    mu_assert("x1 lb set", constraints->bounds[1].lb == 0.0);
    mu_assert("x1 ub", constraints->bounds[1].ub == 1.0);

    // shallower link must see the now-finite x1 lb: x2 ub = 4 - 2 * 0
    mu_assert("x2 ub from live tag", constraints->bounds[2].ub == 4.0);
    mu_assert("x2 lb", constraints->bounds[2].lb == 2.0);

    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* ------------------------------------------------------------------------
   Postsolve checks. The records are linear maps, so they are tested on a
   reduced point that satisfies reduced stationarity (z_red = c_red - A_red' y_red
   for arbitrary x_red, y_red): the postsolved point must satisfy stationarity
   on the original exactly and the removed equality rows must hold exactly.
   Optimality on real instances is covered by the map_checker sweep.
   ------------------------------------------------------------------------ */
#define DTON_POSTSOLVE_TOL 1e-9

static double dton_dual_residual(const double *Ax, const int *Ai, const int *Ap,
                                 int m, int n, const double *c, const double *y,
                                 const double *z)
{
    double *r = (double *) calloc((size_t) n, sizeof(double));
    for (int j = 0; j < n; ++j)
    {
        r[j] = c[j] - z[j];
    }
    for (int i = 0; i < m; ++i)
    {
        for (int p = Ap[i]; p < Ap[i + 1]; ++p)
        {
            r[Ai[p]] -= Ax[p] * y[i];
        }
    }
    double mx = 0.0;
    for (int j = 0; j < n; ++j)
    {
        mx = fmax(mx, fabs(r[j]));
    }
    free(r);
    return mx;
}

/* max |a_i x - rhs_i| over the equality rows that the presolve removed */
static double dton_removed_eq_residual(const double *Ax, const int *Ai,
                                       const int *Ap, int m, const double *lhs,
                                       const double *rhs, const int *rows_map,
                                       const double *x)
{
    double mx = 0.0;
    for (int i = 0; i < m; ++i)
    {
        if (rows_map[i] != -1 || lhs[i] != rhs[i])
        {
            continue;
        }
        double act = 0.0;
        for (int p = Ap[i]; p < Ap[i + 1]; ++p)
        {
            act += Ax[p] * x[Ai[p]];
        }
        mx = fmax(mx, fabs(act - rhs[i]));
    }
    return mx;
}

static void dton_stationary_reduced_point(const ProblemData *red, double *x,
                                          double *y, double *z)
{
    for (size_t j = 0; j < red->n; ++j)
    {
        x[j] = 0.3 * (double) (j + 1);
        z[j] = red->c[j];
    }
    for (size_t i = 0; i < red->m; ++i)
    {
        y[i] = ((i % 2 == 0) ? 0.7 : -0.4) * (double) (i + 1);
        for (int p = red->Ap[i]; p < red->Ap[i + 1]; ++p)
        {
            z[red->Ai[p]] -= red->Ax[p] * y[i];
        }
    }
}

/* Presolves (all other explorers as set by 'all_explorers'), postsolves a
   stationary reduced point and checks the original point: the dual must stay
   stationary and every removed equality row must hold. Returns 0 or the
   failing check. */
static char *dton_check_postsolve(double *Ax, int *Ai, int *Ap, int m, int n,
                                  int nnz, double *lhs, double *rhs, double *lbs,
                                  double *ubs, double *c, bool all_explorers,
                                  double rebuild_frac)
{
    Settings *stgs = default_settings(); // the presolver keeps a pointer to it
    if (all_explorers)
    {
        set_settings_true(stgs);
        stgs->parallel_cols = false;
    }
    else
    {
        set_settings_false(stgs);
        stgs->dton_eq = true;
    }
    stgs->verbose = false;
    Presolver *ps =
        new_presolver(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c, stgs);
    if (ps == NULL)
    {
        return "presolver allocation failed";
    }
    // steer the transpose update: 1e9 never rebuilds (merge path), 0.0
    // always rebuilds (fallback path)
    ps->prob->constraints->row_edits.rebuild_frac = rebuild_frac;
    if (run_presolver(ps) != REDUCED)
    {
        return "presolve must reduce and stay feasible";
    }

    // the test must have exercised the elimination
    const ProblemData *red = ps->reduced_prob;
    const u16Vec *types = ps->prob->constraints->state->postsolve_info->type;
    int n_dton = 0;
    for (size_t t = 0; t < types->len; ++t)
    {
        n_dton += (types->data[t] == SUB_COL_DTON);
    }
    if (n_dton == 0)
    {
        return "no SUB_COL_DTON record emitted";
    }

    double *x = (double *) calloc(red->n + 1, sizeof(double));
    double *y = (double *) calloc(red->m + 1, sizeof(double));
    double *z = (double *) calloc(red->n + 1, sizeof(double));
    dton_stationary_reduced_point(red, x, y, z);

    char *msg = 0;
    postsolve(ps, x, y, z);
    const Solution *sol = ps->sol;
    const int *rows_map = ps->prob->constraints->state->work->mappings->rows;
    if (dton_dual_residual(Ax, Ai, Ap, m, n, c, sol->y, sol->z) > DTON_POSTSOLVE_TOL)
    {
        msg = "postsolve breaks stationarity on the original";
    }
    else if (dton_removed_eq_residual(Ax, Ai, Ap, m, lhs, rhs, rows_map, sol->x) >
             DTON_POSTSOLVE_TOL)
    {
        msg = "postsolve violates a removed equality row";
    }

    free(x);
    free(y);
    free(z);
    free_presolver(ps);
    PS_FREE(stgs);
    return msg;
}

/* Single link, no chain: x0 = 2 - 0.5 x1 substituted into two rows. */
static char *test_dton_postsolve_single_link()
{
    // r0: 2 x0 + x1 = 4, r1: x0 + x1 + x2 <= 10, r2: 3 x0 + x2 + x3 >= 1
    double Ax[] = {2, 1, 1, 1, 1, 3, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2, 0, 2, 3};
    int Ap[] = {0, 2, 5, 8};
    double lhs[] = {4, -INF, 1};
    double rhs[] = {4, 10, INF};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 2, 3, 4};
    return dton_check_postsolve(Ax, Ai, Ap, 3, 4, 8, lhs, rhs, lbs, ubs, c, false,
                                1e9);
}

/* Depth-2 chain x0 -> x1 -> x2 with both eliminated columns in a kept row,
   so the owner-row multipliers need the deeper owner row and the kept row.
   r3 gives x2 the size of x1, so r1's coefficient 2 eliminates x1. */
static char *test_dton_postsolve_chain()
{
    // r0: x0 + x1 = 1, r1: 2 x1 + x2 = 4, r2: 2 x0 + x1 + x2 + x3 <= 10,
    // r3: x2 + x3 <= 10
    double Ax[] = {1, 1, 2, 1, 2, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 0, 1, 2, 3, 2, 3};
    int Ap[] = {0, 2, 4, 8, 10};
    double lhs[] = {1, 4, -INF, -INF};
    double rhs[] = {1, 4, 10, 10};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 2, 3, 4};
    return dton_check_postsolve(Ax, Ai, Ap, 4, 4, 10, lhs, rhs, lbs, ubs, c, false,
                                1e9);
}

/* Tree: x0 -> x2 and x1 -> x2 (two heads), x2 -> x3; the column of x2 holds
   two owner rows of the same round. r4 and r5 give x3 the size of x2, so
   r2's coefficient 2 eliminates x2. */
static char *test_dton_postsolve_tree()
{
    // r0: x0 + x2 = 1, r1: x1 + x2 = 1, r2: 2 x2 + x3 = 4,
    // r3: x0 + 2 x1 + 3 x2 + x3 <= 10, r4: x3 + x4 <= 10, r5: x3 + x5 <= 10
    double Ax[] = {1, 1, 1, 1, 2, 1, 1, 2, 3, 1, 1, 1, 1, 1};
    int Ai[] = {0, 2, 1, 2, 2, 3, 0, 1, 2, 3, 3, 4, 3, 5};
    int Ap[] = {0, 2, 4, 6, 10, 12, 14};
    double lhs[] = {1, 1, 4, -INF, -INF, -INF};
    double rhs[] = {1, 1, 4, 10, 10, 10};
    double lbs[] = {0, 0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10, 10};
    double c[] = {1, 2, 3, 4, 5, 6};
    return dton_check_postsolve(Ax, Ai, Ap, 6, 6, 14, lhs, rhs, lbs, ubs, c, false,
                                1e9);
}

/* Two rounds: r1 loses the claim on x0 in round one and is eliminated in
   round two after r0's substitution rewrote it. */
static char *test_dton_postsolve_two_rounds()
{
    // r0: 3 x0 + x1 = 1, r1: 5 x0 + x2 = 2, r2: x1 + x2 <= 10
    double Ax[] = {3, 1, 5, 1, 1, 1};
    int Ai[] = {0, 1, 0, 2, 1, 2};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, 2, -INF};
    double rhs[] = {1, 2, 10};
    double lbs[] = {0, 0, 0};
    double ubs[] = {10, 10, 10};
    double c[] = {1, 2, 3};
    return dton_check_postsolve(Ax, Ai, Ap, 3, 3, 6, lhs, rhs, lbs, ubs, c, false,
                                1e9);
}

/* Cycle: the broken owner row stays active, becomes a singleton row after
   the other substitution and is handled by the trivial explorers. */
static char *test_dton_postsolve_cycle()
{
    // r0: 2 x0 + x1 = 0, r1: x0 + 2 x1 = 0, r2: x0 + x1 + x2 <= 10
    double Ax[] = {2, 1, 1, 2, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 0, 1, 2};
    int Ap[] = {0, 2, 4, 7};
    double lhs[] = {0, 0, -INF};
    double rhs[] = {0, 0, 10};
    double lbs[] = {0, 0, 0};
    double ubs[] = {10, 10, 10};
    double c[] = {1, 2, 3};
    return dton_check_postsolve(Ax, Ai, Ap, 3, 3, 7, lhs, rhs, lbs, ubs, c, false,
                                1e9);
}

/* Exact cancellation of a substituted entry (the entry is dropped). */
static char *test_dton_postsolve_cancellation()
{
    // r0: x0 + 2 x1 = 0, r1: 0.5 x0 + x1 + x2 <= 5, r2: x1 + x3 + x4 <= 7
    double Ax[] = {1, 2, 0.5, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2, 1, 3, 4};
    int Ap[] = {0, 2, 5, 8};
    double lhs[] = {0, -INF, -INF};
    double rhs[] = {0, 5, 7};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10};
    double c[] = {1, 2, 3, 4, 5};
    return dton_check_postsolve(Ax, Ai, Ap, 3, 5, 8, lhs, rhs, lbs, ubs, c, false,
                                1e9);
}

/* The substituted column is free: nothing is transferred onto the stay
   column, whose bounds survive unchanged; the postsolve round trip holds. */
static char *test_dton_free_subst()
{
    // r0: x0 + x1 = 2 (x1 free and sparser -> substituted), r1: x0 + x2 <= 5,
    // r2: x0 + 2 x1 + x3 <= 7 (no cancellation: -x0 + x3 <= 3 after). Round 2
    // makes r1 tight: x0 then costs -1, r2 loosens as x0 grows and r1 implies
    // x0 <= 5, so x2 goes too and x0 <= 5 is transferred.
    double Ax[] = {1, 1, 1, 1, 1, 2, 1};
    int Ai[] = {0, 1, 0, 2, 0, 1, 3};
    int Ap[] = {0, 2, 4, 7};
    double lhs[] = {2, -INF, -INF};
    double rhs[] = {2, 5, 7};
    double lbs[] = {0, -INF, 0, 0};
    double ubs[] = {10, INF, 10, 10};
    double c[] = {1, 2, 3, 4};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 7, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    mu_assert("must reduce", run_presolver(presolver) == REDUCED);
    const ProblemData *red = presolver->reduced_prob;
    mu_assert("x1 and x2 eliminated", red->n == 2 && red->m == 1);
    mu_assert("stay lb unchanged", red->lbs[0] == 0.0);
    mu_assert("stay ub from r1", red->ubs[0] == 5.0);
    free_presolver(presolver);
    PS_FREE(stgs);

    return dton_check_postsolve(Ax, Ai, Ap, 3, 4, 7, lhs, rhs, lbs, ubs, c, false,
                                1e9);
}

/* Primal infeasibility ray through a substitution. r0 eliminates
   x0 = 1 - x1 (x0 is a column singleton in r0? no: it also sits in r1, so the
   sparser rule picks it); the reduced rows r1: x2 + x3 >= 4 and
   r2: x1 + x2 + x3 <= 2 are infeasible together. */
static char *test_dton_primal_ray()
{
    // r0: x0 + x1 = 1, r1: x0 + x1 + x2 + x3 >= 5, r2: x1 + x2 + x3 <= 2
    double Ax[] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2, 3, 1, 2, 3};
    int Ap[] = {0, 2, 6, 9};
    int m = 3, n = 4, nnz = 9;
    double lhs[] = {1, 5, -INF};
    double rhs[] = {1, INF, 2};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 1, 1, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    mu_assert("presolve reduces", run_presolver(presolver) == REDUCED);
    mu_assert("reduced dims",
              presolver->reduced_prob->m == 2 && presolver->reduced_prob->n == 3);

    // reduced Farkas certificate: y >= 0 on an rhs row, <= 0 on an lhs row
    double y[] = {-1.0, 1.0};
    double y_orig[] = {0, 0, 0};
    postsolve_primal_infeas_ray(presolver, y, y_orig);
    mu_assert("original primal ray certificate",
              is_primal_ray_certificate(&orig, y_orig, 1e-9));
    // y_0 makes A'y + z = 0 for the eliminated (free) column x0
    mu_assert("owner row multiplier", fabs(y_orig[0] - 1.0) < 1e-12);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* Dual infeasibility ray through a substitution: x0 = x1, minimise
   -x0 with x1 - x2 <= 10, x3 - x1 >= -100 and x >= 0 is unbounded along
   (1, 1, 1, 1). The third row keeps x1 from being dominated upwards, which
   would make r1 tight and leave an empty column instead of a ray. */
static char *test_dton_dual_ray()
{
    // r0: x0 - x1 = 0, r1: x1 - x2 <= 10, r2: -x1 + x3 >= -100
    double Ax[] = {1, -1, 1, -1, -1, 1};
    int Ai[] = {0, 1, 1, 2, 1, 3};
    int Ap[] = {0, 2, 4, 6};
    int m = 3, n = 4, nnz = 6;
    double lhs[] = {0, -INF, -100};
    double rhs[] = {0, 10, INF};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {INF, INF, INF, INF};
    double c[] = {-1, 0, 0, 0};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    mu_assert("presolve reduces", run_presolver(presolver) == REDUCED);
    mu_assert("reduced dims",
              presolver->reduced_prob->m == 2 && presolver->reduced_prob->n == 3);

    double d[] = {1.0, 1.0, 1.0};
    double d_orig[] = {0, 0, 0, 0};
    postsolve_dual_infeas_ray(presolver, d, d_orig);
    mu_assert("original dual ray certificate",
              is_dual_ray_certificate(&orig, d_orig, 1e-9));
    mu_assert("eliminated component follows the survivor",
              fabs(d_orig[0] - 1.0) < 1e-12);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

/* ------------------------------------------------------------------------
   Transpose update (phase 5). The transpose is compact, so a target whose
   length does not grow is merged in place and one that grows is moved to the tail.
   Each test sets the row edit's rebuild_frac to 1e9 (small LPs
   always trip the default quarter-of-nnz guard) and ends with the debugger's
   comparison against a fresh transpose.
   ------------------------------------------------------------------------ */
static Presolver *dton_new_presolver(double *Ax, int *Ai, int *Ap, int m, int n,
                                     int nnz, double *lhs, double *rhs, double *lbs,
                                     double *ubs, double *c, Settings **stgs_out,
                                     double rebuild_frac)
{
    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c, stgs);
    if (presolver != NULL)
    {
        presolver->prob->constraints->row_edits.rebuild_frac = rebuild_frac;
    }
    *stgs_out = stgs;
    return presolver;
}

static bool dton_col_is(const Matrix *AT, int c, const int *rows, const double *vals,
                        int len)
{
    if (row_range_length(AT->p[c]) != len)
    {
        return false;
    }
    for (int q = 0; q < len; ++q)
    {
        if (AT->i[AT->p[c].start + q] != rows[q] ||
            AT->x[AT->p[c].start + q] != vals[q])
        {
            return false;
        }
    }
    return true;
}

static bool dton_spans_ordered(const Matrix *AT)
{
    for (int c = 0; c < (int) AT->m; ++c)
    {
        if (AT->p[c + 1].start < AT->p[c].end)
        {
            return false;
        }
    }
    return true;
}

/* Same substitution with four fill-in rows: x0 and x1 both sit in five rows,
   so the coefficient 2 eliminates x1, and x0's column {r0, r5..r8} grows to
   8 > 5 entries, so it moves to the tail reserved by the initial transpose. */
static char *test_dton_merge_relocate()
{
    // r0: x0 + 2 x1 = 1, r1..r4: x1 + x_{2..5} <= 5, r5..r8: x0 + x_{6..9} <= 5
    double Ax[] = {1, 2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 1, 3, 1, 4, 1, 5, 0, 6, 0, 7, 0, 8, 0, 9};
    int Ap[] = {0, 2, 4, 6, 8, 10, 12, 14, 16, 18};
    double lhs[] = {1, -INF, -INF, -INF, -INF, -INF, -INF, -INF, -INF};
    double rhs[] = {1, 5, 5, 5, 5, 5, 5, 5, 5};
    double lbs[] = {0, 0, 0, 0, 0, 0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10, 10, 10, 10, 10, 10};
    double c[] = {1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    Settings *stgs;
    Presolver *ps =
        dton_new_presolver(Ax, Ai, Ap, 9, 10, 18, lhs, rhs, lbs, ubs, c, &stgs, 1e9);
    mu_assert("presolver allocation failed", ps != NULL);
    Constraints *constraints = ps->prob->constraints;
    const Matrix *AT = constraints->AT;
    DtonWorkspace *dton_work = constraints->state->work->dton;
    size_t old_alloc = AT->n_alloc;
    int64_t old_start_x2 = AT->p[2].start;

    remove_dton_eq_rows(ps->prob);

    mu_assert("merge path taken", constraints->row_edits.merge);
    mu_assert("x1 span empty", AT->p[1].end == AT->p[1].start);
    mu_assert("x0 moved to the tail",
              AT->p[0].start >= constraints->AT_slots.tail_base &&
                  constraints->AT_slots.tail_base == AT->p[AT->m].start);
    mu_assert("tail reserved up front, no realloc",
              AT->n_alloc == old_alloc &&
                  (size_t) constraints->AT_slots.tail_next <= AT->n_alloc &&
                  (size_t) constraints->AT_slots.tail_base < AT->n_alloc);
    mu_assert("relocated slot fits exactly", constraints->AT_slots.cap[0] == 8);
    mu_assert("neighbour untouched", AT->p[2].start == old_start_x2);
    int rows[] = {1, 2, 3, 4, 5, 6, 7, 8};
    double vals[] = {-0.5, -0.5, -0.5, -0.5, 1, 1, 1, 1};
    mu_assert("x0 column content", dton_col_is(AT, 0, rows, vals, 8));
    mu_assert("x0 size", constraints->state->col_sizes[0] == 8);
    mu_assert("spans now out of order", !dton_spans_ordered(AT));

    DEBUG(run_debugger(constraints, false));

    // a rebuild restores the ordered compact layout and invalidates the caps
    constraints_rebuild_AT(constraints);
    AT = constraints->AT;
    mu_assert("rebuild orders spans", dton_spans_ordered(AT));
    mu_assert("caps invalidated", !constraints->AT_slots_valid);
    mu_assert("x0 content after rebuild", dton_col_is(AT, 0, rows, vals, 8));
    DEBUG(run_debugger(constraints, false));

    free_presolver(ps);
    PS_FREE(stgs);
    return 0;
}

/* Shrink and cancellation: x0's column {r0, r1, r2} loses the owner row r0
   and the r1 entry that cancels (2 x0 - 2 x0), keeping only r2. */
static char *test_dton_merge_shrink()
{
    // r0: x0 + 2 x1 = 1, r1: 0.5 x0 + x1 + x2 <= 5, r2: x0 + x3 <= 3
    double Ax[] = {1, 2, 0.5, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2, 0, 3};
    int Ap[] = {0, 2, 5, 7};
    double lhs[] = {1, -INF, -INF};
    double rhs[] = {1, 5, 3};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 1, 1, 1};
    Settings *stgs;
    Presolver *ps =
        dton_new_presolver(Ax, Ai, Ap, 3, 4, 7, lhs, rhs, lbs, ubs, c, &stgs, 1e9);
    mu_assert("presolver allocation failed", ps != NULL);
    Constraints *constraints = ps->prob->constraints;
    const Matrix *AT = constraints->AT;
    DtonWorkspace *dton_work = constraints->state->work->dton;
    int64_t old_start = AT->p[0].start;

    remove_dton_eq_rows(ps->prob);

    mu_assert("merge path taken", constraints->row_edits.merge);
    mu_assert("x0 stayed in place", AT->p[0].start == old_start);
    int rows[] = {2};
    double vals[] = {1};
    mu_assert("x0 column content", dton_col_is(AT, 0, rows, vals, 1));
    mu_assert("x0 size", constraints->state->col_sizes[0] == 1);
    mu_assert("x0 now a singleton column",
              iVec_contains(constraints->state->ston_cols, 0));
    mu_assert("r1 shrank to x2", constraints->state->row_sizes[1] == 1);
    DEBUG(run_debugger(constraints, false));

    free_presolver(ps);
    PS_FREE(stgs);
    return 0;
}

/* The relocation LP through the full presolver (all explorers) with a
   postsolve round trip: later explorers must cope with a relocated column. */
static char *test_dton_merge_full_presolve()
{
    // the relocation LP plus a dense row r6 so that no column is a singleton
    // (otherwise the singleton-column pass removes everything before the
    // doubleton code runs): r6: x0 + ... + x6 <= 20
    double Ax[] = {2, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 1, 3, 1, 4, 1, 5, 0, 6, 0, 1, 2, 3, 4, 5, 6};
    int Ap[] = {0, 2, 4, 6, 8, 10, 12, 19};
    double lhs[] = {1, -INF, -INF, -INF, -INF, -INF, -INF};
    double rhs[] = {1, 5, 5, 5, 5, 5, 20};
    double lbs[] = {0, 0, 0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10, 10, 10};
    double c[] = {1, 2, 3, 4, 5, 6, 7};
    return dton_check_postsolve(Ax, Ai, Ap, 7, 7, 19, lhs, rhs, lbs, ubs, c, true,
                                1e9);
}

/* The chain LP through the rebuild fallback on every round. */
static char *test_dton_postsolve_chain_rebuild_path()
{
    double Ax[] = {1, 1, 2, 1, 2, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 0, 1, 2, 3, 2, 3};
    int Ap[] = {0, 2, 4, 8, 10};
    double lhs[] = {1, 4, -INF, -INF};
    double rhs[] = {1, 4, 10, 10};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 2, 3, 4};
    return dton_check_postsolve(Ax, Ai, Ap, 4, 4, 10, lhs, rhs, lbs, ubs, c, false,
                                0.0);
}

/* More claims in one round than the initial record capacity: 300 independent
   doubleton rows x_{2i} + 2 x_{2i+1} = 1 grow the record and target arrays. */
static char *test_dton_record_growth()
{
    enum
    {
        N = 300
    };
    double Ax[2 * N];
    int Ai[2 * N];
    int Ap[N + 1];
    double lhs[N], rhs[N], lbs[2 * N], ubs[2 * N], c[2 * N];
    for (int i = 0; i < N; ++i)
    {
        Ax[2 * i] = 1;
        Ax[2 * i + 1] = 2;
        Ai[2 * i] = 2 * i;
        Ai[2 * i + 1] = 2 * i + 1;
        Ap[i] = 2 * i;
        lhs[i] = rhs[i] = 1;
    }
    Ap[N] = 2 * N;
    for (int j = 0; j < 2 * N; ++j)
    {
        lbs[j] = 0;
        ubs[j] = 10;
        c[j] = 1;
    }
    Settings *stgs;
    Presolver *ps = dton_new_presolver(Ax, Ai, Ap, N, 2 * N, 2 * N, lhs, rhs, lbs,
                                       ubs, c, &stgs, 1e9);
    mu_assert("presolver allocation failed", ps != NULL);
    Constraints *constraints = ps->prob->constraints;
    DtonWorkspace *dton_work = constraints->state->work->dton;

    mu_assert("initial capacity below the round", dton_work->round->cap < N);

    remove_dton_eq_rows(ps->prob);

    mu_assert("records grew", dton_work->round->cap >= N);
    for (int i = 0; i < N; ++i)
    {
        mu_assert("every row eliminated",
                  HAS_TAG(constraints->row_tags[i], R_TAG_INACTIVE));
        mu_assert("odd columns eliminated",
                  HAS_TAG(constraints->col_tags[2 * i + 1], C_TAG_INACTIVE));
        mu_assert("claim state reset",
                  dton_work->round->subst_of_col[2 * i + 1] == -1);
    }
    mu_assert("matrix empty", constraints->A->nnz == 0);
    DEBUG(run_debugger(constraints, false));

    free_presolver(ps);
    PS_FREE(stgs);
    return 0;
}

/* ------------------------------------------------------------------------
   Long row. r0 spans columns [0, L) minus column 5, and doubleton rows
   substitute sources sitting in r0, covering every placement of a target
   relative to its sources:
     A: x110 + x120 = 1     -> x110 = 1 - x120       (sparser column; target
                                                      x120 present in r0)
     B: x120 + 2 x130 = 1   -> x130 = (1 - x120) / 2 (sparser column;
        target x120 again, so it sits between its two sources)
     C: x5 + 2 x150 = 1     -> x150 = (1 - x5) / 2   (equal sizes, larger
                                                      coefficient; target x5
                                                      absent from r0: inserted)
     D: x30 + 2 x_{L+1} = 1 -> x_{L+1} eliminated    (not in r0; target x30
                                                      present without a source)
   Row r_last: x5 + x120 + x_L <= 5 keeps x120 in a non-owner row and gives
   x5 the size of x150.
   ------------------------------------------------------------------------ */
typedef struct
{
    int L, n, m, nnz;
    double *Ax, *lhs, *rhs, *lbs, *ubs, *c;
    int *Ai, *Ap;
} DtonLongLP;

static void dton_long_lp_build(DtonLongLP *lp, int L, double coef120)
{
    lp->L = L;
    lp->n = L + 2;
    lp->m = 1 + 4 + 1;
    lp->nnz = (L - 1) + 2 * 4 + 3;
    lp->Ax = (double *) calloc((size_t) lp->nnz, sizeof(double));
    lp->Ai = (int *) calloc((size_t) lp->nnz, sizeof(int));
    lp->Ap = (int *) calloc((size_t) lp->m + 1, sizeof(int));
    lp->lhs = (double *) calloc((size_t) lp->m, sizeof(double));
    lp->rhs = (double *) calloc((size_t) lp->m, sizeof(double));
    lp->lbs = (double *) calloc((size_t) lp->n, sizeof(double));
    lp->ubs = (double *) calloc((size_t) lp->n, sizeof(double));
    lp->c = (double *) calloc((size_t) lp->n, sizeof(double));
    int p = 0, r = 0;
    // r0: every column but 5, coefficient 1 except x120 (coef120)
    lp->Ap[r] = p;
    for (int j = 0; j < L; ++j)
    {
        if (j == 5) continue;
        lp->Ai[p] = j;
        lp->Ax[p] = (j == 120) ? coef120 : 1.0;
        p++;
    }
    lp->lhs[r] = -INF;
    lp->rhs[r] = 1000;
    r++;
    int dton[4][3] = {{110, 120, 1}, {120, 130, 2}, {5, 150, 2}, {30, L + 1, 2}};
    for (int d = 0; d < 4; ++d)
    {
        lp->Ap[r] = p;
        lp->Ai[p] = dton[d][0];
        lp->Ax[p] = 1.0;
        p++;
        lp->Ai[p] = dton[d][1];
        lp->Ax[p] = dton[d][2];
        p++;
        lp->lhs[r] = lp->rhs[r] = 1;
        r++;
    }
    // r_last: x5 + x120 + x_L <= 5
    lp->Ap[r] = p;
    lp->Ai[p] = 5;
    lp->Ax[p] = 1;
    p++;
    lp->Ai[p] = 120;
    lp->Ax[p] = 1;
    p++;
    lp->Ai[p] = L;
    lp->Ax[p] = 1;
    p++;
    lp->lhs[r] = -INF;
    lp->rhs[r] = 5;
    r++;
    lp->Ap[r] = p;
    assert(r == lp->m && p == lp->nnz);
    for (int j = 0; j < lp->n; ++j)
    {
        lp->lbs[j] = 0;
        lp->ubs[j] = 10;
        lp->c[j] = 1 + (j % 3);
    }
}

static void dton_long_lp_free(DtonLongLP *lp)
{
    free(lp->Ax);
    free(lp->Ai);
    free(lp->Ap);
    free(lp->lhs);
    free(lp->rhs);
    free(lp->lbs);
    free(lp->ubs);
    free(lp->c);
}

/* Coefficient of column j in row q, or 0 when absent. */
static double dton_coeff(const Constraints *cs, int q, int j)
{
    const Matrix *A = cs->A;
    int pos = sorted_find(A->i + A->p[q].start, cs->state->row_sizes[q], j);
    return pos < 0 ? 0.0 : A->x[A->p[q].start + pos];
}

/* r0's x120 entry (coefficient 1.5) cancels against its two sources
   (x110 = 1 - x120 contributes -1, x130 = (1 - x120)/2 contributes -0.5): the
   target is dropped from r0 and the merge applies the delete tuple. */
static char *test_dton_cancellation_log()
{
    DtonLongLP lp;
    dton_long_lp_build(&lp, 200, 1.5);
    Settings *stgs;
    Presolver *ps =
        dton_new_presolver(lp.Ax, lp.Ai, lp.Ap, lp.m, lp.n, lp.nnz, lp.lhs, lp.rhs,
                           lp.lbs, lp.ubs, lp.c, &stgs, 1e9);
    mu_assert("presolver allocation failed", ps != NULL);
    remove_dton_eq_rows(ps->prob);
    const Constraints *cs = ps->prob->constraints;
    mu_assert("merge path taken", cs->row_edits.merge);
    mu_assert("x120 dropped from r0", dton_coeff(cs, 0, 120) == 0.0);
    // 199 - 3 eliminated (x110, x130, x150) + x5 inserted - x120 dropped
    mu_assert("r0 length", cs->state->row_sizes[0] == 196);
    mu_assert("x120 column is r_last only",
              cs->state->col_sizes[120] == 1 &&
                  cs->AT->i[cs->AT->p[120].start] == lp.m - 1);
    DEBUG(run_debugger(cs, false));
    free_presolver(ps);
    PS_FREE(stgs);
    dton_long_lp_free(&lp);
    return 0;
}

/* ------------------------------------------------------------------------
   Long row with scattered targets. A row of L - K entries receives K targets
   that arrive in reverse order, which an insertion sort of the row would
   make quadratic. The sweep must stay linear and produce the exact row.

   Columns [0, L). r0 holds every column but the holes h_i = 2i + 1, i < K,
   coefficient 1, rhs 1000. K doubleton rows x_{h_i} + 2 x_{s_i} = 1 with
   s_i = L - 1 - i (column sizes 2 and 2, so the coefficient 2 picks x_{s_i}
   for elimination: x_{s_i} = (1 - x_{h_i}) / 2, the target h_i is absent from
   r0). One more doubleton x_0 + 2 x_{L-K-1} = 1 (sizes 2 and 2 as well)
   maps onto a target r0 already holds. r_last = sum_i x_{h_i} <= 1000 gives
   every hole its second entry. Walking r0 ascending meets s_{K-1} before
   s_0, so the new targets arrive as h_{K-1} > ... > h_0.
   ------------------------------------------------------------------------ */
static void dton_scatter_lp_build(DtonLongLP *lp, int L, int K)
{
    lp->L = L;
    lp->n = L;
    lp->m = 1 + K + 1 + 1;
    lp->nnz = (L - K) + 2 * K + 2 + K;
    lp->Ax = (double *) calloc((size_t) lp->nnz, sizeof(double));
    lp->Ai = (int *) calloc((size_t) lp->nnz, sizeof(int));
    lp->Ap = (int *) calloc((size_t) lp->m + 1, sizeof(int));
    lp->lhs = (double *) calloc((size_t) lp->m, sizeof(double));
    lp->rhs = (double *) calloc((size_t) lp->m, sizeof(double));
    lp->lbs = (double *) calloc((size_t) lp->n, sizeof(double));
    lp->ubs = (double *) calloc((size_t) lp->n, sizeof(double));
    lp->c = (double *) calloc((size_t) lp->n, sizeof(double));
    int p = 0, r = 0;
    // r0: every column but the holes
    lp->Ap[r] = p;
    for (int j = 0; j < L; ++j)
    {
        if (j % 2 == 1 && j < 2 * K) continue;
        lp->Ai[p] = j;
        lp->Ax[p] = 1.0;
        p++;
    }
    lp->lhs[r] = -INF;
    lp->rhs[r] = 1000;
    r++;
    // doubletons x_{h_i} + 2 x_{s_i} = 1
    for (int i = 0; i < K; ++i)
    {
        lp->Ap[r] = p;
        lp->Ai[p] = 2 * i + 1;
        lp->Ax[p] = 1.0;
        p++;
        lp->Ai[p] = L - 1 - i;
        lp->Ax[p] = 2.0;
        p++;
        lp->lhs[r] = lp->rhs[r] = 1;
        r++;
    }
    // x_0 + 2 x_{L-K-1} = 1
    lp->Ap[r] = p;
    lp->Ai[p] = 0;
    lp->Ax[p] = 1.0;
    p++;
    lp->Ai[p] = L - K - 1;
    lp->Ax[p] = 2.0;
    p++;
    lp->lhs[r] = lp->rhs[r] = 1;
    r++;
    // r_last: sum of the holes <= 1000
    lp->Ap[r] = p;
    for (int i = 0; i < K; ++i)
    {
        lp->Ai[p] = 2 * i + 1;
        lp->Ax[p] = 1.0;
        p++;
    }
    lp->lhs[r] = -INF;
    lp->rhs[r] = 1000;
    r++;
    lp->Ap[r] = p;
    assert(r == lp->m && p == lp->nnz);
    for (int j = 0; j < lp->n; ++j)
    {
        lp->lbs[j] = 0;
        lp->ubs[j] = 10;
        lp->c[j] = 1 + (j % 3);
    }
}

static char *test_dton_long_row_sweep()
{
    const int L = 100000, K = 1000;
    DtonLongLP lp;
    dton_scatter_lp_build(&lp, L, K);
    Settings *stgs;
    Presolver *ps =
        dton_new_presolver(lp.Ax, lp.Ai, lp.Ap, lp.m, lp.n, lp.nnz, lp.lhs, lp.rhs,
                           lp.lbs, lp.ubs, lp.c, &stgs, 1e9);
    mu_assert("presolver allocation failed", ps != NULL);
    remove_dton_eq_rows(ps->prob);
    const Constraints *cs = ps->prob->constraints;
    const Matrix *A = cs->A;
    mu_assert("merge path taken", cs->row_edits.merge);

    // r0: columns [0, L-K-1) all present, in order
    int64_t start = A->p[0].start;
    int len = cs->state->row_sizes[0];
    mu_assert("r0 length", len == L - K - 1);
    for (int j = 0; j < len; ++j)
    {
        mu_assert("r0 ascending and complete", A->i[start + j] == j);
        double expected = (j == 0) ? 0.5 : (j % 2 == 1 && j < 2 * K) ? -0.5 : 1.0;
        mu_assert("r0 value", A->x[start + j] == expected);
    }
    mu_assert("r0 rhs shifted", cs->rhs[0] == 1000 - 0.5 * K - 0.5);
    mu_assert("nnz of A", A->nnz == (size_t) (L - 1));

    // every source is eliminated, every hole sits in r0 and r_last
    for (int i = 0; i < K; ++i)
    {
        int h = 2 * i + 1, s = L - 1 - i;
        mu_assert("source inactive", HAS_TAG(cs->col_tags[s], C_TAG_INACTIVE));
        mu_assert("hole size", cs->state->col_sizes[h] == 2);
        int64_t at = cs->AT->p[h].start;
        mu_assert("hole column", cs->AT->i[at] == 0 && cs->AT->x[at] == -0.5 &&
                                     cs->AT->i[at + 1] == lp.m - 1 &&
                                     cs->AT->x[at + 1] == 1.0);
    }
    mu_assert("x_{L-K-1} inactive",
              HAS_TAG(cs->col_tags[L - K - 1], C_TAG_INACTIVE));
    DEBUG(run_debugger(cs, false));
    free_presolver(ps);
    PS_FREE(stgs);
    dton_long_lp_free(&lp);
    return 0;
}

/* ------------------------------------------------------------------------
   Infeasible bound transfers. A transferred bound that contradicts the stay
   column's bounds means the row and the two columns' bounds are
   inconsistent: the eliminator must report INFEASIBLE instead of dropping
   the substituted column's bound with the row.
   ------------------------------------------------------------------------ */

/* One row: x0 + x1 = 1 with x0 in [0, 0.2] forces x1 >= 0.8, but x1 <= 0.5.
   The eliminator reports INFEASIBLE and leaves A untouched. */
static char *test_dton_infeasible_transfer()
{
    // r0: x0 + x1 = 1, r1: x0 + x2 <= 10, r2: x1 + x2 <= 10 (pads)
    double Ax[] = {1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 2, 1, 2};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, -INF, -INF};
    double rhs[] = {1, 10, 10};
    double lbs[] = {0, 0, 0};
    double ubs[] = {0.2, 0.5, 10};
    double c[] = {1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 3, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Constraints *constraints = presolver->prob->constraints;

    mu_assert("infeasible", remove_dton_eq_rows(presolver->prob) == INFEASIBLE);
    mu_assert("r0 still active", !HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE));
    mu_assert("x0 still active", !HAS_TAG(constraints->col_tags[0], C_TAG_INACTIVE));
    mu_assert("A untouched", constraints->A->nnz == 6);

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Two rows onto one column, each feasible on its own: x0 + x1 = 1 with
   x0 in [0, 0.4] gives x1 in [0.6, 1]; x3 + x1 = 1 with x3 in [0.5, 1] gives
   x1 in [0, 0.5]. Neither row is activity-infeasible, so only the transfer
   can see it. Through the presolver, with the eliminator alone and with the
   default explorers minus the singleton-column one (which happened to mask
   the wrong answer on this LP). */
static char *test_dton_infeasible_two_rows()
{
    // r0: x0 + x1 = 1, r1: x1 + x3 = 1, r2: x0 + x2 <= 10, r3: x2 + x3 <= 10
    double Ax[] = {1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 1, 3, 0, 2, 2, 3};
    int Ap[] = {0, 2, 4, 6, 8};
    double lhs[] = {1, 1, -INF, -INF};
    double rhs[] = {1, 1, 10, 10};
    double lbs[] = {0, 0, 0, 0.5};
    double ubs[] = {0.4, 1, 10, 1};
    double c[] = {1, 1, 1, 1};

    for (int variant = 0; variant < 2; ++variant)
    {
        Settings *stgs = default_settings();
        stgs->verbose = false;
        if (variant == 0)
        {
            set_settings_false(stgs);
            stgs->dton_eq = true;
        }
        else
        {
            stgs->ston_cols = false;
        }
        Presolver *presolver =
            new_presolver(Ax, Ai, Ap, 4, 4, 8, lhs, rhs, lbs, ubs, c, stgs);
        mu_assert("presolver allocation failed", presolver != NULL);
        mu_assert("infeasible", run_presolver(presolver) == INFEASIBLE);
        free_presolver(presolver);
        PS_FREE(stgs);
    }
    return 0;
}

/* The contradiction appears at the second link of a chain: x0 -> x1 gives
   x1 in [0.6, 1], then x1 -> x2 through 2 x1 + x2 = 4 gives x2 >= 2, but
   x2 <= 1. The deeper link's tightening stays, the round is abandoned. */
static char *test_dton_infeasible_chain()
{
    // r0: x0 + x1 = 1, r1: 2 x1 + x2 = 4, r2: x2 + x3 <= 10 (pad)
    double Ax[] = {1, 1, 2, 1, 1, 1};
    int Ai[] = {0, 1, 1, 2, 2, 3};
    int Ap[] = {0, 2, 4, 6};
    double lhs[] = {1, 4, -INF};
    double rhs[] = {1, 4, 10};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {0.4, 10, 1, 10};
    double c[] = {1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 6, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Constraints *constraints = presolver->prob->constraints;

    mu_assert("infeasible", remove_dton_eq_rows(presolver->prob) == INFEASIBLE);
    mu_assert("first link transferred",
              constraints->bounds[1].lb == 0.6 && constraints->bounds[1].ub == 1.0);
    mu_assert("x2 bounds untouched",
              constraints->bounds[2].lb == 0.0 && constraints->bounds[2].ub == 1.0);
    mu_assert("A untouched", constraints->A->nnz == 6);

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* End-to-end: the full presolver with ALL default explorers plus the
   doubleton eliminator, on the substitution/chain LP. Only coarse outcomes are
   asserted (other explorers legitimately reshape the exact reduction), plus
   a postsolve round trip on a stationary reduced point. */
static char *test_dton_e2e_full_settings()
{
    // feasible: x1 = 0, x4 = 1, x0 = 4 satisfies every row (r0/r2 force
    // x0 >= 10/3, so r1's rhs must exceed 10)
    double Ax[] = {1, 2, 3, 1, 1, 2, 7, 1, 1, 1};
    int Ai[] = {0, 1, 0, 2, 3, 0, 1, 4, 1, 3};
    int Ap[] = {0, 2, 5, 8, 10};
    double lhs[] = {4, -INF, 9, -INF};
    double rhs[] = {4, 20, 9, 10};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10};
    double c[] = {1, 1, 1, 1, 1};

    Settings *stgs = default_settings();
    stgs->verbose = false;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 4, 5, 10, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    PresolveStatus status = run_presolver(presolver);
    mu_assert("presolve must reduce", status == REDUCED);
    mu_assert("reduced problem exists", presolver->reduced_prob != NULL);
    mu_assert("rows reduced", presolver->reduced_prob->m < 4);
    mu_assert("cols reduced", presolver->reduced_prob->n < 5);
    mu_assert("nnz reduced", presolver->reduced_prob->nnz < 10);

    free_presolver(presolver);
    PS_FREE(stgs);

    return dton_check_postsolve(Ax, Ai, Ap, 4, 5, 10, lhs, rhs, lbs, ubs, c, true,
                                1e9);
}

/*  A singleton column listed twice on ston_cols. ston eliminates w and leaves
    the singleton row x_j >= 1 behind, which the singleton-row explorer removes
    after the ston pass, so j is a listed singleton when dton runs. Round 1
    substitutes k through i1 and j grows; r1 is deferred because it wants k too.
    Round 2 substitutes t through r1, whose other row r2 already holds j, so j
    shrinks back to a singleton and is appended again. The Debug build used to
    assert on the duplicate; now the second entry is skipped. */
static char *test_dton_ston_worklist_duplicate()
{
    /* columns: 0 = w, 1 = j, 2 = k, 3 = t, 4 = u, 5 = v
       rows: w + j = 1, 1e-6 j + 10 k = 10, 5 k + 2 t = 1,
             1.3 <= k + t + u <= 100, u + v >= 0, u - v >= -10
       (the tiny coefficient of the sparser j vetoes its elimination, so k
       is substituted as the scenario needs; the fourth row is ranged so it is
       not made tight through j once it holds j with a tiny coefficient) */
    double Ax[] = {1, 1, 1e-6, 10, 5, 2, 1, 1, 1, 1, 1, 1, -1};
    int Ai[] = {0, 1, 1, 2, 2, 3, 2, 3, 4, 4, 5, 4, 5};
    int Ap[] = {0, 2, 4, 6, 9, 11, 13};
    double lhs[] = {1, 10, 1, 1.3, 0, -10};
    double rhs[] = {1, 10, 1, 100, INF, INF};
    double lbs[] = {-INF, -INF, -INF, -INF, 0, 0};
    double ubs[] = {0, INF, INF, INF, 2, 2};
    double c[] = {0, 0, 0, 0, 0, 0};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->ston_cols = true;
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 6, 6, 13, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    mu_assert("presolve must reduce", run_presolver(presolver) == REDUCED);
    mu_assert("only r3 and r4 on u and v remain",
              presolver->reduced_prob->m == 2 && presolver->reduced_prob->n == 2 &&
                  presolver->reduced_prob->nnz == 4);

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Runs the presolver with only the eliminator on, checks the reduced
   dimensions and that the hard-coded reduced optimum postsolves to a KKT
   point of the original problem. */
static char *dton_ineq_check(double *Ax, int *Ai, int *Ap, int m, int n, int nnz,
                             double *lhs, double *rhs, double *lbs, double *ubs,
                             double *c, int m_red, int n_red, int nnz_red, double *x,
                             double *y, double *z)
{
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c);
    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    mu_assert("presolve must reduce", run_presolver(presolver) == REDUCED);
    const ProblemData *red = presolver->reduced_prob;
    mu_assert("reduced dims",
              red->m == m_red && red->n == n_red && red->nnz == nnz_red);
    if (n_red > 0)
    {
        mu_assert("reduced point is not optimal",
                  is_kkt_point(red, x, y, z, DTON_POSTSOLVE_TOL));
    }
    postsolve(presolver, x, y, z);
    mu_assert("postsolved point is not optimal",
              is_kkt_point(&orig, presolver->sol->x, presolver->sol->y,
                           presolver->sol->z, DTON_POSTSOLVE_TOL));
    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* The portfolio shape: u - w >= 0 with u costing 1, bounded above only by
   u + w + v <= 1.5 and implied nonnegative by the row. The row is made tight,
   w = u is substituted and the reduced LP is -u + 0.5 v with 2 u + v <= 1.5.
   The multiplier of the tightened row comes back nonnegative (1.5). */
static char *test_dton_ineq_portfolio()
{
    // r0: u - w >= 0, r1: u + w + v <= 1.5
    double Ax[] = {1, -1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2};
    int Ap[] = {0, 2, 5};
    double lhs[] = {0, -INF};
    double rhs[] = {INF, 1.5};
    double lbs[] = {0, 0, 0};
    double ubs[] = {INF, 1, 1};
    double c[] = {1, -2, 0.5};

    double x[] = {0};
    double y[] = {0};
    double z[] = {0};
    return dton_ineq_check(Ax, Ai, Ap, 2, 3, 5, lhs, rhs, lbs, ubs, c, 0, 0, 0, x, y,
                           z);
}

/* Two antiparallel rows x0 - x1 >= 0 and x1 - x0 >= 0 with positive costs.
   The first is made tight, which locks x1 downwards so the second stays an
   inequality (making both tight and relaxing both lower bounds would leave
   min 3 x0 unbounded). The eliminator then empties the problem. */
static char *test_dton_ineq_sequential()
{
    // r0: x0 - x1 >= 0, r1: -x0 + x1 >= 0
    double Ax[] = {1, -1, -1, 1};
    int Ai[] = {0, 1, 0, 1};
    int Ap[] = {0, 2, 4};
    double lhs[] = {0, 0};
    double rhs[] = {INF, INF};
    double lbs[] = {0, 0};
    double ubs[] = {10, 10};
    double c[] = {1, 2};

    double x[] = {0};
    double y[] = {0};
    double z[] = {0};
    return dton_ineq_check(Ax, Ai, Ap, 2, 2, 4, lhs, rhs, lbs, ubs, c, 0, 0, 0, x, y,
                           z);
}

/* One-sided doubleton rows that must stay: the costs object (r0), another
   row locks both columns the same way (r1 and r2), the row is ranged (r3), and
   the bound on the row's side is not implied (r4, x7 unbounded above). */
static char *test_dton_ineq_not_dominated()
{
    // r0: x0 + x1 >= 1, r1: x2 + x3 >= 1, r2: 2 x2 + x3 >= 1,
    // r3: -2 <= x4 + x5 <= 2, r4: x6 + x7 >= 1
    double Ax[] = {1, 1, 1, 1, 2, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 2, 3, 2, 3, 4, 5, 6, 7};
    int Ap[] = {0, 2, 4, 6, 8, 10};
    double lhs[] = {1, 1, 1, -2, 1};
    double rhs[] = {INF, INF, INF, 2, INF};
    double lbs[] = {0, 0, 0, 0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10, 10, 10, INF};
    double c[] = {-1, -1, 1, 1, 1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 5, 8, 10, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    run_presolver(presolver);
    const ProblemData *red = presolver->reduced_prob;
    mu_assert("nothing reduced", red->m == 5 && red->n == 8 && red->nnz == 10);
    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A <= row made tight upwards: x0 + x1 <= 2 with x0 costing -1, its other row
   x0 - x2 >= 0 loosening as x0 grows, and x0 <= 5 implied by the row and so
   relaxed. x1 is substituted and its bounds land on x0 as [1, 2]. */
static char *test_dton_ineq_upwards()
{
    // r0: x0 + x1 <= 2, r1: x0 - x2 >= 0
    double Ax[] = {1, 1, 1, -1};
    int Ai[] = {0, 1, 0, 2};
    int Ap[] = {0, 2, 4};
    double lhs[] = {-INF, 0};
    double rhs[] = {2, INF};
    double lbs[] = {0, 0, 0};
    double ubs[] = {5, 1, 1};
    double c[] = {-1, 0, -1};

    double x[] = {2, 1};
    double y[] = {0};
    double z[] = {-1, -1};
    return dton_ineq_check(Ax, Ai, Ap, 2, 3, 4, lhs, rhs, lbs, ubs, c, 1, 2, 2, x, y,
                           z);
}

/* ------------------------------------------------------------------------- */
/* Cascades: rows that the round's substitutions turn into doubletons are     */
/* claimed in the same round (dton_cascade).                                  */
/* ------------------------------------------------------------------------- */

/* A problem built on the heap, with the defaults lb 0, ub 10, c 1. */
typedef struct DtonLP
{
    int m, n, nnz;
    double *Ax;
    int *Ai, *Ap;
    double *lhs, *rhs, *lbs, *ubs, *c;
} DtonLP;

static void dton_lp_alloc(DtonLP *lp, int m, int n, int nnz)
{
    lp->m = m;
    lp->n = n;
    lp->nnz = nnz;
    lp->Ax = (double *) malloc((size_t) nnz * sizeof(double));
    lp->Ai = (int *) malloc((size_t) nnz * sizeof(int));
    lp->Ap = (int *) malloc((size_t) (m + 1) * sizeof(int));
    lp->lhs = (double *) malloc((size_t) m * sizeof(double));
    lp->rhs = (double *) malloc((size_t) m * sizeof(double));
    lp->lbs = (double *) malloc((size_t) n * sizeof(double));
    lp->ubs = (double *) malloc((size_t) n * sizeof(double));
    lp->c = (double *) malloc((size_t) n * sizeof(double));
    for (int j = 0; j < n; ++j)
    {
        lp->lbs[j] = 0;
        lp->ubs[j] = 10;
        lp->c[j] = 1;
    }
}

static void dton_lp_free(DtonLP *lp)
{
    free(lp->Ax);
    free(lp->Ai);
    free(lp->Ap);
    free(lp->lhs);
    free(lp->rhs);
    free(lp->lbs);
    free(lp->ubs);
    free(lp->c);
}

/* Staircase with T columns: row i (i < T - 1) is x_0 + ... + x_i - (i + 1)
   x_{i+1} = 0. Only row 0 is a doubleton; every substitution x_{i+1} = x_0
   turns row i + 1 into one. x_1..x_{T-1} in [2, 8] so that the bounds move. */
static void dton_staircase_build(DtonLP *lp, int T)
{
    int m = T - 1;
    int nnz = 0;
    for (int i = 0; i < m; ++i)
    {
        nnz += i + 2;
    }
    dton_lp_alloc(lp, m, T, nnz);
    for (int j = 1; j < T; ++j)
    {
        lp->lbs[j] = 2;
        lp->ubs[j] = 8;
    }
    int pos = 0;
    for (int i = 0; i < m; ++i)
    {
        lp->Ap[i] = pos;
        for (int j = 0; j <= i; ++j)
        {
            lp->Ai[pos] = j;
            lp->Ax[pos] = 1.0;
            ++pos;
        }
        lp->Ai[pos] = i + 1;
        lp->Ax[pos] = -(double) (i + 1);
        ++pos;
        lp->lhs[i] = 0.0;
        lp->rhs[i] = 0.0;
    }
    lp->Ap[m] = pos;
}

/* Hub with K rows and the hub column h = K: row 0 is x_0 + 2 h = 3, row i is
   x_{i-1} + x_i + h = 3. Every substitution lands on h and turns the next row
   into a doubleton; the chain of depths grows by one per row. */
static void dton_hub_build(DtonLP *lp, int K)
{
    int h = K;
    dton_lp_alloc(lp, K, K + 1, 2 + 3 * (K - 1));
    int pos = 0;
    lp->Ap[0] = 0;
    lp->Ai[pos] = 0;
    lp->Ax[pos++] = 1.0;
    lp->Ai[pos] = h;
    lp->Ax[pos++] = 2.0;
    lp->lhs[0] = 3.0;
    lp->rhs[0] = 3.0;
    for (int i = 1; i < K; ++i)
    {
        lp->Ap[i] = pos;
        lp->Ai[pos] = i - 1;
        lp->Ax[pos++] = 1.0;
        lp->Ai[pos] = i;
        lp->Ax[pos++] = 1.0;
        lp->Ai[pos] = h;
        lp->Ax[pos++] = 1.0;
        lp->lhs[i] = 3.0;
        lp->rhs[i] = 3.0;
    }
    lp->Ap[K] = pos;
}

/* Runs the eliminator on a problem whose every row is eliminated and whose
   only survivor is column 'survivor'. Returns 0 or the failing check. */
static char *dton_cascade_run(const DtonLP *lp, int survivor)
{
    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(lp->Ax, lp->Ai, lp->Ap, lp->m, lp->n, lp->nnz, lp->lhs,
                      lp->rhs, lp->lbs, lp->ubs, lp->c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;

    mu_assert("status", remove_dton_eq_rows(prob) == UNCHANGED);

    for (int i = 0; i < lp->m; ++i)
    {
        mu_assert("every row eliminated",
                  HAS_TAG(constraints->row_tags[i], R_TAG_INACTIVE));
    }
    for (int j = 0; j < lp->n; ++j)
    {
        mu_assert("only the survivor active",
                  HAS_TAG(constraints->col_tags[j], C_TAG_INACTIVE) ==
                      (j != survivor));
    }
    mu_assert("survivor empty", constraints->state->col_sizes[survivor] == 0);
    mu_assert("survivor on empty_cols",
              iVec_contains(constraints->state->empty_cols, survivor));
    mu_assert("A empty", constraints->A->nnz == 0 && constraints->AT->nnz == 0);
    mu_assert("worklist empty", constraints->state->dton_rows->len == 0);
    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* The staircase through the eliminator: x_1..x_{T-1} = x_0, so x_0 collects
   the objective and the bounds [2, 8]. */
static char *test_dton_cascade_staircase()
{
    DtonLP lp;
    dton_staircase_build(&lp, 6);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver = new_presolver(lp.Ax, lp.Ai, lp.Ap, lp.m, lp.n, lp.nnz,
                                         lp.lhs, lp.rhs, lp.lbs, lp.ubs, lp.c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;
    mu_assert("status", remove_dton_eq_rows(prob) == UNCHANGED);
    mu_assert("objective on x0", prob->obj->c[0] == 6.0 && prob->obj->offset == 0.0);
    mu_assert("bounds on x0", prob->constraints->bounds[0].lb == 2.0 &&
                                  prob->constraints->bounds[0].ub == 8.0);
    free_presolver(presolver);
    PS_FREE(stgs);

    char *msg = dton_cascade_run(&lp, 0);
    dton_lp_free(&lp);
    return msg;
}

/* The hub through the eliminator: x_0 = 3 - 2 h, x_1 = h, x_2 = 3 - 2 h, ...
   so h ends in [0, 1.5]. */
static char *test_dton_cascade_hub()
{
    DtonLP lp;
    dton_hub_build(&lp, 6);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver = new_presolver(lp.Ax, lp.Ai, lp.Ap, lp.m, lp.n, lp.nnz,
                                         lp.lhs, lp.rhs, lp.lbs, lp.ubs, lp.c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;
    mu_assert("status", remove_dton_eq_rows(prob) == UNCHANGED);
    // c_h = 1 + (-2 + 1 - 2 + 1 - 2 + 1) = -2, offset = 3 + 0 + 3 + 0 + 3 + 0 = 9
    mu_assert("objective on h", prob->obj->c[6] == -2.0 && prob->obj->offset == 9.0);
    mu_assert("bounds on h", prob->constraints->bounds[6].lb == 0.0 &&
                                 prob->constraints->bounds[6].ub == 1.5);
    free_presolver(presolver);
    PS_FREE(stgs);

    char *msg = dton_cascade_run(&lp, 6);
    dton_lp_free(&lp);
    return msg;
}

/* The round trip of a built problem through both transpose paths. */
static char *dton_cascade_check_postsolve(DtonLP *lp, const char *name)
{
    static char buf[128];
    const double fracs[2] = {1e9, 0.0};
    for (int t = 0; t < 2; ++t)
    {
        char *msg = dton_check_postsolve(lp->Ax, lp->Ai, lp->Ap, lp->m, lp->n,
                                         lp->nnz, lp->lhs, lp->rhs, lp->lbs, lp->ubs,
                                         lp->c, false, fracs[t]);
        if (msg != 0)
        {
            snprintf(buf, sizeof(buf), "%s (%s): %s", name,
                     t == 0 ? "merge" : "rebuild", msg);
            return buf;
        }
    }
    return 0;
}

/* Postsolve round trips: the cascade owner rows hold more than the two
   columns of their records, which orders the bound-transfer undo. */
static char *test_dton_cascade_postsolve()
{
    DtonLP lp;
    char *msg;

    dton_staircase_build(&lp, 30);
    msg = dton_cascade_check_postsolve(&lp, "staircase");
    dton_lp_free(&lp);
    if (msg != 0)
    {
        return msg;
    }

    dton_hub_build(&lp, 30);
    msg = dton_cascade_check_postsolve(&lp, "hub");
    dton_lp_free(&lp);
    return msg;
}

/* The kernels on a 3-row staircase: the first pass claims x1 (row 0), the
   cascade claims x2 (row 1, virtual row 2 x0 - 2 x2 = 0) and x3 (row 2,
   virtual row 3 x0 - 3 x3 = 0), each one after the substitutions its row
   held in the order of the round. */
static char *test_dton_cascade_kernel()
{
    DtonLP lp;
    dton_staircase_build(&lp, 4);
    Settings *stgs = default_settings();
    set_settings_false(stgs);
    Presolver *presolver = new_presolver(lp.Ax, lp.Ai, lp.Ap, lp.m, lp.n, lp.nnz,
                                         lp.lhs, lp.rhs, lp.lbs, lp.ubs, lp.c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);

    DtonWorkspace *dton_work = dton_workspace_new(3, 4);
    dton_workspace_init(dton_work, presolver->prob->constraints->state->work);
    iVec *dton_rows = presolver->prob->constraints->state->dton_rows;
    mu_assert("claim", dton_claim(presolver->prob, dton_work));
    dton_compose(dton_work);
    mu_assert("first pass claims x1 alone",
              dton_work->round->n_substs == 1 && dton_subst(dton_work, 1)->row == 0);

    dton_cascade(presolver->prob, dton_work);
    const SubstRound *round = dton_work->round;
    mu_assert("cascade claims x2 and x3", round->n_substs == 3);
    mu_assert("nothing deferred", dton_rows->len == 0);

    const Substitution *s2 = dton_subst(dton_work, 2);
    const DtonClaim *c2 = dton_claim_of(dton_work, 2);
    mu_assert("x2 owned by row 1 into x0", s2->row == 1 && c2->j == 0);
    mu_assert("x2 virtual row", c2->aik == -2.0 && c2->aij == 2.0 && c2->rhs == 0.0);
    mu_assert("x2 map", s2->target == 0 && s2->mult == 1.0 && s2->shift == 0.0);

    const Substitution *s3 = dton_subst(dton_work, 3);
    const DtonClaim *c3 = dton_claim_of(dton_work, 3);
    mu_assert("x3 owned by row 2 into x0", s3->row == 2 && c3->j == 0);
    mu_assert("x3 virtual row", c3->aik == -3.0 && c3->aij == 3.0 && c3->rhs == 0.0);

    mu_assert("order x1, x2, x3", dton_rank(dton_work, 1) == 0 &&
                                      dton_rank(dton_work, 2) == 1 &&
                                      dton_rank(dton_work, 3) == 2);

    for (int j = 0; j < 4; ++j)
    {
        mu_assert("x0 is the one target", subst_is_target(round, j) == (j == 0));
    }
    mu_assert("the cascade leaves no counts",
              dton_work->n_counted == 0 && dton_work->claimed_in_row[0] == 0 &&
                  dton_work->claimed_in_row[1] == 0 &&
                  dton_work->claimed_in_row[2] == 0);

    dton_workspace_free(dton_work);
    free_presolver(presolver);
    PS_FREE(stgs);
    dton_lp_free(&lp);
    return 0;
}

/* A row left with two unclaimed columns is no doubleton when a substitution
   lands outside it: x0 = 1 - x1 brings x1 into r1, which stays a tripleton. */
static char *test_dton_cascade_lands_outside()
{
    // r0: x0 + x1 = 1 (x0 sparser), r1: x0 + x2 + x3 = 2, and the ranged pad
    // rows r2: x1 + x2, r3: x1 + x3 in [-100, 10] (phase 0 leaves them alone)
    double Ax[] = {1, 1, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 2, 3, 1, 2, 1, 3};
    int Ap[] = {0, 2, 5, 7, 9};
    double lhs[] = {1, 2, -100, -100};
    double rhs[] = {1, 2, 10, 10};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 4, 4, 9, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    const Matrix *A = constraints->A;

    mu_assert("status", remove_dton_eq_rows(prob) == UNCHANGED);
    mu_assert("r0 eliminated",
              HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE) &&
                  HAS_TAG(constraints->col_tags[0], C_TAG_INACTIVE));
    mu_assert("r1 active tripleton",
              !HAS_TAG(constraints->row_tags[1], R_TAG_INACTIVE) &&
                  constraints->state->row_sizes[1] == 3);
    int64_t start = A->p[1].start;
    mu_assert("r1 is -x1 + x2 + x3 = 1",
              A->i[start] == 1 && A->x[start] == -1.0 && A->i[start + 1] == 2 &&
                  A->i[start + 2] == 3 && constraints->rhs[1] == 1.0 &&
                  constraints->lhs[1] == 1.0);
    mu_assert("worklist empty", constraints->state->dton_rows->len == 0);
    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* The chosen column of a virtual doubleton may not be a target: x0 = 3 - 2 h
   turns r1 into 0.05 x1 + h = 1, the pivot veto picks h, and the row waits
   for the next round, where the first pass eliminates h. */
static char *test_dton_cascade_protected_target()
{
    // r0: x0 + 2 h = 3, r1: x0 + 0.05 x1 + 3 h = 4, and the ranged pad rows
    // r2: x1 + x2, r3: h + x4 in [-100, 10] (h = col 3 is the densest column)
    double Ax[] = {1, 2, 1, 0.05, 3, 1, 1, 1, 1};
    int Ai[] = {0, 3, 0, 1, 3, 1, 2, 3, 4};
    int Ap[] = {0, 2, 5, 7, 9};
    double lhs[] = {3, 4, -100, -100};
    double rhs[] = {3, 4, 10, 10};
    double lbs[] = {0, 0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10};
    double c[] = {1, 1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 4, 5, 9, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;

    DtonWorkspace *dton_work = dton_workspace_new(4, 5);
    dton_workspace_init(dton_work, constraints->state->work);
    iVec *dton_rows = prob->constraints->state->dton_rows;
    int worklist[8];
    size_t worklist_len = dton_rows->len;
    memcpy(worklist, dton_rows->data, worklist_len * sizeof(int));
    mu_assert("claim", dton_claim(prob, dton_work));
    dton_compose(dton_work);
    mu_assert("x0 claimed into h", dton_work->round->n_substs == 1 &&
                                       dton_claim_of(dton_work, 0)->j == 3);
    dton_cascade(prob, dton_work);
    mu_assert("r1 waits", dton_work->round->n_substs == 1 && dton_rows->len == 0);
    mu_assert("h is a target", subst_is_target(dton_work->round, 3));
    dton_workspace_free(dton_work);

    // the kernels consumed the worklist: restore it for the full call, which
    // takes two rounds and eliminates both rows
    iVec_clear_no_resize(dton_rows);
    iVec_append_array(dton_rows, worklist, worklist_len);
    mu_assert("status", remove_dton_eq_rows(prob) == UNCHANGED);
    mu_assert("both rows eliminated",
              HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE) &&
                  HAS_TAG(constraints->row_tags[1], R_TAG_INACTIVE));
    mu_assert("x0 and h eliminated",
              HAS_TAG(constraints->col_tags[0], C_TAG_INACTIVE) &&
                  HAS_TAG(constraints->col_tags[3], C_TAG_INACTIVE));
    mu_assert("x1 survives", !HAS_TAG(constraints->col_tags[1], C_TAG_INACTIVE));
    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A candidate whose unclaimed column cancels is left to the sweep: x0 = 1 - x1
   cancels x1 in r1, which becomes the singleton row x2 = 4. */
static char *test_dton_cascade_cancellation()
{
    // r0: x0 + x1 = 1 (x0 sparser), r1: x0 + x1 + x2 = 5, and the ranged pad
    // row r2: x1 + x3 in [-100, 10]
    double Ax[] = {1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 1, 0, 1, 2, 1, 3};
    int Ap[] = {0, 2, 5, 7};
    double lhs[] = {1, 5, -100};
    double rhs[] = {1, 5, 10};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 3, 4, 7, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;
    Constraints *constraints = prob->constraints;
    const Matrix *A = constraints->A;

    mu_assert("status", remove_dton_eq_rows(prob) == UNCHANGED);
    mu_assert("r0 eliminated", HAS_TAG(constraints->row_tags[0], R_TAG_INACTIVE));
    mu_assert("r1 active singleton",
              !HAS_TAG(constraints->row_tags[1], R_TAG_INACTIVE) &&
                  constraints->state->row_sizes[1] == 1 && A->i[A->p[1].start] == 2);
    mu_assert("r1 sides", constraints->lhs[1] == 4.0 && constraints->rhs[1] == 4.0);
    mu_assert("r1 on ston_rows", iVec_contains(constraints->state->ston_rows, 1));
    mu_assert("x2 survives", !HAS_TAG(constraints->col_tags[2], C_TAG_INACTIVE));
    DEBUG(run_debugger(constraints, false));

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* A cascade owner's bound transfer can contradict a bound: x0 = 3 - 2 h gives
   h <= 1.5, then r1 becomes x1 - h = 0 in the same round and x1 in [5, 10] asks
   for h >= 5. The verdict comes from the cascade record's transfer. */
static char *test_dton_cascade_infeasible_transfer()
{
    // r0: x0 + 2 h = 3, r1: x0 + x1 + h = 3, pad rows r2: x1 + x2,
    // r3: h + x3 in [-100, 10] (h = col 4)
    double Ax[] = {1, 2, 1, 1, 1, 1, 1, 1, 1};
    int Ai[] = {0, 4, 0, 1, 4, 1, 2, 3, 4};
    int Ap[] = {0, 2, 5, 7, 9};
    double lhs[] = {3, 3, -100, -100};
    double rhs[] = {3, 3, 10, 10};
    double lbs[] = {0, 5, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10, 10};
    double c[] = {1, 1, 1, 1, 1};

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, 4, 5, 9, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    Problem *prob = presolver->prob;

    // the cascade claims r1 in the first round
    DtonWorkspace *dton_work = dton_workspace_new(4, 5);
    dton_workspace_init(dton_work, prob->constraints->state->work);
    iVec *dton_rows = prob->constraints->state->dton_rows;
    int worklist[8];
    size_t worklist_len = dton_rows->len;
    memcpy(worklist, dton_rows->data, worklist_len * sizeof(int));
    mu_assert("claim", dton_claim(prob, dton_work));
    dton_compose(dton_work);
    dton_cascade(prob, dton_work);
    mu_assert("x0 and x1 claimed",
              dton_work->round->n_substs == 2 && dton_subst(dton_work, 1)->row == 1);
    dton_workspace_free(dton_work);

    // the kernels consumed the worklist: restore it for the full call
    iVec_clear_no_resize(dton_rows);
    iVec_append_array(dton_rows, worklist, worklist_len);
    mu_assert("infeasible", remove_dton_eq_rows(prob) == INFEASIBLE);

    free_presolver(presolver);
    PS_FREE(stgs);
    return 0;
}

/* Primal infeasibility ray through a cascade: x0 = 3 - 2 h and then x1 = h
   leave 2 h + x2 >= 5 and 2 h + x2 <= 2, whose certificate y = (-1, 1) must
   extend to the two owner rows so that A'y vanishes on x0 and x1. */
static char *test_dton_cascade_primal_ray()
{
    // r0: x0 + 2 h = 3, r1: x0 + x1 + h = 3, r2: x1 + h + x2 in [5, 100],
    // r3: 2 h + x2 in [-100, 2] (h = col 3; ranged so phase 0 leaves them alone)
    double Ax[] = {1, 2, 1, 1, 1, 1, 1, 1, 1, 2};
    int Ai[] = {0, 3, 0, 1, 3, 1, 2, 3, 2, 3};
    int Ap[] = {0, 2, 5, 8, 10};
    int m = 4, n = 4, nnz = 10;
    double lhs[] = {3, 3, 5, -100};
    double rhs[] = {3, 3, 100, 2};
    double lbs[] = {0, 0, 0, 0};
    double ubs[] = {10, 10, 10, 10};
    double c[] = {1, 1, 1, 1};
    ProblemData orig =
        problem_from_csr(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c);

    Settings *stgs = default_settings();
    set_settings_false(stgs);
    stgs->dton_eq = true;
    Presolver *presolver =
        new_presolver(Ax, Ai, Ap, m, n, nnz, lhs, rhs, lbs, ubs, c, stgs);
    mu_assert("presolver allocation failed", presolver != NULL);
    mu_assert("presolve reduces", run_presolver(presolver) == REDUCED);
    mu_assert("reduced dims",
              presolver->reduced_prob->m == 2 && presolver->reduced_prob->n == 2);

    double y[] = {-1.0, 1.0};
    double y_orig[] = {0, 0, 0, 0};
    postsolve_primal_infeas_ray(presolver, y, y_orig);
    mu_assert("original primal ray certificate",
              is_primal_ray_certificate(&orig, y_orig, 1e-9));
    mu_assert("owner row multipliers",
              fabs(y_orig[0] + 1.0) < 1e-12 && fabs(y_orig[1] - 1.0) < 1e-12);

    PS_FREE(stgs);
    free_presolver(presolver);
    return 0;
}

#ifdef NDEBUG
/* Release only: the two cascades at a size where a round per row would take
   minutes. */
static char *test_dton_cascade_large()
{
    DtonLP lp;
    char *msg;
    dton_staircase_build(&lp, 3000);
    msg = dton_cascade_run(&lp, 0);
    dton_lp_free(&lp);
    if (msg != 0)
    {
        return msg;
    }
    dton_hub_build(&lp, 40000);
    msg = dton_cascade_run(&lp, 40000);
    dton_lp_free(&lp);
    return msg;
}
#endif

static const char *all_tests_dton()
{
    mu_run_test(test_dton_workspace, counter_dton);
    mu_run_test(test_dton_choose_subst, counter_dton);
    mu_run_test(test_dton_claim_conflict, counter_dton);
    mu_run_test(test_dton_chain_depth2, counter_dton);
    mu_run_test(test_dton_cycle_break, counter_dton);
    mu_run_test(test_dton_pivot_large, counter_dton);
    mu_run_test(test_dton_reject_ratio, counter_dton);
    mu_run_test(test_dton_eliminate_isolated, counter_dton);
    mu_run_test(test_dton_apply_substitution, counter_dton);
    mu_run_test(test_dton_cancellation, counter_dton);
    mu_run_test(test_dton_cost_cancellation, counter_dton);
    mu_run_test(test_dton_chain_empties_matrix, counter_dton);
    mu_run_test(test_dton_chain_bounds_live, counter_dton);
    mu_run_test(test_dton_chain_bounds_live_tags, counter_dton);
    mu_run_test(test_dton_postsolve_single_link, counter_dton);
    mu_run_test(test_dton_postsolve_chain, counter_dton);
    mu_run_test(test_dton_postsolve_tree, counter_dton);
    mu_run_test(test_dton_postsolve_two_rounds, counter_dton);
    mu_run_test(test_dton_postsolve_cycle, counter_dton);
    mu_run_test(test_dton_postsolve_cancellation, counter_dton);
    mu_run_test(test_dton_free_subst, counter_dton);
    mu_run_test(test_dton_primal_ray, counter_dton);
    mu_run_test(test_dton_dual_ray, counter_dton);
    mu_run_test(test_dton_merge_relocate, counter_dton);
    mu_run_test(test_dton_merge_shrink, counter_dton);
    mu_run_test(test_dton_merge_full_presolve, counter_dton);
    mu_run_test(test_dton_postsolve_chain_rebuild_path, counter_dton);
    mu_run_test(test_dton_record_growth, counter_dton);
    mu_run_test(test_dton_cancellation_log, counter_dton);
    mu_run_test(test_dton_long_row_sweep, counter_dton);
    mu_run_test(test_dton_infeasible_transfer, counter_dton);
    mu_run_test(test_dton_infeasible_two_rows, counter_dton);
    mu_run_test(test_dton_infeasible_chain, counter_dton);
    mu_run_test(test_dton_e2e_full_settings, counter_dton);
    mu_run_test(test_dton_ston_worklist_duplicate, counter_dton);
    mu_run_test(test_dton_ineq_portfolio, counter_dton);
    mu_run_test(test_dton_ineq_sequential, counter_dton);
    mu_run_test(test_dton_ineq_not_dominated, counter_dton);
    mu_run_test(test_dton_ineq_upwards, counter_dton);
    mu_run_test(test_dton_cascade_staircase, counter_dton);
    mu_run_test(test_dton_cascade_hub, counter_dton);
    mu_run_test(test_dton_cascade_postsolve, counter_dton);
    mu_run_test(test_dton_cascade_kernel, counter_dton);
    mu_run_test(test_dton_cascade_lands_outside, counter_dton);
    mu_run_test(test_dton_cascade_protected_target, counter_dton);
    mu_run_test(test_dton_cascade_cancellation, counter_dton);
    mu_run_test(test_dton_cascade_infeasible_transfer, counter_dton);
    mu_run_test(test_dton_cascade_primal_ray, counter_dton);
#ifdef NDEBUG
    mu_run_test(test_dton_cascade_large, counter_dton);
#endif
    return 0;
}

int test_dton()
{
    const char *result = all_tests_dton();
    if (result != 0)
    {
        printf("%s\n", result);
        printf("dton: TEST FAILED!\n");
    }
    else
    {
        printf("dton: ALL TESTS PASSED\n");
    }
    printf("dton: Tests run: %d\n", counter_dton);
    return result == 0;
}

#endif // TEST_DTON_H
