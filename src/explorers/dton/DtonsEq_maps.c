/*
 * Copyright 2025-2026 Daniel Cederberg
 *
 * This file is part of the PSLP project (LP Presolver).
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 *     http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#include "Bounds.h"
#include "Constraints.h"
#include "CoreTransformations.h"
#include "DtonsEq_internal.h"
#include "Matrix.h"
#include "Memory_wrapper.h"
#include "Numerics.h"
#include "Postsolver.h"
#include "Problem.h"
#include "State.h"
#include "Tags.h"

/* Decides which of the two entries of a doubleton equality row to
   substitute. Returns the index (0 or 1). We prefer the sparser column,
   unless the coefficient of the sparser column is much smaller than the
   other one */
int dton_choose_subst(const double *row_vals, int col_size0, int col_size1)
{
    double a_abs = ABS(row_vals[0]);
    double b_abs = ABS(row_vals[1]);

    /* equal sizes: the column with the larger absolute value */
    if (col_size0 == col_size1)
    {
        return (a_abs > b_abs) ? 0 : 1;
    }

    int sparse = (col_size0 < col_size1) ? 0 : 1;
    double sparse_abs = (sparse == 0) ? a_abs : b_abs;
    double dense_abs = (sparse == 0) ? b_abs : a_abs;

    /* numerical stability */
    if (sparse_abs < DTON_PIVOT_RATIO * dense_abs)
    {
        return 1 - sparse;
    }
    return sparse;
}

/* Which entry (0 or 1) of a doubleton equality row to substitute, or -1 when
   the row cannot be eliminated. A row whose coefficients differ by more than
   1 / DTON_REJECT_RATIO is not eliminated. A column absent from P is always
   preferred. A column in P is substituted only when the other column is in P
   too and its row of P is a positive diagonal alone that folds into the other
   column's diagonal without fill-in (sub0/sub1). */
int dton_choose_subst_qp(const double *row_vals, int col_size0, int col_size1,
                         bool in_P0, bool in_P1, bool sub0, bool sub1)
{
    double abs0 = ABS(row_vals[0]);
    double abs1 = ABS(row_vals[1]);
    if (MIN(abs0, abs1) < DTON_REJECT_RATIO * MAX(abs0, abs1))
    {
        return -1;
    }
    if (in_P0 != in_P1)
    {
        return in_P0 ? 1 : 0;
    }
    if (!in_P0 || (sub0 && sub1))
    {
        return dton_choose_subst(row_vals, col_size0, col_size1);
    }
    if (!sub0 && !sub1)
    {
        return -1;
    }
    return sub0 ? 0 : 1;
}

bool dton_reserve_claims(Problem *prob, DtonWorkspace *dton_work, size_t n)
{
    if (n <= (size_t) dton_work->round->cap)
    {
        return true;
    }
    return ps_grow(&dton_work->claims, n, sizeof(DtonClaim)) &&
           subst_reserve(prob->constraints, dton_work->round, n);
}

void dton_P_flags(const Problem *prob, int col0, int col1, bool *in_P, bool *sub)
{
    const State *state = prob->constraints->state;
    const int *P_row_sizes = state->P_row_sizes;
    const Matrix *P = prob->obj->P;

    in_P[0] = col_in_P(state, col0);
    in_P[1] = col_in_P(state, col1);
    sub[0] = false;
    sub[1] = false;
    if (in_P[0] && in_P[1])
    {
        /* only symmetry is checked on input, so a diagonal is not given */
        double diagonal; /* not used here */
        sub[0] = diagonal_only_P_entry(P, P_row_sizes, col0, &diagonal) &&
                 P_row_has_diagonal(P, P_row_sizes, col1);
        sub[1] = diagonal_only_P_entry(P, P_row_sizes, col1, &diagonal) &&
                 P_row_has_diagonal(P, P_row_sizes, col0);
    }
}

/* For every doubleton equality row, choose one column to substitute. If the chosen
   column is already claimed by another row, the row is deferred to the next round:
   the deferred rows are the ones left on the worklist. */
bool dton_claim(Problem *prob, DtonWorkspace *dton_work)
{
    Constraints *constraints = prob->constraints;
    const Matrix *A = constraints->A;
    const double *rhs = constraints->rhs;
    const State *state = constraints->state;
    const int *row_sizes = state->row_sizes;
    const int *col_sizes = state->col_sizes;
    iVec *dton_rows = state->dton_rows;
    SubstRound *round = dton_work->round;
    size_t n_rows = dton_rows->len;
    size_t n_deferred = 0;

    int i, col0, col1, subst;

    /* every worklist row claims at most one column */
    if (!dton_reserve_claims(prob, dton_work, n_rows))
    {
        iVec_clear_no_resize(dton_rows);
        return false;
    }

    for (size_t ii = 0; ii < n_rows; ++ii)
    {
        i = dton_rows->data[ii];

        /* a row that used to be a doubleton might have been modified */
        if (row_sizes[i] < 2)
        {
            continue;
        }

        assert(row_sizes[i] == 2 && row_range_length(A->p[i]) == 2 &&
               constraints->lhs[i] == rhs[i] && !IS_ABS_INF(rhs[i]) &&
               HAS_TAG(constraints->row_tags[i], R_TAG_EQ) &&
               !HAS_TAG(constraints->row_tags[i], R_TAG_INACTIVE));

        const int *cols = A->i + A->p[i].start;
        const double *vals = A->x + A->p[i].start;
        col0 = cols[0];
        col1 = cols[1];

        assert(!HAS_TAG(constraints->col_tags[col0] | constraints->col_tags[col1],
                        C_TAG_INACTIVE));

        bool in_P[2], sub[2];
        dton_P_flags(prob, col0, col1, in_P, sub);
        subst = dton_choose_subst_qp(vals, col_sizes[col0], col_sizes[col1], in_P[0],
                                     in_P[1], sub[0], sub[1]);

        /* the row cannot be eliminated, or the col this row wants to
           substitute is already claimed by another row */
        if (subst < 0 || round->subst_of_col[cols[subst]] >= 0)
        {
            dton_rows->data[n_deferred++] = i;
            continue;
        }
        int k = cols[subst];
        int j = cols[1 - subst];
        double aik = vals[subst];
        double aij = vals[1 - subst];

        /* x_k = (rhs - aij * x_j) / aik, and another row may claim x_j */
        int idx = subst_push(round, k, j, i, -aij / aik, rhs[i] / aik);
        dton_work->claims[idx] = (DtonClaim){j, aik, aij, rhs[i]};
    }
    dton_rows->len = n_deferred;
    return true;
}

/* Composes the substitutions of the claims and renumbers the claims with them.
   A cycle is broken by dropping one of its claims, see subst_compose.
   That row stays in the problem and is no doubleton after the round: its other
   column is substituted along the rest of the cycle, which ends at the column
   of the dropped claim. */
void dton_compose(DtonWorkspace *dton_work)
{
    SubstRound *round = dton_work->round;
    int *old_index = dton_work->cand_rows; /* free until dton_cascade */

    if (subst_compose(round, old_index) == 0)
    {
        return;
    }
    for (int idx = 0; idx < round->n_substs; ++idx)
    {
        dton_work->claims[idx] = dton_work->claims[old_index[idx]];
    }
}

/* Transfers the bounds of the claimed column x_k onto its stay column x_j
   through the doubleton row of the claim, aij * x_j + aik * x_k = rhs, given
   in column order for the postsolve record. INFEASIBLE when a transferred
   bound contradicts the bounds of x_j. A huge transferred bound is kept: it
   replaces the bound of x_k, so it is not redundant. */
static PresolveStatus dton_transfer_bounds_claim(Constraints *constraints, int i,
                                                 int k, const DtonClaim *claim)
{
    int j = claim->j;
    double aij = claim->aij;
    double aik = claim->aik;
    const Bound *bound_k = constraints->bounds + k;
    ColTag col_tag_k = constraints->col_tags[k];
    int cols[2] = {k < j ? k : j, k < j ? j : k};
    double vals[2] = {k < j ? aik : aij, k < j ? aij : aik};

    assert(aij != 0 && aik != 0);
    bool same_sign = (aik * aij > 0.0);
    PresolveStatus status = UNCHANGED;

    if (!HAS_TAG(col_tag_k, C_TAG_LB_INF))
    {
        double bound = sub_cancelling(claim->rhs, aik * bound_k->lb) / aij;
        status = same_sign ? update_ub_with_row(constraints, j, bound, i, cols, vals,
                                                2 HUGE_BOUND_IS_OK)
                           : update_lb_with_row(constraints, j, bound, i, cols, vals,
                                                2 HUGE_BOUND_IS_OK);
        RETURN_IF_INFEASIBLE(status);
    }

    if (!HAS_TAG(col_tag_k, C_TAG_UB_INF))
    {
        double bound = sub_cancelling(claim->rhs, aik * bound_k->ub) / aij;
        status = same_sign ? update_lb_with_row(constraints, j, bound, i, cols, vals,
                                                2 HUGE_BOUND_IS_OK)
                           : update_ub_with_row(constraints, j, bound, i, cols, vals,
                                                2 HUGE_BOUND_IS_OK);
    }
    return status;
}

/* Transfers the bounds of each column claimed by dton_claim onto its stay
   column, one doubleton row at a time and a column before its stay column: a
   composed transfer would break dual complementarity on chains. A column
   claimed by dton_cascade transfers in dton_record instead. INFEASIBLE at the
   first contradicting transfer. */
PresolveStatus dton_transfer_bounds(Problem *prob, DtonWorkspace *dton_work)
{
    Constraints *constraints = prob->constraints;
    const SubstRound *round = dton_work->round;

    /* the order of the round, backwards */
    for (int ii = round->n_composed - 1; ii >= 0; --ii)
    {
        int idx = round->order[ii];
        const Substitution *subst = round->substs + idx;
        PresolveStatus status = dton_transfer_bounds_claim(
            constraints, subst->row, subst->k, dton_work->claims + idx);
        RETURN_IF_INFEASIBLE(status);
    }
    return UNCHANGED;
}

/* Postsolve records, three per eliminated column k with owner row i and
   survivor s: ADDED_ROWS(i, column k, aik), SUB_COL_DTON(k, s, mult, shift)
   and DELETED_ROW(i, c_k / aik). Replayed in reverse they give x_k and
       y_i = (c_k - sum_{r != i} a_rk y_r) / a_ik.
   The sum needs y of the owner rows that held k, so the columns are emitted
   in the order of the round. A column in P adds P_kk x_k / a_ik to y_i through
   a DELETED_ROW_ZK record, saved first and hence replayed last. */
PresolveStatus dton_record(Problem *prob, DtonWorkspace *dton_work)
{
    Constraints *constraints = prob->constraints;
    const Matrix *AT = constraints->AT; /* pre-round transpose */
    const double *c = prob->obj->c;     /* pre-round objective */
    const Matrix *P = prob->obj->P;     /* pre-round, NULL for an LP */
    const State *state = constraints->state;
    const SubstRound *round = dton_work->round;
    PostsolveInfo *info = state->postsolve_info;

    for (int ii = 0; ii < round->n_substs; ++ii)
    {
        int idx = round->order[ii];
        const Substitution *subst = round->substs + idx;
        int k = subst->k;
        int i = subst->row;
        double aik = dton_work->claims[idx].aik;

        /* a claim of dton_cascade transfers its bounds here, see
           dton_transfer_bounds */
        if (idx >= round->n_composed)
        {
            PresolveStatus status = dton_transfer_bounds_claim(
                constraints, i, k, dton_work->claims + idx);
            RETURN_IF_INFEASIBLE(status);
        }

        const int *rows = AT->i + AT->p[k].start;
        const double *col_vals = AT->x + AT->p[k].start;
        int len = row_range_length(AT->p[k]);

#ifndef NDEBUG
        /* Every row of the pre-round column is active. */
        for (int jj = 0; jj < len; ++jj)
        {
            assert(!HAS_TAG(constraints->row_tags[rows[jj]], R_TAG_INACTIVE));
        }
#endif

        /* row k of P is its positive diagonal alone, see dton_choose_subst_qp */
        if (col_in_P(state, k))
        {
            assert(state->P_row_sizes[k] == 1 && P->i[P->p[k].start] == k);
            save_retrieval_deleted_row_zk(info, i, k, aik, P->x[P->p[k].start]);
        }
        save_retrieval_added_rows(info, i, rows, col_vals, (size_t) len, aik);
        save_retrieval_sub_col_dton(info, k, subst->target, subst->mult,
                                    subst->shift);
        save_retrieval_deleted_row(info, i, c[k] / aik);
    }
    return UNCHANGED;
}
