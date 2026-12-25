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

#include "Constraints.h"
#include "DtonsEq_internal.h"
#include "Matrix.h"
#include "Numerics.h"
#include "Problem.h"
#include "State.h"
#include "Tags.h"

/* Phase 2b of a round. A row that subst_apply would turn into a doubleton
   equality is claimed in this round instead of the next one. */

/* Column k is eliminated this round. Every row holding k loses one more
   column, so the row's count of claimed columns grows by one. A row that is
   left with exactly two unclaimed columns and is an equality joins the
   candidates. The count never shrinks, so a row joins at most once. A row
   that gets its first count joins counted_rows. */
static void dton_walk_column(DtonWorkspace *dton_work,
                             const Constraints *constraints, int k, int *n_cand)
{
    const Matrix *AT = constraints->AT; /* pre-round transpose */
    const int *row_sizes = constraints->state->row_sizes;
    const RowTag *row_tags = constraints->row_tags;
    int *claimed_in_row = dton_work->claimed_in_row;

    for (int64_t jj = AT->p[k].start; jj < AT->p[k].end; ++jj)
    {
        int s = AT->i[jj];
        assert(!HAS_TAG(row_tags[s], R_TAG_INACTIVE));
        if (claimed_in_row[s]++ == 0)
        {
            dton_work->counted_rows[dton_work->n_counted++] = s;
        }
        if (row_sizes[s] - claimed_in_row[s] == 2 && HAS_TAG(row_tags[s], R_TAG_EQ))
        {
            dton_work->cand_rows[(*n_cand)++] = s;
        }
    }
}

/* Claims row s if the round's substitutions turn it into a doubleton equality
   whose chosen column can be eliminated this round. Returns the index of the new
   substitution, or -1 when the row waits for the next round. */
static int dton_cascade_claim(Problem *prob, DtonWorkspace *dton_work, int s)
{
    Constraints *constraints = prob->constraints;
    const Matrix *A = constraints->A;
    const int *col_sizes = constraints->state->col_sizes;
    SubstRound *round = dton_work->round;
    SparseAccumulator *acc = &round->acc;

    assert(constraints->lhs[s] == constraints->rhs[s] &&
           !IS_ABS_INF(constraints->rhs[s]));

    /* the row as the round leaves it: a doubleton keeps two entries */
    double side_shift = subst_accumulate_row(round, A, s);
    int cols[2];
    int n_kept = 0;
    for (int ii = 0; ii < acc->n_touched; ++ii)
    {
        int col = acc->touched[ii];
        if (subst_keeps_entry(acc, col))
        {
            if (n_kept < 2)
            {
                cols[n_kept] = col;
            }
            n_kept++;
        }
    }
    if (n_kept != 2)
    {
        return -1;
    }
    if (cols[0] > cols[1])
    {
        int tmp = cols[0];
        cols[0] = cols[1];
        cols[1] = tmp;
    }
    double vals[2] = {acc->value[cols[0]], acc->value[cols[1]]};
    double rhs = constraints->rhs[s] - side_shift;

    bool in_P[2], sub[2];
    dton_P_flags(prob, cols[0], cols[1], in_P, sub);
    int subst = dton_choose_subst_qp(vals, col_sizes[cols[0]], col_sizes[cols[1]],
                                     in_P[0], in_P[1], sub[0], sub[1]);

    /* The chosen column must be unclaimed and no target of the round, since the
       postsolve reads it from the pre-round transpose. */
    if (subst < 0 || round->subst_of_col[cols[subst]] >= 0 ||
        subst_is_target(round, cols[subst]))
    {
        return -1;
    }
    int k = cols[subst];
    int j = cols[1 - subst];
    assert(acc->flags[k] == 0); /* pristine coefficient */

    if (round->n_substs == round->cap &&
        !dton_reserve_claims(prob, dton_work, 2 * (size_t) round->cap))
    {
        return -1;
    }

    /* x_k = (rhs - aij * x_j) / aik, and x_j stays. The row held columns of
       earlier claims, so this one comes after them in the order of the round. */
    double aik = vals[subst];
    double aij = vals[1 - subst];
    int idx = subst_push_late(round, k, j, s, -aij / aik, rhs / aik);
    dton_work->claims[idx] = (DtonClaim){j, aik, aij, rhs};
    return idx;
}

void dton_cascade(Problem *prob, DtonWorkspace *dton_work)
{
    Constraints *constraints = prob->constraints;
    const int *row_sizes = constraints->state->row_sizes;
    const SubstRound *round = dton_work->round;
    int n_cand = 0;

    for (int idx = 0; idx < round->n_composed; ++idx)
    {
        dton_walk_column(dton_work, constraints, round->substs[idx].k, &n_cand);
    }

    while (n_cand > 0)
    {
        int s = dton_work->cand_rows[--n_cand];
        /* the count may have grown since the row was stacked */
        if (row_sizes[s] - dton_work->claimed_in_row[s] != 2)
        {
            continue;
        }
        int idx = dton_cascade_claim(prob, dton_work, s);
        if (idx >= 0)
        {
            dton_walk_column(dton_work, constraints, round->substs[idx].k, &n_cand);
        }
    }

    /* the counts are zero between cascades */
    for (int ii = 0; ii < dton_work->n_counted; ++ii)
    {
        dton_work->claimed_in_row[dton_work->counted_rows[ii]] = 0;
    }
    dton_work->n_counted = 0;
}
