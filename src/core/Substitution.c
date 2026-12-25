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

#include "Substitution.h"
#include "Constraints.h"
#include "Matrix.h"
#include "Memory_wrapper.h"
#include "Problem.h"
#include "RowEdits.h"
#include "State.h"
#include "Tags.h"
#include "Workspace.h"
#include "radix_sort.h"
#include <string.h>

/* marks of subst_compose */
enum
{
    SUBST_UNSEEN,
    SUBST_ON_PATH,
    SUBST_DONE,
    SUBST_DROPPED
};

/* Number of 64-bit words in a bitmap of n_bits bits. */
static int bitmap_words(int n_bits)
{
    return (n_bits + 63) / 64;
}

/* Sets bit 'index' of a bitmap. */
static void bitmap_set(uint64_t *bits, int index)
{
    bits[index / 64] |= (uint64_t) 1 << (index % 64);
}

/* allocation but no initialization */
SubstRound *subst_round_new(size_t n_rows, size_t n_cols)
{
    SubstRound *round = (SubstRound *) ps_calloc(1, sizeof(SubstRound));
    RETURN_PTR_IF_NULL(round, NULL);
    round->n_rows = (int) n_rows;
    round->n_cols = (int) n_cols;

    round->swept_rows = (uint64_t *) ps_calloc((size_t) bitmap_words(round->n_rows),
                                               sizeof(uint64_t));
    round->acc.value = (double *) ps_malloc(n_cols, sizeof(double));
    round->acc.flags = (uint8_t *) ps_malloc(n_cols, sizeof(uint8_t));

    if (!round->swept_rows || !round->acc.value || !round->acc.flags)
    {
        subst_round_free(round);
        return NULL;
    }

    return round;
}

void subst_round_free(SubstRound *round)
{
    RETURN_IF_NULL(round);
    PS_FREE(round->substs);
    PS_FREE(round->order);
    PS_FREE(round->mark);
    PS_FREE(round->swept_rows);
    PS_FREE(round->acc.value);
    PS_FREE(round->acc.flags);
    PS_FREE(round);
}

/* no allocation but initialization */
void subst_round_init(SubstRound *round, Work *work)
{
    int n_cols = round->n_cols;
    int *subst_of_col = work->iwork1_max_nrows_ncols;
    int *col_to_target = work->iwork2_max_nrows_ncols;
    for (int k = 0; k < n_cols; ++k)
    {
        subst_of_col[k] = -1;
        col_to_target[k] = -1;
    }
    round->subst_of_col = subst_of_col;
    round->col_to_target = col_to_target;
    round->sort_aux = work->mappings->cols;
    round->n_substs = 0;
    round->n_composed = 0;
    sparse_accumulator_init(&round->acc, work->radix_aux, round->acc.value,
                            round->acc.flags, work->iwork_n_cols,
                            (size_t) round->n_cols);
}

bool subst_reserve(Constraints *constraints, SubstRound *round, size_t n)
{
    if (n <= (size_t) round->cap)
    {
        return true;
    }
    bool ok = true;
    ok &= ps_grow(&round->substs, n, sizeof(Substitution));
    ok &= ps_grow(&round->order, n, sizeof(int));
    ok &= ps_grow(&round->mark, n, sizeof(uint8_t));
    /* a changed column of the row edit is the target of a substitution */
    ok &= row_edits_reserve(constraints, n);
    if (!ok)
    {
        return false;
    }
    round->cap = (int) n;
    return true;
}

/* Stacks the substitutions from 'start' along the targets in 'path', until a
   target stays or is composed already. A target on the path closes a cycle:
   the last substitution of the path is dropped, so its column stays. Returns
   the length of the path. */
static int subst_walk(SubstRound *round, int start, int *path)
{
    const Substitution *substs = round->substs;
    uint8_t *mark = round->mark;
    int len = 0;
    int idx = start;

    while (true)
    {
        mark[idx] = SUBST_ON_PATH;
        path[len++] = idx;
        int next = round->subst_of_col[substs[idx].target];
        if (next < 0 || mark[next] == SUBST_DONE)
        {
            return len;
        }
        if (mark[next] == SUBST_ON_PATH)
        {
            mark[idx] = SUBST_DROPPED;
            round->subst_of_col[substs[idx].k] = -1;
            return len - 1;
        }
        idx = next;
    }
}

/* Expresses a substitution in the target of 'of_target', which substitutes
   its own target. */
static void subst_chain(Substitution *subst, const Substitution *of_target)
{
    double direct = subst->mult;
    subst->target = of_target->target;
    subst->mult = direct * of_target->mult;
    subst->shift = direct * of_target->shift + subst->shift;
}

/* Removes the dropped substitutions. The kept ones keep their order. */
static void subst_remove_dropped(SubstRound *round, int n_kept, int *old_index,
                                 int *new_index)
{
    Substitution *substs = round->substs;
    int out = 0;

    for (int idx = 0; idx < round->n_substs; ++idx)
    {
        if (round->mark[idx] == SUBST_DROPPED)
        {
            continue;
        }
        substs[out] = substs[idx];
        round->subst_of_col[substs[out].k] = out;
        old_index[out] = idx;
        new_index[idx] = out++;
    }
    for (int ii = 0; ii < n_kept; ++ii)
    {
        round->order[ii] = new_index[round->order[ii]];
    }
}

int subst_compose(SubstRound *round, int *old_index)
{
    Substitution *substs = round->substs;
    int *path = round->acc.touched; /* free here, and n_substs <= n_cols */
    int n_substs = round->n_substs;
    int n_kept = 0;

    memset(round->mark, SUBST_UNSEEN, (size_t) n_substs);

    for (int start = 0; start < n_substs; ++start)
    {
        if (round->mark[start] != SUBST_UNSEEN)
        {
            continue;
        }
        int len = subst_walk(round, start, path);

        /* from the end of the path: the substitution of a target, if there
           is one, is composed already */
        while (len > 0)
        {
            int idx = path[--len];
            Substitution *subst = substs + idx;
            int of_target = round->subst_of_col[subst->target];
            if (of_target >= 0)
            {
                subst_chain(subst, substs + of_target);
            }
            round->col_to_target[subst->target] = SUBST_NEW_TARGET;
            round->mark[idx] = SUBST_DONE;
            round->order[n_kept++] = idx;
        }
    }

    int n_dropped = n_substs - n_kept;
    if (n_dropped > 0)
    {
        subst_remove_dropped(round, n_kept, old_index, path);
    }
    round->n_substs = n_kept;
    round->n_composed = n_kept;
    return n_dropped;
}

double subst_accumulate_row(SubstRound *round, const Matrix *A, int row)
{
    SparseAccumulator *acc = &round->acc;
    double side_shift = 0.0;

    sparse_accumulator_clear(acc);
    for (int64_t ii = A->p[row].start; ii < A->p[row].end; ++ii)
    {
        int col = A->i[ii];
        double coeff = A->x[ii];
        int idx = round->subst_of_col[col];
        if (idx >= 0)
        {
            const Substitution *subst = round->substs + idx;
            sparse_accumulator_add(acc, subst->target, coeff * subst->mult,
                                   SUBST_ACC_MODIFIED);
            side_shift += coeff * subst->shift;
        }
        else
        {
            sparse_accumulator_add(acc, col, coeff, 0);
        }
    }
    return side_shift;
}

/* Rewrites a row of A in place. Every entry of a substituted column moves
   onto the target of the column. A modified entry that cancelled to zero is
   dropped. The other entries are kept unchanged. */
static void subst_sweep_row(Constraints *constraints, SubstRound *round, int row)
{
    Matrix *A = constraints->A;
    RowEdits *edits = &constraints->row_edits;
    int64_t start = A->p[row].start;
    SparseAccumulator *acc = &round->acc;

    double side_shift = subst_accumulate_row(round, A, row);

    /* sort the row so the column indices within the row are increasing */
    sort_ints(acc->touched, (size_t) acc->n_touched, round->sort_aux);

    /* write the nonzeros of the modified row back to A and log modified entries */
    int64_t write_pos = start;
    for (int ii = 0; ii < acc->n_touched; ++ii)
    {
        int col = acc->touched[ii];
        double val = acc->value[col];
        bool keep = subst_keeps_entry(acc, col);
        if (keep)
        {
            A->i[write_pos] = col;
            A->x[write_pos] = val;
            ++write_pos;
        }

        /* log modified entries for updating AT later */
        if (acc->flags[col] == SUBST_ACC_MODIFIED)
        {
            log_col_change(edits, round->col_to_target[col], row, keep ? val : 0.0);
        }
    }
    finish_row_rewrite(constraints, row, (int) (write_pos - start), side_shift);
}

/* Declares the targets and how many changes each can receive. */
static void subst_declare_targets(Constraints *constraints, SubstRound *round)
{
    const int *col_sizes = constraints->state->col_sizes;
    int *col_to_target = round->col_to_target;

    for (int idx = 0; idx < round->n_substs; ++idx)
    {
        const Substitution *subst = round->substs + idx;
        if (col_to_target[subst->target] == SUBST_NEW_TARGET)
        {
            col_to_target[subst->target] =
                add_changed_col(constraints, subst->target);
        }
        expect_col_changes(constraints, col_to_target[subst->target],
                           col_sizes[subst->k]);
    }
}

void subst_apply(Problem *prob, SubstRound *round)
{
    Constraints *constraints = prob->constraints;
    const Matrix *AT = constraints->AT; /* pre-round transpose, read-only */
    const RowTag *row_tags = constraints->row_tags;
    Objective *obj = prob->obj;
    const State *state = constraints->state;
    const Substitution *substs = round->substs;
    uint64_t *swept_rows = round->swept_rows;

    open_row_edit(constraints);

    /* drop the rows of the substitutions. A row pushed late still holds the
       entries that earlier substitutions remove. */
    for (int idx = 0; idx < round->n_substs; ++idx)
    {
        assert(state->row_sizes[substs[idx].row] >= 2);
        drop_row(constraints, substs[idx].row);
    }

    subst_declare_targets(constraints, round);
    begin_row_rewrites(constraints);

    /* mark the rows to rewrite, i.e. the rows with a substituted column */
    for (int idx = 0; idx < round->n_substs; ++idx)
    {
        int k = substs[idx].k;
        for (int64_t jj = AT->p[k].start; jj < AT->p[k].end; ++jj)
        {
            int row = AT->i[jj];
            if (!HAS_TAG(row_tags[row], R_TAG_INACTIVE))
            {
                bitmap_set(swept_rows, row);
            }
        }
    }

    /* rewrite the marked rows (this affects A but not AT) */
    int n_words = bitmap_words(round->n_rows);
    for (int ii = 0; ii < n_words; ++ii)
    {
        uint64_t word = swept_rows[ii];
        swept_rows[ii] = 0;
        for (int row = 64 * ii; word != 0; ++row, word >>= 1)
        {
            if (word & 1)
            {
                subst_sweep_row(constraints, round, row);
            }
        }
    }

    /* substitute the columns in the objective and drop them */
    for (int ii = round->n_substs - 1; ii >= 0; --ii)
    {
        const Substitution *subst = substs + round->order[ii];
        int k = subst->k;
        if (col_in_P(state, k))
        {
            sub_affine_diag_var_in_obj(prob, k, subst->target, subst->mult,
                                       subst->shift);
        }
        else if (obj->c[k] != 0.0)
        {
            sub_affine_var_in_obj(obj, k, subst->target, subst->mult, subst->shift);
        }

        drop_col(constraints, k);
        mark_P_row_inactive(prob, k);
        round->subst_of_col[k] = -1;
    }

    /* bring A transpose and the changed columns up to date */
    close_row_edit(constraints);

    const RowEdits *edits = &constraints->row_edits;
    for (int ii = 0; ii < edits->n_cols; ++ii)
    {
        round->col_to_target[edits->cols[ii].col] = -1;
    }
    round->n_substs = 0;
    round->n_composed = 0;
}
