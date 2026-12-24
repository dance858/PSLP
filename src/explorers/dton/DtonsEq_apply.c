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
#include "Problem.h"
#include "RowEdits.h"
#include "State.h"
#include "Tags.h"
#include "Workspace.h"
#include "radix_sort.h"

/* Phase 4 of a round: substitutes the eliminated columns in the constraints, as
   one row edit (RowEdits.h), and in the objective. */

double dton_accumulate_row(DtonWorkspace *dton_work, const Matrix *A, int row)
{
    SparseAccumulator *acc = &dton_work->acc;
    double side_shift = 0.0;

    /* substitute any eliminated column with its survivor */
    sparse_accumulator_clear(acc);
    for (int64_t ii = A->p[row].start; ii < A->p[row].end; ++ii)
    {
        int col = A->i[ii];
        double coeff = A->x[ii];
        int record_index = dton_work->substs.col_subst[col];
        if (record_index >= 0)
        {
            const DtonSubst *rec = dton_work->substs.recs + record_index;
            sparse_accumulator_add(acc, rec->target, coeff * rec->mult,
                                   DTON_ACC_MODIFIED);
            side_shift += coeff * rec->shift;
        }
        else
        {
            sparse_accumulator_add(acc, col, coeff, 0);
        }
    }
    return side_shift;
}

/* Rewrites a row of A in place. Every entry of an eliminated column moves
   onto the surviving column it is expressed in. A modified entry that
   cancelled to zero is dropped. The other entries are kept unchanged. */
static void dton_sweep_row(Problem *prob, DtonWorkspace *dton_work, int row)
{
    Constraints *constraints = prob->constraints;
    Matrix *A = constraints->A;
    RowEdits *edits = &constraints->row_edits;
    int64_t start = A->p[row].start;
    SparseAccumulator *acc = &dton_work->acc;

    double side_shift = dton_accumulate_row(dton_work, A, row);

    /* sort the row so the column indices within the row are increasing */
    sort_ints(acc->touched, (size_t) acc->n_touched, dton_work->sort_aux);

    /* write the nonzeros of the modified row back to A and log modified entries */
    int64_t write_pos = start;
    for (int ii = 0; ii < acc->n_touched; ++ii)
    {
        int col = acc->touched[ii];
        double val = acc->value[col];
        bool modified = acc->flags[col] == DTON_ACC_MODIFIED;
        bool keep = !modified || val != 0.0;
        if (keep)
        {
            A->i[write_pos] = col;
            A->x[write_pos] = val;
            ++write_pos;
        }

        /* log modified entries for updating AT later */
        if (modified)
        {
            log_col_change(edits, dton_work->col_to_target[col], row,
                           keep ? val : 0.0);
        }
    }
    finish_row_rewrite(constraints, row, (int) (write_pos - start), side_shift);
}

/* Declares the surviving columns and how many changes each can receive. */
static void dton_declare_targets(Constraints *constraints, DtonWorkspace *dton_work)
{
    const int *col_sizes = constraints->state->col_sizes;
    const DtonSubsts *substs = &dton_work->substs;
    int *col_to_target = dton_work->col_to_target;

    for (int idx = 0; idx < substs->n_recs; ++idx)
    {
        const DtonSubst *rec = substs->recs + idx;
        if (col_to_target[rec->target] < 0)
        {
            col_to_target[rec->target] = add_changed_col(constraints, rec->target);
        }
        expect_col_changes(constraints, col_to_target[rec->target],
                           col_sizes[rec->k]);
    }
}

void dton_apply(Problem *prob, DtonWorkspace *dton_work)
{
    Constraints *constraints = prob->constraints;
    const Matrix *AT = constraints->AT; /* pre-round transpose, read-only */
    const RowTag *row_tags = constraints->row_tags;
    Objective *obj = prob->obj;
    const State *state = constraints->state;
    const DtonSubsts *substs = &dton_work->substs;
    uint64_t *swept_rows = dton_work->swept_rows;

    open_row_edit(constraints);

    /* drop the owner rows. A row claimed by dton_cascade still holds the
       entries its substitutions remove. */
    for (int idx = 0; idx < substs->n_recs; ++idx)
    {
        assert(constraints->state->row_sizes[substs->recs[idx].owner] >= 2);
        drop_row(constraints, substs->recs[idx].owner);
    }

    dton_declare_targets(constraints, dton_work);
    begin_row_rewrites(constraints);

    /* mark rows that need to be updated (ie., rows with eliminated columns)
       and zero the counts of dton_cascade, which cover the same rows */
    for (int idx = 0; idx < substs->n_recs; ++idx)
    {
        int k = substs->recs[idx].k;
        for (int64_t jj = AT->p[k].start; jj < AT->p[k].end; ++jj)
        {
            int row = AT->i[jj];
            dton_work->claimed_in_row[row] = 0;
            if (!HAS_TAG(row_tags[row], R_TAG_INACTIVE))
            {
                bitmap_set(swept_rows, row);
            }
        }
    }

    /* update marked rows (this affects A but not AT) */
    int n_words = bitmap_words(dton_work->n_rows);
    for (int ii = 0; ii < n_words; ++ii)
    {
        uint64_t word = swept_rows[ii];
        swept_rows[ii] = 0;
        for (int row = 64 * ii; word != 0; ++row, word >>= 1)
        {
            if (word & 1)
            {
                dton_sweep_row(prob, dton_work, row);
            }
        }
    }

    /* substitute the eliminated columns in the objective and drop them */
    for (int ii = 0; ii < substs->n_recs; ++ii)
    {
        const DtonSubst *rec = substs->recs + substs->order[ii];
        if (col_in_P(state, rec->k))
        {
            sub_diag_var_in_obj_dton(prob, rec->k, rec->target, rec->mult,
                                     rec->shift);
        }
        else if (obj->c[rec->k] != 0.0)
        {
            sub_var_in_obj_dton(obj, rec->k, rec->target, rec->mult, rec->shift);
        }

        drop_col(constraints, rec->k);
        mark_P_row_inactive(prob, rec->k);
    }

    /* bring A transpose and the changed columns up to date */
    close_row_edit(constraints);

    const RowEdits *edits = &constraints->row_edits;
    for (int ii = 0; ii < edits->n_cols; ++ii)
    {
        dton_work->col_to_target[edits->cols[ii].col] = -1;
    }
}
