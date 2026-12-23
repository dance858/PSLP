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

#include "RowEdits.h"
#include "Activity.h"
#include "Constraints.h"
#include "Debugger.h"
#include "Matrix.h"
#include "Memory_wrapper.h"
#include "Numerics.h"
#include "State.h"
#include "Tags.h"
#include "iVec.h"

bool row_edits_reserve(Constraints *constraints, size_t n)
{
    RowEdits *edits = &constraints->row_edits;
    if (n <= (size_t) edits->cap)
    {
        return true;
    }
    if (!ps_grow(&edits->cols, n, sizeof(ChangedCol)))
    {
        return false;
    }
    edits->cap = (int) n;
    return true;
}

void open_row_edit(Constraints *constraints)
{
    constraints->row_edits.n_cols = 0;
    constraints->row_edits.affected_nnz = 0.0;
}

void drop_row(Constraints *constraints, int row)
{
    Matrix *A = constraints->A;
    int *row_sizes = constraints->state->row_sizes;

    assert(!HAS_TAG(constraints->row_tags[row], R_TAG_INACTIVE));
    RESET_TAG(constraints->row_tags[row], R_TAG_INACTIVE);
    A->nnz -= (size_t) row_sizes[row];
    row_sizes[row] = SIZE_INACTIVE_ROW;
    A->p[row].end = A->p[row].start;
}

int add_changed_col(Constraints *constraints, int col)
{
    RowEdits *edits = &constraints->row_edits;
    assert(edits->n_cols < edits->cap);
    ChangedCol *changed = edits->cols + edits->n_cols;
    changed->col = col;
    changed->log_start = 0;
    changed->log_end = 0;
    edits->affected_nnz += constraints->state->col_sizes[col];
    return edits->n_cols++;
}

void expect_col_changes(Constraints *constraints, int idx, int n)
{
    RowEdits *edits = &constraints->row_edits;
    edits->cols[idx].log_end += n;
    edits->affected_nnz += n;
}

/* True if updating AT in place beats rebuilding it. */
static bool update_pays_off(const Constraints *constraints)
{
    const RowEdits *edits = &constraints->row_edits;
    size_t nnz = constraints->A->nnz;

    bool rebuild = edits->affected_nnz > edits->rebuild_frac * (double) nnz;
    size_t tail_len = (size_t) constraints_AT_tail_len(constraints);
    rebuild = rebuild || tail_len > 2 * nnz;

    return !rebuild;
}

/* Gives each changed column its log segment, sized by its log_end on entry. */
static bool log_layout(RowEdits *edits)
{
    int64_t log_len = 0;
    for (int ii = 0; ii < edits->n_cols; ++ii)
    {
        log_len += edits->cols[ii].log_end;
    }

    if (log_len > edits->log_cap)
    {
        if (!ps_grow(&edits->log_row, (size_t) log_len, sizeof(int)) ||
            !ps_grow(&edits->log_val, (size_t) log_len, sizeof(double)))
        {
            return false;
        }
        edits->log_cap = log_len;
    }

    int64_t log_start = 0;
    for (int ii = 0; ii < edits->n_cols; ++ii)
    {
        ChangedCol *changed = edits->cols + ii;
        int64_t room = changed->log_end;
        changed->log_start = log_start;
        changed->log_end = log_start;
        log_start += room;
    }
    return true;
}

void begin_row_rewrites(Constraints *constraints)
{
    RowEdits *edits = &constraints->row_edits;

    /* a failed log allocation turns the edit into a rebuild */
    edits->merge = update_pays_off(constraints) && log_layout(edits);
}

void finish_row_rewrite(Constraints *constraints, int row, int new_len,
                        double side_shift)
{
    Matrix *A = constraints->A;
    State *state = constraints->state;
    RowTag *row_tags = constraints->row_tags;
    int64_t start = A->p[row].start;
    int old_len = row_range_length(A->p[row]);

    assert(new_len <= old_len);
    A->p[row].end = start + new_len;
    state->row_sizes[row] = new_len;
    A->nnz -= (size_t) (old_len - new_len);
    DEBUG(ASSERT_INCREASING_I(A->i + start, (size_t) new_len););
    DEBUG(ASSERT_NO_ZEROS_D(A->x + start, (size_t) new_len););

    /* recompute the activity, keeping its status */
    if (new_len > 0)
    {
        Activity *act = state->activities + row;
        uint8_t old_status = act->status;
        Activity_init(act, A->x + start, A->i + start, new_len, constraints->bounds,
                      constraints->col_tags);
        act->status = old_status;
        if (old_status == NOT_ADDED && (act->n_inf_min == 0 || act->n_inf_max == 0))
        {
            act->status = ADDED;
            iVec_append(state->updated_activities, row);
        }
    }

    if (side_shift != 0.0)
    {
        if (!HAS_TAG(row_tags[row], R_TAG_LHS_INF))
        {
            constraints->lhs[row] =
                sub_cancelling(constraints->lhs[row], side_shift);
        }
        if (!HAS_TAG(row_tags[row], R_TAG_RHS_INF))
        {
            constraints->rhs[row] =
                sub_cancelling(constraints->rhs[row], side_shift);
        }
    }

    /* a row whose size did not change is already on its worklist */
    switch (new_len)
    {
        case 0:
            iVec_append(state->empty_rows, row);
            break;
        case 1:
            if (old_len != 1)
            {
                iVec_append(state->ston_rows, row);
            }
            break;
        case 2:
            if (HAS_TAG(row_tags[row], R_TAG_EQ) && old_len != 2)
            {
                iVec_append(state->dton_rows, row);
            }
            break;
        default:
            break;
    }
}

void drop_col(Constraints *constraints, int col)
{
    Matrix *AT = constraints->AT;

    assert(!HAS_TAG(constraints->col_tags[col], C_TAG_INACTIVE));
    RESET_TAG(constraints->col_tags[col], C_TAG_INACTIVE);
    constraints->state->col_sizes[col] = SIZE_INACTIVE_COL;
    AT->p[col].end = AT->p[col].start;
}

/* Applies the change log to AT. False if AT runs out of room; a partial update
   is harmless because the rebuild only reads A. */
static bool update_changed_cols(Constraints *constraints)
{
    const RowEdits *edits = &constraints->row_edits;

    for (int ii = 0; ii < edits->n_cols; ++ii)
    {
        const ChangedCol *changed = edits->cols + ii;
        if (!constraints_update_col(constraints, changed->col,
                                    edits->log_row + changed->log_start,
                                    edits->log_val + changed->log_start,
                                    (int) (changed->log_end - changed->log_start)))
        {
            return false;
        }
    }

    constraints->AT->nnz = constraints->A->nnz;
    return true;
}

void close_row_edit(Constraints *constraints)
{
    RowEdits *edits = &constraints->row_edits;

    edits->merge = edits->merge && update_changed_cols(constraints);
    if (!edits->merge)
    {
        constraints_rebuild_AT(constraints);
    }
    assert(constraints->AT->nnz == constraints->A->nnz);

    for (int ii = 0; ii < edits->n_cols; ++ii)
    {
        constraints_recount_col(constraints, edits->cols[ii].col);
    }
}
