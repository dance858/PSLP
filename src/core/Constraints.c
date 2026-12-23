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
#include "Bounds.h"
#include "Debugger.h"
#include "Locks.h"
#include "Matrix.h"
#include "RowColViews.h"
#include "State.h"
#include "Workspace.h"
#include "glbopts.h"
#include "radix_sort.h"
#include "utils.h"
#include <assert.h>

Constraints *constraints_new(Matrix *A, Matrix *AT, double *lhs, double *rhs,
                             Bound *bounds, State *state, RowTag *row_tags,
                             ColTag *col_tags)
{
    Constraints *constraints = (Constraints *) ps_malloc(1, sizeof(Constraints));
    RETURN_PTR_IF_NULL(constraints, NULL);

    constraints->lhs = lhs;
    constraints->rhs = rhs;
    constraints->m = A->m;
    constraints->n = A->n;
    constraints->A = A;
    constraints->AT = AT;
    constraints->AT_slots.cap = NULL;
    constraints->AT_slots_valid = false;
    constraints->row_edits = (RowEdits) {.rebuild_frac = ROW_EDITS_REBUILD_FRAC};
    constraints->bounds = bounds;
    constraints->state = state;
    constraints->row_tags = row_tags;
    constraints->col_tags = col_tags;
    constraints->cones = NULL;
    constraints->n_cones = 0;

    return constraints;
}

void free_constraints(Constraints *constraints)
{
    if (!constraints)
    {
        return;
    }

    PS_FREE(constraints->lhs);
    PS_FREE(constraints->rhs);
    free_matrix(constraints->A);
    free_matrix(constraints->AT);
    PS_FREE(constraints->AT_slots.cap);
    PS_FREE(constraints->row_edits.cols);
    PS_FREE(constraints->row_edits.log_row);
    PS_FREE(constraints->row_edits.log_val);
    PS_FREE(constraints->bounds);
    PS_FREE(constraints->row_tags);
    PS_FREE(constraints->col_tags);
    PS_FREE(constraints->cones);
    PS_FREE(constraints);
}

void constraints_rebuild_AT(Constraints *constraints)
{
    const Work *work = constraints->state->work;
    transpose_into(constraints->A, constraints->AT, work->iwork_n_cols, work->pool);
    constraints->AT_slots_valid = false;
}

bool constraints_update_col(Constraints *constraints, int col, const int *rows,
                            const double *vals, int n)
{
    Matrix *AT = constraints->AT;
    RowSlots *slots = &constraints->AT_slots;

    /* recompute how much room each column of AT has, if a rebuild changed it */
    if (!constraints->AT_slots_valid)
    {
        if (!slots->cap)
        {
            slots->cap = (int *) ps_malloc(AT->m, sizeof(int));
            RETURN_PTR_IF_NULL(slots->cap, false);
        }
        row_slots_init(slots, AT);
        constraints->AT_slots_valid = true;
    }

    return matrix_update_row(AT, slots, col, rows, vals, n, constraints->row_tags,
                             R_TAG_INACTIVE);
}

int64_t constraints_AT_tail_len(const Constraints *constraints)
{
    if (!constraints->AT_slots_valid)
    {
        return 0;
    }
    return constraints->AT_slots.tail_next - constraints->AT_slots.tail_base;
}

void constraints_recount_col(Constraints *constraints, int col)
{
    const Matrix *AT = constraints->AT;
    State *state = constraints->state;
    int *col_sizes = state->col_sizes;
    assert(!HAS_TAG(constraints->col_tags[col], C_TAG_INACTIVE));

    int old_size = col_sizes[col];
    int new_size = row_range_length(AT->p[col]);
    col_sizes[col] = new_size;
    assert(old_size > 0);

    /* check if the column is now empty or a singleton */
    if (new_size == 0)
    {
        iVec_append(state->empty_cols, col);
    }
    else if (new_size == 1 && old_size != 1)
    {
        iVec_append(state->ston_cols, col);
    }

    /* recount the column's locks */
    RowView col_view =
        new_rowview(AT->x + AT->p[col].start, AT->i + AT->p[col].start,
                    col_sizes + col, AT->p + col, NULL, NULL, NULL, col);
    count_locks_one_column(&col_view, state->col_locks + col, constraints->row_tags);
}

bool delete_inactive_rows_from_A(Constraints *constraints)
{
    iVec *rows_to_delete = constraints->state->rows_to_delete;

    if (rows_to_delete->len == 0)
    {
        return false;
    }

    int i, row, col;
    int64_t j;
    bool is_rhs_inf, is_lhs_inf;
    int *row_sizes = constraints->state->row_sizes;
    int *col_sizes = constraints->state->col_sizes;
    Lock *locks = constraints->state->col_locks;
    Matrix *A = constraints->A;
    RowTag *row_tags = constraints->row_tags;
    RowRange *row_r = A->p;
    iVec *empty_cols = constraints->state->empty_cols;
    iVec *ston_cols = constraints->state->ston_cols;
    size_t n_empty_cols = empty_cols->len;
    size_t n_ston_cols = ston_cols->len;

    for (i = 0; i < rows_to_delete->len; ++i)
    {
        row = rows_to_delete->data[i];
        assert(row_sizes[row] != SIZE_INACTIVE_ROW);

        // skip empty rows
        if (row_sizes[row] == 0)
        {
            row_sizes[row] = SIZE_INACTIVE_ROW;
            continue;
        }

        A->nnz -= (size_t) row_sizes[row];
        row_sizes[row] = SIZE_INACTIVE_ROW;
        is_rhs_inf = HAS_TAG(row_tags[row], R_TAG_RHS_INF);
        is_lhs_inf = HAS_TAG(row_tags[row], R_TAG_LHS_INF);

        for (j = row_r[row].start; j < row_r[row].end; ++j)
        {
            col = A->i[j];
            if (col_sizes[col] == SIZE_INACTIVE_COL)
            {
                continue;
            }

            col_sizes[col]--;
            update_lock_coeff_deletion(locks + col, A->x[j], is_rhs_inf, is_lhs_inf);

            // a column that passes through size 1 on its way to 0 is listed
            // as a singleton too
            switch (col_sizes[col])
            {
                case 0:
                    iVec_append(empty_cols, col);
                    break;
                case 1:
                    iVec_append(ston_cols, col);
                    break;
            }
        }
        row_r[row].end = row_r[row].start;
    }

    // list the new empty and singleton columns in index order
    int *aux = constraints->state->work->radix_aux;
    sort_ints(empty_cols->data + n_empty_cols, empty_cols->len - n_empty_cols, aux);
    sort_ints(ston_cols->data + n_ston_cols, ston_cols->len - n_ston_cols, aux);

    iVec_clear_no_resize(rows_to_delete);
    return true;
}

void delete_inactive_rows_from_AT(Constraints *constraints)
{
    int col, shift;
    int64_t j;
    const int *row_sizes = constraints->state->row_sizes;
    const int *col_sizes = constraints->state->col_sizes;
    const ColTag *col_tags = constraints->col_tags;
    Matrix *AT = constraints->AT;
    RowRange *col_r = AT->p;

    // ------------------------------------------------------------------------
    // Process each row of AT and place coefficients contiguously in memory.
    // (Looping over rows of AT is much more cache friendly than looping over
    //  the columns of AT that change)
    // ------------------------------------------------------------------------
    for (col = 0; col < AT->m; ++col)
    {
        // skip rows of AT that haven't changed
        if (HAS_TAG(col_tags[col], C_TAG_INACTIVE) ||
            col_sizes[col] == row_range_length(col_r[col]))
        {
            continue;
        }

        assert(col_sizes[col] != SIZE_INACTIVE_COL);

        // place coefficients contiguously in memory
        shift = 0;
        for (j = col_r[col].start; j < col_r[col].end; ++j)
        {
            if (row_sizes[AT->i[j]] == SIZE_INACTIVE_ROW)
            {
                shift++;
            }
            else
            {
                AT->x[j - shift] = AT->x[j];
                AT->i[j - shift] = AT->i[j];
            }
        }

        // update end of column
        col_r[col].end -= shift;
        assert(col_r[col].start + col_sizes[col] == col_r[col].end);
    }

    AT->nnz = constraints->A->nnz;
}

void delete_inactive_rows(Constraints *constraints)
{
    if (delete_inactive_rows_from_A(constraints))
    {
        delete_inactive_rows_from_AT(constraints);
    }
}

void delete_inactive_cols_from_A_and_AT(Constraints *constraints)
{
    int i, row, col, shift;
    int64_t j;
    iVec *fixed_cols_to_delete = constraints->state->fixed_cols_to_delete;
    iVec *sub_cols_to_delete = constraints->state->sub_cols_to_delete;
    int *row_sizes = constraints->state->row_sizes;
    int *col_sizes = constraints->state->col_sizes;
    Matrix *A = constraints->A;
    const Matrix *AT = constraints->AT;
    const RowTag *row_tags = constraints->row_tags;
    RowRange *row_r = A->p;
    RowRange *col_r = AT->p;

    if (fixed_cols_to_delete->len == 0 && sub_cols_to_delete->len == 0)
    {
        constraints->AT->nnz = A->nnz;
        return;
    }

    // ------------------------------------------------------------------------
    //              Delete rows of A and update column sizes.
    // ------------------------------------------------------------------------
    for (i = 0; i < fixed_cols_to_delete->len; ++i)
    {
        col = fixed_cols_to_delete->data[i];
        col_sizes[col] = SIZE_INACTIVE_COL;

        for (j = col_r[col].start; j < col_r[col].end; ++j)
        {
            if (row_sizes[AT->i[j]] == SIZE_INACTIVE_ROW)
            {
                continue;
            }

            row_sizes[AT->i[j]]--;
        }
        col_r[col].end = col_r[col].start;
    }

    for (i = 0; i < sub_cols_to_delete->len; ++i)
    {
        col = sub_cols_to_delete->data[i];
        col_sizes[col] = SIZE_INACTIVE_COL;

        for (j = col_r[col].start; j < col_r[col].end; ++j)
        {
            if (row_sizes[AT->i[j]] == SIZE_INACTIVE_ROW)
            {
                continue;
            }

            row_sizes[AT->i[j]]--;
        }
        col_r[col].end = col_r[col].start;
    }

    // ------------------------------------------------------------------------
    // Process each row of A and place coefficients contiguously in memory.
    // ------------------------------------------------------------------------
    iVec *empty_rows = constraints->state->empty_rows;
    iVec *ston_rows = constraints->state->ston_rows;
    iVec *dton_rows = constraints->state->dton_rows;
    for (row = 0; row < A->m; ++row)
    {
        // skip rows of A that haven't changed
        if (HAS_TAG(row_tags[row], R_TAG_INACTIVE) ||
            row_sizes[row] == row_range_length(row_r[row]))
        {
            continue;
        }

        assert(row_sizes[row] != SIZE_INACTIVE_ROW &&
               !HAS_TAG(row_tags[row], R_TAG_INACTIVE));

        // check for new empty, singleton and doubleton rows
        switch (row_sizes[row])
        {
            case 0:
                assert(!iVec_contains(empty_rows, row));
                iVec_append(empty_rows, row);
                A->nnz -= (size_t) row_range_length(row_r[row]);
                row_r[row].end = row_r[row].start;
                break;
            case 1:
                assert(!iVec_contains(ston_rows, row));
                iVec_append(ston_rows, row);
                break;
            case 2:
                if (HAS_TAG(row_tags[row], R_TAG_EQ))
                {
                    assert(!iVec_contains(dton_rows, row));
                    iVec_append(dton_rows, row);
                }
                break;
        }

        // place coefficients contiguously in memory
        shift = 0;
        for (j = row_r[row].start; j < row_r[row].end; ++j)
        {
            col = A->i[j];
            if (col_sizes[col] == SIZE_INACTIVE_COL)
            {
                shift++;
            }
            else
            {
                A->x[j - shift] = A->x[j];
                A->i[j - shift] = A->i[j];
            }
        }

        // update end of row
        row_r[row].end -= shift;
        A->nnz -= (size_t) shift;
        assert(row_r[row].start + row_sizes[row] == row_r[row].end);
    }

    constraints->AT->nnz = A->nnz;
    iVec_clear_no_resize(fixed_cols_to_delete);
    iVec_clear_no_resize(sub_cols_to_delete);
}

/* Maps the cone blocks through the row map: a block shrinks to its surviving
   rows or is dropped when none survive. */
static inline void cones_shrink(Constraints *constraints, const int *row_map,
                                size_t new_n_rows)
{
    size_t n_cones = 0;
    for (size_t ii = 0; ii < constraints->n_cones; ++ii)
    {
        ConeBlock block = constraints->cones[ii];
        int dim = 0;
        for (int row = block.start; row < block.start + block.dim; ++row)
        {
            dim += row_map[row] >= 0;
        }
        /* no reduction removes a row of an OPAQUE block */
        assert(block.type != PSLP_CONE_OPAQUE || dim == block.dim);
        if (dim == 0)
        {
            continue;
        }
        assert(row_map[block.start] >= 0);
        block.start = row_map[block.start];
        block.dim = dim;
        constraints->cones[n_cones++] = block;
    }
    constraints->n_cones = n_cones;
    assert(n_cones == 0 ||
           (size_t) (constraints->cones[n_cones - 1].start +
                     constraints->cones[n_cones - 1].dim) == new_n_rows);
    (void) new_n_rows;
}

static void bounds_shrink(Bound *ptr, int *map, size_t len)
{
    for (size_t i = 0; i < len; ++i)
    {
        if (map[i] != -1)
        {
            ptr[map[i]] = ptr[i];
        }
    }
}

size_t update_column_map(const int *col_sizes, int *map, size_t n_cols)
{
    size_t col_count = 0;
    for (size_t col = 0; col < n_cols; ++col)
    {
        if (col_sizes[col] == SIZE_INACTIVE_COL)
        {
            map[col] = -1;
        }
        else
        {
            map[col] = (int) col_count++;
        }
    }

    return col_count;
}

void constraints_clean(Constraints *constraints, Mapping *map)
{
    const int *row_sizes = constraints->state->row_sizes;
    const int *col_sizes = constraints->state->col_sizes;

    size_t new_n_cols = update_column_map(col_sizes, map->cols, constraints->n);
    remove_extra_space(constraints->A, row_sizes, map->cols, new_n_cols);

    size_t new_n_rows = update_column_map(row_sizes, map->rows, constraints->m);

    cones_shrink(constraints, map->rows, new_n_rows);

    /* we don't need these for anything so no need to clean it */
#if defined(TESTING) || !defined(NDEBUG)
    // AT is only kept for the debugger; rebuild it from the compacted A (its
    // rows need not be in index order, so it cannot be compacted in place)
    free_matrix(constraints->AT);
    constraints->AT =
        transpose(constraints->A, constraints->state->work->iwork_n_cols, 0);
    constraints->AT_slots_valid = false;
    rowTagPtr_shrink(constraints->row_tags, map->rows, constraints->m);
    colTagPtr_shrink(constraints->col_tags, map->cols, constraints->n);
#endif

    dPtr_shrink(constraints->rhs, map->rows, constraints->m);
    dPtr_shrink(constraints->lhs, map->rows, constraints->m);
    bounds_shrink(constraints->bounds, map->cols, constraints->n);
    constraints->m = constraints->A->m;
    constraints->n = constraints->A->n;
}
