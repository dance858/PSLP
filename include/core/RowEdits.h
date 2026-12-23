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

#ifndef CORE_ROW_EDITS_H
#define CORE_ROW_EDITS_H

/* The row-edit transaction of Constraints. An edit runs in this order:
     open_row_edit
     drop_row              for every row that leaves
     add_changed_col       for every column that stays but changes, then
     expect_col_changes    for the number of changes it can receive
     begin_row_rewrites
     log_col_change        for every changed entry of a changed column, and
     finish_row_rewrite    for every rewritten row, rows in increasing order
     drop_col              for every column that leaves
     close_row_edit */

#include <assert.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
struct Constraints;

/* An edit rebuilds AT when it affects more than this share of nnz. */
#define ROW_EDITS_REBUILD_FRAC 0.25

/* A changed column and its segment [log_start, log_end) of the change log. */
typedef struct ChangedCol
{
    int col;
    int64_t log_start;
    int64_t log_end;
} ChangedCol;

typedef struct RowEdits
{
    ChangedCol *cols; /* [cap] changed columns, readable after the close */
    int n_cols;
    int cap;

    /* change log: one (row, value) per changed entry, value 0 if removed */
    int *log_row;
    double *log_val;
    int64_t log_cap;

    double affected_nnz; /* entries of the columns that change or receive changes */
    bool merge;          /* AT is updated in place, not rebuilt */
    double rebuild_frac; /* ROW_EDITS_REBUILD_FRAC, a field for the tests */
} RowEdits;

/* Makes room for n changed columns per edit. False if the allocation fails. */
bool row_edits_reserve(struct Constraints *constraints, size_t n);

void open_row_edit(struct Constraints *constraints);

/* Removes an active row from A. Its entries leave AT at the close. */
void drop_row(struct Constraints *constraints, int row);

/* Declares a changed column, once per column. Returns its index. */
int add_changed_col(struct Constraints *constraints, int col);

/* Declares that changed column 'idx' can receive n more changes. */
void expect_col_changes(struct Constraints *constraints, int idx, int n);

/* Decides whether the edit updates AT in place or rebuilds it. */
void begin_row_rewrites(struct Constraints *constraints);

/* The entry of changed column 'idx' in 'row' is now 'val' (0 if removed). */
static inline void log_col_change(RowEdits *edits, int idx, int row, double val)
{
    if (!edits->merge)
    {
        return;
    }
    int64_t pos = edits->cols[idx].log_end++;
    assert(pos < edits->log_cap);
    edits->log_row[pos] = row;
    edits->log_val[pos] = val;
}

/* The caller has written the new_len entries of 'row' into A. Updates its
   size, activity and worklists and subtracts side_shift from its sides. */
void finish_row_rewrite(struct Constraints *constraints, int row, int new_len,
                        double side_shift);

/* Removes an active column that no row holds after the edit. */
void drop_col(struct Constraints *constraints, int col);

/* Updates AT and the size, worklists and locks of every changed column. */
void close_row_edit(struct Constraints *constraints);

#endif // CORE_ROW_EDITS_H
