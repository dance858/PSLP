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

#ifndef CONSTRAINTS_H
#define CONSTRAINTS_H

#include <stdbool.h>

#include "PSLP_API.h"
#include "RowEdits.h"
#include "RowSlots.h"
#include "Tags.h"
#include <stddef.h>
#include <stdint.h>

// forward declarations
struct State;
struct Mapping;
struct Matrix;
struct Bound;

typedef struct Constraints
{
    // left and right hand sides for each row
    double *lhs;
    double *rhs;
    size_t m; // number of constraints
    size_t n; // number of variables
    RowTag *row_tags;
    ColTag *col_tags;

    // CSR representations of A and A transpose. CSR representation of A
    // transpose is basically CSC representation of A.
    struct Matrix *A;
    struct Matrix *AT;

    /* room of each column in AT, invalid after AT is rebuilt */
    RowSlots AT_slots;
    bool AT_slots_valid;

    /* the row-edit transaction, see RowEdits.h */
    RowEdits row_edits;

    // bounds for each variable
    struct Bound *bounds;

    // the constraints must update internal data structures
    struct State *state;

    // cone blocks on the last rows (owned)
    ConeBlock *cones;
    size_t n_cones;
} Constraints;

/* Constructor and destructor */
Constraints *constraints_new(struct Matrix *A, struct Matrix *AT, double *lhs,
                             double *rhs, struct Bound *bounds, struct State *state,
                             RowTag *row_tags, ColTag *col_tags);
void free_constraints(Constraints *constraints);

/* Cleans the problem and removes free space from eg. rows or variables that
   have been deleted. For example, after this function, the pointers lhs and rhs
   only contain active rows, and the pointer bounds contain bounds only for
   active variables.

   After this call, 'mappings' contains the mapping from the old indices to the
   new indices for both rows and columns. For example, if mapping->rows[3] = 2,
   then row 3 in the old problem is now row 2 in the new problem. If
   mapping->rows[1] = -1, then row 1 in the old problem has been removed. */
void constraints_clean(Constraints *constraints, struct Mapping *mappings);

/* This function processes the list of deleted rows.
   1. It updates col sizes and the list of empty and singleton columns.
   2. The row size of a deleted row is set to SIZEINACTIVEROW.
   3. It updates locks. */
void delete_inactive_rows(Constraints *constraints);

/* The two halves of delete_inactive_rows. The first empties the rows in A,
   updates column sizes, locks and the lists of empty and singleton columns,
   and clears the list of deleted rows. It returns false when the list was
   empty. Until the second half runs, AT still holds the coefficients of the
   deleted rows, so a column of AT may be longer than its column size. The
   second half removes them. */
bool delete_inactive_rows_from_A(Constraints *constraints);
void delete_inactive_rows_from_AT(Constraints *constraints);

/* This function processes the lists of fixed/substituted columns.
    1. It updates A and AT.
    1. It updates row sizes and the lists of empty/ston rows.
    2. The column size of a deleted column is set to SIZEINACTIVECOL.

    Note that it only updates interal data structures that are
    immediately linked to A and AT. In other words, it does not update
    the lhs or rhs, or activities etc.

    This function clears the lists of fixed and substituted columns to
    delete.
*/
void delete_inactive_cols_from_A_and_AT(Constraints *constraints);

/* Rebuilds AT from A. */
void constraints_rebuild_AT(Constraints *constraints);

/* Applies n changes (rows ascending, value 0 deletes) to a column of AT and
   drops its entries in inactive rows. If it returns false the column is
   untouched and the caller must rebuild AT. */
bool constraints_update_col(Constraints *constraints, int col, const int *rows,
                            const double *vals, int n);

/* Number of entries used in AT's spare tail. */
int64_t constraints_AT_tail_len(const Constraints *constraints);

/* Updates the size, worklists and locks of an active column from AT. */
void constraints_recount_col(Constraints *constraints, int col);

#ifdef TESTING
size_t update_column_map(const int *col_sizes, int *map, size_t n_cols);
#endif

#endif // CONSTRAINTS_H
