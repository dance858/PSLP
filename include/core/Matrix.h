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

#ifndef SPARSE_LA_MATRIX_H
#define SPARSE_LA_MATRIX_H

#include <assert.h>
#include <limits.h>
#include <stdbool.h>
#include <stdint.h>

#include "debug_macros.h"
#include "thread_pool.h"

struct RowView;

typedef struct
{
    int64_t start;
    int64_t end;
} RowRange;

/* A row has at most one entry per column, whose IDs fit in int. The
   absolute positions of its first and last entries can be much larger. */
static inline int row_range_length(RowRange range)
{
    int64_t length = range.end - range.start;
    assert(length >= 0 && length <= INT_MAX);
    return (int) length;
}

static inline int csr_row_length(CsrOffsets offsets, size_t row)
{
    return row_range_length(
        (RowRange) {csr_offset(offsets, row), csr_offset(offsets, row + 1)});
}

// Sparse matrix in CSR format with an explicit range per row. The rows can be
// stored in any order.
typedef struct Matrix
{
    size_t m;
    size_t n;
    int64_t nnz;
    size_t n_alloc;

    int *i;
    RowRange *p;
    double *x;
} Matrix;

/* Constructs a matrix from CSR input (Ax, Ai, Ap); explicit zeros are
   dropped. */
Matrix *matrix_new(const double *Ax, const int *Ai, const int *Ap, size_t n_rows,
                   size_t n_cols, int64_t nnz);

/* Like matrix_new(), but the entries are copied and the explicit zeros
   dropped on the pool, in ranges of rows. The result equals that of
   matrix_new(). */
Matrix *matrix_new_parallel(const double *Ax, const int *Ai, CsrOffsets offsets,
                            size_t n_rows, size_t n_cols, int64_t nnz,
                            ThreadPool *pool);

/* True if A is square and exactly symmetric (A_kl and A_lk both present with
   the same value). Rows must be sorted. */
bool matrix_is_symmetric(const Matrix *A);

/* True if (Ai, Ap) is a valid n_rows x n_cols CSR structure with nnz entries:
   Ap[0] == 0, Ap non-decreasing, Ap[n_rows] == nnz, and every row has strictly
   increasing column indices in [0, n_cols). Works on the raw input arrays, so
   it can run before a matrix is built. Not called by the presolver yet (see the
   input-validation issue); covered by test_Matrix.h. */
bool matrix_valid_csr_input(const int *Ai, const int *Ap, size_t n_rows,
                            size_t n_cols, int64_t nnz);
/* Drops the explicit zeros of a matrix whose rows are stored in index order. */
void matrix_remove_explicit_zeros(Matrix *A);

// Allocates a matrix with the given dimensions and room for nnz entries.
Matrix *matrix_alloc(size_t n_rows, size_t n_cols, int64_t nnz);

/* Allocates an empty n by n matrix where row k has room for one entry, at
   position k, so that a diagonal can be filled in without moving any row. */
Matrix *matrix_alloc_diagonal(size_t n);

/* Adds v to entry (k, k) of a matrix from matrix_alloc_diagonal, creating it
   in its reserved position if row k is empty. */
void matrix_add_to_diagonal(Matrix *M, int k, double v);

/* Returns the transpose of A with room for 'tail' spare entries after its
   rows, or NULL on failure. */
Matrix *transpose(const Matrix *A, int *work_n_cols, size_t tail);

/* Like transpose(), but writes into AT's existing allocation, which must have
   the transposed dimensions and room for A->nnz entries. A large matrix is
   transposed on 'pool' (see transpose_parallel) unless it is NULL. */
void transpose_into(const Matrix *A, Matrix *AT, int *work_n_cols, ThreadPool *pool);

/* Like transpose(), but large matrices are transposed on the pool: every
   thread owns a range of columns of A, scans A and moves the entries of its
   own columns. The result equals that of transpose(). 'pool' may be NULL. */
Matrix *transpose_parallel(const Matrix *A, int *work_n_cols, size_t tail,
                           ThreadPool *pool);

// frees all allocated memory
void free_matrix(Matrix *A);

/* Removes 'col' from a row. Updates the length of the row, but not column
   sizes. It is assumed  that col exists in the row. */
void remove_coeff(struct RowView *row, int col);

void count_rows(const Matrix *A, int *row_sizes);

/*
When the presolving is finished we want to remove all redundant space, i.e.
the inactive rows (marked SIZE_INACTIVE_ROW in row_sizes).

It may also be beneficial to remove the space associated with inactive
rows/inactive variables in the middle of the presolving process. In this
case we must keep track of inactive rows/columns that are deleted, since
the corresponding rows must also be removed from other data structures
(eg. rowSize, stonRows, rowActivities etc).

The column indices are renumbered through col_idxs_map at the end of the
function (columns[j] = colsmap[columns[j]]). Assumes the rows are stored in
index order.
*/
void remove_extra_space(Matrix *A, const int *row_sizes, const int *col_idxs_map,
                        size_t new_n_cols);

void print_row_starts(const RowRange *row_ranges, size_t len);

#ifdef TESTING
Matrix *random_matrix_new(size_t n_rows, size_t n_cols, double density);

// replace_row_A assumes the matrix has sufficient with space to shift
// rows; otherwise it throws an assertion
void replace_row_A(Matrix *A, int row, double ratio, double *new_vals, int *cols_new,
                   int new_len);

#endif

#endif // SPARSE_LA_MATRIX_H
