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

#ifndef CORE_TRANSFORMATIONS_H
#define CORE_TRANSFORMATIONS_H

#include "PSLP_status.h"
#include "Postsolver.h"
#include "Tags.h"
#include "debug_macros.h"
#include "glbopts.h"
#include "iVec.h"
#include <assert.h>

struct Constraints;
struct Problem;
struct Lock;
struct Activity;
struct RowView;
struct ConstColView;
struct ConstRowView;
struct Matrix;
struct Bound;

/* Fixes a column to 'val' if the fixing is feasible with respect to its bounds.
   If not, it returns INFEASIBLE without modifying anything. The column must be
   non-empty. Empty columns are fixed by remove_empty_cols. */
PresolveStatus fix_col(struct Problem *prob, int col, double val);

/* Fixes a variable to infinity and marks the constraints it appears in as
   inactive. Only valid for a variable with a zero objective coefficient that
   does not appear in P. */
void fix_col_to_negative_inf(struct Problem *prob, int col);
void fix_col_to_positive_inf(struct Problem *prob, int col);

// These should not be called with large values of new_lb or new_ub.
// 'row' is the row that causes the bound change.
PresolveStatus update_lb(struct Constraints *constraints, int col, double new_lb,
                         int row HUGE_BOUND_PARAM);
PresolveStatus update_ub(struct Constraints *constraints, int col, double new_ub,
                         int row HUGE_BOUND_PARAM);

/* Same as update_lb and update_ub, with the causing row given as (row_cols,
   row_vals, row_len) instead of read from A, for a caller whose view of the
   row differs from A. */
PresolveStatus update_lb_with_row(struct Constraints *constraints, int col,
                                  double new_lb, int row, const int *row_cols,
                                  const double *row_vals,
                                  size_t row_len HUGE_BOUND_PARAM);
PresolveStatus update_ub_with_row(struct Constraints *constraints, int col,
                                  double new_ub, int row, const int *row_cols,
                                  const double *row_vals,
                                  size_t row_len HUGE_BOUND_PARAM);

/* Gives an inequality row its new sides after parallel rows have been merged
   into it. lhs_row (rhs_row) is the row the new lhs (rhs) comes from, scaled
   by lhs_ratio (rhs_ratio), or -1 when that side does not change. Returns
   INFEASIBLE when the resulting sides cross by more than the tolerance. The
   row becomes an equality when they coincide or cross within the tolerances,
   and is then appended to the doubleton rows if it has two entries. Updates
   the locks and saves one postsolve record per changed side. */
PresolveStatus change_sides_of_ineq(struct RowView *row, double new_lhs, int lhs_row,
                                    double lhs_ratio, double new_rhs, int rhs_row,
                                    double rhs_ratio, struct Lock *locks,
                                    iVec *dton_rows,
                                    struct PostsolveInfo *postsolve_info);

/* True when fixing column col anywhere inside an interval of the given width
   is negligible for every row the column appears in. */
bool is_fixing_negligible(const struct Constraints *constraints, int col,
                          double width);

/* Uses activities of a row to deduce if a variable is implied free. */
bool implied_free_from_above_by_row(double Aik, const struct ConstRowView *row,
                                    double lb, double ub, ColTag col_tag,
                                    const struct Activity *act,
                                    const ColTag *col_tags,
                                    const struct Bound *bounds);
bool implied_free_from_below_by_row(double Aik, const struct ConstRowView *row,
                                    double lb, double ub, ColTag col_tag,
                                    const struct Activity *act,
                                    const ColTag *col_tags,
                                    const struct Bound *bounds);

/* Checks if the upper or lower bound of a column is implied free by any of the
   constraints it appears in. */
bool is_ub_implied_free(const struct ConstColView *col, struct Activity *activities,
                        const double *lhs, const double *rhs, const RowTag *row_tags,
                        const struct Matrix *A, const ColTag *col_tags,
                        const struct Bound *bounds);
bool is_lb_implied_free(const struct ConstColView *col, struct Activity *activities,
                        const double *lhs, const double *rhs, const RowTag *row_tags,
                        const struct Matrix *A, const ColTag *col_tags,
                        const struct Bound *bounds);

static inline void set_col_to_fixed(int col, ColTag *col_tag,
                                    iVec *fixed_cols_to_delete)
{
    assert(!HAS_TAG(*col_tag, C_TAG_INACTIVE));
    UPDATE_TAG(*col_tag, C_TAG_FIXED);
    iVec_append(fixed_cols_to_delete, col);
}

static inline void set_row_to_inactive(int row, RowTag *row_tag,
                                       iVec *rows_to_delete, PostsolveInfo *info,
                                       double val)
{
    assert(!HAS_TAG(*row_tag, (R_TAG_INACTIVE | R_TAG_CONE)));
    iVec_append(rows_to_delete, row);

    // very important that we use UPDATE_TAG here instead of RESET_TAG,
    // since the old infinity flags are needed for updating the locks
    // correctly when the row is deleted.
    UPDATE_TAG(*row_tag, R_TAG_INACTIVE);

    save_retrieval_deleted_row(info, row, val);
}

static inline void set_col_to_substituted(int col, ColTag *col_tag,
                                          iVec *substituted_cols_to_delete)
{
    assert(!HAS_TAG(*col_tag, C_TAG_INACTIVE));
    UPDATE_TAG(*col_tag, C_TAG_SUBSTITUTED);
    iVec_append(substituted_cols_to_delete, col);
}

#endif // CORE_TRANSFORMATIONS_H
