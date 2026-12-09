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

/* Maps a primal-dual point of the original problem to the reduced problem
   (the inverse direction of postsolve), e.g. to warm start a solver on the
   reduced problem. The public entry point is 'map_original_sol_to_reduced' in
   PSLP_API.h; the core replay of the recorded reductions is
   'postsolver_map_to_reduced', declared in Postsolver.h. With a fold the
   records live in the folded problem, so the point is folded first. */

#include "Constraints.h"
#include "Memory_wrapper.h"
#include "Numerics.h"
#include "PSLP_API.h"
#include "PSLP_stats.h"
#include "Postsolver.h"
#include "Problem.h"
#include "RowDifferencing.h"
#include "State.h"
#include "Workspace.h"
#include "dVec.h"
#include "fold_postsolve.h"
#include "glbopts.h"
#include "iVec.h"
#include "u16Vec.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

void postsolver_map_to_reduced(const PostsolveInfo *info, const int *col_map,
                               const int *row_map, size_t n_cols_orig,
                               size_t n_rows_orig, const double *x, const double *y,
                               double *x_work, double *y_work, double *x_red,
                               double *y_red)
{
    int64_t n_reductions = (int64_t) info->type->len;
    const ReductionType *reductions = info->type->data;
    const int *indices = info->indices->data;
    const double *vals = info->vals->data;
    const int64_t *starts = info->starts->data;
    bool map_primal = (x_red != NULL);
    bool map_dual = (y_red != NULL);
    assert(n_reductions == (int64_t) info->starts->len - 1);
    assert(!map_primal || (x != NULL && x_work != NULL));
    assert(!map_dual || (y != NULL && y_work != NULL));

    if (map_primal)
    {
        memcpy(x_work, x, n_cols_orig * sizeof(double));
    }

    if (map_dual)
    {
        memcpy(y_work, y, n_rows_orig * sizeof(double));
    }

    // Each recorded reduction is undone by 'postsolver_run' using an affine
    // update of (x, y). Here we apply the inverse of these updates in the order
    // the reductions were made, but only for reductions that modify a row or
    // column that survives in the reduced problem. Removed rows and columns are
    // dropped by the maps at the end, and z is not mapped at all since the
    // caller recomputes it from the reduced problem data. Reductions that
    // shrink the admissible sign of a surviving row's multiplier (EQ_TO_INEQ,
    // SIDE_RELAXED) project the multiplier onto that sign.
    for (int64_t t = 0; t < n_reductions; ++t)
    {
        ReductionType type = reductions[t];
        int64_t start = starts[t];
        int64_t len = starts[t + 1] - start;

        if (type == PARALLEL_COL)
        {
            // (xj, xk) was replaced by x_new = xj + ratio * xk
            if (map_primal)
            {
                ParallelColRecord r =
                    decode_parallel_col(indices + start, vals + start, len);
                x_work[r.j] += r.ratio * x_work[r.k];
            }
        }
        else if (type == PARALLEL_ROW)
        {
            // parallel row j (ai = ratio * aj) was removed in favour of row i.
            // Since ai^T yi + aj^T yj = ai^T (yi + yj / ratio), the multiplier
            // of row j is transferred to row i.
            if (map_dual)
            {
                ParallelRowRecord r =
                    decode_parallel_row(indices + start, vals + start, len);
                y_work[r.i] += y_work[r.j] / r.ratio;
                y_work[r.j] = 0.0;
            }
        }
        else if (type == EQ_TO_INEQ)
        {
            // postsolve does yi += ck / aik, so the inverse is yi -= ck / aik,
            // which equals -zk / aik. If zk sits on the bound of xk that presolve
            // dropped as implied, this has the sign the reduced one-sided row
            // forbids. That multiplier has no counterpart in the reduced problem;
            // it belongs on the bounds of the other columns of the row (which sit
            // at their bounds whenever the implied bound is attained), and
            // recomputing z_red from y_red puts it there. Projecting yi onto the
            // admissible sign is exactly that redistribution.
            if (map_dual)
            {
                EqToIneqRecord r =
                    decode_eq_to_ineq(indices + start, vals + start, len);
                double val = y_work[r.row] - r.val;
                y_work[r.row] = (r.sign > 0) ? MAX(val, 0.0) : MIN(val, 0.0);
            }
        }
        else if (type == SIDE_RELAXED)
        {
            // a finite side of row i was dropped as implied by the column
            // bounds. A multiplier sitting on that side is a nonnegative
            // combination of those bounds (which are attained whenever the side
            // is active), so it belongs on the bounds of the row's columns in
            // the reduced problem; recomputing z_red from y_red puts it there.
            // Projecting yi onto the sign the surviving side admits is exactly
            // that redistribution. It must happen even if row i is removed
            // later: a later PARALLEL_ROW record may transfer y_work[i] to
            // another row.
            if (map_dual)
            {
                SideRelaxedRecord r =
                    decode_side_relaxed(indices + start, vals + start, len);
                y_work[r.row] =
                    (r.sign > 0) ? MAX(y_work[r.row], 0.0) : MIN(y_work[r.row], 0.0);
            }
        }
        else if (type == ADDED_ROW)
        {
            // row i was added to other rows to eliminate a column. Postsolve
            // adjusts yi, but row i itself is always removed afterwards (see
            // DtonsEq.c and SimpleReductions.c), so there is nothing to map.
            assert(row_map[decode_added_row(indices + start, vals + start, len).i] ==
                   -1);
        }
        else if (type == ADDED_ROWS)
        {
            assert(
                row_map[decode_added_rows(indices + start, vals + start, len).i] ==
                -1);
        }
        else if (type == LHS_CHANGE || type == RHS_CHANGE)
        {
            // the transfer of the removed row's multiplier is captured by the
            // PARALLEL_ROW record that follows
        }
        else if (type == FIXED_COL || type == FIXED_COL_INF || type == SUB_COL ||
                 type == SUB_COL_DTON || type == DELETED_ROW ||
                 type == DELETED_ROW_ZK)
        {
            // only affects a removed row or column
        }
        else if (type == BOUND_CHANGE_NO_ROW || type == BOUND_CHANGE_THE_ROW)
        {
            // bound changes do not touch A, so (x, y) carry over unchanged
        }
        else
        {
            assert(false);
        }
    }

    if (map_primal)
    {
        for (size_t i = 0; i < n_cols_orig; ++i)
        {
            if (col_map[i] != -1)
            {
                x_red[col_map[i]] = x_work[i];
            }
        }
    }

    if (map_dual)
    {
        for (size_t i = 0; i < n_rows_orig; ++i)
        {
            if (row_map[i] != -1)
            {
                y_red[row_map[i]] = y_work[i];
            }
        }
    }
}

/* z = c - A^T y for the reduced problem. This assumes an LP; for a QP the term
   P x is missing, which is why 'map_original_sol_to_reduced' refuses QPs. */
static void compute_reduced_dual_slack(double *z, const Matrix *A,
                                       const double *cost, const double *y)
{
    if (A->n > 0) memcpy(z, cost, A->n * sizeof(double));

    for (size_t i = 0; i < A->m; ++i)
    {
        for (int64_t p = A->p[i].start; p < A->p[i].end; ++p)
        {
            z[A->i[p]] -= A->x[p] * y[i];
        }
    }
}

bool map_original_sol_to_reduced(Presolver *presolver, const double *x,
                                 const double *y, double *x_red, double *y_red,
                                 double *z_red)
{
    const Constraints *constraints = presolver->prob->constraints;
    State *data = constraints->state;
    const Mapping *maps = data->work->mappings;
    const FoldMaps *fold_maps = data->work->fold_maps;
    const RowDifferencing *row_differencing = data->work->row_differencing;
    const ProblemData *reduced_prob = presolver->reduced_prob;
    const bool has_reduced =
        get_reduced_problem64(presolver) || (reduced_prob && reduced_prob->Ap);
    size_t n_cols_orig = presolver->stats->n_cols_original;
    size_t n_rows_orig = presolver->stats->n_rows_original;
    /* the dimensions the records live in; the original ones without a fold */
    size_t n_cols_fold = presolver->stats->n_cols_folded;
    size_t n_rows_fold = presolver->stats->n_rows_folded;
    size_t n_fold = n_cols_fold + n_rows_fold;
    double *work;

    /* 'stats' survives 'free_presolver_reduced_problem', unlike the reduced P */
    if (presolver->stats->Pnnz_original > 0 || presolver->stats->Pnnz_reduced > 0)
    {
        PSLP_FAIL_MSG(presolver->stgs, "map_original_sol_to_reduced is not "
                                       "supported for QPs yet");
        return false;
    }

    /* an output needs its input */
    assert(!x_red || x);
    assert(!y_red || y);
    assert(!z_red || y_red);

    if (!x_red && !y_red)
    {
        return true;
    }

    // scratch space for the replay and, with a fold, for the folded point (we
    // do not use presolver->sol or the folded scratch of postsolve since they
    // may hold a solution obtained by postsolve)
    size_t n_work = n_fold * (fold_maps ? 2 : 1) + 1;
    work = (double *) ps_malloc(
        n_work + (row_differencing && y_red ? n_rows_orig : 0), sizeof(double));
    if (!work)
    {
        PSLP_FAIL_MSG(presolver->stgs,
                      "out of memory in map_original_sol_to_reduced");
        return false;
    }

    if (row_differencing && y_red)
    {
        // the fold and the records live in the problem with differenced rows
        double *y_diff = work + n_work;
        memcpy(y_diff, y, n_rows_orig * sizeof(double));
        row_differencing_map_duals(row_differencing, y_diff);
        y = y_diff;
    }

    if (fold_maps)
    {
        // x averaged over each column class, y summed over each row class
        double *x_fold = work + n_fold;
        double *y_fold = x_fold + n_cols_fold;
        fold_map_to_folded(fold_maps, (int) n_rows_orig, (int) n_cols_orig, x, y,
                           x_red ? x_fold : NULL, y_red ? y_fold : NULL);
        x = x_fold;
        y = y_fold;
    }

    postsolver_map_to_reduced(data->postsolve_info, maps->cols, maps->rows,
                              n_cols_fold, n_rows_fold, x, y, work,
                              work + n_cols_fold, x_red, y_red);
    PS_FREE(work);

    // project onto the (possibly tightened) bounds of the reduced problem. The
    // bounds are gone after 'free_presolver_reduced_problem', in which case
    // x_red is returned unprojected.
    if (x_red && has_reduced)
    {
        for (size_t j = 0; j < constraints->A->n; ++j)
        {
            x_red[j] = MIN(MAX(x_red[j], constraints->bounds[j].lb),
                           constraints->bounds[j].ub);
        }
    }

    if (!z_red)
    {
        return true;
    }

    if (!has_reduced)
    {
        // The reduced problem data was released by
        // 'free_presolver_reduced_problem', so z_red cannot be computed.
        PSLP_FAIL_MSG(presolver->stgs,
                      "map_original_sol_to_reduced cannot compute z_red after "
                      "free_presolver_reduced_problem");
        return false;
    }

    compute_reduced_dual_slack(z_red, constraints->A, presolver->prob->obj->c,
                               y_red);
    return true;
}
