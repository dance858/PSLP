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
#include "Primal_propagation.h"
#include "Activity.h"
#include "Bounds.h"
#include "Constraints.h"
#include "CoreTransformations.h"
#include "Debugger.h"
#include "Matrix.h"
#include "Numerics.h"
#include "Problem.h"
#include "RowColViews.h"
#include "SimpleReductions.h"
#include "State.h"
#include "Workspace.h"
#include "radix_sort.h"
#include "utils.h"
#include <float.h>

/* Bound on the rounding error of side - activity, where the activity is the
   min activity (min_side) or the max activity over the finite bounds. The
   factor counts len rounding steps for the sum plus a few for the subtraction,
   the division and the shift by the bound. */
static double row_err(const ConstRowView *row, const Bound *bounds, bool min_side,
                      double side)
{
    double s = 0.0;

    for (int j = 0; j < *row->len; ++j)
    {
        const Bound *b = bounds + row->cols[j];
        double used = ((row->vals[j] > 0) == min_side) ? b->lb : b->ub;

        if (isfinite(used))
        {
            s += ABS(row->vals[j] * used);
        }
    }

    return (*row->len + 6) * DBL_EPSILON * (ABS(side) + s);
}

/* Loosens an implied bound by the rounding error of the row, so that rounding
   never makes it tighter than the exact bound. The error is computed once per
   row and cached in *err (negative means not computed yet). Integral bounds
   are kept as they are.

   'other' is the opposite bound of the column (INF when there is none). When
   it lies within the rounding error of the implied bound, the two cannot be
   told apart and 'other' is returned, so that the column gets fixed. This is
   the only case in which propagation fixes a column whose implied bound does
   not reach the opposite bound. */
static inline double widen_implied_bound(double implied, double Aik, double *err,
                                         const ConstRowView *row,
                                         const Bound *bounds, bool min_side,
                                         double side, double other)
{
    if (*err < 0)
    {
        *err = row_err(row, bounds, min_side, side);
    }

    if (IS_INTEGRAL(implied))
    {
        return implied;
    }

    double margin = *err / ABS(Aik);
    if (implied - margin <= other && other <= implied + margin)
    {
        return other;
    }

    return implied + (min_side ? *err : -*err) / Aik;
}

/* Tightening a finite bound walks the column to update the activity of every
   row in it. A sweep can tighten the same bound many times, so these walks
   can cost far more than the matrix has non-zeros. Once they have cost more
   than PROP_RECOMPUTE_BUDGET times the non-zeros, updating has become more
   expensive than recomputing every activity once, and the sweep switches:
   a finite tightening only stores the bound and remembers the column, each
   row computes its activities from the bounds when it is propagated, and
   all activities are recomputed at the end of the sweep. The min and max of
   the stored activities are not maintained in between. A sweep that never
   switches runs as before. */
#ifndef PROP_RECOMPUTE_BUDGET
#define PROP_RECOMPUTE_BUDGET 1
#endif

typedef struct PropCtx
{
    bool finite;      // also tighten finite bounds
    bool recompute;   // the sweep has switched
    size_t work;      // column entries walked by finite tightenings
    size_t budget;    // the switch happens when work exceeds it
    size_t n_changed; // columns with a CHANGED tag, kept in work->iwork_n_cols
} PropCtx;

/* Called after a bound of col was tightened. Updates the activities of its
   rows (vals, rows, len), or after the switch only remembers the column. */
static inline void bound_tightened(PropCtx *ctx, Constraints *constraints, int col,
                                   ColTag *cTag, const double *vals, const int *rows,
                                   size_t len, double old_bound, double new_bound,
                                   bool was_finite, bool lower)
{
    State *state = constraints->state;

    if (was_finite && ctx->recompute)
    {
        if (!HAS_TAG(*cTag, C_TAG_LB_CHANGED | C_TAG_UB_CHANGED))
        {
            state->work->iwork_n_cols[ctx->n_changed++] = col;
        }
        UPDATE_TAG(*cTag, lower ? C_TAG_LB_CHANGED : C_TAG_UB_CHANGED);
        return;
    }

    update_activities_bound_change(state->activities, constraints->A,
                                   constraints->bounds, vals, rows, (int) len,
                                   old_bound, new_bound, was_finite, lower,
                                   state->updated_activities HUGE_BOUND_IS_NOT_OK);
    if (was_finite)
    {
        ctx->work += len;
        ctx->recompute = ctx->work > ctx->budget;
    }
}

/* Queues the rows of the columns whose bounds changed after the switch, like
   update_activities_bound_change does: a row whose valid activity a change
   alters is propagated in this sweep if it has not been yet, and otherwise
   in the next round. */
static void queue_rows_of_changed_cols(Constraints *constraints, PropCtx *ctx)
{
    State *state = constraints->state;
    const Matrix *AT = constraints->AT;
    const int *cols = state->work->iwork_n_cols;

    for (size_t ii = 0; ii < ctx->n_changed; ++ii)
    {
        ColTag *cTag = constraints->col_tags + cols[ii];
        bool lb_changed = HAS_TAG(*cTag, C_TAG_LB_CHANGED);
        bool ub_changed = HAS_TAG(*cTag, C_TAG_UB_CHANGED);
        REMOVE_TAG(*cTag, C_TAG_LB_CHANGED | C_TAG_UB_CHANGED);

        for (int64_t jj = AT->p[cols[ii]].start; jj < AT->p[cols[ii]].end; ++jj)
        {
            Activity *act = state->activities + AT->i[jj];

            // a lower bound enters the min activity when the coefficient is
            // positive, an upper bound when it is negative
            bool pos = AT->x[jj] > 0;
            bool min_altered = pos ? lb_changed : ub_changed;
            bool max_altered = pos ? ub_changed : lb_changed;

            if ((act->n_inf_min == 0 && min_altered) ||
                (act->n_inf_max == 0 && max_altered))
            {
                if (act->status == NOT_ADDED)
                {
                    act->status = ADDED;
                    iVec_append(state->updated_activities, AT->i[jj]);
                }
                else if (act->status == PROPAGATED_THIS_ROUND)
                {
                    act->status = PROPAGATE_NEXT_ROUND;
                    iVec_append(state->updated_activities, AT->i[jj]);
                }
            }
        }
    }
    ctx->n_changed = 0;
}

static PresolveStatus update_lb_within_propagation(double new_lb, double *lb,
                                                   double ub, int col, ColTag *cTag,
                                                   Problem *prob, void *context)
{
    PropCtx *ctx = (PropCtx *) context;
    assert(!IS_ABS_INF(new_lb) && !HAS_TAG(*cTag, C_TAG_INACTIVE));
    assert((HAS_TAG(*cTag, C_TAG_LB_INF) || new_lb >= *lb) && !IS_HUGE(new_lb));

    bool is_ub_inf = HAS_TAG(*cTag, C_TAG_UB_INF);
    bool is_lb_inf = HAS_TAG(*cTag, C_TAG_LB_INF);

    Constraints *constraints = prob->constraints;
    const Matrix *AT = constraints->AT;
    const double *vals = AT->x + AT->p[col].start;
    const int *rows = AT->i + AT->p[col].start;
    size_t len = (size_t) row_range_length(AT->p[col]);

    // -----------------------------------------------------------------------
    // If ub is finite we compare it to the new lower bound (we check for
    // infeasibility and if the lower bound is so close to the ub that we
    // can fix the variable).
    // -----------------------------------------------------------------------
    if (!is_ub_inf)
    {
        assert(ABS(ub) != -INF);

        // check for infeasibility
        if (IS_INFEAS_GT(new_lb, ub))
        {
            return INFEASIBLE;
        }

        // The variable is fixed when its bounds meet up to rounding (see also
        // widen_implied_bound), or when fixing it inside the remaining interval
        // is negligible for every row it appears in.
        if (new_lb >= ub || IS_EQUAL_REL(new_lb, ub) ||
            is_fixing_negligible(constraints, col, ub - new_lb))
        {
            save_retrieval_bound_change_no_row(constraints->state->postsolve_info,
                                               col, new_lb, ub, false);

            // doing this later would make the postsolve more elegant
            fix_col(prob, col, ub);
            return REDUCED;
        }
    }

    // -----------------------------------------------------------------------
    //  We always tighten infinite bounds, and like Gurobi we reject too small
    //  bound changes.
    // -----------------------------------------------------------------------
    if (is_lb_inf || (ctx->finite && (new_lb - *lb > FEAS_TOL * 1e4) &&
                      (new_lb - *lb > 1e-2 * ABS(*lb))))
    {
        REMOVE_TAG(*cTag, C_TAG_LB_INF);

        double old_bound = *lb;
        *lb = new_lb;

        bound_tightened(ctx, constraints, col, cTag, vals, rows, len, old_bound,
                        new_lb, !is_lb_inf, true);

        save_retrieval_bound_change_no_row(constraints->state->postsolve_info, col,
                                           new_lb, ub, false);

        return REDUCED;
    }

    return UNCHANGED;
}

static PresolveStatus update_ub_within_propagation(double new_ub, double *ub,
                                                   double lb, int col, ColTag *cTag,
                                                   Problem *prob, void *context)
{
    PropCtx *ctx = (PropCtx *) context;
    assert(!IS_ABS_INF(new_ub) && !HAS_TAG(*cTag, C_TAG_INACTIVE));
    assert((HAS_TAG(*cTag, C_TAG_UB_INF) || new_ub <= *ub) && !IS_HUGE(new_ub));

    bool is_lb_inf = HAS_TAG(*cTag, C_TAG_LB_INF);
    bool is_ub_inf = HAS_TAG(*cTag, C_TAG_UB_INF);

    Constraints *constraints = prob->constraints;
    const Matrix *AT = constraints->AT;
    const double *vals = AT->x + AT->p[col].start;
    const int *rows = AT->i + AT->p[col].start;
    size_t len = (size_t) row_range_length(AT->p[col]);

    // -----------------------------------------------------------------------
    // If lb is finite we compare it to the new upper bound (we check for
    // infeasibility and if the upper bound is so close to the lb that we
    // can fix the variable).
    // -----------------------------------------------------------------------
    if (!is_lb_inf)
    {
        assert(ABS(lb) != -INF);

        if (IS_INFEAS_LT(new_ub, lb))
        {
            return INFEASIBLE;
        }

        // same conditions as for the lower bound
        if (new_ub <= lb || IS_EQUAL_REL(new_ub, lb) ||
            is_fixing_negligible(constraints, col, new_ub - lb))
        {
            save_retrieval_bound_change_no_row(constraints->state->postsolve_info,
                                               col, new_ub, lb, true);

            /// doing this later would make the postsolve more elegant
            fix_col(prob, col, lb);
            return REDUCED;
        }
    }

    // -----------------------------------------------------------------------
    //  We always tighten infinite bounds, and like Gurobi we reject too small
    //  bound changes.
    // -----------------------------------------------------------------------
    if (is_ub_inf || (ctx->finite && (*ub - new_ub > FEAS_TOL * 1e4) &&
                      (*ub - new_ub > 1e-2 * ABS(*ub))))
    {
        REMOVE_TAG(*cTag, C_TAG_UB_INF);

        double old_bound = *ub;
        *ub = new_ub;

        bound_tightened(ctx, constraints, col, cTag, vals, rows, len, old_bound,
                        new_ub, !is_ub_inf, false);

        save_retrieval_bound_change_no_row(constraints->state->postsolve_info, col,
                                           new_ub, lb, true);

        return REDUCED;
    }

    return UNCHANGED;
}

/* Bound tightening based on the right-hand side of the
   constraint.

    Bound tightening can occur in several scenarios:
 1) the RHS is finite and the min activity is valid (ie. when
    nInfMin == 0). In this case every variable in the constraint
    is a candidate for bound tightening.
 2) the RHS is finite and nInfMin == 1. In this case only the variable
    contributing with the infinite bound is a candidate for bound
    tightening.
 3) If the RHS is infinite, and the max activity is valid, and
    there is one variable contributing with an infinite bound to the
    min activity, then we may be able to tight the finite bound of
    the variable contributing the infinite bound.

    This function does not directly update act, but it may be updated
    by other functions called by this function.
*/
static inline PresolveStatus
bound_tightening_single_row_rhs(const ConstRowView *row, const Activity *act,
                                Problem *problem, Bound *bounds, ColTag *col_tags,
                                void *arg1, BoundUpdater updater_lb,
                                BoundUpdater updater_ub, int *num_of_bounds_changed)
{
    int j = 1;
    int k = -1;
    double Aik = INF;
    double implied_ub, implied_lb, implied_bound, min_act;
    PresolveStatus status = UNCHANGED;
    PresolveStatus temp_status = UNCHANGED;
    bool is_rhs_inf = HAS_TAG(*row->tag, R_TAG_RHS_INF);
    bool is_lb_inf = false;
    bool is_ub_inf = false;
    bool is_col_inactive = false;

    // ------------------------------------------------------------------
    // Case 1: assume RHS is finite and the min activity is valid. Then
    //         the following bounds are valid for every xk in row i:
    //         * if aik > 0: xk <= lb[k] + (rhs[i] - minAct) / aik
    //         * if aik < 0: xk >= ub[k] + (rhs[i] - minAct) / aik.
    // ------------------------------------------------------------------
    if (!is_rhs_inf && act->n_inf_min == 0)
    {
        assert(!IS_ABS_INF(*row->rhs) && !IS_ABS_INF(act->min));
        double err = -1.0; /* computed at the first candidate bound */

        for (j = 0; j < *row->len; ++j)
        {
            k = row->cols[j];

            // In primal propagation this might happen: suppose row 1 is forcing
            // and fixes x1. Assume that x1 appears in row 2. When we loop
            // through row 2
            //  we want to skip x1.
            if (HAS_TAG(col_tags[k], C_TAG_INACTIVE))
            {
                continue;
            }

            Aik = row->vals[j];

            // --------------------------------------------------------------------
            // if Aik > 0 we might be able to tighten the upper bound if
            // implied bound is tighter (and not too large)
            // --------------------------------------------------------------------
            if (Aik > 0)
            {
                assert(!IS_ABS_INF(bounds[k].lb) &&
                       !HAS_TAG(col_tags[k], C_TAG_LB_INF));
                implied_ub = bounds[k].lb + (*row->rhs - act->min) / Aik;
                is_ub_inf = HAS_TAG(col_tags[k], C_TAG_UB_INF);

                if ((is_ub_inf || implied_ub < bounds[k].ub) && !IS_HUGE(implied_ub))
                {
                    implied_ub =
                        widen_implied_bound(implied_ub, Aik, &err, row, bounds, true,
                                            *row->rhs, bounds[k].lb);
                }

                if ((is_ub_inf || implied_ub < bounds[k].ub) && !IS_HUGE(implied_ub))
                {
                    temp_status =
                        updater_ub(implied_ub, &(bounds[k].ub), bounds[k].lb, k,
                                   col_tags + k, problem, arg1);

                    if (temp_status == REDUCED)
                    {
                        (*num_of_bounds_changed)++;
                    }

                    status |= temp_status;
                }
            }
            // ---------------------------------------------------------------------
            // if Aik < 0 we might be able to tighten the lower bound if
            // implied bound is tighter (and not too large)
            // ---------------------------------------------------------------------
            else
            {
                assert(Aik < 0 && !IS_ABS_INF(bounds[k].ub));
                assert(!HAS_TAG(col_tags[k], C_TAG_UB_INF));

                implied_lb = bounds[k].ub + (*row->rhs - act->min) / Aik;
                is_lb_inf = HAS_TAG(col_tags[k], C_TAG_LB_INF);

                if ((is_lb_inf || implied_lb > bounds[k].lb) && !IS_HUGE(implied_lb))
                {
                    implied_lb =
                        widen_implied_bound(implied_lb, Aik, &err, row, bounds, true,
                                            *row->rhs, bounds[k].ub);
                }

                if ((is_lb_inf || implied_lb > bounds[k].lb) && !IS_HUGE(implied_lb))
                {
                    temp_status =
                        updater_lb(implied_lb, &(bounds[k].lb), bounds[k].ub, k,
                                   col_tags + k, problem, arg1);

                    if (temp_status == REDUCED)
                    {
                        (*num_of_bounds_changed)++;
                    }

                    status |= temp_status;
                }
            }
        }
    }
    // -----------------------------------------------------------------------------
    // Case 2: assume RHS is finite and nInfMin = 1. Let xk be the variable
    //         contributing with the infinite bound. Then the following bounds
    //         are valid for xk:
    // * if aik > 0: xk <= (rhs[i] - \sum_{j != k} aij xj) / aik
    //                  <= (rhs[i] - \sum_{j != k : aij > 0} aij lb[j]
    //                             - \sum_{j != k : aij < 0} aij ub[j]) / aik
    //
    // * if aik < 0: xk >= (rhs[i] - \sum_{j \neq k} a_ij xj) / aik
    //                  >= (rhs[i] - \sum_{j != k : aij > 0} aij lb[j]
    //                             - \sum_{j != k : aij < 0} aij ub[j]) / aik
    //
    // Case 3: assume RHS is infinite, that the max activity is valid and
    //         nInfMin = 1. Let xk be the variable contributing with the
    //         infinite bound.
    //     * if aik > 0, then lb[k] = -inf and ub[k] < inf. The following bound
    //       is valid: xk <= (maxAct - minAct) / aik
    //     * if aik < 0, then ub[k] = inf and lb[k] > -inf. The following bound
    //       is valid: xk >= (maxAct - minAct) / aik.
    // -----------------------------------------------------------------------------
    else if ((!is_rhs_inf || act->n_inf_max == 0) && act->n_inf_min == 1)
    {
        // find the variable contributing with the infinite bound
        for (j = 0; j < *row->len; ++j)
        {
            Aik = row->vals[j];
            k = row->cols[j];
            is_lb_inf = HAS_TAG(col_tags[k], C_TAG_LB_INF);
            is_ub_inf = HAS_TAG(col_tags[k], C_TAG_UB_INF);
            is_col_inactive = HAS_TAG(col_tags[k], C_TAG_INACTIVE);

            if (((Aik > 0 && is_lb_inf) || (Aik < 0 && is_ub_inf)) &&
                !is_col_inactive)
            {
                break;
            }
        }

        assert(j != *row->len && Aik != 0 && !is_col_inactive);

        // ------------------------------------------------------------------------------
        // compute an implied bound and use it if it is tighter
        // ------------------------------------------------------------------------------
        min_act =
            compute_min_act_one_tag(row->vals, row->cols, *row->len, bounds, k);
        assert((is_rhs_inf && act->n_inf_max == 0 && !IS_ABS_INF(act->max)) ||
               (!is_rhs_inf && !IS_ABS_INF(*row->rhs)));
        assert(!IS_ABS_INF(min_act) && !IS_ABS_INF(Aik) && Aik != 0);
        double side = is_rhs_inf ? act->max : *row->rhs;
        double err = -1.0;
        implied_bound = (side - min_act) / Aik;
        if (!IS_HUGE(implied_bound))
        {
            implied_bound = widen_implied_bound(implied_bound, Aik, &err, row,
                                                bounds, true, side, INF);
        }

        if (Aik > 0)
        {
            assert(HAS_TAG(col_tags[k], C_TAG_LB_INF));
            if ((is_ub_inf || implied_bound < bounds[k].ub) &&
                !IS_HUGE(implied_bound))
            {
                temp_status =
                    updater_ub(implied_bound, &(bounds[k].ub), bounds[k].lb, k,
                               col_tags + k, problem, arg1);

                if (temp_status == REDUCED)
                {
                    (*num_of_bounds_changed)++;
                }
                status |= temp_status;
            }
        }
        else
        {
            assert(Aik < 0 && HAS_TAG(col_tags[k], C_TAG_UB_INF));
            if ((is_lb_inf || implied_bound > bounds[k].lb) &&
                !IS_HUGE(implied_bound))
            {
                temp_status =
                    updater_lb(implied_bound, &(bounds[k].lb), bounds[k].ub, k,
                               col_tags + k, problem, arg1);

                if (temp_status == REDUCED)
                {
                    (*num_of_bounds_changed)++;
                }

                status |= temp_status;
            }
        }
    }

    return status;
}

/* Bound tightening based on the left-hand side of the
   constraint. Bound tightening can occur in several scenarios:
   1) the LHS is finite and the max activity is valid (ie. when
      nInfMax == 0). In this case every variable in the constraint
      is a candidate for bound tightening.
   2) the LHS is finite and nInfMax == 1. In this case only the variable
      contributing with the infinite bound is a candidate for bound
      tightening.
   3) If the LHS is infinite, and the min activity is valid, and
      there is one variable contributing with an infinite bound to the
      max activity, then we may be able to tight the finite bound of
      the variable contributing with the infinite bound.
*/
static inline PresolveStatus
bound_tightening_single_row_lhs(const ConstRowView *row, const Activity *act,
                                Problem *problem, Bound *bounds, ColTag *col_tags,
                                void *arg1, BoundUpdater updater_lb,
                                BoundUpdater updater_ub, int *num_of_bounds_changed)
{
    int j = -1;
    int k = -1;
    double Aik = INF;
    double implied_ub, implied_lb, implied_bound, max_act;
    PresolveStatus status = UNCHANGED;
    PresolveStatus temp_status = UNCHANGED;
    bool is_lhs_inf = HAS_TAG(*row->tag, R_TAG_LHS_INF);
    bool is_lb_inf = false;
    bool is_ub_inf = false;
    bool is_col_inactive = false;

    // ------------------------------------------------------------------
    // Case 1: assume LHS is finite and the max activity is valid. Then
    //         the following bounds are valid for every xk in row i:
    //         * if aik > 0: xk >= ub[k] + (lhs[i] - maxAct) / aik
    //         * if aik < 0: xk <= lb[k] + (lhs[i] - maxAct) / aik.
    // ------------------------------------------------------------------
    if (!is_lhs_inf && act->n_inf_max == 0)
    {
        assert(!IS_ABS_INF(*row->lhs) && !IS_ABS_INF(act->max));
        double err = -1.0; /* computed at the first candidate bound */

        for (j = 0; j < *row->len; ++j)
        {
            k = row->cols[j];

            // Consider the following scenario. Suppose row 1 is forcing and
            // fixes x1. Assume that x1 appears in row 2. When we loop
            // through row 2 we want to skip x1.
            if (HAS_TAG(col_tags[k], C_TAG_INACTIVE))
            {
                continue;
            }

            Aik = row->vals[j];

            // --------------------------------------------------------------------
            // if Aik > 0 we might be able to tighten the upper bound if
            // implied bound is tighter (and not too large)
            // --------------------------------------------------------------------
            if (Aik > 0)
            {
                assert(!IS_ABS_INF(bounds[k].ub) &&
                       !HAS_TAG(col_tags[k], C_TAG_UB_INF));

                implied_lb = bounds[k].ub + (*row->lhs - act->max) / Aik;
                is_lb_inf = HAS_TAG(col_tags[k], C_TAG_LB_INF);

                if ((is_lb_inf || implied_lb > bounds[k].lb) && !IS_HUGE(implied_lb))
                {
                    implied_lb =
                        widen_implied_bound(implied_lb, Aik, &err, row, bounds,
                                            false, *row->lhs, bounds[k].ub);
                }

                if ((is_lb_inf || implied_lb > bounds[k].lb) && !IS_HUGE(implied_lb))
                {
                    temp_status =
                        updater_lb(implied_lb, &(bounds[k].lb), bounds[k].ub, k,
                                   col_tags + k, problem, arg1);

                    if (temp_status == REDUCED)
                    {
                        (*num_of_bounds_changed)++;
                    }

                    status |= temp_status;
                }
            }
            // ---------------------------------------------------------------------
            // if Aik < 0 we might be able to tighten the lower bound if
            // implied bound is tighter (and not too large)
            // ---------------------------------------------------------------------
            else
            {
                assert(Aik < 0 && ABS(bounds[k].lb) != -INF);
                assert(!HAS_TAG(col_tags[k], C_TAG_LB_INF));

                implied_ub = bounds[k].lb + (*row->lhs - act->max) / Aik;
                is_ub_inf = HAS_TAG(col_tags[k], C_TAG_UB_INF);

                if ((is_ub_inf || implied_ub < bounds[k].ub) && !IS_HUGE(implied_ub))
                {
                    implied_ub =
                        widen_implied_bound(implied_ub, Aik, &err, row, bounds,
                                            false, *row->lhs, bounds[k].lb);
                }

                if ((is_ub_inf || implied_ub < bounds[k].ub) && !IS_HUGE(implied_ub))
                {
                    temp_status =
                        updater_ub(implied_ub, &(bounds[k].ub), bounds[k].lb, k,
                                   col_tags + k, problem, arg1);

                    if (temp_status == REDUCED)
                    {
                        (*num_of_bounds_changed)++;
                    }

                    status |= temp_status;
                }
            }
        }
    }

    // ------------------------------------------------------------------------
    // Case 2: assume LHS is finite and nInfMax = 1. Let xk be the variable
    //         contributing with the infinite bound. Then the following bounds
    //         are valid for xk:
    // * if aik > 0: xk >= (lhs[i] - \sum_{j != k} aij xj) / aik
    //                  >= (lhs[i] - \sum_{j != k : aij > 0} aij ub[j]
    //                             - \sum_{j != k : aij < 0} aij lb[j]) / aik
    //
    // * if aik < 0: xk <= (lhs[i] - \sum_{j \neq k} a_ij xj) / aik
    //                  <= (lhs[i] - \sum_{j != k : aij > 0} aij ub[j]
    //                             - \sum_{j != k : aij < 0} aij lb[j]) / aik
    //
    // Case 3: assume LHS is infinite, that the min activity is valid and
    //         nInfMax = 1. Let xk be the variable contributing with the
    //         infinite bound.
    //     * if aik > 0, then ub[k] = inf and lb[k] > -inf. The following bound
    //       is valid: xk >= (minAct - maxAct) / aik
    //     * if aik < 0, then lb[k] = -inf and ub[k] < inf. The following bound
    //       is valid: xk <= (minAct - maxAct) / aik
    // -----------------------------------------------------------------------
    else if ((!is_lhs_inf || act->n_inf_min == 0) && act->n_inf_max == 1)
    {
        // find the variable contributing with the infinite bound
        for (j = 0; j < *row->len; ++j)
        {
            Aik = row->vals[j];
            k = row->cols[j];
            is_lb_inf = HAS_TAG(col_tags[k], C_TAG_LB_INF);
            is_ub_inf = HAS_TAG(col_tags[k], C_TAG_UB_INF);
            is_col_inactive = HAS_TAG(col_tags[k], C_TAG_INACTIVE);

            if (((Aik > 0 && is_ub_inf) || (Aik < 0 && is_lb_inf)) &&
                !is_col_inactive)
            {
                break;
            }
        }

        assert(j != *row->len && Aik != 0 && !is_col_inactive);

        // ------------------------------------------------------------------------------
        // compute an implied bound and use it if it is tighter
        // ------------------------------------------------------------------------------
        max_act =
            compute_max_act_one_tag(row->vals, row->cols, *row->len, bounds, k);
        assert((act->n_inf_min == 0 && !IS_ABS_INF(act->min) && is_lhs_inf) ||
               (!is_lhs_inf && !IS_ABS_INF(*row->lhs)));
        assert(!IS_ABS_INF(max_act));
        assert(!IS_ABS_INF(Aik) && Aik != 0);
        double side = is_lhs_inf ? act->min : *row->lhs;
        double err = -1.0;
        implied_bound = (side - max_act) / Aik;
        if (!IS_HUGE(implied_bound))
        {
            implied_bound = widen_implied_bound(implied_bound, Aik, &err, row,
                                                bounds, false, side, INF);
        }

        if (Aik > 0)
        {
            assert(HAS_TAG(col_tags[k], C_TAG_UB_INF));

            if ((is_lb_inf || implied_bound > bounds[k].lb) &&
                !IS_HUGE(implied_bound))
            {
                temp_status =
                    updater_lb(implied_bound, &(bounds[k].lb), bounds[k].ub, k,
                               col_tags + k, problem, arg1);

                if (temp_status == REDUCED)
                {
                    (*num_of_bounds_changed)++;
                }

                status |= temp_status;
            }
        }
        else
        {
            assert(Aik < 0 && HAS_TAG(col_tags[k], C_TAG_LB_INF));

            if ((is_ub_inf || implied_bound < bounds[k].ub) &&
                !IS_HUGE(implied_bound))
            {
                temp_status =
                    updater_ub(implied_bound, &(bounds[k].ub), bounds[k].lb, k,
                               col_tags + k, problem, arg1);

                if (temp_status == REDUCED)
                {
                    (*num_of_bounds_changed)++;
                }

                status |= temp_status;
            }
        }
    }

    return status;
}

/* This function is guaranteed to return infeasible if the problem is
   infeasible, but not necessarily reduced if the problem is reduced. This
   is a design choice. */
PresolveStatus bound_tightening_single_row(const ConstRowView *row,
                                           const Activity *act, Problem *problem,
                                           Bound *bounds, ColTag *col_tags,
                                           void *arg1, BoundUpdater updater_lb,
                                           BoundUpdater updater_ub,
                                           const bool *recompute)
{
    assert(!HAS_TAG(*row->tag, R_TAG_INACTIVE) &&
           (act->n_inf_min <= 1 || act->n_inf_max <= 1));

    PresolveStatus status = UNCHANGED;

    int num_of_bound_changes = 0;

    // After the switch (primal propagation only) the min and max of act are
    // not maintained, so the passes read a copy computed from the bounds.
    // Each pass changes the activity that the other one reads, and the first
    // pass can itself trigger the switch, hence the two computations.
    const Activity *stored = act;
    Activity fresh;
    if (*recompute)
    {
        fresh = *stored;
        recompute_activity(&fresh, row->vals, row->cols, *row->len, bounds);
        act = &fresh;
    }

    status |= bound_tightening_single_row_rhs(row, act, problem, bounds, col_tags,
                                              arg1, updater_lb, updater_ub,
                                              &num_of_bound_changes);

    if (*recompute)
    {
        fresh = *stored;
        recompute_activity(&fresh, row->vals, row->cols, *row->len, bounds);
        act = &fresh;
    }

    status |= bound_tightening_single_row_lhs(row, act, problem, bounds, col_tags,
                                              arg1, updater_lb, updater_ub,
                                              &num_of_bound_changes);

    // dual postsolve if a bound change occured (this assumes primal propagation. We
    // must make sure this is not called during dual propagation)
    if (num_of_bound_changes > 0)
    {
        save_retrieval_bound_change_the_row(
            problem->constraints->state->postsolve_info, row->i, row->cols,
            row->vals, (size_t) *row->len, num_of_bound_changes);
    }
    return status;
}

PresolveStatus propagate_primal(Problem *prob, bool finite_bound_tightening)
{
    assert(prob->constraints->state->ston_rows->len == 0);
    assert(prob->constraints->state->empty_rows->len == 0);
    DEBUG(verify_problem_up_to_date(prob->constraints));

    // empty columns may occur because of check_activities
    // assert(prob->constraints->state->empty_cols->len == 0);

    Constraints *constraints = prob->constraints;
    const iVec *updated_activities = constraints->state->updated_activities;
    Activity *acts = constraints->state->activities;
    const int *row_sizes = constraints->state->row_sizes;
    const RowTag *row_tags = constraints->row_tags;
    const Matrix *A = constraints->A;
    Bound *bounds = constraints->bounds;
    ColTag *col_tags = constraints->col_tags;
    const double *rhs = constraints->rhs;
    const double *lhs = constraints->lhs;
    int i;
    size_t ii, current_len;
    PresolveStatus status = UNCHANGED;

    // check that updated_activities has no duplicates, and that all
    // activities in updated_activities have status ADDED. A relaxed implied
    // bound can leave a queued row with both sides invalid.
    DEBUG(verify_no_duplicates_sort(updated_activities));
    DEBUG(verify_row_states(acts, updated_activities));

#ifndef NDEBUG
    bool *HAVE_ROWS_BEEN_PROP = (bool *) ps_calloc(A->m, sizeof(bool));
#endif

    // -------------------------------------------------------------------------
    // Loop through and propagate the rows in order to tighten variable bounds.
    // We skip rows that are that are inactive, or will be handled by
    // empty rows / stonrows, or do not have the potential to offer a reduction.
    //
    // Note that bound_tightening_single_row might append to updated_activities,
    // so we must be careful when we loop through it. This is why we use the
    // double-loop below. The debug code below is used to verify that we
    // perform at most one round of domain propagation on each constraint.
    // -------------------------------------------------------------------------
    PropCtx ctx = {finite_bound_tightening, false, 0,
                   (size_t) PROP_RECOMPUTE_BUDGET * A->nnz, 0};
    ii = 0;
    while (ii < updated_activities->len)
    {
        current_len = updated_activities->len;
        for (; ii < current_len; ++ii)
        {
            i = updated_activities->data[ii];

            assert(acts[i].status != NOT_ADDED);

            if (row_sizes[i] <= 1 || acts[i].status != ADDED ||
                HAS_TAG(row_tags[i], R_TAG_CONE) ||
                !(acts[i].n_inf_min == 0 || acts[i].n_inf_max == 0 ||
                  (acts[i].n_inf_min == 1 && !HAS_TAG(row_tags[i], R_TAG_RHS_INF)) ||
                  (acts[i].n_inf_max == 1 && !HAS_TAG(row_tags[i], R_TAG_LHS_INF))))
            {
                continue;
            }

            assert(row_sizes[i] > 1 && !HAVE_ROWS_BEEN_PROP[i]);
            DEBUG(HAVE_ROWS_BEEN_PROP[i] = true;);

            ConstRowView row = new_const_rowview(
                A->x + A->p[i].start, A->i + A->p[i].start, row_sizes + i, A->p + i,
                lhs + i, rhs + i, row_tags + i, i);

            acts[i].status = PROPAGATED_THIS_ROUND;

            status = bound_tightening_single_row(
                &row, acts + i, prob, bounds, col_tags, &ctx,
                update_lb_within_propagation, update_ub_within_propagation,
                &ctx.recompute);

            if (HAS_STATUS(status, INFEASIBLE))
            {
                queue_rows_of_changed_cols(constraints, &ctx); // clears the tags
                DEBUG(PS_FREE(HAVE_ROWS_BEEN_PROP););
                return INFEASIBLE;
            }
        }

        queue_rows_of_changed_cols(constraints, &ctx);
    }

    if (ctx.recompute)
    {
        recompute_all_activities(A, row_tags, bounds, acts);
    }

#ifndef NDEBUG
    for (ii = 0; ii < A->m; ++ii)
    {
        if (HAS_TAG(row_tags[ii], (R_TAG_INACTIVE | R_TAG_CONE)))
        {
            continue;
        }

        if (acts[ii].status != NOT_ADDED)
        {
            assert(HAVE_ROWS_BEEN_PROP[ii]);
        }
        else
        {
            assert(!HAVE_ROWS_BEEN_PROP[ii]);
        }
    }
#endif

    DEBUG(PS_FREE(HAVE_ROWS_BEEN_PROP););

    // -----------------------------------------------------------------------------
    // Loop through updated activities and add some of them to the next round.
    // Also reset the status of all activities.
    // -----------------------------------------------------------------------------
    int *iwork_n_rows = constraints->state->work->iwork_n_rows;
    size_t new_len = 0;
    for (ii = 0; ii < updated_activities->len; ++ii)
    {
        if (acts[updated_activities->data[ii]].status == PROPAGATE_NEXT_ROUND)
        {
            iwork_n_rows[new_len++] = updated_activities->data[ii];
            acts[updated_activities->data[ii]].status = ADDED;
        }
    }
    DEBUG(verify_no_duplicates_sort_ptr(iwork_n_rows, new_len));

    for (ii = 0; ii < A->m; ++ii)
    {
        acts[ii].status = NOT_ADDED;
    }

    for (ii = 0; ii < new_len; ++ii)
    {
        acts[iwork_n_rows[ii]].status = ADDED;
    }

    iVec_clear_no_resize(constraints->state->updated_activities);
    iVec_append_array(constraints->state->updated_activities, iwork_n_rows, new_len);
    //----------------------------------------------------------------------------

    // delete contribution of fixed columns from rhs and lhs etc.
    delete_fixed_cols_from_problem(prob);

    // The domain propagation might fix columns, so there may be inactive cols.
    // When we fix these columns we might get zero rows etc.
    delete_inactive_cols_from_A_and_AT(constraints);

    // We have not yet deleted the zero rows so there should be no rows
    // to delete right now.
    assert(constraints->state->rows_to_delete->len == 0);

    // the rows that were forcing are empty now so we process them
    if (remove_empty_rows(constraints) == INFEASIBLE)
    {
        return INFEASIBLE;
    }

    DEBUG(verify_problem_up_to_date(constraints));
    return UNCHANGED;
}

void remove_redundant_bounds(Constraints *constraints)
{
    const Matrix *A = constraints->A;
    const Matrix *AT = constraints->AT;
    double *lhs = constraints->lhs;
    double *rhs = constraints->rhs;
    RowTag *row_tags = constraints->row_tags;
    ColTag *col_tags = constraints->col_tags;
    Bound *bounds = constraints->bounds;
    size_t n_cols = constraints->n;
    Activity *acts = constraints->state->activities;
    const int *col_sizes = constraints->state->col_sizes;

    bool is_ub_inf, is_lb_inf;
    int ii, jj;

    // ------------------------------------------------------------------------
    // Sort columns by column sizes. We want to process the shortest columns
    // first, since when we remove a bound from a variable, the activities of
    // all rows containing that variable become invalid.
    // ------------------------------------------------------------------------
    int *col_order = constraints->state->work->iwork_n_cols;
    for (ii = 0; ii < n_cols; ++ii)
    {
        col_order[ii] = ii;
    }

    int *aux = constraints->state->work->radix_aux;
    radix_sort_by_key(col_order, n_cols, col_sizes, aux);

    for (jj = 0; jj < n_cols; jj++)
    {
        ii = col_order[jj];
        if (HAS_TAG(col_tags[ii], C_TAG_INACTIVE))
        {
            continue;
        }

        is_ub_inf = HAS_TAG(col_tags[ii], C_TAG_UB_INF);
        is_lb_inf = HAS_TAG(col_tags[ii], C_TAG_LB_INF);

        if (is_ub_inf && is_lb_inf)
        {
            continue;
        }

        ConstColView col = new_const_colview(
            AT->x + AT->p[ii].start, AT->i + AT->p[ii].start, col_sizes + ii,
            AT->p + ii, &bounds[ii].lb, &bounds[ii].ub, col_tags + ii, ii);

        // TODO: can we check if we can remove both bounds?
        if (is_ub_inf)
        {
            assert(!is_lb_inf);

            if (is_lb_implied_free(&col, acts, lhs, rhs, row_tags, A, col_tags,
                                   bounds))
            {
                remove_finite_lb_from_activities(&col, acts, bounds[ii].lb);
                bounds[ii].lb = -INF;
                UPDATE_TAG(col_tags[ii], C_TAG_LB_INF);
            }
        }
        else
        {
            assert(!is_ub_inf);

            if (is_ub_implied_free(&col, acts, lhs, rhs, row_tags, A, col_tags,
                                   bounds))
            {
                remove_finite_ub_from_activities(&col, acts, bounds[ii].ub);
                bounds[ii].ub = INF;
                UPDATE_TAG(col_tags[ii], C_TAG_UB_INF);
            }
        }
    }

    DEBUG(verify_activities(constraints));
}
