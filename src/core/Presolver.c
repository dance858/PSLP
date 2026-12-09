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

#include "Activity.h"
#include "Cones.h"
#include "Constraints.h"
#include "CoreTransformations.h"
#include "Debugger.h"
#include "DtonsEq.h"
#include "Locks.h"
#include "Matrix.h"
#include "Memory_wrapper.h"
#include "Numerics.h"
#include "PSLP_API.h"
#include "PSLP_sol.h"
#include "PSLP_stats.h"
#include "PSLP_status.h"
#include "Parallel_cols.h"
#include "Parallel_rows.h"
#include "Postsolver.h"
#include "Primal_propagation.h"
#include "Problem.h"
#include "RowColViews.h"
#include "RowDifferencing.h"
#include "SimpleReductions.h"
#include "Simple_dual_fix.h"
#include "State.h"
#include "StonCols.h"
#include "Tags.h"
#include "Timer.h"
#include "Workspace.h"
#include "dVec.h"
#include "fold.h"
#include "fold_apply.h"
#include "fold_postsolve.h"
#include "glbopts.h"
#include "iVec.h"
#include "radix_sort.h"
#include "thread_pool.h"
#include <inttypes.h>
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>

#define NNZ_REMOVED_FAST 0.95
#define NNZ_REMOVED_CYCLE 0.95
#define LP_FOLD_MIN_REDUCTION 0.01 /* removable nnz required, as a share of nnz */
#define LP_FOLD_WORK_BUDGET 100.0
#define LP_FOLD_MAX_ROUNDS 8192

typedef uint8_t Complexity;

enum Complexity
{
    FAST = 0,
    MEDIUM = 1 << 0
};

/* Keep the public Presolver layout unchanged. The library owns every handle. */
typedef struct
{
    Presolver handle;
    ProblemData64 reduced64;
    bool wide;
} PresolverImpl;

static PresolveStats *init_stats(size_t n_rows, size_t n_cols, int64_t nnz)
{
    PresolveStats *stats = (PresolveStats *) ps_calloc(1, sizeof(PresolveStats));
    RETURN_PTR_IF_NULL(stats, NULL);
    stats->n_rows_original = n_rows;
    stats->n_cols_original = n_cols;
    stats->nnz_original = (size_t) nnz;
    stats->n_rows_folded = n_rows;
    stats->n_cols_folded = n_cols;
    return stats;
}

void free_settings(Settings *stgs)
{
    PS_FREE(stgs);
}

Settings *default_settings(void)
{
    Settings *stgs = (Settings *) ps_malloc(1, sizeof(Settings));
    RETURN_PTR_IF_NULL(stgs, NULL);
    stgs->ston_cols = true;
    stgs->dton_eq = true;
    stgs->parallel_rows = true;
    stgs->parallel_cols = true;
    stgs->primal_propagation = true;
    stgs->dual_fix = true;
    stgs->finite_bound_tightening = true;
    stgs->relax_bounds = false;
    stgs->lp_fold = true;
    stgs->fold_scaling = FOLD_SCALING_SUM;
    stgs->row_differencing = true;
    stgs->fold_min_reduction = LP_FOLD_MIN_REDUCTION;
    stgs->max_time = INF;
    stgs->verbose = true;
    stgs->n_threads = 0;
    stgs->rotated_to_P = true;
    return stgs;
}

/* Copies the variable bounds and tags the infinite ones, on the pool. */
#define BOUNDS_COLS_PER_CHUNK 65536
#define INIT_MAX_CHUNKS (8 * THREAD_POOL_MAX_THREADS)
typedef struct
{
    const double *lbs;
    const double *ubs;
    Bound *bounds;
    ColTag *col_tags;
    int col_bounds[INIT_MAX_CHUNKS + 1];
} BoundsArgs;

static void init_bounds_chunk(void *context, int chunk, int thread)
{
    (void) thread;
    const BoundsArgs *args = (const BoundsArgs *) context;
    const double *lbs = args->lbs;
    const double *ubs = args->ubs;
    for (int i = args->col_bounds[chunk]; i < args->col_bounds[chunk + 1]; i++)
    {
        args->bounds[i].lb = lbs[i];
        args->bounds[i].ub = ubs[i];

        if (IS_NEG_INF(lbs[i]))
        {
            UPDATE_TAG(args->col_tags[i], C_TAG_LB_INF);
        }

        if (IS_POS_INF(ubs[i]))
        {
            UPDATE_TAG(args->col_tags[i], C_TAG_UB_INF);
        }
    }
}

static void init_bounds(const double *lbs, const double *ubs, size_t n_cols,
                        Bound *bounds, ColTag *col_tags, ThreadPool *pool)
{
    BoundsArgs args = {lbs, ubs, bounds, col_tags, {0}};
    int n_chunks = thread_pool_chunk_count(thread_pool_n_threads(pool), (int) n_cols,
                                           BOUNDS_COLS_PER_CHUNK);
    if (n_chunks > INIT_MAX_CHUNKS) n_chunks = INIT_MAX_CHUNKS;
    thread_pool_chunk_bounds((int) n_cols, n_chunks, args.col_bounds);
    thread_pool_run(pool, init_bounds_chunk, &args, n_chunks);
}

/* Locks and activities, built on the pool: the first chunks build the locks
   of a range of columns each, from AT, and the other chunks the activities of
   a range of rows. */
#define ACTIVITY_ROWS_PER_CHUNK 4096
#define LOCK_COLS_PER_CHUNK 4096
typedef struct
{
    const Matrix *A;
    const Matrix *AT;
    const RowTag *row_tags;
    const ColTag *col_tags;
    const Bound *bounds;
    Activity *activities;
    Lock *locks;
    int n_col_chunks;
    int col_bounds[INIT_MAX_CHUNKS + 1];
    int row_bounds[INIT_MAX_CHUNKS + 1];
} LocksActivitiesArgs;

/* Lines per chunk for a pass over the entries of 'n_lines' lines: at most
   'max_lines', fewer when the lines are long, so that a chunk has about
   INIT_NNZ_PER_CHUNK entries and a matrix of a few long lines is still
   split. */
#define INIT_NNZ_PER_CHUNK 65536
static int lines_per_chunk(int64_t nnz, size_t n_lines, int max_lines)
{
    int64_t line_len = n_lines > 0 ? nnz / (int64_t) n_lines : 0;
    int64_t lines = INIT_NNZ_PER_CHUNK / (line_len + 1) + 1;
    return lines < max_lines ? (int) lines : max_lines;
}

static void locks_activities_chunk(void *context, int chunk, int thread)
{
    (void) thread;
    LocksActivitiesArgs *args = (LocksActivitiesArgs *) context;
    if (chunk < args->n_col_chunks)
    {
        locks_init_cols(args->AT, args->row_tags, args->locks,
                        args->col_bounds[chunk], args->col_bounds[chunk + 1]);
        return;
    }
    chunk -= args->n_col_chunks;
    activities_init_rows(args->A, args->col_tags, args->bounds, args->activities,
                         args->row_bounds[chunk], args->row_bounds[chunk + 1]);
}

/* Builds the locks and activities of A. False if out of memory. */
static bool build_locks_and_activities(const Matrix *A, const Matrix *AT,
                                       const RowTag *row_tags,
                                       const ColTag *col_tags, const Bound *bounds,
                                       ThreadPool *pool, Lock **locks,
                                       Activity **activities)
{
    *activities = (Activity *) ps_malloc(A->m, sizeof(Activity));
    *locks = (Lock *) ps_malloc(A->n, sizeof(Lock));
    if (!*activities || !*locks) return false;
    LocksActivitiesArgs args = {A,           AT,     row_tags, col_tags, bounds,
                                *activities, *locks, 0,        {0},      {0}};
    int n_threads = thread_pool_n_threads(pool);
    int n_row_chunks = thread_pool_chunk_count(
        n_threads, (int) A->m,
        lines_per_chunk(A->nnz, A->m, ACTIVITY_ROWS_PER_CHUNK));
    int n_col_chunks = thread_pool_chunk_count(
        n_threads, (int) A->n, lines_per_chunk(A->nnz, A->n, LOCK_COLS_PER_CHUNK));
    if (n_row_chunks > INIT_MAX_CHUNKS) n_row_chunks = INIT_MAX_CHUNKS;
    if (n_col_chunks > INIT_MAX_CHUNKS) n_col_chunks = INIT_MAX_CHUNKS;
    args.n_col_chunks = n_col_chunks;
    thread_pool_chunk_bounds((int) A->n, n_col_chunks, args.col_bounds);
    thread_pool_chunk_bounds((int) A->m, n_row_chunks, args.row_bounds);
    thread_pool_run(pool, locks_activities_chunk, &args,
                    n_col_chunks + n_row_chunks);
    return true;
}

void set_settings_true(Settings *stgs)
{
    stgs->ston_cols = true;
    stgs->dton_eq = true;
    stgs->parallel_rows = true;
    stgs->parallel_cols = true;
    stgs->primal_propagation = true;
    stgs->dual_fix = true;
    stgs->finite_bound_tightening = true;
    stgs->relax_bounds = true;
    stgs->lp_fold = false;
    stgs->row_differencing = true;
    stgs->verbose = true;
    stgs->rotated_to_P = true;
}

void set_settings_false(Settings *stgs)
{
    stgs->ston_cols = false;
    stgs->dton_eq = false;
    stgs->parallel_rows = false;
    stgs->parallel_cols = false;
    stgs->primal_propagation = false;
    stgs->dual_fix = false;
    stgs->finite_bound_tightening = false;
    stgs->relax_bounds = false;
    stgs->lp_fold = false;
    stgs->row_differencing = false;
    stgs->verbose = false;
    stgs->rotated_to_P = false;
}

typedef struct clean_up_scope
{
    Matrix *A, *AT, *P;
    double *lhs_copy, *rhs_copy, *c_copy;
    int *row_sizes, *col_sizes, *P_row_sizes;
    RowTag *row_tags;
    Lock *locks;
    Activity *activities;
    State *data;
    Constraints *constraints;
    Presolver *presolver;
    Objective *obj;
    ColTag *col_tags;
    Bound *bounds;
    Work *work;
} clean_up_scope;

static void presolver_clean_up(clean_up_scope scope)
{
    free_matrix(scope.A);
    free_matrix(scope.AT);
    free_matrix(scope.P);
    PS_FREE(scope.lhs_copy);
    PS_FREE(scope.rhs_copy);
    PS_FREE(scope.c_copy);
    PS_FREE(scope.row_sizes);
    PS_FREE(scope.col_sizes);
    PS_FREE(scope.P_row_sizes);
    PS_FREE(scope.row_tags);
    PS_FREE(scope.col_tags);
    PS_FREE(scope.bounds);
    free_activities(scope.activities);
    free_locks(scope.locks);
    free_work(scope.work);
    free_state(scope.data);
    /* Their arrays are freed above. At this point neither wrapper owns them. */
    if (scope.constraints)
    {
        PS_FREE(scope.constraints->cones);
        PS_FREE(scope.constraints);
    }
    PS_FREE(scope.obj);
    free_presolver(scope.presolver);
}

Presolver *new_presolver(const double *Ax, const int *Ai, const int *Ap, size_t m,
                         size_t n, size_t nnz, const double *lhs, const double *rhs,
                         const double *lbs, const double *ubs, const double *c,
                         const Settings *stgs)
{
    ProblemData problem = {.Ax = Ax,
                           .Ai = Ai,
                           .Ap = Ap,
                           .m = m,
                           .n = n,
                           .nnz = nnz,
                           .lhs = lhs,
                           .rhs = rhs,
                           .c = c,
                           .lbs = lbs,
                           .ubs = ubs,
                           .cones = NULL,
                           .n_cones = 0};
    return new_presolver_from_problem(&problem, stgs);
}

static Presolver *new_presolver_impl(const ProblemData *problem, int64_t nnz,
                                     CsrOffsets offsets, const Settings *stgs)
{
    const double *Ax = problem->Ax;
    const int *Ai = problem->Ai;
    size_t m = problem->m;
    size_t n = problem->n;
    const double *lhs = problem->lhs;
    const double *rhs = problem->rhs;
    const double *c = problem->c;
    const double *lbs = problem->lbs;
    const double *ubs = problem->ubs;
    const double *Px = problem->Px;
    const int *Pi = problem->Pi;
    const int *Pp = problem->Pp;
    size_t Pnnz = problem->Pnnz;

    /* very basic validation */
    if (m > (size_t) INT_MAX || n > (size_t) INT_MAX ||
        m >= SIZE_MAX / sizeof(RowRange) || n >= SIZE_MAX / sizeof(RowRange) ||
        nnz < 0 || (uint64_t) nnz > SIZE_MAX / sizeof(double) ||
        Pnnz > (size_t) INT_MAX || Pnnz > SIZE_MAX / sizeof(double) ||
        (Pnnz > 0 && (Px == NULL || Pi == NULL || Pp == NULL)))
    {
        return NULL;
    }
    if (!cones_valid(problem->cones, problem->n_cones, m, rhs))
    {
        return NULL;
    }
    const size_t n_cones = problem->n_cones;
    const size_t first_cone_row = n_cones > 0 ? (size_t) problem->cones[0].start : m;

    Timer timer;
    clock_gettime(CLOCK_MONOTONIC, &timer.start);
    Matrix *A = NULL, *AT = NULL, *P = NULL;
    double *lhs_copy = NULL, *rhs_copy = NULL, *c_copy = NULL;
    int *row_sizes = NULL, *col_sizes = NULL, *P_row_sizes = NULL;
    RowTag *row_tags = NULL;
    Lock *locks = NULL;
    Activity *activities = NULL;
    State *data = NULL;
    Constraints *constraints = NULL;
    Presolver *presolver = NULL;
    Objective *obj = NULL;
    ColTag *col_tags = NULL;
    Bound *bounds = NULL;
    Work *work = NULL;
    Timer fold_timer;
    double fold_time = 0.0;
    int64_t nnz_stripped;
    Timer row_differencing_timer;
    int64_t nnz_row_differencing = 0;

    //  ---------------------------------------------------------------------------
    //   Copy data and allocate memory. For an exact specification of the
    //   workspace, see the workspace class. The problem object owns all the
    //   memory that is allocated in this block of code (and therefore frees it).
    //  ---------------------------------------------------------------------------
    size_t n_rows = m;
    size_t n_cols = n;
    lhs_copy = (double *) ps_malloc(n_rows, sizeof(double));
    rhs_copy = (double *) ps_malloc(n_rows, sizeof(double));
    c_copy = (double *) ps_malloc(n_cols, sizeof(double));
    col_tags = (ColTag *) ps_calloc(n_cols, sizeof(ColTag));
    bounds = (Bound *) ps_malloc(n_cols, sizeof(Bound));
    work = new_work(n_rows, n_cols, stgs->dton_eq);
    row_sizes = (int *) ps_malloc(n_rows, sizeof(int));
    col_sizes = (int *) ps_malloc(n_cols, sizeof(int));

    if (!lhs_copy || !rhs_copy || !c_copy || !col_tags || !bounds || !work ||
        !row_sizes || !col_sizes)
    {
        goto cleanup;
    }

    /* The pool of the initialisation passes, the fold and the parallel sort.
       Without the fold, a problem below the sort's threshold gets no workers
       and its passes run on the calling thread. */
    bool needs_workers = stgs->lp_fold || n_rows >= PARALLEL_SORT_THRESHOLD ||
                         n_cols >= PARALLEL_SORT_THRESHOLD;
    work->pool = thread_pool_new(
        needs_workers ? thread_pool_resolve_n_threads(stgs->n_threads) - 1 : 0);
    if (!work->pool) goto cleanup;

    if (n_rows > 0)
    {
        memcpy(lhs_copy, lhs, n_rows * sizeof(double));
        memcpy(rhs_copy, rhs, n_rows * sizeof(double));
    }
    if (n_cols > 0) memcpy(c_copy, c, n_cols * sizeof(double));

    /* A cone row stores lhs = rhs = r. */
    memcpy(lhs_copy + first_cone_row, rhs_copy + first_cone_row,
           (n_rows - first_cone_row) * sizeof(double));

    // ---------------------------------------------------------------------------
    //           Build and validate P (NULL for an LP)
    // ---------------------------------------------------------------------------
    if (Pnnz > 0)
    {
        P = matrix_new(Px, Pi, Pp, n_cols, n_cols, (int64_t) Pnnz);
        if (!P) goto cleanup;
        if (!matrix_is_symmetric(P)) goto cleanup;
        if (P->nnz == 0)
        {
            /* All entries were explicit zeros. */
            free_matrix(P);
            P = NULL;
        }
    }
    if (P)
    {
        P_row_sizes = (int *) ps_malloc(n_cols, sizeof(int));
        if (!P_row_sizes) goto cleanup;
        count_rows(P, P_row_sizes);
    }
    size_t Pnnz_stripped =
        P ? (size_t) P->nnz : 0; /* after explicit zeros are dropped */
    /* No fold of a QP or of a problem with cones. */
    bool lp_fold = stgs->lp_fold && P == NULL && n_cones == 0;

    // ---------------------------------------------------------------------------
    //  Build A, the row tags, the bounds with the column tags, and AT
    // ---------------------------------------------------------------------------
    clock_gettime(CLOCK_MONOTONIC, &row_differencing_timer.start);
    if (stgs->row_differencing)
    {
        A = row_differencing_matrix_new(Ax, Ai, offsets, n_rows, first_cone_row,
                                        n_cols, nnz, lhs_copy, rhs_copy,
                                        &work->row_differencing);
    }
    clock_gettime(CLOCK_MONOTONIC, &row_differencing_timer.end);
    if (!A)
        A = matrix_new_parallel(Ax, Ai, offsets, n_rows, n_cols, nnz, work->pool);
    if (!A) goto cleanup;
    nnz_row_differencing =
        work->row_differencing ? work->row_differencing->nnz_removed : 0;

    row_tags = new_rowtags(lhs_copy, rhs_copy, n_rows);
    if (!row_tags) goto cleanup;
    for (size_t i = first_cone_row; i < n_rows; ++i)
    {
        RESET_TAG(row_tags[i], R_TAG_CONE);
    }
    init_bounds(lbs, ubs, n_cols, bounds, col_tags, work->pool);

    AT = transpose_parallel(A, work->iwork_n_cols,
                            stgs->dton_eq ? dton_extra_memory(A->nnz) : 0,
                            work->pool);
    if (!AT) goto cleanup;

    nnz_stripped = A->nnz; /* after the explicit zeros were dropped */

    // ---------------------------------------------------------------------------
    //                   Fold the LP if folding is enabled
    // ---------------------------------------------------------------------------
    if (lp_fold)
    {
        FoldOptions fold_options;
        fold_options.min_reduction = stgs->fold_min_reduction;
        fold_options.work_budget = LP_FOLD_WORK_BUDGET;
        fold_options.max_rounds = LP_FOLD_MAX_ROUNDS;
        fold_options.scaling = stgs->fold_scaling;
        clock_gettime(CLOCK_MONOTONIC, &fold_timer.start);
        if (fold_problem(&A, AT, lhs_copy, rhs_copy, row_tags, bounds, col_tags,
                         c_copy, &fold_options, work->pool, &work->fold_maps, NULL))
        {
            free_matrix(AT);
            AT = transpose_parallel(A, work->iwork_n_cols,
                                    stgs->dton_eq ? dton_extra_memory(A->nnz) : 0,
                                    work->pool);
            if (!AT) goto cleanup;
            /* postsolve replays the records into the folded dimensions */
            work->folded_sol = new_solution(A->m, A->n);
            if (!work->folded_sol) goto cleanup;
        }
        clock_gettime(CLOCK_MONOTONIC, &fold_timer.end);
        fold_time = GET_ELAPSED_SECONDS(fold_timer);
    }

    // ---------------------------------------------------------------------------
    //  Locks, activities and row / column sizes of the (possibly folded) problem
    // ---------------------------------------------------------------------------
    if (!build_locks_and_activities(A, AT, row_tags, col_tags, bounds, work->pool,
                                    &locks, &activities))
    {
        goto cleanup;
    }
    count_rows(A, row_sizes);
    count_rows(AT, col_sizes);

    // ---------------------------------------------------------------------------
    //  Initialize internal data and constraints
    // ---------------------------------------------------------------------------
    data = new_state(row_sizes, col_sizes, P_row_sizes, locks, A->m, A->n,
                     activities, work, row_tags);

    if (!data) goto cleanup;
    constraints =
        constraints_new(A, AT, lhs_copy, rhs_copy, bounds, data, row_tags, col_tags);
    if (!constraints) goto cleanup;
    if (n_cones > 0)
    {
        constraints->cones = (ConeBlock *) ps_malloc(n_cones, sizeof(ConeBlock));
        if (!constraints->cones) goto cleanup;
        memcpy(constraints->cones, problem->cones, n_cones * sizeof(ConeBlock));
        constraints->n_cones = n_cones;
    }

    // ---------------------------------------------------------------------------
    //             Allocate the actual presolver
    // ---------------------------------------------------------------------------
    PresolverImpl *impl = (PresolverImpl *) ps_calloc(1, sizeof(PresolverImpl));
    if (!impl) goto cleanup;
    presolver = &impl->handle;
    impl->wide = offsets.wide != NULL;
    presolver->stgs = stgs;
    presolver->stats = init_stats(n_rows, n_cols, nnz);
    if (!impl->wide)
        presolver->reduced_prob = (ProblemData *) ps_calloc(1, sizeof(ProblemData));
    obj = objective_new(c_copy, P);
    if (!presolver->stats || (!impl->wide && !presolver->reduced_prob) || !obj)
        goto cleanup;
    obj->offset = problem->obj_offset;
    presolver->prob = new_problem(constraints, obj);
    if (!presolver->prob) goto cleanup;
    presolver->stats->nnz_removed_trivial =
        (size_t) (nnz - nnz_row_differencing - nnz_stripped);
    presolver->stats->nnz_removed_row_differencing = (size_t) nnz_row_differencing;
    presolver->stats->n_rows_differenced =
        work->row_differencing ? work->row_differencing->rows->len : 0;
    presolver->stats->time_row_differencing =
        GET_ELAPSED_SECONDS(row_differencing_timer);
    presolver->stats->nnz_removed_lp_fold = (size_t) (nnz_stripped - A->nnz);
    presolver->stats->n_rows_folded = A->m;
    presolver->stats->n_cols_folded = A->n;
    presolver->stats->Pnnz_original = Pnnz_stripped;
    presolver->stats->n_cones_original = n_cones;
    presolver->stats->n_cone_rows_original = n_rows - first_cone_row;
    DEBUG(run_debugger(presolver->prob->constraints, false));
    DEBUG(verify_P(presolver->prob, false));

    clock_gettime(CLOCK_MONOTONIC, &timer.end);
    presolver->stats->time_lp_fold = fold_time;
    presolver->stats->time_init = GET_ELAPSED_SECONDS(timer) - fold_time;

    return presolver;

cleanup:
{
    struct clean_up_scope scope = {.A = A,
                                   .AT = AT,
                                   .P = P,
                                   .lhs_copy = lhs_copy,
                                   .rhs_copy = rhs_copy,
                                   .c_copy = c_copy,
                                   .row_sizes = row_sizes,
                                   .col_sizes = col_sizes,
                                   .P_row_sizes = P_row_sizes,
                                   .row_tags = row_tags,
                                   .locks = locks,
                                   .activities = activities,
                                   .data = data,
                                   .constraints = constraints,
                                   .presolver = presolver,
                                   .obj = obj,
                                   .col_tags = col_tags,
                                   .bounds = bounds,
                                   .work = work};
    presolver_clean_up(scope);
}
    return NULL;
}

Presolver *new_presolver_from_problem(const ProblemData *problem,
                                      const Settings *stgs)
{
    if (!problem || !stgs || problem->nnz > (size_t) INT_MAX) return NULL;
    return new_presolver_impl(problem, (int64_t) problem->nnz,
                              (CsrOffsets){.narrow = problem->Ap}, stgs);
}

Presolver *new_presolver_from_problem64(const ProblemData64 *problem,
                                        const Settings *stgs)
{
    if (!problem || !stgs || !problem->Ap || problem->nnz < 0 ||
        (uint64_t) problem->nnz > SIZE_MAX / sizeof(double) ||
        problem->m > (size_t) INT_MAX || problem->n > (size_t) INT_MAX ||
        problem->m >= SIZE_MAX / sizeof(RowRange) ||
        problem->n >= SIZE_MAX / sizeof(RowRange) ||
        (problem->nnz > 0 && (!problem->Ax || !problem->Ai)) ||
        (problem->m > 0 && (!problem->lhs || !problem->rhs)) ||
        (problem->n > 0 && (!problem->lbs || !problem->ubs || !problem->c)))
    {
        return NULL;
    }
    if (problem->Ap[0] != 0 || problem->Ap[problem->m] != problem->nnz) return NULL;

    for (size_t row = 0; row < problem->m; ++row)
    {
        int64_t begin = problem->Ap[row], end = problem->Ap[row + 1];
        if (end < begin || end > problem->nnz ||
            (uint64_t) (end - begin) > problem->n)
            return NULL;
        int previous = -1;
        for (int64_t p = begin; p < end; ++p)
        {
            int column = problem->Ai[p];
            if (column <= previous || (size_t) column >= problem->n) return NULL;
            previous = column;
        }
    }

    ProblemData common = {.Ax = problem->Ax,
                          .Ai = problem->Ai,
                          .m = problem->m,
                          .n = problem->n,
                          .lhs = problem->lhs,
                          .rhs = problem->rhs,
                          .c = problem->c,
                          .lbs = problem->lbs,
                          .ubs = problem->ubs,
                          .obj_offset = problem->obj_offset};
    return new_presolver_impl(&common, problem->nnz,
                              (CsrOffsets){.wide = problem->Ap}, stgs);
}

const ProblemData64 *get_reduced_problem64(const Presolver *presolver)
{
    const PresolverImpl *impl = (const PresolverImpl *) presolver;
    return impl && impl->reduced64.Ap ? &impl->reduced64 : NULL;
}

/* This function updates the termination criterion for the presolver.
   We terminate if one of the following conditions is satisfied:
   1. The problem is infeasible or unbounded.
   2. A cycle reduced the number of non-zeros by less than
     (1 - NNZ_REMOVED_CYCLE)%.
   3. A maximum time limit is reached.
*/
static inline bool update_termination(int64_t nnz_after_cycle,
                                      int64_t nnz_before_cycle,
                                      Complexity complexity, PresolveStatus status,
                                      double max_time, Timer outer_timer,
                                      bool verbose)
{
    if (HAS_STATUS(status, UNBNDORINFEAS))
    {
        return true;
    }

    if (complexity == MEDIUM &&
        (double) nnz_after_cycle >= NNZ_REMOVED_CYCLE * (double) nnz_before_cycle)
    {
        return true;
    }

    clock_gettime(CLOCK_MONOTONIC, &outer_timer.end);

    if (GET_ELAPSED_SECONDS(outer_timer) >= max_time)
    {
        if (verbose)
        {
            printf("Maximum time limit of %.2f seconds reached.\n", max_time);
        }
        return true;
    }

    return false;
}

/* This function updates the complexity class according to
   the following rules:
    * If the current complexity is fast, the next complexity is
      fast if sufficiently many non-zeros were removed, otherwise
      it is medium.
    * If the current complexity is medium, the next complexity is
      fast.
*/
static inline Complexity update_complexity(Complexity curr_complexity,
                                           int64_t nnz_before_phase,
                                           int64_t nnz_after_phase)
{
    if (curr_complexity == FAST)
    {
        if ((double) nnz_after_phase < NNZ_REMOVED_FAST * (double) nnz_before_phase)
        {
            return FAST;
        }

        return MEDIUM;
    }
    else if (curr_complexity == MEDIUM)
    {
        return FAST;
    }

    // should never reach here
    assert(false);
    return FAST;
}

/* This function exhaustively removes singleton rows from the problem. It
   also eliminates empty rows and empty columns. If the problem is feasible
   and bounded, it returns UNCHANGED (even if the problem was reduced).
*/
static inline PresolveStatus run_trivial_explorers(Problem *prob,
                                                   const Settings *stgs)
{
    PresolveStatus status = UNCHANGED;

    fix_cols_with_equal_bounds(prob);

    if (stgs->dual_fix)
    {
        //   after simple dual fix there can be new empty rows and singleton rows,
        //   and empty columns (if rows are marked as inactive due to a variable
        //   being set to inf)
        status |= remove_empty_cols(prob);
        RETURN_IF_UNBNDORINFEAS(status);
        status |= simple_dual_fix(prob);
        RETURN_IF_UNBNDORINFEAS(status);
    }

    do
    {
        status = remove_ston_rows(prob);
        RETURN_IF_INFEASIBLE(status);
    } while (status == REDUCED);

    status = remove_empty_rows(prob->constraints);
    RETURN_IF_INFEASIBLE(status);

    status = remove_empty_cols(prob);
    RETURN_IF_UNBNDORINFEAS(status);

    assert(prob->constraints->state->ston_rows->len == 0);
    assert(prob->constraints->state->empty_rows->len == 0);
    assert(empty_cols_drained(prob));
    return UNCHANGED;
}

/* This function applies the fastest reductions, which are doubleton equality
   rows, singleton columns, and simple dual fix. It returns UNCHANGED even if
   the problem was reduced (provided that the problem does not seem infeasible or
   bounded). */
static inline PresolveStatus run_fast_explorers(Problem *prob, const Settings *stgs,
                                                PresolveStats *stats)
{
    assert(prob->constraints->state->ston_rows->len == 0);
    assert(prob->constraints->state->empty_rows->len == 0);
    assert(empty_cols_drained(prob));
    PresolveStatus status = UNCHANGED;
    Timer timer;

    if (stgs->ston_cols)
    {
        clock_gettime(CLOCK_MONOTONIC, &timer.start);
        status |= remove_ston_cols(prob);
        clock_gettime(CLOCK_MONOTONIC, &timer.end);
        stats->time_ston_cols += GET_ELAPSED_SECONDS(timer);
        RETURN_IF_UNBNDORINFEAS(status);

        // after removing singleton columns, there can be new empty columns
        // and singleton rows, but no empty rows
        assert(prob->constraints->state->empty_rows->len == 0);
        status |= run_trivial_explorers(prob, stgs);
        RETURN_IF_NOT_UNCHANGED(status);
    }

    if (stgs->dton_eq)
    {
        clock_gettime(CLOCK_MONOTONIC, &timer.start);
        status |= remove_dton_eq_rows(prob);
        clock_gettime(CLOCK_MONOTONIC, &timer.end);
        stats->time_dton_rows += GET_ELAPSED_SECONDS(timer);
        RETURN_IF_INFEASIBLE(status);
        // after removing doubleton equality rows, there can be new empty rows,
        // new singleton rows, and new empty columns
        status |= run_trivial_explorers(prob, stgs);
    }
    return status;
}

/* This function applies the medium complexity presolvers, which are domain
   propagation and parallel rows. It returns UNCHANGED even if the problem
   was reduced (provided that the problem is infeasible and bounded). */
static inline PresolveStatus
run_medium_explorers(Problem *prob, const Settings *stgs, PresolveStats *stats)
{
    assert(prob->constraints->state->ston_rows->len == 0);
    assert(prob->constraints->state->empty_rows->len == 0);
    assert(empty_cols_drained(prob));
    DEBUG(verify_no_duplicates_sort(prob->constraints->state->updated_activities));
    int64_t nnz_before;
    int64_t *nnz = &prob->constraints->A->nnz;
    PresolveStatus status = UNCHANGED;
    Timer timer;

    if (stgs->primal_propagation)
    {
        nnz_before = *nnz;

        // the actual reduction
        clock_gettime(CLOCK_MONOTONIC, &timer.start);
        status |= check_activities(prob);
        status |= propagate_primal(prob, stgs->finite_bound_tightening);
        clock_gettime(CLOCK_MONOTONIC, &timer.end);
        stats->time_primal_propagation += GET_ELAPSED_SECONDS(timer);
        RETURN_IF_INFEASIBLE(status);

        // after dom prop propagation there can be new empty and ston rows
        status |= run_trivial_explorers(prob, stgs);
        assert(!(status & REDUCED));
        RETURN_IF_NOT_UNCHANGED(status);
        stats->nnz_removed_primal_propagation += (size_t) (nnz_before - *nnz);
    }

    if (stgs->parallel_rows)
    {
        nnz_before = *nnz;

        // the actual reduction (after removing parallel rows there can
        // be no new empty or ston rows so no need to run trivial presolvers)
        clock_gettime(CLOCK_MONOTONIC, &timer.start);
        status |= remove_parallel_rows(prob->constraints);
        clock_gettime(CLOCK_MONOTONIC, &timer.end);
        stats->time_parallel_rows += GET_ELAPSED_SECONDS(timer);
        assert(prob->constraints->state->empty_rows->len == 0);
        assert(prob->constraints->state->ston_rows->len == 0);
        assert(!(status & REDUCED));
        RETURN_IF_NOT_UNCHANGED(status);
        stats->nnz_removed_parallel_rows += (size_t) (nnz_before - *nnz);
    }

    if (stgs->parallel_cols)
    {
        nnz_before = *nnz;

        // the actual reduction (after removing parallel columns there can
        // be no new empty rows or empty cols but might be new stonrows, probably
        // although that's rare but it does happen)
        clock_gettime(CLOCK_MONOTONIC, &timer.start);
        status |= remove_parallel_cols(prob);
        clock_gettime(CLOCK_MONOTONIC, &timer.end);
        stats->time_parallel_cols += GET_ELAPSED_SECONDS(timer);
        assert(prob->constraints->state->empty_rows->len == 0);
        assert(empty_cols_drained(prob));
        status |= run_trivial_explorers(prob, stgs);
        assert(prob->constraints->state->ston_rows->len == 0);
        assert(!(status & REDUCED));
        RETURN_IF_NOT_UNCHANGED(status);
        stats->nnz_removed_parallel_cols += (size_t) (nnz_before - *nnz);
    }

    if (prob->constraints->n_cones > 0)
    {
        nnz_before = *nnz;
        clock_gettime(CLOCK_MONOTONIC, &timer.start);
        status = process_cones(prob, stgs, stats);
        clock_gettime(CLOCK_MONOTONIC, &timer.end);
        stats->time_cones += GET_ELAPSED_SECONDS(timer);
        RETURN_IF_INFEASIBLE(status);
        assert(prob->constraints->state->empty_rows->len == 0);
        /* TODO: should we run trivial explorers here? */
        status |= run_trivial_explorers(prob, stgs);
        assert(!(status & REDUCED));
        RETURN_IF_NOT_UNCHANGED(status);
        stats->nnz_removed_cones += (size_t) (nnz_before - *nnz);
    }

    return status;
}

static bool populate_presolved_problem(Presolver *presolver)
{
    PresolverImpl *impl = (PresolverImpl *) presolver;
    Constraints *constraints = presolver->prob->constraints;
    const Matrix *A = constraints->A;
    const Matrix *P = presolver->prob->obj->P;
    if ((!impl->wide && A->nnz > INT_MAX) || (P && P->nnz > INT_MAX)) return false;

    double *lbs = (double *) ps_malloc(MAX(A->n, 1), sizeof(double));
    double *ubs = (double *) ps_malloc(MAX(A->n, 1), sizeof(double));
    int64_t *Ap64 =
        impl->wide ? (int64_t *) ps_malloc(A->m + 1, sizeof(int64_t)) : NULL;
    int *Ap = impl->wide ? NULL : (int *) ps_malloc(A->m + 1, sizeof(int));
    int *Pp = P ? (int *) ps_malloc(P->m + 1, sizeof(int)) : NULL;
    if (!lbs || !ubs || (!Ap && !Ap64) || (P && !Pp))
    {
        free(lbs);
        free(ubs);
        free(Ap64);
        free(Ap);
        free(Pp);
        return false;
    }
    for (size_t i = 0; i < A->n; ++i)
    {
        lbs[i] = constraints->bounds[i].lb;
        ubs[i] = constraints->bounds[i].ub;
    }
    for (size_t i = 0; i <= A->m; ++i)
    {
        if (Ap64)
            Ap64[i] = A->p[i].start;
        else
            Ap[i] = (int) A->p[i].start;
    }
    if (P)
    {
        assert(P->m == A->n && P->n == A->n);
        for (size_t i = 0; i <= P->m; ++i) Pp[i] = (int) P->p[i].start;
    }

    if (Ap64)
    {
        impl->reduced64 =
            (ProblemData64){.m = A->m,
                            .n = A->n,
                            .nnz = A->nnz,
                            .Ax = A->x,
                            .Ai = A->i,
                            .Ap = Ap64,
                            .lhs = constraints->lhs,
                            .rhs = constraints->rhs,
                            .lbs = lbs,
                            .ubs = ubs,
                            .c = presolver->prob->obj->c,
                            .obj_offset = presolver->prob->obj->offset};
    }
    else
    {
        *presolver->reduced_prob =
            (ProblemData){.m = A->m,
                          .n = A->n,
                          .nnz = (size_t) A->nnz,
                          .Ax = A->x,
                          .Ai = A->i,
                          .Ap = Ap,
                          .lhs = constraints->lhs,
                          .rhs = constraints->rhs,
                          .lbs = lbs,
                          .ubs = ubs,
                          .c = presolver->prob->obj->c,
                          .obj_offset = presolver->prob->obj->offset,
                          .cones = constraints->cones,
                          .n_cones = constraints->n_cones,
                          .Px = P ? P->x : NULL,
                          .Pi = P ? P->i : NULL,
                          .Pp = Pp,
                          .Pnnz = P ? (size_t) P->nnz : 0};
    }
    return true;
}

static void clear_reduced_problem64(Presolver *presolver)
{
    PresolverImpl *impl = (PresolverImpl *) presolver;
    free((void *) impl->reduced64.Ap);
    free((void *) impl->reduced64.lbs);
    free((void *) impl->reduced64.ubs);
    impl->reduced64 = (ProblemData64){0};
}

/* Frees the arrays of the reduced problem that the presolver allocated in
   'populate_presolved_problem' (the others alias internal storage). They are
   const for the user, so the qualifier is cast away here; the memory came from
   malloc. */
static void free_reduced_problem_arrays(ProblemData *reduced_prob)
{
    free((void *) reduced_prob->Ap);
    free((void *) reduced_prob->Pp);
    free((void *) reduced_prob->lbs);
    free((void *) reduced_prob->ubs);
    reduced_prob->Ap = NULL;
    reduced_prob->Pp = NULL;
    reduced_prob->lbs = NULL;
    reduced_prob->ubs = NULL;
}

static inline void print_start_message(const PresolveStats *stats)
{
    printf("\n\t       PSLP v%s - LP/QP presolver \n\t(c) Daniel "
           "Cederberg, Stanford University, 2025\n",
           PSLP_VERSION);
    printf("Original problem:  %zu rows, %zu columns, %zu nnz, %zu nnz in P\n",
           stats->n_rows_original, stats->n_cols_original, stats->nnz_original,
           stats->Pnnz_original);
}

static inline void print_end_message(const Matrix *A, const PresolveStats *stats)
{
    printf("Presolved problem: %zu rows, %zu columns, %" PRId64
           " nnz, %zu nnz in P\n",
           A->m, A->n, A->nnz, stats->Pnnz_reduced);
    printf("PSLP init, fold & run time : %.3f, %.3f, %.3f seconds\n",
           stats->time_init, stats->time_lp_fold, stats->time_presolve);
}

static inline void print_infeas_or_unbnd_message(PresolveStatus status)
{
    if (status == INFEASIBLE)
    {
        printf("PSLP declares problem as infeasible.\n");
        return;
    }
    else if (status == UNBNDORINFEAS)
    {
        printf("PSLP declares problem as infeasible or unbounded.\n");
        return;
    }

    // should never reach here
    assert(false);
}

static inline PresolveStatus final_status(PresolveStats *stats)
{
    if (stats->n_cols_original == stats->n_cols_reduced &&
        stats->n_rows_original == stats->n_rows_reduced &&
        stats->nnz_original == stats->nnz_reduced)
    {
        return UNCHANGED;
    }
    else
    {
        return REDUCED;
    }
}

/* Frees the memory that only presolve uses. Postsolve keeps the recorded
   reductions and the row/column mappings. */
static void free_presolve_scratch(Problem *prob)
{
    free_matrix(prob->constraints->AT);
    prob->constraints->AT = NULL;
    free_work_scratch(prob->constraints->state->work);
}

PresolveStatus run_presolver(Presolver *presolver)
{
    Timer inner_timer, outer_timer;
    int64_t nnz_before_cycle, nnz_after_cycle;
    int64_t nnz_before_phase, nnz_after_phase;
    int64_t nnz_before_reduction;
    Problem *prob = presolver->prob;
    PresolveStats *stats = presolver->stats;
    Matrix *A = presolver->prob->constraints->A;
    const Settings *stgs = presolver->stgs;
    Complexity curr_complexity = FAST;
    bool terminate = false;
    PresolveStatus status = UNCHANGED;
    clock_gettime(CLOCK_MONOTONIC, &outer_timer.start);

    if (stgs->verbose)
    {
        print_start_message(stats);
    }

    // initial check for variables with closed bounds
    nnz_before_reduction = A->nnz;
    status = remove_variables_with_close_bounds(prob);
    stats->nnz_removed_trivial += (size_t) (nnz_before_reduction - A->nnz);
    terminate = (status != UNCHANGED);

    // ------------------------------------------------------------------------
    // Main loop for the presolver. The logic is organized into phases and
    // cycles. A phase is a sequence of presolvers belonging to a certain
    // complexity class. The cycle resets after the medium presolvers.
    // ------------------------------------------------------------------------
    nnz_before_cycle = A->nnz;
    nnz_after_cycle = A->nnz; /* to avoid unitialized variable warning */
    while (!terminate)
    {
        // before each phase we run the trivial presolvers
        nnz_before_reduction = A->nnz;
        status = run_trivial_explorers(prob, stgs);

        // run_trivial_explorers returns something else than UNCHANGED only
        // if the problem is detected to be infeasible or unbounded
        if (status != UNCHANGED)
        {
            break;
        }

        stats->nnz_removed_trivial += (size_t) (nnz_before_reduction - A->nnz);
        DEBUG(run_debugger_problem(prob, false));
        nnz_before_phase = A->nnz;

        // apply presolvers belonging to a certain complexity class
        if (curr_complexity == FAST)
        {
            nnz_before_reduction = A->nnz;
            RUN_AND_TIME(run_fast_explorers, inner_timer,
                         stats->time_fast_reductions, status, prob, stgs, stats);
            stats->nnz_removed_fast += (size_t) (nnz_before_reduction - A->nnz);
        }
        else if (curr_complexity == MEDIUM)
        {
            RUN_AND_TIME(run_medium_explorers, inner_timer,
                         stats->time_medium_reductions, status, prob, stgs, stats);
            nnz_after_cycle = A->nnz;
        }

        nnz_after_phase = A->nnz;

        terminate =
            update_termination(nnz_after_cycle, nnz_before_cycle, curr_complexity,
                               status, stgs->max_time, outer_timer, stgs->verbose);

        if (curr_complexity == MEDIUM)
        {
            // a new cycle starts after the medium presolvers
            nnz_before_cycle = nnz_after_cycle;
        }

        curr_complexity =
            update_complexity(curr_complexity, nnz_before_phase, nnz_after_phase);
    }

    if (status != UNCHANGED)
    {
        // problem detected to be infeasible or unbounded
        if (stgs->verbose)
        {
            print_infeas_or_unbnd_message(status);
        }
        return status;
    }

    if (stgs->relax_bounds)
    {
        remove_redundant_bounds(prob->constraints);
    }

    problem_clean(prob);
    DEBUG(run_debugger_problem(prob, true));
    stats->n_rows_reduced = A->m;
    stats->n_cols_reduced = A->n;
    stats->nnz_reduced = (size_t) A->nnz;
    stats->Pnnz_reduced = prob->obj->P ? (size_t) prob->obj->P->nnz : 0;
    stats->n_cones_reduced = prob->constraints->n_cones;
    stats->n_cone_rows_reduced =
        stats->n_cones_reduced > 0
            ? A->m - (size_t) prob->constraints->cones[0].start
            : 0;
    DEBUG(run_debugger_stats_consistency_check(stats));
    if (!populate_presolved_problem(presolver))
    {
        free_presolve_scratch(prob);
        return PSLP_OUT_OF_MEMORY;
    }

    free_presolve_scratch(prob);

    clock_gettime(CLOCK_MONOTONIC, &outer_timer.end);
    stats->time_presolve = GET_ELAPSED_SECONDS(outer_timer);

    if (stgs->verbose)
    {
        print_end_message(A, stats);
    }

    return final_status(stats);
}

void free_presolver_reduced_problem(Presolver *presolver)
{

    // 'Ap' is non-null when 'run_presolver' has populated the reduced problem.
    // Bailing out here keeps this function safe to call before a successful
    // presolve.
    if (!presolver || (!get_reduced_problem64(presolver) &&
                       (!presolver->reduced_prob || !presolver->reduced_prob->Ap)))
    {
        return;
    }

    ProblemData *reduced_prob = presolver->reduced_prob;
    Problem *prob = presolver->prob;
    if (prob)
    {
        Constraints *constraints = prob->constraints;
        if (constraints)
        {
            free_matrix(constraints->A);
            constraints->A = NULL;
            free_matrix(constraints->AT);
            constraints->AT = NULL;
            PS_FREE(constraints->lhs);
            PS_FREE(constraints->rhs);
            PS_FREE(constraints->bounds);
            PS_FREE(constraints->row_tags);
            PS_FREE(constraints->col_tags);
            PS_FREE(constraints->cones);
        }
        if (prob->obj)
        {
            PS_FREE(prob->obj->c);
            free_matrix(prob->obj->P);
            prob->obj->P = NULL;
        }
    }

    clear_reduced_problem64(presolver);
    if (reduced_prob)
    {
        reduced_prob->Ax = NULL;
        reduced_prob->Ai = NULL;
        reduced_prob->lhs = NULL;
        reduced_prob->rhs = NULL;
        reduced_prob->c = NULL;
        reduced_prob->Px = NULL;
        reduced_prob->Pi = NULL;
        reduced_prob->cones = NULL;
        reduced_prob->n_cones = 0;
        free_reduced_problem_arrays(reduced_prob);
    }
}

/* Allocates presolver->sol on the first postsolve call. Returns false if the
   allocation fails. */
static bool ensure_solution(Presolver *presolver)
{
    if (presolver->sol)
    {
        return true;
    }

    presolver->sol = new_solution(presolver->stats->n_rows_original,
                                  presolver->stats->n_cols_original);
    if (!presolver->sol)
    {
        PSLP_FAIL_MSG(presolver->stgs, "out of memory when allocating the "
                                       "postsolved solution");
        return false;
    }
    return true;
}

bool postsolve(Presolver *presolver, const double *x, const double *y,
               const double *z)
{
    Timer timer;
    PresolveStats *stats = presolver->stats;
    if (!ensure_solution(presolver))
    {
        return false;
    }
    Solution *sol = presolver->sol;
    State *data = presolver->prob->constraints->state;
    PostsolveInfo *postsolve_info = data->postsolve_info;
    const FoldMaps *fold_maps = data->work->fold_maps;
    /* With a fold the records live in the folded problem: replay them there,
       then lift to the original. */
    Solution *target = fold_maps ? data->work->folded_sol : sol;
    clock_gettime(CLOCK_MONOTONIC, &timer.start);
    postsolver_update(postsolve_info, stats->n_cols_reduced, stats->n_rows_reduced,
                      data->work->mappings->cols, data->work->mappings->rows);
    postsolver_run(postsolve_info, target, x, y, z);
    if (fold_maps)
    {
        fold_postsolve(fold_maps, (int) sol->dim_y, (int) sol->dim_x, target->x,
                       target->y, target->z, sol->x, sol->y, sol->z);
    }
    if (data->work->row_differencing)
    {
        row_differencing_postsolve_duals(data->work->row_differencing, sol->y);
    }
    clock_gettime(CLOCK_MONOTONIC, &timer.end);
    stats->time_postsolve = GET_ELAPSED_SECONDS(timer);

    if (presolver->stgs->verbose)
    {
        printf("PSLP postsolve time: %.4f seconds\n", stats->time_postsolve);
    }
    return true;
}

static void compute_primal_infeas_ray_z(double *z, const Matrix *A, const double *y)
{
    for (size_t j = 0; j < A->n; ++j)
    {
        z[j] = 0.0;
    }

    for (size_t i = 0; i < A->m; ++i)
    {
        for (int64_t p = A->p[i].start; p < A->p[i].end; ++p)
        {
            z[A->i[p]] -= A->x[p] * y[i];
        }
    }
}

bool postsolve_primal_infeas_ray(Presolver *presolver, const double *y,
                                 double *y_orig)
{
    Timer timer;
    PresolveStats *stats = presolver->stats;
    State *data = presolver->prob->constraints->state;
    PostsolveInfo *postsolve_info = data->postsolve_info;
    const ProblemData *reduced_prob = presolver->reduced_prob;
    size_t len_z = MAX((size_t) 1, stats->n_cols_reduced);
    double *z;
    if (data->work->fold_maps)
    {
        PSLP_FAIL_MSG(presolver->stgs, "postsolve_primal_infeas_ray is not "
                                       "supported with lp_fold yet");
        return false;
    }
    if (stats->n_cones_original > 0)
    {
        PSLP_FAIL_MSG(presolver->stgs,
                      "postsolve_primal_infeas_ray is not "
                      "supported for problems with cone blocks yet");
        return false;
    }
    if (!get_reduced_problem64(presolver) && (!reduced_prob || !reduced_prob->Ax))
    {
        // The reduced constraint matrix was released by
        // 'free_presolver_reduced_problem', so the ray cannot be recovered.
        PSLP_FAIL_MSG(presolver->stgs, "postsolve_primal_infeas_ray called after "
                                       "free_presolver_reduced_problem");
        return false;
    }
    if (!ensure_solution(presolver))
    {
        return false;
    }
    Solution *sol = presolver->sol;
    z = (double *) ps_malloc(len_z, sizeof(double));
    if (!z)
    {
        PSLP_FAIL_MSG(presolver->stgs,
                      "out of memory in postsolve_primal_infeas_ray");
        return false;
    }

    clock_gettime(CLOCK_MONOTONIC, &timer.start);
    compute_primal_infeas_ray_z(z, presolver->prob->constraints->A, y);
    postsolver_update(postsolve_info, stats->n_cols_reduced, stats->n_rows_reduced,
                      data->work->mappings->cols, data->work->mappings->rows);
    postsolver_run_primal_infeas_ray(postsolve_info, sol, y, z);
    if (data->work->row_differencing)
    {
        row_differencing_postsolve_duals(data->work->row_differencing, sol->y);
    }
    for (int i = 0; i < sol->dim_y; ++i)
    {
        y_orig[i] = sol->y[i];
    }
    PS_FREE(z);
    clock_gettime(CLOCK_MONOTONIC, &timer.end);
    stats->time_postsolve = GET_ELAPSED_SECONDS(timer);

    if (presolver->stgs->verbose)
    {
        printf("PSLP postsolve time: %.4f seconds\n", stats->time_postsolve);
    }
    return true;
}

bool postsolve_dual_infeas_ray(Presolver *presolver, const double *x, double *x_orig)
{
    Timer timer;
    PresolveStats *stats = presolver->stats;
    State *data = presolver->prob->constraints->state;
    PostsolveInfo *postsolve_info = data->postsolve_info;
    if (data->work->fold_maps)
    {
        PSLP_FAIL_MSG(presolver->stgs, "postsolve_dual_infeas_ray is not "
                                       "supported with lp_fold yet");
        return false;
    }
    if (stats->n_cones_original > 0)
    {
        PSLP_FAIL_MSG(presolver->stgs,
                      "postsolve_dual_infeas_ray is not "
                      "supported for problems with cone blocks yet");
        return false;
    }
    if (!ensure_solution(presolver))
    {
        return false;
    }
    Solution *sol = presolver->sol;

    clock_gettime(CLOCK_MONOTONIC, &timer.start);
    postsolver_update(postsolve_info, stats->n_cols_reduced, stats->n_rows_reduced,
                      data->work->mappings->cols, data->work->mappings->rows);
    postsolver_run_dual_infeas_ray(postsolve_info, sol, x);
    for (int i = 0; i < sol->dim_x; ++i)
    {
        x_orig[i] = sol->x[i];
    }
    clock_gettime(CLOCK_MONOTONIC, &timer.end);
    stats->time_postsolve = GET_ELAPSED_SECONDS(timer);

    if (presolver->stgs->verbose)
    {
        printf("PSLP postsolve time: %.4f seconds\n", stats->time_postsolve);
    }
    return true;
}

void free_presolver(Presolver *presolver)
{
    if (presolver == NULL)
    {
        return;
    }

    clear_reduced_problem64(presolver);
    free_problem(presolver->prob);
    PS_FREE(presolver->stats);

    if (presolver->reduced_prob)
    {
        free_reduced_problem_arrays(presolver->reduced_prob);
        PS_FREE(presolver->reduced_prob);
    }

    free_solution(presolver->sol);

    free((PresolverImpl *) presolver);
}
