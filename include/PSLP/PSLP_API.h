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

/* Public header containing the outward facing API. Together with the other
   files in the folder "PSLP", it includes the input/output data structs
   and the API functions.

   The presolver handles quadratic programs of the form

       minimize    (1/2) x'Px + c'x + obj_offset
       subject to  lhs <= Ax <= rhs
                   lbs <= x <= ubs

   with P symmetric positive semidefinite. An LP is the special case P = 0
   (see new_presolver). The same struct, ProblemData, describes the problem
   given to the presolver and the reduced problem it returns. */
#ifndef PRESOLVER_H
#define PRESOLVER_H

#include <stdint.h>

#ifdef __cplusplus
#include <cstdbool>
#include <cstddef> // size_t
extern "C"
{
#else
#include <stdbool.h>
#include <stddef.h>
#endif

#include "PSLP_status.h"

    /* forward declarations */
    struct Solution;
    struct Problem;
    struct PresolveStats;

    /* Scaling of the folded problem. A folded column stands for a class of n
       columns and a folded row for a class of m rows.
       - FOLD_SCALING_SUM: no scaling, the folded variable is the common value
         of its class.
       - FOLD_SCALING_ORTHONORMAL: folded columns are scaled by 1 / sqrt(n) and
         folded rows by sqrt(m), which makes the folded problem an orthonormal
         image of the symmetric subspace of the original. */
    typedef enum
    {
        FOLD_SCALING_SUM = 0,
        FOLD_SCALING_ORTHONORMAL = 1
    } FoldScaling;

    typedef struct
    {
        bool ston_cols;
        bool dton_eq;
        bool parallel_rows;
        bool parallel_cols;
        bool primal_propagation;
        // bool clean_small_coeff;
        bool finite_bound_tightening;
        bool dual_fix;
        bool relax_bounds;
        bool lp_fold;
        FoldScaling fold_scaling;
        bool row_differencing;
        double max_time;
        bool verbose;

        /* Some parts of PSLP are multi-threaded. This setting controls the
           number of threads PSLP may use. The value 0 means that PSLP chooses
           the number of threads automatically, which is the smaller of 8 and
           the number of processors the system reports. Note that this setting
           is ignored on Windows, where PSLP always runs single-threaded. */
        int n_threads;

        /* replace rotated cone blocks by diagonal terms of P where possible
           (only for a problem without P) */
        bool rotated_to_P;

        double fold_min_reduction;
    } Settings;

    /* A cone block is a range of consecutive rows of A that is constrained as
       A_B x - r_B in K_B. Here, 'rhs' holds r on these rows. The cone K is given
       by 'type', with s = A_B x - r_B:

         * PSLP_CONE_SOC      s_0 >= ||(s_1, ..., s_{dim-1})||_2, dim >= 1
         * PSLP_CONE_ROTATED  2 s_0 s_1 >= ||(s_2, ..., s_{dim-1})||_2^2 with
                              s_0, s_1 >= 0, dim >= 2
         * PSLP_CONE_EXP      s_0 >= s_1 exp(s_2 / s_1) with s_1 > 0, and its
                              closure s_1 = 0, s_0 >= 0, s_2 <= 0; dim = 3
         * PSLP_CONE_OPAQUE   any set the presolver does not model (a PSD cone,
                              a power cone, ...), dim >= 1

       The presolver may remove rows of an SOC or ROTATED block or the whole
       block. An EXP block is currently passed through like an OPAQUE block,
       but a later version may reduce it.

       An OPAQUE block is never looked at: the reduced problem holds the same
       block with the same 'dim' and the same order of its rows, and no
       information is derived from its rows. The presolver only changes the
       variables the rows are written in (it fixes a variable, substitutes one
       out or merges parallel columns), so the entries of the rows and 'rhs'
       may change and a row may lose all its entries, but s = A_B x - r_B has
       the same value at a point of the reduced problem as at the postsolved
       point (up to the feasibility tolerance when a variable with nearly equal
       bounds is fixed). Postsolve returns the dual variables given for the
       rows of the block unchanged.
     */
    typedef enum
    {
        PSLP_CONE_SOC = 1,
        PSLP_CONE_ROTATED = 2,
        PSLP_CONE_EXP = 3,
        PSLP_CONE_OPAQUE = 4
    } ConeType;

    typedef struct
    {
        ConeType type;
        int start; /* first row of the block */
        int dim;   /* number of rows of the block */
    } ConeBlock;

    /* struct corresponding to a problem min (1/2) x'Px + c'x + obj_offset s.t.
       lhs <= Ax <= rhs,  lbs <= x <= ubs, and A_B x - r_B in K_B for every cone
       block B. It is used both for the problem given to the presolver and for
       the reduced problem returned in 'reduced_prob'. For an LP, set P to NULL
       and Pnnz to 0. The arrays of the reduced problem are owned by the
       presolver and stay valid until 'free_presolver_reduced_problem' or
       'free_presolver' is called. The user must not modify or free them. */
    typedef struct
    {
        /* CSR format of a matrix A of size m x n with nnz non-zeros */
        const double *Ax;
        const int *Ai;
        const int *Ap;
        size_t m;
        size_t n;
        size_t nnz;

        /* lhs and rhs in the form lhs <= Ax <= rhs */
        const double *lhs;
        const double *rhs;
        const double *c;

        /* variable bounds lbs <= x <= ubs */
        const double *lbs;
        const double *ubs;

        /* CSR format of the quadratic objective matrix P (n x n, full
           symmetric matrix). */
        const double *Px;
        const int *Pi;
        const int *Pp;
        size_t Pnnz;

        /* Constant offset of the objective. On input it is the constant term of
           the objective (0 for most problems). In the reduced problem it is the
           input offset plus what the presolver adds when it fixes variables, so
           that objective values of the original and the reduced problem agree.
           This offset should be taken into account on the solver side when
           evaluating the relative optimality gap of the reduced problem. */
        double obj_offset;

        /* Cone blocks on the rows of A. The blocks are contiguous, in
           increasing 'start', and occupy the last rows of A. cones == NULL
           means no blocks. The reduced problem returns its blocks in the same
           form and order, with lhs = rhs = r on their rows. */
        const ConeBlock *cones;
        size_t n_cones;
    } ProblemData;

    /* An LP with 64-bit CSR offsets and int column IDs. As for ProblemData,
       rows must have sorted, unique columns. m and n must fit in int and
       Ap[m] must equal nnz. The presolver copies input arrays and owns the
       arrays in the reduced view. */
    typedef struct
    {
        const double *Ax;
        const int *Ai;
        const int64_t *Ap;
        size_t m;
        size_t n;
        int64_t nnz;

        const double *lhs;
        const double *rhs;
        const double *c;
        const double *lbs;
        const double *ubs;
        double obj_offset;
    } ProblemData64;

    /* struct corresponding to the presolver:
         - 'stats' contains statistics about the presolving process
         - 'stgs' contains the settings used for presolving
         - 'prob' contains the internal problem representation used during
            presolving (it never needs to be accessed by the user)
         - 'reduced_prob' contains the presolved problem after running
            'run_presolver'
         - 'sol' contains the solution to the original problem after running
            'postsolve' (it is NULL until the first postsolve call)
    */
    typedef struct
    {
        struct PresolveStats *stats;
        const Settings *stgs;
        struct Problem *prob;
        ProblemData *reduced_prob;
        struct Solution *sol;
    } Presolver;

    /* The user is responsible for freeing the settings using 'free_settings'. */
    Settings *default_settings(void);
    void free_settings(Settings *stgs);
    void set_settings_true(Settings *stgs);
    void set_settings_false(Settings *stgs);

    /* Initialize presolver, allocate memory, and build internal data structures.
       The presolver maintains internal deep copies of all arrays of 'problem'.
       The user is responsible for freeing the presolver using 'free_presolver'.
       'nnz' and 'Pnnz' can be at most INT_MAX. The 'obj_offset' of 'problem'
       is carried over to the reduced problem.

       The CSR structure of A and P is assumed to be valid (sorted column
       indices, no duplicates, consistent row pointers). The function returns
       NULL if the allocation fails, nnz or Pnnz is too large, an array of P is
       missing although Pnnz > 0, P is not exactly symmetric, or the cone
       blocks are not well formed. */
    Presolver *new_presolver_from_problem(const ProblemData *problem,
                                          const Settings *stgs);

    /* Same as new_presolver_from_problem for an LP with obj_offset = 0, with
       the problem data given as arguments. */
    Presolver *new_presolver(const double *Ax, const int *Ai, const int *Ap,
                             size_t m, size_t n, size_t nnz, const double *lhs,
                             const double *rhs, const double *lbs, const double *ubs,
                             const double *c, const Settings *stgs);

    /* Initialize a wide LP. Returns NULL if the input is invalid or if the
       presolver cannot allocate memory. Use get_reduced_problem64 rather than
       the handle's reduced_prob field, which is NULL on a wide handle. */
    Presolver *new_presolver_from_problem64(const ProblemData64 *problem,
                                            const Settings *stgs);

    /* The reduced view of a wide handle after a successful run. Returns NULL
       for legacy handles and before a result exists or after it is freed. */
    const ProblemData64 *get_reduced_problem64(const Presolver *presolver);

    /* Free the memory allocated for the presolver. */
    void free_presolver(Presolver *presolver);

    /* Runs the presolver. After success, read the reduced problem through
       reduced_prob for a legacy handle or get_reduced_problem64 for a wide
       handle. PSLP_OUT_OF_MEMORY indicates result allocation failure. */
    PresolveStatus run_presolver(Presolver *presolver);

    /* Free the presolved problem data owned by 'presolver' after the caller has
       copied all arrays in 'reduced_prob'. This does not free 'presolver', and
       the caller must still call 'free_presolver' after postsolve. Normal
       postsolve and dual-infeasibility-ray postsolve remain available. Primal-
       infeasibility-ray postsolve is no longer available because it requires
       the reduced constraint matrix. */
    void free_presolver_reduced_problem(Presolver *presolver);

    /* Postsolve the problem given the primal-dual solution (x, y, z) of the
       reduced problem, where z = Px + c - A'y are the multipliers of the
       variable bounds (z = c - A'y for an LP). The convention is that z >= 0
       for a variable at its lower bound, z <= 0 at its upper bound, y >= 0 for
       a row active at its lhs and y <= 0 at its rhs. The function populates
       presolver->sol, so if you're looking for the solution to the original
       problem, you want to look there.

       Returns true on success. Returns false if memory runs out; presolver->sol
       then does not hold the solution. With 'verbose' set, the reason for a
       failure is printed (this holds for all functions below as well). */
    bool postsolve(Presolver *presolver, const double *x, const double *y,
                   const double *z);

    /* Map a primal-dual point (x, y) of the original problem to the reduced
       problem. This can be used to warm start a solver on the reduced problem.
       Must be called after 'run_presolver' has returned UNCHANGED or REDUCED.

       x has length n and y has length m (original dimensions). On return, x_red
       (length reduced_prob->n) and y_red (length reduced_prob->m) hold the
       mapped point and z_red (length reduced_prob->n) holds z_red = c_red -
       A_red^T y_red. Any output pointer may be NULL to skip that part. The
       caller must pass x when x_red is requested, y when y_red is requested,
       and y_red when z_red is requested. The function does not modify
       presolver->sol.

       The semantics are as follows. If (x, y) is an optimal primal-dual point
       of the original problem and 'relax_bounds' is false, (x_red, y_red,
       z_red) is an optimal primal-dual point of the reduced problem.

       Returns true on success and false otherwise. It fails
         * for a QP (currently only implemented for LPs) or if memory runs out;
           x_red, y_red and z_red are then left untouched;
         * if z_red is requested after 'free_presolver_reduced_problem'; x_red
           and y_red are then still computed and z_red is left untouched. */
    bool map_original_sol_to_reduced(Presolver *presolver, const double *x,
                                     const double *y, double *x_red, double *y_red,
                                     double *z_red);

    /* Postsolve a primal infeasibility ray y of the reduced problem.
       The function writes the corresponding ray for the original problem
       to y_orig. It does not check whether y is a valid ray.

       y uses the Farkas sign convention, yi >= 0 when row i is active at its
       rhs, the opposite of postsolve(). It matches Gurobi's FarkasDual.

       Returns true on success. Returns false, and leaves y_orig untouched, for
       a problem with cone blocks or with 'lp_fold' applied (not available
       yet), if called after 'free_presolver_reduced_problem', or if memory
       runs out. */
    bool postsolve_primal_infeas_ray(Presolver *presolver, const double *y,
                                     double *y_orig);

    /* Postsolve a dual infeasibility ray x of the reduced problem.
       The function writes the corresponding ray for the original problem
       to x_orig. It does not check whether x is a valid ray.

       x is an unbounded direction: a recession direction of the constraint
       set with Px = 0 and c'x < 0 (for an LP simply c'x < 0); no sign
       convention involved.

       Returns true on success. Returns false, and leaves x_orig untouched, for
       a problem with cone blocks or with 'lp_fold' applied (not available
       yet), or if memory runs out. */
    bool postsolve_dual_infeas_ray(Presolver *presolver, const double *x,
                                   double *x_orig);

#ifdef __cplusplus
}
#endif

#endif // PRESOLVER_H
