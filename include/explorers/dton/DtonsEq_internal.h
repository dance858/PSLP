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

#ifndef DTONS_EQ_INTERNAL_H
#define DTONS_EQ_INTERNAL_H

/* Workspace and round kernels of the doubleton eliminator. Internal to the
   DtonsEq*.c files and included by the unit tests. */

#include "DtonsEq.h"
#include "Substitution.h"
#include <stdbool.h>
#include <stddef.h>
struct Problem;
struct Work;

/* What a claim keeps besides its substitution in the round: the doubleton row
   aij * x_j + aik * x_k = rhs that gives the substitution of x_k. For a claim
   of dton_claim that is the row of A, for a claim of dton_cascade the row as
   the round leaves it. */
typedef struct DtonClaim
{
    int j; /* stay column */
    double aik;
    double aij;
    double rhs;
} DtonClaim;

/* Scratch for the doubleton eliminator (work->dton). */
typedef struct DtonWorkspace
{
    SubstRound *round;   /* the substitutions of the round's claims, owned */
    DtonClaim *claims;   /* [round->cap] indexed like the substitutions */
    int *claimed_in_row; /* [n_rows] claimed columns per row, zero outside
                            dton_cascade */
    int *counted_rows;   /* [n_rows] the rows with a nonzero count, borrowed */
    int n_counted;
    int *cand_rows; /* [n_rows] dton_cascade's stack of candidate rows,
                       borrowed */
} DtonWorkspace;

/* Points the borrowed arrays at the presolver's shared scratch and empties the
   round. Once per call of the eliminator, before any kernel runs. */
void dton_workspace_init(DtonWorkspace *dton_work, struct Work *work);

/* The sparser column of a doubleton equality row is eliminated unless its
   coefficient is below this fraction of the other one. Bounds the direct
   multiplier |aij / aik| by 1 / DTON_PIVOT_RATIO per link. */
#define DTON_PIVOT_RATIO 1e-1

/* A doubleton equality row stays in the problem when its smaller coefficient
   is below this fraction of the larger one. */
#define DTON_REJECT_RATIO 1e-5

/* Which entry (0 or 1) of a doubleton equality row to substitute. */
int dton_choose_subst(const double *row_vals, int col_size0, int col_size1);

/* QP version of dton_choose_subst. A column with entries in P can only be
   substituted into another column in P, and only if that causes no fill-in
   in P, i.e. its row of P is a single positive diagonal (sub0/sub1).
   Returns -1 if the row cannot be eliminated, which includes a row whose
   coefficients differ by more than 1 / DTON_REJECT_RATIO. */
int dton_choose_subst_qp(const double *row_vals, int col_size0, int col_size1,
                         bool in_P0, bool in_P1, bool sub0, bool sub1);

/* Makes a one-sided doubleton row an equality when one of its columns can be
   pushed until the row is tight, and puts it on the worklist. */
void dton_tighten_columns(struct Problem *prob);

/* Same as dton_tighten_columns, but only for the columns that the last row
   edit changed. */
void dton_tighten_changed_columns(struct Problem *prob);

/* Makes room for n claims per round. False if an allocation fails. */
bool dton_reserve_claims(struct Problem *prob, DtonWorkspace *dton_work, size_t n);

/* The flags of a column pair for dton_choose_subst_qp: in_P[t] when column t is
   in P, sub[t] when it can be substituted into the other one without fill-in. */
void dton_P_flags(const struct Problem *prob, int col0, int col1, bool *in_P,
                  bool *sub);

/* Phase 1: claims the substituted column of every eliminable row and leaves
   the rows it defers on the worklist. A claim is the substitution of the
   column by the row's other column, which another row may have claimed. False
   if the round could not be reserved. */
bool dton_claim(struct Problem *prob, DtonWorkspace *dton_work);

/* Phase 2: composes the claims onto columns that stay and breaks cycles, see
   subst_compose. The row of a dropped claim stays in the problem. */
void dton_compose(DtonWorkspace *dton_work);

/* Phase 2b: claims the rows that the round's substitutions turn into doubleton
   equalities, cascade after cascade. */
void dton_cascade(struct Problem *prob, DtonWorkspace *dton_work);

/* Phase 3: transfers the bounds of the columns claimed by dton_claim onto
   their stay columns. INFEASIBLE if a transfer contradicts a bound. */
PresolveStatus dton_transfer_bounds(struct Problem *prob, DtonWorkspace *dton_work);

/* Phase 3b: emits the postsolve records of the round. A column claimed by
   dton_cascade transfers its bounds here, right before its own records.
   INFEASIBLE if such a transfer contradicts a bound. Phase 4 is subst_apply. */
PresolveStatus dton_record(struct Problem *prob, DtonWorkspace *dton_work);

#endif
