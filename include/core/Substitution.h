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

#ifndef SUBSTITUTION_H
#define SUBSTITUTION_H

/* A round of affine column substitutions x_k = shift + mult * x_target, each
   from an equality row that leaves the problem together with column k. A
   round runs in this order:
     subst_push        for every substitution. Its target may be substituted
                       by another substitution of the round.
     subst_compose     maps every substituted column onto a column that
                       stays, and breaks cycles
     subst_push_late   for every substitution found on the composed round
     subst_apply       rewrites A, the sides, the objective and AT as one row
                       edit (RowEdits.h), and empties the round
   Nothing here knows where a substitution comes from. Bounds and postsolve
   records are the caller's and come before the apply. */

#include "SparseAccumulator.h"
#include <assert.h>
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
struct Constraints;
struct Matrix;
struct Problem;
struct Work;

typedef struct Substitution
{
    int k;      /* substituted column */
    int target; /* column it is expressed in */
    int row;    /* equality row that leaves with k */
    double mult;
    double shift;
} Substitution;

/* col_to_target of a target that the apply has not declared to its row edit. */
#define SUBST_NEW_TARGET (-2)

/* Accumulator flag: a substitution contributed to the entry. */
#define SUBST_ACC_MODIFIED ((uint8_t) 1)

typedef struct SubstRound
{
    int n_rows; /* rows of A at allocation */
    int n_cols; /* cols of A at allocation */

    Substitution *substs; /* [cap] in push order */
    int n_substs;
    int n_composed; /* substitutions [n_composed, n_substs) were pushed late */
    int cap;
    int *subst_of_col; /* [n_cols] index of a column's substitution, else -1 */
    int *order;        /* [cap] the composed round, each substitution after
                          the one of its target, the late ones last */

    uint8_t *mark; /* [cap] scratch of subst_compose */

    /* scratch of subst_apply */
    int *col_to_target;   /* [n_cols] -1, or for a target SUBST_NEW_TARGET and
                             inside the apply its index in the row edit */
    uint64_t *swept_rows; /* [ceil(n_rows / 64)] bitmap, zero between rounds */
    SparseAccumulator acc;
    int *sort_aux; /* [n_cols] */
} SubstRound;

/* NULL if an allocation fails. */
SubstRound *subst_round_new(size_t n_rows, size_t n_cols);
void subst_round_free(SubstRound *round);

/* Borrows the per-column arrays from work and empties the round. Once per call
   of the explorer. */
void subst_round_init(SubstRound *round, struct Work *work);

/* Makes room for n substitutions per round. False if an allocation fails. */
bool subst_reserve(struct Constraints *constraints, SubstRound *round, size_t n);

/* Appends a substitution. Returns its index. */
static inline int subst_push(SubstRound *round, int k, int target, int row,
                             double mult, double shift)
{
    assert(round->n_substs < round->cap && round->subst_of_col[k] < 0);
    int idx = round->n_substs++;
    round->substs[idx] = (Substitution) {k, target, row, mult, shift};
    round->subst_of_col[k] = idx;
    return idx;
}

/* Composes the substitutions so that no target of the round is substituted.
   A cycle loses one of its substitutions. Returns the number of dropped ones.
   If it is not 0, the kept ones are renumbered in order and old_index[idx],
   with room for every substitution, is the former index of substitution idx. */
int subst_compose(SubstRound *round, int *old_index);

/* True if a substitution of the composed round is expressed in col. */
static inline bool subst_is_target(const SubstRound *round, int col)
{
    return round->col_to_target[col] != -1;
}

/* Appends a substitution to the composed round. Its target is not substituted
   and k is no target. Returns its index. */
static inline int subst_push_late(SubstRound *round, int k, int target, int row,
                                  double mult, double shift)
{
    assert(round->subst_of_col[target] < 0 && !subst_is_target(round, k));
    int idx = subst_push(round, k, target, row, mult, shift);
    round->order[idx] = idx;
    round->col_to_target[target] = SUBST_NEW_TARGET;
    return idx;
}

/* Puts 'row' with the round applied in round->acc. Returns the shift of its
   sides. */
double subst_accumulate_row(SubstRound *round, const struct Matrix *A, int row);

/* False for an accumulated entry that a substitution cancelled to exactly 0. */
static inline bool subst_keeps_entry(const SparseAccumulator *acc, int col)
{
    return acc->flags[col] != SUBST_ACC_MODIFIED || acc->value[col] != 0.0;
}

/* Applies the composed round and empties it. */
void subst_apply(struct Problem *prob, SubstRound *round);

#endif // SUBSTITUTION_H
