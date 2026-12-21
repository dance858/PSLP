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
#include "RowSlots.h"
#include "SparseAccumulator.h"
#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>
struct Matrix;
struct Problem;
struct Work;

/* One substitution of the round: row 'owner' eliminates column k. Appended in
   claim order. substs.col_subst[k] indexes it (-1 when k is not claimed). */
typedef struct DtonSubst
{
    int k;      /* substituted column */
    int owner;  /* owner row */
    int j;      /* direct stay column */
    int target; /* composed survivor of the round */
    double aik; /* owner row: aij * x_j + aik * x_k = rhs */
    double aij;
    double dir_mult; /* x_k = dir_shift + dir_mult * x_j */
    double dir_shift;
    double mult; /* x_k = shift + mult * x_target */
    double shift;
    double rhs; /* right-hand side of the owner row as the record sees it */
    double Pkk; /* diagonal of a substituted column in P, 0 otherwise */
} DtonSubst;

/* Phases 1-2: the round's substitutions in claim order, compacted after
   composition to the still-eliminated columns. */
typedef struct DtonSubsts
{
    DtonSubst *recs; /* [cap] */
    int *depth;      /* [cap] chain depth after composition. A record of
                        dton_cascade gets a rank above every earlier record. */
    int *order;      /* [cap] record indices by descending chain depth */
    int *succ; /* [cap] compute_chain_depths input: record of the stay column */
    int *drop_priority; /* [cap] compute_chain_depths input: owner row */
    int *stamp;         /* [cap] compute_chain_depths scratch */
    int cap;            /* also sizes DtonTargets.list */
    int n_recs;
    int n_first;    /* records [n_first, n_recs) were claimed by dton_cascade */
    int *col_subst; /* [n_cols] record index of a claimed column, -1 otherwise. Reset
                       through recs. */
} DtonSubsts;

/* Phases 4-5: a surviving column that the round changes. Its part of the
   change log is [log_start, log_end). */
typedef struct DtonTarget
{
    int col;
    int64_t log_start;
    int64_t log_end;
} DtonTarget;

typedef struct DtonTargets
{
    DtonTarget *list; /* [DtonSubsts.cap] each changed column once */
    int n_targets;
    int *col_to_target; /* [n_cols] index into list, -1 otherwise. Reset through
                           list. dton_cascade marks the round's surviving
                           columns with 0 and resets them before it returns. */
} DtonTargets;

/* Phases 4-5: change log of the sweep, one (row, value) tuple for every entry
   of a surviving column the sweep changed, with value 0 for an entry that was
   dropped (A holds no exact zeros, so 0 marks a delete). Every changed column
   has its own segment with rows ascending, which the merge applies onto the
   old column. */
typedef struct DtonLog
{
    int *row;
    double *val;
    int64_t cap;
} DtonLog;

/* Scratch for the doubleton eliminator (work->dton). Only 'AT_slots' persists
   across calls. The rest is per round or per row and is reset through the
   round's own lists. */
typedef struct DtonWorkspace
{
    int n_rows; /* rows of A at allocation */
    int n_cols; /* cols of A at allocation */
    DtonSubsts substs;
    DtonTargets targets;
    uint64_t *swept_rows; /* [ceil(n_rows / 64)] bitmap of the rows the round sweeps.
                             Zero between rounds. */
    SparseAccumulator acc;
    int *sort_aux;       /* [n_cols] scratch of the sweep's sort_ints, borrowed */
    int *claimed_in_row; /* [n_rows] claimed columns per row, counted by
                            dton_cascade and zeroed by dton_apply */
    int *cand_rows;      /* [n_rows] dton_cascade's stack of candidate rows,
                            borrowed */
    DtonLog log;
    RowSlots AT_slots;   /* slots of A transpose's rows */
    bool AT_slots_valid; /* 'AT_slots' matches the layout of A transpose */
    bool merge_round;    /* the round logs its changes and merges them into A
                            transpose. Otherwise A transpose is rebuilt. */
    /* For the tests. Nothing depends on it for correctness. */
    double rebuild_frac; /* rebuild when the affected nnz > frac * nnz (0.25) */
} DtonWorkspace;

/* Accumulator flag: a substitution contributed to the column. */
#define DTON_ACC_MODIFIED ((uint8_t) 1)

/* Number of 64-bit words in a bitmap of n_bits bits. */
static inline int bitmap_words(int n_bits)
{
    return (n_bits + 63) / 64;
}

/* Sets bit 'index' of a bitmap. */
static inline void bitmap_set(uint64_t *bits, int index)
{
    bits[index / 64] |= (uint64_t) 1 << (index % 64);
}

/* Points the borrowed per-column arrays at the presolver's shared scratch and
   initializes them. Once per call of the eliminator, before any kernel runs. */
void dton_workspace_init(DtonWorkspace *dton_work, struct Work *work);

/* The sparser column of a doubleton equality row is eliminated unless its
   coefficient is below this fraction of the other one. Bounds
   |dir_mult| = |aij / aik| by 1 / DTON_PIVOT_RATIO per link. */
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

/* Same as dton_tighten_columns, but no full rescan */
void dton_tighten_changed_columns(struct Problem *prob, const DtonTargets *targets);

/* Reserves the round's per-record arrays for n_records records. False if an
   allocation fails. */
bool dton_reserve_records(DtonWorkspace *dton_work, size_t n_records);

/* The flags of a column pair for dton_choose_subst_qp: in_P[t] when column t is
   in P, sub[t] when it can be substituted into the other one without fill-in,
   with Pkk[t] its diagonal (0 unless the column is in P). */
void dton_P_flags(const struct Problem *prob, int col0, int col1, bool *in_P,
                  bool *sub, double *Pkk);

/* Appends the record of row i eliminating column k into column j, where
   aij x_j + aik x_k = rhs is the row as the record sees it, with the direct
   link as its chain. Returns the index of the record. */
int dton_push_record(DtonWorkspace *dton_work, int i, int k, int j, double aik,
                     double aij, double rhs, double Pkk);

/* Phase 1: claims the substituted column of every eliminable row. False if
   the round's records could not be reserved. */
bool dton_claim(struct Problem *prob, DtonWorkspace *dton_work, int *deferred,
                int *n_deferred);

/* Phase 2: composes the substitution chains and breaks cycles. */
void dton_compose(DtonWorkspace *dton_work, int *deferred, int *n_deferred);

/* Phase 2b: claims the rows that the round's substitutions turn into doubleton
   equalities, cascade after cascade, and appends their records to the depths
   and the order. */
void dton_cascade(struct Problem *prob, DtonWorkspace *dton_work);

/* Accumulates row 'row' of A with the round's substitutions applied (phase 4's
   view of the row) into dton_work->acc. Returns the shift of the row's sides. */
double dton_accumulate_row(DtonWorkspace *dton_work, const struct Matrix *A,
                           int row);

/* Phase 3: transfers the bounds of the first-pass eliminated columns onto
   their stay columns. INFEASIBLE if a transfer contradicts a bound. */
PresolveStatus dton_transfer_bounds(struct Problem *prob, DtonWorkspace *dton_work);

/* Phase 3b: emits the postsolve records of the round. A record claimed by
   dton_cascade transfers its bounds here, right before its own records.
   INFEASIBLE if such a transfer contradicts a bound. */
PresolveStatus dton_record(struct Problem *prob, DtonWorkspace *dton_work);

/* Phase 4: applies the round to A, the row sides, worklists and objective. */
void dton_apply(struct Problem *prob, DtonWorkspace *dton_work, int *deferred,
                int *n_deferred);

/* The full-transpose fallback of dton_update_AT. */
void dton_rebuild_AT(struct Problem *prob, DtonWorkspace *dton_work);

/* Phase 5: brings A transpose up to date. */
void dton_update_AT(struct Problem *prob, DtonWorkspace *dton_work);

#endif
