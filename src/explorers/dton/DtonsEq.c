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

#include "Constraints.h"
#include "Debugger.h"
#include "DtonsEq_internal.h"
#include "Memory_wrapper.h"
#include "Problem.h"
#include "State.h"
#include "Workspace.h"

/* allocation but no initialization */
DtonWorkspace *dton_workspace_new(size_t n_rows, size_t n_cols)
{
    DtonWorkspace *dton_work = (DtonWorkspace *) ps_calloc(1, sizeof(DtonWorkspace));
    RETURN_PTR_IF_NULL(dton_work, NULL);

    dton_work->round = subst_round_new(n_rows, n_cols);
    dton_work->claimed_in_row = (int *) ps_calloc(n_rows, sizeof(int));

    if (!dton_work->round || !dton_work->claimed_in_row)
    {
        dton_workspace_free(dton_work);
        return NULL;
    }

    return dton_work;
}

void dton_workspace_free(DtonWorkspace *dton_work)
{
    RETURN_IF_NULL(dton_work);
    subst_round_free(dton_work->round);
    PS_FREE(dton_work->claims);
    PS_FREE(dton_work->claimed_in_row);
    PS_FREE(dton_work);
}

/* no allocation but initialization */
void dton_workspace_init(DtonWorkspace *dton_work, Work *work)
{
    subst_round_init(dton_work->round, work);
    dton_work->cand_rows = work->mappings->rows;
    dton_work->counted_rows = work->iwork_n_rows;
    dton_work->n_counted = 0;
}

PresolveStatus remove_dton_eq_rows(Problem *prob)
{
    Constraints *constraints = prob->constraints;
    State *state = constraints->state;
    Work *work = state->work;
    DtonWorkspace *dton_work = work->dton;
    dton_workspace_init(dton_work, work);
    iVec *dton_rows = state->dton_rows;

    assert(state->ston_rows->len == 0);
    assert(state->empty_rows->len == 0);
    assert(empty_cols_drained(prob));
    DEBUG(verify_problem_up_to_date(constraints));

    /* dominated inequality rows join the worklist as equalities */
    dton_tighten_columns(prob);

    while (dton_rows->len > 0)
    {
        DEBUG(verify_no_duplicates_sort(dton_rows));

        /* Determine which columns to substitute. From here on the worklist
           holds the rows of the next round: the ones the round defers and
           the doubleton rows it creates. */
        bool progress = dton_claim(prob, dton_work);
        dton_compose(dton_work);
        dton_cascade(prob, dton_work);
        progress = progress && dton_work->round->n_substs > 0;

        if (progress)
        {
            /* transfer bounds for substituted columns */
            if (dton_transfer_bounds(prob, dton_work) == INFEASIBLE)
            {
                return INFEASIBLE;
            }

            /* save postsolve information */
            if (dton_record(prob, dton_work) == INFEASIBLE)
            {
                return INFEASIBLE;
            }

            /* apply the round to the constraints and the objective */
            subst_apply(prob, dton_work->round);
        }

        /* Without progress the deferred rows are the ones the round cannot
           eliminate (a coefficient ratio beyond 1 / DTON_REJECT_RATIO, or both
           columns in P and neither substitutable without fill-in, see
           dton_choose_subst_qp). They stay on the worklist for the next call.
           One that dton_tighten_columns made an equality stays an equality. */
        if (!progress)
        {
            break;
        }

        /* the round may have freed rows for phase 0 */
        dton_tighten_changed_columns(prob);
    }

    DEBUG(verify_problem_up_to_date(constraints));

    return UNCHANGED;
}
