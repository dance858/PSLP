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

#ifndef FOLD_POSTSOLVE_H
#define FOLD_POSTSOLVE_H

#include "fold.h"

/* Lifts a primal-dual point of the folded problem to the original. In the sum
   convention x is copied, y is divided by the row class size and z by the
   column class size; the scaling of the fold (see 'fold_scale') is undone
   first. */
void fold_postsolve(const FoldMaps *maps, int n_rows, int n_cols,
                    const double *x_folded, const double *y_folded,
                    const double *z_folded, double *x, double *y, double *z);

/* Maps a primal-dual point of the original problem to the folded one, the
   inverse of 'fold_postsolve' on optimal points: x averaged over each column
   class, y summed over each row class, then scaled as the fold is. Either part
   is skipped when its output is NULL. */
void fold_map_to_folded(const FoldMaps *maps, int n_rows, int n_cols,
                        const double *x, const double *y, double *x_folded,
                        double *y_folded);

#endif // FOLD_POSTSOLVE_H
