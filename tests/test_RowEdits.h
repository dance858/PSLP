#ifndef TEST_ROW_EDITS_H
#define TEST_ROW_EDITS_H

#include "Activity.h"
#include "Constraints.h"
#include "Locks.h"
#include "Matrix.h"
#include "RowEdits.h"
#include "State.h"
#include "Workspace.h"
#include "glbopts.h"
#include "minunit.h"
#include "test_Constraints.h"
#include "test_macros.h"

// Test 1: a row edit that updates AT in place
// Test 2: the same edit through a rebuild of AT

static int counter_row_edits = 0;

/* One edit on
     r0:   x0 - x1 + x2      = 4
     r1: 2 x0           - x3 = 2
     r2:   x0 + x1      + x3 = 1
   that removes x3 = 2 x0 - 2 through r1: r1 is dropped, r2 becomes
   3 x0 + x1 = 3 and x3 is dropped. AT is updated in place when rebuild_frac
   is large and rebuilt when it is zero. */
static char *row_edit_case(double rebuild_frac)
{
    double vals[] = {1, -1, 1, 2, -1, 1, 1, 1};
    int cols[] = {0, 1, 2, 0, 3, 0, 1, 3};
    int row_starts[] = {0, 3, 5, 8};
    int n_rows = 3;
    int n_cols = 4;
    int nnz = 8;
    int work_n_cols[4];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 4);
    double lhs[3] = {4, 2, 1};
    double rhs[3] = {4, 2, 1};
    Bound bounds[4];
    init_bounds(bounds, -10, 10, n_cols);
    Lock locks[] = {{.up = 3, .down = 3},
                    {.up = 2, .down = 2},
                    {.up = 1, .down = 1},
                    {.up = 2, .down = 2}};
    int row_sizes[] = {3, 2, 3};
    int col_sizes[] = {3, 2, 1, 2};
    Activity activities[3] = {0};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    ColTag col_tags[4] = {0};
    Work *work = new_work(n_rows, n_cols, false);
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, work, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);
    RowEdits *edits = &constraints->row_edits;
    edits->rebuild_frac = rebuild_frac;
    iVec_clear_no_resize(data->dton_rows);

    mu_assert("reserve", row_edits_reserve(constraints, 1));
    open_row_edit(constraints);
    drop_row(constraints, 1);
    int idx = add_changed_col(constraints, 0);
    expect_col_changes(constraints, idx, col_sizes[3]);
    begin_row_rewrites(constraints);
    mu_assert("planned path", edits->merge == (rebuild_frac > 0.0));

    /* r2 := 3 x0 + x1, with its sides shifted by 1 * (-2) */
    int64_t start = A->p[2].start;
    A->i[start] = 0;
    A->x[start] = 3.0;
    A->i[start + 1] = 1;
    A->x[start + 1] = 1.0;
    log_col_change(edits, idx, 2, 3.0);
    finish_row_rewrite(constraints, 2, 2, -2.0);
    drop_col(constraints, 3);
    close_row_edit(constraints);

    /* rows */
    int correct_row_sizes[] = {3, SIZE_INACTIVE_ROW, 2};
    mu_assert("row sizes", ARRAYS_EQUAL_INT(row_sizes, correct_row_sizes, 3));
    mu_assert("r1 inactive",
              HAS_TAG(row_tags[1], R_TAG_INACTIVE) && A->p[1].end == A->p[1].start);
    mu_assert("r2 range", row_range_length(A->p[2]) == 2 && A->nnz == 5);
    mu_assert("r2 sides", lhs[2] == 3.0 && rhs[2] == 3.0);
    mu_assert("r2 activity", activities[2].min == -40.0 &&
                                 activities[2].max == 40.0 &&
                                 activities[2].n_inf_min == 0);
    mu_assert("r2 is a new doubleton equality",
              data->dton_rows->len == 1 && data->dton_rows->data[0] == 2);

    /* columns */
    mu_assert("executed path", edits->merge == (rebuild_frac > 0.0));
    mu_assert("AT nnz", AT->nnz == 5);
    mu_assert("x0 in AT", at_col_is(AT, 0, (int[]) {0, 2}, (double[]) {1, 3}, 2));
    mu_assert("x1 in AT", at_col_is(AT, 1, (int[]) {0, 2}, (double[]) {-1, 1}, 2));
    mu_assert("x3 empty in AT", row_range_length(AT->p[3]) == 0);
    mu_assert("x3 inactive", HAS_TAG(col_tags[3], C_TAG_INACTIVE) &&
                                 col_sizes[3] == SIZE_INACTIVE_COL);
    mu_assert("x0 size", col_sizes[0] == 2);
    mu_assert("x0 locks", locks[0].up == 2 && locks[0].down == 2);
    mu_assert("changed columns readable",
              edits->n_cols == 1 && edits->cols[0].col == 0);
    mu_assert("no new empty or singleton column", data->empty_cols->len == 0 &&
                                                      data->ston_cols->len == 1 &&
                                                      data->ston_cols->data[0] == 2);

    free_matrix(A);
    free_matrix(AT);
    PS_FREE(constraints->AT_slots.cap);
    PS_FREE(edits->cols);
    PS_FREE(edits->log_row);
    PS_FREE(edits->log_val);
    PS_FREE(constraints);
    free_state(data);
    free_work(work);
    PS_FREE(row_tags);
    return 0;
}

static char *test_1_row_edits()
{
    return row_edit_case(1e9);
}

static char *test_2_row_edits()
{
    return row_edit_case(0.0);
}

static const char *all_tests_row_edits()
{
    mu_run_test(test_1_row_edits, counter_row_edits);
    mu_run_test(test_2_row_edits, counter_row_edits);
    return 0;
}

int test_row_edits()
{
    const char *result = all_tests_row_edits();
    if (result != 0)
    {
        printf("%s\n", result);
        printf("row edits: TEST FAILED!\n");
    }
    else
    {
        printf("row edits: ALL TESTS PASSED\n");
    }
    printf("row edits: Tests run: %d\n", counter_row_edits);
    return result == 0;
}

#endif // TEST_ROW_EDITS_H
