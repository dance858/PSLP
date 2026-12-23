#ifndef TEST_CONSTRAINTS_H
#define TEST_CONSTRAINTS_H

#include "Activity.h"
#include "Constraints.h"
#include "Locks.h"
#include "PSLP_API.h"
#include "State.h"
#include "Workspace.h"
#include "glbopts.h"
#include "minunit.h"
#include "test_macros.h"
#include <stdio.h>

// Test 1 - 2: delete_inactive_rows
// Test 3 - 4: delete_inactive_cols_from_A_and_AT
// Test 5: delete_inactive_rows in two halves
// Test 6: constraints_update_col and constraints_rebuild_AT
// Test 7: constraints_recount_col

static int counter_constraints = 0;

static char *test_1_constraints()
{

    // build constraints object
    double vals[] = {1, -1, 1, 2, -1, 1, 1, 1, 1};
    int cols[] = {0, 1, 2, 0, 3, 0, 1, 2, 3};
    int row_starts[] = {0, 3, 5, 9};
    int n_rows = 3;
    int n_cols = 4;
    int nnz = 9;
    int work_n_cols[4];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 0);
    double lhs[3] = {4, 2, -INF};
    double rhs[3] = {4, 2, 1};
    Bound bounds[4];
    init_bounds(bounds, -10, 10, n_cols);

    Lock locks[] = {{.up = 3, .down = 2},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1}};

    int row_sizes[] = {3, 2, 4};
    int col_sizes[] = {3, 2, 2, 2};
    Activity activities[3] = {0};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    ColTag col_tags[4] = {0};
    Settings *stgs = default_settings();
    Work *work = new_work(n_rows, n_cols, false);
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, work, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);

    // remove row 0
    iVec_append(data->rows_to_delete, 0);
    delete_inactive_rows(constraints);

    // test for correctness
    int correct_col_sizes[] = {2, 1, 1, 2};
    int correct_row_sizes[] = {SIZE_INACTIVE_ROW, 2, 4};
    mu_assert("error col_sizes", ARRAYS_EQUAL_INT(col_sizes, correct_col_sizes, 4));
    mu_assert("error row_sizes", ARRAYS_EQUAL_INT(row_sizes, correct_row_sizes, 3));

    int work_map[4] = {0};
    int new_n_cols = update_column_map(col_sizes, work_map, 4);
    remove_extra_space(A, row_sizes, work_map, new_n_cols);
    int new_n_rows = update_column_map(row_sizes, work_map, 3);
    remove_extra_space(AT, col_sizes, work_map, new_n_rows);

    double A_vals_correct[] = {2, -1, 1, 1, 1, 1};
    int A_cols_correct[] = {0, 3, 0, 1, 2, 3};
    int A_row_starts_correct[] = {0, 2, 6};
    mu_assert("error A", ARRAYS_EQUAL_DOUBLE(A->x, A_vals_correct, 6));
    mu_assert("error A", ARRAYS_EQUAL_INT(A->i, A_cols_correct, 6));
    mu_assert("row starts", check_row_starts(A, A_row_starts_correct));

    double AT_vals_correct[] = {2, 1, 1, 1, -1, 1};
    int AT_cols_correct[] = {0, 1, 1, 1, 0, 1};
    int AT_row_starts_correct[] = {0, 2, 3, 4, 6};
    mu_assert("error AT_vals", ARRAYS_EQUAL_DOUBLE(AT->x, AT_vals_correct, 6));
    mu_assert("error AT_cols", ARRAYS_EQUAL_INT(AT->i, AT_cols_correct, 6));
    mu_assert("row starts", check_row_starts(AT, AT_row_starts_correct));

    int correct_up_locks[] = {2, 1, 1, 2};
    int correct_down_locks[] = {1, 0, 0, 1};

    mu_assert("locks", check_locks(locks, correct_up_locks, correct_down_locks, 4));

    // deallocate memory
    free_matrix(A);
    free_matrix(AT);
    PS_FREE(constraints);
    PS_FREE(stgs);
    free_state(data);
    free_work(work);
    PS_FREE(row_tags);

    return 0;
}

static char *test_2_constraints()
{

    // build constraints object
    double vals[] = {1.3,   -0.6,  0.26,  -0.42, -0.59, -0.9,  0.53,  1.42,
                     1.31,  0.47,  -1.47, 0.63,  -0.93, 1.54,  -1.07, -1.46,
                     -2.37, 0.25,  -1.45, 0.71,  -1.44, -1.57, -0.44, -0.37,
                     -0.5,  0.61,  1.38,  0.17,  0.77,  0.41,  -0.21, -0.73,
                     0.55,  -0.18, 1.14,  0.57,  -0.22, -1.4,  1.02,  0.74};
    int cols[] = {0, 3, 4, 9, 1, 3, 6, 9, 2, 3, 5, 6, 8, 1, 9, 1, 2, 3, 5, 0,
                  2, 4, 5, 7, 4, 6, 9, 1, 4, 6, 7, 8, 1, 3, 5, 7, 1, 2, 4, 8};
    int row_starts[] = {0, 4, 8, 13, 15, 19, 24, 27, 32, 36, 40};
    int n_rows = 10;
    int n_cols = 10;
    int nnz = 40;
    int work_n_cols[10];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 0);
    double lhs[10] = {0.0};
    double rhs[10] = {0.0};
    Bound bounds[10];
    init_bounds(bounds, -10, 10, n_cols);

    Lock locks[10];
    int row_sizes[] = {4, 4, 5, 2, 4, 5, 3, 5, 4, 4};
    int col_sizes[] = {2, 6, 4, 5, 5, 4, 4, 3, 3, 4};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    ColTag col_tags[10] = {0};
    Settings *stgs = default_settings();
    Activity activities[10] = {0};
    Work *work = new_work(n_rows, n_cols, false);
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, work, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);

    // remove rows 1, 3, 5
    iVec_append_array(data->rows_to_delete, (int[]) {1, 3, 5}, 3);
    delete_inactive_rows(constraints);

    // test for correctness
    int correct_col_sizes[] = {1, 4, 3, 4, 4, 3, 3, 2, 3, 2};
    int correct_row_sizes[] = {
        4, SIZE_INACTIVE_ROW, 5, SIZE_INACTIVE_ROW, 4, SIZE_INACTIVE_ROW, 3, 5, 4,
        4};
    mu_assert("error col_sizes", ARRAYS_EQUAL_INT(col_sizes, correct_col_sizes, 10));
    mu_assert("error row_sizes", ARRAYS_EQUAL_INT(row_sizes, correct_row_sizes, 10));

    int work_map[10] = {0};
    int new_n_cols = update_column_map(col_sizes, work_map, 10);
    remove_extra_space(A, row_sizes, work_map, new_n_cols);
    int new_n_rows = update_column_map(row_sizes, work_map, 10);
    remove_extra_space(AT, col_sizes, work_map, new_n_rows);

    double A_vals_correct[] = {1.3,   -0.6,  0.26,  -0.42, 1.31,  0.47, -1.47, 0.63,
                               -0.93, -1.46, -2.37, 0.25,  -1.45, -0.5, 0.61,  1.38,
                               0.17,  0.77,  0.41,  -0.21, -0.73, 0.55, -0.18, 1.14,
                               0.57,  -0.22, -1.4,  1.02,  0.74};
    int A_cols_correct[] = {0, 3, 4, 9, 2, 3, 5, 6, 8, 1, 2, 3, 5, 4, 6,
                            9, 1, 4, 6, 7, 8, 1, 3, 5, 7, 1, 2, 4, 8};
    int A_row_starts_correct[] = {0, 4, 9, 13, 16, 21, 25, 29};

    mu_assert("error A_vals", ARRAYS_EQUAL_DOUBLE(A->x, A_vals_correct, 29));
    mu_assert("error A_cols", ARRAYS_EQUAL_INT(A->i, A_cols_correct, 29));
    mu_assert("row starts", check_row_starts(A, A_row_starts_correct));

    double AT_vals_correct[] = {1.3,   -1.46, 0.17, 0.55,  -0.22, 1.31, -2.37, -1.4,
                                -0.6,  0.47,  0.25, -0.18, 0.26,  -0.5, 0.77,  1.02,
                                -1.47, -1.45, 1.14, 0.63,  0.61,  0.41, -0.21, 0.57,
                                -0.93, -0.73, 0.74, -0.42, 1.38};
    int AT_cols_correct[] = {0, 2, 4, 5, 6, 1, 2, 6, 0, 1, 2, 5, 0, 3, 4,
                             6, 1, 2, 5, 1, 3, 4, 4, 5, 1, 4, 6, 0, 3};
    int AT_row_starts_correct[] = {0, 1, 5, 8, 12, 16, 19, 22, 24, 27, 29};
    mu_assert("error AT_vals", ARRAYS_EQUAL_DOUBLE(AT->x, AT_vals_correct, 29));
    mu_assert("error AT_cols", ARRAYS_EQUAL_INT(AT->i, AT_cols_correct, 29));
    mu_assert("row starts", check_row_starts(AT, AT_row_starts_correct));

    // deallocate memory
    free_matrix(A);
    free_matrix(AT);
    PS_FREE(stgs);
    PS_FREE(constraints);
    free_state(data);
    free_work(work);
    PS_FREE(row_tags);

    return 0;
}

static char *test_3_constraints()
{

    // build constraints object
    double vals[] = {1, -1, 1, 2, -1, 1, 1, 1, 1};
    int cols[] = {0, 1, 2, 0, 3, 0, 1, 2, 3};
    int row_starts[] = {0, 3, 5, 9};
    int n_rows = 3;
    int n_cols = 4;
    int nnz = 9;
    int work_n_cols[4];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 0);
    double lhs[3] = {4, 2, -INF};
    double rhs[3] = {4, 2, 1};
    Bound bounds[4];
    init_bounds(bounds, -10, 10, n_cols);

    Lock locks[4];

    int row_sizes[] = {3, 2, 4};
    int col_sizes[] = {3, 2, 2, 2};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    Activity activities[3] = {0};
    ColTag col_tags[4] = {0};
    Settings *stgs = default_settings();
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, NULL, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);

    // fix variable 1
    iVec_append(data->fixed_cols_to_delete, 1);
    delete_inactive_cols_from_A_and_AT(constraints);

    // test for correctness
    int correct_col_sizes[] = {3, SIZE_INACTIVE_COL, 2, 2};
    int correct_row_sizes[] = {2, 2, 3};
    mu_assert("error col_sizes", ARRAYS_EQUAL_INT(col_sizes, correct_col_sizes, 4));
    mu_assert("error row_sizes", ARRAYS_EQUAL_INT(row_sizes, correct_row_sizes, 3));

    int work_map[4] = {0};
    int new_n_cols = update_column_map(col_sizes, work_map, 4);
    remove_extra_space(A, row_sizes, work_map, new_n_cols);
    int new_n_rows = update_column_map(row_sizes, work_map, 3);
    remove_extra_space(AT, col_sizes, work_map, new_n_rows);

    double A_vals_correct[] = {1, 1, 2, -1, 1, 1, 1};
    int A_cols_correct[] = {0, 1, 0, 2, 0, 1, 2};
    int A_row_starts_correct[] = {0, 2, 4, 7};
    mu_assert("error A", ARRAYS_EQUAL_DOUBLE(A->x, A_vals_correct, 7));
    mu_assert("error A", ARRAYS_EQUAL_INT(A->i, A_cols_correct, 7));
    mu_assert("row starts", check_row_starts(A, A_row_starts_correct));

    double AT_vals_correct[] = {1, 2, 1, 1, 1, -1, 1};
    int AT_cols_correct[] = {0, 1, 2, 0, 2, 1, 2};
    int AT_row_starts_correct[] = {0, 3, 5, 7};
    mu_assert("error AT_vals", ARRAYS_EQUAL_DOUBLE(AT->x, AT_vals_correct, 7));
    mu_assert("error AT_cols", ARRAYS_EQUAL_INT(AT->i, AT_cols_correct, 7));
    mu_assert("row starts", check_row_starts(AT, AT_row_starts_correct));

    // deallocate memory
    free_matrix(A);
    free_matrix(AT);
    PS_FREE(stgs);
    PS_FREE(constraints);
    free_state(data);
    PS_FREE(row_tags);

    return 0;
}

static char *test_4_constraints()
{

    // build constraints object
    double vals[] = {1.12, -0.29, -1.41, 0.67,  -0.35, -1.15, -0.72, -0.03,
                     0.82, 0.32,  1.38,  2.23,  -0.44, 0.05,  1.17,  0.21,
                     0.68, 1.38,  -0.56, -1.03, -0.33, -0.1,  0.9,   2.74,
                     0.76, 1.17,  0.04,  -2.16, 0.65,  -0.02, -0.29, -0.07,
                     -0.9, 0.59,  0.45,  1.47,  -1.75, 0.57,  0.27,  1.09};
    int cols[] = {0, 4, 5, 1, 9, 3, 4, 5, 6, 7, 8, 3, 4, 6, 9, 9, 7, 0, 2, 3,
                  4, 6, 7, 2, 3, 5, 6, 8, 9, 1, 2, 3, 5, 6, 8, 9, 2, 6, 7, 9};
    int row_starts[] = {0, 3, 5, 11, 15, 16, 17, 23, 29, 36, 40};
    int n_rows = 10;
    int n_cols = 10;
    int nnz = 40;
    int work_n_cols[10];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 0);
    double lhs[10] = {0.0};
    double rhs[10] = {0.0};
    Bound bounds[10];
    init_bounds(bounds, -10, 10, n_cols);

    Lock locks[10];

    int row_sizes[] = {3, 2, 6, 4, 1, 1, 6, 6, 7, 4};
    int col_sizes[] = {2, 2, 4, 5, 4, 4, 6, 4, 3, 6};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    Activity activities[10] = {0};
    ColTag col_tags[10] = {0};
    Settings *stgs = default_settings();
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, NULL, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);

    // remove cols 1, 3, 5
    iVec_append_array(data->fixed_cols_to_delete, (int[]) {1, 3, 5}, 3);
    delete_inactive_cols_from_A_and_AT(constraints);

    // test for correctness
    int correct_col_sizes[] = {
        2, SIZE_INACTIVE_COL, 4, SIZE_INACTIVE_COL, 4, SIZE_INACTIVE_COL, 6, 4, 3,
        6};
    int correct_row_sizes[] = {2, 1, 4, 3, 1, 1, 5, 4, 4, 4};
    mu_assert("error col_sizes", ARRAYS_EQUAL_INT(col_sizes, correct_col_sizes, 10));
    mu_assert("error row_sizes", ARRAYS_EQUAL_INT(row_sizes, correct_row_sizes, 10));

    int work_map[10] = {0};
    int new_n_cols = update_column_map(col_sizes, work_map, 10);
    remove_extra_space(A, row_sizes, work_map, new_n_cols);
    int new_n_rows = update_column_map(row_sizes, work_map, 10);
    remove_extra_space(AT, col_sizes, work_map, new_n_rows);

    double A_vals_correct[] = {1.12, -0.29, -0.35, -0.72, 0.82, 0.32,  1.38,  -0.44,
                               0.05, 1.17,  0.21,  0.68,  1.38, -0.56, -0.33, -0.1,
                               0.9,  2.74,  0.04,  -2.16, 0.65, -0.29, 0.59,  0.45,
                               1.47, -1.75, 0.57,  0.27,  1.09};
    int A_cols_correct[] = {0, 2, 6, 2, 3, 4, 5, 2, 3, 6, 6, 4, 0, 1, 2,
                            3, 4, 1, 3, 5, 6, 1, 3, 5, 6, 1, 3, 4, 6};
    int A_row_starts_correct[] = {0, 2, 3, 7, 10, 11, 12, 17, 21, 25, 29};

    mu_assert("error A_vals", ARRAYS_EQUAL_DOUBLE(A->x, A_vals_correct, 29));
    mu_assert("error A_cols", ARRAYS_EQUAL_INT(A->i, A_cols_correct, 29));
    mu_assert("row starts", check_row_starts(A, A_row_starts_correct));

    double AT_vals_correct[] = {
        1.12, 1.38,  -0.56, 2.74,  -0.29, -1.75, -0.29, -0.72, -0.44, -0.33,
        0.82, 0.05,  -0.1,  0.04,  0.59,  0.57,  0.32,  0.68,  0.9,   0.27,
        1.38, -2.16, 0.45,  -0.35, 1.17,  0.21,  0.65,  1.47,  1.09};
    int AT_cols_correct[] = {0, 6, 6, 7, 8, 9, 0, 2, 3, 6, 2, 3, 6, 7, 8,
                             9, 2, 5, 6, 9, 2, 7, 8, 1, 3, 4, 7, 8, 9};
    int AT_row_starts_correct[] = {0, 2, 6, 10, 16, 20, 23, 29};
    mu_assert("error AT_vals", ARRAYS_EQUAL_DOUBLE(AT->x, AT_vals_correct, 29));
    mu_assert("error AT_cols", ARRAYS_EQUAL_INT(AT->i, AT_cols_correct, 29));
    mu_assert("row starts", check_row_starts(AT, AT_row_starts_correct));

    // deallocate memory
    free_matrix(A);
    free_matrix(AT);
    PS_FREE(stgs);
    PS_FREE(constraints);
    free_state(data);
    PS_FREE(row_tags);

    return 0;
}

/* The matrix of test 1. Rows 2 and 0 are deleted in that order, so the new
   singleton and empty columns are found out of index order and columns 1 and
   2 pass through size 1 on their way to 0. */
static char *test_5_constraints()
{
    double vals[] = {1, -1, 1, 2, -1, 1, 1, 1, 1};
    int cols[] = {0, 1, 2, 0, 3, 0, 1, 2, 3};
    int row_starts[] = {0, 3, 5, 9};
    int n_rows = 3;
    int n_cols = 4;
    int nnz = 9;
    int work_n_cols[4];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 0);
    double lhs[3] = {4, 2, -INF};
    double rhs[3] = {4, 2, 1};
    Bound bounds[4];
    init_bounds(bounds, -10, 10, n_cols);
    Lock locks[] = {{.up = 3, .down = 2},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1}};
    int row_sizes[] = {3, 2, 4};
    int col_sizes[] = {3, 2, 2, 2};
    Activity activities[3] = {0};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    ColTag col_tags[4] = {0};
    Work *work = new_work(n_rows, n_cols, false);
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, work, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);

    mu_assert("nothing to delete", !delete_inactive_rows_from_A(constraints));

    iVec_append_array(data->rows_to_delete, (int[]) {2, 0}, 2);
    mu_assert("rows deleted", delete_inactive_rows_from_A(constraints));
    mu_assert("list cleared", data->rows_to_delete->len == 0);

    int correct_col_sizes[] = {1, 0, 0, 1};
    int correct_row_sizes[] = {SIZE_INACTIVE_ROW, 2, SIZE_INACTIVE_ROW};
    mu_assert("error col_sizes", ARRAYS_EQUAL_INT(col_sizes, correct_col_sizes, 4));
    mu_assert("error row_sizes", ARRAYS_EQUAL_INT(row_sizes, correct_row_sizes, 3));
    mu_assert("rows of A emptied", A->p[0].end == A->p[0].start &&
                                       A->p[2].end == A->p[2].start && A->nnz == 2);

    // the lists hold the new columns in index order
    int correct_ston_cols[] = {0, 1, 2, 3};
    int correct_empty_cols[] = {1, 2};
    mu_assert("ston cols",
              data->ston_cols->len == 4 &&
                  ARRAYS_EQUAL_INT(data->ston_cols->data, correct_ston_cols, 4));
    mu_assert("empty cols",
              data->empty_cols->len == 2 &&
                  ARRAYS_EQUAL_INT(data->empty_cols->data, correct_empty_cols, 2));

    // AT still holds the deleted rows
    int AT_lengths_before[] = {3, 2, 2, 2};
    for (int k = 0; k < n_cols; ++k)
    {
        mu_assert("AT untouched",
                  row_range_length(AT->p[k]) == AT_lengths_before[k]);
    }

    delete_inactive_rows_from_AT(constraints);
    mu_assert("AT nnz", AT->nnz == 2);
    for (int k = 0; k < n_cols; ++k)
    {
        mu_assert("AT compacted", row_range_length(AT->p[k]) == col_sizes[k]);
    }
    mu_assert("AT col 0", AT->i[AT->p[0].start] == 1 && AT->x[AT->p[0].start] == 2);
    mu_assert("AT col 3", AT->i[AT->p[3].start] == 1 && AT->x[AT->p[3].start] == -1);

    free_matrix(A);
    free_matrix(AT);
    PS_FREE(constraints);
    free_state(data);
    free_work(work);
    PS_FREE(row_tags);

    return 0;
}

/* AT column k is exactly (rows, vals, len). */
static bool at_col_is(const Matrix *AT, int k, const int *rows, const double *vals,
                      int len)
{
    if (row_range_length(AT->p[k]) != len)
    {
        return false;
    }
    for (int q = 0; q < len; ++q)
    {
        if (AT->i[AT->p[k].start + q] != rows[q] ||
            AT->x[AT->p[k].start + q] != vals[q])
        {
            return false;
        }
    }
    return true;
}

/* Updates columns of AT: in place when the result fits, into the spare tail
   when the column grows, the entry of an inactive row dropped even with no
   update, a refusal when the tail is full, and a rebuild that packs AT from A
   again and invalidates the slots. */
static char *test_6_constraints()
{
    double vals[] = {1, -1, 1, 2, -1, 1, 1, 1, 1};
    int cols[] = {0, 1, 2, 0, 3, 0, 1, 2, 3};
    int row_starts[] = {0, 3, 5, 9};
    int n_rows = 3;
    int n_cols = 4;
    int nnz = 9;
    int work_n_cols[4];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 4); /* four spare entries */
    double lhs[3] = {4, 2, -INF};
    double rhs[3] = {4, 2, 1};
    Bound bounds[4];
    init_bounds(bounds, -10, 10, n_cols);
    Lock locks[] = {{.up = 3, .down = 2},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1}};
    int row_sizes[] = {3, 2, 4};
    int col_sizes[] = {3, 2, 2, 2};
    Activity activities[3] = {0};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    ColTag col_tags[4] = {0};
    Work *work = new_work(n_rows, n_cols, false);
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, work, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);

    mu_assert("no slots before the first update",
              !constraints->AT_slots_valid && constraints->AT_slots.cap == NULL &&
                  constraints_AT_tail_len(constraints) == 0);

    /* column 0 {0: 1, 1: 2, 2: 1}: delete row 0, overwrite row 1 */
    int64_t start0 = AT->p[0].start;
    mu_assert("update in place",
              constraints_update_col(constraints, 0, (int[]) {0, 1},
                                     (double[]) {0.0, 5.0}, 2));
    mu_assert("slots built",
              constraints->AT_slots_valid &&
                  constraints->AT_slots.tail_base == AT->p[AT->m].start);
    mu_assert("column 0 in place",
              AT->p[0].start == start0 &&
                  at_col_is(AT, 0, (int[]) {1, 2}, (double[]) {5, 1}, 2));
    mu_assert("tail unused",
              constraints_AT_tail_len(constraints) == 0 && AT->nnz == 8);

    /* column 1 {0: -1, 2: 1} gains row 1: it outgrows its slot */
    mu_assert(
        "update into the tail",
        constraints_update_col(constraints, 1, (int[]) {1}, (double[]) {7.0}, 1));
    mu_assert("column 1 relocated",
              AT->p[1].start == constraints->AT_slots.tail_base &&
                  constraints_AT_tail_len(constraints) == 3 &&
                  constraints->AT_slots.cap[1] == 3 &&
                  at_col_is(AT, 1, (int[]) {0, 1, 2}, (double[]) {-1, 7, 1}, 3));
    mu_assert("nnz", AT->nnz == 9);

    /* row 2 goes inactive: an update without changes drops its entry */
    UPDATE_TAG(row_tags[2], R_TAG_INACTIVE);
    mu_assert("update without changes",
              constraints_update_col(constraints, 3, NULL, NULL, 0));
    mu_assert("inactive row dropped",
              at_col_is(AT, 3, (int[]) {1}, (double[]) {-1}, 1) && AT->nnz == 8);

    /* one spare entry left: a result of two entries does not fit */
    mu_assert("tail full", !constraints_update_col(constraints, 2, (int[]) {1},
                                                   (double[]) {9.0}, 1));
    mu_assert("column 2 untouched",
              at_col_is(AT, 2, (int[]) {0, 2}, (double[]) {1, 1}, 2) &&
                  AT->nnz == 8);

    /* the rebuild reads A, which the updates never touched */
    constraints_rebuild_AT(constraints);
    mu_assert("slots dropped", !constraints->AT_slots_valid &&
                                   constraints_AT_tail_len(constraints) == 0);
    mu_assert("AT packed again",
              AT->nnz == 9 && AT->p[1].start == AT->p[0].end &&
                  AT->p[2].start == AT->p[1].end &&
                  at_col_is(AT, 1, (int[]) {0, 2}, (double[]) {-1, 1}, 2));

    free_matrix(A);
    free_matrix(AT);
    PS_FREE(constraints->AT_slots.cap);
    PS_FREE(constraints);
    free_state(data);
    free_work(work);
    PS_FREE(row_tags);
    return 0;
}

/* The recount reads a column of AT: size, the empty and singleton lists and
   the locks. */
static char *test_7_constraints()
{
    double vals[] = {1, -1, 1, 2, -1, 1, 1, 1, 1};
    int cols[] = {0, 1, 2, 0, 3, 0, 1, 2, 3};
    int row_starts[] = {0, 3, 5, 9};
    int n_rows = 3;
    int n_cols = 4;
    int nnz = 9;
    int work_n_cols[4];
    Matrix *A = matrix_new(vals, cols, row_starts, n_rows, n_cols, nnz);
    Matrix *AT = transpose(A, work_n_cols, 0);
    double lhs[3] = {4, 2, -INF};
    double rhs[3] = {4, 2, 1};
    Bound bounds[4];
    init_bounds(bounds, -10, 10, n_cols);
    Lock locks[] = {{.up = 3, .down = 2},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1},
                    {.up = 2, .down = 1}};
    int row_sizes[] = {3, 2, 4};
    int col_sizes[] = {3, 2, 2, 2};
    Activity activities[3] = {0};
    RowTag *row_tags = new_rowtags(lhs, rhs, n_rows);
    ColTag col_tags[4] = {0};
    Work *work = new_work(n_rows, n_cols, false);
    State *data = new_state(row_sizes, col_sizes, NULL, locks, n_rows, n_cols,
                            activities, work, row_tags);
    Constraints *constraints =
        constraints_new(A, AT, lhs, rhs, bounds, data, row_tags, col_tags);

    /* rows 0 and 2 leave; the deletion keeps the bookkeeping, which is then
       made stale on purpose and recounted */
    iVec_append_array(data->rows_to_delete, (int[]) {2, 0}, 2);
    delete_inactive_rows(constraints);
    iVec_clear_no_resize(data->ston_cols);
    iVec_clear_no_resize(data->empty_cols);
    col_sizes[0] = 3;
    locks[0].up = locks[0].down = 9;
    col_sizes[1] = 2;
    locks[1].up = locks[1].down = 9;

    constraints_recount_col(constraints, 0);
    constraints_recount_col(constraints, 1);

    /* column 0 keeps row 1 alone (coefficient 2 in the equality 2 x0 - x3 = 2) */
    mu_assert("column 0 size", col_sizes[0] == 1);
    mu_assert("column 0 a singleton now",
              data->ston_cols->len == 1 && data->ston_cols->data[0] == 0);
    mu_assert("column 0 locks", locks[0].up == 1 && locks[0].down == 1);
    mu_assert("column 1 empty", col_sizes[1] == 0 && data->empty_cols->len == 1 &&
                                    data->empty_cols->data[0] == 1);
    mu_assert("column 1 locks", locks[1].up == 0 && locks[1].down == 0);

    free_matrix(A);
    free_matrix(AT);
    PS_FREE(constraints);
    free_state(data);
    free_work(work);
    PS_FREE(row_tags);
    return 0;
}

static const char *all_tests_constraints()
{
    mu_run_test(test_1_constraints, counter_constraints);
    mu_run_test(test_2_constraints, counter_constraints);
    mu_run_test(test_3_constraints, counter_constraints);
    mu_run_test(test_4_constraints, counter_constraints);
    mu_run_test(test_5_constraints, counter_constraints);
    mu_run_test(test_6_constraints, counter_constraints);
    mu_run_test(test_7_constraints, counter_constraints);

    return 0;
}

int test_constraints()
{
    const char *result = all_tests_constraints();
    if (result != 0)
    {
        printf("%s\n", result);
        printf("Constraints: TEST FAILED!\n");
    }
    else
    {
        printf("Constraints: ALL TESTS PASSED\n");
    }
    printf("Constraints: Tests run: %d\n", counter_constraints);
    return result == 0;
}

#endif // TEST_CONSTRAINTS_H
