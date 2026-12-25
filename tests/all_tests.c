#include "test_Constraints.h"
#include "test_CoreTransformations.h"
#include "test_Matrix.h"
#include "test_Parallel_cols.h"
#include "test_Parallel_rows.h"
#include "test_Presolver.h"
#include "test_QP.h"
#include "test_RowEdits.h"
#include "test_RowSlots.h"
#include "test_SimpleReductions.h"
#include "test_SparseAccumulator.h"
#include "test_Substitution.h"
#include "test_colour_refinement.h"
#include "test_cones.h"
#include "test_domain_propagation.h"
#include "test_dton.h"
#include "test_fold.h"
#include "test_iVec.h"
#include "test_kkt.h"
#include "test_map_to_reduced.h"
#include "test_pathological.h"
#include "test_postsolve.h"
#include "test_radix_sort.h"
#include "test_ray_postsolve.h"
#include "test_row_differencing.h"
#include "test_ston.h"
#include "test_thread_pool.h"

const char *run_all_tests()
{
    mu_assert("matrix error", test_matrix());
    mu_assert("constraints error", test_constraints());
    mu_assert("iVec error", test_iVec());
    mu_assert("row slots error", test_rowslots());
    mu_assert("row edits error", test_row_edits());
    mu_assert("sparse accumulator error", test_sparse_accumulator());
    mu_assert("substitution error", test_substitution());
    mu_assert("dton error", test_dton());
    mu_assert("core error", test_core());
    mu_assert("ston error", test_ston());
    mu_assert("simple reductions error", test_simple());
    mu_assert("domain propagation error", test_domain());
    mu_assert("thread pool error", test_thread_pool());
    mu_assert("row differencing error", test_row_differencing());
    mu_assert("colour refinement error", test_colour_refinement());
    mu_assert("fold error", test_fold());
    mu_assert("radix_sort error", test_radix_sort());
    mu_assert("presolver error", test_presolver());
    mu_assert("pathological error", test_pathological());
    mu_assert("parallel_cols error", test_parallel_cols());

#ifndef _WIN32
    /* windows build is a bit weird in debug mode */
    mu_assert("parallel_rows error", test_parallel_rows());
#endif

    mu_assert("kkt error", test_kkt());
    mu_assert("postsolve error", test_postsolve());
    mu_assert("ray postsolve error", test_ray_postsolve());
    mu_assert("map to reduced error", test_map_to_reduced());
    mu_assert("QP error", test_qp());
    mu_assert("cones error", test_cones());

    return NULL;
}

int main()
{
    const char *result = run_all_tests();
    if (result != NULL)
    {
        printf("Test failed: %s\n", result);
        return -1;
    }
    printf("All tests passed!\n");
    return 0;
}
