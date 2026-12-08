/*

Solves a linear problem with Clp in each cell, the way the dFBA addon of PhysiCell does
(dFBAModel::initProblem and dFBAModel::optimize), on the problem of its main_test_clp.cpp:

    minimise
        4 x0 + 5 x1 + 6 x2
    subject to
        x0 + x1 >= 11
        x0 - x1 <= 5
        x2 - x0 - x1 = 0
        7 x0 + 12 x1 >= 35
        x0 >= 0 x1 >= 0 x2 >= 0

    Solution: objective 113, x0 = 8, x1 = 3, x2 = 11

To compile, try variations on these (link the static libraries of the package, by path):

g++ -fopenmp -I<path-to-headers> test_omp_clp.cpp <path-to-lib>/libClp.a <path-to-lib>/libCoinUtils.a <their dependencies> -o test_omp_clp

then try to run:
$ test_omp_clp 1 1

*/

#include <cmath>
#include <cstdio>
#include <cstdlib>

#include <omp.h>

#include <coin/CoinPackedMatrix.hpp>
#include <coin/CoinPackedVector.hpp>
#include <coin/ClpSimplex.hpp>

// Returns true if the optimal solution was found
static bool solve_problem(int icell)
{
    const int n_rows = 4;
    const int n_cols = 3;
    const double BIGBOUND = 1000000.0;

    double Z[n_cols] = {4.0, 5.0, 6.0};
    double A[n_rows][n_cols] = {{1.0, 1.0, 0.0}, {1.0, -1.0, 0.0}, {-1.0, -1.0, 1.0}, {7.0, 12.0, 0.0}};
    double row_lb[n_rows] = {11.0, -BIGBOUND, 0.0, 35.0};
    double row_ub[n_rows] = {BIGBOUND, 5.0, 0.0, BIGBOUND};
    double col_lb[n_cols] = {0.0, 0.0, 0.0};
    double col_ub[n_cols] = {BIGBOUND, BIGBOUND, BIGBOUND};

    ClpSimplex problem;
    CoinMessageHandler handler(nullptr);
    handler.setLogLevel(0);
    problem.passInMessageHandler(&handler);

    CoinPackedMatrix matrix;
    matrix.setDimensions(n_rows, 0);
    for (int j = 0; j < n_cols; j++) {
        CoinPackedVector col;
        for (int i = 0; i < n_rows; i++)
            col.insert(i, A[i][j]);
        matrix.appendCol(col);
    }

    problem.loadProblem(matrix, col_lb, col_ub, Z, row_lb, row_ub);
    problem.setOptimizationDirection(1);

    problem.setLogLevel(0);
    problem.initialSolve();
    problem.setPrimalTolerance(1e-8);
    problem.setDualTolerance(1e-8);
    problem.scaling(1);
    problem.setMaximumIterations(10000);
    problem.primal();

    const double* x = problem.getColSolution();
    bool ok = problem.isProvenOptimal() && fabs(problem.getObjValue() - 113.0) < 1e-6
        && fabs(x[0] - 8.0) < 1e-6 && fabs(x[1] - 3.0) < 1e-6 && fabs(x[2] - 11.0) < 1e-6;

    #pragma omp critical
    {
        printf("------------  cell %d  ---------------\n", icell);
        printf("Status = %d (%s)\n", problem.status(), problem.isProvenOptimal() ? "optimal" : "not optimal");
        printf("Objective value = %g\n", problem.getObjValue());  // 113
        for (int j = 0; j < n_cols; j++)
            printf("x%d = %g\n", j, x[j]);  // 8 3 11
        if (!ok)
            printf("Error: unexpected solution\n");
    }

    return ok;
}

int main(int argc, char* argv[])
{
    if (argc < 3) {
        printf("Provide args:  <num cells> <num threads>\n");
        exit(1);
    }
    // Unbuffered, so that the output shows how far a crashing run went
    setvbuf(stdout, NULL, _IONBF, 0);

    int ncells = atoi(argv[1]);
    printf("------  # of cells = %d\n\n", ncells);
    int nthreads = atoi(argv[2]);
    printf("------  # of threads = %d\n\n", nthreads);

    omp_set_num_threads(nthreads);

    int failures = 0;
    #pragma omp parallel for reduction(+:failures)
    for (int icell = 0; icell < ncells; icell++)
        if (!solve_problem(icell))
            failures++;

    printf("\n%d cell(s) failed\n", failures);
    return failures == 0 ? 0 : 1;
}
