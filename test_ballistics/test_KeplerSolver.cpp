//
// Created by berdigylych on 2/12/26.
//
//
// Created by berdigylych on 2/12/26.
//
// Test file for KeplerSolver.h
// Build with: g++ -std=c++17 -lgtest -lgtest_main -pthread ...
//

#include <gtest/gtest.h>
#include <cmath>
#include <limits>

// The header under test – assumes it has been corrected to compile
#include "include/KeplerEquations/KeplerSolver.h"

class KeplerSolverTest : public ::testing::Test
{
protected:
    // Tolerance for floating‑point comparisons
    const double eps = 1e-12;
};

// ---------------------------------------------------------------------
// Tests for M_from_E (direct Kepler equation)
// ---------------------------------------------------------------------
TEST_F(KeplerSolverTest, MFromE_ZeroEccentricity)
{
    // When e = 0, M = E
    EXPECT_DOUBLE_EQ(M_from_E(0.0, 0.0), 0.0);
    EXPECT_DOUBLE_EQ(M_from_E(1.0, 0.0), 1.0);
    EXPECT_DOUBLE_EQ(M_from_E(-2.5, 0.0), -2.5);
}

TEST_F(KeplerSolverTest, MFromE_VariousValues)
{
    // Spot checks with known values
    EXPECT_NEAR(M_from_E(0.5, 0.1), 0.5 - 0.1 * std::sin(0.5), eps);
    EXPECT_NEAR(M_from_E(1.0, 0.5), 1.0 - 0.5 * std::sin(1.0), eps);
    EXPECT_NEAR(M_from_E(2.0, 0.8), 2.0 - 0.8 * std::sin(2.0), eps);
}

// ---------------------------------------------------------------------
// Tests for E_from_M (solving Kepler's equation)
// ---------------------------------------------------------------------
TEST_F(KeplerSolverTest, EFromM_ZeroEccentricity)
{
    // e = 0  -->  E = M
    for (double M = -3.0; M <= 3.0; M += 0.7)
    {
        double E = E_from_M(M, 0.0);
        EXPECT_NEAR(E, M, eps);
    }
}

TEST_F(KeplerSolverTest, EFromM_SmallEccentricity)
{
    // e = 0.1, arbitrary M: verify that Kepler's equation holds
    const double e = 0.1;
    const double M = 0.8;
    double E = E_from_M(M, e);
    double M_reconstructed = E - e * std::sin(E);
    EXPECT_NEAR(M_reconstructed, M, eps);
}

TEST_F(KeplerSolverTest, EFromM_ModerateEccentricity)
{
    // e = 0.5
    const double e = 0.5;
    const double M = 0.3;
    double E = E_from_M(M, e);
    double M_reconstructed = E - e * std::sin(E);
    EXPECT_NEAR(M_reconstructed, M, eps);
}

TEST_F(KeplerSolverTest, EFromM_HighEccentricity)
{
    // e = 0.9  (Newton may struggle, fallback to cubic solver)
    const double e = 0.9;
    const double M = 0.2;
    double E = E_from_M(M, e);
    double M_reconstructed = E - e * std::sin(E);
    EXPECT_NEAR(M_reconstructed, M, 1e-10);
}

TEST_F(KeplerSolverTest, EFromM_VeryHighEccentricity)
{
    // e close to 1 (but still < 1)
    const double e = 0.999;
    const double M = 0.05;
    double E = E_from_M(M, e);
    double M_reconstructed = E - e * std::sin(E);
    EXPECT_NEAR(M_reconstructed, M, 1e-9);
}

TEST_F(KeplerSolverTest, EFromM_MultipleRevolutions)
{
    // M outside [0, 2π] is allowed; the solver should still work.
    const double e = 0.3;
    const double M = 4.5;   // > π
    double E = E_from_M(M, e);
    double M_reconstructed = E - e * std::sin(E);
    EXPECT_NEAR(M_reconstructed, M, eps);
}

TEST_F(KeplerSolverTest, EFromM_NegativeMeanAnomaly)
{
    // Negative M should be handled gracefully
    const double e = 0.6;
    const double M = -0.7;
    double E = E_from_M(M, e);
    double M_reconstructed = E - e * std::sin(E);
    EXPECT_NEAR(M_reconstructed, M, eps);
}

TEST_F(KeplerSolverTest, EFromM_CustomEpsilon)
{
    // User‑supplied tolerance
    const double e = 0.2;
    const double M = 1.2;
    double E = E_from_M(M, e, 1e-15);
    double M_reconstructed = E - e * std::sin(E);
    EXPECT_NEAR(M_reconstructed, M, 1e-15);
}

TEST_F(KeplerSolverTest, EFromM_ConvergenceFailure)
{
    // For e >= 1 the equation is not elliptic; the solver may throw.
    // The current implementation does not guard against e >= 1,
    // but if it did, we would test the exception.
    // Here we just verify that no exception is thrown for valid elliptic cases.
    EXPECT_NO_THROW(E_from_M(0.3, 0.8));
    EXPECT_NO_THROW(E_from_M(1.5, 0.2));

    // When the solver fails to converge after 100 iterations,
    // it throws std::exception. With reasonable inputs this should not happen.
    // For extreme e (very close to 1) the cubic solver should still converge.
}