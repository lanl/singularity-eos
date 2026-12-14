//------------------------------------------------------------------------------
// © 2021-2026. Triad National Security, LLC. All rights reserved.  This
// program was produced under U.S. Government contract 89233218CNA000001
// for Los Alamos National Laboratory (LANL), which is operated by Triad
// National Security, LLC for the U.S.  Department of Energy/National
// Nuclear Security Administration. All rights in the program are
// reserved by Triad National Security, LLC, and the U.S. Department of
// Energy/National Nuclear Security Administration. The Government is
// granted for itself and others acting on its behalf a nonexclusive,
// paid-up, irrevocable worldwide license in this material to reproduce,
// prepare derivative works, distribute copies to the public, perform
// publicly and display publicly, and to permit others to do so.
//------------------------------------------------------------------------------

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>

#include <ports-of-call/portability.hpp>
#include <ports-of-call/portable_arrays.hpp>
#include <ports-of-call/portable_errors.hpp>
#include <singularity-eos/eos/eos.hpp>
#include <singularity-utils/indexable_types.hpp>

#ifndef CATCH_CONFIG_FAST_COMPILE
#define CATCH_CONFIG_FAST_COMPILE
#include <catch2/catch_test_macros.hpp>
#endif

#include <test/eos_unit_test_helpers.hpp>

using singularity::DavisProducts;
using singularity::DavisReactants;
using EOS = singularity::Variant<DavisReactants, DavisProducts>;

constexpr int N = 100;
SCENARIO("Davis reactants EOS basic calls", "[DavisReactants]") {
  GIVEN("A davis reactants equation of state") {
    constexpr Real rho0 = 1.890;
    constexpr Real e0 = 4.115e10;
    constexpr Real P0 = 1.0e6;
    constexpr Real T0 = 297.0;
    constexpr Real A = 1.8e5;
    constexpr Real B = 4.6;
    constexpr Real C = 0.34;
    constexpr Real G0 = 0.56;
    constexpr Real Z = 0.0;
    constexpr Real alpha = 0.4265;
    constexpr Real Cv0 = 0.001074e10;
    EOS eos_host = DavisReactants(rho0, e0, P0, T0, A, B, C, G0, Z, alpha, Cv0);
    auto eos = eos_host.GetOnDevice();

    WHEN("The EOS is in mild expansion") {
      THEN("The Gruneisen coefficient is G0") {
        int nwrong = 0;
        portableReduce(
            "Check gruneisen coefficient in expansion", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              Real rho = 0.5 * rho0;
              Real T = 10 * i;
              Real gamma = eos.GruneisenParamFromDensityTemperature(rho, T);
              nw += !(isClose(G0, gamma, 1e-12));
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    WHEN("The EOS is in compression") {
      THEN("The Gruneisen coefficient approaches G0 + 1") {
        int nwrong = 0;
        portableReduce(
            "Check gruneisen coefficient in compression", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              Real rho = 10 * rho0;
              Real T = 10 * i;
              Real gamma = eos.GruneisenParamFromDensityTemperature(rho, T);
              const Real y = 1 - (rho0 / rho);
              nw += !(isClose(G0 + Z * y, gamma, 1e-12));
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    WHEN("The EOS is in extreme expansion") {
      THEN("It still produces a sensible answer") {
        int nwrong = 0;
        portableReduce(
            "Check properties in extreme expansion", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              Real T = 10 * i;
              Real rho = 0;
              Real P = eos.PressureFromDensityTemperature(rho, T);
              Real E = eos.InternalEnergyFromDensityTemperature(rho, T);
              Real bmod = eos.BulkModulusFromDensityInternalEnergy(rho, E);
              nw += std::isnan(P);
              nw += std::isnan(E);
              nw += std::isnan(bmod);
              nw += (bmod < 0);
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    WHEN("The sie of the EOS is varied") {
      THEN("The Bulk modulus is isentropic") {
        int nwrong = 0;
        portableReduce(
            "Compare Derivative to finite difference", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              const Real rho = rho0;
              const Real sie = e0 + (-N / 2 + i) * 4.115e-8;
              const Real Gamma = eos.GruneisenParamFromDensityInternalEnergy(rho, sie);
              const Real bmod = eos.BulkModulusFromDensityInternalEnergy(rho, sie);
              const Real P = eos.PressureFromDensityInternalEnergy(rho, sie);
              const Real dpdr = (bmod - P * Gamma) / rho; // correct answer
              const Real rplus = rho0 * (1.0 + 1e-6);
              const Real rminus = rho0 * (1.0 - 1e-6);
              const Real Pplus = eos.PressureFromDensityInternalEnergy(rplus, sie);
              const Real Pminus = eos.PressureFromDensityInternalEnergy(rminus, sie);
              const Real dpdr_fd = (Pplus - Pminus) / (rho * 2e-6);
              nw += !(isClose(dpdr / dpdr_fd, 1.0, 1e-4));
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

        WHEN("The EOS is in compression") {
      THEN("The bulk modulus reproduces the pressure derivative") {
        int nwrong = 0;
        portableReduce(
            "Compare compressed bulk modulus to pressure derivative", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              constexpr Real h = 1e-6;
              const Real rho = 2.0 * rho0;
              const Real sie = e0 + (-N / 2 + i) * 4.115e-8;

              const Real gamma =
                  eos.GruneisenParamFromDensityInternalEnergy(rho, sie);
              const Real bmod =
                  eos.BulkModulusFromDensityInternalEnergy(rho, sie);
              const Real press =
                  eos.PressureFromDensityInternalEnergy(rho, sie);

              // B_S = rho (dP/drho)_e + Gamma P
              const Real dpdr = (bmod - gamma * press) / rho;

              const Real rplus = rho * (1.0 + h);
              const Real rminus = rho * (1.0 - h);
              const Real dpdr_fd =
                  (eos.PressureFromDensityInternalEnergy(rplus, sie) -
                   eos.PressureFromDensityInternalEnergy(rminus, sie)) /
                  (2.0 * h * rho);

              nw += !(isClose(dpdr / dpdr_fd, 1.0, 1e-4));
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    WHEN("Internal energy is computed from density and pressure") {
      THEN("It inverts the pressure lookup over a range of states") {
        int nwrong = 0;
        portableReduce(
            "Round trip sie -> P -> sie for DavisReactants", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              // sweep both density and energy across the grid
              const Real rho = rho0 * (0.5 + 2.5 * i / (N - 1.0));
              const Real sie = e0 * (0.25 + 1.75 * i / (N - 1.0));
              const Real P = eos.PressureFromDensityInternalEnergy(rho, sie);

              Real sie_out = 0.0;
              eos.InternalEnergyFromDensityPressure(rho, P, sie_out);
              nw += !isClose(sie_out, sie, 1e-12);

              // and the recovered energy must reproduce the pressure
              nw +=
                  !isClose(eos.PressureFromDensityInternalEnergy(rho, sie_out), P, 1e-12);
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }

      THEN("A supplied initial guess does not change the answer") {
        int nwrong = 0;
        portableReduce(
            "Initial guess independence for DavisReactants", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              const Real rho = rho0 * (0.5 + 2.5 * i / (N - 1.0));
              const Real sie = e0 * (0.25 + 1.75 * i / (N - 1.0));
              const Real P = eos.PressureFromDensityInternalEnergy(rho, sie);
              // the analytic inverse should ignore the guess entirely
              Real sie_lo = 0.1 * e0;
              Real sie_hi = 10.0 * e0;
              eos.InternalEnergyFromDensityPressure(rho, P, sie_lo);
              eos.InternalEnergyFromDensityPressure(rho, P, sie_hi);
              nw += !isClose(sie_lo, sie_hi, 1e-12);
              nw += !isClose(sie_lo, sie, 1e-12);
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    eos_host.Finalize();
    eos.Finalize();
  }
}

SCENARIO("Davis products EOS basic calls", "[DavisProducts]") {
  GIVEN("A davis productss equation of state") {
    constexpr Real rho0 = 1.890;
    constexpr Real e0 = 4.115e10;
    constexpr Real a = 0.798311;
    constexpr Real b = 0.58;
    constexpr Real k = 1.35;
    constexpr Real n = 2.66182;
    constexpr Real vc = 0.75419;
    constexpr Real pc = 3.2e10;
    constexpr Real Cv = 0.001072e10;
    EOS eos_host = DavisProducts(a, b, k, n, vc, pc, Cv);
    auto eos = eos_host.GetOnDevice();

    WHEN("The EOS is in extreme expansion") {
      THEN("It still produces a sensible answer") {
        int nwrong = 0;
        portableReduce(
            "Check properties in extreme expansion", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              Real T = 10 * i;
              Real rho = 0;
              Real P = eos.PressureFromDensityTemperature(rho, T);
              Real E = eos.InternalEnergyFromDensityTemperature(rho, T);
              Real bmod = eos.BulkModulusFromDensityInternalEnergy(rho, E);
              nw += std::isnan(P);
              nw += std::isnan(E);
              nw += std::isnan(bmod);
              nw += (bmod < 0);
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    WHEN("The sie of the EOS is varied") {
      THEN("The Bulk modulus is isentropic") {
        int nwrong = 0;
        portableReduce(
            "Compare Derivative to finite difference", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              const Real rho = rho0;
              const Real sie = e0 + (-N / 2 + i) * 4.115e-8;
              const Real Gamma = eos.GruneisenParamFromDensityInternalEnergy(rho, sie);
              const Real bmod = eos.BulkModulusFromDensityInternalEnergy(rho, sie);
              const Real P = eos.PressureFromDensityInternalEnergy(rho, sie);
              const Real dpdr = (bmod - P * Gamma) / rho; // correct answer
              const Real rplus = rho0 * (1.0 + 1e-6);
              const Real rminus = rho0 * (1.0 - 1e-6);
              const Real Pplus = eos.PressureFromDensityInternalEnergy(rplus, sie);
              const Real Pminus = eos.PressureFromDensityInternalEnergy(rminus, sie);
              const Real dpdr_fd = (Pplus - Pminus) / (rho * 2e-6);
              nw += !(isClose(dpdr / dpdr_fd, 1.0, 1e-4));
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    WHEN("Internal energy is computed from density and pressure") {
      THEN("It inverts the pressure lookup over a range of states") {
        int nwrong = 0;
        portableReduce(
            "Round trip sie -> P -> sie for DavisProducts", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              // sweep both density and energy across the grid
              const Real rho = rho0 * (0.5 + 2.5 * i / (N - 1.0));
              const Real sie = e0 * (0.25 + 1.75 * i / (N - 1.0));
              const Real P = eos.PressureFromDensityInternalEnergy(rho, sie);

              Real sie_out = 0.0;
              eos.InternalEnergyFromDensityPressure(rho, P, sie_out);
              nw += !isClose(sie_out, sie, 1e-12);

              // and the recovered energy must reproduce the pressure
              nw +=
                  !isClose(eos.PressureFromDensityInternalEnergy(rho, sie_out), P, 1e-12);
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }

      THEN("A supplied initial guess does not change the answer") {
        int nwrong = 0;
        portableReduce(
            "Initial guess independence for DavisProducts", 0, N,
            PORTABLE_LAMBDA(const int i, int &nw) {
              const Real rho = rho0 * (0.5 + 2.5 * i / (N - 1.0));
              const Real sie = e0 * (0.25 + 1.75 * i / (N - 1.0));
              const Real P = eos.PressureFromDensityInternalEnergy(rho, sie);
              // the analytic inverse should ignore the guess entirely
              Real sie_lo = 0.1 * e0;
              Real sie_hi = 10.0 * e0;
              eos.InternalEnergyFromDensityPressure(rho, P, sie_lo);
              eos.InternalEnergyFromDensityPressure(rho, P, sie_hi);
              nw += !isClose(sie_lo, sie_hi, 1e-12);
              nw += !isClose(sie_lo, sie, 1e-12);
            },
            nwrong);
        REQUIRE(nwrong == 0);
      }
    }

    eos_host.Finalize();
    eos.Finalize();
  }
}
