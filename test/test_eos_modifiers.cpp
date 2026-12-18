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

// This file was generated in part with the assistance of generative AI

#include <limits>

#include <ports-of-call/portability.hpp>
#include <ports-of-call/portable_arrays.hpp>
#include <ports-of-call/portable_errors.hpp>
#include <singularity-eos/base/serialization_utils.hpp>
#include <singularity-eos/eos/eos.hpp>
#include <singularity-eos/eos/eos_builder.hpp>
#include <singularity-eos/eos/modifiers/scaled_free_energy.hpp>
#include <singularity-utils/fast-math/logs.hpp>
#include <singularity-utils/robust_utils.hpp>
#include <singularity-utils/root-finding-1d/root_finding.hpp>

#ifdef SINGULARITY_BUILD_CLOSURE
#include <singularity-eos/eos/singularity_eos.hpp>
#endif

#ifndef CATCH_CONFIG_FAST_COMPILE
#define CATCH_CONFIG_FAST_COMPILE
#include <catch2/catch_test_macros.hpp>
#endif

#include <test/eos_unit_test_helpers.hpp>

namespace eos_units_init = singularity::eos_units_init;

namespace EOSBuilder = singularity::EOSBuilder;
namespace thermalqs = singularity::thermalqs;
namespace variadic_utils = singularity::variadic_utils;

using EOSBuilder::Modify;
using singularity::BilinearRampEOS;
using singularity::IdealGas;
using singularity::RelativisticEOS;
using singularity::ScaledEOS;
using singularity::ScaledFreeEnergy;
using singularity::ShiftedEOS;
using singularity::UnitSystem;

/* A toy version of ideal gas where bounds have been placed on it so
   we can check these are passed through modifiers properly.

   The bound values below are arbitrary sentinels, not physically
   derived: the tests that use them only check that modifiers transform
   a bound correctly (scale it, shift it, convert its units), and never
   evaluate the EOS at one. They are deliberately given distinct
   magnitudes so that a modifier forwarding the *wrong* bound -- say, an
   energy bound where it meant a temperature bound -- shows up as a test
   failure rather than a coincidental pass.

   Note in particular that the energy bounds are not consistent with
   sie = Cv * T for the Cv the tests construct this with. They do not
   need to be, and tying them to the temperature bounds would defeat the
   distinctness described above.
 */
class BoundedGas : public IdealGas {
 public:
  BoundedGas() = default;
  PORTABLE_INLINE_FUNCTION
  BoundedGas(Real gm1, Real Cv) : IdealGas(gm1, Cv) {}

  PORTABLE_FORCEINLINE_FUNCTION
  Real MinimumDensity() const { return 1e-2; }
  PORTABLE_FORCEINLINE_FUNCTION
  Real MinimumTemperature() const { return 1e-3; }

  PORTABLE_FORCEINLINE_FUNCTION
  Real MaximumDensity() const { return 1e10; }

  PORTABLE_FORCEINLINE_FUNCTION
  Real MinimumPressure() const {
    return PressureFromDensityTemperature(MinimumDensity(), MinimumTemperature());
  }
  // Gruneisen EOS's often have a maximum density, which implies a maximum pressure.
  PORTABLE_FORCEINLINE_FUNCTION
  Real MaximumPressureAtTemperature([[maybe_unused]] const Real T) const {
    return MaximumDensity();
  }

  PORTABLE_INLINE_FUNCTION
  Real RhoPmin(const Real /*temp*/) const { return MinimumDensity(); }

  // Sentinel energy bounds; see the note on the class above.
  PORTABLE_FORCEINLINE_FUNCTION
  Real MinimumInternalEnergy() const { return 1e-4; }
  PORTABLE_FORCEINLINE_FUNCTION
  Real MaximumInternalEnergy() const { return 1e12; }
};

#ifndef SINGULARITY_BUILD_CLOSURE
// recreate variadic list
template <typename... Ts>
using tl = variadic_utils::type_list<Ts...>;

template <template <typename> class... Ts>
using al = variadic_utils::adapt_list<Ts...>;

// transform variadic list: applies modifiers to eos's
using variadic_utils::transform_variadic_list;

static constexpr const auto full_eos_list = tl<IdealGas>{};
// modifiers that get applied to all eos's
// static constexpr const auto apply_to_all = al<ScaledEOS, ShiftedEOS>{};
// variadic list of eos's with shifted or scaled modifiers
static constexpr const auto shifted =
    transform_variadic_list(full_eos_list, al<ShiftedEOS>{});
static constexpr const auto scaled_1 =
    transform_variadic_list(full_eos_list, al<ScaledEOS>{});
// variadic list of Scaled<Shifted<T>>'s
static constexpr const auto scaled_of_shifted =
    transform_variadic_list(shifted, al<ScaledEOS>{});
// combined list of all scaled EOS
static constexpr const auto scaled =
    singularity::variadic_utils::concat(scaled_1, scaled_of_shifted);
// create combined list
static constexpr const auto combined_list_1 =
    singularity::variadic_utils::concat(full_eos_list, shifted, scaled);
// make a ramped eos of everything
static constexpr const auto ramped_all =
    transform_variadic_list(combined_list_1, al<BilinearRampEOS>{});
// final combined list
static constexpr const auto combined_list =
    singularity::variadic_utils::concat(combined_list_1, ramped_all);

using EOS = typename decltype(tl_to_Variant(combined_list))::vt;

#endif

SCENARIO("EOS Builder and Modifiers", "[EOSBuilder][Modifiers][IdealGas]") {

  GIVEN("Parameters for a shifted and scaled ideal gas") {
    constexpr Real Cv = 2.0;
    constexpr Real gm1 = 0.5;
    constexpr Real scale = 2.0;
    constexpr Real shift = 0.1;
    constexpr Real rho = 2.0;
    constexpr Real sie = 0.5;
    WHEN("We use the EOSBuilder") {
      EOS eos = IdealGas(gm1, Cv);
      eos = eos.Modify<ShiftedEOS>(shift);
      eos = eos.Modify<ScaledEOS>(scale);
      THEN("The shift and scale parameters pass through correctly") {
        REQUIRE(eos.PressureFromDensityInternalEnergy(rho, sie) == 0.3);
      }
      THEN("We can UnmodifyOnce to get the shifted EOS object") {
        EOS shifted = eos.UnmodifyOnce();
        REQUIRE(shifted.IsType<ShiftedEOS<IdealGas>>());
        AND_THEN("We can extract the unmodified object") {
          EOS unmod = eos.GetUnmodifiedObject();
          REQUIRE(unmod.IsType<IdealGas>());
        }
      }
      WHEN("We add a ramp") {
        // EOSBuilder::params_t ramp_params;
        Real r0 = 1;
        Real a = 1;
        Real b = 0;
        Real c = 0;
        THEN("The EOS is constructed correctly") {
          auto eos_ramped = Modify<BilinearRampEOS>(eos, r0, a, b, c);
          eos_ramped.PrintParams();
        }
      }
      WHEN("We compute PT derivatives from preferred for the modified EOS") {
        // Choose a representative state
        constexpr Real test_rho = 1.5;
        constexpr Real test_T = 2.0;

        // Compute primitive quantities
        const Real P = eos.PressureFromDensityTemperature(test_rho, test_T);
        const Real sie_val = eos.InternalEnergyFromDensityTemperature(test_rho, test_T);

        // Derivatives from the EOS preferred interface
        Real dedP_T, drdP_T, dedT_P, drdT_P;
        eos.PTDerivativesFromPreferred(test_rho, sie_val, P, test_T,
                                       static_cast<Real *>(nullptr), dedP_T, drdP_T,
                                       dedT_P, drdT_P);

        // Finite‑difference reference
        constexpr Real derivative_eps = 3e-6;
        Real dedP_T_fd, drdP_T_fd, dedT_P_fd, drdT_P_fd;
        singularity::eos_base::PTDerivativesByFiniteDifferences(
            eos, test_rho, sie_val, P, test_T, derivative_eps,
            static_cast<Real *>(nullptr), dedP_T_fd, drdP_T_fd, dedT_P_fd, drdT_P_fd);

        // Compare each component
        THEN("dedP_T matches finite‑difference reference") {
          bool close = isClose(dedP_T, dedP_T_fd);
          if (!close) {
            printf("dedP_T mismatch: eos = %.14e, fd = %.14e, diff = %.14e\n", dedP_T,
                   dedP_T_fd, dedP_T - dedP_T_fd);
          }
          REQUIRE(close);
        }
        THEN("drdP_T matches finite‑difference reference") {
          bool close = isClose(drdP_T, drdP_T_fd);
          if (!close) {
            printf("drdP_T mismatch: eos = %.14e, fd = %.14e, diff = %.14e\n", drdP_T,
                   drdP_T_fd, drdP_T - drdP_T_fd);
          }
          REQUIRE(close);
        }
        THEN("dedT_P matches finite‑difference reference") {
          bool close = isClose(dedT_P, dedT_P_fd);
          if (!close) {
            printf("dedT_P mismatch: eos = %.14e, fd = %.14e, diff = %.14e\n", dedT_P,
                   dedT_P_fd, dedT_P - dedT_P_fd);
          }
          REQUIRE(close);
        }
        THEN("drdT_P matches finite‑difference reference") {
          bool close = isClose(drdT_P, drdT_P_fd);
          if (!close) {
            printf("drdT_P mismatch: eos = %.14e, fd = %.14e, diff = %.14e\n", drdT_P,
                   drdT_P_fd, drdT_P - drdT_P_fd);
          }
          REQUIRE(close);
        }
      }
    }
#ifdef SINGULARITY_BUILD_CLOSURE
    WHEN("We construct a non-modifying modifier") {
      EOS ig = IdealGas(gm1, Cv);
      EOS igsh = ScaledEOS<IdealGas>(IdealGas(gm1, Cv), 1.0);
      EOS igsc = ShiftedEOS<IdealGas>(IdealGas(gm1, Cv), 0.0);
      EOS igra;
      // test out the c interface
      int enabled[4] = {0, 0, 1, 0};
      Real vals[6] = {0.0, 0.0, 1.e9, 1.0, 2.0, 1.0};
      init_sg_IdealGas(0, &igra, gm1, Cv, enabled, vals);
      THEN("The modified EOS should produce equivalent results") {
        compare_two_eoss(igsh, ig);
        compare_two_eoss(igsc, ig);
        compare_two_eoss(igra, ig);
      }
    }
    WHEN("We construct a ramp from a p-alpha model") {
      const Real Pe = 5.e7, Pc = 1.e8;
      const Real alpha0 = 1.5;
      const Real T0 = 293.0;
      int enabled[4] = {0, 0, 0, 1};
      Real vals[6] = {0.0, 0.0, alpha0, Pe, Pc, 0.0};
      const Real rho0 = 1.e6 / (gm1 * Cv * T0);
      EOS igra;
      const Real r0 = rho0 / alpha0;
      const Real r1 = Pc / (gm1 * Cv * T0);
      const Real rmid = Pe / (gm1 * Cv * T0 * alpha0);
      // P(alpha0 * rmid)
      const Real P_armid = alpha0 * gm1 * Cv * rmid * T0;
      init_sg_IdealGas(0, &igra, gm1, Cv, enabled, vals);
      // construct ramp params and evaluate directly for test
      const Real a = r0 * Pe / (rmid - r0);
      const Real b = r0 * (Pc - Pe) / (r1 - rmid);
      const Real c = (Pc * rmid - Pe * r1) / (r0 * (Pc - Pe));
      // density in the middle of the first slope
      const Real rho_t1 = 0.5 * (r0 + rmid);
      // density in the middle of the second slope
      const Real rho_t2 = 0.5 * (rmid + r1);
      // P (rho_t1) note that r0 = rho0 / alpha0
      const Real Prhot1 = a * (rho_t1 / r0 - 1.0);
      // P (rho_t2)
      const Real Prhot2 = b * (rho_t2 / r0 - c);
      // bmod (rho_t1)
      const Real bmodrt1 = rho_t1 * a / r0;
      // bmod (rho_t2)
      const Real bmodrt2 = rho_t2 * b / r0;
      THEN("P_eos(alpha_0*rmid, T0) = P_ramp(rmid,T0)") {
        printf("P_eos(alpha_0*rmid, T0): %.14e  P_ramp(rmid, T0): %.14e\n", P_armid,
               igra.PressureFromDensityTemperature(rmid, T0));
        REQUIRE(isClose(P_armid, igra.PressureFromDensityTemperature(rmid, T0), 1.e-12));
      }
      THEN("We obtain correct ramp behavior in P(rho) for rho <r0, [r0,rmid], [rmid,r1] "
           "and >r1") {
        // also check pressures on ramp
        printf("reference P((r0+rmid)/2, T0): %.14e  test P((r0+rmid)/2, T0): %.14e\n",
               Prhot1, igra.PressureFromDensityTemperature(rho_t1, T0));
        REQUIRE(isClose(Prhot1, igra.PressureFromDensityTemperature(rho_t1, T0), 1.e-12));
        printf("reference P((rmid+r1)/2, T0): %.14e  test P((rmid+r1)/2, T0): %.14e\n",
               Prhot2, igra.PressureFromDensityTemperature(rho_t2, T0));
        REQUIRE(isClose(Prhot2, igra.PressureFromDensityTemperature(rho_t2, T0), 1.e-12));
        // check pressure below and beyond ramp matches unmodified ideal gas
        printf("reference P(0.8*r0, T0): %.14e  test P(0.8*r0, T0): %.14e\n",
               0.8 * r0 * gm1 * Cv * T0,
               igra.PressureFromDensityTemperature(0.8 * r0, T0));
        REQUIRE(isClose(0.8 * r0 * gm1 * Cv * T0,
                        igra.PressureFromDensityTemperature(0.8 * r0, T0), 1.e-12));
        printf("reference P(1.2*r1, T0): %.14e  test P(1.2*r1, T0): %.14e\n",
               1.2 * r0 * gm1 * Cv * T0,
               igra.PressureFromDensityTemperature(1.2 * r0, T0));
        REQUIRE(isClose(1.2 * r0 * gm1 * Cv * T0,
                        igra.PressureFromDensityTemperature(1.2 * r0, T0), 1.e-12));
      }
      THEN("We obtain correct ramp behavior in bmod(rho) for rho <r0, [r0,rmid], "
           "[rmid,r1] and >r0") {
        // check bulk moduli on both pieces of ramp
        printf(
            "reference bmod((r0+rmid)/2, T0): %.14e  test bmod((r0+rmid)/2, T0): %.14e\n",
            bmodrt1, igra.BulkModulusFromDensityTemperature(rho_t1, T0));
        REQUIRE(
            isClose(bmodrt1, igra.BulkModulusFromDensityTemperature(rho_t1, T0), 1.e-12));
        printf(
            "reference bmod((rmid+r1)/2, T0): %.14e  test bmod((rmid+r1)/2, T0): %.14e\n",
            bmodrt2, igra.BulkModulusFromDensityTemperature(rho_t2, T0));
        REQUIRE(
            isClose(bmodrt2, igra.BulkModulusFromDensityTemperature(rho_t2, T0), 1.e-12));
        // check bulk modulus below and beyond ramp matches unmodified ideal gas
        printf("reference bmod(0.8*r0, T0): %.14e  test bmod(0.8*r0, T0): %.14e\n",
               0.8 * r0 * gm1 * (gm1 + 1.0) * Cv * T0,
               igra.BulkModulusFromDensityTemperature(0.8 * r0, T0));
        REQUIRE(isClose(0.8 * r0 * gm1 * (gm1 + 1.0) * Cv * T0,
                        igra.BulkModulusFromDensityTemperature(0.8 * r0, T0), 1.e-12));
        printf("reference bmod(1.2*r1, T0): %.14e  test bmod(1.2*r1, T0): %.14e\n",
               1.2 * r1 * gm1 * (gm1 + 1.0) * Cv * T0,
               igra.BulkModulusFromDensityTemperature(1.2 * r1, T0));
        REQUIRE(isClose(1.2 * r1 * gm1 * (gm1 + 1.0) * Cv * T0,
                        igra.BulkModulusFromDensityTemperature(1.2 * r1, T0), 1.e-12));
      }
    }
#endif // SINGULARITY_BUILD_CLOSURE
  }
}

SCENARIO("Modifiers propagate introspection bounds correctly", "[Modifiers]") {
  GIVEN("A BoundedGas EOS with known bounds") {
    constexpr Real Cv = 2.0;
    constexpr Real gm1 = 0.5;
    constexpr Real shift = 0.1;
    constexpr Real scale = 2.0;
    constexpr Real EPS = 10 * singularity::robust::EPS();

    BoundedGas bg(gm1, Cv);
    const Real base_min_rho = bg.MinimumDensity();
    const Real base_max_rho = bg.MaximumDensity();
    const Real base_min_temp = bg.MinimumTemperature();
    const Real base_min_pres = bg.MinimumPressure();
    const Real base_max_pres = bg.MaximumPressureAtTemperature(0.0);
    const Real base_rho_pmin = bg.RhoPmin(0.0);
    const Real base_min_sie = bg.MinimumInternalEnergy();
    const Real base_max_sie = bg.MaximumInternalEnergy();

    AND_GIVEN("A shifted, scaled EOS") {
      auto eos = ScaledEOS<ShiftedEOS<BoundedGas>>(
          ShiftedEOS<BoundedGas>(BoundedGas(gm1, Cv), shift), scale);

      THEN("MinimumDensity is scaled by the scale factor") {
        REQUIRE(isClose(eos.MinimumDensity(), base_min_rho / scale, 1.e-12));
      }

      THEN("MaximumDensity is scaled by the scale factor") {
        REQUIRE(isClose(eos.MaximumDensity(), base_max_rho / scale, 1.e-12));
      }

      THEN("MinimumTemperature is unchanged by shift/scale") {
        REQUIRE(isClose(eos.MinimumTemperature(), base_min_temp, 1.e-12));
      }

      THEN("MinimumPressure is unchanged by shift/scale") {
        REQUIRE(isClose(eos.MinimumPressure(), base_min_pres, 1.e-12));
      }

      THEN("MaximumPressureAtTemperature is unchanged by shift/scale") {
        REQUIRE(isClose(eos.MaximumPressureAtTemperature(0.0), base_max_pres, 1.e-12));
      }

      THEN("RhoPmin returns the scaled minimum density") {
        REQUIRE(isClose(eos.RhoPmin(0.0), base_rho_pmin / scale, 1.e-12));
      }

      THEN("The energy bounds are shifted and then scaled") {
        REQUIRE(
            isClose(eos.MinimumInternalEnergy(), scale * (base_min_sie + shift), 1.e-12));
        REQUIRE(
            isClose(eos.MaximumInternalEnergy(), scale * (base_max_sie + shift), 1.e-12));
      }
    }

    AND_GIVEN("A scaled EOS") {
      auto eos = ScaledEOS<BoundedGas>(BoundedGas(gm1, Cv), scale);

      // ScaledEOS::CheckParams requires a positive scale, so the bounds
      // cannot be inverted by a sign flip and stay ordered by construction.
      THEN("The energy bounds are scaled and remain ordered") {
        REQUIRE(isClose(eos.MinimumInternalEnergy(), scale * base_min_sie, 1.e-12));
        REQUIRE(isClose(eos.MaximumInternalEnergy(), scale * base_max_sie, 1.e-12));
        REQUIRE(eos.MinimumInternalEnergy() < eos.MaximumInternalEnergy());
      }
    }

    AND_GIVEN("A relativistic EOS") {
      auto eos = RelativisticEOS<BoundedGas>(BoundedGas(gm1, Cv), 1.0);

      THEN("The energy bounds pass through untouched") {
        REQUIRE(isClose(eos.MinimumInternalEnergy(), base_min_sie, 1.e-12));
        REQUIRE(isClose(eos.MaximumInternalEnergy(), base_max_sie, 1.e-12));
      }
    }

    AND_GIVEN("A UnitSystem") {
      constexpr Real rho_unit = 2.0;
      constexpr Real sie_unit = 3.0;
      constexpr Real temp_unit = 4.0;
      constexpr Real press_unit = rho_unit * sie_unit;
      auto us =
          UnitSystem<BoundedGas>(BoundedGas(gm1, Cv), rho_unit, sie_unit, temp_unit);

      THEN("The unit system propagates bounds correctly") {
        REQUIRE(isClose(us.MinimumDensity(), base_min_rho / rho_unit, EPS));
        REQUIRE(isClose(us.MinimumTemperature(), base_min_temp / temp_unit, EPS));
        REQUIRE(isClose(us.MaximumDensity(), base_max_rho / rho_unit, EPS));
        REQUIRE(isClose(us.MinimumPressure(), base_min_pres / press_unit, EPS));
        REQUIRE(isClose(us.MaximumPressureAtTemperature(0.0), base_max_pres / press_unit,
                        EPS));
        REQUIRE(isClose(us.RhoPmin(0.0), base_rho_pmin / rho_unit, EPS));
      }

      THEN("The unit system converts the energy bounds") {
        REQUIRE(isClose(us.MinimumInternalEnergy(), base_min_sie / sie_unit, EPS));
        REQUIRE(isClose(us.MaximumInternalEnergy(), base_max_sie / sie_unit, EPS));
        AND_THEN("Multiplying by the energy unit recovers the base bounds") {
          REQUIRE(isClose(us.MinimumInternalEnergy() * sie_unit, base_min_sie, EPS));
          REQUIRE(isClose(us.MaximumInternalEnergy() * sie_unit, base_max_sie, EPS));
        }
      }
    }
  }

  GIVEN("An unmodified analytic EOS") {
    IdealGas ig(0.5, 2.0);

    THEN("The energy bounds are the permissive defaults") {
      // The minimum must be negative. Energies are legitimately negative
      // for cold curves and for shifted EOS, so zero is not a safe floor.
      REQUIRE(ig.MinimumInternalEnergy() < 0);
      REQUIRE(ig.MaximumInternalEnergy() > 0);
      REQUIRE(ig.MinimumInternalEnergy() < ig.MaximumInternalEnergy());
    }
  }
}

SCENARIO("Energy bounds are reachable through the EOS variant", "[Modifiers][Variant]") {
  GIVEN("A BoundedGas in a unit system, held in a variant") {
    constexpr Real Cv = 2.0;
    constexpr Real gm1 = 0.5;
    constexpr Real rho_unit = 2.0;
    constexpr Real sie_unit = 3.0;
    constexpr Real temp_unit = 4.0;
    constexpr Real EPS = 10 * singularity::robust::EPS();

    BoundedGas bg(gm1, Cv);
    const Real base_min_sie = bg.MinimumInternalEnergy();
    const Real base_max_sie = bg.MaximumInternalEnergy();

    // This is the motivating use case: the host code holds a
    // runtime-polymorphic EOS and needs the energy bounds in its own
    // unit system, without stripping the modifier.
    using EOS = singularity::Variant<BoundedGas, UnitSystem<BoundedGas>>;
    EOS eos = UnitSystem<BoundedGas>(BoundedGas(gm1, Cv), rho_unit, sie_unit, temp_unit);

    THEN("The variant reports the converted energy bounds") {
      REQUIRE(isClose(eos.MinimumInternalEnergy(), base_min_sie / sie_unit, EPS));
      REQUIRE(isClose(eos.MaximumInternalEnergy(), base_max_sie / sie_unit, EPS));
    }
  }
}
SCENARIO("UnitSystem  modifier converts units correctly",
         "[Modifiers][Units][IdealGas]") {
  GIVEN("An IdealGas EOS in non-cgs units") {
    constexpr Real mu = 2.3;
    constexpr Real gm1 = 0.4;
    constexpr Real amu = 1.6605e-24;       // g
    constexpr Real kb = 1.3807e-16;        // cm^2 g / s^2 / K
    constexpr Real kbmu = kb / (mu * amu); // cm^2 / s^2 /K
    constexpr Real cv = kbmu / gm1;

    // conversions from code to cgs
    constexpr Real length = 1.495978707e14;     // 10 AU
    constexpr Real mass = 1.988416e33;          // Msun
    constexpr Real time = 1.5871820329271033e8; // year/(2*pi)*((10 AU)**3/msun)**0.5
    constexpr Real temperature = 2.4753531e4;   // Such that  T = vkep**2/(kb*mu*mp)

    constexpr Real kbmu_code =
        kbmu * (time / length) * (time / length) * temperature; // L^2/[t^2 T]
    constexpr Real cv_code = kbmu_code / gm1;

    auto eos =
        UnitSystem<IdealGas>(IdealGas(gm1, cv), eos_units_init::LengthTimeUnitsInit(),
                             1. / time, 1. / mass, 1. / length, 1. / temperature);

    // P = rho kbmu T
    // e = cv * T
    // cs^2 = gamma*P/rho
    constexpr Real rho_code = 1.0;
    constexpr Real temp_code = 1.0;
    constexpr Real pres_code = rho_code * temp_code * kbmu_code;
    constexpr Real e_code = cv_code * temp_code;

    THEN("Pressure is correct") {

      REQUIRE(isClose(eos.PressureFromDensityTemperature(rho_code, temp_code), pres_code,
                      1.e-12));
    }
    THEN("Specific Heat is correct") {

      REQUIRE(isClose(eos.SpecificHeatFromDensityTemperature(rho_code, temp_code),
                      cv_code, 1.e-12));
    }
    THEN("SIE is correct") {

      REQUIRE(isClose(eos.InternalEnergyFromDensityTemperature(rho_code, temp_code),
                      e_code, 1e-12));
    }
  }
}

SCENARIO("ScaledFreeEnergy scales the free energy consistently",
         "[Modifiers][FreeEnergyScale][IdealGas]") {
  GIVEN("A shifted and scaled ideal gas in a variant that admits free energy scaling") {
    constexpr Real Cv = 2.0;
    constexpr Real gm1 = 0.5;
    constexpr Real scale = 2.0;
    constexpr Real shift = 0.1;
    // Representative state
    constexpr Real test_rho = 1.5;
    constexpr Real test_T = 2.0;
    constexpr Real fescale = 0.8;
    constexpr Real EPS = 1.e-12;

    // ScaledFreeEnergy is not yet part of the default
    // variant, so spell out only the combinations this test needs. See
    // test/test_modifier_floored_energy.cpp for the same pattern.
    using EOS = singularity::Variant<IdealGas, ShiftedEOS<IdealGas>,
                                     ScaledEOS<ShiftedEOS<IdealGas>>,
                                     ScaledFreeEnergy<ScaledEOS<ShiftedEOS<IdealGas>>>>;

    EOS eos = IdealGas(gm1, Cv);
    eos = eos.Modify<ShiftedEOS>(shift);
    eos = eos.Modify<ScaledEOS>(scale);

    WHEN("We apply free energy scaling") {
      EOS eos_fe_scaled = Modify<ScaledFreeEnergy>(eos, fescale);

      const Real sie1 = eos.InternalEnergyFromDensityTemperature(test_rho, test_T);
      const Real sie2 =
          eos_fe_scaled.InternalEnergyFromDensityTemperature(test_rho, test_T);

      THEN("Pressure scales with the amplitude") {
        const Real P1 = eos.PressureFromDensityTemperature(test_rho, test_T);
        const Real P2 = eos_fe_scaled.PressureFromDensityTemperature(test_rho, test_T);
        bool close = isClose(P2, fescale * P1, EPS);
        if (!close) {
          printf("Pressure mismatch: fescale*eos = %.14e, scaled eos = %.14e, diff = "
                 "%.14e\n",
                 fescale * P1, P2, fescale * P1 - P2);
        }
        REQUIRE(close);
      }

      THEN("Specific internal energy scales with the amplitude") {
        bool close = isClose(sie2, fescale * sie1, EPS);
        if (!close) {
          printf("Specific internal energy mismatch: fescale*eos = %.14e, scaled eos = "
                 "%.14e, diff = %.14e\n",
                 fescale * sie1, sie2, fescale * sie1 - sie2);
        }
        REQUIRE(close);
      }

      THEN("Specific heat scales with the amplitude") {
        const Real cv1 = eos.SpecificHeatFromDensityTemperature(test_rho, test_T);
        const Real cv2 =
            eos_fe_scaled.SpecificHeatFromDensityTemperature(test_rho, test_T);
        bool close = isClose(cv2, fescale * cv1, EPS);
        if (!close) {
          printf("Specific heat mismatch: fescale*eos = %.14e, scaled eos = %.14e, diff "
                 "= %.14e\n",
                 fescale * cv1, cv2, fescale * cv1 - cv2);
        }
        REQUIRE(close);
      }

      THEN("Bulk modulus scales with the amplitude") {
        const Real K1 = eos.BulkModulusFromDensityTemperature(test_rho, test_T);
        const Real K2 = eos_fe_scaled.BulkModulusFromDensityTemperature(test_rho, test_T);
        bool close = isClose(K2, fescale * K1, EPS);
        if (!close) {
          printf("Bulk modulus mismatch: fescale*eos = %.14e, scaled eos = %.14e, diff = "
                 "%.14e\n",
                 fescale * K1, K2, fescale * K1 - K2);
        }
        REQUIRE(close);
      }

      THEN("The Gruneisen parameter is unchanged") {
        const Real G1 = eos.GruneisenParamFromDensityTemperature(test_rho, test_T);
        const Real G2 =
            eos_fe_scaled.GruneisenParamFromDensityTemperature(test_rho, test_T);
        bool close = isClose(G2, G1, EPS);
        if (!close) {
          printf("Gruneisen parameter mismatch: eos = %.14e, scaled eos = %.14e, diff = "
                 "%.14e\n",
                 G1, G2, G1 - G2);
        }
        REQUIRE(close);
      }

      THEN("T(rho, amplitude*sie) recovers the unscaled temperature") {
        const Real T2 =
            eos_fe_scaled.TemperatureFromDensityInternalEnergy(test_rho, fescale * sie1);
        bool close = isClose(T2, test_T, EPS);
        if (!close) {
          printf("Temperature(rho,sie) mismatch: eos = %.14e, scaled eos = %.14e, diff = "
                 "%.14e\n",
                 test_T, T2, test_T - T2);
        }
        REQUIRE(close);
      }

      THEN("P(rho, sie) scales with the amplitude") {
        const Real Pe1 = eos.PressureFromDensityInternalEnergy(test_rho, sie1);
        const Real Pe2 = eos_fe_scaled.PressureFromDensityInternalEnergy(test_rho, sie2);
        bool close = isClose(Pe2, fescale * Pe1, EPS);
        if (!close) {
          printf("Pressure(rho,sie) mismatch: fescale*eos = %.14e, scaled eos = %.14e, "
                 "diff = %.14e\n",
                 fescale * Pe1, Pe2, fescale * Pe1 - Pe2);
        }
        REQUIRE(close);
      }
    }
  }
}

SCENARIO("ScaledEOS accepts a local density scaling ratio",
         "[ScaledEOS][Modifiers][IdealGas]") {

  GIVEN("An ideal gas with a constructor scaling ratio") {
    constexpr Real gm1 = 0.5;
    constexpr Real Cv = 2.0;
    constexpr Real constructor_scale = 2.0;

    constexpr Real rho = 3.0;
    constexpr Real temperature = 4.0;

    ScaledEOS<IdealGas> eos(IdealGas(gm1, Cv), constructor_scale);

    using DensityScalingRatio = singularity::IndexableTypes::DensityScalingRatio;
    using Lambda = singularity::IndexerUtils::VariadicIndexer<DensityScalingRatio>;

    Lambda lambda{};

    WHEN("The EOS is evaluated without a local ratio") {
      THEN("The constructor ratio is used") {
        const Real energy = eos.InternalEnergyFromDensityTemperature(rho, temperature);
        const Real pressure = eos.PressureFromDensityTemperature(rho, temperature);

        REQUIRE(isClose(energy, constructor_scale * Cv * temperature));
        REQUIRE(isClose(pressure, constructor_scale * gm1 * rho * Cv * temperature));
      }
    }

    WHEN("The EOS is evaluated with local ratios") {
      THEN("Each local ratio overrides the constructor ratio") {
        for (const Real local_scale : {0.5, 3.0}) {
          lambda[DensityScalingRatio{}] = local_scale;

          const Real energy =
              eos.InternalEnergyFromDensityTemperature(rho, temperature, lambda);
          const Real pressure =
              eos.PressureFromDensityTemperature(rho, temperature, lambda);
          const Real recovered_temperature =
              eos.TemperatureFromDensityInternalEnergy(rho, energy, lambda);
          const Real specific_heat =
              eos.SpecificHeatFromDensityTemperature(rho, temperature, lambda);

          REQUIRE(isClose(energy, local_scale * Cv * temperature));
          REQUIRE(isClose(pressure, local_scale * gm1 * rho * Cv * temperature));
          REQUIRE(isClose(recovered_temperature, temperature));
          REQUIRE(isClose(specific_heat, local_scale * Cv));
        }
      }
    }

    WHEN("A named indexer does not contain a density scaling ratio") {
      THEN("The constructor ratio is still used") {
        using OtherLambda = singularity::IndexerUtils::VariadicIndexer<
            singularity::IndexableTypes::LogTemperature>;

        OtherLambda other_lambda{};

        const Real energy =
            eos.InternalEnergyFromDensityTemperature(rho, temperature, other_lambda);

        REQUIRE(isClose(energy, constructor_scale * Cv * temperature));
      }
    }
  }
}

SCENARIO("ScaledFreeEnergy accepts a local density scaling ratio",
         "[ScaledFreeEnergy][Modifiers][IdealGas]") {

  GIVEN("An ideal gas with a constructor free energy scale") {
    constexpr Real gm1 = 0.5;
    constexpr Real Cv = 2.0;
    constexpr Real constructor_scale = 2.0;

    constexpr Real rho = 3.0;
    constexpr Real temperature = 4.0;

    ScaledFreeEnergy<IdealGas> eos(IdealGas(gm1, Cv), constructor_scale);

    using FreeEnergyScalingRatio = singularity::IndexableTypes::FreeEnergyScalingRatio;
    using Lambda = singularity::IndexerUtils::VariadicIndexer<FreeEnergyScalingRatio>;

    Lambda lambda{};

    WHEN("The EOS is evaluated without a local ratio") {
      THEN("The constructor ratio is used") {
        const Real energy = eos.InternalEnergyFromDensityTemperature(rho, temperature);
        const Real pressure = eos.PressureFromDensityTemperature(rho, temperature);

        REQUIRE(isClose(energy, constructor_scale * Cv * temperature));
        REQUIRE(isClose(pressure, constructor_scale * gm1 * rho * Cv * temperature));
      }
    }

    WHEN("The EOS is evaluated with local ratios") {
      THEN("Each local ratio overrides the constructor ratio") {
        for (const Real local_scale : {0.5, 3.0}) {
          lambda[FreeEnergyScalingRatio{}] = local_scale;

          const Real energy =
              eos.InternalEnergyFromDensityTemperature(rho, temperature, lambda);
          const Real pressure =
              eos.PressureFromDensityTemperature(rho, temperature, lambda);
          const Real recovered_temperature =
              eos.TemperatureFromDensityInternalEnergy(rho, energy, lambda);
          const Real specific_heat =
              eos.SpecificHeatFromDensityTemperature(rho, temperature, lambda);

          REQUIRE(isClose(energy, local_scale * Cv * temperature));
          REQUIRE(isClose(pressure, local_scale * gm1 * rho * Cv * temperature));
          REQUIRE(isClose(recovered_temperature, temperature));
          REQUIRE(isClose(specific_heat, local_scale * Cv));
        }
      }
    }

    WHEN("A named indexer does not contain a density scaling ratio") {
      THEN("The constructor ratio is still used") {
        using OtherLambda = singularity::IndexerUtils::VariadicIndexer<
            singularity::IndexableTypes::LogTemperature>;

        OtherLambda other_lambda{};

        const Real energy =
            eos.InternalEnergyFromDensityTemperature(rho, temperature, other_lambda);

        REQUIRE(isClose(energy, constructor_scale * Cv * temperature));
      }
    }
  }
}
template <typename EOS_t>
void CheckBothLocalScalingRatios(const EOS_t &eos) {
  constexpr Real gm1 = 0.5;
  constexpr Real Cv = 2.0;
  constexpr Real constructor_density_scale = 2.0;
  constexpr Real constructor_free_energy_scale = 5.0;

  constexpr Real rho = 3.0;
  constexpr Real temperature = 4.0;

  using DensityScalingRatio = singularity::IndexableTypes::DensityScalingRatio;
  using FreeEnergyScalingRatio = singularity::IndexableTypes::FreeEnergyScalingRatio;
  using BothLambda = singularity::IndexerUtils::VariadicIndexer<DensityScalingRatio,
                                                                FreeEnergyScalingRatio>;
  using DensityLambda = singularity::IndexerUtils::VariadicIndexer<DensityScalingRatio>;
  using FreeEnergyLambda =
      singularity::IndexerUtils::VariadicIndexer<FreeEnergyScalingRatio>;

  const auto check = [&](auto &lambda, const Real density_scale,
                         const Real free_energy_scale) {
    const Real combined_scale = density_scale * free_energy_scale;
    INFO("density scale = " << density_scale
                            << ", free energy scale = " << free_energy_scale);

    const Real energy =
        eos.InternalEnergyFromDensityTemperature(rho, temperature, lambda);
    const Real pressure = eos.PressureFromDensityTemperature(rho, temperature, lambda);
    const Real recovered_temperature =
        eos.TemperatureFromDensityInternalEnergy(rho, energy, lambda);
    const Real specific_heat =
        eos.SpecificHeatFromDensityTemperature(rho, temperature, lambda);

    REQUIRE(isClose(energy, combined_scale * Cv * temperature));
    REQUIRE(isClose(pressure, combined_scale * gm1 * rho * Cv * temperature));
    REQUIRE(isClose(recovered_temperature, temperature));
    REQUIRE(isClose(specific_heat, combined_scale * Cv));
  };

  // Distinct local and constructor values so that a layer reading the wrong
  // ratio is detected
  for (const Real local_density_scale : {0.5, 3.0}) {
    for (const Real local_free_energy_scale : {0.25, 4.0}) {
      BothLambda lambda{};
      lambda[DensityScalingRatio{}] = local_density_scale;
      lambda[FreeEnergyScalingRatio{}] = local_free_energy_scale;
      check(lambda, local_density_scale, local_free_energy_scale);
    }
  }

  DensityLambda density_lambda{};
  density_lambda[DensityScalingRatio{}] = 0.5;
  check(density_lambda, 0.5, constructor_free_energy_scale);

  FreeEnergyLambda free_energy_lambda{};
  free_energy_lambda[FreeEnergyScalingRatio{}] = 0.25;
  check(free_energy_lambda, constructor_density_scale, 0.25);
}

SCENARIO("Nested scaling modifiers accept both local scaling ratios",
         "[ScaledEOS][ScaledFreeEnergy][Modifiers][IdealGas]") {
  constexpr Real gm1 = 0.5;
  constexpr Real Cv = 2.0;
  constexpr Real constructor_density_scale = 2.0;
  constexpr Real constructor_free_energy_scale = 5.0;

  GIVEN("A density-scaled EOS wrapping a free-energy-scaled ideal gas") {
    ScaledEOS<ScaledFreeEnergy<IdealGas>> eos(
        ScaledFreeEnergy<IdealGas>(IdealGas(gm1, Cv), constructor_free_energy_scale),
        constructor_density_scale);
    THEN("Each modifier uses its own local ratio") { CheckBothLocalScalingRatios(eos); }
  }

  GIVEN("A free-energy-scaled EOS wrapping a density-scaled ideal gas") {
    ScaledFreeEnergy<ScaledEOS<IdealGas>> eos(
        ScaledEOS<IdealGas>(IdealGas(gm1, Cv), constructor_density_scale),
        constructor_free_energy_scale);
    THEN("Each modifier uses its own local ratio") { CheckBothLocalScalingRatios(eos); }
  }
}
