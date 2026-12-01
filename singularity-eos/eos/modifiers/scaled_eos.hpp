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

// This file was created in part with generative AI

#ifndef _SINGULARITY_EOS_EOS_SCALED_EOS_
#define _SINGULARITY_EOS_EOS_SCALED_EOS_

#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <limits>
#include <utility>

#include <ports-of-call/portability.hpp>
#include <ports-of-call/portable_errors.hpp>
#include <singularity-eos/base/constants.hpp>
#include <singularity-eos/base/eos_error.hpp>
#include <singularity-eos/eos/eos_base.hpp>
#include <singularity-eos/eos/modifiers/modifier_vector_macros.hpp>
#include <singularity-utils/indexable_types.hpp>

namespace singularity {

using namespace eos_base;

template <typename T>
class ScaledEOS : public EosBase<ScaledEOS<T>> {
 public:
  SG_ADD_BASE_CLASS_USINGS(ScaledEOS<T>);
  using BaseType = T;

  // give me std::format or fmt::format...
  static std::string EosType() {
    return std::string("ScaledEOS<") + T::EosType() + std::string(">");
  }

  static std::string EosPyType() { return std::string("Scaled") + T::EosPyType(); }

  // move semantics ensures dynamic memory comes along for the ride
  ScaledEOS(T &&t, const Real scale)
      : t_(std::forward<T>(t)), scale_(scale), inv_scale_(1. / scale) {
    CheckParams();
  }
  ScaledEOS() = default;

  PORTABLE_INLINE_FUNCTION void CheckParams() const {
    PORTABLE_ALWAYS_REQUIRE(!std::isnan(scale_), "Scale must be well defined.");
    PORTABLE_ALWAYS_REQUIRE(!std::isnan(inv_scale_),
                            "Inverse scale must be well defined.");
    // A negative scale is not physically meaningful: it would invert the
    // sign of energy and entropy, and would turn every minimum bound into
    // a maximum. Require strict positivity, as UnitSystem does for its
    // unit factors. This also subsumes the zero check.
    PORTABLE_ALWAYS_REQUIRE(scale_ > 0, "Scale must be positive.");
    PORTABLE_ALWAYS_REQUIRE(inv_scale_ > 0, "Inverse scale must be positive.");
    t_.CheckParams();
  }
  auto GetOnDevice() { return ScaledEOS<T>(t_.GetOnDevice(), scale_); }
  inline void Finalize() { t_.Finalize(); }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real TemperatureFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return t_.TemperatureFromDensityInternalEnergy(local_scale * rho,
                                                   local_inv_scale * sie, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real InternalEnergyFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    Real energy =
        t_.InternalEnergyFromDensityTemperature(local_scale * rho, temperature, lambda);
    return local_scale * energy;
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real PressureFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return t_.PressureFromDensityInternalEnergy(local_scale * rho, local_inv_scale * sie,
                                                lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real
  MinInternalEnergyFromDensity(const Real rho, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale * t_.MinInternalEnergyFromDensity(local_scale * rho, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real EntropyFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return local_scale * t_.EntropyFromDensityInternalEnergy(
                             local_scale * rho, local_inv_scale * sie, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real SpecificHeatFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return local_scale * t_.SpecificHeatFromDensityInternalEnergy(
                             local_scale * rho, local_inv_scale * sie, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real BulkModulusFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return t_.BulkModulusFromDensityInternalEnergy(local_scale * rho,
                                                   local_inv_scale * sie, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real GruneisenParamFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return t_.GruneisenParamFromDensityInternalEnergy(local_scale * rho,
                                                      local_inv_scale * sie, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real PressureFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return t_.PressureFromDensityTemperature(local_scale * rho, temperature, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real EntropyFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale *
           t_.EntropyFromDensityTemperature(local_scale * rho, temperature, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real SpecificHeatFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale *
           t_.SpecificHeatFromDensityTemperature(local_scale * rho, temperature, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real BulkModulusFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return t_.BulkModulusFromDensityTemperature(local_scale * rho, temperature, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real GruneisenParamFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return t_.GruneisenParamFromDensityTemperature(local_scale * rho, temperature,
                                                   lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION void
  InternalEnergyFromDensityPressure(const Real rho, const Real P, Real &sie,
                                    Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    sie *= local_inv_scale;
    t_.InternalEnergyFromDensityPressure(local_scale * rho, P, sie, lambda);
    sie *= local_scale;
  }

  template <typename Lambda_t = Real *>
  PORTABLE_INLINE_FUNCTION void
  PTDerivativesFromPreferred(const Real rho, const Real sie, const Real P,
                             const Real temp, Lambda_t &&lambda, Real &dedP_T,
                             Real &drdP_T, Real &dedT_P, Real &drdT_P) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    t_.PTDerivativesFromPreferred(local_scale * rho, local_inv_scale * sie, P, temp,
                                  lambda, dedP_T, drdP_T, dedT_P, drdT_P);
    dedP_T *= local_scale;
    drdP_T *= local_inv_scale;
    dedT_P *= local_scale;
    drdT_P *= local_inv_scale;
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION void FillEos(Real &rho, Real &temp, Real &energy, Real &press,
                                 Real &cv, Real &bmod, const unsigned long output,
                                 Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    Real srho = (output & thermalqs::density) ? 0 : local_scale * rho;
    Real senergy =
        (output & thermalqs::specific_internal_energy) ? 0 : local_inv_scale * energy;
    Real scv = 0;
    t_.FillEos(srho, temp, senergy, press, scv, bmod, output, lambda);
    if (output & thermalqs::density) rho = local_inv_scale * srho;
    if (output & thermalqs::specific_internal_energy) energy = local_scale * senergy;
    if (output & thermalqs::specific_heat) cv = local_scale * scv;
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION void ValuesAtReferenceState(Real &rho, Real &temp, Real &sie,
                                                Real &press, Real &cv, Real &bmod,
                                                Real &dpde, Real &dvdt,
                                                Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    t_.ValuesAtReferenceState(rho, temp, sie, press, cv, bmod, dpde, dvdt, lambda);
    rho *= local_inv_scale;
    sie *= local_scale;
    cv *= local_scale;
    dpde *= local_inv_scale;
    dvdt *= local_scale;
  }

  // vector implementations
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(TemperatureFromDensityInternalEnergy,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.y.apply(inv_scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(PressureFromDensityTemperature,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(PressureFromDensityInternalEnergy,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.y.apply(inv_scale_);)
  SG_MODIFIER_FORWARD_LOCAL_1IN_1OUT(MinInternalEnergyFromDensity,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(SpecificHeatFromDensityTemperature,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(SpecificHeatFromDensityInternalEnergy,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.y.apply(inv_scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(BulkModulusFromDensityTemperature,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(BulkModulusFromDensityInternalEnergy,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.y.apply(inv_scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(GruneisenParamFromDensityTemperature,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(GruneisenParamFromDensityInternalEnergy,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.y.apply(inv_scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(InternalEnergyFromDensityTemperature,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(EntropyFromDensityTemperature,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(EntropyFromDensityInternalEnergy,
                                     IndexableTypes::DensityScalingRatio,
                                     transform.x.apply(scale_);
                                     transform.y.apply(inv_scale_);
                                     transform.f.apply(scale_);)

  constexpr static inline int nlambda() noexcept { return T::nlambda(); }
  template <typename Indexable>
  static inline constexpr bool NeedsLambda() {
    return T::template NeedsLambda<Indexable>();
  }

  static constexpr unsigned long PreferredInput() { return T::PreferredInput(); }

  static inline unsigned long scratch_size(std::string method, unsigned int nelements) {
    return T::scratch_size(method, nelements);
  }

  static inline unsigned long max_scratch_size(unsigned int nelements) {
    return T::max_scratch_size(nelements);
  }

  PORTABLE_FUNCTION void PrintParams() const {
    t_.PrintParams();
    printf("scaling_ratio = %f\n", scale_);
  }
  template <typename Indexer_t>
  PORTABLE_FUNCTION void
  DensityEnergyFromPressureTemperature(const Real press, const Real temp,
                                       Indexer_t &&lambda, Real &rho, Real &sie) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    t_.DensityEnergyFromPressureTemperature(press, temp, lambda, rho, sie);
    rho = rho * local_inv_scale;
    sie = sie * local_scale;
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MinimumDensity() const {
    return inv_scale_ * t_.MinimumDensity();
  }
  PORTABLE_FORCEINLINE_FUNCTION Real MinimumTemperature() const {
    return t_.MinimumTemperature();
  }
  PORTABLE_FORCEINLINE_FUNCTION Real MaximumDensity() const {
    return inv_scale_ * t_.MaximumDensity();
  }
  PORTABLE_FORCEINLINE_FUNCTION Real MinimumPressure() const {
    return t_.MinimumPressure();
  }
  PORTABLE_FORCEINLINE_FUNCTION Real MaximumPressureAtTemperature(const Real temp) const {
    return t_.MaximumPressureAtTemperature(temp);
  }
  PORTABLE_FORCEINLINE_FUNCTION
  Real RhoPmin(const Real temp) const { return inv_scale_ * t_.RhoPmin(temp); }

  // The modified energy is scale_ times the base energy. CheckParams
  // requires scale_ > 0, so this preserves the ordering of the bounds.
  PORTABLE_FORCEINLINE_FUNCTION Real MinimumInternalEnergy() const {
    return scale_ * t_.MinimumInternalEnergy();
  }
  PORTABLE_FORCEINLINE_FUNCTION Real MaximumInternalEnergy() const {
    return scale_ * t_.MaximumInternalEnergy();
  }

  PORTABLE_INLINE_FUNCTION
  Real MeanAtomicMass() const { return inv_scale_ * t_.MeanAtomicMass(); }
  PORTABLE_INLINE_FUNCTION
  Real MeanAtomicNumber() const { return t_.MeanAtomicNumber(); }

  template <typename Indexer_t = Real *>
  PORTABLE_INLINE_FUNCTION Real MeanAtomicMassFromDensityTemperature(
      const Real rho, const Real temperature,
      Indexer_t &&lambda = static_cast<Real *>(nullptr)) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return local_inv_scale * t_.MeanAtomicMassFromDensityTemperature(local_scale * rho,
                                                                     temperature, lambda);
  }
  template <typename Indexer_t = Real *>
  PORTABLE_INLINE_FUNCTION Real MeanAtomicNumberFromDensityTemperature(
      const Real rho, const Real temperature,
      Indexer_t &&lambda = static_cast<Real *>(nullptr)) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return t_.MeanAtomicNumberFromDensityTemperature(local_scale * rho, temperature,
                                                     lambda);
  }

  SG_ADD_MODIFIER_METHODS(T, t_);

 private:
  struct ScaleFactors {
    Real scale;
    Real inv_scale;
  };

  template <typename Indexer_t>
  PORTABLE_FORCEINLINE_FUNCTION ScaleFactors
  GetScaleFactors(const Indexer_t &lambda) const {
    Real local_scale = scale_;

    // Checks for the named index and apply it if it exists.
    if (singularity::IndexerUtils::SafeGet<IndexableTypes::DensityScalingRatio>(
            lambda, local_scale)) {
      PORTABLE_ALWAYS_REQUIRE(local_scale > 0.0,
                              "Local density scaling ratio must be positive.");

      const Real local_inv_scale = 1.0 / local_scale;

      PORTABLE_ALWAYS_REQUIRE(local_inv_scale > 0.0,
                              "Inverse local density scaling ratio must be positive.");

      return {local_scale, local_inv_scale};
    }

    return {scale_, inv_scale_};
  }

  T t_;
  Real scale_;
  Real inv_scale_;
};

} // namespace singularity

#endif // _SINGULARITY_EOS_EOS_SCALED_EOS_
