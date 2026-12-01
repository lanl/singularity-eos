//------------------------------------------------------------------------------
// © 2021-2026. Triad National Security, LLC. All rights reserved. This
// program was produced under U.S. Government contract 89233218CNA000001
// for Los Alamos National Laboratory (LANL), which is operated by Triad
// National Security, LLC for the U.S. Department of Energy/National
// Nuclear Security Administration. All rights in the program are
// reserved by Triad National Security, LLC, and the U.S. Department of
// Energy/National Nuclear Security Administration. The Government is
// granted for itself and others acting on its behalf a nonexclusive,
// paid-up, irrevocable worldwide license in this material to reproduce,
// prepare derivative works, distribute copies to the public, perform
// publicly and display publicly, and to permit others to do so.
//------------------------------------------------------------------------------

#ifndef _SINGULARITY_EOS_EOS_FREE_ENERGY_SCALE_
#define _SINGULARITY_EOS_EOS_FREE_ENERGY_SCALE_

#include <cmath>
#include <cstdio>
#include <string>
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

// A thermodynamically consistent, multiplicative scaling of the specific
// Helmholtz free energy:
//
//   f_new(rho, T) = scale * f_base(rho, T).
//
// Consequently, pressure, internal energy, entropy, specific heat, and bulk
// modulus all scale by scale. The Gruneisen parameter is unchanged. The
// transformation is valid only while scale is positive and fixed with
// respect to thermodynamic derivatives.
template <typename T>
class ScaledFreeEnergy : public EosBase<ScaledFreeEnergy<T>> {
 public:
  SG_ADD_BASE_CLASS_USINGS(ScaledFreeEnergy<T>);
  using BaseType = T;

  static std::string EosType() {
    return std::string("ScaledFreeEnergy<") + T::EosType() + std::string(">");
  }

  static std::string EosPyType() {
    return std::string("ScaledFreeEnergy") + T::EosPyType();
  }

  // Move semantics ensures dynamic memory comes along for the ride.
  ScaledFreeEnergy(T &&t, const Real scale)
      : t_(std::forward<T>(t)), scale_(scale), inv_scale_(1. / scale) {
    CheckParams();
  }
  ScaledFreeEnergy() = default;

  PORTABLE_INLINE_FUNCTION void CheckParams() const {
    PORTABLE_ALWAYS_REQUIRE(!std::isnan(scale_),
                            "Free-energy scale must be well defined.");
    PORTABLE_ALWAYS_REQUIRE(!std::isnan(inv_scale_),
                            "Inverse free-energy scale must be well defined.");
    PORTABLE_ALWAYS_REQUIRE(scale_ > 0, "Free-energy scale must be positive.");
    PORTABLE_ALWAYS_REQUIRE(inv_scale_ > 0,
                            "Inverse free-energy scale must be positive.");
    t_.CheckParams();
  }

  auto GetOnDevice() { return ScaledFreeEnergy<T>(t_.GetOnDevice(), scale_); }
  inline void Finalize() { t_.Finalize(); }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real TemperatureFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_inv_scale = factors.inv_scale;
    return t_.TemperatureFromDensityInternalEnergy(rho, local_inv_scale * sie, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real InternalEnergyFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale *
           t_.InternalEnergyFromDensityTemperature(rho, temperature, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real PressureFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return local_scale *
           t_.PressureFromDensityInternalEnergy(rho, local_inv_scale * sie, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real
  MinInternalEnergyFromDensity(const Real rho, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale * t_.MinInternalEnergyFromDensity(rho, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real EntropyFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return local_scale *
           t_.EntropyFromDensityInternalEnergy(rho, local_inv_scale * sie, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real SpecificHeatFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return local_scale *
           t_.SpecificHeatFromDensityInternalEnergy(rho, local_inv_scale * sie, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real BulkModulusFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return local_scale *
           t_.BulkModulusFromDensityInternalEnergy(rho, local_inv_scale * sie, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real GruneisenParamFromDensityInternalEnergy(
      const Real rho, const Real sie, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_inv_scale = factors.inv_scale;
    return t_.GruneisenParamFromDensityInternalEnergy(rho, local_inv_scale * sie, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real PressureFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale * t_.PressureFromDensityTemperature(rho, temperature, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real EntropyFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale * t_.EntropyFromDensityTemperature(rho, temperature, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real SpecificHeatFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale * t_.SpecificHeatFromDensityTemperature(rho, temperature, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real BulkModulusFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    return local_scale * t_.BulkModulusFromDensityTemperature(rho, temperature, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION Real GruneisenParamFromDensityTemperature(
      const Real rho, const Real temperature, Indexer_t &&lambda = nullptr) const {
    return t_.GruneisenParamFromDensityTemperature(rho, temperature, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION void
  InternalEnergyFromDensityPressure(const Real rho, const Real press, Real &sie,
                                    Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    sie *= local_inv_scale;
    t_.InternalEnergyFromDensityPressure(rho, local_inv_scale * press, sie, lambda);
    sie *= local_scale;
  }

  template <typename Lambda_t = Real *>
  PORTABLE_INLINE_FUNCTION void
  PTDerivativesFromPreferred(const Real rho, const Real sie, const Real press,
                             const Real temp, Lambda_t &&lambda, Real &dedP_T,
                             Real &drdP_T, Real &dedT_P, Real &drdT_P) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    t_.PTDerivativesFromPreferred(rho, local_inv_scale * sie, local_inv_scale * press,
                                  temp, lambda, dedP_T, drdP_T, dedT_P, drdT_P);
    // de_new/dP_new at fixed T is unchanged. Density derivatives with
    // respect to pressure scale inversely, while energy derivatives with
    // respect to temperature scale with the scale.
    drdP_T *= local_inv_scale;
    dedT_P *= local_scale;
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION void FillEos(Real &rho, Real &temp, Real &energy, Real &press,
                                 Real &cv, Real &bmod, const unsigned long output,
                                 Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    Real senergy =
        (output & thermalqs::specific_internal_energy) ? 0 : local_inv_scale * energy;
    Real spress = (output & thermalqs::pressure) ? 0 : local_inv_scale * press;
    Real scv = 0;
    Real sbmod = 0;
    t_.FillEos(rho, temp, senergy, spress, scv, sbmod, output, lambda);
    if (output & thermalqs::specific_internal_energy) energy = local_scale * senergy;
    if (output & thermalqs::pressure) press = local_scale * spress;
    if (output & thermalqs::specific_heat) cv = local_scale * scv;
    if (output & thermalqs::bulk_modulus) bmod = local_scale * sbmod;
  }

  template <typename Indexer_t = Real *>
  PORTABLE_FUNCTION void ValuesAtReferenceState(Real &rho, Real &temp, Real &sie,
                                                Real &press, Real &cv, Real &bmod,
                                                Real &dpde, Real &dvdt,
                                                Indexer_t &&lambda = nullptr) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    t_.ValuesAtReferenceState(rho, temp, sie, press, cv, bmod, dpde, dvdt, lambda);
    sie *= local_scale;
    press *= local_scale;
    cv *= local_scale;
    bmod *= local_scale;
    // dpde and dvdt are invariant under an scale scaling.
  }

  // Vector implementations
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(TemperatureFromDensityInternalEnergy,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.y.apply(inv_scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(PressureFromDensityTemperature,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(PressureFromDensityInternalEnergy,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.y.apply(inv_scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_1IN_1OUT(MinInternalEnergyFromDensity,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(SpecificHeatFromDensityTemperature,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(SpecificHeatFromDensityInternalEnergy,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.y.apply(inv_scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(BulkModulusFromDensityTemperature,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(BulkModulusFromDensityInternalEnergy,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.y.apply(inv_scale_);
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(GruneisenParamFromDensityTemperature,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.x.apply(1.);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(GruneisenParamFromDensityInternalEnergy,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.y.apply(inv_scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(InternalEnergyFromDensityTemperature,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(EntropyFromDensityTemperature,
                                     IndexableTypes::FreeEnergyScalingRatio,
                                     transform.f.apply(scale_);)
  SG_MODIFIER_FORWARD_LOCAL_2IN_1OUT(EntropyFromDensityInternalEnergy,
                                     IndexableTypes::FreeEnergyScalingRatio,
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
    printf("free_energy_scale = %f\n", scale_);
  }

  template <typename Indexer_t>
  PORTABLE_FUNCTION void
  DensityEnergyFromPressureTemperature(const Real press, const Real temp,
                                       Indexer_t &&lambda, Real &rho, Real &sie) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    t_.DensityEnergyFromPressureTemperature(local_inv_scale * press, temp, lambda, rho,
                                            sie);
    sie *= local_scale;
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MinimumDensity() const {
    return t_.MinimumDensity();
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MinimumTemperature() const {
    return t_.MinimumTemperature();
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MaximumDensity() const {
    return t_.MaximumDensity();
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MinimumPressure() const {
    return scale_ * t_.MinimumPressure();
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MaximumPressureAtTemperature(const Real temp) const {
    return scale_ * t_.MaximumPressureAtTemperature(temp);
  }

  PORTABLE_FORCEINLINE_FUNCTION Real RhoPmin(const Real temp) const {
    return t_.RhoPmin(temp);
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MinimumInternalEnergy() const {
    return scale_ * t_.MinimumInternalEnergy();
  }

  PORTABLE_FORCEINLINE_FUNCTION Real MaximumInternalEnergy() const {
    return scale_ * t_.MaximumInternalEnergy();
  }

  PORTABLE_INLINE_FUNCTION Real MeanAtomicMass() const { return t_.MeanAtomicMass(); }

  PORTABLE_INLINE_FUNCTION Real MeanAtomicNumber() const { return t_.MeanAtomicNumber(); }

  template <typename Indexer_t = Real *>
  PORTABLE_INLINE_FUNCTION Real MeanAtomicMassFromDensityTemperature(
      const Real rho, const Real temperature,
      Indexer_t &&lambda = static_cast<Real *>(nullptr)) const {
    const auto factors = GetScaleFactors(lambda);
    const auto local_scale = factors.scale;
    const auto local_inv_scale = factors.inv_scale;
    return t_.MeanAtomicMassFromDensityTemperature(rho, temperature, lambda);
  }

  template <typename Indexer_t = Real *>
  PORTABLE_INLINE_FUNCTION Real MeanAtomicNumberFromDensityTemperature(
      const Real rho, const Real temperature,
      Indexer_t &&lambda = static_cast<Real *>(nullptr)) const {
    return t_.MeanAtomicNumberFromDensityTemperature(rho, temperature, lambda);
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
    if (singularity::IndexerUtils::SafeGet<IndexableTypes::FreeEnergyScalingRatio>(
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
  double scale_;
  double inv_scale_;
};

} // namespace singularity

#endif // _SINGULARITY_EOS_EOS_FREE_ENERGY_SCALE_
