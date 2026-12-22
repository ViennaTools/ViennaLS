#pragma once

#include <lsOxidationModel.hpp>

#include <algorithm>
#include <cmath>

namespace viennals {

/// Model laws and named parameter presets for thermal oxidation.
///
/// The model laws take the process condition (temperature, oxidant,
/// orientation, pressure) and return or set the parameters of the oxidation
/// model.  ViennaPS (psOxidation) builds its parameters from them.  The named
/// presets evaluate the laws at one documented condition; a user calibrating
/// for a different condition should supply their own struct rather than
/// modifying these.
///
/// Sources:
///   Linear-parabolic model and gas transfer coefficient — B. E. Deal and
///     A. S. Grove, J. Appl. Phys. 36, 3770 (1965).
///   Volume ratio of oxide to consumed silicon — V. Senez, D. Collard,
///     P. Ferreira and B. Baccus, IEEE Trans. Electron Devices 43, 720 (1996).
///   Dry rate laws — C. P. Ho, J. D. Plummer, S. E. Hansen and R. W. Dutton,
///     IEEE Trans. Electron Devices 30, 1438 (1983) (SUPREM-III).
///   Wet rate laws — B. E. Deal, J. Electrochem. Soc. 125, 576 (1978),
///     Table II (pyrogenic H2O at 640 Torr, 900-1100 °C).
///   Thin regime — H. Z. Massoud, J. D. Plummer and E. A. Irene,
///     J. Electrochem. Soc. 132, 2685 (1985), Table I.
///   Stress laws, oxide viscosity and the (110) rate ratio — D.-B. Kao,
///     J. P. McVittie, W. D. Nix and K. C. Saraswat, IEEE Trans. Electron
///     Devices 34, 1008 (1987) (cylinder data, Eq. 2) and 35, 25 (1988)
///     (laws); activation volumes and viscosity laws fitted to the 1987 data.
///   Oxide shear modulus — S. Spinner, J. Am. Ceram. Soc. 39, 113 (1956).
///   Stress-dependent viscosity — P. Sutardja and W. G. Oldham, IEEE Trans.
///     Electron Devices 36, 2415 (1989); shear activation volume 300 A^3 (the
///     common TCAD default).
///   Nitride creep — V. Senez et al., IEEE Trans. Electron Devices 43, 720
///     (1996), Table II (calibrated on LOCOS shapes, 800-1100 °C).
struct OxidationPresets {
  /// Wafer orientation for the rate laws.  PolySi takes the (100) rates and
  /// no orientation correction.
  enum class Orientation { Si100, Si110, Si111, PolySi };

  /// Linear-parabolic rate constants.
  struct DealGroveRates {
    double B = 0.;   // µm²/hr, parabolic
    double BoA = 0.; // µm/hr, linear
  };

  static constexpr double boltzmannEV = 8.617333e-5; // eV/K

  /// Gas transfer coefficient h in µm/hr, large against k_s (Deal and Grove
  /// 1965), so that the oxidant concentration at the oxide surface stays
  /// close to C*.
  static constexpr double gasTransferCoefficient = 100.;

  /// Volume ratio of oxide to consumed silicon (Senez et al. 1996).
  static constexpr double oxideVolumeRatio = 2.27;

  /// Temperature range of the rate laws of dealGroveRates in °C; outside it
  /// the laws are extrapolated.
  static constexpr double dealGroveMinTemperature = 700.;
  static constexpr double dealGroveMaxTemperature = 1200.;

  /// Temperature range of the thin-regime fit of massoudThinRegime in °C
  /// (Massoud et al. 1985, Table I).
  static constexpr double massoudMinTemperature = 800.;
  static constexpr double massoudMaxTemperature = 1000.;

  /// Rate constants at temperatureCelsius and an oxidant partial pressure in
  /// atm: B = p B0 exp(-E_B/kT) and B/A = p (B/A)0 exp(-E_BA/kT), one
  /// Arrhenius law each at all temperatures.
  ///   Dry O2 (SUPREM-III, Ho et al. 1983): B0 = 772 µm²/hr, E_B = 1.23 eV;
  ///     (B/A)0 = 6.23e6 µm/hr on (111), E_BA = 2.00 eV.
  ///   Wet, pyrogenic H2O at 640 Torr (Deal 1978, Table II, 900-1100 °C):
  ///     B0 = 386 µm²/hr, 0.78 eV; (B/A)0 = 1.63e8 µm/hr on (111), 2.05 eV.
  /// B does not depend on the orientation.  B/A(100) = B/A(111) / 1.68 (Deal
  /// 1978, Ho et al. 1983) and B/A(110) = 1.45 B/A(100), the ratio of Kao et
  /// al. (1987), Eq. (2), fitted to wet oxides on (110) and (100) trench
  /// sidewalls and used for dry oxidation as well.
  static DealGroveRates dealGroveRates(double temperatureCelsius, bool wet,
                                       Orientation orientation,
                                       double pressure = 1.) {
    struct Law {
      double B0, EB, BoA0, EBoA; // µm²/hr, eV, µm/hr, eV
    };
    static constexpr Law dry[3] = {
        {772., 1.23, 3.71e6, 2.00},  // (100), PolySi
        {772., 1.23, 5.38e6, 2.00},  // (110), 3.71e6 × 1.45
        {772., 1.23, 6.23e6, 2.00}}; // (111)
    static constexpr Law steam[3] = {
        {386., 0.78, 9.70e7, 2.05},  // (100), PolySi
        {386., 0.78, 1.41e8, 2.05},  // (110), 9.70e7 × 1.45
        {386., 0.78, 1.63e8, 2.05}}; // (111)
    const int i = orientation == Orientation::Si110   ? 1
                  : orientation == Orientation::Si111 ? 2
                                                      : 0;
    const Law &law = wet ? steam[i] : dry[i];
    const double T = temperatureCelsius + 273.15;
    return {pressure * law.B0 * std::exp(-law.EB / (boltzmannEV * T)),
            pressure * law.BoA0 * std::exp(-law.EBoA / (boltzmannEV * T))};
  }

  /// B/A of the faces perpendicular to the wafer normal divided by the B/A of
  /// the wafer surface, for OxidationParameters::reactionRateRatio111 with
  /// crystalAxis along the wafer normal, from the (100):(110):(111) =
  /// 1 : 1.45 : 1.68 ladder of dealGroveRates.  The perpendicular faces of a
  /// (100) wafer are (110)-like, those of (110) and (111) wafers (100)-like;
  /// PolySi is isotropic.
  static double orientationRatio(Orientation orientation) {
    switch (orientation) {
    case Orientation::Si100:
      return 1.45;
    case Orientation::Si110:
      return 1. / 1.45;
    case Orientation::Si111:
      return 1. / 1.68;
    default: // PolySi
      return 1.;
    }
  }

  /// Parameters of the oxidant diffusion for the rate constants B and B/A at
  /// temperatureCelsius, in the normalized units of OxidationDiffusion
  /// (C* = N = 1, so B = 2D): D = B/2, k_s = B/A, the gas transfer
  /// coefficient gasTransferCoefficient and the volume ratio
  /// oxideVolumeRatio.  The stress laws, the thin-regime term and the
  /// orientation ratio keep their struct defaults.
  static OxidationParameters dealGroveParameters(const DealGroveRates &rates,
                                                 double temperatureCelsius) {
    OxidationParameters params;
    params.diffusionCoefficient = rates.B / 2.; // µm²/hr, B/2 = D_eff
    params.reactionRate = rates.BoA;            // µm/hr, B/A = k_s
    params.transferCoefficient = gasTransferCoefficient; // µm/hr
    params.equilibriumConcentration = 1.;
    params.oxidantMoleculeDensity = 1.;
    params.expansionCoefficient = oxideVolumeRatio;
    params.temperature = temperatureCelsius + 273.15; // K
    return params;
  }

  /// Wet oxidation at 1000 °C on (100): the rates of dealGroveRates
  /// (B/2 = D_eff = 0.1577 µm²/hr, B/A = k_s = 0.7444 µm/hr) through
  /// dealGroveParameters and the stress laws of kaoStressLaws (wet).
  static OxidationParameters wet1000CDealGrove100() {
    auto params = dealGroveParameters(
        dealGroveRates(1000., true, Orientation::Si100), 1000.);
    kaoStressLaws(params, true);
    return params;
  }

  /// Stress laws of the oxidation model: the interface normal stress retards
  /// the reaction with V_k = 10 Å³, and the pressure retards the oxidant
  /// diffusivity, under compression only, with V_D = 42 Å³ in wet and
  /// 25.5 Å³ in dry oxidation.  Fitted together with the viscosity law of
  /// oxideViscosity to all 101 points of the oxidized Si cylinders of Kao et
  /// al. (1987), wet 800-1200 °C and dry 900-1200 °C, with the oxide of
  /// oxideMechanics: a 1-D radial model of these laws plus, per point, its
  /// offset to 2-D runs of the full model.
  /// Sets these three fields of params only.
  static void kaoStressLaws(OxidationParameters &params, bool wet) {
    params.reactionActivationVolume = 1e-29;                     // m³
    params.diffusionActivationVolume = wet ? 4.2e-29 : 2.55e-29; // m³
    params.diffusionCompressionOnly = true;
  }

  /// Thin-regime growth-rate enhancement in dry O2 on lightly doped Si
  /// (Massoud, Plummer and Irene 1985, 800-1000 °C): Table I gives C in Å/min
  /// and the text the lengths in Å.
  ///   C2 = C2_0 exp(-E_C2/kT), L2 independent of T: 69 / 78 / 60 Å for
  ///     (100) / (111) / (110);
  ///   C1 = C1_0 exp(-E_C1/kT), separate fits above and below 900 °C; L1
  ///     rises from 7.7 Å (800 °C) to 12.4 Å (1000 °C) for (100), 10.9 to
  ///     17.1 Å for (111), 14.7 Å for (110) (linear in T here, held outside
  ///     the range).
  /// Sets thinRegimeRatio1/2 = C_i / linearRate and thinRegimeLength1/2 of
  /// params, with linearRate the B/A in µm/hr at 1 atm, so the excess scales
  /// with B/A, i.e. with the oxygen pressure (Eq. [11]: the rates at 0.1 and
  /// 0.01 atm are the 1 atm rates divided by a constant).  PolySi takes the
  /// (100) values.  For linearRate <= 0, params is left unchanged.
  static void massoudThinRegime(OxidationParameters &params,
                                double temperatureCelsius,
                                Orientation orientation, double linearRate) {
    struct Row {
      double c2, e2, l2, c1High, e1High, c1Low, e1Low, l1At800, l1At1000;
    };
    Row row;
    switch (orientation) {
    case Orientation::Si111:
      row = {5.87e10, 2.32, 78., 4.87e12, 2.80, 4.33, 0.00, 10.9, 17.1};
      break;
    case Orientation::Si110:
      row = {5.37e8, 1.80, 60., 3.21e14, 3.03, 3.22e9, 1.87, 14.7, 14.7};
      break;
    default: // Si100, PolySi
      row = {6.57e10, 2.37, 69., 3.04e10, 2.24, 8.49, 0.00, 7.7, 12.4};
      break;
    }
    const double kT = boltzmannEV * (temperatureCelsius + 273.15);
    const double perMinToPerHr = 1e-4 * 60.; // Å/min -> µm/hr
    const double c2 = row.c2 * std::exp(-row.e2 / kT) * perMinToPerHr;
    const bool high = temperatureCelsius > 900.;
    const double c1 = (high ? row.c1High * std::exp(-row.e1High / kT)
                            : row.c1Low * std::exp(-row.e1Low / kT)) *
                      perMinToPerHr;
    const double f = std::clamp((temperatureCelsius - 800.) / 200., 0., 1.);
    if (linearRate <= 0.)
      return;
    params.thinRegimeRatio1 = c1 / linearRate;
    params.thinRegimeLength1 =
        (row.l1At800 + f * (row.l1At1000 - row.l1At800)) * 1e-4;
    params.thinRegimeRatio2 = c2 / linearRate;
    params.thinRegimeLength2 = row.l2 * 1e-4;
  }

  /// Low-stress viscosity of thermal SiO2 in Pa·hr:
  /// η(T) = η_ref × exp(E_a/k_B × (1/T − 1/T_ref)), T_ref = 1000 °C,
  ///   wet: η_ref = 1.1e10 Pa·hr, E_a = 4.66 eV
  ///   dry: η_ref = 3.0e13 Pa·hr, E_a = 6.73 eV.
  /// Fitted together with the stress laws of kaoStressLaws to the cylinders of
  /// Kao et al., IEEE TED 34, 1008 (1987) (wet Figs. 7 and 8, 800-1200 °C,
  /// dry Fig. 10, 900-1200 °C), with the Maxwell oxide of oxideMechanics.
  /// The dry cylinders bound the dry viscosity below 1100 °C only from
  /// below, and the dry law is the lowest one within one standard deviation
  /// of the best fit.
  /// Senez et al., IEEE TED 43, 720 (1996), Table II, calibrated on Kao's wet
  /// cylinders with their own model, give 2.5e11 / 1.7e11 / 5.6e9 / 1.1e9
  /// Pa·hr at 800 / 900 / 1000 / 1100 °C.
  static double oxideViscosity(double temperatureCelsius, bool wet) {
    const double etaRef = wet ? 1.1e10 : 3.0e13;  // Pa·hr
    const double etaEa = wet ? 4.66 : 6.73;       // eV
    static constexpr double etaTref = 1273.15;    // K
    const double T = temperatureCelsius + 273.15; // K
    return etaRef * std::exp(etaEa / boltzmannEV * (1. / T - 1. / etaTref));
  }

  /// Thermal SiO2 viscoelastic mechanics at temperatureCelsius: the
  /// viscosity of oxideViscosity for the oxidant, shear modulus 3×10¹⁰ Pa at
  /// all temperatures, the Eyring shear activation volume 300 Å³, and the
  /// conversion zone of OxidationDeformationParameters (1 nm).  Pass the
  /// advection time step so the viscoelastic relaxation is consistent.
  static OxidationDeformationParameters
  oxideMechanics(double temperatureCelsius, bool wet, double timeStep) {
    OxidationDeformationParameters params;
    params.viscosity = oxideViscosity(temperatureCelsius, wet); // Pa·hr
    params.shearModulus = 3.e10;                                // Pa
    params.shearActivationVolume = 3.e-28;                      // m^3 (300 A^3)
    params.stressTimeStep = timeStep;
    return params;
  }

  /// Thermal SiO2 mechanics for wet oxidation at 1000 °C, oxideMechanics
  /// (viscosity 1.1×10¹⁰ Pa·hr).
  static OxidationDeformationParameters oxideMechanics1000C(double timeStep) {
    return oxideMechanics(1000., true, timeStep);
  }

  /// LPCVD Si3N4 mask: E = 270 GPa, nu = 0.27, and Maxwell creep with an
  /// Eyring viscosity from Senez et al. (1996), Table II: eta_N = 6e16 /
  /// 3e16 / 5e15 / 1e15 P and V_N = 120 / 130 / 170 / 350 A^3 at 800 /
  /// 900 / 1000 / 1100 °C (relaxation ~1 h at 1000 °C, critical shear
  /// 2kT/V_N 0.21 GPa).  Between the points log(eta_N) is linear in 1/T and
  /// V_N linear in T; outside, eta_N follows the end segment's trend and V_N
  /// keeps the end value (the table covers 800-1100 °C).
  static OxidationMaskParameters siliconNitrideMask(double temperatureCelsius) {
    static constexpr double table[4][3] = {
        // °C, eta_N (Pa hr = P / 10 / 3600), V_N (m^3)
        {800., 6.0e16 / 36000., 120e-30},
        {900., 3.0e16 / 36000., 130e-30},
        {1000., 5.0e15 / 36000., 170e-30},
        {1100., 1.0e15 / 36000., 350e-30}};
    const double inverse = 1. / (temperatureCelsius + 273.15);
    int k = 0; // segment [k, k + 1]
    while (k < 2 && temperatureCelsius > table[k + 1][0])
      ++k;
    const double i0 = 1. / (table[k][0] + 273.15);
    const double i1 = 1. / (table[k + 1][0] + 273.15);
    const double w = (inverse - i0) / (i1 - i0);
    const double wT = std::clamp((temperatureCelsius - table[k][0]) /
                                     (table[k + 1][0] - table[k][0]),
                                 0., 1.);
    OxidationMaskParameters params;
    params.youngModulus = 270e9; // Pa
    params.poissonRatio = 0.27;
    params.viscosity = std::exp((1. - w) * std::log(table[k][1]) +
                                w * std::log(table[k + 1][1]));
    params.shearActivationVolume =
        (1. - wT) * table[k][2] + wT * table[k + 1][2];
    return params;
  }
  static OxidationMaskParameters siliconNitrideMask1000C() {
    return siliconNitrideMask(1000.);
  }
};

} // namespace viennals
