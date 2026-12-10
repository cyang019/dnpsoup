// Magic-angle spinning (MAS) and build-up paths of DnpRunner, checked against
// properties that hold whatever the spin system:
// - without irradiation the system stays at its dynamic equilibrium;
// - ignoring all power is the same as not irradiating;
// - spinning cannot change a system with only isotropic interactions;
// - a build-up ends where a single intensity calculation ends.
#include "dnpsoup.h"
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {
    using SpinSys = dnpsoup::SpinSys;
    using SpinType = dnpsoup::SpinType;

    const auto magnet = dnpsoup::Magnet(9.36932070693522);
    const auto gyrotron = dnpsoup::Gyrotron(263.0e9);
    const auto static_probe = dnpsoup::Probe(0.0, 100.0);
    const auto mas_probe = dnpsoup::Probe(50.0e3, 100.0);  // 20 us rotor period
    const auto crystal = dnpsoup::Euler<>(0.3, 0.7, 1.1);
    const double increment = 250.0 / gyrotron.em_frequency;

    // One electron with an isotropic g tensor: nothing to average by spinning.
    SpinSys isotropicElectron(){
      auto spins = SpinSys();
      spins.addSpin(1, SpinType::e, 0.0, 0.0, 0.0);
      spins.irradiateOn(SpinType::e);
      spins.acquireOn(SpinType::e);
      spins.setShielding(dnpsoup::SpinId(1), 2.0023, 2.0023, 2.0023,
          dnpsoup::Euler<>(0.0, 0.0, 0.0));
      spins.setT1(dnpsoup::SpinId(1), 1.0e-3);
      spins.setT2(dnpsoup::SpinId(1), 2.0e-6);
      return spins;
    }

    // An electron with an anisotropic g tensor coupled to a proton.
    SpinSys electronProton(){
      auto spins = SpinSys();
      spins.addSpin(1, SpinType::e, 0.0, 0.0, 0.0);
      spins.addSpin(2, SpinType::H, 0.7, 0.7, 1.0);
      spins.irradiateOn(SpinType::e);
      spins.acquireOn(SpinType::H);
      spins.setShielding(dnpsoup::SpinId(1), 2.00263, 2.00259, 2.00234,
          dnpsoup::Euler<>(0.0, 0.0, 0.0));
      spins.setT1(dnpsoup::SpinId(1), 1.0e-3);
      spins.setT2(dnpsoup::SpinId(1), 2.0e-6);
      spins.setT1(dnpsoup::SpinId(2), 1.0);
      spins.setT2(dnpsoup::SpinId(2), 4.0e-3);
      return spins;
    }

    // Continuous irradiation of the electrons for `count` increments.
    // Pass the PulseSequence itself: a std::string converts to
    // PulseSequence(name), an empty sequence with that name.
    dnpsoup::PulseSequence cw(double amplitude, std::uint64_t count){
      dnpsoup::PulseSequence p;
      p.setIncrement(increment);
      dnpsoup::pulseseq::Component c;
      c.insert({SpinType::e, dnpsoup::pulseseq::EMRadiation(amplitude, 0.0, 0.0)});
      p.set("emr", c);
      p.set("cw", std::make_unique<dnpsoup::pulseseq::Pulse>(count, "emr"));
      p.set(std::vector<std::string>{"cw"});
      return p;
    }

    // `loops` repeats of a pulse followed by a delay: the same irradiation
    // recurs, so cached propagators are reused.
    dnpsoup::PulseSequence pulseDelayLoop(std::uint64_t loops){
      dnpsoup::PulseSequence p;
      p.setIncrement(increment);
      dnpsoup::pulseseq::Component c;
      c.insert({SpinType::e, dnpsoup::pulseseq::EMRadiation(1.0e6, 0.0, 0.0)});
      p.set("emr", c);
      p.set("pulse", std::make_unique<dnpsoup::pulseseq::Pulse>(300, "emr"));
      p.set("delay", std::make_unique<dnpsoup::pulseseq::Delay>(200));
      p.set("loop", std::make_unique<dnpsoup::pulseseq::Section>(
            loops, std::vector<std::string>{"pulse", "delay"}));
      p.set(std::vector<std::string>{"loop"});
      return p;
    }

    void expectClose(double expected, double actual, const char *what){
      EXPECT_NEAR(expected, actual, 1.0e-9 * std::abs(expected)) << what;
    }

    double equilibrium(const dnpsoup::Probe &probe, const SpinSys &spins, SpinType acq){
      return dnpsoup::DnpRunner::calcIntensity(
          magnet, gyrotron, probe, spins, dnpsoup::PulseSequence(increment), acq, crystal);
    }

    TEST(TestMas, SequenceIsNotEmpty){
      // Guards the helper: an empty sequence would make every check below trivial.
      EXPECT_EQ(cw(1.0e6, 100).size(), 1u);
    }

    TEST(TestMas, NoIrradiationKeepsEquilibrium){
      const auto spins = electronProton();
      for(const auto &probe : {static_probe, mas_probe}){
        const double eq = equilibrium(probe, spins, SpinType::H);
        ASSERT_TRUE(std::isfinite(eq));
        expectClose(eq, dnpsoup::DnpRunner::calcIntensity(
              magnet, gyrotron, probe, spins, cw(0.0, 20000), SpinType::H, crystal),
            "intensity after a sequence without power");
        const auto curve = dnpsoup::DnpRunner::calcBuildUp(
            magnet, gyrotron, probe, spins, cw(0.0, 20000), SpinType::H, crystal, false, 10);
        ASSERT_GT(curve.size(), 2u);
        for(const auto &point : curve){
          expectClose(eq, point.second, "build-up point without power");
        }
      }
    }

    TEST(TestMas, IgnoringPowerMatchesNoIrradiation){
      const auto spins = isotropicElectron();
      for(const auto &probe : {static_probe, mas_probe}){
        const double off = dnpsoup::DnpRunner::calcIntensity(
            magnet, gyrotron, probe, spins, cw(0.0, 20000), SpinType::e, crystal);
        const double ignored = dnpsoup::DnpRunner::calcIntensity(
            magnet, gyrotron, probe, spins, cw(1.0e6, 20000), SpinType::e, crystal, true);
        expectClose(off, ignored, "intensity with power ignored");

        const auto curve_off = dnpsoup::DnpRunner::calcBuildUp(
            magnet, gyrotron, probe, spins, cw(0.0, 4000), SpinType::e, crystal, false, 7);
        const auto curve_ignored = dnpsoup::DnpRunner::calcBuildUp(
            magnet, gyrotron, probe, spins, cw(1.0e6, 4000), SpinType::e, crystal, true, 7);
        ASSERT_EQ(curve_off.size(), curve_ignored.size());
        for(std::size_t i = 0; i < curve_off.size(); ++i){
          EXPECT_DOUBLE_EQ(curve_off[i].first, curve_ignored[i].first);
          expectClose(curve_off[i].second, curve_ignored[i].second, "build-up with power ignored");
        }
      }
    }

    TEST(TestMas, SpinningLeavesIsotropicSystemUnchanged){
      const auto spins = isotropicElectron();
      const auto seq = cw(1.0e6, 20000);
      const double eq = equilibrium(static_probe, spins, SpinType::e);
      const double still = dnpsoup::DnpRunner::calcIntensity(
          magnet, gyrotron, static_probe, spins, seq, SpinType::e, crystal);
      const double spinning = dnpsoup::DnpRunner::calcIntensity(
          magnet, gyrotron, mas_probe, spins, seq, SpinType::e, crystal);
      // The irradiation must do something, or the comparison proves nothing.
      EXPECT_GT(std::abs(still - eq), 1.0e-4 * std::abs(eq));
      expectClose(still, spinning, "spinning vs static intensity");
    }

    TEST(TestMas, BuildUpEndsAtIntensity){
      const std::vector<std::pair<SpinSys, SpinType>> systems = {
        {isotropicElectron(), SpinType::e},
        {electronProton(), SpinType::H}};
      for(const auto &[spins, acq] : systems){
        for(const auto &probe : {static_probe, mas_probe}){
          const auto seq = cw(1.0e6, 2000);
          const double eq = equilibrium(probe, spins, acq);
          const auto curve = dnpsoup::DnpRunner::calcBuildUp(
              magnet, gyrotron, probe, spins, seq, acq, crystal, false, 1);
          ASSERT_GE(curve.size(), 2u);
          EXPECT_DOUBLE_EQ(curve.front().first, 0.0);
          expectClose(eq, curve.front().second, "first build-up point");
          EXPECT_NEAR(curve.back().first, 2000 * increment, 1.0e-6 * increment);
          expectClose(dnpsoup::DnpRunner::calcIntensity(
                magnet, gyrotron, probe, spins, seq, acq, crystal),
              curve.back().second, "last build-up point vs intensity");
        }
      }
    }

    TEST(TestMas, RepeatedSectionBuildUpEndsAtIntensity){
      const auto spins = electronProton();
      for(const auto &probe : {static_probe, mas_probe}){
        const auto seq = pulseDelayLoop(6);
        const double eq = equilibrium(probe, spins, SpinType::H);
        const double intensity = dnpsoup::DnpRunner::calcIntensity(
            magnet, gyrotron, probe, spins, seq, SpinType::H, crystal);
        ASSERT_TRUE(std::isfinite(intensity));
        const auto curve = dnpsoup::DnpRunner::calcBuildUp(
            magnet, gyrotron, probe, spins, seq, SpinType::H, crystal, false, 1);
        ASSERT_GE(curve.size(), 2u);
        expectClose(eq, curve.front().second, "first build-up point");
        EXPECT_NEAR(curve.back().first, 6 * 500 * increment, 1.0e-6 * increment);
        expectClose(intensity, curve.back().second, "last build-up point vs intensity");
      }
    }

    // Isotropic spins with no couplings, so spinning changes nothing. Four
    // of them make a Hilbert space of 16, where the MAS intensity combines
    // its stored terms in chunks of 32 instead of 128.
    SpinSys uncoupledIsotropicSpins(int count){
      auto spins = SpinSys();
      const SpinType types[] = {SpinType::e, SpinType::H, SpinType::e, SpinType::H};
      for(int i = 0; i < count; ++i){
        const auto id = dnpsoup::SpinId(i + 1);
        spins.addSpin(i + 1, types[i], 0.0, 0.0, 3.0 * i, false);
        if(types[i] == SpinType::e){
          spins.setShielding(id, 2.0023, 2.0023, 2.0023, dnpsoup::Euler<>(0.0, 0.0, 0.0));
          spins.setT1(id, 1.0e-3);
          spins.setT2(id, 2.0e-6);
        } else {
          spins.setCsa(id, 0.0, 0.0, 0.0, dnpsoup::Euler<>(0.0, 0.0, 0.0));
          spins.setT1(id, 1.0);
          spins.setT2(id, 4.0e-3);
        }
      }
      spins.irradiateOn(SpinType::e);
      spins.acquireOn(SpinType::e);
      return spins;
    }

    TEST(TestMas, SpinningOverSeveralRotorPeriodsLeavesIsotropicSpinsUnchanged){
      // 1.5 rotor periods: the MAS intensity combines one whole period and
      // a remainder, which shorter sequences never reach.
      const auto rotor = static_cast<std::uint64_t>(
          std::round(1.0 / (mas_probe.mas_frequency * increment)));
      const auto seq = cw(1.0e6, 3 * rotor / 2);
      for(int count : {1, 4}){
        SCOPED_TRACE(count);
        const auto spins = uncoupledIsotropicSpins(count);
        const double eq = equilibrium(static_probe, spins, SpinType::e);
        const double still = dnpsoup::DnpRunner::calcIntensity(
            magnet, gyrotron, static_probe, spins, seq, SpinType::e, crystal);
        const double spinning = dnpsoup::DnpRunner::calcIntensity(
            magnet, gyrotron, mas_probe, spins, seq, SpinType::e, crystal);
        EXPECT_GT(std::abs(still - eq), 1.0e-4 * std::abs(eq));
        expectClose(still, spinning, "spinning vs static intensity");
      }
    }

    TEST(TestMas, BuildUpRejectsZeroSamplingStep){
      EXPECT_THROW(dnpsoup::DnpRunner::calcBuildUp(
            magnet, gyrotron, static_probe, isotropicElectron(), cw(1.0e6, 10),
            SpinType::e, crystal, false, 0),
          dnpsoup::InputError);
    }

    TEST(TestSpinType, NamesRoundTrip){
      for(auto t : {SpinType::e, SpinType::H, SpinType::D, SpinType::C13,
                    SpinType::N14, SpinType::N15, SpinType::O17, SpinType::BulkH}){
        const auto name = dnpsoup::toString(t);
        EXPECT_TRUE(dnpsoup::isSpinTypeStr(name)) << name;
        EXPECT_EQ(dnpsoup::toSpinType(name), t) << name;
      }
      EXPECT_EQ(dnpsoup::toString(SpinType::Null), "Null");
      EXPECT_EQ(dnpsoup::toSpinType("h1"), SpinType::H);
      EXPECT_EQ(dnpsoup::toSpinType("HBulk"), SpinType::BulkH);
      for(const char *name : {"D", "D1", "d", "d1"}){
        EXPECT_TRUE(dnpsoup::isSpinTypeStr(name)) << name;
        EXPECT_EQ(dnpsoup::toSpinType(name), SpinType::D) << name;
      }
      EXPECT_FALSE(dnpsoup::isSpinTypeStr("X"));
      EXPECT_EQ(dnpsoup::toSpinType("X"), SpinType::Null);
    }

    TEST(TestSpinType, GyromagneticRatiosAndDimensions){
      // The electron's entry is -mu_B/h; its g factor comes from the shielding
      // (g) tensor. With the free-electron g, gamma_e / gamma_H is about -658.2.
      const double ratio = 2.0023193 * dnpsoup::getGyromagneticRatio(SpinType::e)
        / dnpsoup::getGyromagneticRatio(SpinType::H);
      EXPECT_NEAR(ratio, -658.2, 0.5);
      EXPECT_EQ(dnpsoup::getGyromagneticRatio(SpinType::BulkH),
                dnpsoup::getGyromagneticRatio(SpinType::H));
      EXPECT_EQ(dnpsoup::getGyromagneticRatio(SpinType::Null), 0.0);
      for(auto t : {SpinType::D, SpinType::C13, SpinType::N14, SpinType::N15, SpinType::O17}){
        EXPECT_NE(dnpsoup::getGyromagneticRatio(t), 0.0) << dnpsoup::toString(t);
      }
      // 2I + 1 for spin-1/2 and spin-1 nuclei
      for(auto t : {SpinType::e, SpinType::H, SpinType::BulkH, SpinType::C13, SpinType::N15}){
        EXPECT_EQ(dnpsoup::getMatrixDimension(t), 2u) << dnpsoup::toString(t);
      }
      EXPECT_EQ(dnpsoup::getMatrixDimension(SpinType::D), 3u);
      EXPECT_EQ(dnpsoup::getMatrixDimension(SpinType::N14), 3u);
      EXPECT_EQ(dnpsoup::getMatrixDimension(SpinType::O17), 6u);  // I = 5/2
    }

    TEST(TestSpinType, O17OperatorsAreSpinFiveHalves){
      const auto n = dnpsoup::getMatrixDimension(SpinType::O17);
      const auto iz = dnpsoup::spin<dnpsoup::OperatorType::Z>(n);
      const auto ix = dnpsoup::spin<dnpsoup::OperatorType::X>(n);
      const auto iy = dnpsoup::spin<dnpsoup::OperatorType::Y>(n);
      // Iz runs over m = 5/2 ... -5/2
      for(std::size_t i = 0; i < n; ++i){
        EXPECT_NEAR(iz(i, i).real(), 2.5 - static_cast<double>(i), 1.0e-12);
      }
      // I^2 = I(I+1) = 35/4 on every state
      const auto i2 = ix * ix + iy * iy + iz * iz;
      for(std::size_t r = 0; r < n; ++r){
        for(std::size_t c = 0; c < n; ++c){
          EXPECT_NEAR(std::abs(i2(r, c)), r == c ? 8.75 : 0.0, 1.0e-12) << r << "," << c;
        }
      }
    }
} // namespace
