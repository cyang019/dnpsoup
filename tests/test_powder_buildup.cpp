// Powder build-ups (the PowderBuildUp and PowderBuildUpEnhancement tasks),
// checked against the single-crystal and powder intensity paths:
// - one orientation is just that crystal's build-up;
// - a powder build-up starts at the powder equilibrium and ends at the
//   powder intensity, with the same orientation weighting;
// - the number of cores does not change the result;
// - the enhancement is the build-up divided by its reference.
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
    using Curve = std::vector<std::pair<double, double>>;
    namespace Runner = dnpsoup::DnpRunner;

    const auto magnet = dnpsoup::Magnet(9.36932070693522);
    const auto gyrotron = dnpsoup::Gyrotron(263.0e9);
    const auto static_probe = dnpsoup::Probe(0.0, 100.0);
    const auto mas_probe = dnpsoup::Probe(50.0e3, 100.0);  // 20 us rotor period
    const double increment = 250.0 / gyrotron.em_frequency;

    // Three orientations with different beta, so sin(beta) weighting matters.
    const std::vector<dnpsoup::Euler<>> powder = {
      dnpsoup::Euler<>(0.0, 0.4, 0.0),
      dnpsoup::Euler<>(1.1, 1.2, 0.3),
      dnpsoup::Euler<>(2.5, 2.3, 1.7),
    };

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
    dnpsoup::PulseSequence cw(std::uint64_t count){
      dnpsoup::PulseSequence p;
      p.setIncrement(increment);
      dnpsoup::pulseseq::Component c;
      c.insert({SpinType::e, dnpsoup::pulseseq::EMRadiation(2.0e6, 0.0, 0.0)});
      p.set("emr", c);
      p.set("cw", std::make_unique<dnpsoup::pulseseq::Pulse>(count, "emr"));
      p.set(std::vector<std::string>{"cw"});
      return p;
    }

    // Relative: 1H intensities here are of order 1e-5.
    void expectClose(double expected, double actual){
      EXPECT_NEAR(expected, actual, 1.0e-9 * std::abs(expected) + 1.0e-300);
    }

    void expectSameCurve(const Curve &expected, const Curve &actual){
      ASSERT_EQ(expected.size(), actual.size());
      for(std::size_t i = 0; i < expected.size(); ++i){
        EXPECT_DOUBLE_EQ(expected[i].first, actual[i].first) << "point " << i;
        expectClose(expected[i].second, actual[i].second);
      }
    }
} // namespace

TEST(TestPowderBuildUp, SingleOrientationIsThatCrystal)
{
  const auto spins = electronProton();
  const auto seq = cw(2000);
  const auto crystal = Runner::calcBuildUp(magnet, gyrotron, static_probe,
      spins, seq, SpinType::H, powder[1], false, 100);
  const auto single = Runner::calcPowderBuildUp(magnet, gyrotron, static_probe,
      spins, seq, SpinType::H, {powder[1]}, 1, false, false, 100);
  expectSameCurve(crystal, single);
}

TEST(TestPowderBuildUp, StartsAtEquilibriumAndEndsAtPowderIntensity)
{
  const auto spins = electronProton();
  const auto seq = cw(2000);
  for(const bool simple_averaging : {false, true}){
    SCOPED_TRACE(simple_averaging ? "simple averaging" : "sin(beta) weighting");
    const auto curve = Runner::calcPowderBuildUp(magnet, gyrotron, static_probe,
        spins, seq, SpinType::H, powder, 1, false, simple_averaging, 100);
    ASSERT_FALSE(curve.empty());
    EXPECT_EQ(0.0, curve.front().first);
    EXPECT_GT(std::abs(curve.front().second), 1.0e-8);  // a real thermal 1H signal
    EXPECT_NE(curve.front().second, curve.back().second);  // the irradiation acts
    expectClose(Runner::calcPowderIntensity(magnet, gyrotron, static_probe,
          spins, dnpsoup::PulseSequence(), SpinType::H, powder, 1,
          false, simple_averaging),
        curve.front().second);
    expectClose(Runner::calcPowderIntensity(magnet, gyrotron, static_probe,
          spins, seq, SpinType::H, powder, 1, false, simple_averaging),
        curve.back().second);
  }
}

TEST(TestPowderBuildUp, CoreCountDoesNotChangeTheResult)
{
  const auto spins = electronProton();
  const auto seq = cw(2000);
  for(const bool simple_averaging : {false, true}){
    SCOPED_TRACE(simple_averaging ? "simple averaging" : "sin(beta) weighting");
    const auto one = Runner::calcPowderBuildUp(magnet, gyrotron, static_probe,
        spins, seq, SpinType::H, powder, 1, false, simple_averaging, 100);
    const auto three = Runner::calcPowderBuildUp(magnet, gyrotron, static_probe,
        spins, seq, SpinType::H, powder, 3, false, simple_averaging, 100);
    expectSameCurve(one, three);
  }
}

TEST(TestPowderBuildUp, StaticEnhancementIsBuildUpOverEquilibrium)
{
  const auto spins = electronProton();
  const auto seq = cw(2000);
  // Several orientations divide by the powder equilibrium; one orientation
  // takes a separate branch that divides by that crystal's equilibrium.
  for(const auto &eulers : {powder, std::vector<dnpsoup::Euler<>>{powder[2]}}){
    SCOPED_TRACE(std::to_string(eulers.size()) + " orientation(s)");
    const auto curve = Runner::calcPowderBuildUp(magnet, gyrotron, static_probe,
        spins, seq, SpinType::H, eulers, 2, false, false, 100);
    const double reference = eulers.size() == 1
      ? Runner::calcIntensity(magnet, gyrotron, static_probe, spins,
          dnpsoup::PulseSequence(), SpinType::H, eulers[0])
      : Runner::calcPowderIntensity(magnet, gyrotron, static_probe, spins,
          dnpsoup::PulseSequence(), SpinType::H, eulers, 1);
    const auto enhancement = Runner::calcPowderBuildUpEnhancement(magnet,
        gyrotron, static_probe, spins, seq, SpinType::H, eulers, 2, false, 100);
    ASSERT_EQ(curve.size(), enhancement.size());
    for(std::size_t i = 0; i < curve.size(); ++i){
      EXPECT_DOUBLE_EQ(curve[i].first, enhancement[i].first);
      expectClose(curve[i].second / reference, enhancement[i].second);
    }
    expectClose(1.0, enhancement.front().second);
  }
}

TEST(TestPowderBuildUp, SpinningEnhancementIsPointByPointOverNoPower)
{
  const auto spins = electronProton();
  const auto seq = cw(4200);  // 20 MAS steps of 1/100 rotor period
  const std::vector<dnpsoup::Euler<>> eulers = {powder[0], powder[1]};
  const auto on = Runner::calcPowderBuildUp(magnet, gyrotron, mas_probe,
      spins, seq, SpinType::H, eulers, 1, false, false, 5);
  const auto off = Runner::calcPowderBuildUp(magnet, gyrotron, mas_probe,
      spins, seq, SpinType::H, eulers, 1, true, false, 5);
  const auto enhancement = Runner::calcPowderBuildUpEnhancement(magnet,
      gyrotron, mas_probe, spins, seq, SpinType::H, eulers, 1, false, 5);
  ASSERT_EQ(on.size(), enhancement.size());
  ASSERT_EQ(off.size(), enhancement.size());
  for(std::size_t i = 0; i < on.size(); ++i){
    EXPECT_DOUBLE_EQ(on[i].first, enhancement[i].first);
    expectClose(on[i].second / off[i].second, enhancement[i].second);
  }
  expectClose(1.0, enhancement.front().second);
}
