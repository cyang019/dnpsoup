// Build-up sampling: within each component of the pulse sequence, every n-th
// evolution step is recorded (steps n, 2n, ...), the count restarts with the
// next component, and a partial last step of a component is always recorded.
// A step is one increment without MAS and 1/100 of a rotor period with MAS.
#include "dnpsoup.h"
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <string>
#include <utility>
#include <vector>

namespace {
    using SpinType = dnpsoup::SpinType;

    const auto magnet = dnpsoup::Magnet(9.36932070693522);
    const auto gyrotron = dnpsoup::Gyrotron(263.0e9);
    const auto static_probe = dnpsoup::Probe(0.0, 100.0);
    const auto mas_probe = dnpsoup::Probe(50.0e3, 100.0);  // 20 us rotor period
    const auto crystal = dnpsoup::Euler<>(0.3, 0.7, 1.1);
    const double increment = 250.0 / gyrotron.em_frequency;

    dnpsoup::SpinSys electron(){
      auto spins = dnpsoup::SpinSys();
      spins.addSpin(1, SpinType::e, 0.0, 0.0, 0.0);
      spins.irradiateOn(SpinType::e);
      spins.acquireOn(SpinType::e);
      spins.setShielding(dnpsoup::SpinId(1), 2.0023, 2.0023, 2.0023,
          dnpsoup::Euler<>(0.0, 0.0, 0.0));
      spins.setT1(dnpsoup::SpinId(1), 1.0e-3);
      spins.setT2(dnpsoup::SpinId(1), 2.0e-6);
      return spins;
    }

    dnpsoup::PulseSequence sequence(){
      dnpsoup::PulseSequence p;
      p.setIncrement(increment);
      dnpsoup::pulseseq::Component c;
      c.insert({SpinType::e, dnpsoup::pulseseq::EMRadiation(1.0e6, 0.0, 0.0)});
      p.set("emr", c);
      return p;
    }

    // One component: `count` increments of continuous irradiation.
    dnpsoup::PulseSequence cw(std::uint64_t count){
      auto p = sequence();
      p.set("cw", std::make_unique<dnpsoup::pulseseq::Pulse>(count, "emr"));
      p.set(std::vector<std::string>{"cw"});
      return p;
    }

    // `loops` x (300-increment pulse, 200-increment delay): four components for two loops.
    dnpsoup::PulseSequence pulseDelayLoop(std::uint64_t loops){
      auto p = sequence();
      p.set("pulse", std::make_unique<dnpsoup::pulseseq::Pulse>(300, "emr"));
      p.set("delay", std::make_unique<dnpsoup::pulseseq::Delay>(200));
      p.set("loop", std::make_unique<dnpsoup::pulseseq::Section>(
            loops, std::vector<std::string>{"pulse", "delay"}));
      p.set(std::vector<std::string>{"loop"});
      return p;
    }

    // Times (in increments) expected for components of the given lengths.
    std::vector<double> expectedTimes(const std::vector<std::uint64_t> &components,
        std::uint64_t step, std::size_t n){
      std::vector<double> times = {0.0};
      std::uint64_t start = 0;
      for(auto length : components){
        const std::uint64_t full = length / step;
        for(std::uint64_t k = n; k <= full; k += n){
          times.push_back(static_cast<double>(start + k * step));
        }
        if(length % step != 0){
          times.push_back(static_cast<double>(start + length));
        }
        start += length;
      }
      return times;
    }

    void expectTimes(const std::vector<std::pair<double, double>> &curve,
        const std::vector<double> &expected, const std::string &what){
      ASSERT_EQ(curve.size(), expected.size()) << what;
      for(std::size_t i = 0; i < curve.size(); ++i){
        EXPECT_NEAR(curve[i].first / increment, expected[i], 1.0e-6) << what << ", point " << i;
      }
    }

    TEST(TestBuildUpSampling, StaticRecordsEveryNthStep){
      for(std::size_t n : {1u, 7u, 1000u}){
        expectTimes(dnpsoup::DnpRunner::calcBuildUp(magnet, gyrotron, static_probe,
              electron(), cw(2000), SpinType::e, crystal, false, n),
            expectedTimes({2000}, 1, n), "static cw, n = " + std::to_string(n));
      }
    }

    TEST(TestBuildUpSampling, StaticRestartsCountPerComponent){
      for(std::size_t n : {1u, 7u, 100u}){
        expectTimes(dnpsoup::DnpRunner::calcBuildUp(magnet, gyrotron, static_probe,
              electron(), pulseDelayLoop(2), SpinType::e, crystal, false, n),
            expectedTimes({300, 200, 300, 200}, 1, n), "static loop, n = " + std::to_string(n));
      }
    }

    TEST(TestBuildUpSampling, MasRecordsEveryNthStepAndPartialStep){
      // 1/100 of the 20 us rotor period, in whole increments (210)
      const auto step = static_cast<std::uint64_t>(
          std::round(1.0 / mas_probe.mas_frequency / 100.0 / increment));
      for(std::size_t n : {1u, 3u, 1000u}){
        // 2000 increments: 9 full steps of 210 and a partial step of 110
        expectTimes(dnpsoup::DnpRunner::calcBuildUp(magnet, gyrotron, mas_probe,
              electron(), cw(2000), SpinType::e, crystal, false, n),
            expectedTimes({2000}, step, n), "MAS cw, n = " + std::to_string(n));
      }
    }
} // namespace
