// The scan1d and scan2d tasks: ranges, scan types, and the scanned
// enhancements checked against intensities computed one by one.
#include "dnpsoup.h"
#include "dnpsoup_core/experiment/dnp/scan.h"
#include "gtest/gtest.h"
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <limits>
#include <memory>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace {
    using SpinSys = dnpsoup::SpinSys;
    using SpinType = dnpsoup::SpinType;
    using dnpsoup::Range;
    using dnpsoup::ScanType;
    using dnpsoup::Selector;
    namespace Runner = dnpsoup::DnpRunner;

    // The electrons are driven on resonance and detected directly, so a
    // short pulse nutates them visibly and every scan has a large effect.
    const auto magnet = dnpsoup::Magnet(9.4);
    const double g_iso = 2.00252;
    const auto gyrotron = dnpsoup::Gyrotron(std::abs(g_iso * dnpsoup::beta_e * magnet.b0));  // beta_e < 0
    const auto probe = dnpsoup::Probe(0.0, 100.0);
    const double increment = 1.0e-9;
    const std::vector<dnpsoup::Euler<>> eulers = {
      dnpsoup::Euler<>(0.0, 0.4, 0.0),
      dnpsoup::Euler<>(1.1, 1.2, 0.3),
    };

    // An electron with an isotropic g tensor and a proton 5 A away: the
    // ~0.6 MHz hyperfine coupling hardly detunes a MHz drive.
    SpinSys electronProton(){
      auto spins = SpinSys();
      spins.addSpin(1, SpinType::e, 0.0, 0.0, 0.0);
      spins.addSpin(2, SpinType::H, 0.0, 3.0, 4.0);
      spins.irradiateOn(SpinType::e);
      spins.acquireOn(SpinType::e);
      spins.setShielding(dnpsoup::SpinId(1), g_iso, g_iso, g_iso,
          dnpsoup::Euler<>(0.0, 0.0, 0.0));
      spins.setT1(dnpsoup::SpinId(1), 1.0e-3);
      spins.setT2(dnpsoup::SpinId(1), 2.0e-6);
      spins.setT1(dnpsoup::SpinId(2), 1.0);
      spins.setT2(dnpsoup::SpinId(2), 4.0e-3);
      return spins;
    }

    // Irradiation of the electrons ("emr" in pulse "cw") for `count` ns.
    dnpsoup::PulseSequence cw(double amplitude, double phase, std::uint64_t count){
      dnpsoup::PulseSequence p;
      p.setIncrement(increment);
      dnpsoup::pulseseq::Component c;
      c.insert({SpinType::e, dnpsoup::pulseseq::EMRadiation(amplitude, phase, 0.0)});
      p.set("emr", c);
      p.set("cw", std::make_unique<dnpsoup::pulseseq::Pulse>(count, "emr"));
      p.set(std::vector<std::string>{"cw"});
      return p;
    }

    dnpsoup::Parameters params(const dnpsoup::PulseSequence &seq){
      return dnpsoup::Parameters(magnet, gyrotron, probe, electronProton(),
          seq, SpinType::e, eulers);
    }

    // The electron signal after `seq` relative to no irradiation, as the
    // scans define it.
    double ratio(const dnpsoup::PulseSequence &seq){
      const auto spins = electronProton();
      return Runner::calcPowderIntensity(magnet, gyrotron, probe, spins, seq,
            SpinType::e, eulers)
        / Runner::calcPowderIntensity(magnet, gyrotron, probe, spins,
            dnpsoup::PulseSequence(), SpinType::e, eulers);
    }

    // The scanned ratios must not all be alike, or agreeing proves little.
    template<typename Results>
    double spread(const Results &results){
      double lo = 1.0e300, hi = -1.0e300;
      for(const auto &r : results){
        lo = std::min(lo, std::get<std::tuple_size<typename Results::value_type>::value - 1>(r));
        hi = std::max(hi, std::get<std::tuple_size<typename Results::value_type>::value - 1>(r));
      }
      return hi - lo;
    }

    void expectClose(double expected, double actual){
      EXPECT_NEAR(expected, actual, 1.0e-9 * std::max(1.0, std::abs(expected)));
    }

    std::vector<double> realValues(const Range &range){
      std::vector<double> values;
      for(const auto &v : range.values()) values.push_back(v.getRealValue());
      return values;
    }
} // namespace

TEST(TestScanRange, RealRangeStartsAtBeginAndSteps)
{
  const auto values = realValues(Range(0.5, 1.5, 0.25));
  ASSERT_GE(values.size(), 4u);
  for(std::size_t i = 0; i < values.size(); ++i){
    EXPECT_DOUBLE_EQ(0.5 + 0.25 * static_cast<double>(i), values[i]);
    EXPECT_LE(values[i], 1.5);
  }
}

TEST(TestScanRange, CountRangeSpreadsPointsOverTheSpan)
{
  const auto values = realValues(Range(0.0, 1.0, std::uint64_t(5)));
  ASSERT_GE(values.size(), 4u);
  for(std::size_t i = 0; i < values.size(); ++i){
    EXPECT_DOUBLE_EQ(0.25 * static_cast<double>(i), values[i]);
  }
}

TEST(TestScanRange, SizeRangeStaysIntegral)
{
  const auto values = Range(std::uint64_t(2), std::uint64_t(11), std::uint64_t(3)).values();
  ASSERT_EQ(3u, values.size());
  for(std::size_t i = 0; i < values.size(); ++i){
    EXPECT_FALSE(values[i].isReal());
    EXPECT_EQ(2u + 3u * i, values[i].getSizeValue());
  }
}

TEST(TestScanRange, ZeroStepBecomesOne)
{
  const auto values = realValues(Range(0.0, 2.5, 0.0));
  ASSERT_EQ(3u, values.size());
  EXPECT_DOUBLE_EQ(2.0, values.back());
}

TEST(TestScanRange, RejectsBadRanges)
{
  EXPECT_THROW(Range(1.0, 0.0, 0.1).values(), dnpsoup::InputError);
  EXPECT_THROW(Range(0.0, std::nan(""), 0.1).values(), dnpsoup::InputError);
  EXPECT_THROW(Range(0.0, 1.0, -0.1).values(), dnpsoup::InputError);
  EXPECT_THROW(Range(std::uint64_t(5), std::uint64_t(1), std::uint64_t(1)).values(),
      dnpsoup::InputError);
}

TEST(TestScanRange, ReadsRangesFromJson)
{
  const auto js = dnpsoup::json::parse(R"({"begin": 4, "end": 10, "step": 3})");
  const auto sizes = dnpsoup::genRangeFromJs<std::uint64_t>(js).values();
  ASSERT_EQ(2u, sizes.size());
  EXPECT_EQ(7u, sizes[1].getSizeValue());
  EXPECT_DOUBLE_EQ(7.0, realValues(dnpsoup::genRangeFromJs<double>(js))[1]);
  EXPECT_THROW(dnpsoup::genRangeFromJs<std::uint64_t>(
        dnpsoup::json::parse(R"({"begin": -1, "end": 10, "step": 3})")),
      dnpsoup::InputError);
  EXPECT_THROW(dnpsoup::genRangeFromJs<std::uint64_t>(
        dnpsoup::json::parse(R"({"begin": 1.5, "end": 10, "step": 3})")),
      dnpsoup::InputError);
  EXPECT_THROW(dnpsoup::genRangeFromJs<double>(
        dnpsoup::json::parse(R"({"begin": 1, "end": 10})")),
      dnpsoup::PropertyNameNotFound);
}

TEST(TestScanType, AcceptsEachSpelling)
{
  for(const char *name : {"GammaB1", "EmrGammaB1Type", "EMRGammaB1", "gamma-b1",
        "emr-gamma-b1-type"}){
    EXPECT_EQ(ScanType::EmrGammaB1Type, dnpsoup::getScanType(name)) << name;
  }
  for(const char *name : {"EmrPhase", "EMRPhaseType", "emr-phase", "emr-phase-type"}){
    EXPECT_EQ(ScanType::EmrPhaseType, dnpsoup::getScanType(name)) << name;
  }
  for(const char *name : {"EmrLength", "EMRLengthType", "emr-length", "emr-length-type"}){
    EXPECT_EQ(ScanType::EmrLengthType, dnpsoup::getScanType(name)) << name;
  }
  EXPECT_THROW(dnpsoup::getScanType("Field"), dnpsoup::NotImplementedError);
}

TEST(TestScanSelector, DefaultSelectorRefusesToModify)
{
  const auto seq = cw(1.0e6, 0.0, 190);
  EXPECT_THROW(Selector().modify(seq, dnpsoup::ScanValueType(1.0)),
      dnpsoup::NotImplementedError);
  EXPECT_THROW(Selector().modify(dnpsoup::PulseSequence(seq), dnpsoup::ScanValueType(1.0)),
      dnpsoup::NotImplementedError);
}

TEST(TestScan1d, GammaB1ScanMatchesEachIntensity)
{
  const auto results = dnpsoup::scan1d(params(cw(1.0e6, 0.0, 190)),
      Selector(ScanType::EmrGammaB1Type, "emr", SpinType::e),
      Range(0.0, 3.0e6, 1.0e6), 2);
  ASSERT_GE(results.size(), 3u);
  EXPECT_GT(spread(results), 0.5);
  // No power is no irradiation: the reference itself.
  expectClose(1.0, results[0].second);
  for(const auto &[amplitude, value] : results){
    SCOPED_TRACE(amplitude);
    expectClose(ratio(cw(amplitude, 0.0, 190)), value);
  }
}

TEST(TestScan1d, PhaseOfContinuousIrradiationDoesNotMatter)
{
  // A phase shift is a rotation of the electrons about z, which commutes
  // with the static Hamiltonian, the relaxation and the z observable.
  const auto results = dnpsoup::scan1d(params(cw(1.0e6, 0.0, 190)),
      Selector(ScanType::EmrPhaseType, "emr", SpinType::e),
      Range(0.0, 6.0, 1.5));
  ASSERT_GE(results.size(), 4u);
  const double at_zero = ratio(cw(1.0e6, 0.0, 190));
  EXPECT_LT(at_zero, 0.8);  // the pulse nutates the electrons
  for(const auto &[phase, value] : results){
    SCOPED_TRACE(phase);
    expectClose(at_zero, value);
  }
}

TEST(TestScan1d, LengthScanMatchesEachIntensity)
{
  const auto results = dnpsoup::scan1d(params(cw(1.0e6, 0.0, 1)),
      Selector(ScanType::EmrLengthType, "cw"),
      Range(std::uint64_t(50), std::uint64_t(300), std::uint64_t(100)));
  ASSERT_EQ(3u, results.size());
  EXPECT_GT(spread(results), 0.5);
  for(const auto &[length, value] : results){
    SCOPED_TRACE(length);
    expectClose(ratio(cw(1.0e6, 0.0, static_cast<std::uint64_t>(length))), value);
  }
}

TEST(TestScan2d, EachPhaseRowRepeatsTheGammaB1Scan)
{
  const auto base = cw(1.0e6, 0.0, 190);
  const Range phases(0.0, 3.0, 1.5);
  const Range amplitudes(1.0e6, 3.0e6, 1.0e6);
  const auto amplitude_scan = dnpsoup::scan1d(params(base),
      Selector(ScanType::EmrGammaB1Type, "emr", SpinType::e), amplitudes);
  const auto grid = dnpsoup::scan2d(params(base),
      Selector(ScanType::EmrPhaseType, "emr", SpinType::e), phases,
      Selector(ScanType::EmrGammaB1Type, "emr", SpinType::e), amplitudes, 2);
  const auto phase_values = realValues(phases);
  ASSERT_EQ(phase_values.size() * amplitude_scan.size(), grid.size());
  EXPECT_GT(spread(grid), 0.5);
  for(std::size_t i = 0; i < phase_values.size(); ++i){
    for(std::size_t j = 0; j < amplitude_scan.size(); ++j){
      const auto &[phase, amplitude, ratio] = grid[i * amplitude_scan.size() + j];
      EXPECT_DOUBLE_EQ(phase_values[i], phase);
      EXPECT_DOUBLE_EQ(amplitude_scan[j].first, amplitude);
      expectClose(amplitude_scan[j].second, ratio);
    }
  }
}
