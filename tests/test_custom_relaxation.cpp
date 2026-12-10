// Custom relaxation ("custom-relaxation" in the spin system input), checked
// on the Overhauser effect of an electron-proton pair: saturating the
// electron polarizes the proton through cross-relaxation alone.
// - without cross-relaxation there is no enhancement;
// - zero-quantum cross-relaxation (S+I- + S-I+) gives a positive enhancement,
//   as in BDPA, and double-quantum (S+I+ + S-I-) an equal negative one;
// - faster cross-relaxation approaches the limit |gamma_e / gamma_H|;
// - an infinitely slow process changes nothing.
#include "dnpsoup.h"
#include "gtest/gtest.h"
#include <cmath>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

namespace {
    using SpinType = dnpsoup::SpinType;
    namespace Runner = dnpsoup::DnpRunner;

    const auto magnet = dnpsoup::Magnet(9.4);
    const auto probe = dnpsoup::Probe(0.0, 80.0);
    const auto crystal = dnpsoup::Euler<>(0.0, 0.0, 0.0);
    const double g_iso = 2.00252;

    // An electron and a proton 5 A apart along z, with BDPA-like relaxation.
    // `custom` is inserted as the "custom-relaxation" list. The input reader
    // adds no interactions by itself: without its (zero) "csa" entry the
    // proton would have no Zeeman term and no thermal polarization.
    dnpsoup::SpinSys pair(const std::string &custom){
      std::string js = R"({
        "spins": {
          "0": {"type": "e", "x": 0, "y": 0, "z": 0, "t1": 5e-3, "t2": 1e-6},
          "1": {"type": "H", "x": 0, "y": 0, "z": 5, "t1": 10, "t2": 5e-3}
        },
        "interactions": [
          {"name": "shielding", "entries": {"id": 0, "x": 2.00252, "y": 2.00252,
            "z": 2.00252, "euler": {"alpha": 0, "beta": 0, "gamma": 0}}},
          {"name": "csa", "entries": {"id": 1, "x": 0, "y": 0, "z": 0,
            "euler": {"alpha": 0, "beta": 0, "gamma": 0}}},
          {"name": "hyperfine", "entries": {"id1": 0, "id2": 1}}
        ],
        "irradiation": ["e"])";
      if(!custom.empty()) js += R"(, "custom-relaxation": )" + custom;
      js += "}";
      dnpsoup::SpinSys spins;
      std::istringstream iss(js);
      iss >> spins;
      return spins;
    }

    std::string crossRelaxation(const char *s_op, const char *i_op, double t){
      // Terms listed proton first: the reader sorts them by spin id.
      std::ostringstream oss;
      oss << R"([{"operator": [)"
          << R"({"terms": [{"id": 1, "type": ")" << i_op
          << R"("}, {"id": 0, "type": ")" << s_op << R"("}], "scale": 1.0},)"
          << R"({"terms": [{"id": 0, "type": ")" << (s_op[0] == '+' ? "-" : "+")
          << R"("}, {"id": 1, "type": ")" << (i_op[0] == '+' ? "-" : "+")
          << R"("}], "scale": 1.0}], "t": )" << t << "}]";
      return oss.str();
    }

    // Steady-state 1H enhancement under on-resonance electron irradiation.
    double enhancement(const dnpsoup::SpinSys &spins){
      // The electron resonance at this field, in Hz.
      const double nu_e = std::abs(g_iso * dnpsoup::beta_e * magnet.b0);  // beta_e < 0
      const auto gyrotron = dnpsoup::Gyrotron(nu_e);
      dnpsoup::PulseSequence seq;
      // Continuous irradiation is one constant propagator per increment, so
      // a coarse increment is exact.
      seq.setIncrement(1.0e-6);
      dnpsoup::pulseseq::Component c;
      c.insert({SpinType::e, dnpsoup::pulseseq::EMRadiation(1.0e6, 0.0, 0.0)});
      seq.set("emr", c);
      // 3 s, long enough to approach the steady state (1H T1 is 10 s).
      seq.set("cw", std::make_unique<dnpsoup::pulseseq::Pulse>(3000000u, "emr"));
      seq.set(std::vector<std::string>{"cw"});
      const double on = Runner::calcIntensity(magnet, gyrotron, probe, spins,
          seq, SpinType::H, crystal);
      const double off = Runner::calcIntensity(magnet, gyrotron, probe, spins,
          dnpsoup::PulseSequence(), SpinType::H, crystal);
      return on / off;
    }
} // namespace

TEST(TestCustomRelaxation, NoCrossRelaxationNoOverhauserEffect)
{
  EXPECT_NEAR(1.0, enhancement(pair("")), 1.0e-3);
}

TEST(TestCustomRelaxation, ZeroQuantumIsPositiveAndDoubleQuantumNegative)
{
  const double zq = enhancement(pair(crossRelaxation("+", "-", 10.0)));
  const double dq = enhancement(pair(crossRelaxation("+", "+", 10.0)));
  EXPECT_GT(zq, 100.0);
  EXPECT_LT(dq, -100.0);
  // Equal rates move the proton by the same amount in opposite directions.
  EXPECT_NEAR(zq - 1.0, 1.0 - dq, 1.0e-3 * (zq - 1.0));
}

TEST(TestCustomRelaxation, FasterCrossRelaxationApproachesTheOverhauserLimit)
{
  // The limit of the enhancement is the gyromagnetic ratio |gamma_e / gamma_H|.
  const double limit = std::abs(g_iso * dnpsoup::getGyromagneticRatio(SpinType::e)
      / dnpsoup::getGyromagneticRatio(SpinType::H));
  const double t10 = enhancement(pair(crossRelaxation("+", "-", 10.0)));
  const double t1 = enhancement(pair(crossRelaxation("+", "-", 1.0)));
  EXPECT_GT(t1, t10) << "t = 1 s: " << t1 << ", t = 10 s: " << t10;
  EXPECT_LT(t1, limit);
  EXPECT_GT(t1, 0.9 * limit);
}

TEST(TestCustomRelaxation, InfinitelySlowProcessChangesNothing)
{
  // Equal to the rounding of the ~1e-5 1H signal, not to machine precision.
  const double without = enhancement(pair(""));
  const double slow = enhancement(pair(crossRelaxation("+", "-", 1.0e300)));
  EXPECT_NEAR(without, slow, 1.0e-5 * std::abs(without));
}
