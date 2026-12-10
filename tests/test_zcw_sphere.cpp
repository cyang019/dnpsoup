// The powder sets behind "euler_scheme": {"zcw": m, "sphere": 0|1|2,
// "gamma_cnt": n} (full sphere, hemisphere, octant), checked against
// properties any uniform powder set must have.
#include "dnpsoup.h"
#include "gtest/gtest.h"
#include <cmath>
#include <cstdint>
#include <vector>

namespace {
    using dnpsoup::PowderSphere;
    constexpr double pi = dnpsoup::pi;
    constexpr double tiny = 1.0e-12;

    // The engine's powder weighting: 4 / (pi N) times the sum of sin(beta).
    double weightSum(const std::vector<dnpsoup::Euler<>> &angles){
      double sum = 0.0;
      for(const auto &e : angles) sum += std::sin(e.beta());
      return sum / static_cast<double>(angles.size()) / pi * 4.0;
    }

    // The plain average of P2(cos beta) = (3 cos^2 beta - 1) / 2: zero when
    // cos(beta) is sampled uniformly, as ZCW sets are meant to.
    double secondMoment(const std::vector<dnpsoup::Euler<>> &angles){
      double sum = 0.0, weight = 0.0;
      for(const auto &e : angles){
        const double c = std::cos(e.beta());
        sum += 0.5 * (3.0 * c * c - 1.0);
        weight += 1.0;
      }
      return sum / weight;
    }
} // namespace

TEST(TestZcwSphere, FullSphereIsThePlainZcwSet)
{
  const auto plain = dnpsoup::getZCWAngles(5);
  const auto full = dnpsoup::getZCWAnglesSTEP(5, 0, PowderSphere::full);
  ASSERT_EQ(plain.size(), full.size());
  for(std::size_t i = 0; i < plain.size(); ++i){
    EXPECT_DOUBLE_EQ(plain[i].alpha(), full[i].alpha());
    EXPECT_DOUBLE_EQ(plain[i].beta(), full[i].beta());
    EXPECT_DOUBLE_EQ(0.0, full[i].gamma());
  }
}

TEST(TestZcwSphere, EachSphereHasTheSameNumberOfOrientations)
{
  for(std::uint64_t m : {0u, 3u, 6u}){
    const auto n = dnpsoup::getZCWAngles(m).size();
    EXPECT_EQ(n, dnpsoup::getZCWAnglesSTEP(m, PowderSphere::hemi).size());
    EXPECT_EQ(n, dnpsoup::getZCWAnglesSTEP(m, PowderSphere::octant).size());
  }
}

TEST(TestZcwSphere, HemisphereStaysInTheUpperHalf)
{
  const auto angles = dnpsoup::getZCWAnglesSTEP(8, PowderSphere::hemi);
  for(const auto &e : angles){
    EXPECT_GE(e.beta(), -tiny);
    EXPECT_LE(e.beta(), pi / 2.0 + tiny);
    EXPECT_GE(e.alpha(), -tiny);
    EXPECT_LT(e.alpha(), 2.0 * pi);
  }
}

TEST(TestZcwSphere, OctantStaysInTheFirstOctant)
{
  const auto angles = dnpsoup::getZCWAnglesSTEP(8, PowderSphere::octant);
  bool reaches_beyond_45_degrees = false;
  for(const auto &e : angles){
    EXPECT_GE(e.beta(), -tiny);
    EXPECT_LE(e.beta(), pi / 2.0 + tiny);
    EXPECT_GE(e.alpha(), -tiny);
    EXPECT_LT(e.alpha(), pi / 2.0);
    reaches_beyond_45_degrees |= e.alpha() > pi / 4.0;
  }
  EXPECT_TRUE(reaches_beyond_45_degrees);
}

TEST(TestZcwSphere, EverySetIsUniform)
{
  for(const auto sphere : {PowderSphere::full, PowderSphere::hemi, PowderSphere::octant}){
    SCOPED_TRACE(static_cast<int>(sphere));
    const auto angles = dnpsoup::getZCWAnglesSTEP(12, sphere);
    EXPECT_NEAR(1.0, weightSum(angles), 1.0e-3);
    EXPECT_NEAR(0.0, secondMoment(angles), 1.0e-3);
  }
}

TEST(TestZcwSphere, GammaCountRepeatsEachOrientation)
{
  const auto base = dnpsoup::getZCWAnglesSTEP(2, PowderSphere::hemi);
  const auto with_gamma = dnpsoup::getZCWAnglesSTEP(2, 3, PowderSphere::hemi);
  ASSERT_EQ(3 * base.size(), with_gamma.size());
  for(std::size_t i = 0; i < base.size(); ++i){
    for(std::size_t k = 0; k < 3; ++k){
      const auto &e = with_gamma[3 * i + k];
      EXPECT_DOUBLE_EQ(base[i].alpha(), e.alpha());
      EXPECT_DOUBLE_EQ(base[i].beta(), e.beta());
      EXPECT_NEAR(2.0 * pi * static_cast<double>(k) / 3.0, e.gamma(), tiny);
    }
  }
  // One gamma angle, or none asked for, leaves the set as it is.
  EXPECT_EQ(base.size(), dnpsoup::getZCWAnglesSTEP(2, 1, PowderSphere::hemi).size());
  EXPECT_EQ(base.size(), dnpsoup::getZCWAnglesSTEP(2, 0, PowderSphere::hemi).size());
}
