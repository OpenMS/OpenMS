// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Chris Bielow $
// --------------------------------------------------------------------------

#include <OpenMS/CHEMISTRY/AAIndex.h>

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/CONCEPT/Exception.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>

#include <array>
#include <cmath>
#include <string_view>

namespace OpenMS
{
  namespace
  {
    /// Order of the 20 amino acids in the AAindex database records (and in the tables below)
    constexpr std::string_view AAINDEX_ORDER = "ARNDCQEGHILKMFPSTWYV";

    using AATable = std::array<double, AAINDEX_ORDER.size()>;

    [[noreturn]] void throwUnknownAA(char aa, const char* function)
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, function, "Unknown amino acid one-letter-code", StringUtils::toStr(aa));
    }

    /// Value of @p table for amino acid @p aa; throws InvalidValue for anything but the 20 standard one-letter codes
    double lookup(const AATable& table, char aa, const char* function)
    {
      const auto pos = AAINDEX_ORDER.find(aa);
      if (pos == std::string_view::npos)
      {
        throwUnknownAA(aa, function);
      }
      return table[pos];
    }

    bool isOneOf(char aa, std::string_view letters)
    {
      return letters.find(aa) != std::string_view::npos;
    }
  }

  double AAIndex::aliphatic(char aa)
  {
    return isOneOf(aa, "AGFIMLPV") ? 1.0 : 0.0;
  }

  double AAIndex::acidic(char aa)
  {
    return isOneOf(aa, "DE") ? 1.0 : 0.0;
  }

  double AAIndex::basic(char aa)
  {
    return isOneOf(aa, "KRHW") ? 1.0 : 0.0;
  }

  double AAIndex::polar(char aa)
  {
    return isOneOf(aa, "STYHCNQW") ? 1.0 : 0.0;
  }

  // Tables list the values in AAINDEX_ORDER, two rows of ten as in the AAindex records:
  //   A     R     N     D     C     Q     E     G     H     I
  //   L     K     M     F     P     S     T     W     Y     V

  double AAIndex::getKHAG800101(char aa)
  {
    static constexpr AATable table = {
      49.1,  133.,  -3.6,  0.,    0.,    20.,   0.,    64.6,  75.7,  18.9,
      15.6,  0.,    6.8,   54.7,  43.8,  44.4,  31.0,  70.5,  0.,    29.5};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getVASM830103(char aa)
  {
    static constexpr AATable table = {
      0.159, 0.194, 0.385, 0.283, 0.187, 0.236, 0.206, 0.049, 0.233, 0.581,
      0.083, 0.159, 0.198, 0.682, 0.366, 0.150, 0.074, 0.463, 0.737, 0.301};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getNADH010106(char aa)
  {
    static constexpr AATable table = {
      5,     -57,   -77,   45,    224,   -67,   -8,    -47,   -50,   83,
      82,    -38,   83,    117,   -103,  -41,   79,    130,   27,    117};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getNADH010107(char aa)
  {
    static constexpr AATable table = {
      -2,    -41,   -97,   248,   329,   -37,   117,   -66,   -70,   28,
      36,    115,   62,    120,   -132,  -52,   174,   179,   -7,    114};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getWILM950102(char aa)
  {
    static constexpr AATable table = {
      2.62,  1.26,  -1.27, -2.84, 0.73,  -1.69, -0.45, -1.15, -0.74, 4.38,
      6.57,  -2.78, -3.12, 9.14,  -0.12, -1.39, 1.81,  5.91,  1.39,  2.30};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getROBB760107(char aa)
  {
    static constexpr AATable table = {
      0.0,   1.1,   -2.0,  -2.6,  5.4,   2.4,   3.1,   -3.4,  0.8,   -0.1,
      -3.7,  -3.1,  -2.1,  0.7,   7.4,   1.3,   0.0,   -3.4,  4.8,   2.7};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getOOBM850104(char aa)
  {
    static constexpr AATable table = {
      -2.49, 2.55,  2.27,  8.86,  -3.13, 1.79,  4.04,  -0.56, 4.22,  -10.87,
      -7.16, -9.97, -4.96, -6.64, 5.19,  -1.60, -4.75, -17.84, 9.25, -3.97};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getFAUJ880111(char aa)
  {
    static constexpr AATable table = {
      0.,    1.,    0.,    0.,    0.,    0.,    0.,    0.,    1.,    0.,
      0.,    1.,    0.,    0.,    0.,    0.,    0.,    0.,    0.,    0.};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getFINA770101(char aa)
  {
    static constexpr AATable table = {
      1.08,  1.05,  0.85,  0.85,  0.95,  0.95,  1.15,  0.55,  1.00,  1.05,
      1.25,  1.15,  1.15,  1.10,  0.71,  0.75,  0.75,  1.10,  1.10,  0.95};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::getARGP820102(char aa)
  {
    static constexpr AATable table = {
      1.18,  0.20,  0.23,  0.05,  1.89,  0.72,  0.11,  0.49,  0.31,  1.45,
      3.23,  0.06,  2.67,  1.96,  0.76,  0.97,  0.84,  0.77,  0.39,  1.08};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::calculateGB(const AASequence& seq, double T)
  {
    const double RT = Constants::GAS_CONSTANT / 1000.0 * T; // ideal gas constant in kJ/(K*mol) times T

    double k_app = 0.0; // apparent proton association constant
    char left = '>'; // N-terminus
    for (Size i = 0; i <= seq.size(); ++i)
    {
      const char right = (i == seq.size()) ? '<' : seq[i].getOneLetterCode()[0]; // '<': C-terminus
      double contrib = std::exp((GBleft_(left) + GBdeltaright_(right)) / RT);
      if (i > 0 && i < seq.size())
      {
        contrib += std::exp(GBsidechain_(right) / RT);
      }
      k_app += contrib;
      left = right;
    }
    // calculate apparent GB
    return RT * std::log(k_app) / std::log(2.0);
  }

  double AAIndex::GBsidechain_(char aa)
  {
    static constexpr AATable table = {
      0.0,    1000.0, 864.94, 784.0,  0.0,    865.25, 790.0,  0.0,    927.84, 0.0,
      0.0,    926.74, 830.0,  0.0,    0.0,    775.0,  780.0,  909.53, 790.0,  0.0};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::GBleft_(char aa)
  {
    if (aa == '>') // NH2
    {
      return 916.84;
    }
    static constexpr AATable table = {
      881.82, 882.98, 881.18, 880.02, 881.15, 881.50, 880.10, 881.17, 881.27, 880.99,
      881.88, 880.06, 881.38, 881.08, 881.25, 881.08, 881.14, 881.31, 881.20, 881.17};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

  double AAIndex::GBdeltaright_(char aa)
  {
    if (aa == '<') // COOH
    {
      return -95.82;
    }
    static constexpr AATable table = {
      0.0,    6.28,   1.56,   -0.63,  -0.69,  4.10,   -0.39,  0.92,   -0.19,  -1.17,
      -0.09,  -0.71,  0.30,   0.03,   11.75,  0.98,   1.21,   0.10,   -0.38,  -0.90};
    return lookup(table, aa, OPENMS_PRETTY_FUNCTION);
  }

} // namespace OpenMS
