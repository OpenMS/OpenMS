// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Stephan Aiche $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/QUANTITATION/IsobaricQuantitationMethod.h>

#include <OpenMS/ANALYSIS/QUANTITATION/ItraqFourPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/ItraqEightPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTTenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTElevenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTSixteenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTEighteenPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTThirtyTwoPlexQuantitationMethod.h>
#include <OpenMS/ANALYSIS/QUANTITATION/TMTThirtyFivePlexQuantitationMethod.h>

#include <OpenMS/DATASTRUCTURES/Matrix.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iterator> // std::size

namespace OpenMS
{
  namespace
  {
    // Thunk that instantiates a concrete method as a base-class pointer (stored as a function pointer in the registry).
    template <typename MethodT>
    std::unique_ptr<IsobaricQuantitationMethod> makeIsobaricMethod()
    {
      return std::make_unique<MethodT>();
    }

    using MT = IsobaricQuantitationMethod::MethodType;

    /// One row of the central isobaric-method registry.
    struct MethodRegistryEntry
    {
      MT type;                        ///< enum value; the registry is ordered by (and indexed with) it
      std::string_view name;          ///< canonical identifier (matches getMethodName()), e.g. "tmt6plex"
      std::string_view display_name;  ///< human-readable name, e.g. "TMT 6-plex"
      std::unique_ptr<IsobaricQuantitationMethod> (*factory)(); ///< nullptr for UNKNOWN (no instance)
    };

    // Single source of truth for every isobaric quantitation method (canonical name, display name, factory).
    // To add a method: add a MethodType enum value AND one row here -- the static_asserts below make this mandatory.
    constexpr MethodRegistryEntry METHOD_REGISTRY[] = {
      {MT::UNKNOWN,     "unknown",    "none",                 nullptr},
      {MT::TMT_6PLEX,   "tmt6plex",   "TMT 6-plex",           &makeIsobaricMethod<TMTSixPlexQuantitationMethod>},
      {MT::TMT_10PLEX,  "tmt10plex",  "TMT 10-plex",          &makeIsobaricMethod<TMTTenPlexQuantitationMethod>},
      {MT::TMT_11PLEX,  "tmt11plex",  "TMT 11-plex",          &makeIsobaricMethod<TMTElevenPlexQuantitationMethod>},
      {MT::TMT_16PLEX,  "tmt16plex",  "TMT 16-plex (TMTpro)", &makeIsobaricMethod<TMTSixteenPlexQuantitationMethod>},
      {MT::TMT_18PLEX,  "tmt18plex",  "TMT 18-plex",          &makeIsobaricMethod<TMTEighteenPlexQuantitationMethod>},
      {MT::TMT_32PLEX,  "tmt32plex",  "TMT 32-plex",          &makeIsobaricMethod<TMTThirtyTwoPlexQuantitationMethod>},
      {MT::TMT_35PLEX,  "tmt35plex",  "TMT 35-plex",          &makeIsobaricMethod<TMTThirtyFivePlexQuantitationMethod>},
      {MT::ITRAQ_4PLEX, "itraq4plex", "iTRAQ 4-plex",         &makeIsobaricMethod<ItraqFourPlexQuantitationMethod>},
      {MT::ITRAQ_8PLEX, "itraq8plex", "iTRAQ 8-plex",         &makeIsobaricMethod<ItraqEightPlexQuantitationMethod>},
    };

    // Enforce on every compiler that the registry stays in lockstep with the enum:
    // exactly one row per MethodType, in enum order (so we can index the registry by static_cast<size_t>(MethodType)).
    static_assert(std::size(METHOD_REGISTRY) == static_cast<size_t>(MT::SIZE_OF_METHODTYPE),
                  "METHOD_REGISTRY must contain exactly one row per MethodType. "
                  "Did you add a MethodType without registering it here?");

    constexpr bool methodRegistryIsOrdered()
    {
      for (size_t i = 0; i < std::size(METHOD_REGISTRY); ++i)
      {
        if (static_cast<size_t>(METHOD_REGISTRY[i].type) != i) { return false; }
      }
      return true;
    }
    static_assert(methodRegistryIsOrdered(),
                  "METHOD_REGISTRY rows must be in MethodType order (row i must have type i).");

    // Returns the registry row for @p mt. UNKNOWN is a valid in-range value (row 0); a value outside the
    // enum range (SIZE_OF_METHODTYPE or beyond) is rejected as a programming error.
    const MethodRegistryEntry& registryEntry(MT mt)
    {
      const auto idx = static_cast<size_t>(mt);
      if (idx >= std::size(METHOD_REGISTRY))
      {
        throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Invalid IsobaricQuantitationMethod::MethodType value " + StringUtils::toStr(static_cast<int>(mt)) + ".");
      }
      return METHOD_REGISTRY[idx];
    }
  } // anonymous namespace

  std::string_view IsobaricQuantitationMethod::methodTypeName(MethodType mt)
  {
    return registryEntry(mt).name;
  }

  std::string_view IsobaricQuantitationMethod::methodDisplayName(MethodType mt)
  {
    return registryEntry(mt).display_name;
  }

  IsobaricQuantitationMethod::MethodType IsobaricQuantitationMethod::methodTypeFromName(std::string_view name)
  {
    for (const auto& entry : METHOD_REGISTRY)
    {
      if (entry.name == name) { return entry.type; }
    }
    return MethodType::UNKNOWN;
  }

  std::unique_ptr<IsobaricQuantitationMethod> IsobaricQuantitationMethod::create(MethodType mt)
  {
    // registryEntry() throws Exception::IllegalArgument for out-of-range / SIZE_OF_METHODTYPE
    const auto factory = registryEntry(mt).factory;
    return factory ? factory() : nullptr; // UNKNOWN has no factory -> disabled/none sentinel
  }

  IsobaricQuantitationMethod::~IsobaricQuantitationMethod() = default;

  IsobaricQuantitationMethod::IsobaricQuantitationMethod(MethodType method_type) :
    DefaultParamHandler("IsobaricQuantitationMethod"),
    iso_method_(method_type)
  {
    if (method_type < MethodType::UNKNOWN || method_type >= MethodType::SIZE_OF_METHODTYPE)
    {
      throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
        "IsobaricQuantitationMethod::MethodType value " + StringUtils::toStr(static_cast<int>(method_type)) + " is not supported.");
    }
  }

  const std::string& IsobaricQuantitationMethod::getMethodName() const
  {
    // one persistent std::string per method type (its canonical name), created once on first use,
    // so we can hand out a reference (methodTypeName() only yields a string_view)
    static const std::array<std::string, static_cast<size_t>(MethodType::SIZE_OF_METHODTYPE)> names = []
    {
      std::array<std::string, static_cast<size_t>(MethodType::SIZE_OF_METHODTYPE)> n;
      for (size_t i = 0; i < n.size(); ++i)
      {
        n[i] = std::string(methodTypeName(static_cast<MethodType>(i)));
      }
      return n;
    }();
    return names[static_cast<size_t>(iso_method_)];
  }

  bool IsobaricQuantitationMethod::impuritiesRelativeToMainPeak_() const
  {
    // TMT (Thermo) data sheets give the reporter ion isotopic distribution with the main peak at 100 %; iTRAQ (SCIEX)
    // certificates give shares of all ions of a label, as does any other method (UNKNOWN: e.g. a custom subclass)
    switch (iso_method_)
    {
      case MethodType::TMT_6PLEX:
      case MethodType::TMT_10PLEX:
      case MethodType::TMT_11PLEX:
      case MethodType::TMT_16PLEX:
      case MethodType::TMT_18PLEX:
      case MethodType::TMT_32PLEX:
      case MethodType::TMT_35PLEX:
        return true;
      default:
        return false;
    }
  }

  Matrix<double> IsobaricQuantitationMethod::stringListToIsotopeCorrectionMatrix_(const StringList& stringlist) const
  {
    // check the string list
    if (stringlist.size() != getNumberOfChannels())
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("IsobaricQuantitationMethod: Invalid string representation of the isotope correction matrix. Expected ") + getNumberOfChannels() + " entries but got " + stringlist.size() + ".");
    }

    // compute frequency matrix based on the deviation matrix
    Matrix<double> channel_frequency(getNumberOfChannels(), getNumberOfChannels(), 0.0);

    // channel index
    Size contributing_channel = 0;

    // fill row-wise
    for (const auto& l : stringlist)
    {
      StringList corrections;
      StringUtils::split(l, '/', corrections);

      auto number_of_columns = getChannelInformation()[contributing_channel].affected_channels.size();
      if (corrections.size() != number_of_columns )
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("Corrections for channel ID #") + contributing_channel + " must contain " + number_of_columns + " values, but has " + corrections.size() + "!",StringUtils::toStr(corrections.size()));
      }

      // the impurities of the row (target channel, percentage), then their sum
      Size affected_channel_idx = 0;
      std::vector<std::pair<Int, double>> impurities;
      double impurity_sum = 0.0;
      double correction;
      Int target_channel;
      for (auto& c : corrections)
      {
        StringUtils::trim(c); StringUtils::toUpper(c);
        if (c != "NA" && c != "-1" && c != "0.0")
        {
          target_channel = getChannelInformation()[contributing_channel].affected_channels[affected_channel_idx];
          try
          {
            correction = StringUtils::toDouble(c);
          }
          catch (Exception::ConversionError& e)
          {
            throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("Correction entry #") + affected_channel_idx + " in channel ID " + contributing_channel + " must be one of na/NA/-1 or a floating point number representation!", c);
          }

          if (!std::isfinite(correction) || correction < 0.0 || correction > 100.0) // also NaN ("nan" parses)
          {
            throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,std::string("Correction entry #") + affected_channel_idx + " in channel ID " + contributing_channel + " must be a percentage between 0 and 100!", c);
          }
          
          // a target outside the method (e.g. the unmeasured partners of TMT 6-plex) still counts for the sum below
          impurities.emplace_back(target_channel, correction);
          impurity_sum += correction;
        }
        affected_channel_idx++;
      }

      // The share of the label's ions in its own channel (the diagonal) and in the affected ones. TMT data sheets give the
      // reporter ion isotopic distribution relative to the main peak (100 %): of 100 + sum ions, 100 are in the label's
      // own channel. iTRAQ certificates give shares of all ions of the label (the row sums to 100 %).
      double self_share;
      double total;
      if (impuritiesRelativeToMainPeak_())
      {
        // impurities as large as the main peak, by definition the label's largest, are an input error (e.g. a misplaced
        // decimal point); below it every column is strictly diagonally dominant, so the matrix stays invertible
        if (impurity_sum >= 100.0)
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string("The corrections for channel ") + getChannelInformation()[contributing_channel].name + " (ID #" + contributing_channel + ") sum to 100% or more of its main peak!", l);
        }
        total = 100.0 + impurity_sum;
        self_share = 100.0 / total;
      }
      else
      {
        // the impurities leave no share for the channel itself (a negative diagonal); 1e-9: a sum of exactly 100 % that
        // is not exact in floating point
        if (impurity_sum > 100.0 + 1e-9)
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string("The corrections for channel ") + getChannelInformation()[contributing_channel].name + " (ID #" + contributing_channel + ") sum to more than 100%!", l);
        }
        total = 100.0;
        self_share = std::max(0.0, 100.0 - impurity_sum) / 100.0;
      }
      for (const auto& [target, value] : impurities)
      {
        if (target >= 0 && Size(target) < getNumberOfChannels())
        {
          channel_frequency(target, contributing_channel) = value / total;
        }
      }
      channel_frequency(contributing_channel, contributing_channel) = self_share;
      // increment channel index
      ++contributing_channel;
    }
    return channel_frequency;
  }

  Matrix<double> IsobaricQuantitationMethod::stringListToIsotopeCorrectionMatrixSplit_(const std::vector<std::string>& nondeuterated,
                                                                                       const std::vector<std::string>& deuterated) const
  {
    // The single-parameter layout of OpenMS 3.6.0 (one 14-column row per channel), e.g. from an old INI file
    if (nondeuterated.size() == getNumberOfChannels())
    {
      return stringListToIsotopeCorrectionMatrix_(nondeuterated);
    }

    // Positions in the 14-column layout that the eight non-deuterated values map onto.
    //  8-col order: <-2C13>/<-N15-C13>/<-C13>/<-N15>/<+N15>/<+C13>/<+N15+C13>/<+2C13>
    // 14-col order: <-C13-H2>/<-2C13>/<-N15-H2>/<-C13-N15>/<-H2>/<-C13>/<-N15>/<+N15>/<+C13>/<+H2>/<+N15+C13>/<+N15+H2>/<+2C13>/<+C13+H2>
    // The six remaining positions are the 2H (deuterium) offsets, which are 'NA' for non-deuterated reagents.
    static const std::array<Size, 8> non_deut_to_full = {{1, 3, 5, 6, 7, 8, 10, 12}};
    const Size full_columns = 14;

    const IsobaricChannelList& channels = getChannelInformation();

    // count how many deuterated / non-deuterated channels this method expects
    Size n_deut = 0;
    for (const auto& ch : channels)
    {
      if (ch.name.find('D') != std::string::npos) { ++n_deut; }
    }
    const Size n_nondeut = getNumberOfChannels() - n_deut;

    if (nondeuterated.size() != n_nondeut)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string("IsobaricQuantitationMethod: Expected ") + n_nondeut + " non-deuterated correction matrix entries (or " + getNumberOfChannels() + " entries for the complete matrix) but got " + nondeuterated.size() + ".");
    }
    if (deuterated.size() != n_deut)
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string("IsobaricQuantitationMethod: Expected ") + n_deut + " deuterated correction matrix entries but got " + deuterated.size() + ".");
    }

    // interleave both inputs into one 14-column row per channel, in channel order
    std::vector<std::string> full;
    full.reserve(getNumberOfChannels());
    Size i_nondeut = 0;
    Size i_deut = 0;
    for (const auto& ch : channels)
    {
      if (ch.name.find('D') != std::string::npos)
      {
        // deuterated channel: already provided in the 14-column layout
        full.push_back(deuterated[i_deut++]);
        continue;
      }

      // non-deuterated channel: expand the 8-column row into the 14-column layout
      std::vector<std::string> values;
      StringUtils::split(nondeuterated[i_nondeut++], '/', values);
      if (values.size() != non_deut_to_full.size())
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, std::string("Non-deuterated correction entry for channel '") + ch.name + "' must contain " + non_deut_to_full.size() + " values, but has " + values.size() + "!", StringUtils::toStr(values.size()));
      }
      std::vector<std::string> row(full_columns, "NA");
      for (Size k = 0; k < non_deut_to_full.size(); ++k)
      {
        StringUtils::trim(values[k]);
        row[non_deut_to_full[k]] = values[k];
      }
      std::string joined;
      for (Size k = 0; k < full_columns; ++k)
      {
        if (k != 0) { joined += "/"; }
        joined += row[k];
      }
      full.push_back(joined);
    }

    return stringListToIsotopeCorrectionMatrix_(full);
  }

} // namespace
