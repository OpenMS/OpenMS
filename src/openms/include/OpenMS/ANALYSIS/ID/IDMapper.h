// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Marc Sturm, Hendrik Weisser, Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/FeatureMap.h>
#include <OpenMS/KERNEL/ConsensusMap.h>

#include <OpenMS/DATASTRUCTURES/TypeAliases.h>

#include <OpenMS/DATASTRUCTURES/DefaultParamHandler.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>

#include <algorithm>
#include <limits>

namespace OpenMS
{
  class AnnotatedMSRun;
  /**
    @brief Annotates an MSExperiment, FeatureMap or ConsensusMap with peptide identifications

    ProteinIdentifications are assigned to the whole map.

    The retention time and mass-to-charge ratio of the PeptideIdentification as the respective "MZ" and "RT" members.

    m/z-matching on peptide side can be done either with the precursor m/z value of the peptide identification or with the theoretical masses of the peptide hits (see "mz_reference" parameter).

    See the documentation of the individual @p annotate methods for more in-depth information.

    @htmlinclude OpenMS_IDMapper.parameters
  */
  class OPENMS_DLLAPI IDMapper :
    public DefaultParamHandler
  {
public:
    enum Measure {MEASURE_PPM = 0, MEASURE_DA};

    /// Default constructor
    IDMapper();

    /// Copy C'Tor
    IDMapper(const IDMapper& cp);

    /// Assignment
    IDMapper& operator=(const IDMapper& rhs);

    /**
      @brief Mapping method for peak maps

      The identifications are added to the identification data of @p map, and the spectra they map to link them (see
      AnnotatedMSRun::getSpectrumIDQueries()): the spectrum that an identification refers to (its spectrum reference),
      else ALL spectra which are within the allowed RT and MZ boundaries. Identifications that map to no spectrum are not
      added; the identification runs are added with all their settings.

      @param[in,out] map MSExperiment to receive the identifications
      @param[in] peptide_ids PeptideIdentification for the MSExperiment
      @param[in] protein_ids ProteinIdentification for the MSExperiment
      @param[in] clear_ids Remove the identifications of @p map before annotating
      @param[in] map_ms1 Attach Ids to MS1 spectra using RT mapping only (without precursor, without m/z)

      @exception Exception::MissingInformation is thrown if entries of @p peptide_ids do not contain 'MZ' and 'RT' information.
      @exception Exception::InvalidParameter if the identifications do not share the score schema of the identifications of @p map
    */
    void annotate(AnnotatedMSRun& map, const PeptideIdentificationList& peptide_ids, const std::vector<ProteinIdentification>& protein_ids, const bool clear_ids = false, const bool map_ms1 = false);

    /**
      @brief Mapping method for peak maps with identification data

      As the overload for peptide identifications: the runs of @p ids are added to the identification data of @p map
      (IdentificationData::merge()) with the identifications that map to a spectrum, which links them (by the spectrum that
      an identification refers to (IdentificationData::Observation::data_id), else by RT and precursor m/z).

      @param[in,out] map MSExperiment to receive the identifications
      @param[in] ids Identifications for the MSExperiment
      @param[in] clear_ids Remove the identifications of @p map before annotating
      @param[in] map_ms1 Attach Ids to MS1 spectra using RT mapping only (without precursor, without m/z)

      @exception Exception::MissingInformation is thrown if an identification of @p ids has no RT or m/z
      @exception Exception::InvalidParameter if the identifications do not share the score schema of the identifications of @p map
    */
    void annotate(AnnotatedMSRun& map, const IdentificationData& ids, bool clear_ids = false, bool map_ms1 = false);

    /**
      @brief Mapping method for peak maps

      Add the identifications that the features of a feature map link (with the matches they link) to their
      corresponding spectra, as the function above.
      RT and m/z are taken from the identifications, or (if missing) from the feature itself.
      If features link different matches of one identification and map to different spectra, each of these spectra gets the
      matches of its features: the identification is copied for them, within its run and source.

      @param[in,out] map MSExperiment to receive the identifications
      @param[in] fmap FeatureMap with PeptideIdentifications for the MSExperiment
      @param[in] clear_ids Reset peptide and protein identifications of each scan before annotating
      @param[in] map_ms1 attach Ids to MS1 spectra using RT mapping only (without precursor, without m/z)
    */
    void annotate(AnnotatedMSRun& map, const FeatureMap& fmap, const bool clear_ids = false, const bool map_ms1 = false);

    /**
      @brief Mapping method for feature maps

      If @em all features have at least one convex hull, peptide positions are matched against the bounding boxes of the convex hulls by default. If not, the positions of the feature centroids are used. The respective coordinates of the centroids are also used for matching (in place of the corresponding ranges from the bounding boxes) if @p use_centroid_rt or @p use_centroid_mz are true.

      In any case, tolerance in RT and m/z dimension is applied according to the global parameters @p rt_tolerance and @p mz_tolerance. Tolerance is understood as "plus or minus x", so the matching range is actually increased by twice the tolerance value.

      If several features (incl. tolerance) overlap the position of a peptide identification, the identification is annotated to all of them.

      @param[in,out] map FeatureMap to receive the identifications
      @param[in] ids PeptideIdentification for the ConsensusFeatures
      @param[in] protein_ids ProteinIdentification for the ConsensusMap
      @param[in] use_centroid_rt Whether to use the RT value of feature centroids even if convex hulls are present
      @param[in] use_centroid_mz Whether to use the m/z value of feature centroids even if convex hulls are present
      @param[in] spectra [Optional] Provide the underlying mass spectra, which allows adding an empty PeptideIdentification object containing the MS2 scan index
                     to each Feature that covers an MS/MS spectrum (irrespective if it already has an ID).

      A map that holds identification data is annotated as identification data (see the overload for identification data), with
      @p ids and @p protein_ids imported; otherwise its features get peptide identifications.

      @exception Exception::MissingInformation is thrown if entries of @p ids do not contain 'MZ' and 'RT' information.
    */
    void annotate(FeatureMap& map, const PeptideIdentificationList& ids, const std::vector<ProteinIdentification>& protein_ids, bool use_centroid_rt = false, bool use_centroid_mz = false, const PeakMap& spectra = PeakMap());

    /**
      @brief Mapping method for feature maps with identification data

      As the overload for peptide identifications: the runs of @p ids are added to the identification data of @p map
      (IdentificationData::merge()), and every feature that an identification maps to links it with its matches. An
      identification that maps to several features is linked by all of them; one that maps to none stays unassigned
      (unlinked). Identifications without matches are not added.

      With @p spectra, every precursor without identification that maps to a feature becomes an identification without
      matches (with the spectrum index as meta value "spectrum_index"), which the feature links. It is in the first run
      of @p map (a new run "UNKNOWN_SEARCH_RUN_IDENTIFIER" if there is none), as legacy peptide identifications without
      score type (see IdentificationDataAdapter::unscoredRun()).

      @exception Exception::MissingInformation is thrown if an identification of @p ids has no RT or m/z
    */
    void annotate(FeatureMap& map, const IdentificationData& ids, bool use_centroid_rt = false, bool use_centroid_mz = false, const PeakMap& spectra = PeakMap());

    /**
      @brief Mapping method for consensus maps

      If several consensus features lie inside the allowed deviation, the peptide identifications
      are mapped to all the consensus features.

      @param[in,out] map ConsensusMap to receive the identifications
      @param[in] ids PeptideIdentification for the ConsensusFeatures
      @param[in] protein_ids ProteinIdentification for the ConsensusMap
      @param[in] measure_from_subelements Do distance estimate from FeatureHandles instead of Centroid
      @param[in] annotate_ids_with_subelements Store map index of FeatureHandle in peptide identification?
      @param[in] spectra [Optional] Provide the underlying mass spectra, which allows adding an empty PeptideIdentification object containing the MS2 scan index
                     to each ConsensusFeature that covers an MS/MS spectrum (irrespective if it already has an ID).

      A map that holds identification data is annotated as identification data (see the overload for identification data), with
      @p ids and @p protein_ids imported; otherwise its consensus features get peptide identifications.

      @exception Exception::MissingInformation is thrown if the MetaInfoInterface of @p ids does not contain 'MZ' and 'RT'
    */
    void annotate(ConsensusMap& map, const PeptideIdentificationList& ids, 
                  const std::vector<ProteinIdentification>& protein_ids, 
                  bool measure_from_subelements = false, 
                  bool annotate_ids_with_subelements = false, 
                  const PeakMap& spectra = PeakMap());

    /**
      @brief Mapping method for consensus maps with identification data

      As the overload for peptide identifications, with identifications linked as by annotate(FeatureMap&, const IdentificationData&, bool, bool, const PeakMap&).
      With @p annotate_ids_with_subelements, every assignment of an identification to a consensus feature is an
      identification of its own, with the map index of the matching subelement as meta value "map_index" (and the
      identification it copies is removed); those of a consensus feature are ordered by the map index. For TMT/iTRAQ
      data (mapped by spectrum reference), identifications that map to no consensus feature are removed.

      @exception Exception::MissingInformation is thrown if an identification of @p ids has no RT or m/z
    */
    void annotate(ConsensusMap& map, const IdentificationData& ids, bool measure_from_subelements = false, bool annotate_ids_with_subelements = false,
                  const PeakMap& spectra = PeakMap());


    /**
      @brief Result of a partitioning by identification state with mapPrecursorsToIdentifications().
    */
    struct PeptideIdentificationListState
    {
      std::vector<Size> no_precursors;
      std::vector<Size> identified;
      std::vector<Size> unidentified;
    }; 

    /**
      @brief Mapping of peptide identifications to spectra
             This helper function partitions all spectra into those that had:
              - no precursor (e.g. MS1 spectra),
              - at least one identified precursor,
              - or only unidentified precursor.
      @param[in] spectra The mass spectra
      @param[in] ids The peptide identifications
      @param[in] mz_tol Tolerance used to map to precursor m/z
      @param[in] rt_tol Tolerance used to map to spectrum retention time

      Note: mz/tol and rt_tol should, in principle, be zero (or close to zero under numeric inaccuracies).

      @return A struct of vectors holding spectra indices of the partitioning.
    */
    static PeptideIdentificationListState mapPrecursorsToIdentifications(const PeakMap& spectra, 
                                                                     const PeptideIdentificationList& ids, 
                                                                     double mz_tol = 0.001, 
                                                                     double rt_tol = 0.001)
    {
      PeptideIdentificationListState ret;
      for (Size spectrum_index = 0; spectrum_index < spectra.size(); ++spectrum_index)
      {
        const MSSpectrum& spectrum = spectra[spectrum_index];
        if (!spectrum.getPrecursors().empty())
        {
          bool identified(false);
          const std::vector<Precursor>& precursors = spectrum.getPrecursors();

          // check if precursor has been identified
          for (Size i_p = 0; i_p < precursors.size(); ++i_p)
          {
            // check by precursor mass and spectrum RT
            double mz_p = precursors[i_p].getMZ();
            double rt_s = spectrum.getRT();
          
            for (Size i_id = 0; i_id != ids.size(); ++i_id)
            {
              const PeptideIdentification& pid = ids[i_id];

              // do not count empty ids as identification of a spectrum
              if (pid.getHits().empty()) continue;

              double mz_id = pid.getMZ();
              double rt_id = pid.getRT();

              if ( fabs(mz_id - mz_p) < mz_tol && fabs(rt_s - rt_id) < rt_tol )
              {
                identified = true;
                break; 
              }
            }
          }   
          if (!identified) 
          {
            ret.unidentified.push_back(spectrum_index);
          }
          else
          {
            ret.identified.push_back(spectrum_index);
          }
        }
        else
        {
          ret.no_precursors.push_back(spectrum_index);
        }
      }
      return ret;
    }

    /// As above, for the identifications of @p ids (identifications without matches do not identify a spectrum)
    static PeptideIdentificationListState mapPrecursorsToIdentifications(const PeakMap& spectra, const IdentificationData& ids, double mz_tol = 0.001,
                                                                         double rt_tol = 0.001);

protected:
    void updateMembers_() override;

    /// Allowed RT deviation
    double rt_tolerance_;
    /// Allowed m/z deviation
    double mz_tolerance_;
    /// Measure used for m/z
    Measure measure_;
    /// Ignore charge states during matching?
    bool ignore_charge_;
    /// Meta value that a feature and an identification must agree on to match (none if empty)
    std::string match_meta_value_;

    /// compute absolute Da tolerance, for a given m/z,
    /// when @p measure is MEASURE_DA, the value is unchanged,
    /// for MEASURE_PPM it is computed according to currently allowed ppm tolerance
    double getAbsoluteMZTolerance_(const double mz) const;

    /// check if distance constraint is fulfilled (using @p rt_tolerance_, @p mz_tolerance_ and @p measure_)
    bool isMatch_(const double rt_distance, const double mz_theoretical, const double mz_observed) const;

    /// check that @p feature and @p identification have the same value of the meta value @p match_meta_value_, or both
    /// none (always true without one)
    bool sameMetaValue_(const MetaInfoInterface& feature, const MetaInfoInterface& identification) const;

    /// helper function that checks if all peptide hits are annotated with RT and MZ meta values
    void checkHits_(const PeptideIdentificationList& ids) const;
    /// check that all identifications of @p ids have RT and m/z
    void checkHits_(const IdentificationData& ids) const;

    /// Where an identification maps to spectra: the spectrum of its spectrum reference, else by RT (and precursor m/z)
    struct SpectrumCandidate_
    {
      std::string spectrum_reference;
      double rt;
      double mz;
    };
    /// For each of the @p candidates, the indices of the spectra of @p experiment that it maps to
    std::vector<std::vector<Size>> mapToSpectra_(const MSExperiment& experiment, const std::vector<SpectrumCandidate_>& candidates, bool map_ms1) const;
    /// Add the identifications @p queries of @p data that @p mapped maps to spectra (see mapToSpectra_()) to @p map,
    /// linked by those spectra, with the runs of @p data
    static void addToSpectra_(AnnotatedMSRun& map, IdentificationData&& data, const std::vector<IdentificationData::QueryReference>& queries,
                              const std::vector<std::vector<Size>>& mapped);

    /// annotate @p map, which holds its identifications as identification data, with @p ids (without data processing)
    void annotate_(FeatureMap& map, IdentificationData ids, bool use_centroid_rt, bool use_centroid_mz, const PeakMap& spectra);
    void annotate_(ConsensusMap& map, IdentificationData ids, bool measure_from_subelements, bool annotate_ids_with_subelements, const PeakMap& spectra);

    /// get RT, m/z and charge value(s) of an identification (with RT and m/z) of @p run
    /// - multiple m/z values are returned if "mz_reference" is set to "peptide" (one for each match)
    /// - one m/z value is returned if "mz_reference" is set to "precursor"
    void getIDDetails_(const IdentificationData::Run& run, const IdentificationData::Identification& id, double& rt_pep, DoubleList& mz_values, IntList& charges,
                       bool use_avg_mass = false) const;

    /// increase a bounding box by the given RT and m/z tolerances
    void increaseBoundingBox_(DBoundingBox<2>& box);

    /// try to determine the type of m/z value reported for features, return
    /// whether average peptide masses should be used for matching
    bool checkMassType_(const std::vector<DataProcessing>& processing) const;

    /// create DataProcessing entries from ProteinIdentification objects and append to the given vector
    static void addIdentificationDataProcessing_(std::vector<DataProcessing>& data_processing, const std::vector<ProteinIdentification>& protein_ids);
    /// as above, for the legacy protein runs of the runs of @p ids
    static void addIdentificationDataProcessing_(std::vector<DataProcessing>& data_processing, const IdentificationData& ids);

  };

} // namespace OpenMS

