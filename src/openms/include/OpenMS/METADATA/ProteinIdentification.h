// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Nico Pfeifer, Chris Bielow $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/METADATA/ProteinHit.h>
#include <OpenMS/METADATA/IdentifierMSRunMapper.h>
#include <OpenMS/METADATA/MetaInfoInterface.h>
#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/CHEMISTRY/DigestionEnzymeProtein.h>
#include <OpenMS/CHEMISTRY/EnzymaticDigestion.h>
#include <OpenMS/METADATA/DataArrays.h>
#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/DATASTRUCTURES/TypeAliases.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <functional>
#include <set>
#include <algorithm>

namespace OpenMS
{
  class MSExperiment;
  class PeptideIdentification;
  class PeptideIdentificationList;
  class PeptideEvidence;
  class ConsensusMap;

  /**
    @brief Representation of a protein identification run

    This class stores the general information and the protein hits of a protein identification run.

    The actual peptide hits are stored in PeptideIdentification instances that are part of spectra or features.

    In order to be able to connect the ProteinIdentification and the
    corresponding peptide identifications, both classes have a string
    identifier. We recommend using the search engine name and the date as
    identifier.
    Setting this identifier is especially important when there are several
    protein identification runs for a map, i.e. several ProteinIdentification
    instances.

    @todo Add MetaInfoInterface to modifications => update IdXMLFile and ProteinIdentificationVisualizer (Andreas)

    @ingroup Metadata
  */
  class OPENMS_DLLAPI ProteinIdentification :
    public MetaInfoInterface
  {
public:
    /// Hit type definition
    typedef ProteinHit HitType;

    /**
      @brief Type alias for IdentifierMSRunMapper for backwards compatibility.

      See IdentifierMSRunMapper for the full documentation.

      @see IdentifierMSRunMapper
    */
    using Mapping = IdentifierMSRunMapper;

    /**
        @brief Bundles multiple (e.g. indistinguishable) proteins in a group

        A ProteinIdentification holds two kinds of groups, both of this type:

        - <b>Indistinguishable protein groups</b> (getIndistinguishableProteins()): proteins that the peptide evidence
          cannot tell apart, i.e. that were identified by the same peptides. This is the "protein group" that most
          tools report and that downstream processing uses (ProteinQuantifier, FalseDiscoveryRate, IDFilter, mzTab).
          They are filled by the protein inference tools (Epifany, ProteinInference) by protXML import
          (a @c protein element together with its @c indistinguishable_protein elements) and by mzIdentML import
          (the leading proteins of a @c ProteinAmbiguityGroup, see MzIdentMLFile). @p accessions[0] is the
          group representative ("group leader").
        - <b>General protein groups</b> (getProteinGroups()): sets of indistinguishable groups that share peptides,
          i.e. connected components of the protein-peptide graph ("clusters"). They are filled by protXML import
          (@c protein_group elements), by mzIdentML import ("cluster identifier"s) and by PeptideProteinResolution. Each general group should consist of complete
          indistinguishable groups.

        In both cases, @p probability is the score of the group, of the protein score type of the
        ProteinIdentification (getScoreType(), isHigherScoreBetter()); despite its name it is not necessarily a
        probability (e.g. FalseDiscoveryRate replaces it with the group q-value).

        In mzIdentML (MzIdentMLFile), an indistinguishable group becomes a @c ProteinAmbiguityGroup whose proteins
        are all "leading proteins", and general groups are written as "cluster identifier"s of these groups.
    */
    class OPENMS_DLLAPI ProteinGroup
    {
    public:
      /// Float data array vector type
      typedef OpenMS::DataArrays::FloatDataArray FloatDataArray ;
      typedef std::vector<FloatDataArray> FloatDataArrays;
      /// std::string data array vector type
      typedef OpenMS::DataArrays::StringDataArray StringDataArray ;
      typedef std::vector<StringDataArray> StringDataArrays;
      /// Integer data array vector type
      typedef OpenMS::DataArrays::IntegerDataArray IntegerDataArray ;
      typedef std::vector<IntegerDataArray> IntegerDataArrays;

      /// Probability of this group
      double probability;

      /// Accessions of (indistinguishable) proteins that belong to the same group
      std::vector<std::string> accessions;

      ProteinGroup();

      /// Equality operator
      bool operator==(const ProteinGroup& rhs) const;

      /*
        @brief Comparison operator (for sorting)

        This operator is intended for sorting protein groups in a "best first"
        manner. That means higher probabilities are "less" than lower
        probabilities (!); smaller groups are "less" than larger groups;
        everything else being equal, accessions are compared lexicographically.
      */
      bool operator<(const ProteinGroup& rhs) const;

      /// Float data arrays
      /**
      @name data array methods

      These methods are used to annotate protein group meta information.

      These statements should help you chose which approach to use
        - Access to meta info arrays is slower than to a member variable
        - Access to meta info arrays is faster than to a %MetaInfoInterface
        - Meta info arrays are stored when using mzML format for storing
    */
    //@{
      /// Returns a const reference to the float meta data arrays
      const FloatDataArrays& getFloatDataArrays() const;

      /// Returns a mutable reference to the float meta data arrays
      FloatDataArrays& getFloatDataArrays()
      {
        return float_data_arrays_;
      }

      /// Sets the float meta data arrays
      void setFloatDataArrays(const FloatDataArrays& fda);

      /// Returns a const reference to the string meta data arrays
      const StringDataArrays& getStringDataArrays() const;

      /// Returns a mutable reference to the string meta data arrays
      StringDataArrays& getStringDataArrays();

      /// Sets the string meta data arrays
      void setStringDataArrays(const StringDataArrays& sda);

      /// Returns a const reference to the integer meta data arrays
      const IntegerDataArrays& getIntegerDataArrays() const;

      /// Returns a mutable reference to the integer meta data arrays
      IntegerDataArrays& getIntegerDataArrays();

      /// Sets the integer meta data arrays
      void setIntegerDataArrays(const IntegerDataArrays& ida);

      /// Returns a mutable reference to the first integer meta data array with the given name
      IntegerDataArray& getIntegerDataArrayByName(const std::string& name);

      /// Returns a mutable reference to the first string meta data array with the given name
      StringDataArray& getStringDataArrayByName(const std::string& name);

      /// Returns a mutable reference to the first float meta data array with the given name
      FloatDataArray& getFloatDataArrayByName(const std::string& name);

      /// Returns a const reference to the first integer meta data array with the given name
      const IntegerDataArray& getIntegerDataArrayByName(const std::string& name) const;

      /// Returns a const reference to the first string meta data array with the given name
      const StringDataArray& getStringDataArrayByName(const std::string& name) const;

      /// Returns a const reference to the first float meta data array with the given name
      const FloatDataArray& getFloatDataArrayByName(const std::string& name) const;

    private:
      /// Float data arrays
      FloatDataArrays float_data_arrays_;

      /// std::string data arrays
      StringDataArrays string_data_arrays_;

      /// Integer data arrays
      IntegerDataArrays integer_data_arrays_;
    };

    /// Peak mass type
    enum class PeakMassType
    {
      MONOISOTOPIC,
      AVERAGE,
      SIZE_OF_PEAKMASSTYPE
    };

    /// Names corresponding to peak mass types
    static const std::string NamesOfPeakMassType[static_cast<size_t>(PeakMassType::SIZE_OF_PEAKMASSTYPE)];

    /// returns all peak mass type names known to OpenMS
    static StringList getAllNamesOfPeakMassType();

    /// Search parameters of the DB search
    struct OPENMS_DLLAPI SearchParameters :
      public MetaInfoInterface
    {
      std::string db; ///< The used database
      std::string db_version; ///< The database version
      std::string taxonomy; ///< The taxonomy restriction
      std::string charges; ///< The allowed charges for the search
      PeakMassType mass_type; ///< Mass type of the peaks
      std::vector<std::string> fixed_modifications; ///< Used fixed modifications
      std::vector<std::string> variable_modifications; ///< Allowed variable modifications
      UInt missed_cleavages; ///< The number of allowed missed cleavages
      double fragment_mass_tolerance; ///< Mass tolerance of fragment ions (Dalton or ppm)
      bool fragment_mass_tolerance_ppm; ///< Mass tolerance unit of fragment ions (true: ppm, false: Dalton)
      double precursor_mass_tolerance; ///< Mass tolerance of precursor ions (Dalton or ppm)
      bool precursor_mass_tolerance_ppm; ///< Mass tolerance unit of precursor ions (true: ppm, false: Dalton)
      Protease digestion_enzyme; ///< The cleavage site information in details (from ProteaseDB)
      EnzymaticDigestion::Specificity enzyme_term_specificity; ///< The number of required cutting-rule matching termini during search (none=0, semi=1, or full=2)

      SearchParameters();
      /// Copy constructor
      SearchParameters(const SearchParameters&) = default;
      /// Move constructor
      SearchParameters(SearchParameters&&) = default;
      /// Destructor
      ~SearchParameters() = default;

      /// Assignment operator
      SearchParameters& operator=(const SearchParameters&) = default;
      /// Move assignment operator
      SearchParameters& operator=(SearchParameters&&)& = default;

      bool operator==(const SearchParameters& rhs) const;

      bool operator!=(const SearchParameters& rhs) const;

      /// returns the charge range from the search engine settings as a pair of ints
      std::pair<int,int> getChargeRange() const;

      /// Tests if these search engine settings are mergeable with @p sp
      /// depending on the given @p experiment_type.
      /// Modifications are compared as sets. Databases based on filename.
      /// "labeled_MS1" experiments additionally allow different modifications.
      bool mergeable(const ProteinIdentification::SearchParameters& sp, const std::string& experiment_type) const;

      private:
      int getChargeValue_(std::string& charge_str) const;
    };

    /** @name Constructors, destructors, assignment operator <br> */
    //@{
    /// Default constructor
    ProteinIdentification();
    /// Copy constructor
    ProteinIdentification(const ProteinIdentification&) = default;
    /// Move constructor
    ProteinIdentification(ProteinIdentification&&) = default;
    /// Destructor
    virtual ~ProteinIdentification();

    /// Assignment operator
    ProteinIdentification& operator=(const ProteinIdentification&) = default;
    /// Move assignment operator
    ProteinIdentification& operator=(ProteinIdentification&&) = default;

    /// Equality operator
    bool operator==(const ProteinIdentification& rhs) const;
    /// Inequality operator
    bool operator!=(const ProteinIdentification& rhs) const;
    //@}

    ///@name Protein hit information (public members)
    //@{
    /// Returns the protein hits
    const std::vector<ProteinHit>& getHits() const;
    /// Returns the protein hits (mutable)
    std::vector<ProteinHit>& getHits();
    /// Appends a protein hit
    void insertHit(const ProteinHit& input);
    /// Appends a protein hit
    void insertHit(ProteinHit&& input);

    /**
        @brief Sets the protein hits

        @note This may invalidate (indistinguishable) protein groups! If necessary, use e.g. @p IDFilter::updateProteinGroups to update the groupings.
     */
    void setHits(const std::vector<ProteinHit>& hits);

    /// Finds a protein hit by accession (returns past-the-end iterator if not found)
    std::vector<ProteinHit>::iterator findHit(const std::string& accession);

    /// Returns the general protein groups (clusters of indistinguishable groups sharing peptides, see ProteinGroup)
    const std::vector<ProteinGroup>& getProteinGroups() const;
    /// Returns the general protein groups (mutable, see ProteinGroup)
    std::vector<ProteinGroup>& getProteinGroups();
    /// Appends a new general protein group (see ProteinGroup)
    void insertProteinGroup(const ProteinGroup& group);

    /// Returns the indistinguishable protein groups (see ProteinGroup)
    const std::vector<ProteinGroup>& getIndistinguishableProteins() const;
    /// Returns the indistinguishable protein groups (mutable, see ProteinGroup)
    std::vector<ProteinGroup>& getIndistinguishableProteins();
    /// Appends new indistinguishable proteins (see ProteinGroup)
    void insertIndistinguishableProteins(const ProteinGroup& group);
    /// Appends singleton groups (with the current score) for every yet ungrouped protein hit
    void fillIndistinguishableGroupsWithSingletons();

    /// Returns the protein significance threshold value
    double getSignificanceThreshold() const;
    /// Sets the protein significance threshold value
    void setSignificanceThreshold(double value);
    /// Returns the protein score type
    const std::string& getScoreType() const;
    /// Sets the protein score type
    void setScoreType(const std::string& type);
    /// Returns true if a higher score represents a better score
    bool isHigherScoreBetter() const;
    /// Sets the orientation of the score (is higher better?)
    void setHigherScoreBetter(bool higher_is_better);
    /// Sorts the protein hits according to their score
    void sort();

    /**
       @brief Compute the coverage (in percent) of all ProteinHits given PeptideHits

       @throws Exception::MissingInformation if ProteinsHits do not have sequence information

       Does not return anything but stores the coverage inside the ProteinHit objects
    */
    void computeCoverage(const PeptideIdentificationList& pep_ids);
    void computeCoverage(const ConsensusMap& cmap, bool use_unassigned_ids);
    //@}

    /**
       @brief Compute the modifications of all ProteinHits given PeptideHits

      For every protein accession, the pair of position and modification is returned.
      Because fixed modifications might not be of interest, a list can be provided to skip those.
    */
    void computeModifications(
      const PeptideIdentificationList& pep_ids,
      const StringList& skip_modifications);
    void computeModifications(
      const ConsensusMap& cmap,
      const StringList& skip_modifications,
      bool use_unassigned_ids);


    ///@name General information
    //@{
    /// Returns the date of the protein identification run
    const DateTime& getDateTime() const;
    /// Sets the date of the protein identification run
    void setDateTime(const DateTime& date);
    /// Sets the search engine type
    void setSearchEngine(const std::string& search_engine);
    /// Returns the type of search engine used
    const std::string& getSearchEngine() const;
    /// Return the type of search engine that was first applied (e.g., before percolator or consensusID) or "Unknown"
    const std::string getOriginalSearchEngineName() const;
    /// Sets the search engine version
    void setSearchEngineVersion(const std::string& search_engine_version);
    /// Returns the search engine version
    const std::string& getSearchEngineVersion() const;
    /// Sets the inference engine type
    void setInferenceEngine(const std::string& search_engine);
    /// Returns the type of search engine used
    const std::string getInferenceEngine() const;
    /// Sets the search engine version
    void setInferenceEngineVersion(const std::string& inference_engine_version);
    /// Returns the search engine version
    const std::string getInferenceEngineVersion() const;
    /// Sets the search parameters
    void setSearchParameters(const SearchParameters& search_parameters);
    /// Sets the search parameters (move)
    void setSearchParameters(SearchParameters&& search_parameters);
    /// Returns the search parameters
    const SearchParameters& getSearchParameters() const;
    /// Returns the search parameters (mutable)
    SearchParameters& getSearchParameters();
    /// Returns the identifier
    const std::string& getIdentifier() const;
    /// Sets the identifier
    void setIdentifier(const std::string& id);
    /**
       Set the file paths to the primary MS runs (usually the mzML files obtained after data conversion from raw files)

       The paths are stored as the meta value 'spectra_data' ('spectra_data_raw' for @p raw). An empty list names no
       files and is not stored: it removes the meta value, so a run without files has no 'spectra_data'.

       @param[in] s The file paths
       @param[in] raw Store paths to the raw files (or equivalent) rather than mzMLs
    */
    void setPrimaryMSRunPath(const StringList& s, bool raw = false);

    /// set the file path to the primary MS run but try to use the mzML annotated in the MSExperiment.
    void setPrimaryMSRunPath(const StringList& s, MSExperiment& e);
    /// Append file paths to the primary MS runs (an empty list changes nothing)
    void addPrimaryMSRunPath(const std::string& s, bool raw = false);
    /// @copydoc addPrimaryMSRunPath(const std::string&, bool)
    void addPrimaryMSRunPath(const StringList& s, bool raw = false);

    /**
       @brief Remove empty file lists ('spectra_data', 'spectra_data_raw')

       An empty list names no files and means the same as no list, so it is not stored (see setPrimaryMSRunPath()).
       File readers call this for files written before OpenMS 3.7, which may contain one.
    */
    void removeEmptyPrimaryMSRunPaths();

    /**
       Get the file paths to the primary MS runs

       @param[out] output The file paths
       @param[in] raw Get raw files (or equivalent) instead of mzMLs
    */
    void getPrimaryMSRunPath(StringList& output, bool raw = false) const;

    /// get the number of primary MS runs involve in this ID run
    Size nrPrimaryMSRunPaths(bool raw = false) const;

    /// Checks if this object has inference data. Looks for "InferenceEngine" metavalue.
    /// If not, falls back to old behaviour of reading the search engine name.
    bool hasInferenceData() const;

    /// Checks if the search engine name matches an inference engine known to OpenMS.
    bool hasInferenceEngineAsSearchEngine() const;

    /// Checks if the peptide IDs of this IDRun are mergeable with another @p id_run
    /// given an @p experiment_type .
    /// Checks search engine and search engine settings.
    bool peptideIDsMergeable(const ProteinIdentification& id_run, const std::string& experiment_type) const;

    /// Collects all search engine settings registered for the given search engine @p se.
    /// If @p se is empty, the main search engine is used, otherwise it will also search the metavalues.
    std::vector<std::pair<std::string, std::string>> getSearchEngineSettingsAsPairs(const std::string& se = "") const;

    //@}

    /// Copies only metadata (no protein hits or protein groups)
    void copyMetaDataOnly(const ProteinIdentification&);
protected:
    ///@name General information (search engine, parameters and database)
    //@{
    std::string id_;
    std::string search_engine_;
    std::string search_engine_version_;
    SearchParameters search_parameters_;
    DateTime date_;
    //@}

    ///@name Protein hit information (protected members)
    //@{
    std::string protein_score_type_;
    bool higher_score_better_;
    std::vector<ProteinHit> protein_hits_;
    /// General protein groups (clusters of indistinguishable groups that share peptides, see ProteinGroup)
    std::vector<ProteinGroup> protein_groups_;
    /// Indistinguishable proteins: @p accessions[0] is "group leader", @p probability is the group score (see ProteinGroup)
    std::vector<ProteinGroup> indistinguishable_proteins_;
    double protein_significance_threshold_;
    //@}

  private:
    void computeCoverageFromEvidenceMapping_(const std::unordered_map<std::string, std::set<PeptideEvidence>>& map);
    void fillEvidenceMapping_(std::unordered_map<std::string, std::set<PeptideEvidence> >& map_acc_2_evidence,
                              const PeptideIdentificationList& pep_ids) const;

    void fillModMapping_(const PeptideIdentificationList& pep_ids, const StringList& skip_modifications,
                         std::unordered_map<std::string, std::set<std::pair<Size, ResidueModification>>>& prot2mod) const;
  };


} //namespace OpenMS

// Hash function specializations
namespace std
{
  /// std::hash specialization for ProteinIdentification::ProteinGroup
  template<>
  struct hash<OpenMS::ProteinIdentification::ProteinGroup>
  {
    std::size_t operator()(const OpenMS::ProteinIdentification::ProteinGroup& pg) const noexcept
    {
      std::size_t seed = OpenMS::hash_float(pg.probability);
      for (const auto& acc : pg.accessions)
      {
        OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(acc));
      }
      return seed;
    }
  };

  /// std::hash specialization for ProteinIdentification::SearchParameters
  template<>
  struct hash<OpenMS::ProteinIdentification::SearchParameters>
  {
    std::size_t operator()(const OpenMS::ProteinIdentification::SearchParameters& sp) const noexcept
    {
      std::size_t seed = OpenMS::fnv1a_hash_string(sp.db);
      OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(sp.db_version));
      OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(sp.taxonomy));
      OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(sp.charges));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(sp.mass_type)));
      // Hash fixed_modifications
      for (const auto& mod : sp.fixed_modifications)
      {
        OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(mod));
      }
      // Hash variable_modifications
      for (const auto& mod : sp.variable_modifications)
      {
        OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(mod));
      }
      OpenMS::hash_combine(seed, OpenMS::hash_int(sp.missed_cleavages));
      OpenMS::hash_combine(seed, OpenMS::hash_float(sp.fragment_mass_tolerance));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(sp.fragment_mass_tolerance_ppm)));
      OpenMS::hash_combine(seed, OpenMS::hash_float(sp.precursor_mass_tolerance));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(sp.precursor_mass_tolerance_ppm)));
      // Hash digestion_enzyme using the base class hash
      OpenMS::hash_combine(seed, std::hash<OpenMS::DigestionEnzyme>{}(sp.digestion_enzyme));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(sp.enzyme_term_specificity)));
      // Hash MetaInfoInterface base class
      OpenMS::hash_combine(seed, std::hash<OpenMS::MetaInfoInterface>{}(sp));
      return seed;
    }
  };

  /// std::hash specialization for ProteinIdentification
  template<>
  struct hash<OpenMS::ProteinIdentification>
  {
    std::size_t operator()(const OpenMS::ProteinIdentification& pi) const noexcept
    {
      // Hash identifier and search engine info
      std::size_t seed = OpenMS::fnv1a_hash_string(pi.getIdentifier());
      OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(pi.getSearchEngine()));
      OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(pi.getSearchEngineVersion()));
      // Hash SearchParameters
      OpenMS::hash_combine(seed, std::hash<OpenMS::ProteinIdentification::SearchParameters>{}(pi.getSearchParameters()));
      // Hash DateTime
      OpenMS::hash_combine(seed, std::hash<OpenMS::DateTime>{}(pi.getDateTime()));
      // Hash protein_hits
      for (const auto& hit : pi.getHits())
      {
        OpenMS::hash_combine(seed, OpenMS::hash_float(hit.getScore()));
        OpenMS::hash_combine(seed, OpenMS::hash_int(hit.getRank()));
        OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(hit.getAccession()));
        OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(hit.getSequence()));
        OpenMS::hash_combine(seed, OpenMS::hash_float(hit.getCoverage()));
      }
      // Hash protein_groups
      for (const auto& group : pi.getProteinGroups())
      {
        OpenMS::hash_combine(seed, std::hash<OpenMS::ProteinIdentification::ProteinGroup>{}(group));
      }
      // Hash indistinguishable_proteins
      for (const auto& group : pi.getIndistinguishableProteins())
      {
        OpenMS::hash_combine(seed, std::hash<OpenMS::ProteinIdentification::ProteinGroup>{}(group));
      }
      // Hash score type and threshold
      OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(pi.getScoreType()));
      OpenMS::hash_combine(seed, OpenMS::hash_float(pi.getSignificanceThreshold()));
      OpenMS::hash_combine(seed, OpenMS::hash_int(static_cast<int>(pi.isHigherScoreBetter())));
      // Hash MetaInfoInterface base class
      OpenMS::hash_combine(seed, std::hash<OpenMS::MetaInfoInterface>{}(pi));
      return seed;
    }
  };
} // namespace std
