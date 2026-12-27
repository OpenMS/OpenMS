// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Andreas Bertsch $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/DATASTRUCTURES/StringUtils.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CHEMISTRY/ModificationDataProvider.h>

#include <set>
#include <memory>  // unique_ptr
#include <unordered_map>

namespace OpenMS
{
  // forward declarations
  class Residue;

  /** @ingroup Chemistry

      @brief database which holds all residue modifications from UniMod

      This singleton class serves as a storage of the available modifications
      represented by UniMod (www.unimod.org). The modifications are identified
      by their name and possibly other IDs from UniMod or the PSI-MOD ontology.
      Modifications can have different specificities, e.g. they can occur only
      at the termini, anywhere or only at specific amino acids.

      The modifications are defined in share/OpenMS/CHEMISTRY/unimod.xml and
      in share/OpenMS/CHEMISTRY/PSI-MOD.obo. The unimod file can be directly
      downloaded from unimod.org and replaced if the modifications change.

      To add a new modification, not contained in UniMod, one should follow
      the way described at the unimod.org website and download the file then
      from unimod.org. The same can be done to add support for the modifications
      to search engines, e.g. Mascot.

      In some scenarios, it might be useful to define different modification
      databases. This can be done by providing a path through
      initializeModificationsDB(), however it is important that this is done
      *before* the first call to getInstance().
  */
  class OPENMS_DLLAPI ModificationsDB
  {
public:

    /// Returns a pointer to the modifications DB (singleton)
    /// @note Immutable from a caller's perspective: the reference modifications (UniMod/PSI-MOD)
    ///       loaded at construction never change. addModification() only interns previously unseen
    ///       modifications into a thread-safe, idempotent pool; the const-qualified API reflects this.
    static const ModificationsDB* getInstance();

    /// Initializes the modification DB with non-default modification files (can only be done once)
    static const ModificationsDB* initializeModificationsDB(std::string unimod_file = "CHEMISTRY/unimod.xml", std::string custommod_file = "CHEMISTRY/custom_mods.xml", std::string psimod_file = "CHEMISTRY/PSI-MOD.obo", std::string xlmod_file = "CHEMISTRY/XLMOD.obo");

    /// Check whether ModificationsDB was instantiated before
    static bool isInstantiated();

    /**
      @brief Construct from data providers (no file I/O performed by this constructor).

      Use this constructor for dependency injection, e.g., with InMemoryDataProvider
      for testing or custom providers for alternative data sources.

      @param[in] providers Vector of data providers; each will be called once to load modifications.
    */
    explicit ModificationsDB(std::vector<std::unique_ptr<ModificationDataProvider>> providers);

    /// Destructor (public so non-singleton instances created via provider constructor can be destroyed)
    virtual ~ModificationsDB();

    friend class CrossLinksDB;
    // for access to addNewModification_ (without checking presence)
    friend class Residue;
    friend class AASequence;

    /// Returns the number of modifications read from the unimod.xml file
    Size getNumberOfModifications() const;

    /**
       @brief Returns the modification with the given index.
       note: out-of-bounds check is only performed in debug mode.
    */
    const ResidueModification* getModification(Size index) const;

    /**
       @brief Collects all modifications which have the given name as synonym
       @todo use set as return value. Would be more efficient in pyopenms

       If @p residue is set, only modifications with matching residue of origin are considered.
       If @p term_spec is set, only modifications with matching term specificity are considered.
        The resulting set of modifications will be empty if no modification exists that fulfills the criteria.
    */
    void searchModifications(std::set<const ResidueModification*>& mods,
                             const std::string& mod_name,
                             const std::string& residue = "",
                             ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;

   /**
      @brief Returns a pointer to an exact match of the given modification if present in the DB.

      This should be used if e.g. only a stack copy of the modification is available but you need
      a pointer to the modification in the database.

      @return The matching modification given the constraints. Returns nullptr
      if no modification exists that is an exact match accoring to the equals operator.
   */
   const ResidueModification* searchModification(const ResidueModification& mod_in) const;

    /**
       @brief Returns the modification which has the given name as synonym (fast version)

       Unlike searchModifications(), only returns the one occurrence of the
       modification (the last occurrence). It is therefore required to check @p
       multiple_matches to ensure that only a single modification was found.

       If @p residue is set, only modifications with matching residue of origin are considered.
       If @p term_spec is set, only modifications with matching term specificity are considered.

       @return The matching modification given the constraints. Returns nullptr
       if no modification exists that fulfills the criteria. If multiple
       modifications are found, the @p multiple_matches flag will be set.
    */
    const ResidueModification* searchModificationsFast(const std::string& mod_name,
                                                       bool& multiple_matches,
                                                       const std::string& residue = "",
                                                       ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;

    /**
       @brief Returns the modification with the given name

       If @p residue is set, only modifications with matching residue of origin are considered.
       If @p term_spec is set, only modifications with matching term specificity are considered.

       If more than one matching modification is found, the first one is returned with a warning.

        @note Will never return a null pointer, instead will throw an exceptions.
       
        @throw Exception::ElementNotFound if no modification named @p mod_name exists (via searchModifications())
       @throw Exception::InvalidValue if no matching modification exists
    */
    const ResidueModification* getModification(const std::string& mod_name, const std::string& residue = "", ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;

    /// Returns true if the modification exists
    bool has(const std::string& modification) const;

    /**
       @brief Add a new modification to ModificationsDB.
       If the modification already exists (based on its fullID) it is not added.
       @return a pointer to the modification in the ModificationDB (which can differ from input if mod was already present).

       @param[in] new_mod Owning pointer, which transfers ownership to ModificationsDB (mod might get deleted if already present!)
    */
    const ResidueModification* addModification(std::unique_ptr<ResidueModification> new_mod) const;

    /**
       @brief Add a new modification to ModificationsDB.
       If the modification already exists (based on its fullID) it is not added. A copy will be made on the heap and added to the ModificationsDB otherwise.
       @return a pointer to the modification in the ModificationDB (which can differ from input if mod was already present).

       @param[in] new_mod The new modification object. A copy will be made on the heap and added to the ModificationsDB if not already present.
    */
    const ResidueModification* addModification(const ResidueModification& new_mod) const;

    /**
       @brief Register a modification definition read from a file or supplied by a tool.

       The same FullId is the same modification: the first definition wins, re-registration is silent,
       and a different chemistry under an existing FullId logs a warning and keeps the existing entry.
       The stored copy is marked Provenance::DEFINED.

       @return the entry for this FullId (the pre-existing one if already present)
       @throws Exception::MissingInformation if the definition has no Id
    */
    const ResidueModification* registerDefinition(const ResidueModification& definition) const;

    /// Is @p name (an Id, FullId or FullName) registered with Provenance::DEFINED? Unlike has(), false for vocabulary entries.
    bool hasDefinedModification(const std::string& name) const;

    /**
       @brief Returns the index of the modification in the mods_ vector; a unique name must be given

       return numeric_limits<Size>::max() if not exactly one matching modification was found
       or no matching residue or modification were found

       @throw Exception::ElementNotFound if not exactly one matching modification was found. 
    */
    Size findModificationIndex(const std::string& mod_name) const;

    /**
       @brief Collects all modifications with delta mass inside a tolerance window
       @warning This function adds the results in the order of appearance in the DB, not considering proximity in mass. Use searchModificationsByDiffMonoMassSorted for this.

       If @p residue is set, only modifications with matching residue of origin are considered.
       If @p term_spec is set, only modifications with matching term specificity are considered.

       @note Modifications without a mass difference (e.g. PSI-MOD terms that describe a residue
       rather than a change to it, so that getDiffMonoMass() is 0) cannot explain a mass shift and
       are only considered if @p mass is exactly 0.0.
    */
    void searchModificationsByDiffMonoMass(std::vector<std::string>& mods, double mass, double max_error, const std::string& residue = "", ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;
    void searchModificationsByDiffMonoMass(std::vector<const ResidueModification*>& mods, double mass, double max_error, const std::string& residue = "", ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;

    /**
     @brief Collects all modifications with delta mass inside a tolerance window and adds them sorted
     by mass difference

     If @p residue is set, only modifications with matching residue of origin are considered.
     If @p term_spec is set, only modifications with matching term specificity are considered.

     @note Modifications without a mass difference (e.g. PSI-MOD terms that describe a residue
     rather than a change to it, so that getDiffMonoMass() is 0) cannot explain a mass shift and
     are only considered if @p mass is exactly 0.0.
    */
    void searchModificationsByDiffMonoMassSorted(std::vector<std::string>& mods, double mass, double max_error, const std::string& residue = "", ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;
    void searchModificationsByDiffMonoMassSorted(std::vector<const ResidueModification*>& mods, double mass, double max_error, const std::string& residue = "", ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;


    /** @brief Returns the best matching modification for the given delta mass and residue

        Query the modifications DB to get the best matching modification with
        the given delta mass at the given residue (NULL pointer means no result,
        maybe the maximal error tolerance needs to be increased). Possible
        input for CAM modification would be a delta mass of 57 and a residue
        of "C".

        @note If there are multiple possible matches with equal masses, it
        will choose the _first_ match which defaults to the first matching
        UniMod entry.

        @note Modifications without a mass difference (e.g. PSI-MOD terms that
        describe a residue rather than a change to it, so that
        getDiffMonoMass() is 0) cannot explain a mass shift and are only
        considered if @p mass is exactly 0.0. Without this, every small
        @p mass would resolve to such a term.

        @param[in] mass The monoisotopic mass difference (delta mass) to search for
        @param[in] max_error The maximal mass error in the modification search
        @param[in] residue The residue at which the modifications occurs
        @param[in] term_spec Only modifications with matching term specificity are considered.

        @return A pointer to the best matching modification (or NULL if none was found)

    */
    const ResidueModification* getBestModificationByDiffMonoMass(double mass, double max_error, const std::string& residue = "", ResidueModification::TermSpecificity term_spec = ResidueModification::NUMBER_OF_TERM_SPECIFICITY) const;

    /// Collects all modifications that can be used for identification searches
    void getAllSearchModifications(std::vector<std::string>& modifications) const;

    /// Writes tab separated entries: FullId,FullName,Origin,AA,TerminusSpecificity,DiffMonoMass (including header) to TSV file
    void writeTSV(const std::string& filename) const;

  protected:

    /// Stores whether ModificationsDB was instantiated before
    static bool is_instantiated_;

    /// Stores the modifications (mutable: the singleton interns runtime-encountered mods through a const API; see getInstance())
    mutable std::vector<ResidueModification*> mods_;

    /// Stores the mappings of (unique) names to the modifications (mutable; see mods_)
    mutable std::unordered_map<std::string, std::set<const ResidueModification*> > modification_names_;

    /** @brief Helper function to check if a residue matches the origin for a modification
     *
     * Special cases are handled as follows:
     *   * if the origin of the modification is not "X" (everything), then the
     *     residue either needs to match the origin exactly or it must be one of "X", ".", or "?"
     *   * if the origin of the modification is "X" (can match any amino acid),
     *     then any residue should match -- except if the modification is
     *     user-defined and maps to an unknown amino acid (indicated by "X")
     *
     * Underlying logic to determine whether a given residue matches the
     * modification: if the modification does not have origin of "X"
     * (everything) then it is sufficient to check that the residue matches the origin
     *
    */
    bool residuesMatch_(const char residue, const ResidueModification* curr_mod) const;

private:

    /// Copy constructor (disabled)
    ModificationsDB(const ModificationsDB&) = delete;

    /// Assignment operator (disabled)
    ModificationsDB& operator=(const ModificationsDB&) = delete;

    /// Does @p mod match @p residue (see residuesMatch_()) and @p term_spec (NUMBER_OF_TERM_SPECIFICITY matches any)?
    bool siteMatches_(const char residue, ResidueModification::TermSpecificity term_spec, const ResidueModification* mod) const;

    /// Modifications matching @p mass within @p max_error at @p residue / @p term_spec, in DB order or (stably) sorted by mass error
    std::vector<const ResidueModification*> collectByDiffMonoMass_(double mass, double max_error, const std::string& residue,
                                                                   ResidueModification::TermSpecificity term_spec, bool sort_by_error) const;

    /**
       @brief Add a new modification to ModificationsDB without checking if it was inside already.

       @param[in] new_mod A copy will be made on the heap and added to the modification if not already present.
    */
    const ResidueModification* addNewModification_(const ResidueModification& new_mod) const;

    /// Loads and indexes modifications from the given providers
    void loadFromProviders_(std::vector<std::unique_ptr<ModificationDataProvider>>& providers);
  };
}
