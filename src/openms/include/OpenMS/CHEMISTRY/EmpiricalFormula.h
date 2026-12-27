// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow, Ahmed Khalil $
// $Authors: Andreas Bertsch, Chris Bielow $
// --------------------------------------------------------------------------
//
#pragma once

#include <iosfwd>
#include <algorithm>
#include <map>
#include <set>
#include <string>
#include <functional>
#include <vector>

#include <OpenMS/CONCEPT/Types.h>
#include <OpenMS/CONCEPT/HashUtils.h>
#include <OpenMS/CHEMISTRY/Element.h>

namespace OpenMS
{
  class ElementDB;
  class IsotopeDistribution;
  class IsotopePatternGenerator;
  class CoarseIsotopePatternGenerator;

  /**
    @ingroup Chemistry

    @brief Representation of an empirical formula

    The formula can be used as follows: elements are represented through its symbol or full name.
    The symbol or name is followed by a number. If not, the frequency is set to one. Examples
    are CH3OH or CarbonHydrogen3OH. The names must start with an capital letter (symbols always have
    an upper-case letter at the beginning). Additionally charges can be used with '+' followed by
    a number, if no number follows the charge of +1 is set. Negative charges can be added using a '-'
    sign. However, negative charges are only set if the last element in the string also has a number.
    E.g. H4C-1, does not set a negative charge, only -1 Carbon atoms, correctly it should be stated
    H4C-1-.

    This class also supports the usage of specific isotopes. By default "C" describes not one isotope
    but a natural distribution or different isotopes. This distribution can be accessed via the
    member getIsotopeDistribution().

    If one wants only use a specific isotope, it can be specified using "(",")"
    brackets. For example, to specify 13C a heavy isotope of carbon it is
    expressed as "(13)C". The isotope distribution of that instance contains
    only one isotope, 13C itself with a frequency of 100%. It is possible to
    mix isotopes, for example "(13)C1CH6O" specifies an ethanol molecule with
    one 12C and one 13C isotope.

    Instances EmpiricalFormula support a (limited) set of mathematical operations. Additions and subtractions
    are supported in different flavors. However, one must be careful, because this can lead to negative
    frequencies. In most cases this might be misleading, however, the class therefore supports difference
    formulae. E.g. formula differences of reactions from post-translational modifications.
  */

  class OPENMS_DLLAPI EmpiricalFormula
  {

protected:
    /**
      @brief Orders the elements of a formula independently of where the Element objects are in memory

      By atomic number, then by the length and the text of the symbol: an element ("C") comes before its isotopes, which
      ElementDB names by their mass number ("(12)C", "(13)C"), and the isotopes come in the order of their mass numbers.
      Iterating over a formula (e.g. to sum up its weight) therefore visits the elements in the same order in every run;
      the addresses of the Element objects differ between runs (e.g. with the randomized heap of Windows), and a
      different order of the additions changes the last bits of the weights. ElementDB keeps atomic number and symbol
      when it updates an element. Only distinct elements with the same atomic number and symbol are ordered by address.
    */
    struct ElementLess_
    {
      bool operator()(const Element* a, const Element* b) const
      {
        if (a == nullptr || b == nullptr) return std::less<const Element*>()(a, b);
        if (a->getAtomicNumber() != b->getAtomicNumber()) return a->getAtomicNumber() < b->getAtomicNumber();
        const std::string& symbol_a = a->getSymbol();
        const std::string& symbol_b = b->getSymbol();
        if (symbol_a.size() != symbol_b.size()) return symbol_a.size() < symbol_b.size();
        if (symbol_a != symbol_b) return symbol_a < symbol_b;
        return std::less<const Element*>()(a, b);
      }
    };

	  /// Internal typedef for the used map type (elements in the order of ElementLess_)
	  typedef std::map<const Element*, SignedSize, ElementLess_> MapType_;

public:
    /** @name Typedefs
    */
    //@{
    /// Iterators
    typedef MapType_::const_iterator ConstIterator;
    typedef MapType_::const_iterator const_iterator;
    typedef MapType_::iterator Iterator;
    typedef MapType_::iterator iterator;
    //@}

    /** @name Constructors and Destructors
    */
    //@{
    /// Default constructor
    EmpiricalFormula();

    /// Copy constructor
    EmpiricalFormula(const EmpiricalFormula&) = default;

    /// Move constructor
    EmpiricalFormula(EmpiricalFormula&&) = default;

    /**
      Constructor from an OpenMS String

      @throw throws ParseError if the formula cannot be parsed
    */
    explicit EmpiricalFormula(const std::string& rhs);

    /// Constructor with element pointer and number
    EmpiricalFormula(SignedSize number, const Element* element, SignedSize charge = 0);

    /// Destructor
    virtual ~EmpiricalFormula();
    //@}

     /**
     @brief Create EmpiricalFormula object from a String

     @param[in] rhs Input string

     @throws Exception::ParseError if the formula cannot be parsed
   */
    static EmpiricalFormula fromString(const std::string& rhs)
    {
      EmpiricalFormula ef(rhs);
      return ef;
    }

    /** @name Accessors
    */
    //@{
    /// returns the monoisotopic (most abundant isotope per element) weight of the formula (includes proton charges)
    double getMonoWeight() const;

    /// returns the sum of the lightest isotopes per element in the formula (includes proton charges)
    double getLightestIsotopeWeight() const;

    /// returns the average weight of the formula (includes proton charges)
    double getAverageWeight() const;

    /// returns the total number of discrete isotopes
    double calculateTheoreticalIsotopesNumber() const;

    /**
      @brief Fills this EmpiricalFormula with an approximate elemental composition for a given average weight and approximate elemental stoichiometry

      @param[in] average_weight Average weight to estimate an EmpiricalFormula for
      @param[in] C The approximate relative stoichiometry of Carbons to other elements in this molecule
      @param[in] H The approximate relative stoichiometry of Hydrogens to other elements in this molecule
      @param[in] N The approximate relative stoichiometry of Nitrogens to other elements in this molecule
      @param[in] O The approximate relative stoichiometry of Oxygens to other elements in this molecule
      @param[in] S The approximate relative stoichiometry of Sulfurs to other elements in this molecule
      @param[in] P The approximate relative stoichiometry of Phosphoruses to other elements in this molecule

      @return bool flag for whether the approximation succeeded without requesting negative hydrogens. true = no problems, 1 = negative hydrogens requested.
    */
    bool estimateFromWeightAndComp(double average_weight, double C, double H, double N, double O, double S, double P);

    /**
      @brief Fills this EmpiricalFormula with an approximate elemental composition for a given monoisotopic weight and approximate elemental stoichiometry

      @param[in] mono_weight Monoisotopic weight to estimate an EmpiricalFormula for
      @param[in] C The approximate relative stoichiometry of Carbons to other elements in this molecule
      @param[in] H The approximate relative stoichiometry of Hydrogens to other elements in this molecule
      @param[in] N The approximate relative stoichiometry of Nitrogens to other elements in this molecule
      @param[in] O The approximate relative stoichiometry of Oxygens to other elements in this molecule
      @param[in] S The approximate relative stoichiometry of Sulfurs to other elements in this molecule
      @param[in] P The approximate relative stoichiometry of Phosphoruses to other elements in this molecule

      @return bool flag for whether the approximation succeeded without requesting negative hydrogens. true = no problems, 1 = negative hydrogens requested.
    */
    bool estimateFromMonoWeightAndComp(double mono_weight, double C, double H, double N, double O, double S, double P);

    /**
      @brief Fills this EmpiricalFormula with an approximate elemental composition for a given average weight,
      exact number of sulfurs, and approximate elemental stoichiometry

      @param[in] average_weight Average weight to estimate an EmpiricalFormula for
      @param[in] S The exact number of Sulfurs in this molecule
      @param[in] C The approximate relative stoichiometry of Carbons to other elements (excluding Sulfur) in this molecule
      @param[in] H The approximate relative stoichiometry of Hydrogens to other elements (excluding Sulfur) in this molecule
      @param[in] N The approximate relative stoichiometry of Nitrogens to other elements (excluding Sulfur) in this molecule
      @param[in] O The approximate relative stoichiometry of Oxygens to other elements (excluding Sulfur) in this molecule
      @param[in] P The approximate relative stoichiometry of Phosphoruses to other elements (excluding Sulfur) in this molecule

      @return bool flag for whether the approximation succeeded without requesting negative hydrogens. true = no problems, false = negative hydrogens requested.
   */
    bool estimateFromWeightAndCompAndS(double average_weight, UInt S, double C, double H, double N, double O, double P);


    /**
      @brief returns the isotope distribution of the formula
      The details of the calculation of the isotope distribution
      are described in the doc to the CoarseIsotopePatternGenerator class.

      @param[in] method the method that will be used for the calculation of the IsotopeDistribution
    */
    IsotopeDistribution getIsotopeDistribution(const IsotopePatternGenerator& method) const;

    /**
      @brief returns the fragment isotope distribution of this given a precursor formula
      and conditioned on a set of isolated precursor isotopes.

      The max_depth of the isotopic distribution is set to max(precursor_isotopes)+1.
      @param[in] precursor the empirical formula of the precursor
      @param[in] precursor_isotopes the precursor isotopes that were isolated
      @param[in] method the method that will be used for the calculation of the IsotopeDistribution
      @return the conditional IsotopeDistribution of the fragment
    */
    IsotopeDistribution getConditionalFragmentIsotopeDist(const EmpiricalFormula& precursor,
                                                          const std::set<UInt>& precursor_isotopes,
                                                          const CoarseIsotopePatternGenerator& method) const;

    /// returns the number of atoms for a certain @p element (can be negative)
    SignedSize getNumberOf(const Element* element) const;

    /// returns the atoms total (not absolute: negative counts for certain elements will reduce the overall count). Negative result is possible.
    SignedSize getNumberOfAtoms() const;

    /// returns the charge
    Int getCharge() const;

    /// sets the charge
    void setCharge(Int charge);

    /**
      @brief Makes ionization explicit: adds @p count copies of @p adduct (default: a hydrogen atom)
             to the formula and resets the charge to zero.

      This is the recommended, explicit replacement for relying on the implicit charge handling of the
      isotope pattern generators (CoarseIsotopePatternGenerator / FineIsotopePatternGenerator), which
      silently added 'charge'-many hydrogen atoms. After calling this, the formula is neutral but its
      composition (and therefore its mass and isotope pattern) reflects the added adducts, so an isotope
      pattern generated from the result is shifted exactly as the deprecated implicit behavior did.

      Example (reproduces the old @c setCharge(q) pattern):
      @code
      EmpiricalFormula ef("C6H12O6");
      ef.addChargeAdduct(2);              // add 2 H atoms, charge is now 0
      gen.run(ef);                        // shifted pattern, no deprecation warning
      @endcode

      @note Whole hydrogen @b atoms (proton + electron) are added. For a physically exact protonated
            @e m/z you additionally have to divide by the charge and account for the electron mass yourself.

      @warning The charge is always reset to zero, regardless of @p count. When migrating a formula that
               already carries a non-zero charge, pass that charge explicitly (e.g.
               @c ef.addChargeAdduct(ef.getCharge()) ); passing a @p count that does not match the
               existing charge yields a composition inconsistent with the original ion.
      @note A negative @p count subtracts adduct atoms and may drive an element's count below zero
            (e.g. removing an adduct the formula does not contain), mirroring EmpiricalFormula's general
            support for negative element counts.

      @param[in] count Number of adducts to add (typically the intended charge); negative values remove adducts.
      @param[in] adduct The adduct added per charge, as an OpenMS formula string (default: "H").
      @return reference to *this (for chaining)
      @throw Exception::ParseError if @p adduct cannot be parsed as a valid formula string
    */
    EmpiricalFormula& addChargeAdduct(Int count = 1, const std::string& adduct = "H");

    /// returns the formula as a string (charges are not included)
    std::string toString() const;

    /// returns the formula as a map (charges are not included)
    std::map<std::string, int> toMap() const;
    //@}

    /** Assignment
    */
    //@{

    /// Assignment operator
    EmpiricalFormula& operator=(const EmpiricalFormula&) = default;

    /// Move assignment operator
    EmpiricalFormula& operator=(EmpiricalFormula&&) & = default;

    /// adds the elements of the given formula
    EmpiricalFormula& operator+=(const EmpiricalFormula& rhs);

    /// multiplies the elements and charge with a factor
    EmpiricalFormula operator*(const SignedSize& times) const;

    /// adds the elements of the given formula and returns a new formula
    EmpiricalFormula operator+(const EmpiricalFormula& rhs) const;

    /// subtracts the elements of a formula
    EmpiricalFormula& operator-=(const EmpiricalFormula& rhs);

    /// subtracts the elements of a formula an returns a new formula
    EmpiricalFormula operator-(const EmpiricalFormula& rhs) const;

    //@}

    /**@name Predicates
    */
    //@{
    /// returns true if the formula does not contain a element
    bool isEmpty() const;

    /// returns true if charge != 0
    bool isCharged() const;

    /// returns true if the formula contains the element
    bool hasElement(const Element* element) const;

    /// returns true if all elements from @p ef are LESS abundant (negative allowed) than the corresponding elements of this EmpiricalFormula
    bool contains(const EmpiricalFormula& ef) const;

    /// returns true if the formulas contain equal elements in equal quantities
    bool operator==(const EmpiricalFormula& rhs) const;

    /// returns true if the formulas differ in elements composition
    bool operator!=(const EmpiricalFormula& rhs) const;

    /// less operator: by number of elements, then charge, then the elements and their counts (elements ordered by atomic number, see begin())
    bool operator<(const EmpiricalFormula& rhs) const;

    //@}

    /// writes the formula to a stream
    friend OPENMS_DLLAPI std::ostream& operator<<(std::ostream& os, const EmpiricalFormula& formula);

    /** @name Iterators

      The elements are visited in order of atomic number; an element comes before its isotopes ("C", "(12)C", "(13)C").
      The order does not depend on the addresses of the Element objects.
    */
    //@{
    inline ConstIterator begin() const { return formula_.begin(); }

    inline ConstIterator end() const { return formula_.end(); }

    inline Iterator begin() { return formula_.begin(); }

    inline Iterator end() { return formula_.end(); }
    //@}

    /** @name Static member functions
     */
    // @TODO: make these static member variables instead?
    //@{
    /// Efficiently generates a formula for hydrogen
    static EmpiricalFormula hydrogen(int n_atoms = 1);

    /// Efficiently generates a formula for water
    static EmpiricalFormula water(int n_molecules = 1);
    //@}

protected:

    /// remove elements with count 0
    void removeZeroedElements_();

    /// shared implementation of estimateFromWeightAndComp() and estimateFromMonoWeightAndComp(), using the given weight getters
    bool estimateFromComp_(double weight, double C, double H, double N, double O, double S, double P,
                           double (Element::*element_weight)() const,
                           double (EmpiricalFormula::*formula_weight)() const);

    MapType_ formula_;

    Int charge_;

    Int parseFormula_(MapType_& ef, const std::string& formula) const;

  };

  OPENMS_DLLAPI std::ostream& operator<<(std::ostream& os, const EmpiricalFormula& formula);

} // namespace OpenMS

// Hash function specialization for EmpiricalFormula
// Placed in std namespace to allow use with std::unordered_map/set
namespace std
{
  /**
   * @brief Hash function for OpenMS::EmpiricalFormula.
   *
   * Computes a hash based on element symbols and their counts,
   * plus the charge. The hash is consistent with operator==.
   *
   * Design decisions:
   * - Uses element symbols (not pointers) to distinguish isotopes like (13)C vs C
   * - Sorts elements by symbol for reproducible hash across runs
   * - FNV-1a based combining for good distribution
   *
   * @note Hash is reproducible across process runs on the same platform.
   */
  template<>
  struct hash<OpenMS::EmpiricalFormula>
  {
    std::size_t operator()(const OpenMS::EmpiricalFormula& ef) const noexcept
    {
      // Collect elements with symbols and sort them by symbol (the map is ordered by atomic number;
      // keeping the symbol order keeps the hash values stable)
      // Use symbols instead of atomic numbers to distinguish isotopes like (13)C vs C
      // Typical formulas have only 4-6 elements, so no need to reserve
      std::vector<std::pair<std::string, OpenMS::SignedSize>> elements;
      for (const auto& [element_ptr, count] : ef)
      {
        elements.emplace_back(element_ptr->getSymbol(), count);
      }

      // Sort by symbol for reproducible hash
      std::sort(elements.begin(), elements.end());

      // Hash in sorted order
      std::size_t seed = 0;
      for (const auto& [symbol, count] : elements)
      {
        OpenMS::hash_combine(seed, OpenMS::fnv1a_hash_string(symbol));
        OpenMS::hash_combine(seed, OpenMS::hash_int(count));
      }

      // Hash the charge
      OpenMS::hash_combine(seed, OpenMS::hash_int(ef.getCharge()));

      return seed;
    }
  };
} // namespace std
