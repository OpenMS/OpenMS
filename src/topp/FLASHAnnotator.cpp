// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Kyowon Jeong $
// $Authors: Kyowon Jeong $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/TOPDOWN/FLASHAnnotatorAlgorithm.h>
#include <OpenMS/ANALYSIS/TOPDOWN/FLASHDeconvAlgorithm.h>
#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/CHEMISTRY/ProForma.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/ANALYSIS/TOPDOWN/TopDownHelperClasses.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <memory>
#include <numeric>
#include <set>
#include <sstream>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
// Doxygen docu
//-------------------------------------------------------------
/**
@page TOPP_FLASHAnnotator FLASHAnnotator

  @brief FLASHAnnotator annotates the PrSMs reported by FLASHTnT on the raw MS2 spectra.

  PrSMs of other tools are read as ProForma 2.0 strings: a tsv file with the columns Scan and ProForma (and optionally
  PrecursorMass) and no ProteinSequence column. Modifications are given by name, accession, formula or mass, on residues, ranges or
  termini. A labile modification ({...}) and one at an unknown position ([...]?) are left out of the fragments, which are
  annotated without them (fragments that hold the unknown site then do not match), and counted in the mass of the ion for the
  -oligomer screen (see ProForma for what is supported). All other columns are written unchanged.

  For each PrSM of a FLASHTnT PrSM file (-out_prsm of FLASHTnT), the theoretical isotope envelope of every terminal
  fragment of the reported proteoform is placed at every plausible charge on the centroided raw MS2 spectrum (profile
  spectra are centroided with PeakPickerHiRes), the way ExD Viewer annotates, and the envelopes that match are kept
  (see FLASHAnnotatorAlgorithm). FLASHAnnotator reports the bond coverage and a PrSM score that is calibrated against
  the chance match rate of mass-shifted decoy fragments in the same spectrum, so that it does not grow with the
  proteoform length.

  The PrSM rows are written unchanged, followed by the columns RawScore (-log10 of the binomial tail probability of the
  matched fragment hypotheses), RawLLR (log-likelihood ratio), RawMatchedFragments, RawFragmentHypotheses, RawChanceRate,
  RawCoveredBonds, RawCoverage(%) and RawCalibrationPPM. -1 marks values that could not be computed (scan not found,
  unknown residue; for RawScore and RawChanceRate also no decoy shifts or no fragment hypothesis); RawLLR and
  RawCalibrationPPM, which can be negative, are NaN then. RawFragmentHypotheses = -1 marks a PrSM that was not annotated.
  -out_annotation lists the accepted envelopes.

  RawScore and RawLLR are evidence scores of a PrSM in its own spectrum, not identification p-values: FLASHTnT selects
  its candidates by tags and blind modifications fitted to the spectrum, so even a wrong candidate matches more fragments
  than a random proteoform. For identification, use target-decoy competition (e.g. the scores of the PrSMs of decoy
  proteins, written by FLASHTnT with -keep_decoy).

  Fragment charges are capped by the precursor charge: the charge of the raw precursor if the precursor mass of the PrSM
  (PrecursorMass) puts an isotope peak in the isolation window at that charge; otherwise the charge implied by the mass
  and the isolation target m/z if that charge does, else the larger of the two. Without a raw charge, the implied charge
  is used; without a precursor mass either, the fragment charges are capped only by algorithm:min_mass_per_charge. The
  proteoform mass is not used: it is not the precursor mass when the precursor is a complex.

  The input mzML must be the raw file FLASHDeconv was run on (FLASHTnT scan numbers refer to it). Only the MS2 spectra of
  the PrSM scans are kept in memory.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_FLASHAnnotator.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_FLASHAnnotator.html
*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES


class TOPPFLASHAnnotator : public TOPPBase
{
public:
  TOPPFLASHAnnotator():
      TOPPBase("FLASHAnnotator",
               "Annotates FLASHTnT PrSMs on the raw MS2 spectra with fragment isotope envelopes and scores them against the chance "
               "match rate.")
  {
  }

protected:
  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "",
                       "Input raw mzML file (profile or centroid) the PrSMs were identified from, or the Thermo .raw file (recognised by its "
                       "extension; read with Thermo's peak picking, so centroided, as ThermoRawFileParser converts it by default; needs OpenMS "
                       "built with WITH_THERMO_RAW and the .NET 8 runtime), or the Bruker timsTOF .d directory or zipped one (.d.zip; recognised "
                       "by its name; read, centroided and numbered by retention time as FLASHDeconv reads it; needs OpenMS built with "
                       "WITH_OPENTIMS, the default).", true);
    setValidFormats_("in", {"mzML",
#ifdef WITH_THERMO_RAW
      "raw",
#endif
#ifdef WITH_OPENTIMS
      "d",
#endif
    });

    registerStringOption_("raw_spectra", "<choice>", "centroid",
                          "Spectra taken from a Thermo .raw input (-in):\n"
                          "- centroid: every scan with Thermo's peak picking, as ThermoRawFileParser and FileConverter convert a .raw file by default.\n"
                          "- profile: every scan as acquired, i.e. profile where the instrument recorded profile and centroided where it centroided; "
                          "profile spectra are centroided here (PeakPickerHiRes), as profile mzML spectra are.\n"
                          "Recognised by the .raw extension; mzML and Bruker .d inputs ignore the option. The default gives the same results as before.", false);
    setValidStrings_("raw_spectra", {"centroid", "profile"});

    registerInputFile_("in_prsm", "<file>", "", "Input PrSM tsv file: -out_prsm of FLASHTnT, or any tsv with the columns Scan and ProForma (optionally PrecursorMass; recognised "
                       "as ProForma when there is no ProteinSequence column). A labile modification ({...}) or one at an unknown position "
                       "([...]?) is not put on the fragments, which are annotated without it (fragments that hold the unknown site do not match), "
                       "and is added to the mass of the ion for -oligomer; give a modification on its residue or terminus to have it on the "
                       "fragments.", true);
    setValidFormats_("in_prsm", ListUtils::create<std::string>("tsv"));

    registerOutputFile_("out", "<file>", "", "Output PrSM tsv file: the input rows followed by the raw annotation columns.", true);
    setValidFormats_("out", ListUtils::create<std::string>("tsv"));

    registerOutputFile_("out_annotation", "<file>", "", "Output tsv file with one row per accepted fragment isotope envelope.", false);
    setValidFormats_("out_annotation", ListUtils::create<std::string>("tsv"));

    registerStringList_("ion_type", "<types>", ListUtils::toStringList(std::vector<std::string> {"auto"}),
                        "Ion types to annotate. 'auto': the ion types of the fragmentation method of each PrSM's spectrum (see -fragmentation): "
                        "HCD, CID: b y; EThcD, EChcD, ECD-HCD: b c y z zp1; ETD, ECD: c zp1 y; UVPD: a b c x y z (untested); they are written "
                        "in the column IonTypes. Any list of b c a y z x zp1 zp2 (zp1, zp2: z+1, z+2) is annotated as given for every PrSM, "
                        "whatever -fragmentation says (as for FLASHTnT).", false);
    setValidStrings_("ion_type", {"auto", "b", "c", "a", "y", "z", "x", "zp1", "zp2"});

    registerStringOption_("fragmentation", "<method>", "auto",
                          "The fragmentation method, which sets the ion types when -ion_type is auto. 'auto': read for each PrSM's spectrum from "
                          "its activation as the file records it (the mzML activation terms, a Thermo .raw file's activation type); ETD or ECD "
                          "with a collisional supplemental activation is EThcD or ECD-HCD; a spectrum without a known activation is annotated with "
                          "b y (a warning gives their count). A file of mixed methods (e.g. HCD and ETD alternating) is annotated spectrum by "
                          "spectrum. Add-on ExD cells (e.g. e-MSion's on Thermo instruments) record their spectra as HCD, so they need this option "
                          "(EChcD or ECD-HCD). Any other value: the method of every spectrum, whatever the file records.", false);
    setValidStrings_("fragmentation", {"auto", "HCD", "CID", "ETD", "ECD", "EThcD", "EChcD", "ECD-HCD", "UVPD"});

    registerIntOption_("precursor_charge", "<charge>", 0,
                       "Precursor charge used for all PrSMs (caps the fragment charges). 0: the charge of the raw precursor if "
                       "the PrecursorMass of the PrSM has an isotope peak in the isolation window at it; else "
                       "round(PrecursorMass / (precursor m/z - proton)) if that charge does, or if the "
                       "raw charge is not annotated; else the larger of the two; without a mass or precursor m/z, no cap other "
                       "than algorithm:min_mass_per_charge. Without a PrecursorMass, a raw charge of 1 at which the precursor "
                       "would be lighter than the proteoform (Thermo native runs record 1 when the charge is unknown) is "
                       "ignored (no cap). A PrecursorCharge column in a -in_prsm tsv with Scan and ProForma gives the charge per scan "
                       "and wins over this option for its scan. With -oligomer true, a charge given here or per scan is the highest charge of the "
                       "isolated ion: charges 1 to it are tested (see -oligomer).",
                       false);
    setMinInt_("precursor_charge", 0);

    registerStringOption_("oligomer", "<choice>", "false",
                          "Interpret the mass of each spectrum's isolated ion by the proteins identified in it (native spectra of intact "
                          "complexes). 'true': the rows of one scan are one ion; their proteins (by ProteinAccession, decoys left out unless only "
                          "decoys are there) give the compositions: n copies of one protein (n * mass <= 60 x isolation m/z) and, with several "
                          "proteins, 0-4 copies of each, at every charge 1-60 (only copy numbers and charge without a common divisor: k copies at "
                          "k-fold charge are the same m/z). Ion mass = charge x (isolation m/z - 1.00728), compared with the average mass of the "
                          "composition: a protein's determined ProteoformMass (made average with its sequence), else the database sequence from "
                          "the reported start (1-60) to its end, else with and without the initiator Met, plus the row's modifications (column "
                          "MassSource). The precursor charge in the file is not used (an instrument's charge assignment is no evidence for a native "
                          "complex): charges 1-60 are tried. A charge given by the user (-precursor_charge, or a PrecursorCharge in a ProForma tsv, "
                          "per scan, which wins) is the highest charge: charges 1 to it are tested in the window and for OligomerChance (the no-common-divisor rule "
                          "stays); IonMassSource says 'isolation m/z, charges 1-z (user)'. A "
                          "FLASHTnT PrecursorMass is not used either (FLASHDeconv's MS1 mass, inferred): it is only written beside the "
                          "result (MeasuredPrecursorMass, MeasuredPrecursorCharge). With a user mass of the ion (-oligomer_mass, or a "
                          "PrecursorMass in a ProForma tsv) the stoichiometries are screened by that mass instead, see -oligomer_mass (a user charge z "
                          "is then only written, as OligomerCharge when the stoichiometry fits no charge 1-z, and InsideWindow is checked at "
                          "charges 1-z); "
                          "IonMassSource says which rule a scan used ('user mass' or 'isolation m/z'). Without a user mass: needs the isolation target m/z and window of the spectrum (mzML "
                          "isolation window, Thermo .raw). A stoichiometry is inside when its m/z lies between target - lower and target + upper "
                          "offset at some charge; a stoichiometry inside at several charges counts once, with the charge of the smallest "
                          "difference. CompositionsInWindow gives the number of distinct stoichiometries inside (always written with a window) and "
                          "is the column to check. OligomerComposition: with exactly one inside, that stoichiometry; with several, the closest 10 "
                          "in mass (all if fewer) as 'composition zCharge (difference in Da)', closest first, separated by ';', ended by "
                          "'; ... (N in total)' when more than 10 are inside (the window does not tell them apart: the mass alone leaves the ion "
                          "ambiguous); with none, 'undetermined'. OligomerBest and the columns after it describe the stoichiometry inside closest in mass, or with none "
                          "inside the closest of all. OligomerChance = the share of 200 decoy ions (isolation m/z shifted by +-5 to +-50 m/z, same "
                          "proteins) with exactly one distinct stoichiometry inside the window, i.e. the chance of a single stoichiometry; it is no chance "
                          "for a list of several. The output is the best interpretation of the ion's mass with its chance, not a validated "
                          "assignment; a monomer at charge z cannot be told from an n-mer at n x z by the m/z (the "
                          "smallest is written). 'false': no oligomer columns (output as before).", false);
    setValidStrings_("oligomer", {"true", "false"});
    registerDoubleOption_("oligomer_mass", "<Da>", 0.0,
                          "The mass of the isolated ion, given by the user (with -oligomer true): the stoichiometries are screened by this mass, "
                          "not by the isolation m/z. Recognised: a value > 0 here (for every scan), or a PrecursorMass > 0 in a -in_prsm tsv with "
                          "the columns Scan and ProForma (per scan; it wins over this option for its scan). A PrecursorMass in a FLASHTnT "
                          "-out_prsm tsv is FLASHDeconv's inferred MS1 mass and is never used here. What happens: every composition of the "
                          "identified proteins (as for -oligomer) whose average mass lies within -oligomer_mass_tol of the given mass counts, "
                          "each distinct stoichiometry once with its closest mass variants; no charge is enumerated and the isolation window "
                          "does not filter. CompositionsInWindow is then the number within the tolerance, OligomerComposition and the list are "
                          "as for -oligomer, InsideWindow says whether the stoichiometry found has an m/z inside the isolation window at some "
                          "charge 1-60 (a consistency check, not a filter; 'no window' without one), OligomerCharge is that charge (else the one "
                          "closest to the isolation m/z), and OligomerChance is the share of 200 decoy masses (the given mass shifted to either "
                          "side by max(2 x tolerance, 0.1% of the mass) plus 0-1% of the mass) with exactly one stoichiometry within the "
                          "tolerance. Needs the proteins of the scan from the PrSM rows; the isolation m/z is optional. Guarantees: the given "
                          "mass is compared with the average masses of the compositions only; it is not checked against the spectrum. "
                          "0: the isolation-window rule.", false);
    setMinFloat_("oligomer_mass", 0.0);
    registerDoubleOption_("oligomer_mass_tol", "<Da>", 50.0,
                          "The tolerance in Da between a user mass of the ion (-oligomer_mass, or a PrecursorMass in a ProForma tsv) and the "
                          "average mass of a stoichiometry. The default allows the adducts and the mass error of a native ion of up to about "
                          "200 kDa (0.025%); a larger ion or one with many adducts (detergent, lipids) may need more. Not used without a user "
                          "mass.", false);
    setMinFloat_("oligomer_mass_tol", 0.0);
    registerInputFile_("oligomer_ms1", "<file>", "",
                       "Optional, with -oligomer true: an MS1 spectrum of the same sample (mzML or Thermo .raw; its MS1 spectra pooled, or all "
                       "of its spectra if none is MS1, as summed native MS1 files may record them as MS2). Recognised: a file name here. What "
                       "happens: the isolation m/z cannot tell n copies at charge z from k x n copies at charge k x z, so for the stoichiometry "
                       "in OligomerBest (mass M) the multiples k = 2, 3, 4 are tested against the MS1 peaks; their columns follow the oligomer "
                       "columns and the oligomer columns stay as without the option. A multiple k needs MS1 peaks that only it explains: the charges "
                       "c of k x M with no common divisor with k. Test of k: the anchor is the most intense MS1 peak at a charge c = k x j within "
                       "-oligomer_mass_tol / c m/z of (k x M) / c + proton, and gives the measured mass; the four charges nearest the anchor "
                       "charge with no common divisor with k (two per side) are searched within 100 ppm of the measured mass, with an intensity "
                       "of at least 1% of the anchor; the score is the sum of their intensities over the base peak. Its chance "
                       "(OligomerMS1Chance) = (1 + the number of 200 decoy masses, k x M shifted by +-0.5% to +-5%, 100 per side, tested the same "
                       "way including their own anchor, whose score is at least the target's) / 201. k passes with at least two such charges "
                       "found and a chance of at most 0.01. Each k is tested on its own, and the largest passing k is taken, else k = 1: a "
                       "smaller multiple has no m/z of its own (every charge of 2 x M is also a charge of 4 x M), so k = 2 stands only when "
                       "k = 4 fails. Columns: OligomerMS1Composition and "
                       "OligomerMS1Charge (OligomerBest and its charge times k), OligomerMS1Multiple (k), OligomerMS1Mass (the anchor's measured "
                       "mass for k > 1, else the composition mass), OligomerMS1Chance (of the k taken; for k = 1 the smallest chance of the "
                       "multiples), OligomerMS1Evidence (per k: anchor charge and mass, the charges found with their intensity over the base "
                       "peak, the chance; then the smaller passing k, if any). Guarantees: without MS1 "
                       "peaks that only the multiple explains, the stoichiometry stays as without the option; the peaks are not checked for "
                       "other species. Empty: no MS1 columns (output as before).", false);
    setValidFormats_("oligomer_ms1", {"mzML",
#ifdef WITH_THERMO_RAW
      "raw",
#endif
    });

    registerSubsection_("algorithm", "Annotation algorithm parameters");
  }

  Param getSubsectionDefaults_(const std::string& prefix) const override
  {
    if (prefix == "algorithm")
    {
      auto param = FLASHAnnotatorAlgorithm().getDefaults();
      param.remove("ion_type");
      return param;
    }
    throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unknown subsection", prefix);
  }

  static double toDouble_(std::string s, double default_value)
  {
    try
    {
      StringUtils::trim(s);
      return s.empty() ? default_value : StringUtils::toDouble(s);
    }
    catch (Exception::BaseException&)
    {
      return default_value;
    }
  }

  static int toInt_(std::string s, int default_value)
  {
    try
    {
      StringUtils::trim(s);
      return s.empty() ? default_value : (int)std::lround(StringUtils::toDouble(s));
    }
    catch (Exception::BaseException&)
    {
      return default_value;
    }
  }

  /// ';'-separated values, empty ones skipped
  static std::vector<std::string> splitList_(const std::string& s)
  {
    std::vector<std::string> tokens, values;
    StringUtils::split(s, ";", tokens);
    for (auto& t : tokens)
    {
      StringUtils::trim(t);
      if (! t.empty()) values.push_back(t);
    }
    return values;
  }

  static double seconds_(const std::chrono::steady_clock::time_point& since)
  {
    return std::chrono::duration<double>(std::chrono::steady_clock::now() - since).count();
  }

  /// @p value as an ostream writes it, or "NaN"
  static std::string format_(double value)
  {
    if (std::isnan(value)) return "NaN";
    std::ostringstream ss;
    ss << value;
    return ss.str();
  }

  /// MS1 peaks for -oligomer_ms1, sorted by m/z
  struct MS1Peaks
  {
    std::vector<double> mz, intensity;
    double base = 0, min_mz = 0, max_mz = 0;
    /// the most intense peak in [lo, hi] with at least @p min_intensity: its index, or -1
    int maxIn(double lo, double hi, double min_intensity = 0) const
    {
      int best = -1;
      for (auto it = std::lower_bound(mz.begin(), mz.end(), lo); it != mz.end() && *it <= hi; ++it)
      {
        const Size i = it - mz.begin();
        if (intensity[i] >= min_intensity && (best < 0 || intensity[i] > intensity[best])) best = (int)i;
      }
      return best;
    }
  };

  /// test of the multiple k of an ion of mass @p mass (= k x the stoichiometry's mass) against the MS1 peaks (see -oligomer_ms1)
  struct MS1Test
  {
    int anchor_charge = 0;
    double measured_mass = 0, score = 0;
    std::vector<std::pair<int, double>> found; ///< (charge, intensity over the base peak)
  };

  static bool ms1Test_(const MS1Peaks& peaks, double mass, int k, double mass_tol, MS1Test& test)
  {
    constexpr double proton = 1.00728, ppm = 100.0, min_relative = 0.01;
    test = MS1Test();
    double anchor_intensity = -1;
    for (int c = k; c <= 1000; c += k)
    {
      const double mz = mass / c + proton;
      if (mz < peaks.min_mz) break;
      if (mz > peaks.max_mz) continue;
      const int i = peaks.maxIn(mz - mass_tol / c, mz + mass_tol / c);
      if (i >= 0 && peaks.intensity[i] > anchor_intensity)
      {
        anchor_intensity = peaks.intensity[i];
        test.anchor_charge = c;
        test.measured_mass = (peaks.mz[i] - proton) * c;
      }
    }
    if (anchor_intensity <= 0) return false;
    // the four charges nearest the anchor without a common divisor with k, two per side
    std::vector<int> near;
    int below = 0, above = 0;
    for (int d = 1; d < 4 * k && (below < 2 || above < 2); d++)
    {
      const int lo = test.anchor_charge - d, hi = test.anchor_charge + d;
      if (below < 2 && lo > 0 && std::gcd(lo, k) == 1) { near.push_back(lo); below++; }
      if (above < 2 && std::gcd(hi, k) == 1) { near.push_back(hi); above++; }
    }
    for (int c : near)
    {
      const double mz = test.measured_mass / c + proton;
      const int i = peaks.maxIn(mz * (1 - ppm * 1e-6), mz * (1 + ppm * 1e-6), min_relative * anchor_intensity);
      if (i < 0) continue;
      test.found.emplace_back(c, peaks.intensity[i] / peaks.base);
      test.score += peaks.intensity[i] / peaks.base;
    }
    std::sort(test.found.begin(), test.found.end());
    return true;
  }

  /// the chance of a test's score: (1 + decoy masses scoring at least as high) / 201
  static double ms1Chance_(const MS1Peaks& peaks, double mass, int k, double mass_tol, double score)
  {
    Size higher = 0;
    MS1Test decoy;
    for (int side = -1; side <= 1; side += 2)
    {
      for (int i = 0; i < 100; i++)
      {
        const double shifted = mass * (1 + side * (0.005 + 0.045 * i / 99.0));
        if (ms1Test_(peaks, shifted, k, mass_tol, decoy) && decoy.score >= score) higher++;
      }
    }
    return (1.0 + higher) / 201.0;
  }

  /// the appended PrSM columns and the envelope header
  static constexpr const char* prsm_columns_ = "\tFAScore\tRawScore\tRawLLR\tRawMatchedFragments\tRawFragmentHypotheses\tRawChanceRate\tRawCoveredBonds"
                                                "\tRawCoverage(%)\tRawCalibrationPPM\tRawInternalScore\tRawInternalMatched\tRawInternalHypotheses\tRawInternalChanceRate"
                                                "\tRawAuthenticCleavages\tRawCoverageWithInternal(%)\tRawInternalChanceBonds\tRawInternalTagPieces\tRawInternalTol";
  static constexpr const char* oligomer_columns_ = "\tOligomerComposition\tOligomerBest\tOligomerCharge\tIonMass\tCompositionMass\tMassDifference"
                                                    "\tInsideWindow\tIsolationWindow\tCompositionsInWindow\tOligomerChance\tSecondComposition"
                                                    "\tSecondDifference\tMassSource\tMeasuredPrecursorMass\tMeasuredPrecursorCharge\tIonMassSource";
  static constexpr const char* oligomer_ms1_columns_ = "\tOligomerMS1Composition\tOligomerMS1Charge\tOligomerMS1Multiple\tOligomerMS1Mass"
                                                        "\tOligomerMS1Chance\tOligomerMS1Evidence";
  static constexpr const char* envelope_header_ = "PrSMIndex\tScan\tIonType\tLength\tBond\tCharge\tMonoMass\tMostAbundantMz\tMatchedPeaks"
                                                   "\tPredictedPeaks\tCosine\tPearson\tIntensity\tPPMError\tIntensityRank\tLocalDensity\tDecoyShift\tInternalFirst";

  ExitCodes main_(int, const char**) override
  {
    const auto start_time = std::chrono::steady_clock::now();
    std::string in_file = getStringOption_("in");
    std::string in_prsm_file = getStringOption_("in_prsm");
    std::string out_file = getStringOption_("out");
    std::string out_annotation_file = getStringOption_("out_annotation");
    const int fixed_precursor_charge = getIntOption_("precursor_charge");
    const bool oligomer = getStringOption_("oligomer") == "true";
    const double oligomer_mass = getDoubleOption_("oligomer_mass");
    const double oligomer_mass_tol = getDoubleOption_("oligomer_mass_tol");
    const std::string oligomer_ms1_file = getStringOption_("oligomer_ms1");
    const bool oligomer_ms1 = oligomer && ! oligomer_ms1_file.empty();
    if (! oligomer && ! oligomer_ms1_file.empty())
    {
      OPENMS_LOG_WARN << "-oligomer_ms1 is used only with -oligomer true: ignored." << std::endl;
    }
    const std::string oligomer_header = oligomer ? std::string(oligomer_columns_) + (oligomer_ms1 ? oligomer_ms1_columns_ : "") : std::string();

    Param algorithm_param = getParam_().copy("algorithm:", true);
    if ((double)algorithm_param.getValue("tol") < 0)
    {
      OPENMS_LOG_WARN << "Fragment mass tolerance not given (-algorithm:tol): 10 ppm is used. It should be the MS2 tolerance of the "
                         "deconvolution the PrSMs come from (FLASHDeconv -SD:tol, also the fragment tolerance of FLASHTnT)." << std::endl;
      algorithm_param.setValue("tol", 10.0);
    }
    // ion_type auto: the ion types of each spectrum's fragmentation method, resolved after the spectra are read; the annotator here (b y
    // meanwhile) gives the isotope envelopes and charge caps, which do not depend on the ion types
    const std::vector<std::string> given_ion_types = getParam_().getValue("ion_type").toStringVector();
    const bool ion_types_auto = std::find(given_ion_types.begin(), given_ion_types.end(), "auto") != given_ion_types.end();
    const std::string fragmentation = getStringOption_("fragmentation");
    algorithm_param.setValue("ion_type", ion_types_auto ? std::vector<std::string> {"b", "y"} : given_ion_types);
    FLASHAnnotatorAlgorithm annotator;
    annotator.setParameters(algorithm_param);
    const bool detection = algorithm_param.getValue("ion_type_detection").toString() == "true";

    //-------------------------------------------------------------
    // PrSMs: columns are found by their header names
    //-------------------------------------------------------------
    auto time = std::chrono::steady_clock::now();
    std::ifstream prsm_stream(to_path(in_prsm_file));
    if (! prsm_stream) { throw Exception::FileNotReadable(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, in_prsm_file); }
    std::string header;
    std::vector<std::string> lines;
    std::vector<std::vector<std::string>> rows;
    {
      std::string line;
      bool first = true;
      while (std::getline(prsm_stream, line))
      {
        if (! line.empty() && line.back() == '\r') line.pop_back();
        if (first)
        {
          header = line;
          first = false;
          continue;
        }
        if (StringUtils::trimmed(line).empty()) continue;
        lines.emplace_back(line);
        std::vector<std::string> fields;
        StringUtils::split(lines.back(), '\t', fields);
        rows.push_back(fields);
      }
    }
    std::vector<std::string> columns;
    StringUtils::split(header, '\t', columns);
    auto column = [&columns](const std::string& name) -> int {
      for (Size i = 0; i < columns.size(); i++)
      {
        if (StringUtils::trimmed(columns[i]) == name) return (int)i;
      }
      return -1;
    };
    int col_index = column("PrSMIndex");
    if (col_index < 0) col_index = 0;
    const int col_scan = column("Scan");
    const int col_sequence = column("ProteinSequence");
    const int col_start = column("StartPosition");
    const int col_end = column("EndPosition");
    const int col_precursor_mass = column("PrecursorMass");
    const int col_precursor_charge = column("PrecursorCharge");
    const int col_mod_mass = column("ModMass");
    const int col_mod_start = column("ModStart");
    const int col_mod_end = column("ModEnd");
    const int col_database = column("DatabaseSequence");
    // a PrSM file of another tool: one ProForma string per PrSM (column ProForma), read when there is no ProteinSequence column
    int col_proforma = column("ProForma");
    if (col_proforma < 0) col_proforma = column("Proforma");
    const bool use_proforma = col_sequence < 0 && col_proforma >= 0;
    if (col_scan < 0 || (col_sequence < 0 && ! use_proforma))
    {
      OPENMS_LOG_ERROR << "The PrSM file needs a Scan column and either a ProteinSequence (FLASHTnT) or a ProForma column: " << in_prsm_file << endl;
      return INCOMPATIBLE_INPUT_DATA;
    }
    auto field = [](const std::vector<std::string>& row, int col) -> std::string { return (col >= 0 && col < (int)row.size()) ? row[col] : std::string(); };

    std::set<int> needed_scans;
    for (const auto& row : rows)
    {
      needed_scans.insert(toInt_(field(row, col_scan), -1));
    }
    const double read_time = seconds_(time);

    if (rows.empty())
    {
      // nothing to annotate: the raw file is not read
      std::ofstream out(to_path(out_file));
      if (! out) { throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, out_file); }
      out << header << prsm_columns_ << (detection ? "\tDetectedIonTypes" : "") << (ion_types_auto ? "\tIonTypes" : "") << oligomer_header << "\n";
      if (! out_annotation_file.empty())
      {
        std::ofstream out_annotation(to_path(out_annotation_file));
        if (! out_annotation) { throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, out_annotation_file); }
        out_annotation << envelope_header_ << "\n";
      }
      OPENMS_LOG_INFO << "PrSMs: 0" << endl;
      return EXECUTION_OK;
    }

    //-------------------------------------------------------------
    // raw spectra: only the MS2 spectra of the PrSM scans are kept
    //-------------------------------------------------------------
    time = std::chrono::steady_clock::now();
    std::map<int, MSSpectrum> raw_map;
    const Size read_count = FLASHAnnotatorAlgorithm::loadSpectra(in_file, needed_scans, raw_map, getStringOption_("raw_spectra") == "profile");
    std::vector<MSSpectrum> raw_spectra;
    std::map<int, int> scan_to_slot;
    raw_spectra.reserve(raw_map.size());
    for (auto& [scan, spec] : raw_map)
    {
      scan_to_slot[scan] = (int)raw_spectra.size();
      raw_spectra.push_back(std::move(spec));
    }
    raw_map.clear();
    const double load_time = seconds_(time);

    //-------------------------------------------------------------
    // the spectra of the PrSMs: centroided (if profile) once per spectrum, in parallel; the raw peaks are then released
    //-------------------------------------------------------------
    time = std::chrono::steady_clock::now();
    std::vector<FLASHAnnotatorAlgorithm::PeakArrays> spectra(raw_spectra.size());
    int profile_count = 0;
#pragma omp parallel for schedule(dynamic) reduction(+ : profile_count)
    for (int s = 0; s < (int)raw_spectra.size(); s++)
    {
      MSSpectrum& spec = raw_spectra[s];
      profile_count += FLASHAnnotatorAlgorithm::toCentroidedPeakArrays(spec, spectra[s]) ? 1 : 0;
      spec.clear(false);
      spec.shrink_to_fit();
    }

    // PrSM inputs
    std::vector<FLASHAnnotatorAlgorithm::PrSM> prsms(rows.size());
    std::vector<double> prsm_masses(rows.size(), -1.0);
    // a precursor charge given by the user per scan (PrecursorCharge of a ProForma tsv): wins over -precursor_charge
    std::vector<int> prsm_charges(rows.size(), 0);
    // per PrSM of a ProForma tsv: the summed masses of its labile and of its unknown-position modifications, not on the fragments (their
    // site is not on the sequence, or not known) but in the mass of the ion (-oligomer)
    std::vector<double> prsm_labile_mass(rows.size(), 0.0), prsm_unknown_mass(rows.size(), 0.0);
    double max_prsm_mass = 0;
    int missing_scan = 0, invalid_proforma = 0;
    for (Size r = 0; r < rows.size(); r++)
    {
      const auto& row = rows[r];
      auto& prsm = prsms[r];
      if (use_proforma)
      {
        // a ProForma proteoform: both termini known; a terminal modification sits on the terminal residue. A labile one and one at an
        // unknown position are not on the fragments: a labile one leaves in the fragmentation, and the site of an unknown-position one is
        // not known, so that every terminal fragment would split its range (all residues) and none could be annotated; the fragments are
        // annotated without it, those on its side of the site do not match. Both count in the mass of the ion (rowMasses).
        try
        {
          using Site = TopDownHelperClasses::ProFormaModification::Site;
          const ProForma::PeptidoformIon proforma = TopDownHelperClasses::parseProForma(StringUtils::trimmed(field(row, col_proforma)));
          std::string sequence;
          const auto modifications = TopDownHelperClasses::getProFormaModifications(proforma, sequence);
          prsm.sequence = sequence;
          const int last = (int)prsm.sequence.size() - 1;
          for (const auto& m : modifications)
          {
            FLASHAnnotatorAlgorithm::Modification mod;
            mod.mass = m.mass;
            if (m.site == Site::LABILE)
            {
              prsm_labile_mass[r] += m.mass;
              continue;
            }
            if (m.site == Site::UNKNOWN)
            {
              prsm_unknown_mass[r] += m.mass;
              continue;
            }
            if (m.site == Site::RESIDUE)
            {
              mod.start = m.start;
              mod.end = m.end;
            }
            else
            {
              mod.start = m.site == Site::C_TERM ? last : 0;
              mod.end = m.site == Site::N_TERM ? 0 : last;
            }
            prsm.modifications.push_back(mod);
          }
        }
        catch (const Exception::BaseException& e)
        {
          invalid_proforma++;
          OPENMS_LOG_WARN << "PrSM " << (r + 1) << ": " << e.what() << endl;
          continue;
        }
      }
      else
      {
      prsm.sequence = StringUtils::trimmed(field(row, col_sequence));
      const int start = toInt_(field(row, col_start), 1);
      const int end = toInt_(field(row, col_end), 1);
      // FLASHTnT writes -1 for a start or end it could not determine: those fragments have no defined mass
      prsm.known_n_term = start > 0;
      prsm.known_c_term = end > 0;
      // modification positions are 1-based protein positions. With an open N-terminus the sequence ends at the known end, or (both
      // termini open) lies in the database sequence: it starts after residue 1 when FLASHTnT bounds it by a PEFF entry's processed form
      int start_in_seq = start < 0 ? 0 : start - 1;
      if (start < 0 && end > 0) start_in_seq = std::max(0, end - (int)prsm.sequence.size());
      else if (start < 0 && col_database >= 0)
      {
        const Size at = StringUtils::trimmed(field(row, col_database)).find(prsm.sequence);
        if (at != std::string::npos) start_in_seq = (int)at;
      }
      const auto mod_masses = splitList_(field(row, col_mod_mass));
      const auto mod_starts = splitList_(field(row, col_mod_start));
      const auto mod_ends = splitList_(field(row, col_mod_end));
      for (Size m = 0; m < mod_masses.size() && m < mod_starts.size() && m < mod_ends.size(); m++)
      {
        FLASHAnnotatorAlgorithm::Modification mod;
        mod.mass = toDouble_(mod_masses[m], 0);
        mod.start = toInt_(mod_starts[m], 1) - 1 - start_in_seq;
        mod.end = toInt_(mod_ends[m], 1) - 1 - start_in_seq;
        prsm.modifications.push_back(mod);
      }
      }

      // the precursor mass only: the proteoform mass is not the precursor mass when the precursor is a complex or a
      // co-isolated species, and a charge derived from it would cap the fragment charges too low
      const double mass = toDouble_(field(row, col_precursor_mass), -1);
      prsm_masses[r] = mass;
      if (use_proforma && col_precursor_charge >= 0) prsm_charges[r] = std::max(0, toInt_(field(row, col_precursor_charge), 0));
      max_prsm_mass = std::max({max_prsm_mass, mass,
                                FLASHAnnotatorAlgorithm::getProteoformMass(prsm.sequence, prsm.modifications) + std::max(0.0, prsm_labile_mass[r] + prsm_unknown_mass[r])});

      const auto it = scan_to_slot.find(toInt_(field(row, col_scan), -1));
      if (it == scan_to_slot.end())
      {
        missing_scan++;
        continue;
      }
      prsm.spectrum_index = it->second;
    }

    // precursor charges. The isotope table is computed once, beyond the heaviest PrSM (the annotation then reuses it).
    int charge_reasons[6] = {0, 0, 0, 0, 0, 0};
    std::vector<double> iso_mzs, iso_intensities;
    if (fixed_precursor_charge == 0) annotator.getIsotopeEnvelope(max_prsm_mass + 200.0, 1, iso_mzs, iso_intensities);
    for (Size r = 0; r < rows.size(); r++)
    {
      auto& prsm = prsms[r];
      if (prsm.spectrum_index < 0) continue;
      // the isolation target m/z: its charge density selects the internal-ion thresholds
      const auto& precursors = raw_spectra[prsm.spectrum_index].getPrecursors();
      if (! precursors.empty()) prsm.precursor_mz = precursors[0].getMZ();
      if (prsm_charges[r] > 0 || fixed_precursor_charge > 0)
      {
        prsm.precursor_charge = prsm_charges[r] > 0 ? prsm_charges[r] : fixed_precursor_charge;
        continue;
      }
      int reason = 4;
      prsm.precursor_charge = annotator.precursorChargeCap(raw_spectra[prsm.spectrum_index], prsm_masses[r], reason,
                                                           FLASHAnnotatorAlgorithm::getProteoformMass(prsm.sequence, prsm.modifications));
      charge_reasons[reason]++;
    }
    const double centroid_time = seconds_(time);

    //-------------------------------------------------------------
    // annotation
    //-------------------------------------------------------------
    time = std::chrono::steady_clock::now();
    // the ion types of each spectrum (ion_type auto: from its fragmentation method), and the PrSMs annotated in groups of equal ion types
    std::vector<std::vector<std::string>> slot_ion_types(raw_spectra.size(), given_ion_types);
    if (ion_types_auto)
    {
      std::map<std::string, Size> counts;
      for (const auto& spec : raw_spectra)
      {
        counts[TopDownHelperClasses::fragmentationOf(spec)]++;
      }
      std::string summary;
      const auto pool = TopDownHelperClasses::resolveIonTypes(given_ion_types, fragmentation, counts, true, summary);
      OPENMS_LOG_INFO << "Annotating " << summary << endl;
      for (Size s = 0; s < raw_spectra.size(); s++)
      {
        slot_ion_types[s] = pool.empty() ? TopDownHelperClasses::ionTypesOf(TopDownHelperClasses::fragmentationOf(raw_spectra[s])) : pool;
      }
    }
    std::map<std::vector<std::string>, std::vector<Size>> groups; // ion types -> PrSM rows
    for (Size r = 0; r < rows.size(); r++)
    {
      const int slot = prsms[r].spectrum_index;
      groups[slot < 0 ? (ion_types_auto ? std::vector<std::string> {"b", "y"} : given_ion_types) : slot_ion_types[slot]].push_back(r);
    }
    std::vector<FLASHAnnotatorAlgorithm::Result> results;
    std::vector<std::string> row_ion_types(rows.size());           // ion_type auto: the IonTypes column
    std::vector<const std::vector<std::string>*> row_names(rows.size(), &annotator.getIonTypes()); // the names of Envelope::ion_type
    std::vector<const std::vector<std::string>*> row_internal_names(rows.size(), &annotator.getInternalIonTypes()); // and of an internal one
    std::vector<std::unique_ptr<FLASHAnnotatorAlgorithm>> group_annotators;
    if (! ion_types_auto)
    {
      annotator.annotate(spectra, prsms, results); // one set of ion types: as before
    }
    else
    {
      results.resize(rows.size());
      for (const auto& [ion_types, members] : groups)
      {
        Param group_param = algorithm_param;
        group_param.setValue("ion_type", ion_types);
        group_annotators.push_back(std::make_unique<FLASHAnnotatorAlgorithm>());
        auto& group_annotator = *group_annotators.back();
        group_annotator.setParameters(group_param);
        std::vector<FLASHAnnotatorAlgorithm::PrSM> group_prsms;
        group_prsms.reserve(members.size());
        for (Size r : members) group_prsms.push_back(prsms[r]);
        std::vector<FLASHAnnotatorAlgorithm::Result> group_results;
        group_annotator.annotate(spectra, group_prsms, group_results);
        std::string names;
        for (const auto& t : ion_types) names += (names.empty() ? "" : ",") + t;
        for (Size i = 0; i < members.size(); i++)
        {
          results[members[i]] = std::move(group_results[i]);
          if (prsms[members[i]].spectrum_index >= 0) row_ion_types[members[i]] = names; // empty: the scan is not in the file
          row_names[members[i]] = &group_annotator.getIonTypes();
          row_internal_names[members[i]] = &group_annotator.getInternalIonTypes();
        }
      }
    }
    const double annotation_time = seconds_(time);

    //-------------------------------------------------------------
    // oligomer inference: one isolated ion per scan, from the proteins of its rows
    //-------------------------------------------------------------
    std::vector<std::string> oligomer_cells(rows.size(), oligomer ? std::string(oligomer_ms1 ? 22 : 16, '\t') : std::string());
    Size oligomer_spectra = 0, oligomer_written = 0, oligomer_several = 0, oligomer_cut = 0, oligomer_no_window = 0, oligomer_by_mass = 0;
    Size ms1_tested = 0, ms1_changed = 0;
    // several stoichiometries inside the window: the closest this many are listed
    constexpr Size max_listed_stoichiometries = 10;
    // -oligomer_ms1: the MS1 peaks, pooled over the MS1 spectra of the file (all spectra if none is MS1)
    MS1Peaks ms1_peaks;
    if (oligomer_ms1)
    {
      PeakMap ms1_map;
      FileHandler().loadExperiment(oligomer_ms1_file, ms1_map, {FileTypes::MZML, FileTypes::RAW}, ProgressLogger::NONE);
      bool has_ms1 = false;
      for (const auto& spec : ms1_map) has_ms1 |= spec.getMSLevel() == 1;
      std::vector<std::pair<double, double>> pooled;
      Size used = 0;
      for (const auto& spec : ms1_map)
      {
        if (has_ms1 && spec.getMSLevel() != 1) continue;
        used++;
        for (const auto& p : spec) if (p.getIntensity() > 0) pooled.emplace_back(p.getMZ(), p.getIntensity());
      }
      std::sort(pooled.begin(), pooled.end());
      for (const auto& [m, i] : pooled)
      {
        ms1_peaks.mz.push_back(m);
        ms1_peaks.intensity.push_back(i);
        ms1_peaks.base = std::max(ms1_peaks.base, i);
      }
      if (! pooled.empty())
      {
        ms1_peaks.min_mz = pooled.front().first;
        ms1_peaks.max_mz = pooled.back().first;
      }
      OPENMS_LOG_INFO << "Oligomer MS1: " << used << " spectra" << (has_ms1 ? " (MS1)" : " (no MS1 spectrum: all spectra)") << ", " << pooled.size()
                      << " peaks from " << oligomer_ms1_file << endl;
    }
    if (oligomer)
    {
      const int col_accession = column("ProteinAccession");
      const int col_proteoform_mass = column("ProteoformMass");
      auto shortName = [](const std::string& accession) {
        std::vector<std::string> parts;
        StringUtils::split(accession, '|', parts);
        return parts.size() > 2 ? parts[2] : accession;
      };
      // the average mass candidates of one row and their source
      auto rowMasses = [&](Size r) {
        std::vector<std::pair<std::string, double>> masses;
        const auto& row = rows[r];
        double mod_sum = 0;
        for (const auto& m : prsms[r].modifications) mod_sum += m.mass;
        const std::string mods = mod_sum != 0 ? " + modifications " + format_(std::round(mod_sum * 1000.0) / 1000.0) + " Da" : "";
        const double proteoform_mass = toDouble_(field(row, col_proteoform_mass), -1);
        const int start = toInt_(field(row, col_start), -1), end = toInt_(field(row, col_end), -1);
        if (use_proforma)
        {
          const double m = FLASHAnnotatorAlgorithm::getAverageMass(prsms[r].sequence);
          // the labile and the unknown-position modifications are on the ion, though not on the fragments
          std::string unplaced;
          if (prsm_unknown_mass[r] != 0) unplaced += " + unknown position " + format_(std::round(prsm_unknown_mass[r] * 1000.0) / 1000.0) + " Da";
          if (prsm_labile_mass[r] != 0) unplaced += " + labile " + format_(std::round(prsm_labile_mass[r] * 1000.0) / 1000.0) + " Da";
          // a mass of zero or less (a negative modification mass beyond the sequence mass) is no monomer mass
          const double mass = m + mod_sum + prsm_unknown_mass[r] + prsm_labile_mass[r];
          if (m > 0 && mass > 0) masses.emplace_back("ProForma sequence" + mods + unplaced, mass);
          return masses;
        }
        if (proteoform_mass > 0 && start > 0 && end > 0)
        {
          const double shift = FLASHAnnotatorAlgorithm::averageMinusMonoMass(prsms[r].sequence);
          if (! std::isnan(shift)) masses.emplace_back("proteoform mass " + std::to_string(start) + "-" + std::to_string(end), proteoform_mass + shift);
          return masses;
        }
        std::string db_sequence = StringUtils::trimmed(field(row, col_database));
        if (db_sequence.empty()) db_sequence = prsms[r].sequence;
        const int length = (int)db_sequence.size();
        auto add = [&](int from) { // 1-based first residue, to the end of the database sequence
          const double m = FLASHAnnotatorAlgorithm::getAverageMass(db_sequence.substr(from - 1));
          if (m > 0 && m + mod_sum > 0) masses.emplace_back("sequence " + std::to_string(from) + "-" + std::to_string(length) + mods, m + mod_sum);
        };
        if (start >= 1 && start <= 60 && start <= length) add(start);
        else if (length > 0)
        {
          add(1);
          if (db_sequence[0] == 'M' && length > 1) add(2);
        }
        return masses;
      };
      std::map<int, std::vector<Size>> rows_of_scan;
      for (Size r = 0; r < rows.size(); r++)
      {
        if (prsms[r].spectrum_index >= 0) rows_of_scan[toInt_(field(rows[r], col_scan), -1)].push_back(r);
      }
      for (const auto& [scan, members] : rows_of_scan)
      {
        oligomer_spectra++;
        // the proteins: one per accession (a row with a determined proteoform mass first), decoys only if there is nothing else
        std::vector<Size> chosen;
        std::map<std::string, Size> by_accession;
        for (int pass = 0; pass < 2 && by_accession.empty(); pass++)
        {
          for (Size r : members)
          {
            const std::string accession = col_accession >= 0 ? StringUtils::trimmed(field(rows[r], col_accession)) : "PrSM" + field(rows[r], col_index);
            const bool decoy = accession.rfind("DECOY", 0) == 0;
            if (pass == 0 && decoy) continue;
            const auto it = by_accession.find(accession);
            const bool determined = toDouble_(field(rows[r], col_proteoform_mass), -1) > 0;
            if (it == by_accession.end()) by_accession[accession] = r;
            else if (determined && toDouble_(field(rows[it->second], col_proteoform_mass), -1) <= 0) it->second = r;
          }
        }
        std::vector<FLASHAnnotatorAlgorithm::OligomerProtein> proteins;
        for (const auto& [accession, r] : by_accession)
        {
          FLASHAnnotatorAlgorithm::OligomerProtein p;
          p.name = col_accession >= 0 ? shortName(accession) : accession;
          p.masses = rowMasses(r);
          if (! p.masses.empty()) proteins.push_back(p);
        }
        const auto& precursors = raw_spectra[prsms[members[0]].spectrum_index].getPrecursors();
        // the mass of the isolated ion given by the user: a PrecursorMass of the scan in a ProForma tsv (per scan, wins), else -oligomer_mass.
        // A FLASHTnT PrecursorMass is inferred (FLASHDeconv's MS1 mass), never used to screen, only written beside the result for comparison.
        double user_mass = -1, fd_mass = -1;
        for (Size r : members)
        {
          if (use_proforma) user_mass = std::max(user_mass, prsm_masses[r]);
          else fd_mass = std::max(fd_mass, prsm_masses[r]);
        }
        if (user_mass <= 0 && oligomer_mass > 0) user_mass = oligomer_mass;
        const bool by_mass = user_mass > 0;
        // the precursor charge given by the user: PrecursorCharge of the scan in a ProForma tsv (wins), else -precursor_charge; 0: none.
        // Without a user mass it is the highest charge tested (1 to it, not 1-60); with one, the mass decides and the charge is only written.
        int user_charge = 0;
        for (Size r : members) user_charge = std::max(user_charge, prsm_charges[r]);
        if (user_charge <= 0) user_charge = fixed_precursor_charge;
        if (proteins.empty() || (precursors.empty() && ! by_mass)) continue;
        const double mz = precursors.empty() ? 0.0 : precursors[0].getMZ();
        const double lower = precursors.empty() ? 0.0 : precursors[0].getIsolationWindowLowerOffset();
        const double upper = precursors.empty() ? 0.0 : precursors[0].getIsolationWindowUpperOffset();
        const bool has_window = mz > 0 && (lower > 0 || upper > 0);
        // with a user mass: the stoichiometries within the tolerance of it (no charge, no window; all compositions up to twice the mass for the
        // best and second when none is within). Else: the instrument's charge and any precursor mass are no evidence of the ion, charges are
        // enumerated from the isolation m/z and the window decides.
        const auto candidates = by_mass ? FLASHAnnotatorAlgorithm::oligomerCandidatesByMass(proteins, user_mass, user_mass, mz)
                                        : FLASHAnnotatorAlgorithm::oligomerCandidates(proteins, mz, false, 0, 0, user_charge);
        if (candidates.empty()) continue;
        const auto inside = by_mass ? FLASHAnnotatorAlgorithm::oligomerCandidatesByMass(proteins, user_mass, oligomer_mass_tol, mz)
                            : has_window ? FLASHAnnotatorAlgorithm::oligomerCandidates(proteins, mz, true, lower, upper, user_charge)
                                         : std::vector<FLASHAnnotatorAlgorithm::OligomerCandidate>();
        const bool screened = by_mass || has_window;
        const bool determined = inside.size() == 1;
        if (by_mass) oligomer_by_mass++;
        else if (! has_window) oligomer_no_window++;
        oligomer_written += determined ? 1 : 0;
        auto describe = [&](const FLASHAnnotatorAlgorithm::OligomerCandidate& c) {
          std::string d;
          for (Size i = 0; i < proteins.size(); i++)
          {
            if (c.copies[i] > 0) d += (d.empty() ? "" : " + ") + std::to_string(c.copies[i]) + " " + proteins[i].name;
          }
          return d;
        };
        // the stoichiometry inside the window closest in mass (the only one if determined), else the best by |difference|; the second: the
        // best of another composition
        auto best = ! inside.empty() ? inside[0] : candidates[0];
        // by mass: whether the stoichiometry's m/z lies inside the isolation window at some charge 1-60 (a consistency flag, never a filter);
        // its charge is the one inside closest to the isolation m/z, else the closest
        bool mass_in_window = false;
        if (by_mass && has_window)
        {
          for (int z = 1; z <= (user_charge > 0 ? user_charge : 60); z++)
          {
            const double z_mz = best.composition_mass / z + 1.00728;
            if (z_mz < mz - lower - 1e-9 || z_mz > mz + upper + 1e-9) continue;
            if (! mass_in_window || std::fabs(z_mz - mz) < std::fabs(best.composition_mass / best.charge + 1.00728 - mz)) best.charge = z;
            mass_in_window = true;
          }
        }
        if (by_mass && user_charge > 0 && ! mass_in_window) best.charge = user_charge;
        // several inside: the closest max_listed_stoichiometries by |ion mass - composition mass| (inside is sorted so), with charge and
        // difference; with more, the list ends with the total number
        std::string several;
        if (inside.size() > 1)
        {
          std::ostringstream all;
          all << std::fixed << std::setprecision(1);
          for (Size k = 0; k < std::min(inside.size(), max_listed_stoichiometries); k++)
          {
            all << (k ? "; " : "") << describe(inside[k]) << (inside[k].charge > 0 ? " z" + std::to_string(inside[k].charge) : std::string()) << " (" << (inside[k].difference >= 0 ? "+" : "") << inside[k].difference << ")";
          }
          if (inside.size() > max_listed_stoichiometries)
          {
            all << "; ... (" << inside.size() << " in total)";
            oligomer_cut++;
          }
          several = all.str();
          oligomer_several++;
        }
        const FLASHAnnotatorAlgorithm::OligomerCandidate* second = nullptr;
        for (const auto& c : candidates)
        {
          if (c.copies != best.copies) { second = &c; break; }
        }
        std::string sources;
        for (Size i = 0; i < proteins.size(); i++)
        {
          if (best.copies[i] > 0) sources += (sources.empty() ? "" : "; ") + proteins[i].name + ": " + proteins[i].masses[best.variant[i]].first;
        }
        const double composition_mz = best.charge > 0 ? best.composition_mass / best.charge + 1.00728 : 0.0;
        const bool best_inside = by_mass ? mass_in_window : has_window && composition_mz >= mz - lower - 1e-9 && composition_mz <= mz + upper + 1e-9;
        const double chance = by_mass ? FLASHAnnotatorAlgorithm::oligomerChanceByMass(proteins, user_mass, oligomer_mass_tol)
                              : has_window ? FLASHAnnotatorAlgorithm::oligomerChance(proteins, mz, lower, upper, user_charge) : -1.0;
        std::ostringstream ss;
        ss << std::fixed << "\t" << (determined ? describe(best) : (inside.size() > 1 ? several : std::string("undetermined"))) << "\t" << describe(best) << "\t" << best.charge << "\t" << std::setprecision(1)
           << best.ion_mass << "\t" << best.composition_mass << "\t" << best.difference << "\t" << (has_window ? (best_inside ? "true" : "false") : "no window")
           << "\t" << std::setprecision(2) << (has_window ? format_(mz - lower) + "-" + format_(mz + upper) : std::string("-")) << "\t"
           << (screened ? std::to_string(inside.size()) : std::string("-")) << "\t" << std::setprecision(3) << chance << "\t"
           << (second ? describe(*second) + " z" + std::to_string(second->charge) : "") << "\t" << std::setprecision(1);
        if (second) ss << second->difference;
        ss << "\t" << sources << "\t";
        if (fd_mass > 0 && mz > 1.00728) ss << std::setprecision(1) << fd_mass << "\t" << std::max(1L, std::lround(fd_mass / (mz - 1.00728)));
        else ss << "\t";
        ss << "\t" << (by_mass ? "user mass" : "isolation m/z") << (user_charge > 0 ? (by_mass ? " (user charge " + std::to_string(user_charge) + " written only)" : ", charges 1-" + std::to_string(user_charge) + " (user)") : std::string());
        if (oligomer_ms1)
        {
          // the multiples k = 2, 3, 4 of OligomerBest against the MS1 peaks (see -oligomer_ms1); k = 1 unless a multiple passes
          ms1_tested++;
          int chosen_k = 1;
          double chosen_chance = 1.0, chosen_mass = best.composition_mass, lowest_chance = 1.0;
          std::vector<int> passed;
          std::ostringstream evidence;
          evidence << std::fixed;
          for (int k = 2; k <= 4; k++)
          {
            MS1Test test;
            const double mass = k * best.composition_mass;
            evidence << (k > 2 ? "; " : "") << "k" << k << ":";
            if (ms1_peaks.mz.empty() || ! ms1Test_(ms1_peaks, mass, k, oligomer_mass_tol, test))
            {
              evidence << " no anchor";
              continue;
            }
            const double chance = ms1Chance_(ms1_peaks, mass, k, oligomer_mass_tol, test.score);
            lowest_chance = std::min(lowest_chance, chance);
            evidence << " anchor z" << test.anchor_charge << std::setprecision(1) << " " << test.measured_mass << ";";
            for (const auto& [c, rel] : test.found) evidence << " z" << c << " " << std::setprecision(3) << rel;
            evidence << " (chance " << std::setprecision(3) << chance << ")";
            if (test.found.size() >= 2 && chance <= 0.01) // each k on its own; the largest passing k is taken
            {
              passed.push_back(k);
              chosen_k = k;
              chosen_chance = chance;
              chosen_mass = test.measured_mass;
            }
          }
          if (passed.size() > 1)
          {
            evidence << "; also passed:";
            for (Size i = 0; i + 1 < passed.size(); i++) evidence << " k" << passed[i];
          }
          ms1_changed += chosen_k > 1 ? 1 : 0;
          auto multiple = best;
          for (auto& c : multiple.copies) c *= chosen_k;
          ss << "\t" << describe(multiple) << "\t" << best.charge * chosen_k << "\t" << chosen_k << "\t" << std::setprecision(1)
             << (chosen_k > 1 ? chosen_mass : best.composition_mass) << "\t" << std::setprecision(3) << (chosen_k > 1 ? chosen_chance : lowest_chance)
             << "\t" << evidence.str();
        }
        for (Size r : members) oligomer_cells[r] = ss.str();
      }
    }

    //-------------------------------------------------------------
    // output, in the input order
    //-------------------------------------------------------------
    time = std::chrono::steady_clock::now();
    {
      std::ofstream out(to_path(out_file));
      if (! out) { throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, out_file); }
      out << header << prsm_columns_ << (detection ? "\tDetectedIonTypes" : "") << (ion_types_auto ? "\tIonTypes" : "") << oligomer_header << "\n";
      for (Size r = 0; r < rows.size(); r++)
      {
        const auto& res = results[r];
        out << lines[r] << "\t" << res.fa_score << "\t" << res.score << "\t" << format_(res.llr) << "\t" << res.matched_fragments << "\t" << res.fragment_hypotheses
            << "\t" << res.chance_rate << "\t" << res.covered_bonds << "\t" << res.coverage << "\t" << format_(res.calibration_ppm) << "\t"
            << res.internal_score << "\t" << res.internal_matched << "\t" << res.internal_hypotheses << "\t" << res.internal_chance_rate << "\t"
            << res.authentic_cleavages << "\t" << res.coverage_with_internal << "\t" << res.internal_chance_bonds << "\t" << res.internal_tag_pieces_asp << "/"
            << res.internal_tag_pieces_pro << "/" << res.internal_tag_pieces_other << "\t" << res.internal_tol_ppm;
        if (detection) out << "\t" << res.detected_ion_types;
        if (ion_types_auto) out << "\t" << row_ion_types[r];
        if (oligomer) out << oligomer_cells[r];
        out << "\n";
      }
    }
    if (! out_annotation_file.empty())
    {
      std::ofstream out(to_path(out_annotation_file));
      if (! out) { throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, out_annotation_file); }
      out << envelope_header_ << "\n";
      for (Size r = 0; r < rows.size(); r++)
      {
        const auto& ion_types = *row_names[r];
        const auto& internal_ion_types = *row_internal_names[r];
        const std::string prsm_index = field(rows[r], col_index);
        const std::string scan = field(rows[r], col_scan);
        std::ostringstream ss;
        for (const auto& e : results[r].envelopes)
        {
          ss << prsm_index << "\t" << scan << "\t" << (e.first >= 0 ? std::string("int(") + internal_ion_types[e.ion_type] + ")" : ion_types[e.ion_type]) << "\t" << e.length << "\t" << e.bond << "\t" << e.charge << "\t"
             << std::fixed << std::setprecision(5) << e.mono_mass << "\t" << e.most_abundant_mz << "\t" << e.matched_peaks << "\t"
             << e.predicted_peaks << "\t" << std::setprecision(4) << e.cosine << "\t" << e.pearson << "\t" << std::setprecision(1) << e.intensity
             << "\t" << std::setprecision(2) << e.ppm_error << "\t" << std::setprecision(4) << e.intensity_rank << "\t"
             << std::setprecision(1) << e.local_density << "\t" << std::setprecision(3) << e.decoy_shift << "\t" << (e.first + 1) << "\n";
        }
        out << ss.str();
      }
    }
    const double write_time = seconds_(time);

    Size annotated = 0, envelopes = 0;
    for (const auto& res : results)
    {
      annotated += res.annotated ? 1 : 0;
      envelopes += res.envelopes.size();
    }
    OPENMS_LOG_INFO << "PrSMs: " << rows.size() << " (" << annotated << " annotated, " << missing_scan << " without their scan in the mzML, "
                    << invalid_proforma << " with an invalid or unsupported ProForma string, " << (rows.size() - annotated - missing_scan - invalid_proforma)
                    << " with an unknown residue); accepted envelopes: " << envelopes << endl;
    OPENMS_LOG_INFO << "Spectra: " << read_count << " read, " << spectra.size() << " kept and annotated (" << profile_count << " centroided)" << endl;
    if (oligomer)
    {
      OPENMS_LOG_INFO << "Oligomer: " << oligomer_spectra << " spectra, one stoichiometry inside the isolation window for " << oligomer_written
                      << ", several (the closest " << max_listed_stoichiometries << " written, their number in CompositionsInWindow) for " << oligomer_several
                      << " (more than " << max_listed_stoichiometries << " for " << oligomer_cut << "); "
                      << oligomer_no_window << " without an isolation window; " << oligomer_by_mass << " screened by a user mass" << endl;
      if (oligomer_ms1) OPENMS_LOG_INFO << "Oligomer MS1: " << ms1_tested << " stoichiometries tested, " << ms1_changed << " taken as a multiple" << endl;
    }
    if (fixed_precursor_charge == 0)
    {
      OPENMS_LOG_INFO << "Precursor charge: " << charge_reasons[0] << " from the raw precursor, " << charge_reasons[1]
                      << " from the precursor mass and the isolation window (raw charge does not fit), " << charge_reasons[2]
                      << " the larger of both (neither fits), " << charge_reasons[3] << " from the precursor mass (no raw charge), "
                      << charge_reasons[4] << " without a precursor cap, " << charge_reasons[5]
                      << " without a cap because the raw charge is too low for the proteoform (no precursor mass)" << endl;
    }
    OPENMS_LOG_INFO << std::fixed << std::setprecision(2) << "Timing (s): PrSM file " << read_time << ", mzML load " << load_time
                    << ", centroiding " << centroid_time << ", annotation " << annotation_time << ", writing " << write_time
                    << ", total " << seconds_(start_time) << endl;
    return EXECUTION_OK;
  }
};

/// @endcond

// the actual main function needed to create an executable
int main(int argc, const char** argv)
{
  TOPPFLASHAnnotator tool;
  return tool.main(argc, argv);
}
