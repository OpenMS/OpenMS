// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hendrik Weisser $
// $Authors: Hendrik Weisser $
// --------------------------------------------------------------------------

#include <OpenMS/APPLICATIONS/TOPPBase.h>

#include <OpenMS/ANALYSIS/ID/PeptideProteinResolution.h>
#include <OpenMS/ANALYSIS/QUANTITATION/PeptideAndProteinQuant.h>

#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/KERNEL/ConsensusMap.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/SVOutStream.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>

#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <OpenMS/FORMAT/MzTabFile.h>
#include <OpenMS/FORMAT/MzTab.h>
#include <OpenMS/METADATA/ExperimentalDesign.h>
#include <OpenMS/FORMAT/ExperimentalDesignFile.h>
#include <OpenMS/FORMAT/ConsensusMapArrowExport.h>
#include <OpenMS/FORMAT/QPXIdentity.h>
#include <OpenMS/FORMAT/QPXFile.h>
#include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
#include <OpenMS/FORMAT/ProteinGroupArrowExport.h>
#include <OpenMS/FORMAT/QPXCollectionExport.h>

using namespace OpenMS;
using namespace std;


//-------------------------------------------------------------
//Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_ProteinQuantifier ProteinQuantifier

@brief Compute peptide and protein abundances from annotated feature/consensus maps or from identification results.

<CENTER>
    <table>
        <tr>
            <th ALIGN = "center"> potential predecessor tools </td>
            <td VALIGN="middle" ROWSPAN=3> &rarr; ProteinQuantifier &rarr;</td>
            <th ALIGN = "center"> potential successor tools </td>
        </tr>
        <tr>
            <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_IDMapper </td>
            <td VALIGN="middle" ALIGN = "center" ROWSPAN=2> external tools @n e.g. for statistical analysis</td>
        </tr>
        <tr>
            <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_FeatureLinkerUnlabeled @n (or another feature grouping tool) </td>
        </tr>
    </table>
</CENTER>

Reference:\n
Weisser <em>et al.</em>: <a href="https://doi.org/10.1021/pr300992u">An automated pipeline for high-throughput label-free quantitative proteomics</a> (J. Proteome Res., 2013, PMID: 23391308).

<B>Input: featureXML or consensusXML</B>

Quantification is based on the intensity values of the features in the input files. Feature intensities are first accumulated to peptide abundances, according to the peptide identifications annotated to the features/feature groups. Then, abundances of the peptides of a protein are aggregated to compute the protein abundance.

The peptide-to-protein step uses the (e.g. 3) most abundant proteotypic peptides per protein to compute the protein abundances. This is a general version of the "top 3 approach" (but only for relative quantification) described in:\n
Silva <em>et al.</em>: Absolute quantification of proteins by LCMS<sup>E</sup>: a virtue of parallel MS acquisition (Mol. Cell. Proteomics, 2006, PMID: 16219938).

With @p method @p iBAQ the abundance of a protein is instead the sum of all of its peptide abundances divided by the number of its theoretically observable peptides, as described in:\n
Schwanh&auml;usser <em>et al.</em>: <a href="https://doi.org/10.1038/nature10098">Global quantification of mammalian gene expression control</a> (Nature, 2011, PMID: 21593866).\n
The theoretically observable peptides are counted in the protein sequence, so every protein needs one; proteins without are left out. The sequences come from the protein hits of the protein inference results: those in the input (a featureXML with one protein identification run that has hits, or a consensusXML with one run that holds inference results) or those from @p protein_groups. Without such results no protein can be quantified with iBAQ. Counted are the fully tryptic peptides (OpenMS' "Trypsin": cleavage after K, R or X, not before P) without missed cleavages, whatever enzyme the data was digested with, whose length is within @p ibaq:min_length and @p ibaq:max_length. The defaults, 6 to 30 amino acids, follow the original definition; @p ibaq:min_length 1 with @p ibaq:max_length 0 counts every tryptic peptide, as earlier versions of OpenMS did. A protein without any peptide in the range has no iBAQ value and is left out with a warning.

Only features/feature groups with unambiguous peptide annotation are used for peptide quantification. It is possible to resolve ambiguities before applying ProteinQuantifier using one of two equivalent mechanisms in OpenMS: @ref TOPP_IDConflictResolver or @ref TOPP_FileFilter (option @p id:keep_best_score_id).

Similarly, only proteotypic peptides (i.e. those matching to exactly one protein) are used for protein quantification <em>by default</em>. Peptide/protein IDs from multiple identification runs can be handled, but will not be differentiated (i.e. protein accessions for a peptide will be accumulated over all identification runs). See section "Optional input: Protein inference/grouping results" below for exceptions to this.

Peptides with the same sequence, but with different modifications are quantified separately on the peptide level, but treated as one peptide for the protein quantification (i.e. the contributions of differently-modified variants of the same peptide are accumulated).

<B>Leaving modified peptides out of the protein quantification</B>

The accumulated value stands for the amount of a peptide irrespective of how much of it carries a modification in a given sample. That is what is wanted where a modification merely splits the signal of a peptide (e.g. methionine oxidation), but not where the modification is itself regulated (e.g. phosphorylation): then neither the modified variants nor the unmodified one follow the abundance of the protein. Such peptides can be left out with @p modifications:exclude, a list of modification names as @ref TOPP_IDFilter uses them (e.g. <tt>-modifications:exclude "Phospho (S)" "Phospho (T)" "Phospho (Y)"</tt>). The list is empty by default, i.e. nothing is left out.

- By default (@p modifications:exclude_counterparts @p true) a peptide is left out with <em>all</em> of its variants - the unmodified one and those carrying other modifications included - as soon as one variant with a listed modification was identified (quantified or not). The abundance of these counterparts depends on the share of the peptide that is modified, so they are no better a measure of the protein than the modified variant.
- With @p modifications:exclude_counterparts @p false only the variants that carry a listed modification themselves are left out; the remaining ones are still accumulated.
- Modifications are matched by their full name, specificity included, and only listed ones have an effect. Fixed modifications and labels (carbamidomethylation, TMT, SILAC labels, ...) therefore need no special treatment.
- Only protein quantities change. The peptide-level output still reports every variant, and @p consensus:normalize, a peptide-level step, still uses all of them. A peptide that is left out does not count towards @p top:N and is not included in the @p n_peptides column of @p out. With @p method @p iBAQ it still counts as theoretically observable, like a peptide that was not detected: the divisor depends only on the protein sequence.
- The identifications are not touched. Unlike after removing them beforehand (@ref TOPP_IDFilter, @p blacklist:modifications), the peptides still support the identification of their protein: the quantification does not change the protein inference results or the PSM counts. A protein all of whose peptides are left out is not quantified. Like every protein that this tool does not quantify, it is then absent from the protein-level outputs: @p out, the protein rows of @p mztab and the protein group view of @p out_qpx.

<B>Output granularity: assays vs. files and channels</B>

By default one protein and peptide abundance is reported per assay. An assay is the experimental-design pair @c (fraction_group, @c label): it spans every fraction file of that fraction group at that label, and its reported value aggregates over those files. Columns are named @c abundance_fgroupF_labelL, where F is the design's Fraction_Group and L its Label. The SampleSection remains metadata and may group several assays as technical or biological replicates; ProteinQuantifier does not sum those replicates.

How the fractions of a group are combined into its assay values is controlled by @p fractions:aggregate. The default @p sum adds them up, treating them as the parts of one separated sample that they are. @p best instead keeps one fraction per peptide and fraction group and discards the rest: the fraction with the most labels at a positive abundance wins, ties are broken by the total of those abundances and then by the lower fraction number. The choice is made once for the whole fraction group and never per label - taking one channel from one fraction and another channel from a different fraction would mix physical aliquots and destroy the reporter-ion ratios that isobaric quantification consists of. Note that @p best reports a fraction of the material rather than all of it, which matters for LFQ, where the value is an absolute intensity, more than for isobaric data, where quantification is relative within a run and any single fraction preserves the ratios.

With @p file_and_channel_level_output the protein abundances are instead reported per (file, channel) cell. These cells are computed with the same peptide-level policy as the assay values (all peptidoforms are accumulated into one peptide; all charge states contribute by default, or only each peptidoform's selected charge with @p best_charge), but the peptide selection and the aggregation are applied <em>per file</em>. Two consequences are worth knowing:

- The cells only decompose the assay value exactly for @p top:N 0 together with @p top:aggregate @p sum. Top-N selection, @p median, @p mean and @p weighted_mean do not commute with aggregation across fractions, so for those settings the cells of an assay neither sum nor average to the assay value.
- The @p top:N requirement ("at least N peptides") is likewise enforced per file, not per assay. In a fractionated experiment this is considerably stricter than the assay-level rule: a protein can easily have N peptides in an assay while no individual fraction contains N of them, in which case the protein is quantified at the assay level but <em>all</em> of its (file, channel) cells are reported as 0. Use @p top:N 0 (optionally with @p top:aggregate @p sum) or @p top:include_all if per-file values are wanted for such data.
- @p fractions:aggregate does not apply to them. A (file, channel) cell is one fraction by definition, so every file is always reported, even under @p best where the assay value comes from a single fraction. The two granularities then describe the data at different completeness on purpose.

With @p best_charge, one charge is selected globally for each modified peptide. Charges are ranked first by the number of distinct assays with a positive abundance and then, on a tie, by total abundance across all assays (an exact tie deterministically keeps the lower charge). Every observation of the selected charge is retained and then combined over the fractions of an assay according to @p fractions:aggregate; the detailed peptide output still reports all observed fraction and charge combinations. The same selected-charge policy is used for assay and file/channel protein quantities.

The detailed @p peptide_out table that this flag produces has one row per (fraction, charge) and one abundance column per (file, channel) covering <em>every</em> file of the experimental design, so a row reports 0.0 for the files and channels its fraction does not cover. Without the flag, @p peptide_out instead writes one column per assay and one row per peptide, with @p fraction reported as "all".

<B>Input: idXML</B>

Quantification based on identification results uses spectral counting, i.e. the abundance of each peptide is the number of times that peptide was identified from an MS2 spectrum (considering only the best hit per spectrum). Different identification runs in the input become distinct inferred assays; this makes it possible to quantify several related runs at once by merging the corresponding idXML files with @ref TOPP_IDMerger. Depending on the presence of multiple runs, output format and applicable parameters are the same as for featureXML and consensusXML, respectively.

The notes above regarding quantification on the protein level and the treatment of modifications also apply to idXML input. In particular, this means that the settings @p top 0 and @p aggregate @p sum should be used to get the "classical" spectral counting quantification on the protein level (where all identifications of all peptides of a protein are summed up).

<B>Optional input: Protein inference/grouping results</B>

By default only proteotypic peptides (i.e. those matching to exactly one protein) are used for protein quantification. However, this limitation can be overcome: Protein inference results for the complete data set can be supplied with the @p protein_groups option (or included in a featureXML input). In that case, the peptide-to-protein references from that file are used (rather than those from @p in), and groups of indistinguishable proteins will be quantified. Each reported protein quantity then refers to the total for the respective group.

In order for everything to work correctly, it is important that the protein inference results come from the same identifications that were used to annotate the quantitative data. We suggest to use the OpenMS tool ProteinInference @ref TOPP_ProteinInference. 

More information below the parameter specification.

<B>Optional output: QPX Parquet (@p out_qpx)</B>

@p out_qpx writes the quantification as a QPX collection - @c quantms.feature.parquet, @c quantms.psm.parquet and @c quantms.pg.parquet - for consensusXML input. QPX is an interchange format with a strict value contract, and OpenMS refuses to write a table it cannot represent rather than emit one that will not join. A refusal ends the tool with an error and removes the QPX files that this run has written, including any view already written. QPX files that were in the directory before the run are kept, so a failed run into a directory that holds an earlier collection can leave files of that collection behind, or a mix of old and new views. The other outputs (@p out, @p peptide_out, @p mztab) are written before the export and are not affected. The export is also refused if no protein is quantified, because no protein group is left for the protein-group view.

Consensus maps produced by @ref TOPP_ProteomicsLFQ and @ref TOPP_IsobaricWorkflow satisfy the contract by construction; those two are the supported producers. A map assembled by a different pipeline may not. What the contract requires, and how to satisfy it, is documented in one place: on OpenMS::QPXValueValidation, the class that enforces it.

@note Currently mzIdentML (mzid) is not directly supported as an input/output format of this tool. Convert mzid files to/from idXML using @ref TOPP_IDFileConverter if necessary.

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_ProteinQuantifier.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_ProteinQuantifier.html

<B>Output format</B>

The output files produced by this tool have a table format, with columns as described below:

<b>Protein output</b> (one protein/set of indistinguishable proteins per line):
- @b protein: Protein accession(s) (as in the annotations in the input file; separated by "/" if more than one).
- @b n_proteins: Number of indistinguishable proteins quantified (usually "1").
- @b protein_score: Protein score, e.g. ProteinProphet probability (if available).
- @b n_peptides: Number of proteotypic peptides observed for this protein (or group of indistinguishable proteins) across all assays, not counting peptides that @p modifications:exclude leaves out. Note that not necessarily all of these peptides contribute to the protein abundance (depending on parameter @p top).
- @b abundance_fgroupF_labelL: Computed protein abundance for assay @c (F, @c L). There is one self-describing column per assay in the experimental design.

<b>Peptide output</b> (one peptide or - if @p best_charge is set - one charge state and fraction of a peptide per line):
- @b peptide: Peptide sequence. Only peptides that occur in unambiguous annotations of features are reported.
- @b protein: Protein accession(s) for the peptide (separated by "/" if more than one).
- @b n_proteins: Number of proteins this peptide maps to. (Same as the number of accessions in the previous column.)
- @b charge: Charge state quantified in this line. "0" (for "all charges") unless @p best_charge was set.
- @b abundance_fgroupF_labelL: Computed peptide abundance for assay @c (F, @c L). If the charge in the preceding column is 0, this is the total abundance over all charge states; otherwise, it is only the abundance observed for the indicated charge (in this case, the detailed table uses file/channel columns instead). For consensusXML input, the reported values are already normalized if @p consensus:normalize was set.

<B>Protein quantification examples</B>

While quantification on the peptide level is fairly straight-forward, a number of options influence quantification on the protein level - especially for consensusXML input. The three parameters @p top:N, @p top:include_all and @p consensus:fix_peptides determine which peptides are used to quantify proteins in different assays.

As an example, consider a protein with four proteotypic peptides. Each peptide is detected in a subset of three assays, as indicated in the table below. The peptides are ranked by abundance (1: highest, 4: lowest; assuming for simplicity that the order is the same in all assays).

<CENTER>
    <table>
        <tr>
            <td></td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> assay 1 </td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> assay 2 </td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> assay 3 </td>
        </tr>
        <tr>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> peptide 1 </td>
            <td ALIGN="center"> X </td>
            <td></td>
            <td ALIGN="center"> X </td>
        </tr>
        <tr>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> peptide 2 </td>
            <td ALIGN="center"> X </td>
            <td ALIGN="center"> X </td>
            <td></td>
        </tr>
        <tr>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> peptide 3 </td>
            <td ALIGN="center"> X </td>
            <td ALIGN="center"> X </td>
            <td ALIGN="center"> X </td>
        </tr>
        <tr>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> peptide 4 </td>
            <td ALIGN="center"> X </td>
            <td ALIGN="center"> X </td>
            <td></td>
        </tr>
    </table>
</CENTER>

Different parameter combinations lead to different quantification scenarios, as shown here:

<CENTER>
    <table>
        <tr>
          <td ALIGN="center" BGCOLOR="#EBEBEB" COLSPAN=3> @b parameters \n "*": no effect in this case </td>
          <td ALIGN="center" BGCOLOR="#EBEBEB" COLSPAN=3> <b>peptides used for quantification</b> \n "(...)": not quantified here because ... </td>
          <td ALIGN="center" VALIGN="middle" BGCOLOR="#EBEBEB" ROWSPAN=2> explanation </td>
        </tr>
        <tr>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> @p top </td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> @p include_all </td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> @p c.:fix_peptides </td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> assay 1 </td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> assay 2 </td>
            <td ALIGN="center" BGCOLOR="#EBEBEB"> assay 3 </td>
        </tr>
        <tr>
            <td ALIGN="center"> 0 </td>
            <td ALIGN="center"> * </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> 1, 2, 3, 4 </td>
            <td ALIGN="center"> 2, 3, 4 </td>
            <td ALIGN="center"> 1, 3 </td>
            <td> all peptides </td>
        </tr>
        <tr>
            <td ALIGN="center"> 1 </td>
            <td ALIGN="center"> * </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> 1 </td>
            <td ALIGN="center"> 2 </td>
            <td ALIGN="center"> 1 </td>
            <td> single most abundant peptide </td>
        </tr>
        <tr>
            <td ALIGN="center"> 2 </td>
            <td ALIGN="center"> * </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> 1, 2 </td>
            <td ALIGN="center"> 2, 3 </td>
            <td ALIGN="center"> 1, 3 </td>
            <td> two most abundant peptides </td>
        </tr>
        <tr>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> 1, 2, 3 </td>
            <td ALIGN="center"> 2, 3, 4 </td>
            <td ALIGN="center"> (too few peptides) </td>
            <td> three most abundant peptides </td>
        </tr>
        <tr>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> 1, 2, 3 </td>
            <td ALIGN="center"> 2, 3, 4 </td>
            <td ALIGN="center"> 1, 3 </td>
            <td> three or fewer most abundant peptides </td>
        </tr>
        <tr>
            <td ALIGN="center"> 4 </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> * </td>
            <td ALIGN="center"> 1, 2, 3, 4 </td>
            <td ALIGN="center"> (too few peptides) </td>
            <td ALIGN="center"> (too few peptides) </td>
            <td> four most abundant peptides </td>
        </tr>
        <tr>
            <td ALIGN="center"> 4 </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> * </td>
            <td ALIGN="center"> 1, 2, 3, 4 </td>
            <td ALIGN="center"> 2, 3, 4 </td>
            <td ALIGN="center"> 1, 3 </td>
            <td> four or fewer most abundant peptides </td>
        </tr>
        <tr>
            <td ALIGN="center"> 0 </td>
            <td ALIGN="center"> * </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> 3 </td>
            <td> all peptides present in every assay </td>
        </tr>
        <tr>
            <td ALIGN="center"> 1 </td>
            <td ALIGN="center"> * </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> 3 </td>
            <td> single peptide present in most assays </td>
        </tr>
        <tr>
            <td ALIGN="center"> 2 </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> 1, 3 </td>
            <td ALIGN="center"> (peptide 1 missing) </td>
            <td ALIGN="center"> 1, 3 </td>
            <td> two peptides present in most assays </td>
        </tr>
        <tr>
            <td ALIGN="center"> 2 </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> 1, 3 </td>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> 1, 3 </td>
            <td> two or fewer peptides present in most assays </td>
        </tr>
        <tr>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> no </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> 1, 2, 3 </td>
            <td ALIGN="center"> (peptide 1 missing) </td>
            <td ALIGN="center"> (peptide 2 missing) </td>
            <td> three peptides present in most assays </td>
        </tr>
        <tr>
            <td ALIGN="center"> 3 </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> yes </td>
            <td ALIGN="center"> 1, 2, 3 </td>
            <td ALIGN="center"> 2, 3 </td>
            <td ALIGN="center"> 1, 3 </td>
            <td> three or fewer peptides present in most assays </td>
        </tr>
    </table>
</CENTER>

<B>Further considerations for parameter selection</B>

With @p best_charge and the protein aggregation settings, there is a trade-off between comparability of protein abundances within an assay and of abundances for the same protein across different assays.\n
Setting @p best_charge may increase reproducibility between assays, but will distort the proportions of protein abundances within an assay. The reason is that ionization properties vary between peptides, but should remain constant across assays. Filtering by charge state can help to reduce the impact of feature detection differences between assays.\n
For @p aggregate, there is a qualitative difference between @p (intensity weighted) mean/median and @p sum in the effect that missing peptide abundances have (only if @p include_all is set or @p top is 0): @p (intensity weighted) mean and @p median ignore missing cases, averaging only present values. If low-abundant peptides are not detected in some assays, the computed protein abundances for those assays may thus be too optimistic. @p sum implicitly treats missing values as zero, so this problem does not occur and comparability across assays is ensured. However, with @p sum the total number of peptides ("summands") available for a protein may affect the abundances computed for it (depending on @p top), so results within an assay may become unproportional.

*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES


class TOPPProteinQuantifier :
  public TOPPBase
{
public:

  TOPPProteinQuantifier() :
    TOPPBase("ProteinQuantifier", "Compute peptide and protein abundances"),
    algo_params_(), proteins_(), peptides_(), columns_headers_(),
    spectral_counting_(false) {}

protected:

  typedef PeptideAndProteinQuant::PeptideQuant PeptideQuant;
  typedef PeptideAndProteinQuant::ProteinQuant ProteinQuant;
  typedef PeptideAndProteinQuant::Statistics Statistics;
  typedef ProteinIdentification::ProteinGroup ProteinGroup;

  Param algo_params_; // parameters for PeptideAndProteinQuant algorithm
  ProteinIdentification proteins_; // protein inference results (proteins)
  PeptideIdentificationList peptides_; // protein inference res. (peptides)
  ConsensusMap::ColumnHeaders columns_headers_; // information about experimental design
  bool spectral_counting_; // quantification based on spectral counting?

  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "", "Input file");
    setValidFormats_("in", ListUtils::create<std::string>("featureXML,consensusXML,idXML"));
    registerInputFile_("protein_groups", "<file>", "", "Protein inference results for the identification runs that were used to annotate the input (e.g. via the ProteinInference tool).\nInformation about indistinguishable proteins will be used for protein quantification.", false);
    setValidFormats_("protein_groups", ListUtils::create<std::string>("idXML"));

    registerInputFile_("design", "<file>", "", "input file containing the experimental design", false);
    setValidFormats_("design", ListUtils::create<std::string>("tsv"));

    // output
    registerOutputFile_("out", "<file>", "", "Output file for protein abundances", false);
    setValidFormats_("out", ListUtils::create<std::string>("csv"));

    registerOutputFile_("peptide_out", "<file>", "", "Output file for peptide abundances", false);
    setValidFormats_("peptide_out", ListUtils::create<std::string>("csv"));

    registerOutputFile_("mztab", "<file>", "", "Output file (mzTab)", false);
    setValidFormats_("mztab", ListUtils::create<std::string>("mzTab"));

    registerOutputDir_("out_qpx", "<directory>", "", "Output directory for QPX Parquet files (quantms.feature.parquet, quantms.psm.parquet, quantms.pg.parquet). Only supported for consensusXML input.\nQPX has a strict value contract; input that does not meet it is refused outright and no files are written. Maps produced by ProteomicsLFQ or IsobaricWorkflow satisfy it by construction, other pipelines may not. The contract is documented on the OpenMS::QPXValueValidation class, which enforces it.", false, false);

    // algorithm parameters:
    addEmptyLine_();
    Param temp = PeptideAndProteinQuant().getParameters();
    registerFullParam_(temp);

    registerStringOption_("greedy_group_resolution", "<choice>", "false", "Pre-process identifications with greedy resolution of shared peptides based on the protein group probabilities. (Only works with an idXML file given as protein_groups parameter).", false);
    setValidStrings_("greedy_group_resolution", ListUtils::create<std::string>("true,false"));
    registerStringOption_("file_and_channel_level_output", "<choice>", "false", "Output protein abundances with detailed file+channel level headers (similar to detailed peptide output). When enabled, protein output will show abundance_filename_channel columns instead of assay columns.\nNote that peptide selection and aggregation are then applied per file, not per assay: 'top:N' requires N peptides in that single file (much stricter than the assay-level rule for fractionated data, where all cells of a quantified protein can end up 0), and the cells only decompose the assay-level value for 'top:N' 0 with 'top:aggregate' sum.", false);
    setValidStrings_("file_and_channel_level_output", {"true","false"});

    registerTOPPSubsection_("format", "Output formatting options");
    registerStringOption_("format:separator", "<sep>", "", "Character(s) used to separate fields; by default, the 'tab' character is used", false);
    registerStringOption_("format:quoting", "<method>", "double", "Method for quoting of strings: 'none' for no quoting, 'double' for quoting with doubling of embedded quotes,\n'escape' for quoting with backslash-escaping of embedded quotes", false);
    setValidStrings_("format:quoting", ListUtils::create<std::string>("none,double,escape"));
    registerStringOption_("format:replacement", "<x>", "_", "If 'quoting' is 'none', used to replace occurrences of the separator in strings before writing", false);

  }

  /// Sorted, unique abundance-column keys at the reported (fraction group, label) grain.
  static vector<pair<UInt, UInt>> assayKeys_(const ExperimentalDesign& ed)
  {
    set<pair<UInt, UInt>> keys;
    for (const auto& row : ed.getMSFileSection())
    {
      keys.emplace(row.fraction_group, row.label);
    }
    return {keys.begin(), keys.end()};
  }

  /// Write a table of peptide results.
  void writePeptideTable_(SVOutStream& out, const PeptideQuant& quant, const ExperimentalDesign& ed)
  {
    ExperimentalDesign::MSFileSection msfile_section = ed.getMSFileSection();
    const bool best_charge = algo_params_.getValue("best_charge") == "true";
    const UInt n_labels = (UInt)ed.getNumberOfLabels();
    const auto assay_keys = assayKeys_(ed);

    // Extract the Spectra Filepath column from the design.
    // Keyed by (fraction group, fraction) like the protein table: the detailed rows below report
    // one cell per (file, channel), so every fraction file has to survive. Keying by fraction group
    // alone collapses all fractions of a group onto whichever file the design happens to list last,
    // which drops 11 of 12 files for a 12-fraction group.
    map<UInt64, map<UInt64, std::string>> design_group_fraction_filename;
    for (ExperimentalDesign::MSFileSectionEntry const& f : msfile_section)
    {
      const std::string fn = File::stemName(f.path);
      design_group_fraction_filename[f.fraction_group][f.fraction] = fn;
    }

    // write header:
    out << "peptide" << "protein" << "n_proteins" << "charge";
    if (best_charge)
    {
      for (const auto& [fraction_group, fraction_to_filename] : design_group_fraction_filename)
      {
        for (const auto& [fraction, filename] : fraction_to_filename)
        {
          for (UInt c = 1; c <= n_labels; ++c)
          {
            out << "abundance|" + filename + "|ch" + StringUtils::toStr(c);
          }
        }
      }
    }
    else
    {
      for (const auto& [fraction_group, label] : assay_keys)
      {
        out << "abundance_fgroup" + StringUtils::toStr(fraction_group)
             + "_label" + StringUtils::toStr(label);
      }
    }

    out << "fraction" << nl;

    for (auto const & q : quant) // loop over sequence->peptide data
    {
      if (q.second.fraction_group_abundances.empty())
      { 
        continue; // not quantified
      }
      StringList accessions;
      for (std::string acc : q.second.accessions)
      {
        accessions.push_back(StringUtils::substitute(acc, '/', '_'));
      }
      std::string protein = ListUtils::concatenate(accessions, "/");

      if (best_charge)
      {
        // write individual abundances (one line for each charge state and fraction):
        for (auto const & fa : q.second.abundances) // loop over fractions
        {
          const Size fraction = fa.first;
          auto& filename_to_chargemap = fa.second; // filenames -> (charge -> abundance)

          std::set<Int> charge_of_peptide; // store the charge states of the peptide

          // determine charge states the peptide was quantified over all files
          for (const auto& filenames : filename_to_chargemap) {
            for (const auto& [charge, abundance] : filenames.second) {
              charge_of_peptide.insert(charge); // store the charge state for this peptide
            }
          }

          for (Int charge : charge_of_peptide)
          {
            // write peptide sequence, protein, number of accessions, and charge:
            out << q.first.toString() << protein << accessions.size() << charge;

            // fill file + channel/label columns
            for (const auto& [fraction_group, fraction_to_filename] : design_group_fraction_filename) // note: we need to use the order in the experimental design file
            {
              for (const auto& [design_fraction, filename] : fraction_to_filename)
              {
                for (UInt c = 1; c <= n_labels; ++c)
                {
                  // Always emit a value, exactly as the protein table does. A file the peptide was
                  // never seen in, a file that saw it only at another charge, and a channel without
                  // a value are all reported as 0.0; emitting nothing for any of them would shift
                  // every later cell of the row one column to the left.
                  double abundance = 0.0;
                  if (auto file_it = filename_to_chargemap.find(filename); file_it != filename_to_chargemap.end())
                  {
                    if (auto charge_it = file_it->second.find(charge); charge_it != file_it->second.end())
                    {
                      if (auto channel_it = charge_it->second.find(c); channel_it != charge_it->second.end())
                      {
                        abundance = channel_it->second;
                      }
                    }
                  }
                  out << abundance;
                }
              }
            }
            out << fraction << endl; // output fraction
          }
        }
      }
      else
      {
        // Write assay totals accumulated over fractions and either all charge states or the
        // globally selected charge, depending on best_charge.
        out << q.first.toString() << protein << accessions.size() << 0;

        for (const auto& [fraction_group, label] : assay_keys)
        {
          double abundance = 0.0;
          if (auto group_it = q.second.fraction_group_abundances.find(fraction_group);
              group_it != q.second.fraction_group_abundances.end())
          {
            if (auto label_it = group_it->second.find(label); label_it != group_it->second.end())
            {
              abundance = label_it->second;
            }
          }
          out << abundance;
        }

        out << "all" << endl;
      }
    }
  }

  /// Write header for protein table based on output format options
  void writeProteinTableHeader_(SVOutStream& out, const ExperimentalDesign& ed,
                               const map<UInt64, map<UInt64, std::string>>& design_group_fraction_filename,
                               const vector<pair<UInt, UInt>>& assay_keys,
                               UInt64 n_files, bool channel_level_output)
  {
    // write header:
    out << "protein" << "n_proteins" << "protein_score" << "n_peptides";
    
    if (channel_level_output)
    {
      OPENMS_LOG_INFO << "Writing detailed protein output for " << design_group_fraction_filename.size()
        << " fraction groups "
        << n_files << " files and "
        << ed.getNumberOfLabels() << " channels." << std::endl;

      // Use detailed file+channel headers
      for (const auto& [fraction_group, filename_map] : design_group_fraction_filename) // ordered by fraction_group identifier
      {
        for (const auto& [fraction, filename] : filename_map)
        {
          for (Size c = 1; c <= ed.getNumberOfLabels(); ++c)
          {
            out << "abundance|" + filename + "|ch" + StringUtils::toStr(c);
          }
        }
      }
    }
    else
    {
      for (const auto& [fraction_group, label] : assay_keys)
      {
        out << "abundance_fgroup" + StringUtils::toStr(fraction_group)
             + "_label" + StringUtils::toStr(label);
      }
    }

    out << endl;
  }

  /// Write a table of protein results.
  void writeProteinTable_(SVOutStream& out, const ProteinQuant& quant, const ExperimentalDesign& ed)
  {
    const bool channel_level_output = (getStringOption_("file_and_channel_level_output") == "true");
    const auto assay_keys = assayKeys_(ed);
    
    ExperimentalDesign::MSFileSection msfile_section = ed.getMSFileSection();
    
    // Extract the Spectra Filepath column from the design
    map<UInt64, map<UInt64, std::string>> design_group_fraction_filename;
    UInt64 n_files = 0;
    for (ExperimentalDesign::MSFileSectionEntry const& f : msfile_section)
    {
      const std::string fn = File::stemName(f.path);
      design_group_fraction_filename[f.fraction_group][f.fraction] = fn;
      n_files++;
    }
    
    // Write table header
    writeProteinTableHeader_(out, ed, design_group_fraction_filename, assay_keys, n_files,
                             channel_level_output);

    // mapping: accession of leader -> (accessions of grouped proteins, score)
    map<std::string, pair<StringList, double> > leader_to_group;
    if (!proteins_.getIndistinguishableProteins().empty())
    {
      for (auto group : proteins_.getIndistinguishableProteins()) //OMS_CODING_TEST_EXCLUDE
      {
        StringList& accessions = leader_to_group[group.accessions[0]].first;
        accessions = group.accessions;
        for (auto & acc : accessions)
        {
          StringUtils::substitute(acc, '/', '_'); // to allow concatenation later
        }
        leader_to_group[group.accessions[0]].second = group.probability;
      }
    }

    for (auto const & q : quant) // for each protein quantification
    {
      if (q.second.fraction_group_abundances.empty())
      {
        continue; // not quantified
      }
      if (leader_to_group.empty())
      {
        out << q.first << 1;
        if (proteins_.getHits().empty())
        {
          out << 0;
        }
        else
        {
          vector<ProteinHit>::iterator pos = proteins_.findHit(q.first);
          out << pos->getScore();
        }
      }
      else
      {
        pair<StringList, double>& group = leader_to_group[q.first];
        out << ListUtils::concatenate(group.first, "/") << group.first.size()
            << group.second;
      }
      Size n_peptide = q.second.peptide_fraction_group_abundances.size();
      out << n_peptide;

      if (channel_level_output)
      {
        // Write detailed abundances (file+channel level)
        // We loop over the filenames in the design file, as this is the order we expect in the output.
        for (const auto& [group_id, fraction_to_filename_map] : design_group_fraction_filename)
        {
          for (auto [fraction, design_filename] : fraction_to_filename_map)
          {
            // Process each filename within the fraction group
            // important: strip file extension and path to find the entry
            design_filename = File::stemName(design_filename);
            
            #ifdef DEBUG_PROTEINQUANTIFIER
            std::cout 
              << "Experimental design: fraction group: " << group_id 
              << ", filename: '" << design_filename
              << "', fraction: " << fraction
              << " of the experimental design." << std::endl;
            #endif

            // for each file in the design, fill the channels quantity
            for (Size c = 1; c <= ed.getNumberOfLabels(); ++c)
            {
              double channel_quantity{};

              const auto& filename_to_channel_map = q.second.channel_level_abundances;

              if (auto file_level_it = filename_to_channel_map.find(design_filename); 
                file_level_it != filename_to_channel_map.end())
              {
                // Found the file, now search for the channel
                if (auto channel_it = file_level_it->second.find(c);
                    channel_it != file_level_it->second.end())
                {
                  channel_quantity = channel_it->second; // there should be only one entry per file+channel
                }
              }
         
              out << channel_quantity; // Always output a value (0.0 if no data found) to maintain CSV structure
            }    
          }
        }
      }
      else
      {
        for (const auto& [fraction_group, label] : assay_keys)
        {
          double abundance = 0.0;
          if (auto group_it = q.second.fraction_group_abundances.find(fraction_group);
              group_it != q.second.fraction_group_abundances.end())
          {
            if (auto label_it = group_it->second.find(label); label_it != group_it->second.end())
            {
              abundance = label_it->second;
            }
          }
          out << abundance;
        }
      }
      out << endl;
    }
  }


  /// Write comment lines before a peptide/protein table.
  void writeComments_(SVOutStream& out, const ExperimentalDesign& ed, const bool proteins = true)
  {
    std::string what = (proteins ? "Protein" : "Peptide");
    bool old = out.modifyStrings(false);
    bool is_ibaq = algo_params_.getValue("method") == "iBAQ";
    out << "# " + what + " abundances computed from file '" +
      getStringOption_("in") + "'" << endl;
    StringList relevant_params;
    if (proteins) // parameters relevant only for protein output
    {
      relevant_params.push_back("method");
      if (is_ibaq)
      {
        relevant_params.push_back("ibaq:min_length");
        relevant_params.push_back("ibaq:max_length");
      }
      else
      {
        relevant_params.push_back("top:N");
        Size top = algo_params_.getValue("top:N");
        if (top != 1)
        {
          relevant_params.push_back("top:aggregate");
          if (top != 0)
          {
            relevant_params.push_back("top:include_all");
          }
        }
      }
    }
    relevant_params.push_back("best_charge"); // also for peptide output

    // Only worth a line when it actually did something: the assay values of an unfractionated
    // experiment are one fraction either way, and 'sum' is what every earlier version did.
    if ((algo_params_.getValue("fractions:aggregate") != "sum") && (ed.getNumberOfFractions() > 1))
    {
      relevant_params.push_back("fractions:aggregate");
    }

    if (assayKeys_(ed).size() > 1) // flags only for consensusXML input
    {
      relevant_params.push_back("consensus:normalize");
      if (proteins)
      {
        relevant_params.push_back("consensus:fix_peptides");
      }
    }

    std::string params;
    const auto add_param = [&](const std::string& name) { params += name + "=" + algo_params_.getValue(name).toString() + ", "; };
    for (const std::string& str : relevant_params)
    {
      // flags are named only when set
      if (algo_params_.getValue(str).toString() != "false") { add_param(str); }
    }

    // Only protein quantities are affected, and only once the list names a modification: the
    // header of every run with the default (empty) list stays as it was. Both are named with their
    // value: 'exclude_counterparts' is on by default, so its 'false' is what a reader has to be told.
    if (proteins && !algo_params_.getValue("modifications:exclude").toStringVector().empty())
    {
      add_param("modifications:exclude");
      add_param("modifications:exclude_counterparts");
    }
    if (params.empty())
    {
      params = "(none)";
    }
    else
    {
      params.resize(params.size() - 2); // remove trailing ", "
    }
    out << "# Parameters (relevant only): " + params << endl;

    // Name the runs behind each assay column. The column states its (fraction group, label)
    // coordinates, but those are only meaningful against a design - and when none was given they
    // were invented from the consensus map, so the reader has no other way to learn that
    // 'fgroup1_label1' means these files. The detailed columns already carry the file in
    // their own name and need no legend.
    //
    // This replaces a sample-keyed legend that named ONE file per sample, so a fractionated sample
    // was represented by whichever of its fractions came last, and that was only ever printed
    // beside the detailed columns, where no sample number appears at all.
    const bool detailed_file_columns = proteins
      ? getStringOption_("file_and_channel_level_output") == "true"
      : algo_params_.getValue("best_charge") == "true";
    if (!detailed_file_columns)
    {
      // Keyed on the fraction group alone: every label of a group is carried by the same files, so
      // listing per assay would repeat one file list once per channel - 24 copies of 12 filenames
      // for a 2-plex-pair, 12-fraction TMT design.
      // Fractions in fraction order, so a fractionated group reads as its elution series.
      map<UInt, set<pair<unsigned, std::string>>> runs_by_group;
      for (const auto& row : ed.getMSFileSection())
      {
        runs_by_group[row.fraction_group].emplace(row.fraction, File::stemName(row.path));
      }
      std::string desc;
      for (const auto& [fraction_group, runs] : runs_by_group)
      {
        if (!desc.empty()) { desc += "; "; }
        desc += "fgroup" + StringUtils::toStr(fraction_group) + ": ";
        bool first = true;
        for (const auto& [fraction, run] : runs)
        {
          if (!first) { desc += ", "; }
          first = false;
          desc += "'" + run + "'";
        }
      }
      if (!desc.empty()) { out << "# Runs per fraction group: " + desc << nl; }
    }

    out.modifyStrings(old);
  }

  /// Write processing statistics.
  void writeStatistics_(const Statistics& stats)
  {
    OPENMS_LOG_INFO << "\nProcessing summary - number of...";
    if (spectral_counting_)
    {
      OPENMS_LOG_INFO << "\n...spectra: " << stats.total_features << " identified"
               << "\n...peptides: " << stats.quant_peptides
               << " identified and quantified (considering best hits only)";
    }
    else
    {
      OPENMS_LOG_INFO << "\n...features: " << stats.quant_features
               << " used for quantification, " << stats.total_features
               << " total (" << stats.blank_features << " no annotation, "
               << stats.ambig_features << " ambiguous annotation)"
               << "\n...peptides: "  << stats.quant_peptides
               << " quantified, " << stats.total_peptides
               << " identified (considering best hits only)";
    }
    if (!getStringOption_("out").empty())
    {
      bool include_all = algo_params_.getValue("top:include_all") == "true";
      Size top_n = algo_params_.getValue("top:N");
      OPENMS_LOG_INFO << "\n...proteins/protein groups: " << stats.quant_proteins
               << " quantified";
      if (top_n > 1)
      {
        if (include_all)
        {
          OPENMS_LOG_INFO << " (incl. ";
        }
        else
        {
          OPENMS_LOG_INFO << ", ";
        }
        OPENMS_LOG_INFO << stats.too_few_peptides << " with fewer than " << top_n
                 << " peptides";
        if (stats.n_samples > 1)
        {
          OPENMS_LOG_INFO << " in every assay";
        }
        if (include_all)
        {
          OPENMS_LOG_INFO << ")";
        }
      }
    }
    OPENMS_LOG_INFO << endl;
  }

  ExperimentalDesign getExperimentalDesignIds_(const std::string & design_file, const vector<ProteinIdentification> & proteins)
  {
    if (!design_file.empty()) // load experimental design file
    {
      return ExperimentalDesignFile::load(design_file, false);
      // TODO FRACTIONS: check if ed sane
    }
    else  // no design file provided
    {
      return ExperimentalDesign::fromIdentifications(proteins);
    }
  }

  ExperimentalDesign getExperimentalDesignFeatureMap_(const std::string & design_file, const FeatureMap & fm)
  {
    if (!design_file.empty()) // experimental design file
    {
      return ExperimentalDesignFile::load(design_file, false);
      // TODO FRACTIONS: check if ed sane
    }
    else  // no design given
    {
      return ExperimentalDesign::fromFeatureMap(fm);
    }
  }

  ExperimentalDesign getExperimentalDesignConsensusMap_(const std::string & design_file, const ConsensusMap & cm)
  {
    if (!design_file.empty()) // load experimental design file
    {
      return ExperimentalDesignFile::load(design_file, false);
      // TODO FRACTIONS: check if ed sane
    }
    else  // no design file provided
    {
      OPENMS_LOG_INFO << "No design file given. Trying to infer from consensus map." << std::endl;
      return ExperimentalDesign::fromConsensusMap(cm);
    }
  }

  /// Process FeatureXML input and perform quantification
  ExperimentalDesign processFeatureXMLInput_(const std::string& in, const std::string& design_file,
                                            PeptideAndProteinQuant& quantifier)
  {
    FeatureMap features;
    FileHandler().loadFeatures(in, features, {FileTypes::FEATUREXML});
    columns_headers_[0].filename = in;

    ExperimentalDesign ed = getExperimentalDesignFeatureMap_(design_file, features);

    // protein inference results in the featureXML?
    const auto feature_proteins = IdentificationDataConverter::proteinIdentifications(features);
    if (getStringOption_("protein_groups").empty() &&
        (feature_proteins.size() == 1) &&
        (!feature_proteins[0].getHits().empty()))
    {
      proteins_ = feature_proteins[0];
    }
    quantifier.readQuantData(features, ed);
    quantifier.quantifyPeptides(peptides_);
    quantifier.quantifyProteins(proteins_);
    
    return ed;
  }

  /// Process IdXML input and perform quantification
  ExperimentalDesign processIdXMLInput_(const std::string& in, const std::string& design_file,
                                       PeptideAndProteinQuant& quantifier)
  {
    spectral_counting_ = true;
    vector<ProteinIdentification> proteins;
    PeptideIdentificationList peptides;
    FileHandler().loadIdentifications(in, proteins, peptides, {FileTypes::IDXML});
    for (Size i = 0; i < proteins.size(); ++i)
    {
      columns_headers_[i].filename = proteins[i].getSearchEngine() + "_" + proteins[i].getDateTime().toString();
    }

    ExperimentalDesign ed = getExperimentalDesignIds_(design_file, proteins);

    // protein inference results in the idXML?
    if (getStringOption_("protein_groups").empty() && (proteins.size() == 1) &&
        (!proteins[0].getHits().empty()))
    {
      proteins_ = proteins[0];
    }
    quantifier.readQuantData(proteins, peptides, ed);
    quantifier.quantifyPeptides(peptides_);
    quantifier.quantifyProteins(proteins_);
    
    return ed;
  }

  /// Process ConsensusXML input and perform quantification
  /// Loads @p in into @p consensus, quantifies it and writes the mzTab file. With @p annotate_proteins
  /// (needed for the mzTab file and for exportQPX_()), @p ids receives the identifications of @p consensus with
  /// the protein quantities annotated to the protein groups of their first protein identification.
  ExperimentalDesign processConsensusXMLInput_(const std::string& in, const std::string& design_file, const std::string& mztab,
                                              const bool annotate_proteins, PeptideAndProteinQuant& quantifier,
                                              ConsensusMap& consensus, MapPeptideIdentifications& ids)
  {
    FileHandler().loadConsensusFeatures(in, consensus, {FileTypes::CONSENSUSXML});

    // Drop features whose peptide identifications disagree on the top sequence. They already
    // contribute nothing: PeptideAndProteinQuant::getAnnotation_() returns an empty hit for
    // them, so they are absent from every abundance this tool computes. Removing them here
    // makes that explicit and keeps any QPX export describing exactly what was quantified --
    // the QPX feature and pg views record one peptide per feature and reject ambiguity.
    // Identifications agreeing on the same modified sequence are unambiguous and kept.
    {
      const Size before = consensus.size();
      // by the best match of each identification of a feature
      const auto& data = consensus.getIdentificationData();
      consensus.eraseFeatures([&data](const ConsensusFeature& feature)
      {
        return feature.getAnnotationState(data) == BaseFeature::AnnotationState::FEATURE_ID_MULTIPLE_DIVERGENT;
      });
      if (const Size removed = before - consensus.size(); removed > 0)
      {
        OPENMS_LOG_WARN << "ProteinQuantifier: ignoring " << removed << " of " << before
                        << " consensus feature(s) whose peptide identifications disagree on the "
                           "top sequence; they cannot be attributed to one peptide and are "
                           "excluded from quantification. Resolve the conflicts first "
                           "(IDConflictResolver or FileFilter with id:keep_best_score_id)."
                        << std::endl;
      }
    }

    columns_headers_ = consensus.getColumnHeaders();

    ExperimentalDesign ed = getExperimentalDesignConsensusMap_(design_file, consensus);

    bool inference_in_cxml = false;
    // protein inference results in the consensusXML or from external ID-only file?
    if (getStringOption_("protein_groups").empty())
    {
      auto proteins = IdentificationDataConverter::proteinIdentifications(consensus);
      if ((proteins.size() == 1) && proteins[0].hasInferenceData())
      {
        proteins_ = std::move(proteins[0]);
        inference_in_cxml = true;
      }
    }

    quantifier.readQuantData(consensus, ed);
    quantifier.quantifyPeptides(peptides_);
    quantifier.quantifyProteins(proteins_);

    // the identifications as the mzTab file and exportQPX_() write them, with the quantified protein run: in place of
    // the protein run of the inference results, or as the first protein identification
    if (annotate_proteins)
    {
      ids = IdentificationDataConverter::exportMapIdentifications(consensus);
      // annotate quants to protein(groups) for easier export in mzTab and QPX
      auto const & protein_quants = quantifier.getProteinResults();
      quantifier.annotateQuantificationsToProteins(protein_quants, proteins_);
      if (!inference_in_cxml)
      {
        ids.proteins.insert(ids.proteins.begin(), proteins_); // insert inference information as first protein identification
      }
      else
      {
        std::swap(ids.proteins[0], proteins_);
      }
    }

    // write mzTab file
    if (!mztab.empty())
    {
      // fill MzTab with meta data and quants annotated in identification data structure
      const bool report_unmapped(true);
      const bool report_unidentified_features(false);
      const bool report_subfeatures(false);
      MzTabFile().store(mztab,
        consensus,
        ids,
        !inference_in_cxml,
        report_unidentified_features,
        report_unmapped,
        report_subfeatures);
    }

    return ed;
  }

  /**
    @brief Writes the three QPX views of @p consensus

    @p ids are the identifications of @p consensus with the protein quantities annotated (see processConsensusXMLInput_()).

    @param[in] protein_quantified Whether the run quantified any protein; names the likely cause if the export is refused
    @throws Exception::UnableToCreateFile if the collection cannot be written in full. The QPX files written by this export are removed then; files that were in the directory before are kept.
  */
  void exportQPX_(const ConsensusMap& consensus, const MapPeptideIdentifications& ids, const ExperimentalDesign& ed,
                  const std::string& out_qpx, const bool protein_quantified)
  {
    OPENMS_LOG_INFO << "Exporting QPX Parquet files to: " << out_qpx << std::endl;

    // Validate the whole collection before the first write. Each view refuses input it
    // cannot represent, but only before its OWN file, so a refusal in the psm or pg view
    // would leave the earlier files behind as a partial collection.
    if (!QPXCollectionExport::requireExportable(consensus, ids, ed))
    {
      std::string reason = "the QPX collection cannot be written in full";
      if (!protein_quantified)
      {
        // without a quantified protein no protein group is left, which is what the check reports
        reason += "; note that no protein was quantified with the current settings";
      }
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, out_qpx, reason);
    }

    // Whatever the preflight cannot decide up front - a row-level refusal, an I/O error - is
    // undone here: the throws below unwind through this guard, which removes every file
    // already written unless the commit at the end is reached.
    QPXCollectionExport::Transaction qpx_collection(out_qpx);

    // Collected while the feature rows are built, then handed to the psm view so it can fill
    // psm.feature_id. One pass produces both directions, which is what keeps them reciprocal.
    QPXIdentity::FeatureLinks feature_links;

    // Feature-level export
    if (!ConsensusMapArrowExport::exportToParquet(consensus, ids, out_qpx + "/quantms.feature.parquet",
                                                  ParquetWriteConfig{}, &feature_links))
    {
      // Abort rather than log and continue: a partial QPX collection written with a zero
      // exit code looks like a successful export.
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          out_qpx, "failed to write the features Parquet file");
    }

    // PSM-level export: the identifications of the consensus features and the unassigned ones
    if (!QPXFile::exportToParquet(ids, out_qpx + "/quantms.psm.parquet", /*export_all_psms=*/false,
                                  ParquetWriteConfig{}, &feature_links))
    {
      // Abort rather than log and continue: a partial QPX collection written with a zero
      // exit code looks like a successful export.
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          out_qpx, "failed to write the PSM Parquet file");
    }

    // Protein group export
    // Pass the design that drove quantification: QPX 1.1 keys the pg view on the set of
    // files aggregated into one quantity, and the design defines each fraction-group/label
    // assay represented by the protein abundance arrays.
    if (!ProteinGroupArrowExport::exportToParquet(consensus, ids, ed, out_qpx + "/quantms.pg.parquet"))
    {
      // Abort rather than log and continue: a partial QPX collection written with a zero
      // exit code looks like a successful export.
      throw Exception::UnableToCreateFile(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
                                          out_qpx, "failed to write the protein groups Parquet file");
    }

    qpx_collection.commit(); // all three views written
  }

  ExitCodes main_(int, const char**) override
  {
    std::string in = getStringOption_("in");
    std::string out = getStringOption_("out");
    std::string peptide_out = getStringOption_("peptide_out");
    std::string mztab = getStringOption_("mztab");
    std::string design_file = getStringOption_("design");
    bool greedy_group_resolution = getStringOption_("greedy_group_resolution") == "true";

    std::string out_qpx = getOutputDirOption("out_qpx");

    if (out.empty() && peptide_out.empty() && out_qpx.empty())
    {
      throw Exception::RequiredParameterNotGiven(__FILE__, __LINE__,
                                                 OPENMS_PRETTY_FUNCTION,
                                                 "out/peptide_out/out_qpx");
    }

    std::string protein_groups = getStringOption_("protein_groups");
    if (!protein_groups.empty()) // read protein inference data
    {
      vector<ProteinIdentification> proteins;
      FileHandler().loadIdentifications(protein_groups, proteins, peptides_, {FileTypes::IDXML});
      if (proteins.empty() ||
          proteins[0].getIndistinguishableProteins().empty())
      {
        throw Exception::MissingInformation(
         __FILE__,
         __LINE__,
         OPENMS_PRETTY_FUNCTION,
         "No information on indistinguishable protein groups found in file '" + protein_groups + "'");
      }
      proteins_ = proteins[0]; // inference data is attached to first ID run
      if (greedy_group_resolution)
      {
        PeptideProteinResolution ppr{};
        ppr.buildGraph(proteins_, peptides_);
        ppr.resolveGraph(proteins_, peptides_);
      }
    }

    FileTypes::Type in_type = FileHandler::getType(in);

    PeptideAndProteinQuant quantifier;
    algo_params_ = quantifier.getParameters();
    Logger::LogStream nirvana; // avoid parameter update messages
    algo_params_.update(getParam_(), false, nirvana);
    quantifier.setParameters(algo_params_);

    // iBAQ works only with feature intensity values in consensusXML or featureXML files
    if (algo_params_.getValue("method") == "iBAQ" && StringUtils::hasSuffix(in, "idXML"))
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__,
                                        OPENMS_PRETTY_FUNCTION,
                                        "Invalid input: idXML for iBAQ, only consensusXML or featureXML are valid");
    }

    // iBAQ can only quantify proteins
    if (algo_params_.getValue("method") == "iBAQ" && !peptide_out.empty())
    {
      throw Exception::InvalidParameter(__FILE__, __LINE__,
                                        OPENMS_PRETTY_FUNCTION,
                                        "Invalid output: peptide_out can not be set when using iBAQ");
    }

    ExperimentalDesign ed;
    ConsensusMap consensus; // kept after processing: the QPX export reads it once the tables are written
    MapPeptideIdentifications ids; // the identifications of consensus as the QPX export writes them

    // Validate QPX export is only used with consensusXML
    if (!out_qpx.empty() && in_type != FileTypes::CONSENSUSXML)
    {
      if (out.empty() && peptide_out.empty())
      {
        throw Exception::InvalidParameter(__FILE__, __LINE__,
          OPENMS_PRETTY_FUNCTION,
          "QPX Parquet export (out_qpx) is only supported for consensusXML input, "
          "and no other output was requested. Please provide consensusXML input or "
          "specify 'out' or 'peptide_out'.");
      }
      OPENMS_LOG_WARN << "QPX Parquet export is only supported for consensusXML input. Skipping QPX export." << std::endl;
    }

    // Process input based on file type
    if (in_type == FileTypes::FEATUREXML)
    {
      ed = processFeatureXMLInput_(in, design_file, quantifier);
    }
    else if (in_type == FileTypes::IDXML)
    {
      ed = processIdXMLInput_(in, design_file, quantifier);
    }
    else // consensusXML
    {
      const bool annotate_proteins = !mztab.empty() || !out_qpx.empty();
      ed = processConsensusXMLInput_(in, design_file, mztab, annotate_proteins, quantifier, consensus, ids);
    }

    // output:
    std::string separator = getStringOption_("format:separator");
    std::string replacement = getStringOption_("format:replacement");
    std::string quoting = getStringOption_("format:quoting");
    if (separator.empty())
    {
      separator = "\t";
    }
    OpenMS::QuotingMethod quoting_method;
    if (quoting == "none")
    {
      quoting_method = OpenMS::QuotingMethod::NONE;
    }
    else if (quoting == "double")
    {
      quoting_method = OpenMS::QuotingMethod::DOUBLE;
    }
    else
    {
      quoting_method = OpenMS::QuotingMethod::ESCAPE;
    }
    if (!peptide_out.empty())
    {
      ofstream outstr(to_path(peptide_out));
      SVOutStream output(outstr, separator, replacement, quoting_method);
      writeComments_(output, ed, false);
      writePeptideTable_(output, quantifier.getPeptideResults(), ed);
      outstr.close();
    }
    if (!out.empty())
    {
      ofstream outstr(to_path(out));
      SVOutStream output(outstr, separator, replacement, quoting_method);
      writeComments_(output, ed);
      writeProteinTable_(output, quantifier.getProteinResults(), ed);
      outstr.close();
    }

    writeStatistics_(quantifier.getStatistics());

    // QPX comes last: the export refuses input that it cannot represent in full and ends the run
    // with an error. That must not keep the tables and the statistics above from being written.
    if (!out_qpx.empty() && in_type == FileTypes::CONSENSUSXML)
    {
      exportQPX_(consensus, ids, ed, out_qpx, quantifier.getStatistics().quant_proteins > 0);
    }

    return EXECUTION_OK;
  }

};


int main(int argc, const char** argv)
{
  TOPPProteinQuantifier t;
  return t.main(argc, argv);
}

/// @endcond
