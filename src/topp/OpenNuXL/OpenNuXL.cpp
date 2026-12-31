// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/KERNEL/StandardTypes.h>
#include <string_view>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/APPLICATIONS/TOPPExternalToolBase.h>
#include <OpenMS/DATASTRUCTURES/Param.h>
#include <OpenMS/KERNEL/MSSpectrum.h>
#include <OpenMS/METADATA/SpectrumSettings.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/IONMOBILITY/IMTypes.h>
#include <OpenMS/FORMAT/MzMLFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/IONMOBILITY/FAIMSHelper.h>
#include <OpenMS/METADATA/SpectrumMetaDataLookup.h>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/CHEMISTRY/ProteaseDigestion.h>
#include <OpenMS/DATASTRUCTURES/ListUtilsIO.h>
#include <OpenMS/ANALYSIS/ID/PeptideIndexing.h>
#include <OpenMS/ANALYSIS/ID/FalseDiscoveryRate.h>
#include <OpenMS/PROCESSING/CALIBRATION/PrecursorCorrection.h>
#include <OpenMS/ANALYSIS/XLMS/OPXLSpectrumProcessingAlgorithms.h>
#include <OpenMS/CHEMISTRY/DecoyGenerator.h>

#include <OpenMS/FEATUREFINDER/FeatureFinderIdentificationAlgorithm.h>

#include <OpenMS/ANALYSIS/ID/MorpheusScore.h>
#include <OpenMS/ANALYSIS/ID/HyperScore.h>

// tool-local parts of the OpenNuXL pipeline (see CMakeLists.txt in this folder)
#include "NuXLAnnotateAndLocate.h"
#include "NuXLAnnotatedHit.h"
#include "NuXLConstants.h"
#include "NuXLDeisotoper.h"
#include "NuXLFDR.h"
#include "NuXLFragmentAnnotationHelper.h"
#include "NuXLFragmentIonGenerator.h"
#include "NuXLIonLikelihood.h"
#include "NuXLIsobaricQuantification.h"
#include "NuXLLabelFreeQuantification.h"
#include "NuXLRescoring.h"

#include "NuXLMarkerIonExtractor.h"
#include "NuXLModificationsGenerator.h"
#include "NuXLParameterParsing.h"
#include "NuXLSearchIndex.h"
#include "NuXLPresets.h"
#include "NuXLReport.h"
#include "NuXLSiteLocalization.h"

#include <OpenMS/CHEMISTRY/ElementDB.h>
#include <OpenMS/CHEMISTRY/ResidueDB.h>
#include <OpenMS/CHEMISTRY/ModificationsDB.h>
#include <OpenMS/CHEMISTRY/ProteaseDB.h>
#include <OpenMS/CHEMISTRY/ResidueModification.h>
#include <OpenMS/CHEMISTRY/ModifiedPeptideGenerator.h>

// preprocessing and filtering
#include <OpenMS/PROCESSING/CALIBRATION/InternalCalibration.h>
#include <OpenMS/ANALYSIS/ID/SimpleSearchEngineAlgorithm.h>
#include <OpenMS/ANALYSIS/QUANTITATION/KDTreeFeatureMaps.h>
#include <OpenMS/ANALYSIS/ID/PrecursorPurity.h>
#include <OpenMS/PROCESSING/FILTERING/ThresholdMower.h>
#include <OpenMS/PROCESSING/FILTERING/NLargest.h>
#include <OpenMS/PROCESSING/FILTERING/WindowMower.h>
#include <OpenMS/PROCESSING/SCALING/Normalizer.h>
#include <OpenMS/PROCESSING/SCALING/SqrtScaler.h>

#include <OpenMS/COMPARISON/BinnedSpectralContrastAngle.h>
#include <OpenMS/METADATA/SpectrumLookup.h>

#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/COMPARISON/SpectrumAlignment.h>

#include <OpenMS/FORMAT/IdXMLFile.h>
#include <OpenMS/FORMAT/PercolatorInfile.h>
#include <OpenMS/ANALYSIS/ID/Percolator.h>
#include <OpenMS/ANALYSIS/ID/PercolatorFeatureSetHelper.h>
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/FORMAT/QPXDatasetExport.h>
#include <OpenMS/FORMAT/TextFile.h>

#include <OpenMS/MATH/MathFunctions.h>
#include <OpenMS/MATH/StatisticFunctions.h>
#include <OpenMS/SYSTEM/PathUtils.h>

#include <boost/regex.hpp>
#include <boost/math/distributions/binomial.hpp>
#include <boost/math/distributions/normal.hpp>
#include <boost/math/distributions/beta.hpp>

#include <OpenMS/FEATUREFINDER/FeatureFinderMultiplexAlgorithm.h>

#include <OpenMS/CONCEPT/VersionInfo.h>
#include <OpenMS/ML/SVM/SimpleSVM.h>

#include <OpenMS/ANALYSIS/ID/AScore.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/PROCESSING/ID/IDFilter.h>

#include <OpenMS/KERNEL/BinnedSpectrum.h>
#include <OpenMS/SYSTEM/File.h>


#include <map>
#include <unordered_set>
#include <algorithm>
#include <iterator>
#include <cmath>

#ifdef _OPENMP
#include <omp.h>
#define NUMBER_OF_THREADS (omp_get_num_threads())
#else
#define NUMBER_OF_THREADS (1)
#endif

//#define DEBUG_OpenNuXL 1
//#define FILTER_BAD_SCORES_ID_TAGS filter out some good hits
#define CALCULATE_LONGEST_TAG
#define CONSIDER_AA_LOSSES 1

using namespace OpenMS;
using namespace OpenMS::Internal;
using namespace std;

struct NuXLLinearRescore
{
  /* @brief create a single main score using best and worst hits from peptides and XLs (without considering target/decoy information to prevent overfitting)
     This effectively scales the score to the range [0,1] and allows to use the same score for both peptides and XLs without leaking target/decoy information.
  */
  static void apply(PeptideIdentificationList& peptide_ids)
  {
    StringList feature_set; // additional scores considered for score calibration
    
    /*
      feature_set
       << "missed_cleavages"
       << "isotope_error"
       << "NuXL:modds"
       << "NuXL:pl_modds"
       << "NuXL:mass_error_p"
       << "NuXL:tag_XLed"
       << "NuXL:tag_unshifted"
       << "NuXL:tag_shifted"
       << "NuXL:isXL"
       << "NuXL:total_MIC"
       << "-ln(poisson)"
       << "nr_candidates";
    */

    // TODO: try to we make the size of the feature set dependend on the number of samples according to https://academic.oup.com/bioinformatics/article/21/8/1509/249540

    feature_set
       << "NuXL:modds"
       << "NuXL:pl_modds"
       << "NuXL:isXL"
       << "NuXL:mass_error_p"
       << "NuXL:tag_XLed"
       << "NuXL:tag_unshifted"
       << "NuXL:tag_shifted"       
       << "missed_cleavages"
       << "NuXL:ladder_score"
       << "variable_modifications"; // TODO: eval
       //<< "nr_candidates";

    ///////////////////////////////////////// SVM score recalibration
    // find size of minority class and create map with highest score at the top/beginning
    map<double, size_t, std::greater<double>> pep;
    map<double, size_t, std::greater<double>> XL;

    // ignore target/decoy information to prevent overfitting
    // build map from cross-link scores and peptide scores to the PeptideIdentification index
    for (size_t index = 0; index != peptide_ids.size(); ++index)
    {
      if (peptide_ids[index].getHits().empty()) continue;
      const PeptideHit& ph = peptide_ids[index].getHits()[0]; // get best match to current spectrum
      bool is_XL = !(static_cast<int>(ph.getMetaValue("NuXL:isXL")) == 0);
      double score = ph.getScore();
      if (is_XL) 
      {
        XL[score] = index; 
      }
      else 
      {
        pep[score] = index; 
      }
    }

    size_t minority_class = std::min({pep.size(), XL.size()});
    cout << "Peptide (target+decoy)\t XL (target+decoy):" << endl;
    cout << pep.size() << "\t" << XL.size() << endl; 

    if (minority_class > 500) minority_class = 500;

    // We don't want to use target/decoy information for training the SVM. We roughly approximate true/false by using the top and bottom of the scores
    map<double, size_t> pep_top(pep.begin(), std::next(pep.begin(), minority_class/2));
    map<double, size_t> pep_bottom(pep.rbegin(), std::next(pep.rbegin(), minority_class/2));
    map<double, size_t> XL_top(XL.begin(), std::next(XL.begin(), minority_class/2));
    map<double, size_t> XL_bottom(XL.rbegin(), std::next(XL.rbegin(), minority_class/2));

    unordered_set<size_t> top_indices, bottom_indices;
    for (auto & p : pep_top) top_indices.insert(p.second);
    for (auto & p : pep_bottom) bottom_indices.insert(p.second);
    for (auto & p : XL_top) top_indices.insert(p.second);
    for (auto & p : XL_bottom) bottom_indices.insert(p.second);

    pep.clear();
    XL.clear();

    if (minority_class > 10)
    {
      SimpleSVM::PredictorMap predictors;
      map<Size, double> labels;

      // copy all scores in predictors ("score" + all from feature_set). 
      // Only add labels for top hits (rank = 0)
      size_t current_row(0);
      for (size_t index = 0; index != peptide_ids.size(); ++index)
      {
          const vector<PeptideHit>& phits = peptide_ids[index].getHits();
          for (size_t psm_rank = 0; psm_rank != phits.size(); ++psm_rank, ++current_row)
          {
            const PeptideHit& ph = phits[psm_rank];
            predictors["score"].push_back(ph.getScore());
            predictors["length"].push_back(ph.getSequence().size());
            //predictors["charge"].push_back(ph.getCharge()); // did not improve training
            for (auto & f : feature_set)
            {
              double value = ph.getMetaValue(f);
              predictors[f].push_back(value);
            }
            // only add label for training data (rank = 0 and previously selected for training)
            if (psm_rank == 0 && top_indices.contains(index))
            {
              labels[current_row] = 1.0;
            }
            else if (psm_rank == 0 && bottom_indices.contains(index))
            {
              labels[current_row] = 0.0;
            }
          }
      }

      SimpleSVM svm;
      Param svm_param = svm.getParameters();        
      svm_param.setValue("kernel", "linear");
      svm_param.setValue("log2_C", ListUtils::create<double>("-5,-1,1,5,7,11,15"));
      svm_param.setValue("log2_p", ListUtils::create<double>("-15,-9,-6,-3.32192809489,0,3.32192809489,6,9,15"));

      svm.setParameters(svm_param);
      svm.setup(predictors, labels);
      vector<SimpleSVM::Prediction> predictions;
      OPENMS_LOG_INFO << "Predicting class probabilities:" << endl;
      svm.predict(predictions);
      std::map<std::string, double> feature_weights;
      svm.getFeatureWeights(feature_weights);

      OPENMS_LOG_DEBUG << "Feature weights:" << endl;
      for (const auto& m : feature_weights)
      {
        OPENMS_LOG_DEBUG << "w: " << m.first << "\t" << m.second << endl;
      }

      OPENMS_LOG_DEBUG << "Feature scaling:" << endl;
      auto feature_scaling = svm.getScaling();
      for (const auto& m : feature_scaling)
      {
        OPENMS_LOG_DEBUG << m.first << "\t" << m.second.first << "\t" << m.second.second << endl;
      }

      size_t psm_index(0);
      for (size_t index = 0; index != peptide_ids.size(); ++index)
      {
          vector<PeptideHit>& phits = peptide_ids[index].getHits();
          for (size_t psm_rank = 0; psm_rank != phits.size(); ++psm_rank, ++psm_index)
          {
            PeptideHit& ph = phits[psm_rank];
            ph.setScore(predictions[psm_index].probabilities[1]); // set probability of being a true hit as score
          }
      }
    }
    else
    {
      OPENMS_LOG_INFO << "Not enough data for SVM training." << std::endl;
    }
  }

  #ifdef SVM_TD_RESCORE
  void calculateDiscriminantScoreWithTDInfo()
  {
      ///////////////////////////////////////// SVM score recalibration
      // find size of minority class
      map<double, size_t> pep_t;
      map<double, size_t> pep_d;
      map<double, size_t> XL_t;
      map<double, size_t> XL_d;

      // map scores to index (sorted)
      for (size_t index = 0; index != peptide_ids.size(); ++index)
      {
         if (peptide_ids[index].getHits().empty()) continue;
         const PeptideHit& ph = peptide_ids[index].getHits()[0]; // get best match to current spectrum
         bool is_target = !ph.isDecoy();
         bool is_XL = !(static_cast<int>(ph.getMetaValue("NuXL:isXL")) == 0);
         double score = ph.getScore();
         if (is_target)
         {
           if (is_XL) 
           {
             XL_t[score] = index; 
           }
           else 
           {
             pep_t[score] = index; 
           }
         }
         else
         {
           if (is_XL) 
           {
             XL_d[score] = index; 
           }
           else 
           {
             pep_d[score] = index; 
           }
         }
      }
      size_t minority_class = std::min({pep_t.size(), pep_d.size(), XL_t.size(), XL_d.size()});
      cout << "Peptide (target/decoy)\t XL (target/decoy):" << endl;
      cout << pep_t.size() << "\t" << pep_d.size() << "\t" << XL_t.size() << "\t" << XL_d.size() << endl; 

      if (minority_class > 250) minority_class = 250;

      // keep only top elements (=highest scoring hits) for all classes
      pep_t.erase(pep_t.begin(), next(pep_t.begin(), pep_t.size() - minority_class));
      pep_d.erase(pep_d.begin(), next(pep_d.begin(), pep_d.size() - minority_class));
      XL_t.erase(XL_t.begin(), next(XL_t.begin(), XL_t.size() - minority_class));
      XL_d.erase(XL_d.begin(), next(XL_d.begin(), XL_d.size() - minority_class));

      // training indices = index of peptide id that correspond to top scoring hits (of the 4 classes)
      set<size_t> training_indices;
      for (auto & l : {pep_t, pep_d, XL_t, XL_d})
      {
        for (auto & i : l) training_indices.insert(i.second);
      }

      if (minority_class > 100)
      {
        SimpleSVM::PredictorMap predictors;
        map<Size, Int> labels;

        // copy all scores in predictors ("score" + all from feature_set). 
        // Only add labels for balanced training set
        size_t current_row(0);
        for (size_t index = 0; index != peptide_ids.size(); ++index)
        {
           const vector<PeptideHit>& phits = peptide_ids[index].getHits();
           for (size_t psm_rank = 0; psm_rank != phits.size(); ++psm_rank)
           {
             const PeptideHit& ph = phits[psm_rank];
             bool is_target = !ph.isDecoy();
             double score = ph.getScore();
             // predictors["score"].push_back(score);
             predictors["length"].push_back(ph.getSequence().size());
             for (auto & f : feature_set_)
             {
               double value = ph.getMetaValue(f);
               predictors[f].push_back(value);
             }
             // only add label for training data (rank = 0 and previously selected for training)
             if (psm_rank == 0 && training_indices.contains(index))
             {
               labels[current_row] = is_target;
             }
             ++current_row;
           }
        }
  
        SimpleSVM svm;
        Param svm_param = svm.getParameters();        
        svm_param.setValue("kernel", "linear");
//        svm_param.setValue("kernel", "RBF");
//        svm_param.setValue("log2_C", ListUtils::create<double>("0"));
//        svm_param.setValue("log2_gamma", ListUtils::create<double>("1"));
        svm.setParameters(svm_param);
        svm.setup(predictors, labels);
        vector<SimpleSVM::Prediction> predictions;
        cout << "Predicting class probabilities:" << endl;
        svm.predict(predictions);
        std::map<std::string, double> feature_weights;
        svm.getFeatureWeights(feature_weights);
 /*
        cout << "Feature weights:" << endl;
        for (const auto& m : feature_weights)
        {
          cout << m.first << "\t" << m.second << endl;
        }
        cout << "Feature scaling:" << endl;
        auto feature_scaling = svm.getScaling();
        for (const auto& m : feature_scaling)
        {
          cout << m.first << "\t" << m.second.first << "\t" << m.second.second << endl;
        }
*/
        size_t psm_index(0);
        for (size_t index = 0; index != peptide_ids.size(); ++index)
        {
           vector<PeptideHit>& phits = peptide_ids[index].getHits();
           for (size_t psm_rank = 0; psm_rank != phits.size(); ++psm_rank, ++psm_index)
           {
             PeptideHit& ph = phits[psm_rank];
             ph.setScore(predictions[psm_index].probabilities[1]); // set probability of being a target as score
           }
          peptide_ids[index].sort();    
        }
        // IdXMLFile().store(out_idxml + "_svm.idXML", protein_ids, peptide_ids);
      }

  }
  #endif

};

struct NuXLRTPrediction
{
  SimpleSVM svm;

  std::string nucleotides = "CATGUXS";
  std::string amino_acids = "ACDEFGHIKLMNPQRSTVWYkmsty"; // all AA + modified MSTY

  map<char, double> encodeAAHist_(const AASequence& aa_seq)
  {
    map<char, double> v;
    for (auto& c : aa_seq) 
    {
      char code = c.getOneLetterCode()[0];
      if (c.isModified()) code = tolower(code); // mark modified in lower case
      v[code] += 1.0;
    }

    return v;
  }

  map<char, double> encodeNAHist_(const std::string& seq)
  {
    map<char, double> v;
    for (auto& c : seq) 
    {
      if (c == '+' || c == '-') break; // e.g.: "UUA-H2O" we are only interested in UUA
      v[c] += 1.0;
    }
    return v;
  }

  std::tuple<SimpleSVM::PredictorMap, map<size_t, double>> buildPredictorsAndResponseFromIdentifiedFeatures_(const FeatureMap& features)
  {
    std::cout << "Feature encoding..." << std::endl; 
    SimpleSVM::PredictorMap x;
    map<size_t, double> y; 

    // encode identification for SVR (mainly AA hist. and length)
    size_t index{};
    for (const auto& f : features)
    {
      const auto ids = f.getLinkedIdentifications(features.getIdentificationData());
      if (ids.empty()) continue;

      if (ids[0].matches.empty()) continue;

      const AASequence sequence = AASequence::fromString(ids[0].matches[0]->representation);
      const std::string& seq = sequence.toUnmodifiedString();

      auto encoded_aas = encodeAAHist_(sequence);
      for (const auto& c : amino_acids)
      {
        if (auto it = encoded_aas.find(c); it != encoded_aas.end())
        {
          x[StringUtils::toStr(c)].push_back(it->second);
          x["freq_" + StringUtils::toStr(c)].push_back(it->second / seq.size());
        }
        else
        {
          x[StringUtils::toStr(c)].push_back(0.0);
          x["freq_" + StringUtils::toStr(c)].push_back(0.0);
        }
      }

      // term AAs        
      for (const auto& c : amino_acids)
      {
        if (c == seq[0])
        {
          x["Nterm_" + StringUtils::toStr(c)].push_back(1.0);
        }
        else
        {
          x["Nterm_" + StringUtils::toStr(c)].push_back(0.0);
        }
      }

      for (const auto& c : {'R', 'K'})
      {
        if (c == seq[seq.size() - 1])
        {
          x["Cterm_" + StringUtils::toStr(c)].push_back(1.0);
        }
        else
        {
          x["Cterm_" + StringUtils::toStr(c)].push_back(0.0);
        }
      }


      x["AA_length"].push_back(seq.size() / 100.0); // length feature
      x["charge"].push_back(f.getCharge());
      x["mass"].push_back(f.getCharge() * f.getMZ()); // approx mass

      // nucleotide histogram      
      auto nas = StringUtils::toStr(ids[0].matches[0]->getMetaValue("NuXL:NA",std::string("")));
      auto encoded_nas = encodeNAHist_(nas);
      for (const auto& c : nucleotides)
      {
        if (auto it = encoded_nas.find(c); it != encoded_nas.end())
        {
          x["NA:"+StringUtils::toStr(c)].push_back(it->second);
        }
        else
        {
          x["NA:"+StringUtils::toStr(c)].push_back(0.0);
        }
      }
        
      const double RT = f.getRT();
      y[index++] = RT;
    }

    std::cout << "Feature vector: ";
    for (auto f : x) cout << f.first << " (non-zero: " << std::count_if(f.second.begin(), f.second.end(), [](double v) { return v != 0.0; }) << ")" << std::endl;

    std::cout << "done..." << std::endl; 
    return make_tuple(x,y);
  }

  std::tuple<SimpleSVM::PredictorMap, map<size_t, double>> buildPredictorsAndResponse_(const PeptideIdentificationList& peptides, bool all_hits)
  {
    std::cout << "Feature encoding..." << std::endl; 
    SimpleSVM::PredictorMap x;
    map<size_t, double> y; 

    // encode identification for SVR (mainly AA hist. and length)
    size_t index{};
    for (const auto& pid : peptides)
    {
      const auto& phits = pid.getHits();

      for (const auto& ph : phits)
      {
        const std::string& seq = ph.getSequence().toUnmodifiedString();
        auto encoded_aas = encodeAAHist_(ph.getSequence());
        for (const auto& c : amino_acids)
        {
          if (auto it = encoded_aas.find(c); it != encoded_aas.end())
          {
            x[StringUtils::toStr(c)].push_back(it->second);
            x["freq_" + StringUtils::toStr(c)].push_back(it->second / seq.size());
          }
          else
          {
            x[StringUtils::toStr(c)].push_back(0.0);
            x["freq_" + StringUtils::toStr(c)].push_back(0.0);
          }
        }

        // term AAs        
        for (const auto& c : amino_acids)
        {
          if (c == seq[0])
          {
            x["Nterm_" + StringUtils::toStr(c)].push_back(1.0);
          }
          else
          {
            x["Nterm_" + StringUtils::toStr(c)].push_back(0.0);
          }
        }

        for (const auto& c : {'R', 'K'})
        {
        if (c == seq[seq.size() - 1])
        {
          x["Cterm_" + StringUtils::toStr(c)].push_back(1.0);
        }
        else
        {
          x["Cterm_" + StringUtils::toStr(c)].push_back(0.0);
          }
        }

        x["AA_length"].push_back(seq.size() / 100.0); // length feature
        x["charge"].push_back(ph.getCharge());
        x["mass"].push_back(ph.getCharge() * pid.getMZ()); // approx mass

        // nucleotide histogram      
        auto nas = StringUtils::toStr(ph.getMetaValue("NuXL:NA",std::string("")));
        auto encoded_nas = encodeNAHist_(nas);
        for (const auto& c : nucleotides)
        {
          if (auto it = encoded_nas.find(c); it != encoded_nas.end())
          {
            x["NA:"+StringUtils::toStr(c)].push_back(it->second);
          }
          else
          {
            x["NA:"+StringUtils::toStr(c)].push_back(0.0);
          }
        }

        const double RT = pid.getRT();
        y[index++] = RT;

        if (!all_hits) break;
      }
    }

    std::cout << "Feature vector: ";
    for (auto f : x) cout << f.first << " (non-zero: " << std::count_if(f.second.begin(), f.second.end(), [](double v) { return v != 0.0; }) << ")" << std::endl;

    std::cout << "done..." << std::endl; 
    return make_tuple(x,y);
  }

  // spectra centroided MS1 (MS2 optional), IDs need to be filtered to contain only high confidend ones
  void train(const std::string& spectra_filename, 
    PeptideIdentificationList peptides, 
    const vector<ProteinIdentification>& proteins)
  {
    // detect features for accurate (elution profile apex) retention times
    FeatureFinderIdentificationAlgorithm ffid_algo;
    FileHandler fh; // the input of OpenNuXL: mzML, Thermo .raw, Bruker timsTOF .d or mzPeak
    fh.getOptions().addMSLevel(1);
    fh.loadExperiment(spectra_filename, ffid_algo.getMSData(), {FileTypes::MZML, FileTypes::RAW, FileTypes::BRUKER_TDF, FileTypes::MZPEAK});
    FeatureMap features;
    ffid_algo.run(peptides, proteins, features, FeatureMap(), spectra_filename);
    
    auto [x, y] = buildPredictorsAndResponseFromIdentifiedFeatures_(features);

    auto param = svm.getParameters();
    param.setValue("kernel", "RBF");
    //param.setValue("kernel", "linear");
    svm.setParameters(param);

    svm.setup(x, y, false); // set up regression and train
  }

  void annotatePredictions_(const vector<SimpleSVM::Prediction>& preds, PeptideIdentificationList& peptides, bool all_hits)
  {   
    size_t i{};
    for (auto& pid : peptides)
    {
      auto& phits = pid.getHits();
      for (auto& ph : phits)
      {
        double err = preds[i].outcome - pid.getRT();
        ph.setMetaValue("RT_error", err);
        ph.setMetaValue("RT_predict", preds[i].outcome);
        // std::cout << preds[i].label << " " << pid.getRT() << " " << err << std::endl;
        ++i; 
        if (!all_hits) break;
      }
   } 
  }

  // annotates the RT error on all data
  void predict(PeptideIdentificationList& peptides)
  {
    std::cout << "Predicting..." << std::endl; 
    const bool all_hits{true};
    auto [x, y] = buildPredictorsAndResponse_(peptides, all_hits); // also predict for second or worse
    vector<SimpleSVM::Prediction> predictions;
    svm.predict(x, predictions);     
    annotatePredictions_(predictions, peptides, all_hits);
  }

};



// stores which residues (known to give rise to immonium ions) are in the sequence
struct ImmoniumIonsInPeptide
{
  explicit ImmoniumIonsInPeptide(const std::string& s)
  {
    for (const char & c : s)
    {
      switch (c)
      {
        case 'Y': Y = true; break;
        case 'W': W = true; break;
        case 'F': F = true; break;
        case 'H': H = true; break;
        case 'C': C = true; break;
        case 'P': P = true; break;
        case 'I':
        case 'L': L = true; break;
        case 'K': K = true; break;
        case 'M': M = true; break;
        case 'Q': Q = true; break;
        case 'E': E = true; break;
        default: break;
      }   
    } 
  }

  bool Y = false;
  bool W = false;
  bool F = false;
  bool H = false;
  bool C = false;
  bool P = false;
  bool L = false;
  bool K = false;
  bool M = false;
  bool Q = false;
  bool E = false;
}; 


//-------------------------------------------------------------
// Doxygen docu
//-------------------------------------------------------------

/**
    @page TOPP_OpenNuXL OpenNuXL 

    @brief Annotate NA to peptide crosslinks in MS/MS spectra.

    1. Input files (-in): centroided mzML, Thermo .raw, Bruker timsTOF .d (DDA-PASEF) or mzPeak
       - Thermo .raw is read natively (with Thermo's peak picking, so profile scans are centroided) if OpenMS was built
         with Thermo RAW support (WITH_THERMO_RAW); no mzML conversion is written next to it. Otherwise it is converted with
         ThermoRawFileParser (-ThermoRaw_executable, -NET_executable) into '\<input\>.raw.mzML' next to it, which is reused
         by later runs.
       - Bruker timsTOF .d directories (and .d.zip archives) need OpenMS built with OpenTIMS support (WITH_OPENTIMS),
         mzPeak needs mzPeak support (WITH_MZPEAK). Of DDA-PASEF data, the MS2 spectra (one per precursor) are centroided
         and carry the ion mobility (1/K0) of their precursor, which OpenNuXL converts to CCS and adds to the Percolator
         features ('IM'). Precursors the instrument assigned no charge to (charge 0) are not searched. The precursor
         purity (and the removal of co-isolated precursor peaks it enables) is not computed for .d input, as its MS1
         frames are not collapsed over ion mobility; the 'precursor_purity' feature is then left out.
       - Every run writes '\<input\>.ambiguous_masses.csv' next to the input (all formats).
       - With the filter 'pcrecalibration', the recalibrated spectra are written as mzML next to the input
         ('\<input without extension\>_pc.mzML', e.g. 'run_pc.mzML' for 'run.d' or a natively read 'run.raw'; for a
         .raw converted with ThermoRawFileParser 'run.raw_pc.mzML', as before) and read from there.
    2. Data preprocessing:
       - (optional, precursor_correction) precursor mass correction
       - (optional, autotune) step determines precursor and fragment mass accuracy
         - performs a peptide database search for non-XL peptides
         - tries to improve results using Percolator
         - based on the best identifications (1% FDR)
             - (optional, IDFilter) spectra are marked to be generated by a confident non-XLed peptide
             - new fragment mass tolerance = 4.0 * 68th percentile of median absolute fragment error (identipy)
             - (optional, pcrecalibration) correct global fragment error by subtracting the median

    2. Configuring XL search
        - user configuration
        - presets for different protocols (UV, DEB, NM, etc.)
    3. Generation of Precursor/MS1 adduct to nucleotides to fragment adduct rules
    4. Fragment spectra preprocessing
       - Remove zero intensities
       - Remove isotopic peaks and determine charge (unknown charge set to z=1)
       - Remove interfering peaks from cofragmentation
       - Scale intensity by taking the root to reduce impact of high-intensity peaks
       - Normalize max intensity of a spectrum to 1.0
       - Keep 20 highest-intensity peaks in 100 m/z windows
       - Keep max. 400 peaks per spectrum
         to highly charged fragments in the low m/z region
       - Calculate and store TIC of filtered spectrum
    5. Experimental feature precalculation from spectra
       - Precalculate nucleotide tags
       - Calculate intensity ranks
       - Calculate amino acid tags
    6. Generate decoy sequences
       - Uses maximum number of attempts to shuffle in order to minimize sequence similarity
       - Sequence similarity target vs. decoy is calculated by overlap prefix with prefix
         and prefix to suffix (e.g, reversing is also discouraged if possible)
    7. Search:
       For all proteins:
       - Diggest current protein
       - For all peptides of current digest
         - Skip peptide if already searched
         - Determine potential immonium ions of peptide
         - Apply fixed modification(s) to peptide
         - Apply variable modifications(s) to peptide to get modification peptidoforms
         - For all modified peptide sequences (of current peptide)
           -
           - For peptides with methionine try to also score plain precursors - CH4S (NM and DEB related methionie cross-link)

    @note Score recalibration: Percolator rescores the PSMs (given decoys and about 1000 PSMs or more) and writes the
    model weights next to the output. By default ('-percolator_backend builtin') OpenNuXL rescores them itself with the
    Percolator built into OpenMS, with the options it gave PercolatorAdapter's in-process backend before, so neither
    PercolatorAdapter nor the percolator executable is needed. '-percolator_backend executable' runs the
    percolator executable (-percolator_executable) through PercolatorAdapter (beside OpenNuXL, else on the PATH)
    instead; '-percolator_backend none' disables score recalibration.

    @note Isobaric quantification (-isobaric:type): with a TMT or iTRAQ method, OpenNuXL reads the reporter ion
    intensities of each MS2 spectrum (of its MS3 spectrum for SPS-MS3 data) from the input peaks, before any spectrum
    preprocessing (with 'pcrecalibration' from the original, not the recalibrated peaks), and annotates them to all hits
    of the spectrum as 'isobaric_intensity_\<channel\>' (isotope corrected unless '-isobaric:isotope_correction false'),
    with the precursor purity as 'isobaric_purity' (not for Bruker timsTOF .d input) and, for SPS-MS3 data, the native
    ID of the MS3 spectrum as 'isobaric_quant_spectrum'. The filtered outputs and the reports carry these values. Spectra
    that could not be quantified (no MS3 spectrum for SPS-MS3 data, or a scan window that does not reach all reporter
    ions) get none of them, which differs from an intensity of zero. The intensities are not normalized: that is left to
    the downstream analysis. Intensities below '-isobaric:min_reporter_intensity' (default: 0) are set to zero. The identification still
    needs the labels as fixed or variable modifications (see '-isobaric:type').

    @note QPX mz view (-out_qpx): with '-out_qpx DIR' OpenNuXL writes, once all its other outputs are written, the QPX
    mz view of the MS2 spectra of the PSMs of -out to 'DIR/runs/BASENAME.mz.parquet', so that a viewer can show the
    spectrum of each PSM without the input. BASENAME is the name of -in without its folder and extension, as ProSE
    derives it ('run' for 'run.mzML', 'run.raw' or 'run.mzpeak', and for a Bruker 'run.d' folder 'run'). Only the mz
    view is written: no psm, pg, run or other QPX views. An earlier 'BASENAME.mz.parquet' in 'DIR/runs/' is replaced
    (removed before the spectra are read, so that a failure leaves none behind). Without -out_qpx nothing of this is
    done and all outputs are unchanged.
    - Rows: one per spectrum of the PeptideIdentifications with hits of -out (targets and decoys, all hit ranks
      written), so that every PSM of -out and of the files derived from it (the FDR-filtered '_XLs'/'_peptides' idXMLs,
      Percolator's) has its spectrum; in the order of the first PSM of each spectrum. A PSM's spectrum is the row whose
      'id' (the key of the view) is its native ID (spectrum_reference). The columns, in this order, are those of the QPX
      mz view (QPXDatasetExport::mzView()): 'id' (the native ID), 'run_file_name' (BASENAME), 'scan', 'ms_level',
      'centroid', 'scan_start_time' (minutes), 'inverse_ion_mobility', 'ion_injection_time', 'total_ion_current' (of
      all its peaks), 'precursors', 'mz', 'intensity', 'cv_params'.
    - Peaks: the MS2 spectra as the input file has them (read again after the search; not OpenNuXL's preprocessed
      peaks), filtered: the '-qpx_peak_top' most intense peaks of each '-qpx_peak_window' Th window (jumping windows:
      each starts at its first peak; the last one too keeps '-qpx_peak_top' peaks) and the peaks of the fragment
      annotations of all hits of each spectrum ('-qpx_peak_top 0' keeps all peaks). OpenNuXL's deisotoping removes the
      isotope peaks but keeps every fragment's monoisotopic peak at its observed m/z (it does not move fragments of
      higher charge to their 1+ m/z), and the fragment annotations are at the m/z of these peaks, so each annotated
      fragment keeps the peak nearest to its m/z (within 0.01 Th). With the filter 'pcrecalibration', the search
      annotated fragment m/z corrected by the global fragment mass error; the annotations are moved back to the m/z of
      the input for the peak filter.
    - The file: zstd, 256 rows per row group (a viewer decodes the row group of one spectrum), the footer keys of the
      QPX views and 'nuxl_peak_window', 'nuxl_peak_top', 'nuxl_peak_annotated' (kept) that record the peak filter.
    - Log lines: "-out_qpx: reading spectra" before the spectra are read again, "-out_qpx: writing PATH" before the file
      is written, and "-out_qpx: wrote PATH (N spectra, K of M peaks)" after it.
    - Failure: if the input cannot be read again or the view cannot be built or written, OpenNuXL warns (a line that
      starts with "-out_qpx:" and says why), leaves no mz view behind and still exits successfully with all its other
      outputs.

    @note Isobaric quantification (-isobaric:type): besides the reporter ion intensities ('isobaric_intensity_<channel>'),
    the PSMs of a spectrum whose quantification spectrum carries the noise sampled by the instrument get the
    signal-to-noise ratio of each reporter ion ('isobaric_sn_<channel>', isotope corrected like the intensities; see
    IsobaricSpectrumQuantifier for its definition and 'isobaric:sn_subtract_baseline'). Thermo Orbitrap spectra have it:
    a Thermo .raw input is read with its noise arrays (natively, or converted by ThermoRawFileParser with '-N'; a
    '\<input\>.raw.mzML' converted by an earlier run without them is reused as it is, so delete it to get the S/N), and an
    mzML input has them if it was converted with ThermoRawFileParser '-N' or FileConverter '-RawToMzML:include_noise'.
    Spectra without usable noise data get no 'isobaric_sn_<channel>' (never an S/N of zero); the log says how many and why.

    @note Label-free quantification (-lfq:enabled true): OpenNuXL quantifies the precursor ions of the identified
    spectra (top hits, targets only) in the MS1 spectra of the input with FeatureFinderIdentification, without a
    separate feature detection run. A precursor ion is the peptide with its modifications, its nucleic acid adduct and
    its charge: the adduct becomes a modification of the sequence (named by its sum formula, so that adducts of the same
    composition, e.g. U-H2O and C-NH3, are one precursor), and hits that differ only in where they localize the
    cross-link are one precursor. The hits of each identification mapped to its precursor's feature are annotated with the
    feature's intensity ('lfq_intensity'), the precursor ('lfq_precursor') and the feature's number in the run
    ('lfq_feature'; hits with the same number share one measured intensity, so count it once in a summary). The idXML
    outputs and the TSV reports carry these values, also after score recalibration: only the hits of the quantified
    precursor carry them, so a hit of another precursor that the rescoring ranks first has none. With FAIMS data, each
    precursor is quantified in the compensation voltage group of its spectrum. A precursor that cannot be modelled
    (e.g. no place left for its adduct, as both termini and every residue are modified) is not quantified, with a
    warning. The MS1 spectra are read from the input as searched (for a .raw file converted with
    ThermoRawFileParser, from its mzML). Bruker timsTOF (.d) input is not quantified (a warning is written). The
    intensities are neither normalized nor summarized over runs, and identifications are not transferred between runs
    (no match between runs): that is left to the downstream analysis.


    <B>The command line parameters of this tool are:</B>
    @verbinclude TOPP_OpenNuXL.cli
    <B>INI file documentation of this tool:</B>
    @htmlinclude TOPP_OpenNuXL.html
 */

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class OpenNuXL :
  public TOPPExternalToolBase
{
  bool fast_scoring_ = true; // fast or all fragment adduct scoring mode
  set<char> can_xl_; ///< nucleotides that can form cross-links
  set<char> standalone_; ///< nucleotides that only form adducts on their own (e.g., a cross-linker without nucleotide)
  bool nhs_localization_ = false; ///< localize cross-links by the NHS-ester chemistry (NuXL:localization NHS)
  NuXLSiteLocalization::ProteinTermini protein_termini_; ///< protein-terminal peptides of the digest (targets and decoys) for NHS localization
  bool loss_aware_localization_ = false; ///< localize cross-links by the loss-aware consistency of the fragment ions (NuXL:localization loss_aware)
  std::string enzyme_cleavage_residues_; ///< loss-aware localization: residues the enzyme cleaves after; such a C-terminal residue can't carry the cross-link unless the peptide ends a protein
  bool enzyme_cleaves_after_lysine_ = false; ///< NHS localization: a C-terminal lysine of a peptide that doesn't end a protein can't carry the cross-link
  Size named_adduct_count_ = 0; ///< localized cross-links written as a named modification
  Size mass_delta_adduct_count_ = 0; ///< localized cross-links written as an anonymous mass delta

public:
  OpenNuXL() :
    TOPPExternalToolBase("OpenNuXL", "Annotate RNA/DNA-peptide cross-links in MS/MS spectra.")
  {
  }

  static constexpr double MIN_HYPERSCORE = 0.1; // hit's with lower score than this will be neglected (usually 1 or 0 matches)
  static constexpr double MIN_TOTAL_LOSS_IONS = 1; // minimum number of matches to unshifted ions
  static constexpr double MIN_SHIFTED_IONS = 1; // minimum number of matches to shifted ions (applies to XLs only)

protected:
  /// percolator feature set
  StringList feature_set_;

  /// How Percolator recalibrates the scores (option @p percolator_backend), see recalibration_()
  enum class Recalibration_
  {
    NONE,      ///< not at all
    BUILTIN,   ///< in this process, with the Percolator built into OpenMS (rescoreInProcess_())
    EXECUTABLE ///< the percolator executable, run by PercolatorAdapter
  };

  /**
    @brief The Percolator backend for score recalibration (option @p percolator_backend).

    'builtin' (the default) rescores in this process with the Percolator built into OpenMS, which needs no
    installation. 'executable' runs the percolator executable (option @p percolator_executable) through
    PercolatorAdapter; if it isn't found, the built-in Percolator rescores instead. Both write the model weights in
    the same format.

    @param[out] executable With EXECUTABLE: the percolator executable, as found
    @return NONE if score recalibration is disabled ('none', or an empty @p percolator_executable)
  */
  Recalibration_ recalibration_(std::string& executable) const
  {
    const std::string backend = getStringOption_("percolator_backend");
    executable = getStringOption_("percolator_executable");
    // an empty executable disabled score recalibration before there was a choice of backend
    if (backend == "none" || executable.empty()) { return Recalibration_::NONE; }
    if (backend == "executable")
    {
      if (findExecutable_(executable)) { return Recalibration_::EXECUTABLE; }
      OPENMS_LOG_WARN << "Percolator executable '" << executable
                      << "' not found: rescoring with the Percolator built into OpenMS." << endl;
    }
    return Recalibration_::BUILTIN;
  }

  /// The PercolatorAdapter parameters of the percolator executable @p executable: the executable, the model weights
  /// (@p weights_out) and the threads of this tool
  std::vector<std::string> percolatorExecutableParams_(const std::string& executable, const std::string& weights_out) const
  {
    return {"-use_subprocess", "true", "-percolator_executable", executable,
            "-weights", weights_out, "-threads", std::to_string(getIntOption_("threads"))};
  }

  /**
    @brief Rescores PSMs in this process with the Percolator built into OpenMS ('-percolator_backend builtin'), with the
           options that OpenNuXL gave PercolatorAdapter's in-process backend before ('-train_best_positive
           -post_processing_tdc', and the adapter's defaults otherwise).

    What PercolatorAdapter does around its rescoring is done here as well:
    - the run is merged into a new one, as PercolatorAdapter merges its input runs
      (PercolatorFeatureSetHelper::mergeMULTISEProteinIds()): it keeps the search engine and its settings as the
      search parameters 'SE:' + engine and engine + ':' + setting (ProteinIdentification::getOriginalSearchEngineName(),
      the mzTab export), with the protein hits sorted by accession;
    - a hit without target/decoy annotation counts as a target; without a decoy nothing is rescored;
    - the feature set of the run (PercolatorInfile::getFeatureSet()) for the charges of the hits; the search's
      'extra_features' are required (OpenNuXL doesn't pass -generic_feature_set);
    - the enzyme of the enzN/enzC/enzInt features: lys-c for Lys-C, else trypsin (as OpenNuXL ran PercolatorAdapter);
    - the model weights are written to @p weights_out, and with @p pin_file the .pin file of the PSMs as they were;
    - the PSMs refer to the (one) run, and the runs are marked as rescored by Percolator (Percolator::markRescoredRuns()).

    @param[in,out] prot_ids The run of the PSMs (the first one gives the search's extra features)
    @param[in,out] pep_ids Target and decoy PSMs, rescored in place
    @param[in] score_type The new main score: "q-value", "pep" or "svm" (PercolatorAdapter's -score_type)
    @param[in] unit_norm Unit normalization of the features [0-1] instead of standard deviation normalization (-unitnorm)
    @param[in] weights_out File for the model weights (-weights)
    @param[in] pin_file If not empty, the .pin file of the PSMs is written to it, before they are rescored (-out_pin)
    @return false (with a warning) if they were not rescored. Then @p prot_ids and @p pep_ids may be changed in part:
            pass copies to keep the originals.
  */
  bool rescoreInProcess_(vector<ProteinIdentification>& prot_ids,
                         PeptideIdentificationList& pep_ids,
                         const std::string& score_type,
                         bool unit_norm,
                         const std::string& weights_out,
                         const std::string& pin_file = "") const
  {
    if (prot_ids.empty() || pep_ids.empty())
    {
      OPENMS_LOG_WARN << "Percolator: no PSMs." << endl;
      return false;
    }
    // as PercolatorAdapter reads its input: each run is merged into a new one, which keeps the original search engine
    // and its settings (SE:OpenNuXL, OpenNuXL:...)
    vector<ProteinIdentification> merged;
    for (ProteinIdentification& run : prot_ids)
    {
      vector<ProteinIdentification> one;
      one.push_back(std::move(run));
      PercolatorFeatureSetHelper::mergeMULTISEProteinIds(merged, one);
    }
    prot_ids.swap(merged);
    // the charge range of the charge<N> features, and the target/decoy annotations, as PercolatorAdapter reads its input
    int min_charge = 10;
    int max_charge = 0;
    bool found_decoys = false;
    for (PeptideIdentification& pi : pep_ids)
    {
      for (PeptideHit& ph : pi.getHits())
      {
        if (!ph.metaValueExists("target_decoy")) { ph.setMetaValue("target_decoy", "target"); }
        else if (ph.isDecoy()) { found_decoys = true; }
        min_charge = std::min(min_charge, ph.getCharge());
        max_charge = std::max(max_charge, ph.getCharge());
      }
    }
    if (!found_decoys)
    {
      OPENMS_LOG_WARN << "Percolator: no decoy PSMs." << endl;
      return false;
    }
    const ProteinIdentification::SearchParameters& search_parameters = prot_ids.front().getSearchParameters();
    if (!search_parameters.metaValueExists("extra_features"))
    {
      OPENMS_LOG_WARN << "Percolator: the search has no 'extra_features'." << endl;
      return false;
    }
    const StringList feature_set = PercolatorInfile::getFeatureSet(search_parameters, min_charge, max_charge);
    const std::string enzyme = getStringOption_("peptide:enzyme") == "Lys-C" ? "lys-c" : "trypsin";

    // Where PercolatorAdapter's defaults (those of the percolator executable) differ from Percolator's: c_pos chosen by
    // cross-validation, training on all PSMs, the executable's PEPs. Percolator trains one model per cross-validation
    // fold, so more than 3 threads do not help (0 or less, "all cores": 3, as the adapter).
    Percolator percolator;
    Param p = percolator.getParameters();
    p.setValue("c_pos", 0.0);
    p.setValue("subset_max_train", 0);
    p.setValue("pep_method", "nonparametric");
    p.setValue("normalizer", unit_norm ? "uni" : "stdv");
    p.setValue("train_best_positive", "true");
    p.setValue("post_processing_tdc", "true");
    const int threads = getIntOption_("threads");
    p.setValue("num_threads", threads <= 0 ? 3 : std::min(threads, 3));
    percolator.setParameters(p);
    try
    {
      if (!pin_file.empty())
      {
        PercolatorInfile::store(pin_file, pep_ids, feature_set, enzyme, min_charge, max_charge);
      }
      percolator.rescorePSMs(pep_ids, feature_set, enzyme, min_charge, max_charge, score_type);
      percolator.storeWeights(weights_out);
    }
    catch (const std::exception& e)
    {
      OPENMS_LOG_WARN << "Percolator: " << e.what() << endl;
      return false;
    }

    // as PercolatorAdapter's output: the PSMs refer to the run, which is marked as rescored by Percolator
    const std::string run_identifier = prot_ids.front().getIdentifier();
    for (PeptideIdentification& pi : pep_ids) { pi.setIdentifier(run_identifier); }
    Percolator::markRescoredRuns(prot_ids, "OpenNuXL", {
      {"peptide_level_fdrs", "false"},
      {"protein_level_fdrs", "false"},
      {"testFDR", static_cast<double>(p.getValue("test_fdr"))},
      {"trainFDR", static_cast<double>(p.getValue("train_fdr"))},
      {"maxiter", static_cast<int>(p.getValue("num_iterations"))},
      {"subset_max_train", static_cast<int>(p.getValue("subset_max_train"))},
      {"weights", weights_out},
      {"cpos", static_cast<double>(p.getValue("c_pos"))},
      {"unitnorm", unit_norm ? "true" : "false"},
      {"seed", static_cast<int>(p.getValue("seed"))},
      {"post_processing_tdc", p.getValue("post_processing_tdc").toString()},
      {"train_best_positive", p.getValue("train_best_positive").toString()}});
    return true;
  }

  /// PercolatorAdapter next to this executable, else on the PATH
  static std::string percolatorAdapterExecutable_()
  {
    try
    {
      return File::findSiblingTOPPExecutable("PercolatorAdapter");
    }
    catch (const Exception::FileNotFound&)
    {
      return "PercolatorAdapter";
    }
  }

  // NuXL:rescoring: additional evidence per hit, after ProSE (delta score, self-trained fragment ion likelihood)
  bool delta_score_{false};           ///< annotate NuXL:delta_score and NuXL:delta_score_class (slow scoring only)
  bool ion_likelihood_enabled_{false}; ///< annotate the NuXL:ion_* features (needs decoys)
  bool native_rescoring_{false};      ///< add the delta score of cross-links and the ion likelihood ratio to the hit score

  const vector<NuXLRescoring::ScoreGap>* xl_gaps_ = nullptr;      ///< per spectrum, over all cross-link hits scored in the search
  const vector<NuXLRescoring::ScoreGap>* peptide_gaps_ = nullptr; ///< per spectrum, over all peptide hits scored in the search

  std::unique_ptr<NuXLIonLikelihood> ion_likelihood_;
  vector<NuXLIonLikelihood::Evidence> ion_evidence_; ///< matched ions of the hits, indexed by their NuXL:ion_evidence
  const NuXLParameterParsing::PrecursorsToMS2Adducts* feasible_adducts_ = nullptr;
  
  bool has_IM_{false}; // compatible IM annotated

  void registerOptionsAndFlags_() override
  {
    registerInputFile_("in", "<file>", "", "Input spectra: centroided mzML, Thermo .raw (read natively if OpenMS was built with Thermo RAW support, "
                                             "otherwise converted to mzML with ThermoRawFileParser, see -ThermoRaw_executable)"
#ifdef WITH_OPENTIMS
                                             ", Bruker timsTOF .d (DDA-PASEF)"
#endif
#ifdef WITH_MZPEAK
                                             ", mzPeak"
#endif
                                             ".");
    // .raw is always accepted: without native Thermo RAW support, it is converted with ThermoRawFileParser
    setValidFormats_("in", {"mzML", "raw",
#ifdef WITH_OPENTIMS
      "d",
#endif
#ifdef WITH_MZPEAK
      "mzpeak",
#endif
    });
    registerInputFile_("NET_executable", "<executable>", "", "The .NET framework executable. Only required on linux and mac.", false, true, ListUtils::create<std::string>("skipexists"));
    registerInputFile_("ThermoRaw_executable", "<file>", "ThermoRawFileParser.exe", "The ThermoRawFileParser executable.", false, true, ListUtils::create<std::string>("skipexists"));

    registerInputFile_("database", "<file>", "", "The protein database used for identification.");
    setValidFormats_("database", ListUtils::create<std::string>("fasta"));

    registerOutputFile_("out", "<file>", "", "output file ");
    setValidFormats_("out", ListUtils::create<std::string>("idXML"));

    registerOutputFile_("out_tsv", "<file>", "", "tsv output file", false);
    setValidFormats_("out_tsv", ListUtils::create<std::string>("tsv"));

    registerOutputFile_("out_xls", "<file>", "", "XL output file with group q-values calculated at the XL PSM-level. Generated for the highest FDR threshold in report:xlFDR.", false);
    setValidFormats_("out_xls", ListUtils::create<std::string>("idXML"));

    registerOutputDir_("out_qpx", "<dir>", "", "Output directory for the QPX mz view of the MS2 spectra of the PSMs of -out (filtered peaks, see -qpx_peak_top): writes <dir>/runs/<basename>.mz.parquet, basename the name of -in without folder and extension (e.g. 'run' for run.mzML or run.raw, and for a Bruker run.d folder 'run'). Only the mz view is written (no psm, pg, run or other QPX views). An earlier <basename>.mz.parquet in <dir>/runs/ is replaced. See the tool documentation.", false);
    registerDoubleOption_("qpx_peak_window", "<Th>", 100.0, "-out_qpx: the m/z window of the peak filter of the mz view.", false, true);
    setMinFloat_("qpx_peak_window", 1.0);
    registerIntOption_("qpx_peak_top", "<n>", 100, "-out_qpx: the most intense peaks kept per -qpx_peak_window (with every annotated peak); 0 keeps all peaks.", false, true);
    setMinInt_("qpx_peak_top", 0);

    registerStringOption_("output_folder", "<folder>", "", "Store intermediate files (and final result) also in this output folder. Convenient for workflow users because these files are otherwise only stored in tmp folders.", false, false);

    registerTOPPSubsection_("precursor", "Precursor (Parent Ion) Options");
    registerDoubleOption_("precursor:mass_tolerance", "<tolerance>", 6.0, "Precursor mass tolerance (+/- around precursor m/z).", false);

    StringList precursor_mass_tolerance_unit_valid_strings;
    precursor_mass_tolerance_unit_valid_strings.emplace_back("ppm");
    precursor_mass_tolerance_unit_valid_strings.emplace_back("Da");

    registerStringOption_("precursor:mass_tolerance_unit", "<unit>", "ppm", "Unit of precursor mass tolerance.", false, false);
    setValidStrings_("precursor:mass_tolerance_unit", precursor_mass_tolerance_unit_valid_strings);

    registerIntOption_("precursor:min_charge", "<num>", 2, "Minimum precursor charge to be considered.", false, false);
    registerIntOption_("precursor:max_charge", "<num>", 5, "Maximum precursor charge to be considered.", false, false);

    // consider one before annotated monoisotopic peak and the annotated one
    IntList isotopes = {0};
    registerIntList_("precursor:isotopes", "<num>", isotopes, "Corrects for mono-isotopic peak misassignments. (E.g.: 1 = prec. may be misassigned to first isotopic peak).", false, false);

    registerTOPPSubsection_("fragment", "Fragments (Product Ion) Options");
    registerDoubleOption_("fragment:mass_tolerance", "<tolerance>", 20.0, "Fragment mass tolerance (+/- around fragment m/z).", false);

    StringList fragment_mass_tolerance_unit_valid_strings;
    fragment_mass_tolerance_unit_valid_strings.emplace_back("ppm");
    fragment_mass_tolerance_unit_valid_strings.emplace_back("Da");

    registerStringOption_("fragment:mass_tolerance_unit", "<unit>", "ppm", "Unit of fragment mass tolerance.", false, false);
    setValidStrings_("fragment:mass_tolerance_unit", fragment_mass_tolerance_unit_valid_strings);

    registerTOPPSubsection_("modifications", "Modifications Options");
    vector<std::string> all_mods;
    ModificationsDB::getInstance()->getAllSearchModifications(all_mods);
    registerStringList_("modifications:fixed", "<mods>", ListUtils::create<std::string>(""), "Fixed modifications, specified using UniMod (www.unimod.org) terms, e.g. 'Carbamidomethyl (C)'.", false);
    setValidStrings_("modifications:fixed", all_mods);
    registerStringList_("modifications:variable", "<mods>", ListUtils::create<std::string>("Oxidation (M)"), "Variable modifications, specified using UniMod (www.unimod.org) terms, e.g. 'Oxidation (M)'", false);
    setValidStrings_("modifications:variable", all_mods);
    registerIntOption_("modifications:variable_max_per_peptide", "<num>", 2, "Maximum number of residues carrying a variable modification per candidate peptide.", false, false);

    registerTOPPSubsection_("peptide", "Peptide Options");
    registerIntOption_("peptide:min_size", "<num>", 6, "Minimum size a peptide must have after digestion to be considered in the search.", false, true);
    registerIntOption_("peptide:max_size", "<num>", 1e6, "Maximum size a peptide may have after digestion to be considered in the search.", false, true);
    registerIntOption_("peptide:missed_cleavages", "<num>", 2, "Number of missed cleavages.", false, false);

    StringList all_enzymes;
    ProteaseDB::getInstance()->getAllNames(all_enzymes);
    registerStringOption_("peptide:enzyme", "<cleavage site>", "Trypsin/P", "The enzyme used for peptide digestion.", false);
    setValidStrings_("peptide:enzyme", all_enzymes);
    registerStringOption_("peptide:clip_nterm_methionine", "<bool>", "true",
      "Also search protein N-terminal peptides after removal of their initial methionine (the form with the methionine is still searched). "
      "Generated decoys keep the initial methionine, so that targets and decoys gain the same peptides. "
      "Set false for the previous search space.", false, false);
    setValidStrings_("peptide:clip_nterm_methionine", {"true", "false"});

    registerTOPPSubsection_("report", "Reporting Options");
    registerIntOption_("report:top_hits", "<num>", 1, "Maximum number of top scoring hits per spectrum that are reported.", false, true);
    registerDoubleOption_("report:peptideFDR", "<num>", 0.01, "Maximum q-value of non-cross-linked peptides. (0 = disabled).", false, true);
    registerDoubleList_("report:xlFDR", "<num>", { 0.01, 0.1, 1.0 }, "Maximum q-value of cross-linked peptides at the PSM-level. (0 or 1 = disabled). If multiple values are provided, multiple output files will be created.", false, true);
    registerDoubleList_("report:xl_peptidelevel_FDR", "<num>", { 1.00, 1.0, 1.0 }, "Maximum q-value of cross-linked peptides at the peptide-level. (0 or 1 = disabled). Needs to have same size as PSM-level FDR. Filtering is applied together with the correpsonding value in the report:xlFDR list.", false, true);
    registerStringOption_("report:xl_fdr_groups", "<mode>", "auto",
      "Separate FDR group for short cross-links (at most " + std::to_string(NuXLFDR::SHORT_XL_MAX_LENGTH) + " residues, nucleic acid adduct of at least "
      + std::to_string(NuXLFDR::SHORT_XL_MIN_NA_LENGTH) + " nucleotides). They carry little sequence-specific fragment evidence next to their adduct, "
      "so with one FDR over all cross-links far more of the short ones are false. In their own group, the FDR of the short and of the "
      "other cross-links is each held at report:xlFDR (annotated as NuXL:fdr_group). 'auto': only if the short cross-links have at least "
      + std::to_string(NuXLFDR::AUTO_MIN_DECOYS) + " decoys at " + std::to_string(static_cast<int>(NuXLFDR::AUTO_FDR * 100)) + "% FDR over all "
      "cross-links, enough to estimate their own FDR. 'on': whenever the short and the other cross-links both have decoys. 'off': one FDR over all cross-links.", false, false);
    setValidStrings_("report:xl_fdr_groups", {"auto", "on", "off"});

    registerTOPPSubsection_("isobaric", "Isobaric (TMT, iTRAQ) quantification of the PSMs");
    registerStringOption_("isobaric:type", "<method>", "none",
      "Isobaric labeling method of the samples. The reporter ion intensities of each spectrum (of its MS3 spectrum for SPS-MS3 data) "
      "are annotated to its PSMs as 'isobaric_intensity_<channel>', the precursor purity as 'isobaric_purity' (and the MS3 spectrum "
      "as 'isobaric_quant_spectrum'). They are read from the input before any spectrum preprocessing, and are neither normalized nor "
      "filtered. They do not depend on the modifications of the search, but the identification needs the labels as fixed or variable "
      "modifications: usually both fixed (e.g. 'TMT6plex (K)' and 'TMT6plex (N-term)' for TMT 6/10/11-plex); the label on lysine "
      "variable where a cross-link can occupy the lysine amine (each labelled lysine then counts against "
      "'modifications:variable_max_per_peptide'). "
      "'none': no quantification.", false, false);
    setValidStrings_("isobaric:type", {"none", "tmt6plex", "tmt10plex", "tmt11plex", "tmt16plex", "tmt18plex", "tmt32plex", "tmt35plex", "itraq4plex", "itraq8plex"});
    registerStringOption_("isobaric:isotope_correction", "<bool>", "true",
      "Correct the reporter ion intensities for the isotopic impurities of the labels, with the correction matrix of "
      "'isobaric:correction_matrix' (by default the method's).", false, false);
    setValidStrings_("isobaric:isotope_correction", {"true", "false"});
    registerStringList_("isobaric:correction_matrix", "<rows>", {},
      "Isotope correction matrix of the reagent lot, one row per channel in the order of the method's channels, in the "
      "format of the method's 'correction_matrix' (IsobaricAnalyzer), e.g. for TMT 6-plex six rows '<-2>/<-1>/<+1>/<+2>' "
      "of the impurities in percent as on the lot's data sheet ('0.0/0.0/8.3/0.3 0.0/0.1/7.8/0.1 ...'; 'NA' for none). "
      "For TMT 32-plex and 35-plex, either the rows of the non-deuterated channels in their 8-column format (the "
      "deuterated channels keep the method's default) or the rows of all channels in the 14-column format. Give all "
      "impurities of the data sheet, also for resolved reporter ions (see 'isobaric:reporter_resolution'). Empty: the "
      "method's default matrix.", false, true);
    registerStringOption_("isobaric:reporter_resolution", "<mode>", "nominal",
      "TMT 6-plex only: where the -1/+1 impurities of the correction matrix (mostly one 13C) land; the method's "
      "'reporter_resolution' (IsobaricAnalyzer). 'resolved': on the unmeasured C/N partners (126 + 13C is 127C at "
      "127.1311, 6.3 mTh from the measured 127N), so they are only taken from each label's own channel; for Orbitrap "
      "reporter scans from about 10k at m/z 200 (7,500 at m/z 400 is 10.6k at m/z 200; also SPS-MS3, TurboTMT) "
      "centroided to the peak height (the instrument's centroids, PeakPickerHiRes), with 'isobaric:reporter_mass_shift' "
      "at most 0.003. The same as 'tmt10plex' with the matrix rows on 126, 127N, 128C, 129N, 130C and 131. 'nominal': on "
      "the next 6-plex channels, for ion trap reporter scans, below about 8k at m/z 200, or centroiding that sums the "
      "merged area. The -2/+2 impurities land on measured channels either way.", false, true);
    setValidStrings_("isobaric:reporter_resolution", {"nominal", "resolved"});
    registerDoubleOption_("isobaric:reporter_mass_shift", "<Th>", 0.002,
      "Maximal m/z deviation of a reporter ion from its theoretical m/z (at most 0.003 for TMT 10-plex, 11-plex and "
      "TMT 6-plex with 'isobaric:reporter_resolution' resolved).", false, true);
    setMinFloat_("isobaric:reporter_mass_shift", 0.0001);
    setMaxFloat_("isobaric:reporter_mass_shift", 0.5);
    registerDoubleOption_("isobaric:min_reporter_intensity", "<num>", 0.0,
      "Reporter ions below this intensity are ignored.", false, true);
    setMinFloat_("isobaric:min_reporter_intensity", 0.0);
    registerStringOption_("isobaric:sn_subtract_baseline", "<bool>", "true",
      "Signal-to-noise ratio of a reporter ion ('isobaric_sn_<channel>', for spectra with the noise sampled by the instrument, e.g. Thermo "
      "Orbitrap): subtract the baseline sampled by the instrument from the reporter intensity before dividing by the noise, "
      "(I - B) / N, as Thermo defines it ('false': I / N).", false, true);
    setValidStrings_("isobaric:sn_subtract_baseline", {"true", "false"});

    registerTOPPSubsection_("lfq", "Label-free (MS1) quantification of the PSMs");
    registerStringOption_("lfq:enabled", "<bool>", "false",
      "Quantify the precursors of the identified spectra in the MS1 spectra of the input with FeatureFinderIdentification: one feature "
      "per precursor ion (the peptide with its modifications and nucleic acid adduct, and charge) around the retention times of its "
      "identifications. Each PSM mapped to its precursor's feature gets the feature's intensity as 'lfq_intensity', the precursor as "
      "'lfq_precursor' (the same for adducts of one sum formula) and the feature's number in the run as 'lfq_feature' (PSMs with "
      "the same one share one measured intensity: count it once when summing). The intensities are "
      "neither normalized nor summarized, and identifications are not transferred between runs. Not for Bruker timsTOF input (.d).", false, false);
    setValidStrings_("lfq:enabled", {"true", "false"});
    registerDoubleOption_("lfq:mz_window", "<ppm or Th>", 10.0,
      "m/z window of the chromatogram extraction (ppm if 1 or greater, else Th).", false, true);
    setMinFloat_("lfq:mz_window", 0.0);
    registerDoubleOption_("lfq:peak_width", "<sec>", 60.0,
      "Expected elution peak width in seconds (smoothing; also the retention time window of the extraction).", false, true);
    setMinFloat_("lfq:peak_width", 0.0);
    registerDoubleOption_("lfq:mapping_tolerance", "<sec or fraction>", 0.0,
      "Retention time tolerance (plus/minus) for mapping identifications to features: seconds if 1 or greater, else a fraction of the feature's width.", false, true);
    setMinFloat_("lfq:mapping_tolerance", 0.0);
    registerIntOption_("lfq:n_isotopes", "<num>", 2, "Isotopes per precursor assay.", false, true);
    setMinInt_("lfq:n_isotopes", 2); // FeatureFinderIdentification's minimum

    registerInputFile_("percolator_executable", "<executable>", 
 // choose the default value according to the platform where it will be executed
        #ifdef OPENMS_WINDOWSPLATFORM
                       "percolator.exe",
        #else
                       "percolator",
        #endif
                       "Percolator executable of the installation e.g. 'percolator.exe', for '-percolator_backend executable'. Empty: no score recalibration (as '-percolator_backend none').", false, false, ListUtils::create<std::string>("skipexists"));
    registerStringOption_("percolator_backend", "<choice>", "builtin",
                          "Percolator that recalibrates the scores. "
                          "'builtin': the Percolator built into OpenMS (no installation needed). "
                          "'executable': the percolator executable of -percolator_executable; "
                          "if it isn't found, the built-in Percolator is used. Both write the model weights. "
                          "'none': no score recalibration.", false, false);
    setValidStrings_("percolator_backend", {"builtin", "executable", "none"});


    // NuXL specific
    registerTOPPSubsection_("NuXL", "NuXL Options");

    registerStringOption_("NuXL:presets", "<option>", "none", "Set precursor and fragment adducts from presets (recommended). Custom presets can be defined in a 'nuxl_presets.json' file placed in the share/OpenMS/NUXL/ directory or specified via NuXL:presets_file.", false, false);
    registerInputFile_("NuXL:presets_file", "<file>", "", "Optional custom path to nuxl_presets.json file. If not provided, the default file in share/OpenMS/NUXL/ will be used.", false, true);
    setValidFormats_("NuXL:presets_file", ListUtils::create<std::string>("json"));
    // append StringLists
    std::string custom_presets_file = getStringOption_("NuXL:presets_file");
    StringList all_presets = NuXLPresets::getAllPresetsNames(custom_presets_file);
    setValidStrings_("NuXL:presets", all_presets);

    // store presets (for visual inspection only) in ini
    for (const auto& p : all_presets)
    {
      if (p == "none") continue;
      std::string subsection_name = "presets:" + p;
      registerTOPPSubsection_(subsection_name, "Presets for " + p + " cross-link protocol (Note: changes will be ignored).");
      StringList target_nucleotides, mappings, modifications, fragment_adducts;
      std::string can_cross_link, standalone, localization;
      std::string oligo_fragment_adducts;
      NuXLPresets::getPresets(p, custom_presets_file, target_nucleotides, mappings, modifications, fragment_adducts, can_cross_link, standalone, localization, oligo_fragment_adducts);

      registerStringList_(subsection_name + ":target_nucleotides", "", target_nucleotides, "", false, true);
      registerStringList_(subsection_name + ":mapping", "", mappings, "", false, true);
      registerStringOption_(subsection_name + ":can_cross_link", "", can_cross_link, "", false, true);
      if (!standalone.empty()) { registerStringOption_(subsection_name + ":standalone", "", standalone, "", false, true); }
      if (!localization.empty()) { registerStringOption_(subsection_name + ":localization", "", localization, "", false, true); }
      if (!oligo_fragment_adducts.empty()) { registerStringOption_(subsection_name + ":oligo_fragment_adducts", "", oligo_fragment_adducts, "", false, true); }
      registerStringList_(subsection_name + ":modifications", "", modifications, "", false, true);
      registerStringList_(subsection_name + ":fragment_adducts", "", fragment_adducts, "", false, true);
    }

    registerIntOption_("NuXL:length", "", 2, "Oligonucleotide maximum length. 0 = disable search for NA variants.", false);

    registerStringOption_("NuXL:sequence", "", "", "Sequence to restrict the generation of oligonucleotide chains. (disabled for empty sequence).", false);

    registerStringList_("NuXL:target_nucleotides", 
                        "", 
                        {"A=C10H14N5O7P", "C=C9H14N3O8P", "G=C10H14N5O8P", "U=C9H13N2O9P"}, 
                        "format:  target nucleotide=empirical formula of nucleoside monophosphate \n e.g. A=C10H14N5O7P, ..., U=C10H14N5O7P, X=C9H13N2O8PS  where X represents e.g. tU \n or e.g. Y=C10H14N5O7PS where Y represents tG.", 
                        false, 
                        false);

    registerStringList_("NuXL:nt_groups",
        "",
        {},
	"Restrict which nucleotides can cooccur in a precursor adduct to be able to search both RNA and DNA (format: 'AU CG').",
        false,
        false);

    registerStringList_("NuXL:mapping", "", {"A->A", "C->C", "G->G", "U->U"}, "format: source->target e.g. A->A, ..., U->U, U->X.", false, false);

    // define if nucleotide can cross-link (produce y,b,a,immonium-ion shifts) in addition to marker ions
    registerStringOption_("NuXL:can_cross_link", 
                        "<option>", 
                        "U", 
                        "format: 'U' if only U forms cross-links. 'CATG' if C, A, G, and T form cross-links.", 
                        false, 
                        false);

    // standalone nucleotides model adducts without nucleotide (e.g., a cross-linker bound only to the peptide)
    registerStringOption_("NuXL:standalone",
                        "<option>",
                        "",
                        "Target nucleotides that only form precursor adducts on their own (e.g. 's' for a cross-linker without nucleotide). They are never combined with other nucleotides and are not restricted by NuXL:sequence. They need a NuXL:target_nucleotides entry, NuXL:modifications and NuXL:fragment_adducts, and must be listed in NuXL:can_cross_link. Hits with only standalone nucleotides count as peptides, not cross-links (FDR and reports), and are not searched with NuXL:only_xl.",
                        false,
                        true);

    registerStringOption_("NuXL:localization",
                        "<method>",
                        "loss_aware",
                        "How cross-links are localized. 'fragments': at the residue the shifted fragment ions point to. 'loss_aware' (default): at the residue most consistent with all fragment ions: shifted ions count for the residues they contain and against all others, unshifted ions count against the residues they contain unless a shifted ion of the same length shows that the cross-link was merely lost, and the C-terminal residue the enzyme cleaved after is excluded unless the peptide ends the protein. Reports the tied residues (equally likely, as no fragment ion tells them apart) in NuXL:localization_range and the score distance to the best residue not tied with them in NuXL:localization_delta. If the fragment ions also show a second cross-linked form, distinguishable from the first by shifted ions only it explains, reports its site in NuXL:secondary_localization_position, the residues tied with it in NuXL:secondary_localization_range, and how much it improves the explanation of the fragment ions in NuXL:secondary_localization_gain (at least 0.2, in the units of NuXL:localization_delta; -1, NA and 0 if there is none). 'NHS': for cross-linkers attached through an NHS ester (e.g. SDA), by its chemistry among the residues the fragment ions can't tell apart: the free protein N-terminus, then lysine, then S/T/Y with a histidine within four residues, skipping residues with a modification other than a pure isotope substitution (e.g. Acetyl (K) or TMT6plex (K), but not Label:13C(6) (K)) and, if the enzyme cleaves after lysine, a C-terminal lysine unless the peptide ends the protein; otherwise unlocalized. Reports how the site was chosen in NuXL:localization_method and the supported residues in NuXL:localization_range.",
                        false,
                        true);
    setValidStrings_("NuXL:localization", {"fragments", "loss_aware", "NHS"});

    registerStringOption_("NuXL:oligo_fragment_adducts",
                        "<nucleotides>",
                        "preset",
                        "Larger fragment adducts for precursor adducts of two or more nucleotides. For every cross-linked nucleotide: the complete adduct, also after loss of H2O. For the cross-linked nucleotides N listed here (e.g. 'U'; each must be in NuXL:can_cross_link): N with the phosphate of its neighbour (N+HPO3, annotated 'pNp', and 'pNp-H2O') and N after loss of two waters ('N-H2O-H2O'). Only those that are a subformula of the precursor adduct are used, and none of them as marker ion. 'preset': as the preset says ('U' for the RNA-UV presets of the unmodified nucleotides, none without preset). 'none': no larger fragment adducts.",
                        false,
                        true);

    StringList modifications;
    modifications.emplace_back("U:");
    modifications.emplace_back("U:-H2O");
    modifications.emplace_back("U:-HPO3");
    modifications.emplace_back("U:-H3PO4");

    // fragment adducts that may occur for every precursor adduct (if chemically feasible in terms of elements may not be negative)
    StringList fragment_adducts = {"U:C9H10N2O5;U-H3PO4", 
                                   "U:C4H4N2O2;U'", 
                                   "U:C4H2N2O1;U'-H2O",
                                   "U:C3O;C3O",
                                   "U:C9H13N2O9P1;U",
                                   "U:C9H11N2O8P1;U-H2O",
                                   "U:C9H12N2O6;U-HPO3"
                                  };    

    registerStringList_("NuXL:fragment_adducts", 
                        "", 
                        fragment_adducts, 
                        "format: [target nucleotide]:[formula] or [precursor adduct]->[fragment adduct formula];[name]: e.g., 'U:C9H10N2O5;U-H3PO4' or 'U:U-H2O->C9H11N2O8P1;U-H2O'.", 
                        false, 
                        false);

    registerStringList_("NuXL:modifications", "", modifications, "format: empirical formula e.g U:  U:-H2O, ..., U:H2O+PO3.", false, false);

    registerStringOption_("NuXL:scoring", "<method>", "slow", "Scoring algorithm used in prescoring (fast: total-loss only, slow: all losses).", false, false);
    setValidStrings_("NuXL:scoring", {"fast", "slow"});

    registerStringOption_("NuXL:rescoring", "<mode>", "none",
      "Additional evidence per hit, after ProSE. "
      "'features': annotate the score margin over the best hit of another peptide sequence (NuXL:delta_score, and NuXL:delta_score_class within cross-links or peptides; needs slow scoring) "
      "and a fragment ion likelihood learned from the confident hits of the run (NuXL:ion_llr, NuXL:ion_llr_shifted, NuXL:ion_explained, NuXL:ion_topk_observed; needs decoys), "
      "and pass them to Percolator. The hits of each half of the spectra are scored by the ion model trained on the other half. "
      "'native': in addition, add the delta score of cross-links and 0.3 times NuXL:ion_llr to the score of every hit, which ranks the hits and is reported in the idXML, the TSV report and the FDR filtered outputs (needs decoys).", false, false);
    setValidStrings_("NuXL:rescoring", {"none", "features", "native"});

    registerStringOption_("NuXL:decoys", "<bool>", "true", "Generate decoys internally (recommended).", false, false);
    setValidStrings_("NuXL:decoys", {"true", "false"});
    registerIntOption_("NuXL:decoy_factor", "<num>", 1, "Ratio of decoys to targets.", false, true);

    registerFlag_("NuXL:CysteineAdduct", "Use this flag if the +152 adduct is expected.", true);
    registerFlag_("NuXL:filter_fractional_mass", "Use this flag to filter non-crosslinks by fractional mass.", true);
    registerFlag_("NuXL:carbon_labeled_fragments", "Generate fragment shifts assuming full labeling of carbon (e.g. completely labeled U13).", true);
    registerFlag_("NuXL:only_xl", "Only search cross-links and ignore non-cross-linked peptides.", true);

    registerDoubleOption_("NuXL:filter_small_peptide_mass", "<threshold>", 600.0, "Filter precursor that can only correspond to non-crosslinks by mass.", false, true);
    registerDoubleOption_("NuXL:marker_ions_tolerance", "<tolerance>", 0.03, "Tolerance used to determine marker ions (Da).", false, true);
  
    registerStringList_("filter", "<list>", {"filter_pc_mass_error", "autotune", "idfilter"}, "Filtering steps applied to results.", false, true);
    setValidStrings_("filter", {"filter_pc_mass_error", "impute_decoy_medians", "filter_bad_partial_loss_scores", "autotune", "idfilter", "spectrumclusterfilter", "pcrecalibration", "optimize", "RTpredict"}); 
    registerDoubleOption_("window_size", "<number>", 75.0, "Peak window for spectra precprocessing.", false, true);
    registerIntOption_("peak_count", "<number>", 20, "Retained peaks in peak window.", false, true);
  }

  void definePercolatorFeatureSet_(const StringList& data_dependent_features)
  {
    /* default features added in PercolatorAdapter:
     * SpecId, ScanNr, ExpMass, CalcMass, mass, 
     * peplen, charge#min..#max, enzN, enzC, enzInt, dm, absdm
     */
    feature_set_
       << "missed_cleavages"
       << "NuXL:mass_error_p"
       << "NuXL:err"
       << "NuXL:total_loss_score"
       << "NuXL:modds"
       << "NuXL:immonium_score"
       << "NuXL:precursor_score"
       << "NuXL:MIC"
       << "NuXL:Morph"
       << "NuXL:total_MIC"
       << "NuXL:ladder_score"
       << "NuXL:sequence_score"
       << "NuXL:total_Morph"
       << "NuXL:total_HS"
       << "NuXL:tag_XLed"
       << "NuXL:tag_unshifted"
       << "NuXL:tag_shifted"
       << "NuXL:aminoacid_max_tag"
       << "NuXL:aminoacid_id_to_max_tag_ratio"
       << "nr_candidates"
       << "-ln(poisson)"
       << "NuXL:explained_peak_fraction"
       << "NuXL:theo_peak_fraction"
       << "NuXL:wTop50"

       << "NuXL:marker_ions_score"
       << "NuXL:partial_loss_score"
       << "NuXL:pl_MIC"
       << "NuXL:pl_err"
       << "NuXL:pl_Morph"
       << "NuXL:pl_modds"
       << "NuXL:pl_pc_MIC"
       << "NuXL:pl_im_MIC"

       << "NuXL:isPhospho" 
       << "NuXL:isXL" 
       << "NuXL:score"
       << "isotope_error"
       << "variable_modifications"
       << "precursor_intensity_log10"
       << "NuXL:NA_MASS_z0"
       << "NuXL:NA_length"   
       << "nucleotide_mass_tags"
       << "n_theoretical_peaks";
    
    // add additional (e.g., data dependent features that might not be present in every dataset)
    for (const auto& d : data_dependent_features)  { feature_set_ << d; }

    if (delta_score_) { feature_set_ << "NuXL:delta_score" << "NuXL:delta_score_class"; }
    if (ion_likelihood_enabled_) { feature_set_ << "NuXL:ion_llr" << "NuXL:ion_llr_shifted" << "NuXL:ion_explained" << "NuXL:ion_topk_observed"; }

    // one-hot encoding of cross-linked nucleotide
    for (const auto& c : can_xl_) { feature_set_ << std::string("NuXL:XL_" + StringUtils::toStr(c)); }
  }

  // bad score or less then two peaks matching and less than 1% explained signal
  static bool badTotalLossScore(float hyperScore, float tlss_Morph, float tlss_total_MIC)
  {
    return (hyperScore < MIN_HYPERSCORE 
      || tlss_Morph < MIN_TOTAL_LOSS_IONS + 1.0
      || tlss_total_MIC < 0.01); 
  }


  static bool badPartialLossScore(float tlss_Morph, float plss_Morph, float plss_MIC, float plss_im_MIC, float plss_pc_MIC, float marker_ions_score)
  {
    if (plss_Morph + tlss_Morph < 5.03) return true; // less than 5 peaks? 3% TIC

    if (plss_MIC + plss_im_MIC + plss_pc_MIC + marker_ions_score < 0.03) return true;

    // if we don't see shifted ladder ions, we need at least some signal in the shifted immonium ions
    return (plss_Morph < MIN_SHIFTED_IONS && plss_im_MIC < 0.03);
  }

  /// The input (-in) without trailing directory separators: a Bruker .d directory may be given with one (shell tab-completion).
  /// Stripped (as FileHandler::getType() does), so that the names derived from the input (the recalibrated '<input>_pc.mzML',
  /// '<input>.ambiguous_masses.csv', the primary MS run path) are those of the directory and not of something inside it.
  std::string inputPath_() const
  {
    std::string in = getStringOption_("in");
    while (in.size() > 1 && (StringUtils::hasSuffix(in, '/') || StringUtils::hasSuffix(in, '\\'))) { in = StringUtils::prefix(in, in.size() - 1); }
    return in;
  }

  /// The formats in which OpenNuXL reads its input spectra (-in). Thermo .raw is read here only with native Thermo RAW support
  /// (WITH_THERMO_RAW): without it, main_() converts it to mzML first. Bruker .d needs WITH_OPENTIMS, mzPeak WITH_MZPEAK
  /// (FileHandler rejects them otherwise, and so does the format check of -in).
  static std::vector<FileTypes::Type> spectraFileTypes_()
  {
    return {FileTypes::MZML, FileTypes::RAW, FileTypes::BRUKER_TDF, FileTypes::MZPEAK};
  }

  /**
    @brief Loads the input spectra @p filename (see spectraFileTypes_()) with the PeakFileOptions @p options

    With @p noise_data, the noise sampled by the instrument is loaded (the spectrum meta values "sampled noise ... array",
    for the S/N of isobaric reporter ions): FileHandler reads it from a Thermo .raw then, and an mzML carries it if it
    has the noise arrays (e.g. converted with ThermoRawFileParser '-N'). Without @p noise_data, it is not loaded: only the
    isobaric quantification needs it, and the reads for the search and the other steps would otherwise hold three arrays
    per spectrum in memory. (The sampled noise setting of @p options is replaced.)
  */
  static void loadSpectra_(const std::string& filename, PeakMap& spectra, const PeakFileOptions& options = PeakFileOptions(),
                           ProgressLogger::LogType log = ProgressLogger::NONE, bool noise_data = false)
  {
    FileHandler f;
    f.getOptions() = options;
    f.getOptions().setSampledNoise(noise_data ? PeakFileOptions::SampledNoise::LOAD : PeakFileOptions::SampledNoise::SKIP);
    f.loadExperiment(filename, spectra, spectraFileTypes_(), log);
  }

  /// Removes the noise sampled by the instrument (the meta values of IsobaricSpectrumQuantifier) from @p spectrum
  static void removeSampledNoise_(MSSpectrum& spectrum)
  {
    spectrum.removeMetaValue("sampled noise m/z array");
    spectrum.removeMetaValue("sampled noise intensity array");
    spectrum.removeMetaValue("sampled noise baseline array");
  }

  /// The rows per row group of the QPX mz view of -out_qpx (as ProSE's): a viewer reads the peaks of one PSM by decoding
  /// its row group
  static constexpr Int64 QPX_SPECTRA_ROW_GROUP = 256;

  /**
    @brief The PSMs of -out for the QPX mz view of -out_qpx

    One PeptideIdentification per element of @p peptide_ids with hits (native ID, RT and m/z), with one hit that has the
    fragment annotations of all its hits: QPXDatasetExport::mzView() keeps the annotated peaks of the first hit of each
    identification, and the view has to keep those of every hit rank written. With 'pcrecalibration' the search
    annotated the m/z of spectra that were corrected by the global fragment mass error (@p fragment_shift_ppm, mz * (1 -
    shift * 1e-6)); the annotations are moved back to the m/z of the input.
  */
  static PeptideIdentificationList qpxPSMs_(const PeptideIdentificationList& peptide_ids, double fragment_shift_ppm)
  {
    PeptideIdentificationList psms;
    psms.reserve(peptide_ids.size());
    const double factor = 1.0 / (1.0 - fragment_shift_ppm * 1e-6);
    for (const PeptideIdentification& id : peptide_ids)
    {
      if (id.getHits().empty()) { continue; }
      std::vector<PeptideHit::PeakAnnotation> annotations;
      for (const PeptideHit& hit : id.getHits())
      {
        for (PeptideHit::PeakAnnotation annotation : hit.getPeakAnnotations())
        {
          if (fragment_shift_ppm != 0.0) { annotation.mz *= factor; }
          annotations.push_back(std::move(annotation));
        }
      }
      PeptideHit hit;
      hit.setPeakAnnotations(std::move(annotations));
      PeptideIdentification psm;
      psm.setSpectrumReference(id.getSpectrumReference());
      psm.setRT(id.getRT());
      psm.setMZ(id.getMZ());
      psm.insertHit(std::move(hit));
      psms.push_back(std::move(psm));
    }
    return psms;
  }

  /// The footer keys of the mz view of -out_qpx: its peak filter (ProSE's keys, with the prefix nuxl_)
  static std::map<std::string, std::string> qpxPeakMetadata_(const QPXDatasetExport::PeakFilter& filter)
  {
    return {{"nuxl_peak_window", QPXDatasetExport::formatNumber(filter.window, "0")}, {"nuxl_peak_top", std::to_string(filter.top)},
            {"nuxl_peak_annotated", "kept"}};
  }

  /**
    @brief Writes the QPX mz view of the MS2 spectra of the PSMs @p psms (qpxPSMs_()) of the input @p in to
    @p out_qpx_dir/runs/<basename>.mz.parquet (-out_qpx; see the tool documentation)

    The spectra are read again from @p spectra_file (the input, or the mzML that ThermoRawFileParser converted it to),
    MS2 only, as the file has them; the basename and the view's run_file_name are those of @p in. Never fails the run: a
    failure is logged as a warning ("-out_qpx: ...") and leaves no mz view of @p in behind (an earlier one is removed
    first).
  */
  void writeQPXMzView_(const std::string& out_qpx_dir, const std::string& in, const std::string& spectra_file,
                       const PeptideIdentificationList& psms) const
  {
    QPXDatasetExport::PeakFilter filter;
    filter.window = getDoubleOption_("qpx_peak_window");
    filter.top = static_cast<Size>(getIntOption_("qpx_peak_top"));
    // OpenNuXL's deisotoping (preprocessSpectra_()) keeps the monoisotopic peak of each fragment at its observed m/z
    // (no single charging), and the fragment annotations are at the m/z of these peaks: each is a peak of the spectrum
    // as the file has it, at every charge
    filter.deisotoped = false;

    const std::string runs_dir = out_qpx_dir + "/runs";
    const std::string basename = File::stemName(in);
    const std::string file = runs_dir + "/" + basename + ".mz.parquet";
    const auto removeView = [&file]() -> bool // (a folder of that name is no view of ours)
    {
      return !File::exists(file) || File::isDirectory(file) || File::remove(file);
    };
    try
    {
      // an earlier mz view of this basename is of another search: removed first, so that a failure leaves none behind
      if (!removeView())
      {
        OPENMS_LOG_WARN << "-out_qpx: cannot replace the earlier " << file << "; no mz view is written." << endl;
        return;
      }
      std::unordered_set<std::string> native_ids; // of the PSMs
      for (const PeptideIdentification& psm : psms) { native_ids.insert(psm.getSpectrumReference()); }

      OPENMS_LOG_INFO << "-out_qpx: reading spectra" << endl;
      PeakMap spectra;
      try
      {
        PeakFileOptions options;
        options.clearMSLevels();
        options.addMSLevel(2);
        loadSpectra_(spectra_file, spectra, options);
      }
      catch (const std::exception& e)
      {
        OPENMS_LOG_WARN << "-out_qpx: cannot read the spectra of " << spectra_file << " again (" << e.what()
                        << "); no mz view is written." << endl;
        return;
      }
      // only the MS2 spectra of the PSMs
      std::vector<MSSpectrum>& all = spectra.getSpectra();
      all.erase(std::remove_if(all.begin(), all.end(), [&native_ids](const MSSpectrum& spectrum)
      {
        return spectrum.getMSLevel() != 2 || native_ids.count(spectrum.getNativeID()) == 0;
      }), all.end());

      QPXDatasetExport::MzView mz = QPXDatasetExport::mzView(spectra, psms, ArrowIOHelpers::qpxRunFileName(in), filter);
      spectra.clear(true);
      if (!mz.table)
      {
        OPENMS_LOG_WARN << "-out_qpx: the mz view of " << in << " could not be built (see the error above); no mz view is written." << endl;
        return;
      }
      if (mz.without_spectrum > 0)
      {
        OPENMS_LOG_WARN << "-out_qpx: " << mz.without_spectrum << " PSM(s) have no MS2 spectrum of their native ID (and RT) in "
                        << spectra_file << "; the mz view has none for them." << endl;
      }
      if (mz.unresolved > 0)
      {
        OPENMS_LOG_WARN << "-out_qpx: " << mz.unresolved << " PSM(s) are of a spectrum that shares its native ID with another"
                        << " spectrum (at another RT), which has the mz row of that native ID: the mz view has none for them." << endl;
      }

      ParquetWriteConfig config;
      config.row_group_size = QPX_SPECTRA_ROW_GROUP;
      // m/z and intensities are mostly distinct: a dictionary per row group would make the file larger
      config.plain_columns = {"mz", "intensity"};
      std::map<std::string, std::string> keys = qpxPeakMetadata_(filter);
      std::vector<std::string> references;
      references.reserve(psms.size());
      for (const PeptideIdentification& psm : psms)
      {
        if (!psm.getSpectrumReference().empty()) { references.push_back(psm.getSpectrumReference()); }
      }
      const std::string scan_format = ArrowIOHelpers::qpxScanFormat(references);
      if (!scan_format.empty()) { keys["scan_format"] = scan_format; }

      const Size rows = ArrowIOHelpers::tableRowCount(mz.table);
      OPENMS_LOG_INFO << "-out_qpx: writing " << file << endl;
      // (writeDataset() logs a failure)
      if (!QPXDatasetExport::writeDataset(runs_dir, basename, {{"mz", {{mz.table}, config, keys}}}))
      {
        removeView();
        OPENMS_LOG_WARN << "-out_qpx: cannot write " << file << " (see the error above); no mz view is written." << endl;
        return;
      }
      OPENMS_LOG_INFO << "-out_qpx: wrote " << file << " (" << rows << " spectra, " << mz.peaks_kept << " of "
                      << mz.peaks_read << " peaks)" << endl;
    }
    catch (const std::exception& e)
    {
      removeView();
      OPENMS_LOG_WARN << "-out_qpx: the mz view of " << in << " could not be written (" << e.what()
                      << "); no mz view is written." << endl;
    }
  }

  /**
    @brief The precursor purities of the MS2 spectra of @p in_spectra, by native ID (empty without MS1 spectra)

    Unless the type of @p isobaric_settings is "none", also the isobaric quantification of the MS2 spectra of
    @p quant_spectra, into @p isobaric: from the same spectra if @p quant_spectra is @p in_spectra (so that the input is
    read only once). With 'pcrecalibration', @p in_spectra is the recalibrated file, whose MS2 peaks (the reporter ions
    included) are shifted by the global fragment error: the reporter ions are read from the original peaks (see
    useOriginalPeaks_()).
  */
  unordered_map<std::string, PrecursorPurity::PurityScores> calculatePrecursorPurities_(const std::string& in_spectra, double precursor_mass_tolerance, bool precursor_mass_tolerance_unit_ppm,
    const NuXLIsobaricQuantification::Settings& isobaric_settings, const std::string& quant_spectra, NuXLIsobaricQuantification::Quantifications& isobaric) const
  {
    unordered_map<std::string, PrecursorPurity::PurityScores> purities;
    PeakMap tmp_spectra;
    // Important: load both MS1 and MS2 for precursor purity annotation (and MS3 for SPS-MS3 isobaric quantification).
    // The reporter ions are read from these spectra unless they are the recalibrated ones: then with the noise for their S/N.
    const bool quantify = isobaric_settings.type != "none";
    loadSpectra_(in_spectra, tmp_spectra, PeakFileOptions(), ProgressLogger::NONE, quantify && quant_spectra == in_spectra);
    // only the reporter ions of the MS2 (or MS3) spectra need it
    for (MSSpectrum& s : tmp_spectra)
    {
      if (s.getMSLevel() == 1) { removeSampledNoise_(s); }
    }
    int nMS1 = std::count_if(tmp_spectra.begin(), tmp_spectra.end(), [](MSSpectrum& s){ return s.getMSLevel() == 1; });
    OPENMS_LOG_INFO << "Using " << nMS1 << " spectra for precursor purity calculation." << endl;
    if (nMS1 != 0)
    {
      // if isolation windows are properly annotated and correct if necessary
      checkAndCorrectIsolationWindows_(tmp_spectra);
      purities = PrecursorPurity::computePrecursorPurities(tmp_spectra, precursor_mass_tolerance, precursor_mass_tolerance_unit_ppm, true); // true = ignore missing PCs
    }
    if (quantify)
    {
      if (quant_spectra != in_spectra) { useOriginalPeaks_(tmp_spectra, quant_spectra); }
      isobaric = NuXLIsobaricQuantification::quantify(tmp_spectra, isobaric_settings); // in the order of acquisition: an MS3 spectrum follows its MS2
    }
    return purities;    
  }

  /// With 'pcrecalibration': the reporter ions from the peaks of @p original_file, the original of the recalibrated
  /// spectra @p searched (see NuXLIsobaricQuantification::useOriginalPeaks())
  static void useOriginalPeaks_(PeakMap& searched, const std::string& original_file, const PeakFileOptions& options = PeakFileOptions())
  {
    PeakMap original;
    loadSpectra_(original_file, original, options, ProgressLogger::NONE, true); // with the noise for the S/N (the spectra keep it)
    if (!NuXLIsobaricQuantification::useOriginalPeaks(searched, std::move(original)))
    {
      OPENMS_LOG_WARN << "Warning: the spectra of '" << original_file << "' do not match the recalibrated ones; "
                      << "the reporter ions are read from the recalibrated spectra (which have no noise arrays: no signal-to-noise ratios)." << endl;
    }
  }

  static double matchOddsScore_(const size_t N, const size_t matches, const double p)
  {
    if (N == 0) return 0;

    const double pscore = boost::math::ibeta(matches + 1, N - matches, p);
    if (pscore <= std::numeric_limits<double>::min())
    {
      cout.precision(17);
      OPENMS_LOG_DEBUG << "matches,N,p: " << matches << " " << N << " " << p << "=" << -log10(std::numeric_limits<double>::min()) << endl;
      return -log10(std::numeric_limits<double>::min());
    }
    const double minusLog10p1pscore = -log10(pscore);
    return minusLog10p1pscore;
  }


/*  
     @param[in] N number of theoretical peaks
     @param[in] peak_in_spectrum number of experimental peaks
     @param[in] matched_size number of matched theoretical peaks
   
  static double matchOddsScore_(
    const Size& N,
    const float fragment_mass_tolerance_Da,
    const Size peaks_in_spectrum,
    const float mass_range_Da,
    const Size matched_size)
  {    
    if (matched_size < 1 || N < 1) { return 0; }

    // Nd/w (number of peaks in spectrum * fragment mass tolerance in Da / MS/MS mass range in Da - see phoshoRS)
    //const double p = peaks_in_spectrum * fragment_mass_tolerance_Da / mass_range_Da;

    const double p = 20.0 / 100.0; // level 20.0 / mz 100.0 (see WindowMower)
    const double pscore = boost::math::ibeta(matched_size + 1, N - matched_size, p);
    if (pscore <= std::numeric_limits<double>::min()) return -log10(std::numeric_limits<double>::min());
    const double minusLog10p1pscore = -log10(pscore);
    return minusLog10p1pscore;
  } 
*/

  static void generateTheoreticalMZsZ1_(const AASequence& peptide, 
    const Residue::ResidueType& res_type, 
    std::vector<double>& mzs)
  {    
    const Size N = peptide.size();
    mzs.resize(N-1);
    double mono_weight(Constants::PROTON_MASS_U);
    if (res_type == Residue::BIon || res_type == Residue::AIon || res_type == Residue::CIon)
    {
      if (peptide.hasNTerminalModification())
      {
        mono_weight += peptide.getNTerminalModification()->getDiffMonoMass();
      }

      switch (res_type)
      {
        case Residue::AIon: mono_weight += Residue::getInternalToAIon().getMonoWeight(); break;
        case Residue::BIon: mono_weight += Residue::getInternalToBIon().getMonoWeight(); break;
        case Residue::CIon: mono_weight += Residue::getInternalToCIon().getMonoWeight(); break;
        default: break;
      }

      for (Size i = 0; i < N-1; ++i) // < N-1: don't add last residue as it is part of precursor
      {
        mono_weight += peptide[i].getMonoWeight(Residue::Internal);
        mzs[i] = mono_weight;
      }
    }
    else // if (res_type == Residue::XIon || res_type == Residue::YIon || res_type == Residue::ZIon)
    {
      if (peptide.hasCTerminalModification())
      {
        mono_weight += peptide.getCTerminalModification()->getDiffMonoMass();
      }

      switch (res_type)
      {
        case Residue::XIon: mono_weight += Residue::getInternalToXIon().getMonoWeight(); break;
        case Residue::YIon: mono_weight += Residue::getInternalToYIon().getMonoWeight(); break;
        case Residue::ZIon: mono_weight += Residue::getInternalToZIon().getMonoWeight(); break;
        default: break;
      }

      for (Size i = N-1; i > 0; --i) // > 0: don't add last residue (part of precursor ion)
      {
        mono_weight += peptide[i].getMonoWeight(Residue::Internal);
        mzs[N-1-i] = mono_weight;
      } 
    } 
  } 

/*
*  Combine subscores of all-ion scoring.
*/
  static float calculateCombinedScore(
    const NuXLAnnotatedHit& ah/*, 
    const bool isXL, 
    const double nucleotide_mass_tags
*/
    //, const double fraction_of_top50annotated
    )
  {
      return ah.modds + ah.pl_modds;
  }


  static float calculateFastScore(const NuXLAnnotatedHit& ah)
  {
    return ah.modds;
  }
 
  //////////////////////////////////////////////////////////////////////////////////////////////////////////////
  // Scoring of a peptide (total loss ions) and of its nucleotide-shifted ions against one spectrum.
  // Nearest-peak lookups use the per-spectrum NuXLSpectrumIndex, buffers are reused per thread (NuXLScoringScratch),
  // match odds are memoized, and the shifted-ion pre-selection is shared between all precursor adducts and nucleotides
  // scored against the same spectrum (see NuXLSearchIndex.h).
  static inline const NuXLLogFactorialTable logfactorial_table_{};

  // Note: returns early (with incomplete sub scores) if hyperScore or Morph already fail badTotalLossScore.
  static void scorePeptideIons_(
      const NuXLSpectrumIndex& si,
      const vector<double>& total_loss_template_z1_b_ions,
      const vector<double>& total_loss_template_z1_y_ions,
      const double peptide_mass_without_NA,
      const unsigned int pc_charge,
      const ImmoniumIonsInPeptide& iip,
      const double fragment_mass_tolerance,
      const bool fragment_mass_tolerance_unit_ppm,
      NuXLScoringScratch& sc,
      float& hyperScore,
      float& MIC,
      float& Morph,
      float& modds,
      float& err,
      float& pc_MIC,
      float& im_MIC,
      size_t& n_theoretical_peaks)
  {
    std::vector<double>& intensity_sum = sc.intensity_sum;
    std::vector<double>& b_ions = sc.b;
    std::vector<double>& y_ions = sc.y;
    std::vector<double>& a_ions = sc.a;
    std::vector<uint8_t>& peak_matched = sc.peak_matched;
    const auto& mzs = si.mz;
    const auto& ints = si.intensity;
    const auto& exp_charges = si.charge;

    double dot_product(0.0), b_mean_err(0.0), y_mean_err(0.0);
    const Size N = intensity_sum.size();
    size_t matches(0);
    const unsigned int max_z = std::min(2U, static_cast<unsigned int>(pc_charge - 1));

    // match b-ions
    for (Size z = 1; z <= max_z; ++z)
    {
      n_theoretical_peaks += total_loss_template_z1_b_ions.size();
      for (Size i = 0; i < total_loss_template_z1_b_ions.size(); ++i)
      {
        const double theo_mz = (total_loss_template_z1_b_ions[i] + (z-1) * Constants::PROTON_MASS_U) / z;
        const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
        const Size index = si.nearest(theo_mz);
        const double exp_mz = mzs[index];
        const Size exp_z = exp_charges[index];
        const double abs_err_Da = std::abs(theo_mz - exp_mz);
        if (exp_z == z && abs_err_Da < max_dist_dalton && !peak_matched[index])
        {
          double intensity = ints[index];
          dot_product += intensity;
          b_mean_err += Math::getPPMAbs(exp_mz, theo_mz);
          b_ions[i] += intensity;
          ++matches;
          peak_matched[index] = true;
        }
      }
    }

    // match a-ions
    const double diff2b = -27.994915; // b-ion and a-ion ('CO' mass diff from b- to a-ion)
    for (Size z = 1; z <= max_z; ++z)
    {
      n_theoretical_peaks += total_loss_template_z1_b_ions.size();
      for (Size i = 0; i < total_loss_template_z1_b_ions.size(); ++i)
      {
        const double theo_mz = (total_loss_template_z1_b_ions[i] + diff2b + (z-1) * Constants::PROTON_MASS_U) / z;
        const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
        const Size index = si.nearest(theo_mz);
        const double exp_mz = mzs[index];
        const Size exp_z = exp_charges[index];
        const double abs_err_Da = std::abs(theo_mz - exp_mz);
        if (exp_z == z && abs_err_Da < max_dist_dalton && !peak_matched[index])
        {
          double intensity = ints[index];
          dot_product += intensity;
          a_ions[i] += intensity;
          ++matches;
          peak_matched[index] = true;
        }
      }
    }

    // match y-ions
    for (Size z = 1; z <= max_z; ++z)
    {
      n_theoretical_peaks += total_loss_template_z1_y_ions.size();
      for (Size i = 0; i < total_loss_template_z1_y_ions.size(); ++i)
      {
        const double theo_mz = (total_loss_template_z1_y_ions[i] + (z-1) * Constants::PROTON_MASS_U) / z;
        const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
        const Size index = si.nearest(theo_mz);
        const double exp_mz = mzs[index];
        const Size exp_z = exp_charges[index];
        const double abs_err_Da = std::abs(theo_mz - exp_mz);
        if (exp_z == z && abs_err_Da < max_dist_dalton && !peak_matched[index])
        {
          double intensity = ints[index];
          y_mean_err += Math::getPPMAbs(exp_mz, theo_mz);
          dot_product += intensity;
          y_ions[N-1 - i] += intensity;
          ++matches;
          peak_matched[index] = true;
        }
      }
    }


    UInt y_ion_count(0), b_ion_count(0), a_ion_count(0);
    for (Size i = 0; i != b_ions.size(); ++i) { if (b_ions[i] > 0) { intensity_sum[i] += b_ions[i]; ++b_ion_count; } }
    for (Size i = 0; i != y_ions.size(); ++i) { if (y_ions[i] > 0) { intensity_sum[i] += y_ions[i]; ++y_ion_count; } }
    for (Size i = 0; i != a_ions.size(); ++i) { if (a_ions[i] > 0) { intensity_sum[i] += a_ions[i]; ++a_ion_count; } }

    const double& TIC = si.spec->getFloatDataArrays()[0][0];

    if (y_ion_count == 0 && b_ion_count == 0)
    {
      hyperScore = 0;
      MIC = 0;
      Morph = 0;
      err = fragment_mass_tolerance;
    }
    else
    {
      const double bFact = logfactorial_table_(b_ion_count);
      const double aFact = logfactorial_table_(a_ion_count);
      const double yFact = logfactorial_table_(y_ion_count);
      hyperScore = std::log1p(dot_product) + yFact + bFact + aFact;
      MIC = std::accumulate(intensity_sum.begin(), intensity_sum.end(), 0.0);
      for (auto& i : intensity_sum) { i /= TIC; } // scale intensity sum
      MIC /= TIC;
      Morph = b_ion_count + y_ion_count + MIC;
      err = (y_mean_err + b_mean_err)/(b_ion_count + y_ion_count);
    }

    // early out: hyperScore and Morph only depend on the b-, a- and y-ions matched above. If they already fail
    // badTotalLossScore, the candidate is rejected by the caller and nothing else computed below would be used.
    if (hyperScore < MIN_HYPERSCORE || Morph < MIN_TOTAL_LOSS_IONS + 1.0) { return; }

#ifdef CONSIDER_AA_LOSSES
    // block peaks matching to AA related neutral losses so they get counted for explained peak fraction calculation
    // b-H2O
    for (double diff2b : { -18.010565 } )
    {
      for (Size z = 1; z <= max_z; ++z)
      {
        for (Size i = 0; i < total_loss_template_z1_b_ions.size(); ++i)
        {
          const double theo_mz = (total_loss_template_z1_b_ions[i] + diff2b + (z-1) * Constants::PROTON_MASS_U) / z;
          const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
          const Size index = si.nearest(theo_mz);
          if ((Size)exp_charges[index] == z && std::abs(theo_mz - mzs[index]) < max_dist_dalton) { peak_matched[index] = true; }
        }
      }
    }
    // y-H2O and y-NH3
    for (double diff2b : { -18.010565, -17.026549 } )
    {
      for (Size z = 1; z <= max_z; ++z)
      {
        for (Size i = 0; i < total_loss_template_z1_y_ions.size(); ++i)
        {
          const double theo_mz = (total_loss_template_z1_y_ions[i] + diff2b + (z-1) * Constants::PROTON_MASS_U) / z;
          const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
          const Size index = si.nearest(theo_mz);
          if ((Size)exp_charges[index] == z && std::abs(theo_mz - mzs[index]) < max_dist_dalton) { peak_matched[index] = true; }
        }
      }
    }
#endif

    static const double M_star_pc_loss = EmpiricalFormula("CH4S").getMonoWeight();
    const double precursor_losses[4] = {0.0, -18.010565, -17.026548, M_star_pc_loss}; // normal, loss of water, loss of ammonia, (M*)
    const size_t n_precursor_losses = iip.M ? 4 : 3;

    // match precusor ions z = 1..pc_charge
    double pc_match_count(0);
    for (size_t l = 0; l != n_precursor_losses; ++l)
    {
      const double pc_loss = precursor_losses[l];
      for (Size z = 1; z <= pc_charge; ++z)
      {
        const double theo_mz = (peptide_mass_without_NA + pc_loss + z * Constants::PROTON_MASS_U) / z;
        const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
        const Size index = si.nearest(theo_mz);
        const double exp_mz = mzs[index];
        const Size exp_z = exp_charges[index];
        if (exp_z == z && std::abs(theo_mz - exp_mz) < max_dist_dalton && !peak_matched[index])
        {
          const double intensity = ints[index];
          pc_MIC += intensity;
          pc_match_count += 1.0;
          ++matches;
          peak_matched[index] = true;
        }
        ++n_theoretical_peaks;
      }
    }
    pc_MIC /= TIC;
    pc_MIC += pc_match_count;  // Morpheus score

    auto match_one_peak_z1 = [&](const double& theo_mz, float& score)
      {
        const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
        const Size index = si.nearest(theo_mz);
        if (exp_charges[index] == 1 && std::abs(theo_mz - mzs[index]) < max_dist_dalton && !peak_matched[index])
        {
          score += ints[index];
          ++matches;
          peak_matched[index] = true;
        }
        ++n_theoretical_peaks;
      };

    static const double imY = EmpiricalFormula("C8H10NO").getMonoWeight();
    static const double imW = EmpiricalFormula("C10H11N2").getMonoWeight();
    static const double imF = EmpiricalFormula("C8H10N").getMonoWeight();
    static const double imL = EmpiricalFormula("C5H12N").getMonoWeight();
    static const double imH = EmpiricalFormula("C5H8N3").getMonoWeight();
    static const double imC = EmpiricalFormula("C2H6NS").getMonoWeight();
    static const double imK1 = EmpiricalFormula("C5H13N2").getMonoWeight();
    static const double imP = EmpiricalFormula("C4H8N").getMonoWeight();
    static const double imQ = 101.0715;
    static const double imE = 102.0555;
    static const double imM = 104.0534;

    if (iip.Y) match_one_peak_z1(imY, im_MIC);
    if (iip.W) match_one_peak_z1(imW, im_MIC);
    if (iip.F) match_one_peak_z1(imF, im_MIC);
    if (iip.H) match_one_peak_z1(imH, im_MIC);
    if (iip.C) match_one_peak_z1(imC, im_MIC);
    if (iip.P) match_one_peak_z1(imP, im_MIC);
    if (iip.L) match_one_peak_z1(imL, im_MIC);
    if (iip.K) match_one_peak_z1(imK1, im_MIC);
    if (iip.M) match_one_peak_z1(imM, im_MIC);
    if (iip.Q) match_one_peak_z1(imQ, im_MIC);
    if (iip.E) match_one_peak_z1(imE, im_MIC);
    im_MIC /= TIC;

    err = Morph > 2 ? err : 2.0 * fragment_mass_tolerance * 1e-6 * 1000.0;

    const double p_random_match = 1e-3;
    modds = sc.matchOdds(n_theoretical_peaks, matches, p_random_match, [](size_t n, size_t m, double p) { return matchOddsScore_(n, m, p); });
  }

  // pre-selection of shifted ions for one fragment adduct mass. Only depends on peptide, spectrum and the total loss
  // matches, so it is shared by all precursor adducts and cross-linked nucleotides scored against the same spectrum.
  static size_t firstPassEntry_(
    const double fa_mass,
    const vector<double>& tb,
    const vector<double>& ty,
    const unsigned int max_z,
    const NuXLSpectrumIndex& si,
    const vector<uint8_t>& peak_matched_tl,
    const double fragment_mass_tolerance,
    const bool fragment_mass_tolerance_unit_ppm,
    NuXLScoringScratch& sc)
  {
    for (size_t k = 0; k != sc.fa_entries.size(); ++k) { if (sc.fa_entries[k].mass == fa_mass) return k; }
    const double diff2b = -27.994915;
    const size_t L = tb.size();
    NuXLScoringScratch::FirstPassEntry e{};
    e.mass = fa_mass;
    e.off = sc.fa_idx.size();
    sc.fa_idx.resize(e.off + NuXLScoringScratch::N_ION_TYPES * 2 * L, -1);
    // b-, a-, y-ions (pre-selection counts and peaks) and b-H2O, y-H2O, y-NH3 ions (peaks blocked with CONSIDER_AA_LOSSES)
    for (int type = 0; type != NuXLScoringScratch::N_ION_TYPES; ++type)
    {
      for (Size z = 1; z <= max_z; ++z)
      {
        uint32_t cnt = 0;
        int32_t* idx = &sc.fa_idx[e.off + (type * 2 + (z - 1)) * L];
        const bool is_y = (type == 2 || type == 4 || type == 5);
        for (Size i = (is_y ? 1 : 0); i < L; ++i) // shifted y-ions start at y2
        {
          double theo_mz;
          if (type == 0) theo_mz = (tb[i] + fa_mass + (z-1) * Constants::PROTON_MASS_U) / z;
          else if (type == 1) theo_mz = (tb[i] + fa_mass + diff2b + (z-1) * Constants::PROTON_MASS_U) / z;
          else if (type == 2) theo_mz = (ty[i] + fa_mass + (z-1) * Constants::PROTON_MASS_U) / z;
          else if (type == 3) theo_mz = (tb[i] + fa_mass + (-18.010565) + (z-1) * Constants::PROTON_MASS_U) / z;
          else if (type == 4) theo_mz = (ty[i] + fa_mass + (-18.010565) + (z-1) * Constants::PROTON_MASS_U) / z;
          else theo_mz = (ty[i] + fa_mass + (-17.026549) + (z-1) * Constants::PROTON_MASS_U) / z;
          const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
          const Size index = si.nearest(theo_mz);
          const Size exp_z = si.charge[index];
          const double abs_err_Da = std::abs(theo_mz - si.mz[index]);
          if (exp_z == z && abs_err_Da < max_dist_dalton)
          {
            idx[i] = (int32_t)index;
            if (!peak_matched_tl[index]) ++cnt;
          }
        }
        if (type < 3) e.cnt[type][z - 1] = cnt;
      }
    }
    sc.fa_entries.push_back(e);
    return sc.fa_entries.size() - 1;
  }

  static void scoreShiftedLadderIons_(
                        const NuXLFragmentAdductRegistry& registry,
                        const NuXLIndexedAdductList& adducts,
                        const vector<double>& partial_loss_template_z1_b_ions,
                        const vector<double>& partial_loss_template_z1_y_ions,
                        const double peptide_mass_without_NA,
                        const unsigned int pc_charge,
                        const ImmoniumIonsInPeptide& iip,
                        const double fragment_mass_tolerance,
                        const bool fragment_mass_tolerance_unit_ppm,
                        const NuXLSpectrumIndex& si,
                        NuXLScoringScratch& sc,
                        float& plss_hyperScore,
                        float& plss_MIC,
                        float& plss_Morph,
                        float& plss_err,
                        float& plss_modds,
                        float& plss_pc_MIC,
                        float& plss_im_MIC,
                        size_t& n_theoretical_peaks)
  {
    const vector<NuXLFragmentAdductDefinition>& partial_loss_modification = *adducts.fas;
    const vector<uint8_t>& peak_matched_tl = sc.peak_matched; // total loss matches (input of the pre-selection)
    vector<uint8_t>& peak_matched = sc.peak_matched_xl;
    std::vector<double>& intensity_sum = sc.intensity_xl;
    std::vector<double>& b_ions = sc.b_xl;
    std::vector<double>& y_ions = sc.y_xl;
    std::vector<double>& a_ions = sc.a_xl;
    const auto& mzs = si.mz;
    const auto& ints = si.intensity;
    const auto& exp_charges = si.charge;

    auto ambiguous_match = [&](const double& mz, const double z, const vector<vector<double>>* lists)->bool
    {
      if (lists != nullptr)
      {
        const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
        for (const auto& ml : *lists)
        { // for all blocked mass lists
          bool mass_list_matches{true};
          for (const double m : ml)
          { // for all masses in current mass list
            const Size index = si.nearest(mz - m * z);
            const double abs_err_Da = std::fabs(mz - m * z - mzs[index]);
            if (abs_err_Da >= max_dist_dalton) { mass_list_matches = false; break; }
          }
          if (mass_list_matches) { return true; }
        }
      }
      return false;
    };

    double dot_product(0.0), b_mean_err(0.0), y_mean_err(0.0);
    const Size N = intensity_sum.size(); // number of bonds = length of peptide - 1
    const Size L = partial_loss_template_z1_b_ions.size();
    size_t n_theoretical_XL_peaks(0);
    size_t matches(0);
    const unsigned int max_z = std::min(2U, static_cast<unsigned int>(pc_charge - 1));

    // find best matching adducts and charge (memoized pre-selection, assembled in the original b/a/y, z, adduct order)
    const size_t n_fa = partial_loss_modification.size();
    std::vector<size_t> entry_idx(n_fa);
    for (size_t f = 0; f != n_fa; ++f)
    {
      entry_idx[f] = firstPassEntry_(partial_loss_modification[f].mass, partial_loss_template_z1_b_ions, partial_loss_template_z1_y_ions,
                                     max_z, si, peak_matched_tl, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm, sc);
    }
    auto& matches_z_fa = sc.matches_z_fa;
    matches_z_fa.clear();
    for (int type = 0; type != 3; ++type)
    {
      for (Size z = 1; z <= max_z; ++z)
      {
        for (size_t f = 0; f != n_fa; ++f)
        {
          const size_t z_fa = sc.fa_entries[entry_idx[f]].cnt[type][z - 1];
          if (z_fa != 0) matches_z_fa.emplace_back(z_fa, z, &partial_loss_modification[f], adducts.ranks[f]);
        }
      }
    }
    // same comparison outcomes as comparing (count, z, NuXLFragmentAdductDefinition) tuples
    std::sort(matches_z_fa.begin(), matches_z_fa.end(), [](const auto& a, const auto& b)
        {
          if (get<0>(a) != get<0>(b)) return get<0>(a) > get<0>(b);
          if (get<1>(a) != get<1>(b)) return get<1>(a) > get<1>(b);
          return get<3>(a) > get<3>(b);
        });
    if (matches_z_fa.size() > 3) matches_z_fa.resize(3); // keep top 3 adducts (most peaks matched)

    auto peakIndices = [&](const NuXLFragmentAdductDefinition* fa, int type, Size z) -> const int32_t*
      {
        const auto& e = sc.fa_entries[entry_idx[fa - partial_loss_modification.data()]];
        return &sc.fa_idx[e.off + (type * 2 + (z - 1)) * L];
      };

    // match b-ions
    for (const auto& t : matches_z_fa)
    {
      const Size z = get<1>(t);
      const NuXLFragmentAdductDefinition& fa = *get<2>(t);
      const int32_t* idx = peakIndices(&fa, 0, z);
      n_theoretical_XL_peaks += L;
      for (Size i = 0; i < L; ++i)
      {
        if (idx[i] < 0) continue;
        const Size index = (Size)idx[i];
        if (!peak_matched[index])
        {
          const double theo_mz = (partial_loss_template_z1_b_ions[i] + fa.mass + (z-1) * Constants::PROTON_MASS_U) / z;
          double intensity = ints[index];
          b_mean_err += Math::getPPMAbs(mzs[index], theo_mz);
          dot_product += intensity;
          b_ions[i] += intensity;
          peak_matched[index] = true;
          matches++;
        }
      }
    }

    // match a-ions
    for (const auto& t : matches_z_fa)
    {
      const Size z = get<1>(t);
      const NuXLFragmentAdductDefinition& fa = *get<2>(t);
      const int32_t* idx = peakIndices(&fa, 1, z);
      n_theoretical_XL_peaks += L;
      for (Size i = 0; i < L; ++i)
      {
        if (idx[i] < 0) continue;
        const Size index = (Size)idx[i];
        if (!peak_matched[index])
        {
          double intensity = ints[index];
          dot_product += intensity;
          a_ions[i] += intensity;
          peak_matched[index] = true;
          matches++;
        }
      }
    }

    // match y-ions
    for (const auto& t : matches_z_fa)
    {
      const Size z = get<1>(t);
      const NuXLFragmentAdductDefinition& fa = *get<2>(t);
      const int32_t* idx = peakIndices(&fa, 2, z);
      n_theoretical_XL_peaks += partial_loss_template_z1_y_ions.size() - 1;
      for (Size i = 1; i < L; ++i)  // Note that we start at (i=1 -> y2) as trypsin would does not cut at cross-linking site
      {
        if (idx[i] < 0) continue;
        const Size index = (Size)idx[i];
        if (!peak_matched[index])
        {
          const double theo_mz = (partial_loss_template_z1_y_ions[i] + fa.mass + (z-1) * Constants::PROTON_MASS_U) / z;
          double intensity = ints[index];
          y_mean_err += Math::getPPMAbs(mzs[index], theo_mz);
          dot_product += intensity;
          y_ions[N-1 - i] += intensity;
          peak_matched[index] = true;
          matches++;
        }
      }
    }

#ifdef CONSIDER_AA_LOSSES
    // block peaks matching to AA related neutral losses so they don't get matched to NA shifts (b-H2O, y-H2O, y-NH3 of all adducts)
    for (int type = 3; type != NuXLScoringScratch::N_ION_TYPES; ++type)
    {
      for (Size z = 1; z <= max_z; ++z)
      {
        for (size_t f = 0; f != n_fa; ++f)
        {
          const int32_t* idx = peakIndices(&partial_loss_modification[f], type, z);
          for (Size i = 0; i < L; ++i)
          {
            if (idx[i] >= 0) { peak_matched[(Size)idx[i]] = true; }
          }
        }
      }
    }
#endif

    UInt y_ion_count(0), b_ion_count(0), a_ion_count(0);
    for (Size i = 0; i != b_ions.size(); ++i) { if (b_ions[i] > 0) { intensity_sum[i] += b_ions[i]; ++b_ion_count; } }
    for (Size i = 0; i != y_ions.size(); ++i) { if (y_ions[i] > 0) { intensity_sum[i] += y_ions[i]; ++y_ion_count; } }
    for (Size i = 0; i != a_ions.size(); ++i) { if (a_ions[i] > 0) { intensity_sum[i] += a_ions[i]; ++a_ion_count; } }

    const double& TIC = si.spec->getFloatDataArrays()[0][0];

    if (y_ion_count == 0 && b_ion_count == 0)
    {
      plss_hyperScore = 0;
      plss_MIC = 0;
      plss_Morph = 0;
      plss_err = fragment_mass_tolerance;
    }
    else
    {
      const double bFact = logfactorial_table_(b_ion_count);
      const double aFact = logfactorial_table_(a_ion_count);
      const double yFact = logfactorial_table_(y_ion_count);
      plss_hyperScore = std::log1p(dot_product) + yFact + bFact + aFact;
      plss_MIC = std::accumulate(intensity_sum.begin(), intensity_sum.end(), 0.0);
      for (auto& i : intensity_sum) { i /= TIC; } // scale intensity sum
      plss_MIC /= TIC;
      plss_Morph = b_ion_count + y_ion_count + plss_MIC;
      plss_err = (y_mean_err + b_mean_err)/(b_ion_count + y_ion_count);
    }

    // match (partially) shifted precusor ions z = 1..pc_charge
    double pc_match_count(0);
    for (double pc_loss : {0.0, -18.010565, -17.026548} ) // normal, loss of water, loss of ammonia
    {
      const double peptide_mass = peptide_mass_without_NA + pc_loss;
      for (Size z = 1; z <= pc_charge; ++z)
      {
        for (size_t f = 0; f != n_fa; ++f)
        {
          const NuXLFragmentAdductDefinition & fa = partial_loss_modification[f];
          const double theo_mz = (peptide_mass + fa.mass + z * Constants::PROTON_MASS_U) / z;
          const int name_id = adducts.name_ids[f];
          if (si.has_tag_for_fa_id[name_id] && ambiguous_match(theo_mz, z, registry.block_lists_by_name_id[name_id])) continue;
          const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
          const Size index = si.nearest(theo_mz);
          const double exp_mz = mzs[index];
          const Size exp_z = exp_charges[index];
          const double abs_err_Da = std::abs(theo_mz - exp_mz);
          if (exp_z == z && abs_err_Da < max_dist_dalton && !peak_matched[index])
          {
            const double intensity = ints[index];
            plss_pc_MIC += intensity;
            pc_match_count += 1.0;
            peak_matched[index] = true;
            matches++;
          }
          ++n_theoretical_XL_peaks;
        }
      }
    }
    plss_pc_MIC /= TIC;
    plss_pc_MIC += pc_match_count; // Morpheus score

    // match shifted immonium ions
    auto match_one_peak_z1 = [&](const double& theo_mz, float& score)
      {
        const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? theo_mz * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
        const Size index = si.nearest(theo_mz);
        if (exp_charges[index] == 1 && std::abs(theo_mz - mzs[index]) < max_dist_dalton && !peak_matched[index])
        {
          score += ints[index];
          peak_matched[index] = true;
        }
      };

    static const double imY = EmpiricalFormula("C8H10NO").getMonoWeight();
    static const double imW = EmpiricalFormula("C10H11N2").getMonoWeight();
    static const double imF = EmpiricalFormula("C8H10N").getMonoWeight();
    static const double imH = EmpiricalFormula("C5H8N3").getMonoWeight();
    static const double imC = EmpiricalFormula("C2H6NS").getMonoWeight();
    static const double imP = EmpiricalFormula("C4H8N").getMonoWeight();
    static const double imL = EmpiricalFormula("C5H12N").getMonoWeight();
    static const double imK1 = EmpiricalFormula("C5H13N2").getMonoWeight();
    static const double imK2 = EmpiricalFormula("C5H10N1").getMonoWeight();
    static const double imQ = 101.0715;
    static const double imE = 102.0555;
    static const double imM = 104.0534;
    static const double imM_star = EmpiricalFormula("CH5S").getMonoWeight();

    for (const NuXLFragmentAdductDefinition & fa : partial_loss_modification)
    {
      if (iip.Y) match_one_peak_z1(imY + fa.mass, plss_im_MIC);
      if (iip.W) match_one_peak_z1(imW + fa.mass, plss_im_MIC);
      if (iip.F) match_one_peak_z1(imF + fa.mass, plss_im_MIC);
      if (iip.H) match_one_peak_z1(imH + fa.mass, plss_im_MIC);
      if (iip.C) match_one_peak_z1(imC + fa.mass, plss_im_MIC);
      if (iip.P) match_one_peak_z1(imP + fa.mass, plss_im_MIC);
      if (iip.L) match_one_peak_z1(imL + fa.mass, plss_im_MIC);
      if (iip.K)
      {
        match_one_peak_z1(imK1 + fa.mass, plss_im_MIC);
        match_one_peak_z1(imK2 + fa.mass, plss_im_MIC);
      }
      if (iip.M)
      {
        match_one_peak_z1(imM + fa.mass, plss_im_MIC);
        match_one_peak_z1(imM_star + fa.mass, plss_im_MIC);
      }
      if (iip.Q) match_one_peak_z1(imQ + fa.mass, plss_im_MIC);
      if (iip.E) match_one_peak_z1(imE + fa.mass, plss_im_MIC);
    }
    plss_im_MIC /= TIC;

    assert(n_theoretical_XL_peaks != 0);
    const double p_random_match = 1e-3;
    plss_modds = sc.matchOdds(n_theoretical_XL_peaks, matches, p_random_match, [](size_t n, size_t m, double p) { return matchOddsScore_(n, m, p); });
    n_theoretical_peaks += n_theoretical_XL_peaks;
  }

  // De novo tagger
  class OpenNuXLTagger
  {
    public:

    // initialize tagger with minimum/maximum tag length and +- tolerance ppm
  explicit OpenNuXLTagger(float tol = 0.05, size_t min_tag_length = 0, size_t max_tag_length = 65535)
  {
    tol_ = tol;
    min_tag_length_ = min_tag_length;
    max_tag_length_ = max_tag_length;
    const std::set<const Residue*> aas = ResidueDB::getInstance()->getResidues("Natural19WithoutI");
    for (const auto& r : aas)
    {
      const char letter = r->getOneLetterCode()[0]; 
      const float mass = r->getMonoWeight(Residue::Internal);
      mass2aa[mass] = letter;
#ifdef DEBUG_OPENNUXL_TAGGER
      OPENMS_LOG_INFO << "Mass: " << mass << "\t" << letter << endl; 
#endif
    }

    min_gap_ = mass2aa.begin()->first - tol;
    max_gap_ = mass2aa.rbegin()->first + tol;

#ifdef DEBUG_OPENNUXL_TAGGER
    TheoreticalSpectrumGenerator test;
    auto param = test.getParameters();
    param.setValue("add_first_prefix_ion", "true");
    param.setValue("add_abundant_immonium_ions", "false"); // we add them manually for charge 1
    param.setValue("add_precursor_peaks", "true");
    param.setValue("add_all_precursor_charges", "false"); // we add them manually for every charge
    param.setValue("add_metainfo", "false");
    param.setValue("add_a_ions", "false");
    param.setValue("add_b_ions", "true");
    param.setValue("add_c_ions", "false");
    param.setValue("add_x_ions", "false");
    param.setValue("add_y_ions", "true");
    param.setValue("add_z_ions", "false");
    test.setParameters(param);
    MSSpectrum test_s;
    test.getSpectrum(test_s, AASequence::fromString("TESTPEPTIDE"), 1, 1); 
    OPENMS_LOG_INFO << "should be ESTPEPTIDE:" << getLongestTag(test_s) << endl; 
#endif
  }

    void getTag(const std::vector<float>& mzs, std::set<std::string>& tags) const 
    {
      // start peak
      if (min_tag_length_ > mzs.size()) return; // avoid segfault
    
      std::string tag;
      for (size_t i = 0; i < mzs.size() - min_tag_length_; ++i)
      {
        getTag_(tag, mzs, i, tags);
        tag.clear();
      }
    }

    // generate tags from mass vector @mzs using the standard residues in ResidueDB
    void getTag(const MSSpectrum& spec, std::set<std::string>& tags) const
    {
      const size_t N = spec.size();
      if (N < min_tag_length_) { return; }
      // copy to float vector (speed)
      std::vector<float> mzs;
      mzs.reserve(N);
      for (auto const& p : spec) { mzs.push_back(p.getMZ()); }
      getTag(mzs, tags); 
    }

    // generate tags from mass vector @mzs using the standard residues in ResidueDB
    std::string getLongestTag(const MSSpectrum& spec) const
    {
      std::set<std::string> tags;
      getTag(spec, tags);
      if (tags.empty()) return "";
      //cout << "Ntags:" << tags.size() << endl;
      //for (const auto & s: tags) { cout << s << endl; }
      const auto longest = std::max_element(tags.cbegin(), tags.cend(),
        [](const std::string& lhs, const std::string& rhs) { return lhs.size() < rhs.size(); });
      //cout << "longest:" << *longest << endl;
      return *longest;
    }

    // note: this is much more efficient
    size_t getLongestTagLength(const MSSpectrum& spec) const
    {
      // simple DP to detect longest tag
      const size_t N = spec.size();
      if (N < 2) return 0;
      std::vector<float> mzs;
      mzs.reserve(N);
      for (auto const& p : spec) { mzs.push_back(p.getMZ()); }
      std::vector<size_t> max_tag(N, 0); // maximum tag length up to this peak
      size_t longest_tag = 0;
      for (size_t i = 0; i < N - 1; ++i)
      {
        for (size_t k = i + 1; k < N; ++k)
        {
          const double gap = mzs[k] - mzs[i];
          if (gap > max_gap_) { break; }
          const char aa = getAAByMass_(gap);
          if (aa == ' ') { continue; } // can't extend tag to k-th peak
          if (max_tag[k] < max_tag[i] + 1) // check if we found a longer tag to k-th peak
          {
            ++max_tag[k]; // update longest tag to this peak
            if (longest_tag < max_tag[k]) { longest_tag = max_tag[k]; }
          }
        }
      }
      return longest_tag;
    }

    private:
      float min_gap_; // will be set to smallest residue mass in ResidueDB
      float max_gap_; // will be set to highest residue mass in ResidueDB
      float tol_; // < tolerance
      size_t min_tag_length_; // < minimum tag length
      size_t max_tag_length_; // < maximum tag length
      std::map<float, char> mass2aa;

      char getAAByMass_(float m) const
      {
        // fast check for border cases
        if (m < min_gap_ || m > max_gap_) return ' ';
        auto left = mass2aa.lower_bound(m - tol_);
        //if (left == mass2aa.end()) return ' '; // cannot happen, since we checked boundaries above
        if (fabs(left->first - m) < tol_) return left->second; 
        return ' ';
      }        

    void getTag_(std::string & tag, const std::vector<float>& mzs, const size_t i, std::set<std::string>& tags) const
    {
      const size_t N = mzs.size();
      size_t j = i + 1;
      // recurse for all peaks in distance < max_gap
      while (j < N) 
      {
        if (tag.size() == max_tag_length_) { return; } // maximum tag size reached? - continue with next parent

        const float gap = mzs[j] - mzs[i];
        if (gap > max_gap_) { return; } // already too far away - continue with next parent
        const char aa = getAAByMass_(gap);
#ifdef DEBUG_OPENNUXL_TAGGER
        OPENMS_LOG_INFO << i << "\t" << j << "\t" << mzs[i] << "\t" << mzs[j] << "\t" << gap << "\t'" << aa << "'" << endl;
#endif
      
        if (aa == ' ') { ++j; continue; } // can't extend tag
        tag += aa;
        getTag_(tag, mzs, j, tags);
        if (tag.size() >= min_tag_length_) tags.insert(tag);
        tag.pop_back();  // remove last char
        ++j;
      }         
    }
  };
  struct RankScores
  {
    double explained_peak_fraction = 0.0;
    size_t explained_peaks = 0;
    double wTop50 = 0.0;
  };

/*
  class SmallestElements
  {
  private:
    int max_size_;
  public:
    priority_queue<size_t, std::vector<size_t>, std::greater<size_t>> pq;
    explicit SmallestElements(size_t size): 
      max_size_(size)
    {
    }

    void tryAdd(size_t v)
    {
       if ((int)pq.size() < max_size_)
       {
         pq.push(v);
         return;
       }
       if (v < pq.top())
       {
         pq.pop(); //get rid of the root
         pq.push(v); //priority queue will automatically restructure
       }
    }
  };
*/

  // fraction of explained peaks and number of unexplained peaks more intense than the average explained peak
  static RankScores rankScores_(const NuXLSpectrumIndex& si, const vector<uint8_t>& peak_matched)
  {
    const size_t n = si.mz.size();
    if (n == 0) return {0.0, 0, 1e10};
    const double matched = std::accumulate(peak_matched.begin(), peak_matched.begin() + n, 0);
    if (matched == 0) return {0.0, 0, 1e10};
    RankScores r;
    double avg_int{};
    size_t n_unexplained_greater_avg{};
    for (size_t i = 0; i != n; ++i)
    {
      if (peak_matched[i]) avg_int += si.intensity[i] / matched;
    }
    for (size_t i = 0; i != n; ++i)
    {
      if (peak_matched[i] == false && si.intensity[i] > avg_int) ++n_unexplained_greater_avg;
    }
    r.wTop50 = n_unexplained_greater_avg;
    r.explained_peaks = matched;
    r.explained_peak_fraction = matched / (double)n;
    return r;
  }
/*
  RankScores rankScores_(const MSSpectrum& spectrum, vector<bool> peak_matched)
  {
    double matched = std::accumulate(peak_matched.begin(), peak_matched.end(), 0);
    SmallestElements top7ranks(7);
    RankScores r;
    for (size_t i = 0; i != peak_matched.size(); ++i)
    {
      if (!peak_matched[i]) 
      {
        continue;
      }
      else
      { 
        const double rank = 1 + spectrum.getIntegerDataArrays()[NuXLConstants::IA_RANK_INDEX][i]; // ranks start at 0 -> add 1
        r.rp += 1.0/matched * log((double)rank);
        top7ranks.tryAdd(rank);         
      }
    }

    size_t median = peak_matched.size() / 2; // init to number of peaks / 2
    for (size_t i = 1; i <= 4;  ++i)
    {
      if (top7ranks.pq.empty()) break;
      median = top7ranks.pq.top();
      top7ranks.pq.pop();
    }
    r.wTop50 = median;
    r.rp = exp(r.rp - 1.0 / matched * lgamma(matched+1)); // = rp / lowest possible rp given number of matches
    return r;
  }
*/

  static map<std::string, vector<vector<double>>> fragment_adduct2block_if_masses_present;


  static set<double> getSetOfAdductMasses(const NuXLParameterParsing::NucleotideToFragmentAdductMap &  nucleotide_to_fragment_adducts)
  {
    set<double> adduct_mass;
    for (const auto & p : nucleotide_to_fragment_adducts)
    {
      for (const auto & fa : p.second)
      {
        adduct_mass.insert(fa.mass);
      }
    }
    return adduct_mass;
  }

  static map<double, map<const Residue*, double>> getMapAAPlusAdductMass(const set<double>& adduct_mass,
    const std::string& debug_file)
  {
    map<double, map<const Residue*, double>> aa_plus_adduct_mass;
    auto residues = ResidueDB::getInstance()->getResidues("Natural19WithoutI");

    for (const double d : adduct_mass)
    { // for every fragment adduct mass
      for (const Residue* r : residues)
      { // calculate mass of adduct bound to an internal residue
        double m = d + r->getMonoWeight(Residue::Internal);
        aa_plus_adduct_mass[m][r] = d; // mass, residue, shift mass
      }
    }
    // add mass shits of plain residues (= no adduct)
    for (const Residue* r : residues)
    {
      double m = r->getMonoWeight(Residue::Internal);
      aa_plus_adduct_mass[m][r] = 0;
    }

    if (!debug_file.empty())
    {
      // output ambiguous masses
      ofstream of;
      of.open(to_path(debug_file));
      of << "Ambiguous residues (+adduct) masses that exactly match to other masses." << endl;
      of << "Total\tResidue\tAdduct" << endl;
      for (auto& m : aa_plus_adduct_mass)
      {
        double mass = m.first;
        if (m.second.size() == 1) continue; 
        // more than one residue / adduct registered for that mass
        for (auto& a : m.second)
        {
          of << mass << "\t" << a.first->getOneLetterCode() << "\t" << a.second << "\n";
        }
      }
      of.close(); 

      // Calculate background statistics on shifts
      OPENMS_LOG_DEBUG << "mass\tresidue\tshift:" << endl;
      for (const auto& mra : aa_plus_adduct_mass)
      {
        double m = mra.first;
        const map<const Residue*, double>& residue2adduct = mra.second;
        for (auto& r2a : residue2adduct)
        {
          OPENMS_LOG_DEBUG << m << "\t" << r2a.first->getOneLetterCode() << "\t" << r2a.second << endl;
        }
      }
    }

    return aa_plus_adduct_mass;
  }

  static map<double, set<std::string>> getAdductMass2Name(const NuXLParameterParsing::NucleotideToFragmentAdductMap&  nucleotide_to_fragment_adducts)
  {
    map<double, set<std::string>> adduct_mass2adduct_names;
    for (const auto & p : nucleotide_to_fragment_adducts)
    {
      for (const auto & fa : p.second)
      {
        adduct_mass2adduct_names[fa.mass].insert(fa.name);
      }
    }
    return adduct_mass2adduct_names;
  }

  static map<double, map<const Residue*, std::string>> getMapAAPlusAdductMassToResidueToAdductName(const NuXLParameterParsing::NucleotideToFragmentAdductMap& nucleotide_to_fragment_adducts)
  {
    map<double, map<const Residue*, std::string>> res_adduct_mass2residue2adduct;
    auto residues = ResidueDB::getInstance()->getResidues("Natural19WithoutI");

    for (const auto & p : nucleotide_to_fragment_adducts)
    {
      for (const auto & fa : p.second)
      {
        for (const Residue* r : residues)
        {
          double m = fa.mass + r->getMonoWeight(Residue::Internal); // mass of residue + fragment adduct
          res_adduct_mass2residue2adduct[m][r] = fa.name; // e.g. 432.1->'L'->'U-H2O'  
        }
      }
    }
    return res_adduct_mass2residue2adduct;
  }

  static void getTagToAdduct(
    const NuXLParameterParsing::NucleotideToFragmentAdductMap& nucleotide_to_fragment_adducts, 
    map<std::string, set<std::string>>& tag2ADs, 
    unordered_map<std::string, unordered_set<std::string>>& ADs2tag,
    const double fragment_mass_tolerance,
    const bool fragment_mass_tolerance_unit_ppm)
  {
    // create map from adduct mass to adduct name (e.g., "U-H2O")
    map<double, set<std::string>> adduct_mass2adduct_names = getAdductMass2Name(nucleotide_to_fragment_adducts);

    // create map from residue + adduct to residue to adduct names
    map<double, map<const Residue*, std::string>> res_adduct_mass2residue2adduct = getMapAAPlusAdductMassToResidueToAdductName(nucleotide_to_fragment_adducts);

    auto residues = ResidueDB::getInstance()->getResidues("Natural19WithoutI");

    // check if 2 AA match 1AA + adduct 
    for (const Residue* a : residues)
    {
      double am = a->getMonoWeight(Residue::Internal);
      for (const Residue* b : residues)
      { // for all pairs of residues
        double bm = b->getMonoWeight(Residue::Internal);
        const double abmass = am + bm;
        // take 1000 Da as reference mass so we get meaningful Da from ppm
        const float tolerance = fragment_mass_tolerance_unit_ppm ? Math::ppmToMass(fragment_mass_tolerance, abmass + 1000.0) : fragment_mass_tolerance;

        // find all (shifted/normal) residues that match to an observed shift
        auto left = res_adduct_mass2residue2adduct.lower_bound(abmass - tolerance);
        auto right = res_adduct_mass2residue2adduct.upper_bound(abmass + tolerance);
        for (; left != right; ++left)
        { // found at least one AA + adduct mass that matches to A+B mass
          auto& residues2adductname = left->second;
          const std::string& A = a->getOneLetterCode();
          const std::string& B = b->getOneLetterCode();
          std::string tag = A+B;
          // sort AA tag because there is no difference between e.g., "AB" or "BA" 
          std::sort(tag.begin(), tag.end());
          for (auto& r2s : residues2adductname)
          {
            const std::string& adduct_name = r2s.second;
            OPENMS_LOG_DEBUG << abmass << ":" << tag << "=" << r2s.first->getOneLetterCode() << "+" << adduct_name << endl;
            tag2ADs[tag].insert(adduct_name);
            ADs2tag[adduct_name].insert(tag);
            vector<double> list;
            list.push_back(am);        
            list.push_back(bm);
            // for every fragment adduct name, store amino acid masses that that would also match     
            fragment_adduct2block_if_masses_present[adduct_name].push_back(list);
          }
        }      
      }
    }

    // 2 AA vs adduct (e.g., is it 2 AA or is a fragment ion observed both with and without adduct)
    for (const Residue* a : residues)
    {
      double am = a->getMonoWeight(Residue::Internal);
      for (const Residue* b : residues)
      {
        double bm = b->getMonoWeight(Residue::Internal);
        const double abmass = am + bm;

        // take 1000 Da as reference mass so we get meaningful Da from ppm
        const float tolerance = fragment_mass_tolerance_unit_ppm ? Math::ppmToMass(fragment_mass_tolerance, abmass  + 1000.0) : fragment_mass_tolerance;

        auto left = adduct_mass2adduct_names.lower_bound(abmass - tolerance);
        auto right = adduct_mass2adduct_names.upper_bound(abmass + tolerance);
        for (; left != right; ++left)
        { // found at least one adduct mass that matches to A+B mass
          const std::string& A = a->getOneLetterCode();
          const std::string& B = b->getOneLetterCode();
          std::string tag = A+B;
          // sort AA tag because there is no difference between e.g., "AB" or "BA" 
          std::sort(tag.begin(), tag.end());
          for (auto& adduct_name : left->second)
          {
            OPENMS_LOG_DEBUG << (am + bm) << ":" << tag << "=" << adduct_name << endl;
            tag2ADs[tag].insert(adduct_name);
            ADs2tag[adduct_name].insert(tag);
            vector<double> list;
            list.push_back(am);        
            list.push_back(bm);        
            fragment_adduct2block_if_masses_present[adduct_name].push_back(list);
          }
        }      
      }
    }

    // The bad cases where one AA matches to one AA + adduct or even one AA to adduct
    // This is expected to happy quite a bit in real data.
    // 1 (heavy) AA vs 1 (light) AA + adduct 
    for (const Residue* a : residues)
    {
      double am = a->getMonoWeight(Residue::Internal);

      // take 1000 Da as reference mass so we get meaningful Da from ppm
      const float tolerance = fragment_mass_tolerance_unit_ppm ? Math::ppmToMass(fragment_mass_tolerance, am  + 1000.0) : fragment_mass_tolerance;

      // find all (shifted/normal) residues that match to an observed shift
      auto left = res_adduct_mass2residue2adduct.lower_bound(am - tolerance);
      auto right = res_adduct_mass2residue2adduct.upper_bound(am + tolerance);
      for (; left != right; ++left)
      { // at least one AA matches another AA + adduct mass
        auto& residues2adductname = left->second;
        const std::string& A = a->getOneLetterCode();
        for (auto& r2s : residues2adductname)
        {
          const std::string& adduct_name = r2s.second;
          OPENMS_LOG_DEBUG<< am << ":" << A << "=" << r2s.first->getOneLetterCode() << "+" << adduct_name << endl;
          tag2ADs[A].insert(adduct_name);
          ADs2tag[adduct_name].insert(A);
          vector<double> list;
          list.push_back(am);        
          fragment_adduct2block_if_masses_present[adduct_name].push_back(list);
        }
      }
    }

    // 1 AA vs adduct (e.g., worst case an AA matches to an adduct)
    for (const Residue* a : residues)
    {
      double am = a->getMonoWeight(Residue::Internal);

      // take 1000 Da as reference mass so we get meaningful Da from ppm
      const float tolerance = fragment_mass_tolerance_unit_ppm ? Math::ppmToMass(fragment_mass_tolerance, am  + 1000.0) : fragment_mass_tolerance;

      auto left = adduct_mass2adduct_names.lower_bound(am - tolerance);
      auto right = adduct_mass2adduct_names.upper_bound(am + tolerance);
      for (; left != right; ++left)
      { // at least one adduct mass matches another AA
        const std::string& A = a->getOneLetterCode();
        for (auto& adduct_name : left->second)
        {
          OPENMS_LOG_DEBUG << am << ":" << A << "=" << adduct_name << endl;
          tag2ADs[A].insert(adduct_name);
          ADs2tag[adduct_name].insert(A);
          vector<double> list;
          list.push_back(am);        
          fragment_adduct2block_if_masses_present[adduct_name].push_back(list);
        }
      }      
    }
  }

  static void calculateAATagsOfLength1and2(MSExperiment& exp, const map<std::string, set<std::string>>& tag2ADs)
  {
    // precalculate AA tags of length 1-2nt and store potential conflicting adducts in the spectrum meta data
    OpenNuXLTagger tagger(0.03,1,2); // calculate tags of length 1-2nt
#pragma omp parallel for schedule(dynamic, 16)
    for (SignedSize spec_index = 0; spec_index < (SignedSize)exp.size(); ++spec_index)
    {
      MSSpectrum& spec = exp[spec_index];
      if (spec.getMSLevel() != 2) continue;
      std::set<std::string> tags;
      tagger.getTag(spec, tags);
      spec.getStringDataArrays().push_back({});
      for (std::string s : tags) // map tag to ambiguous fragment adduct and store
      {
        std::sort(s.begin(), s.end());          
        if (const auto it = tag2ADs.find(s); it != tag2ADs.end()) 
        {
          for (const auto& ad : it->second)
          {
            spec.getStringDataArrays().back().push_back(ad); // store adduct name
          }
        }
      }
    } 
  }
  
  static void getAdductAndAAPlusAdductMassCountsFromSpectra(
    const NuXLParameterParsing::NucleotideToFragmentAdductMap& nucleotide_to_fragment_adducts, 
    MSExperiment& exp,
    map<double, size_t>& adduct_mass_count,
    map<double, size_t>& aa_plus_adduct_mass_count,    
    const double fragment_mass_tolerance,
    const bool fragment_mass_tolerance_unit_ppm,
    std::string debug_file)
  {
    // create the set of all fragment adduct masses
    set<double> adduct_mass = getSetOfAdductMasses(nucleotide_to_fragment_adducts);
    
    // create map from residue+adduct mass shift to residue + adduct (including no adduct (!))
    // e.g. allows checking if an observed mass shift could be induced by a cross-linked fragment

    map<double, map<const Residue*, double> > aa_plus_adduct_mass = getMapAAPlusAdductMass(adduct_mass, debug_file);

    // sorted masses as flat arrays (same lower_bound / upper_bound results as on the set / map)
    const vector<double> adduct_masses(adduct_mass.begin(), adduct_mass.end());
    vector<double> aa_plus_adduct_masses;
    aa_plus_adduct_masses.reserve(aa_plus_adduct_mass.size());
    for (const auto& m : aa_plus_adduct_mass) { aa_plus_adduct_masses.push_back(m.first); }
    const double max_aa_plus_adduct_mass = aa_plus_adduct_masses.empty() ? 0.0 : aa_plus_adduct_masses.back();

    // std::lower_bound / std::upper_bound, resumed from the result of the previous query. The queried shifts grow
    // with the second peak of a pair, so this only moves a few positions per query (exact for any query order).
    auto lowerBoundFrom = [](const vector<double>& v, size_t p, const double x)
    {
      while (p < v.size() && v[p] < x) { ++p; }
      while (p > 0 && v[p - 1] >= x) { --p; }
      return p;
    };
    auto upperBoundFrom = [](const vector<double>& v, size_t p, const double x)
    {
      while (p < v.size() && v[p] <= x) { ++p; }
      while (p > 0 && v[p - 1] > x) { --p; }
      return p;
    };

#pragma omp parallel
    {
    // counts of this thread, by position in adduct_masses / aa_plus_adduct_masses (merged below)
    vector<size_t> thread_adduct_mass_count(adduct_masses.size(), 0);
    vector<size_t> thread_aa_plus_adduct_mass_count(aa_plus_adduct_masses.size(), 0);

#pragma omp for schedule(dynamic, 16)
    for (SignedSize spec_index = 0; spec_index < (SignedSize)exp.size(); ++spec_index)
    {
      MSSpectrum& spec = exp[spec_index];
      if (spec.getMSLevel() != 2 || spec.empty()) continue;
      // faster
      vector<double> mzs;
      vector<double> charges;
      for (auto const& p : spec) { mzs.push_back(p.getMZ()); }
      for (auto const& p : spec.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX]) { charges.push_back(p); }
 
      size_t match(0);
      size_t in_mass_range(0);

      // for all fragment peak pairs of matching charge
      for (Size i = 0; i != mzs.size(); ++i)
      {
        size_t left = 0;
        for (Size j = i+1; j < mzs.size(); ++j)
        {
          if (charges[i] != charges[j]) continue;

          double m = mzs[j];
          double dm = m - mzs[i];

          const float tolerance = fragment_mass_tolerance_unit_ppm ? Math::ppmToMass(fragment_mass_tolerance, m) : fragment_mass_tolerance;

          double mass_delta = dm * charges[i];

          // dm already so large that I can't match to largest adduct_mass anymore? done
          if (adduct_masses.empty() || mass_delta > adduct_masses.back() + tolerance) break;

          left = lowerBoundFrom(adduct_masses, left, mass_delta - tolerance);

          if (left == adduct_masses.size()) continue; // not found

          ++in_mass_range; // mass range of all adduct masses TODO: improve?

          // count if distance matches to adduct mass
          if (fabs(adduct_masses[left] - mass_delta) < tolerance )
          {
            ++match;
            ++thread_adduct_mass_count[left]; // note: potentially dangerous because of floating point precision
          }
        } 
      } 

      // count how often a shift matches a residue + adduct mass (including mass 0 for unmodified residue)
      size_t aa_plus_adduct_in_mass_range(0);
      
      for (Size i = 0; i != mzs.size(); ++i)
      {
        size_t left = 0, right = 0;
        for (Size j = i+1; j < mzs.size(); ++j)
        {
          double m =  mzs[j];
          double dm = m - mzs[i];

          const float tolerance = fragment_mass_tolerance_unit_ppm ? Math::ppmToMass(fragment_mass_tolerance, m) : fragment_mass_tolerance;

          // peaks are sorted, so the shift (dm * charge of peak i) minus the tolerance only grows with j:
          // once it exceeds the largest residue + adduct mass, no later peak can match either
          // (the margin covers the float rounding of the tolerance)
          if ((dm * charges[i]) - tolerance > max_aa_plus_adduct_mass + 1e-3) break;

          if (charges[i] != charges[j]) continue;

          // find all (shifted/normal) residues that match to an observed shift
          left = lowerBoundFrom(aa_plus_adduct_masses, left, (dm * charges[i]) - tolerance);
          right = upperBoundFrom(aa_plus_adduct_masses, right, (dm * charges[i]) + tolerance);
          for (size_t k = left; k < right; ++k)
          {
            ++aa_plus_adduct_in_mass_range;
            if (fabs(aa_plus_adduct_masses[k] - (dm * charges[i])) < tolerance )
            {
              ++thread_aa_plus_adduct_mass_count[k];
            }
          }
        } 
      } 

      spec.getFloatDataArrays().resize(3);
      spec.getFloatDataArrays()[2].resize(1);
//      spec.getFloatDataArrays()[2][0] = (double)match / (double)in_mass_range;  // TODO: this doesn't seem to normalize well for noise etc.
      spec.getFloatDataArrays()[2][0] = matchOddsScore_((double)in_mass_range, (double)match, 1e-3);  // count all in mass range as trial, match as success, p=0.001
      spec.getFloatDataArrays()[2].setName("nucleotide_mass_tags");
    }

#pragma omp critical (nuxl_mass_count_merge)
    {
      for (size_t k = 0; k != adduct_masses.size(); ++k)
      {
        if (thread_adduct_mass_count[k] != 0) { adduct_mass_count[adduct_masses[k]] += thread_adduct_mass_count[k]; }
      }
      for (size_t k = 0; k != aa_plus_adduct_masses.size(); ++k)
      {
        if (thread_aa_plus_adduct_mass_count[k] != 0) { aa_plus_adduct_mass_count[aa_plus_adduct_masses[k]] += thread_aa_plus_adduct_mass_count[k]; }
      }
    }
    } // end of parallel region

    // reformat to get: amino acid, mass, count statistics for spectra
    map<const Residue*, map<double, size_t>> aa2mass2count;
    for (const auto& mc : aa_plus_adduct_mass_count)
    {
      double mass = mc.first;
      size_t count = mc.second;

      auto it = aa_plus_adduct_mass.lower_bound(mass - 1e-6); // "exact" match
      if (it == aa_plus_adduct_mass.end()) continue;

      const map<const Residue*, double>& residue2adduct = it->second;
      for (auto& r2a : residue2adduct)
      {
        const Residue* residue = r2a.first;
        std::string name = residue->getName();
        aa2mass2count[residue][mass] = count;
      }
    }

    for (const auto& aa2 : aa2mass2count)
    {
      auto& mass2count = aa2.second;
      for (const auto& m2c : mass2count)
      {
        double current_mass = m2c.first;
        size_t current_residue_count = m2c.second;
        if (!debug_file.empty())
        {
          OPENMS_LOG_DEBUG << aa2.first->getName() << "\t" << current_mass << "\t" << current_residue_count << endl; // aa, mass, count  
        }
      }
    }

    if (!debug_file.empty())
    {
      OPENMS_LOG_DEBUG << "Normalized counts per residue:" << endl;
      for (const auto& aa2 : aa2mass2count)
      {
        auto& mass2count = aa2.second;
        for (const auto& m2c : mass2count)
        {
          // normalize by counts
          double current_mass = m2c.first;
          size_t current_residue_count = m2c.second;
          size_t unmodified_residue_count = mass2count.begin()->second;
          double frequency_normalized = (double)current_residue_count / unmodified_residue_count;
          OPENMS_LOG_DEBUG << aa2.first->getName() << "\t" << current_mass << "\t" << frequency_normalized << endl; // aa mass count
        }
      }
    }

    OPENMS_LOG_DEBUG << "Distinct residue + adduct masses (including residues without shift): " << aa_plus_adduct_mass_count.size() << endl; 
  }

  static void calculateIntensityRanks(MSExperiment& exp)
  {
    OPENMS_LOG_INFO << "Calculating ranks..." << endl;
    for (auto & spec : exp)
    {
      if (spec.getMSLevel() != 2) continue;

      // initialize original index locations
      vector<size_t> idx(spec.size());
      std::iota(idx.begin(), idx.end(), 0);
        
      // sort indexes based on comparing intensity values (0 = highest intensity)
      sort(idx.begin(), idx.end(),
        [&spec](size_t i1, size_t i2) { return spec[i1].getIntensity() > spec[i2].getIntensity(); });

      spec.getIntegerDataArrays().resize(NuXLConstants::IA_RANK_INDEX + 1);
      spec.getIntegerDataArrays()[NuXLConstants::IA_RANK_INDEX].clear();
      for (int rank : idx) { spec.getIntegerDataArrays()[NuXLConstants::IA_RANK_INDEX].push_back(rank); }
      spec.getIntegerDataArrays()[NuXLConstants::IA_RANK_INDEX].setName("intensity_rank");
    }
    OPENMS_LOG_INFO << " done!" << endl;
  }

  static void calculateLongestAASequenceTag(MSExperiment& exp)
  {
    OPENMS_LOG_INFO << "Calculating longest mass tags..." << endl;
    OpenNuXLTagger tagger(0.03, 3);
#pragma omp parallel for schedule(dynamic, 16)
    for (SignedSize spec_index = 0; spec_index < (SignedSize)exp.size(); ++spec_index)
    {
      MSSpectrum& spec = exp[spec_index];
      if (spec.getMSLevel() != 2) continue;
      spec.getIntegerDataArrays().resize(NuXLConstants::IA_DENOVO_TAG_INDEX + 1);
      spec.getIntegerDataArrays()[NuXLConstants::IA_DENOVO_TAG_INDEX].resize(1);
      spec.getIntegerDataArrays()[NuXLConstants::IA_DENOVO_TAG_INDEX][0] = 0;
      #ifdef CALCULATE_LONGEST_TAG
      size_t longest_tag = tagger.getLongestTagLength(spec);
      spec.getIntegerDataArrays()[NuXLConstants::IA_DENOVO_TAG_INDEX][0] = longest_tag; 
      //spec.getIntegerDataArrays()[NuXLConstants::IA_DENOVO_TAG_INDEX][0] = tagger.getLongestTag(spec).size(); // slow
      #endif
      spec.getIntegerDataArrays()[NuXLConstants::IA_DENOVO_TAG_INDEX].setName("longest_tag");
    }
    OPENMS_LOG_INFO << " done!" << endl;
  }

  void calculateNucleotideTags_(PeakMap& exp, 
    const double fragment_mass_tolerance, 
    const bool fragment_mass_tolerance_unit_ppm,
    const NuXLParameterParsing::NucleotideToFragmentAdductMap& nucleotide_to_fragment_adducts)
  {
    // check for theoretically ambiguous fragment shifts: AA tags of length 1-2 without adduct that match to two AA + adduct, one AA + adduct, just an adduct
    map<std::string, set<std::string>> tag2ADs; // AA tags that match adduct names in mass
    unordered_map<std::string, unordered_set<std::string>> ADs2tag;
    getTagToAdduct(nucleotide_to_fragment_adducts, tag2ADs, ADs2tag, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm);

    // calculate and annotate in stringdataarray
    calculateAATagsOfLength1and2(exp, tag2ADs);

    // similar to a mass tagger we look for mass shifts that match to adduct masses or AA+adduct masses
    // annotates in spec.getFloatDataArrays()[2] / name "nucleotide_mass_tags";
    map<double, size_t> adduct_mass_count;
    map<double, size_t> aa_plus_adduct_mass_count;
    // Output CSV to same directory as input file
    std::string input_file = inputPath_();
    std::string dir = File::path(input_file);
    std::string csv_file;
    csv_file = dir;
    StringUtils::ensureLastChar(csv_file, '/');
    csv_file += File::basename(input_file) + ".ambiguous_masses.csv";
    getAdductAndAAPlusAdductMassCountsFromSpectra(nucleotide_to_fragment_adducts, exp, adduct_mass_count, aa_plus_adduct_mass_count, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm, csv_file);

    if (debug_level_ > 0) { OPENMS_LOG_DEBUG << "Total counts per residue:" << endl; }

  }

   // An interval has start time and end time 
  struct Interval_
  { 
    double start, end; 
  }; 
   
  // Compares two intervals according to their staring time. 
  static bool IntervalGreater_(const Interval_& a, const Interval_& b) 
  { 
    return std::tie(b.start, b.end) < std::tie(a.start, b.end); 
  }   

/*
  double getAreaOfIntervalUnion_(std::vector<Interval_> i)
  { 
    if (i.empty()) return 0.0;

    // sort the intervals in increasing order of start time 
    std::sort(i.begin(), i.end(), IntervalGreater_); 
  
    // create an empty stack of intervals 
    std::stack<Interval_> s; 
  
    // push the first interval to stack 
    s.push(i[0]); 
  
    // Start from the next interval and merge if necessary 
    for (const Interval_& interval : i)
    { 
        // get interval from stack top 
        Interval_ top = s.top(); 
  
        // if current interval is not overlapping with stack top, 
        // push it to the stack 
        if (top.end < interval.start) 
        {
          s.push(interval); 
        }
        else if (top.end < interval.end) 
        { 
          // merge: update the end time of top 
          top.end = interval.end; 
          s.pop(); 
          s.push(top); 
        } 
    } 
  
    // calculate area
    double area{};
    while (!s.empty()) 
    { 
       Interval_ t = s.top(); 
       area += t.end - t.start; 
       s.pop(); 
    } 
    return area; 
  } 
*/

  /* @brief Filter spectra to remove noise.

     - Remove zero intensities
     - Remove isotopic peaks and determine charge
     - Filter interfering peaks
     - Scale by root to reduce impact of high-intensity peaks
     - Normalize max intensity to 1.0
     - Set Unknown charge to z=1. Otherwise we get a lot of spurious matches 
     - Keep 20 highest-intensity peaks in 100 m/z windows
     - Keep max. 400 peaks per spectrum
       to highly charged fragments in the low m/z region
     - Calculate TIC of filtered spectrum
   */
  void preprocessSpectra_(PeakMap& exp, 
/*
    double fragment_mass_tolerance,
    bool fragment_mass_tolerance_unit_ppm,
*/
    bool single_charge_spectra, 
    bool annotate_charge,
    double window_size,
    size_t peakcount,
    const std::unordered_map<std::string, PrecursorPurity::PurityScores>& purities)
  {
    // filter MS2 map
    // remove 0 intensities
    ThresholdMower threshold_mower_filter;
    threshold_mower_filter.filterPeakMap(exp);

#pragma omp parallel for
    for (SignedSize exp_index = 0; exp_index < (SignedSize)exp.size(); ++exp_index)
    {
      MSSpectrum & spec = exp[exp_index];

      // sort by mz
      spec.sortByPosition();

      // deisotope
      NuXLDeisotoper::deisotopeAndSingleCharge(spec, 
                                         0.01,
                                         false,
                                         1, 3, 
                                         false, 
                                         2, 10, 
                                         single_charge_spectra, 
                                         annotate_charge,
                                         false, // no iso peak count annotation
                                         true, // decreasing isotope model
                                         2, // enforce only starting from second peak
                                         true, // add up intensities
                                         false, // no feature annotation
                                         false, // don't preserve high-intensity peaks
                                         -1e10,
                                         1500.0); // below 1500 Da an isotope can't be more intense than the monoisotopic peak
    }

    filterPeakInterference_(exp, purities);

    // remove empty spectra as they can cause trouble downstream
    auto& sp = exp.getSpectra();
    sp.erase(std::remove_if(sp.begin(), sp.end(), [](const MSSpectrum& s) { return s.empty(); }), exp.end());
/*
    SqrtMower sqrt_mower_filter;
    sqrt_mower_filter.filterPeakMap(exp);
*/
    Normalizer normalizer;
    normalizer.filterPeakMap(exp);

    // sort by rt
    exp.sortSpectra(false);

    // filter settings
    WindowMower window_mower_filter;
    Param filter_param = window_mower_filter.getParameters();
    filter_param.setValue("windowsize", window_size, "The size of the sliding window along the m/z axis.");
    filter_param.setValue("peakcount", peakcount, "The number of peaks that should be kept.");
    filter_param.setValue("movetype", "jump", "Whether sliding window (one peak steps) or jumping window (window size steps) should be used.");
    window_mower_filter.setParameters(filter_param);

    NLargest nlargest_filter = NLargest(400);

    #ifdef DEBUG_OpenNuXL
    BinnedSpectrum peak_density(MSSpectrum(), 0.03, false, 0, 0);
    #endif

#pragma omp parallel for
    for (SignedSize exp_index = 0; exp_index < (SignedSize)exp.size(); ++exp_index)
    {
      MSSpectrum & spec = exp[exp_index];
      // sort by mz
      spec.sortByPosition();

      if (annotate_charge)
      { 
        // set Unknown charge to z=1. Otherwise we get a lot of spurious matches 
        // to highly charged fragments in the low m/z region
        if (spec.empty()) continue; // TODO: maybe add empty integerdataarray in deisotoping? seems to be missing here
        DataArrays::IntegerDataArray& ia = spec.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX]; // charge array
        for (int & z : ia) { if (z == 0) { z = 1; } }
      } 
    #ifdef DEBUG_OpenNuXL
      OPENMS_LOG_DEBUG << "after deisotoping..." << endl;
      OPENMS_LOG_DEBUG << "Fragment m/z and intensities for spectrum: " << exp_index << endl;
      OPENMS_LOG_DEBUG << "Fragment charges in spectrum: " << exp_index  << endl;
      if (spec.getIntegerDataArrays().size())
        for (Size i = 0; i != spec.size(); ++i) 
          OPENMS_LOG_DEBUG  << spec[i].getMZ() << "\t" << spec[i].getIntensity() << "\t" << ia[i] << endl;
      OPENMS_LOG_DEBUG << endl;
    #endif

      // remove noise
      window_mower_filter.filterPeakSpectrum(spec);

    #ifdef DEBUG_OpenNuXL
      OPENMS_LOG_DEBUG << "after mower..." << endl;
      OPENMS_LOG_DEBUG << "Fragment m/z and intensities for spectrum: " << exp_index << endl;
      for (Size i = 0; i != spec.size(); ++i) OPENMS_LOG_DEBUG << spec[i].getMZ() << "\t" << spec[i].getIntensity() << endl;
      OPENMS_LOG_DEBUG << "Fragment charges in spectrum: " << exp_index  << endl;
      if (spec.getIntegerDataArrays().size())
        for (Size i = 0; i != spec.size(); ++i) 
          OPENMS_LOG_DEBUG  << spec[i].getMZ() << "\t" << spec[i].getIntensity() << "\t" << ia[i] << endl;
    #endif
    
      nlargest_filter.filterPeakSpectrum(spec);

    #ifdef DEBUG_OpenNuXL
      OPENMS_LOG_DEBUG << "after nlargest..." << endl;
      OPENMS_LOG_DEBUG << "Fragment m/z and intensities for spectrum: " << exp_index << endl;
      for (Size i = 0; i != spec.size(); ++i) OPENMS_LOG_DEBUG << spec[i].getMZ() << "\t" << spec[i].getIntensity() << endl;
      OPENMS_LOG_DEBUG << "Fragment charges in spectrum: " << exp_index  << endl;
      if (spec.getIntegerDataArrays().size())
        for (Size i = 0; i != spec.size(); ++i) 
          OPENMS_LOG_DEBUG  << spec[i].getMZ() << "\t" << spec[i].getIntensity() << "\t" << ia[i] << endl;
    #endif
 
      // sort (nlargest changes order)
      spec.sortByPosition();
  
    #ifdef DEBUG_OpenNuXL
      OPENMS_LOG_DEBUG << "after sort..." << endl;
      OPENMS_LOG_DEBUG << "Fragment m/z and intensities for spectrum: " << exp_index << endl;
      for (Size i = 0; i != spec.size(); ++i) OPENMS_LOG_DEBUG << spec[i].getMZ() << "\t" << spec.getIntensity() << endl;
      if (spec.getIntegerDataArrays().size())
        for (Size i = 0; i != spec.size(); ++i) 
          OPENMS_LOG_DEBUG  << spec[i].getMZ() << "\t" << spec[i].getIntensity() << "\t" << ia[i] << endl;
    #endif

#ifdef DEBUG_OpenNuXL
      BinnedSpectrum bs(spec, 0.03, false, 0, 0);
      bs.getBins().coeffs().cwiseMax(1);

#pragma omp critical (peak_density_access)
      peak_density.getBins() += bs.getBins();
#endif

      // calculate TIC and store in float data array
      spec.getFloatDataArrays().clear();
      spec.getFloatDataArrays().resize(1);
      double TIC = spec.calculateTIC();
      spec.getFloatDataArrays()[0].push_back(TIC);
      spec.getFloatDataArrays()[0].setName("TIC");
/*
      vector<Interval_> is;
      const double precursor_mass = spec.getPrecursors()[0].getMZ() * spec.getPrecursors()[0].getCharge();
      for (const auto& p : spec)
      {
        const double mz = p.getMZ();
        if (mz > precursor_mass) break; // don't consider peaks after precursor mass
        const double tol = fragment_mass_tolerance_unit_ppm ? fragment_mass_tolerance * 1e-6 * mz : fragment_mass_tolerance;
        Interval_ a;
        a.start = mz - tol;
        a.end = mz + tol;
        is.push_back(a);
      }
      spec.getFloatDataArrays().resize(2);
      spec.getFloatDataArrays()[1].setName("P_RANDOM_MATCH");
      const double area_of_union = getAreaOfIntervalUnion_(is);
      const double p_random_match = std::max(area_of_union / precursor_mass, 1e-6); // cap at low value
      spec.getFloatDataArrays()[1].resize(1);
      //cout << p_random_match << " " << area_of_union << " " << precursor_mass << " " << spec.getNativeID()  << endl;
      spec.getFloatDataArrays()[1][0] = p_random_match;
*/
    }

#ifdef DEBUG_OpenNuXL
    ofstream dist_file;
    dist_file.open(to_path(inputPath_() + ".fragment_dist.csv"));
    dist_file << "m/z\tfragments" << "\n";
    for (double mz = 0; mz < 2500.0; mz+=0.03)
    {
      dist_file << mz << "\t" << peak_density.getBinIntensity(mz) << "\n";
    }
    dist_file.close();
#endif
    if (debug_level_ > 10) MzMLFile().store("debug_filtering.mzML", exp); 
  }

  // sort by score and keep the n best hits, at most one per peptide, peptide modification, sum formula and isotope error
  // (copies that differ only in the precursor adduct of the same sum formula or in the cross-linked nucleotide count once)
  static void keepTopUniqueHits_(vector<NuXLAnnotatedHit>& hits, const Size n)
  {
    std::sort(hits.begin(), hits.end(), NuXLAnnotatedHit::hasBetterScore);
    Size n_kept = 0;
    for (Size i = 0; i < hits.size() && n_kept < n; ++i)
    {
      const NuXLAnnotatedHit& h = hits[i];
      const bool is_copy = std::any_of(hits.begin(), hits.begin() + n_kept, [&h](const NuXLAnnotatedHit& k)
        {
          return k.sequence == h.sequence && k.peptide_mod_index == h.peptide_mod_index
            && k.NA_mod_index == h.NA_mod_index && k.isotope_error == h.isotope_error;
        });
      if (is_copy) continue;
      if (i != n_kept) hits[n_kept] = std::move(hits[i]);
      ++n_kept;
    }
    hits.resize(n_kept);
  }

  void filterTopNAnnotations_(vector<vector<NuXLAnnotatedHit>>& ahs, const Size top_hits)
  {
#ifdef _OPENMP
#pragma omp parallel for 
#endif
    for (SignedSize scan_index = 0; scan_index < (SignedSize)ahs.size(); ++scan_index)
    {
      // sort and keep the n best (non-duplicate) elements according to score
      keepTopUniqueHits_(ahs[scan_index], top_hits);
      ahs[scan_index].shrink_to_fit();
    }
  }

  void rescoreFastHits_(
    const PeakMap& exp, 
    vector<vector<NuXLAnnotatedHit>>& annotated_hits,
    const NuXLModificationMassesResult& mm,
    const ModifiedPeptideGenerator::MapToResidueType& fixed_modifications, 
    const ModifiedPeptideGenerator::MapToResidueType& variable_modifications, 
    Size max_variable_mods_per_peptide, 
    double fragment_mass_tolerance, 
    bool fragment_mass_tolerance_unit_ppm, 
    const NuXLParameterParsing::PrecursorsToMS2Adducts & all_feasible_adducts)
  {
    TheoreticalSpectrumGenerator partial_loss_spectrum_generator;
    auto param = partial_loss_spectrum_generator.getParameters();
    param.setValue("add_first_prefix_ion", "true");
    param.setValue("add_abundant_immonium_ions", "false"); // we add them manually for charge 1
    param.setValue("add_precursor_peaks", "true");
    param.setValue("add_all_precursor_charges", "false"); // we add them manually for every charge
    param.setValue("add_metainfo", "true");
    param.setValue("add_a_ions", "true");
    param.setValue("add_b_ions", "true");
    param.setValue("add_c_ions", "false");
    param.setValue("add_x_ions", "false");
    param.setValue("add_y_ions", "true");
    param.setValue("add_z_ions", "false");
    partial_loss_spectrum_generator.setParameters(param);
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (SignedSize scan_index = 0; scan_index < (SignedSize)annotated_hits.size(); ++scan_index)
    {
      vector<NuXLAnnotatedHit> new_hits;

      // for each PSM of this spectrum
      for (Size i = 0; i != annotated_hits[scan_index].size(); ++i)
      {
        // determine NA on precursor from index in map
        auto mod_combinations_it = mm.mod_combinations.begin();
        std::advance(mod_combinations_it, annotated_hits[scan_index][i].NA_mod_index); // advance to sum formula at index NA_mod_index

        const auto& NA_adducts = mod_combinations_it->second; // set of all NA adducts for current sum formula (e.g, U-H2O and C-NH3 have same elemental composition)
        auto NA_adduct_it = mod_combinations_it->second.begin();
        for (size_t NA_adduct_amb_index = 0; NA_adduct_amb_index != NA_adducts.size(); ++NA_adduct_amb_index, ++NA_adduct_it)
        { // for all NA adducts with current sum formula (e.g, U-H2O and C-NH3)
          const std::string& precursor_na_adduct = *NA_adduct_it;
          const vector<NucleotideToFeasibleFragmentAdducts>& feasible_MS2_adducts = all_feasible_adducts.at(precursor_na_adduct).feasible_adducts;

          if (precursor_na_adduct == "none") 
          {
            new_hits.push_back(annotated_hits[scan_index][i]);
          }
          else
          {
            // if we have a cross-link, copy PSM information for each cross-linkable nucleotides
            for (auto const & c : feasible_MS2_adducts)
            {
              NuXLAnnotatedHit a(annotated_hits[scan_index][i]);
              a.cross_linked_nucleotide = c.first; // nucleotide
              a.NA_adduct_amb_index = NA_adduct_amb_index;
              new_hits.push_back(a);
            }
          }
        }
      }

      annotated_hits[scan_index].swap(new_hits);
    }

    // fill in values of slow scoring so they can be used in percolator
#ifdef _OPENMP
#pragma omp parallel for
#endif
    for (SignedSize scan_index = 0; scan_index < (SignedSize)annotated_hits.size(); ++scan_index)
    {
      // for each PSM of this spectrum
      for (Size i = 0; i != annotated_hits[scan_index].size(); ++i)
      {
        NuXLAnnotatedHit& ah = annotated_hits[scan_index][i];

        // reconstruct fixed and variable modified peptide sequence (without NA)
        const std::string& unmodified_sequence = std::string(ah.sequence);
        AASequence aas = AASequence::fromString(unmodified_sequence);
        vector<AASequence> all_modified_peptides;
        ModifiedPeptideGenerator::applyFixedModifications(fixed_modifications, aas);
        ModifiedPeptideGenerator::applyVariableModifications(variable_modifications, aas, max_variable_mods_per_peptide, all_modified_peptides);
        AASequence fixed_and_variable_modified_peptide = all_modified_peptides[ah.peptide_mod_index]; 
        double current_peptide_mass_without_NA = fixed_and_variable_modified_peptide.getMonoWeight();

        // determine NA on precursor from the indices stored in the hit
        const auto precursor = mm.findPrecursorAdduct(ah.NA_mod_index, ah.NA_adduct_amb_index);
        if (precursor.adduct == nullptr)
        {
          OPENMS_LOG_WARN << "Precursor adduct indices " << ah.NA_mod_index << "/" << ah.NA_adduct_amb_index << " out of range for " << unmodified_sequence << ". Hit not rescored." << endl;
          continue;
        }

        { // rescore with the precursor adduct of this hit (e.g, U-H2O or C-NH3 for the same sum formula)
          const std::string& precursor_na_adduct = *precursor.adduct;
          const vector<NucleotideToFeasibleFragmentAdducts>& feasible_MS2_adducts = all_feasible_adducts.at(precursor_na_adduct).feasible_adducts;
          const vector<NuXLFragmentAdductDefinition>& marker_ions = all_feasible_adducts.at(precursor_na_adduct).marker_ions;
          const double precursor_na_mass = EmpiricalFormula(*precursor.sum_formula).getMonoWeight();

          if (precursor_na_adduct == "none") 
          {
//            const double tags = exp[scan_index].getFloatDataArrays()[1][0];
            ah.score = OpenNuXL::calculateCombinedScore(ah/*, false, tags*/);
            continue;
          }

          // determine current nucleotide and associated partial losses
          vector<NuXLFragmentAdductDefinition> partial_loss_modification;
          for (auto const & nuc_2_adducts : feasible_MS2_adducts)
          {
            if (nuc_2_adducts.first == ah.cross_linked_nucleotide)
            {
              partial_loss_modification = nuc_2_adducts.second;
            } 
          } 

          // TODO: not needed to generate all templates (but will make not much of a difference
          // as this is only done a few thousand times during post-scoring). That way,
          // the code is basically the same as in the main scoring loop.
          PeakSpectrum  partial_loss_template_z1, 
            partial_loss_template_z2, 
            partial_loss_template_z3;
     
          partial_loss_spectrum_generator.getSpectrum(partial_loss_template_z1, fixed_and_variable_modified_peptide, 1, 1); 
          partial_loss_spectrum_generator.getSpectrum(partial_loss_template_z2, fixed_and_variable_modified_peptide, 2, 2); 
          partial_loss_spectrum_generator.getSpectrum(partial_loss_template_z3, fixed_and_variable_modified_peptide, 3, 3); 

          PeakSpectrum marker_ions_sub_score_spectrum_z1, 
            partial_loss_spectrum_z1, 
            partial_loss_spectrum_z2;

          // nucleotide is associated with certain NA-related fragment losses?
          if (!partial_loss_modification.empty())
          {
            // shifted b- / y- / a-ions
            // generate shifted_immonium_ions_sub_score_spectrum.empty
            NuXLFragmentIonGenerator::generatePartialLossSpectrum(unmodified_sequence,
                                      current_peptide_mass_without_NA,
                                      precursor_na_adduct,
                                      precursor_na_mass,
                                      1,
                                      partial_loss_modification,
                                      partial_loss_template_z1,
                                      partial_loss_template_z2,
                                      partial_loss_template_z3,
                                      partial_loss_spectrum_z1);

            NuXLFragmentIonGenerator::generatePartialLossSpectrum(unmodified_sequence,
                                      current_peptide_mass_without_NA,
                                      precursor_na_adduct,
                                      precursor_na_mass,
                                      2, // don't know the charge of the precursor at that point
                                      partial_loss_modification,
                                      partial_loss_template_z1,
                                      partial_loss_template_z2,
                                      partial_loss_template_z3,
                                      partial_loss_spectrum_z2);
          }

          // add shifted marker ions
          marker_ions_sub_score_spectrum_z1.getStringDataArrays().resize(1); // annotation
          marker_ions_sub_score_spectrum_z1.getIntegerDataArrays().resize(1); // annotation
          NuXLFragmentIonGenerator::addMS2MarkerIons(
            marker_ions,
            marker_ions_sub_score_spectrum_z1,
            marker_ions_sub_score_spectrum_z1.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX],
            marker_ions_sub_score_spectrum_z1.getStringDataArrays()[0]);

          const PeakSpectrum& exp_spectrum = exp[scan_index];
          float  partial_loss_sub_score(0), 
            marker_ions_sub_score(0),
            plss_MIC(0), 
            plss_err(fragment_mass_tolerance), 
            plss_Morph(0), 
            plss_modds(0);

//TODO: dieser Teil ist anders
          postScorePartialLossFragments_( unmodified_sequence.size(),
                                    exp_spectrum,
                                    fragment_mass_tolerance, 
                                    fragment_mass_tolerance_unit_ppm,
                                    partial_loss_spectrum_z1, 
                                    partial_loss_spectrum_z2,
                                    marker_ions_sub_score_spectrum_z1,
                                    partial_loss_sub_score,
                                    marker_ions_sub_score,
                                    plss_MIC, 
                 //                   plss_err, 
                                    plss_Morph,
                                    plss_modds);


          // fill in missing scores not considered in fast scoring
          ah.pl_MIC = plss_MIC;
          ah.pl_err = plss_err;
          ah.pl_Morph = plss_Morph;
          ah.pl_modds = plss_modds;
        // add extra matched ion current
// TODO: this differs a bit
          ah.total_MIC += plss_MIC + marker_ions_sub_score; 
          // scores from shifted peaks
          ah.marker_ions_score = marker_ions_sub_score;
          ah.partial_loss_score = partial_loss_sub_score;
          // combined score
//          const double tags = exp[scan_index].getFloatDataArrays()[2][0];
          ah.score = OpenNuXL::calculateCombinedScore(ah/*, true, tags*/);

        } 
      }
    } 
  }


  /* @brief Localization step of the cross-link identification engine.
    1. Generates all fragment adducts based on the attached precursor adduct
    2. Calculates an additive score that considers the presence or absence of evidence for a cross-linking site
    3. Add additional meta information for PSM.
   */
  void postScoreHits_(const PeakMap& exp, 
                      vector<vector<NuXLAnnotatedHit> >& annotated_XL_hits, 
                      vector<vector<NuXLAnnotatedHit> >& annotated_peptide_hits, 
                      const NuXLModificationMassesResult& mm, 
                      const ModifiedPeptideGenerator::MapToResidueType& fixed_modifications, 
                      const ModifiedPeptideGenerator::MapToResidueType& variable_modifications, 
                      Size max_variable_mods_per_peptide, 
                      double fragment_mass_tolerance, 
                      bool fragment_mass_tolerance_unit_ppm, 
                      const NuXLParameterParsing::PrecursorsToMS2Adducts & all_feasible_adducts)
  {
    assert(exp.size() == annotated_XL_hits.size());
    assert(exp.size() == annotated_peptide_hits.size());

    // If we did a (total-loss) only fast scoring, PSMs were not associated with a nucleotide.
    // To make the localization code work for both fast and slow (all-shifts) scoring,
    // we copy PSMs for every cross-linkable nucleotide present in the precursor.
    // Then we recalculate the XL specific scores not conisdered in fast scoring
    if (fast_scoring_)
    {
      rescoreFastHits_(exp, annotated_XL_hits, mm, fixed_modifications, variable_modifications, max_variable_mods_per_peptide, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm,  all_feasible_adducts);
      rescoreFastHits_(exp, annotated_peptide_hits, mm, fixed_modifications, variable_modifications, max_variable_mods_per_peptide, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm, all_feasible_adducts);
    }

    NuXLAnnotateAndLocate::annotateAndLocate_(exp, annotated_XL_hits, mm, fixed_modifications, variable_modifications, max_variable_mods_per_peptide, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm,  all_feasible_adducts, nhs_localization_, &protein_termini_, enzyme_cleaves_after_lysine_, loss_aware_localization_, enzyme_cleavage_residues_);
    NuXLAnnotateAndLocate::annotateAndLocate_(exp, annotated_peptide_hits, mm, fixed_modifications, variable_modifications, max_variable_mods_per_peptide, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm, all_feasible_adducts, nhs_localization_, &protein_termini_, enzyme_cleaves_after_lysine_, loss_aware_localization_, enzyme_cleavage_residues_);
  }

  void fillSpectrumID_(
    const vector<NuXLAnnotatedHit>& ahs, 
    PeptideIdentification& pi, 
    const NuXLModificationMassesResult& mm, 
    const ModifiedPeptideGenerator::MapToResidueType& fixed_modifications, 
    const ModifiedPeptideGenerator::MapToResidueType& variable_modifications, 
    const Size max_variable_mods_per_peptide,
    const Size scan_index, 
    const MSSpectrum& spec,
    const unordered_map<std::string, PrecursorPurity::PurityScores>& purities,
    const vector<size_t>& nr_candidates,
    const vector<size_t>& matched_peaks
    /*,
    const std::string& can_cross_link*/)
  {
    pi.setMetaValue("scan_index", static_cast<unsigned int>(scan_index));
    pi.setMetaValue("spectrum_reference", spec.getNativeID());
    pi.setScoreType("NuXLScore");
    pi.setHigherScoreBetter(true);
    pi.setRT(spec.getRT());
    pi.setMZ(spec.getPrecursors()[0].getMZ());
    double precursor_intensity_log10 = log10(1.0 + spec.getPrecursors()[0].getIntensity());
    pi.setMetaValue("precursor_intensity_log10", precursor_intensity_log10);
    Size charge = spec.getPrecursors()[0].getCharge();

    // create full peptide hit structure from annotated hits
    vector<PeptideHit> phs = pi.getHits();
    for (auto const & ah : ahs)
    {
      PeptideHit ph;
      ph.setCharge(charge);

      // get unmodified string
      const std::string & s = std::string(ah.sequence);

      OPENMS_POSTCONDITION(!s.empty(), "Error: empty sequence in annotated hits.");
      AASequence aas = AASequence::fromString(s);

      // reapply modifications (because for memory reasons we only stored the index and recreation is fast)
      vector<AASequence> all_modified_peptides;
      ModifiedPeptideGenerator::applyFixedModifications(fixed_modifications, aas);
      ModifiedPeptideGenerator::applyVariableModifications(variable_modifications, aas, max_variable_mods_per_peptide, all_modified_peptides);

      // reannotate much more memory heavy AASequence object
      AASequence fixed_and_variable_modified_peptide = all_modified_peptides[ah.peptide_mod_index];           
      ph.setScore(ah.score);
      ph.setMetaValue(std::string("NuXL:score"), ah.score); // important for Percolator feature set because the PeptideHit score might be overwritten by a q-value

      // - # of variable mods 
      // - Phosphopeptide
      int is_phospho(0);
      int n_var_mods = 0;
      for (Size i = 0; i != fixed_and_variable_modified_peptide.size(); ++i)
      { 
        const Residue& r = fixed_and_variable_modified_peptide[i];
        if (!r.isModified()) continue;
        if (variable_modifications.val.contains(r.getModification()))
        {
          ++n_var_mods;
        }

        if (r.getModification()->getId() == "Phospho") { is_phospho = 1; }
      }
      auto n_term_mod = fixed_and_variable_modified_peptide.getNTerminalModification();
      auto c_term_mod = fixed_and_variable_modified_peptide.getCTerminalModification();

      if (n_term_mod != nullptr &&
        variable_modifications.val.contains(n_term_mod)) ++n_var_mods;
      if (c_term_mod != nullptr &&
        variable_modifications.val.contains(c_term_mod)) ++n_var_mods;

      ph.setMetaValue(std::string("variable_modifications"), n_var_mods);
      ph.setMetaValue(std::string("n_theoretical_peaks"), ah.n_theoretical_peaks);

      // determine empirical formula of NA modification and precursor adduct from the indices stored in the hit
      const auto precursor = mm.findPrecursorAdduct(ah.NA_mod_index, ah.NA_adduct_amb_index);
      if (precursor.adduct == nullptr)
      {
        OPENMS_LOG_WARN << "Precursor adduct indices " << ah.NA_mod_index << "/" << ah.NA_adduct_amb_index << " out of range for " << s << ". Hit not reported." << endl;
        continue;
      }

      ph.setMetaValue(std::string("NuXL:mass_error_p"), ah.mass_error_p);
      ph.setMetaValue(std::string("NuXL:total_loss_score"), ah.total_loss_score);
      ph.setMetaValue(std::string("NuXL:immonium_score"), ah.immonium_score);
      ph.setMetaValue(std::string("NuXL:precursor_score"), ah.precursor_score);
      ph.setMetaValue(std::string("NuXL:marker_ions_score"), ah.marker_ions_score);
      ph.setMetaValue(std::string("NuXL:partial_loss_score"), ah.partial_loss_score);

      // total loss and partial loss (pl) related subscores (matched ion current, avg. fragment error, morpheus score)
      ph.setMetaValue(std::string("NuXL:MIC"), ah.MIC);
      ph.setMetaValue(std::string("NuXL:err"), ah.err);
      ph.setMetaValue(std::string("NuXL:Morph"), ah.Morph);
      ph.setMetaValue(std::string("NuXL:modds"), ah.modds);
      ph.setMetaValue(std::string("NuXL:pl_MIC"), ah.pl_MIC);
      ph.setMetaValue(std::string("NuXL:pl_err"), ah.pl_err);
      ph.setMetaValue(std::string("NuXL:pl_Morph"), ah.pl_Morph);
      ph.setMetaValue(std::string("NuXL:pl_modds"), ah.pl_modds);
      ph.setMetaValue(std::string("NuXL:pl_pc_MIC"), ah.pl_pc_MIC);
      ph.setMetaValue(std::string("NuXL:pl_im_MIC"), ah.pl_im_MIC);
      ph.setMetaValue(std::string("NuXL:total_Morph"), ah.Morph + ah.pl_Morph);
      ph.setMetaValue(std::string("NuXL:total_HS"), ah.total_loss_score + ah.partial_loss_score);

      ph.setMetaValue(std::string("NuXL:tag_XLed"), ah.tag_XLed);
      ph.setMetaValue(std::string("NuXL:tag_unshifted"), ah.tag_unshifted);
      ph.setMetaValue(std::string("NuXL:tag_shifted"), ah.tag_shifted);
      
      ph.setMetaValue(std::string("NuXL:total_MIC"), ah.total_MIC);  // fraction of matched ion current from total + partial losses

      const std::string NA = *precursor.adduct;
      ph.setMetaValue(std::string("NuXL:NA"), NA); // the nucleotide formula e.g., U-H2O

      double na_mass_z0 = EmpiricalFormula(*precursor.sum_formula).getMonoWeight(); // NA uncharged mass via empirical formula
      // length of oligo
      size_t NA_length = NA.find_first_of("+-");
      if (NA_length == std::string::npos)
      {
        if (na_mass_z0 > 0)
        {
          ph.setMetaValue(std::string("NuXL:NA_length"), NA.size());
        }
        else
        {
          ph.setMetaValue(std::string("NuXL:NA_length"), 0);
        }
      }
      else
      {
        ph.setMetaValue(std::string("NuXL:NA_length"), NA_length);
      }

      ph.setMetaValue("NuXL:NT",StringUtils::toStr(ah.cross_linked_nucleotide));  // the cross-linked nucleotide
      ph.setMetaValue("NuXL:NA_MASS_z0", na_mass_z0); // NA uncharged mass via empirical formula
      // an adduct of only standalone nucleotides (e.g., a cross-linker without nucleotide) modifies the peptide but is no nucleic acid cross-link
      const std::string NA_nucleotides = NA.substr(0, NA.find_first_of("+-"));
      const bool contains_NA = std::any_of(NA_nucleotides.begin(), NA_nucleotides.end(), [this](char c) { return !standalone_.contains(c); });
      ph.setMetaValue("NuXL:isXL", na_mass_z0 > 0 && contains_NA); 
      ph.setMetaValue("NuXL:isPhospho", is_phospho); 

      ph.setMetaValue("NuXL:best_localization_score", ah.best_localization_score);
      if (!ah.localization_scores.empty())
      {
        ph.setMetaValue("NuXL:localization_scores", ah.localization_scores);
      }
      else
      {
        ph.setMetaValue("NuXL:localization_scores", "NA");
      }
      ph.setMetaValue("NuXL:best_localization", ah.best_localization);
      ph.setMetaValue("NuXL:best_localization_position", ah.best_localization_position);
      if (!ah.localization_method.empty()) // NHS or loss-aware localization
      {
        ph.setMetaValue("NuXL:localization_method", ah.localization_method);
        ph.setMetaValue("NuXL:localization_range", ah.localization_range_begin < 0 ? std::string("NA")
          : StringUtils::toStr(ah.localization_range_begin) + "-" + StringUtils::toStr(ah.localization_range_end));
        if (loss_aware_localization_)
        {
          ph.setMetaValue("NuXL:localization_delta", ah.localization_delta);
          ph.setMetaValue("NuXL:secondary_localization_position", ah.secondary_localization_position);
          ph.setMetaValue("NuXL:secondary_localization_range", ah.secondary_localization_range_begin < 0 ? std::string("NA")
            : StringUtils::toStr(ah.secondary_localization_range_begin) + "-" + StringUtils::toStr(ah.secondary_localization_range_end));
          ph.setMetaValue("NuXL:secondary_localization_gain", ah.secondary_localization_gain);
        }
      }

      // one-hot encoding of cross-linked nucleotide
      for (const auto& c : can_xl_) 
      {
        if (c == ah.cross_linked_nucleotide)
        { 
          ph.setMetaValue(std::string("NuXL:XL_" + StringUtils::toStr(c)), 1);
        }
        else
        {
          ph.setMetaValue(std::string("NuXL:XL_" + StringUtils::toStr(c)), 0);
        }
      }

      // also annotate PI to hit so it is available to percolator
      ph.setMetaValue("precursor_intensity_log10", precursor_intensity_log10);

      if (!purities.empty())
      {
        ph.setMetaValue("precursor_purity", purities.at(spec.getNativeID()).signal_proportion);
      }

      if (has_IM_)
      {
        ph.setMetaValue("IM", spec.getDriftTime());
      }

      ph.setMetaValue("nucleotide_mass_tags", (double)spec.getFloatDataArrays()[2][0]);
      int maxtag = spec.getIntegerDataArrays()[NuXLConstants::IA_DENOVO_TAG_INDEX][0];
      ph.setMetaValue("NuXL:aminoacid_max_tag", maxtag);
      
      const double id2maxtag = maxtag == 0 ? 0 : (double)std::max(ah.tag_unshifted, ah.tag_shifted) / (double)maxtag; // longest shift of this peptide vs. longest tag found
      ph.setMetaValue("NuXL:aminoacid_id_to_max_tag_ratio", id2maxtag);
      ph.setMetaValue("nr_candidates", nr_candidates[scan_index]);
      
      // calculate -ln(poisson) for the number of matched peaks
      double lambda = (double)matched_peaks[scan_index]/(double)nr_candidates[scan_index];
      double k = (size_t)ah.Morph + (size_t)ah.pl_Morph;
      double ln_poisson = k * std::log(lambda) - lambda - std::lgamma(k + 1);
      ln_poisson = !isfinite(ln_poisson) ? 315 : -ln_poisson;

      ph.setMetaValue("-ln(poisson)", ln_poisson);
      ph.setMetaValue("NuXL:explained_peak_fraction", ah.explained_peak_fraction);
      ph.setMetaValue("NuXL:theo_peak_fraction", ah.matched_theo_fraction);
      ph.setMetaValue("NuXL:wTop50", ah.wTop50);

      ph.setPeakAnnotations(ah.fragment_annotations);
      ph.setMetaValue("isotope_error", static_cast<int>(ah.isotope_error));
      ph.setMetaValue(std::string("NuXL:ladder_score"), ah.ladder_score);
      ph.setMetaValue(std::string("NuXL:sequence_score"), ah.sequence_score);
      if (xl_gaps_ != nullptr && peptide_gaps_ != nullptr)
      {
        // delta score (ProSE): margin over the best hit of any other peptide sequence, and over the best hit of another
        // sequence of the same class (cross-link or not). Without such a hit, the margin is the score itself.
        const float other_xl = (*xl_gaps_)[scan_index].bestOtherThan(ah.sequence);
        const float other_peptide = (*peptide_gaps_)[scan_index].bestOtherThan(ah.sequence);
        auto margin = [&ah](float other) { return std::isfinite(other) ? static_cast<double>(ah.score) - other : static_cast<double>(ah.score); };
        ph.setMetaValue("NuXL:delta_score", margin(std::max(other_xl, other_peptide)));
        ph.setMetaValue("NuXL:delta_score_class", margin(na_mass_z0 > 0 ? other_xl : other_peptide));
      }
      if (ion_likelihood_)
      {
        // the fragment adducts of the cross-linked nucleotide shift the ions that contain the cross-linked residue
        vector<double> shifts;
        if (na_mass_z0 > 0)
        {
          for (const auto& nt_adducts : feasible_adducts_->at(NA).feasible_adducts)
          {
            if (nt_adducts.first != ah.cross_linked_nucleotide) continue;
            for (const auto& fa : nt_adducts.second) { shifts.push_back(fa.mass); }
          }
        }
        // the ion outcomes are kept until the model is trained (annotateIonLikelihood_)
        ph.setMetaValue("NuXL:ion_evidence", static_cast<int>(ion_evidence_.size()));
        ion_evidence_.push_back(ion_likelihood_->match(scan_index, fixed_and_variable_modified_peptide, static_cast<int>(charge), shifts, ah.best_localization_position));
      }

      // CalcMass must be based on the peptide before embedding the adduct. It remains the
      // only representation of the full precursor mass when the cross-link is unlocalized.
      const double calc_mass = (fixed_and_variable_modified_peptide.getMonoWeight(Residue::Full, charge) + na_mass_z0) / charge;
      ph.setMetaValue(std::string("CalcMass"), calc_mass); // overwrites CalcMass in PercolatorAdapter

      if (na_mass_z0 > 0.0 && ah.best_localization_position >= 0)
      {
        const Size localization_position = static_cast<Size>(ah.best_localization_position);
        const ResidueModification* adduct = NuXLModificationsGenerator::registerPrecursorAdduct(
          NA, EmpiricalFormula(*precursor.sum_formula), fixed_and_variable_modified_peptide[localization_position]);
        if (adduct != nullptr)
        {
          fixed_and_variable_modified_peptide.setModification(localization_position, adduct);
          ++named_adduct_count_;
        }
        else
        {
          // the existing modification has no id or formula to fold into a definition; keep the summed mass delta
          fixed_and_variable_modified_peptide.setModificationByDiffMonoMass(localization_position, na_mass_z0);
          ++mass_delta_adduct_count_;
        }
      }

      // Localized cross-links carry the precursor adduct on the identified residue. An
      // unlocalized cross-link deliberately remains a bare peptide instead of inventing a site.
      ph.setSequence(fixed_and_variable_modified_peptide);

      ProteaseDigestion pd;
      const std::string enzyme = getStringOption_("peptide:enzyme");
      pd.setEnzyme(enzyme);
      size_t num_mc = pd.countInternalCleavageSites(aas.toUnmodifiedString());
      ph.setMetaValue("missed_cleavages", num_mc);

      phs.push_back(ph);  // add new hit
    }

    pi.setHits(phs);
    pi.sort();    

    // assign (unique) ranks
    phs = pi.getHits();
    for (Size r = 0; r != phs.size(); ++r) 
    { 
      phs[r].setRank(static_cast<int>(r)); 
    }
    pi.setHits(phs);
  }


  /**
    Self-trained fragment ion likelihood (after ProSE, see NuXLIonLikelihood). The spectra are split into two halves by
    scan index parity. The models of each half are trained on its confident best hits and score the hits of the other
    half, so no hit is scored by a model that saw it.
  */
  void annotateIonLikelihood_(PeptideIdentificationList& peptide_ids)
  {
    constexpr Size MIN_TRAINING_HITS = 50; // per half
    std::array<std::array<Size, 2>, 2> training_counts{};
    const std::array<vector<Size>, 2> training = NuXLRescoring::confidentHitsPerHalf(peptide_ids, NuXLRescoring::TRAIN_FDR, training_counts);

    const bool trained = training[0].size() >= MIN_TRAINING_HITS && training[1].size() >= MIN_TRAINING_HITS;
    if (trained)
    {
      for (Size half = 0; half < 2; ++half)
      {
        ion_likelihood_->resetFold(half);
        for (Size id : training[half])
        {
          const int e = peptide_ids[id].getHits()[0].getMetaValue("NuXL:ion_evidence");
          ion_likelihood_->addTraining(half, ion_evidence_[e]);
        }
      }
      ion_likelihood_->finalize();
      OPENMS_LOG_INFO << "Ion likelihood trained on " << training_counts[0][0] << " peptides and " << training_counts[0][1]
                      << " cross-links (first half of the spectra) and " << training_counts[1][0] << " peptides and "
                      << training_counts[1][1] << " cross-links (second half) at q <= " << NuXLRescoring::TRAIN_FDR << "." << endl;
    }
    else
    {
      OPENMS_LOG_WARN << "Ion likelihood: " << training[0].size() << " and " << training[1].size() << " confident hits in the two halves "
                      << "of the spectra, fewer than " << MIN_TRAINING_HITS << ". The NuXL:ion_* features are 0." << endl;
    }

    // every hit is scored by the models of the other half
    for (PeptideIdentification& pi : peptide_ids)
    {
      const bool has_scan = pi.metaValueExists("scan_index");
      const Size other_half = has_scan ? 1 - static_cast<Size>(static_cast<int>(pi.getMetaValue("scan_index"))) % 2 : 0;
      for (PeptideHit& ph : pi.getHits())
      {
        NuXLIonLikelihood::Features f;
        if (trained && has_scan && ph.metaValueExists("NuXL:ion_evidence"))
        {
          const int e = ph.getMetaValue("NuXL:ion_evidence");
          f = ion_likelihood_->score(other_half, ion_evidence_[e].signal);
        }
        ph.setMetaValue("NuXL:ion_llr", f.llr);
        ph.setMetaValue("NuXL:ion_llr_shifted", f.llr_shifted);
        ph.setMetaValue("NuXL:ion_explained", f.explained_presence);
        ph.setMetaValue("NuXL:ion_topk_observed", f.top_predicted_observed);
        ph.removeMetaValue("NuXL:ion_evidence");
      }
    }
    ion_evidence_.clear();
    ion_evidence_.shrink_to_fit();
  }

  /**
    1. Reconstruct original peptide from memory efficient structure
    2. Add additional meta information for PSM.
  */
  void postProcessHits_(const PeakMap& exp, 
    vector<vector<NuXLAnnotatedHit> >& annotated_XL_hits, 
    vector<vector<NuXLAnnotatedHit> >& annotated_peptide_hits, 
    vector<ProteinIdentification>& protein_ids, 
    PeptideIdentificationList& peptide_ids, 
    const NuXLModificationMassesResult& mm, 
    const ModifiedPeptideGenerator::MapToResidueType& fixed_modifications, 
    const ModifiedPeptideGenerator::MapToResidueType& variable_modifications, 
    Size max_variable_mods_per_peptide,
    const unordered_map<std::string, PrecursorPurity::PurityScores>& purities,
    const vector<size_t>& nr_candidates,
    const vector<size_t>& matched_peaks
    /*,
    const std::string& can_cross_link*/)
  {
    assert(annotated_XL_hits.size() == annotated_peptide_hits.size());
    SignedSize hit_count = static_cast<SignedSize>(annotated_XL_hits.size());

    for (SignedSize scan_index = 0; scan_index < hit_count; ++scan_index)
    {
      const MSSpectrum& spec = exp[scan_index];
      vector<NuXLAnnotatedHit>& ahs_XL = annotated_XL_hits[scan_index];
      vector<NuXLAnnotatedHit>& ahs_peptide = annotated_peptide_hits[scan_index];

      if (ahs_XL.empty() && ahs_peptide.empty()) continue;

      // create empty PeptideIdentification object and fill meta data
      peptide_ids.push_back(PeptideIdentification());

      if (!ahs_XL.empty())
      {
        fillSpectrumID_(
          ahs_XL, 
          peptide_ids.back(), // append hits
          mm,
          fixed_modifications, 
          variable_modifications, 
          max_variable_mods_per_peptide,
          scan_index, 
          spec,
          purities,
          nr_candidates, 
          matched_peaks
          /*,
          can_cross_link*/);
      }

      if (!ahs_peptide.empty())
      {
        fillSpectrumID_(
          ahs_peptide, 
          peptide_ids.back(), // append hits
          mm, 
          fixed_modifications, 
          variable_modifications, 
          max_variable_mods_per_peptide,
          scan_index, 
          spec,
          purities,
          nr_candidates,
          matched_peaks
          /*,
          can_cross_link*/);
      }
    }
    // hits have rank and are sorted by score

    Size unlocalized_cross_link_count = 0;
    for (const PeptideIdentification& peptide_id : peptide_ids)
    {
      for (const PeptideHit& hit : peptide_id.getHits())
      {
        const bool is_cross_link = static_cast<int>(hit.getMetaValue("NuXL:isXL")) != 0;
        const int localization_position = static_cast<int>(hit.getMetaValue("NuXL:best_localization_position"));
        if (is_cross_link && localization_position < 0)
        {
          ++unlocalized_cross_link_count;
        }
      }
    }
    OPENMS_LOG_INFO << "Cross-linked PSMs left without an adduct in the sequence because localization was unavailable: "
                    << unlocalized_cross_link_count << '\n';
    OPENMS_LOG_INFO << "Localized cross-links written as a named modification: " << named_adduct_count_
                    << ", as a mass delta: " << mass_delta_adduct_count_ << '\n';

    map<std::string, Size> sequence_is_topPSM;
    map<std::string, set<int>> sequence_charges; // of top PSM
    map<std::string, Size> sequence_is_XL;
    map<std::string, Size> sequence_is_peptide;
    for (const auto & pid : peptide_ids)
    {
      if (pid.getHits().empty()) continue;
      const auto & top_hit = pid.getHits()[0];
      const std::string& unmodified_sequence = top_hit.getSequence().toUnmodifiedString();
      ++sequence_is_topPSM[unmodified_sequence];
      sequence_charges[unmodified_sequence].insert(top_hit.getCharge());
      if (static_cast<int>(top_hit.getMetaValue("NuXL:isXL")) == 1)
      {
        ++sequence_is_XL[unmodified_sequence];
      }
      else
      {
        ++sequence_is_peptide[unmodified_sequence];
      }
    }
    for (auto & pid : peptide_ids)
    {
      for (auto & ph : pid.getHits())
      {
        const std::string& unmodified_sequence = ph.getSequence().toUnmodifiedString();
        if (sequence_is_topPSM.contains(unmodified_sequence))
        {  
          ph.setMetaValue("CountSequenceIsTop", sequence_is_topPSM[unmodified_sequence]);
          ph.setMetaValue("CountSequenceCharges", sequence_charges[unmodified_sequence].size());
          ph.setMetaValue("CountSequenceIsXL", sequence_is_XL[unmodified_sequence]);
          ph.setMetaValue("CountSequenceIsPeptide", sequence_is_peptide[unmodified_sequence]);
        }
      }
    }
/*
    // one hot encoding of adduct
    set<string> identified_adducts;
    for (auto & pid : peptide_ids)
    {
      for (auto & ph : pid.getHits())
      {
        identified_adducts.insert(ph.getMetaValue("NuXL:NA").toString());
      }
    } 

    for (auto& s : identified_adducts)
    {
      feature_set_ << std::string("NuXL:MS1Adduct_") + s;
    }

    for (auto & pid : peptide_ids)
    {
      for (auto & ph : pid.getHits())
      {
        string adduct = ph.getMetaValue("NuXL:NA");
        for (auto& s : identified_adducts)
        {
          size_t one_hot = (adduct == s) ? 1 : 0;
          ph.setMetaValue(std::string("NuXL:MS1Adduct_") + s, one_hot);
        }
      }
    } 
*/

    // protein identifications (leave as is...)
    protein_ids = vector<ProteinIdentification>(1);
    protein_ids[0].setDateTime(DateTime::now());
    protein_ids[0].setSearchEngine("OpenNuXL");
    protein_ids[0].setSearchEngineVersion(VersionInfo::getVersion());
    ProteinIdentification::SearchParameters search_parameters;
    search_parameters.db = getStringOption_("database");
    search_parameters.charges =StringUtils::toStr(getIntOption_("precursor:min_charge")) + ":" + StringUtils::toStr(getIntOption_("precursor:max_charge"));
    search_parameters.fixed_modifications = getStringList_("modifications:fixed");
    search_parameters.variable_modifications = getStringList_("modifications:variable");
    search_parameters.missed_cleavages = getIntOption_("peptide:missed_cleavages");
    search_parameters.fragment_mass_tolerance = getDoubleOption_("fragment:mass_tolerance");
    search_parameters.precursor_mass_tolerance = getDoubleOption_("precursor:mass_tolerance");
    search_parameters.precursor_mass_tolerance_ppm = getStringOption_("precursor:mass_tolerance_unit") == "ppm" ? true : false;
    search_parameters.fragment_mass_tolerance_ppm = getStringOption_("fragment:mass_tolerance_unit") == "ppm" ? true : false;
    search_parameters.digestion_enzyme = *ProteaseDB::getInstance()->getEnzyme(getStringOption_("peptide:enzyme"));
    search_parameters.setMetaValue("feature_extractor", "TOPP_PSMFeatureExtractor");
    search_parameters.setMetaValue("extra_features", ListUtils::concatenate(feature_set_, ","));

    protein_ids[0].setSearchParameters(search_parameters);
  }

  void mapPrecursorMassesToScans(const Int min_precursor_charge,
                                 const Int max_precursor_charge,
                                 const IntList &precursor_isotopes,
                                 const double small_peptide_mass_filter_threshold,
                                 const Size peptide_min_size,
                                 const PeakMap & spectra,
                                 multimap<double, pair<Size, int>> & multimap_mass_2_scan_index) const
  {
    Size fractional_mass_filtered(0), small_peptide_mass_filtered(0);

    for (MSExperiment::ConstIterator s_it = spectra.begin(); s_it != spectra.end(); ++s_it)
    {
      int scan_index = s_it - spectra.begin();
      vector<Precursor> precursor = s_it->getPrecursors();

      // there should only one precursor and MS2 should contain at least a few peaks to be considered (e.g. at least for every AA in the peptide)
      if (precursor.size() == 1 && s_it->size() >= peptide_min_size)
      {
        int precursor_charge = precursor[0].getCharge();

        if (precursor_charge < min_precursor_charge
         || precursor_charge > max_precursor_charge)
        {
          continue;
        }

        double precursor_mz = precursor[0].getMZ();

        // map (corrected) precursor mass to spectra
        for (int i : precursor_isotopes)
        {
          double precursor_mass = (double) precursor_charge * precursor_mz - (double) precursor_charge * Constants::PROTON_MASS_U;

          // corrected for monoisotopic misassignments of the precursor annotation
          if (i != 0) { precursor_mass -= i * Constants::C13C12_MASSDIFF_U; }

          if (getFlag_("NuXL:filter_fractional_mass"))
          {
            if (precursor_mass < 1750.0 && precursor_mass - floor(precursor_mass) < 0.2)
            {
              fractional_mass_filtered++;
              continue;
            }
          }

          if (precursor_mass < small_peptide_mass_filter_threshold)
          {
            small_peptide_mass_filtered++;
            continue;
          }

          multimap_mass_2_scan_index.insert(make_pair(precursor_mass, make_pair(scan_index, i)));
        }
      }
    }
  }

  // calculate PSMs using total loss scoring (no NA-shifted fragments) - used in fast scoring
  static void addPSMsTotalLossScoring_(
    const NuXLSpectrumIndex& si,
    NuXLScoringScratch& scratch,
    const std::string_view sequence,
    const Size & mod_pep_idx,
    const Size & na_mod_idx,
    const double & current_peptide_mass,
    const double & current_peptide_mass_without_NA,
    const double & exp_pc_mass,
    const ImmoniumIonsInPeptide & iip, 
    const int & isotope_error,
    const vector<double> & total_loss_template_z1_b_ions, 
    const vector<double> & total_loss_template_z1_y_ions, 
    const boost::math::normal & gaussian_mass_error,
    const double & fragment_mass_tolerance,
    const bool & fragment_mass_tolerance_unit_ppm,
    vector<NuXLAnnotatedHit> & annotated_hits,
#ifdef _OPENMP
    omp_lock_t & annotated_hits_lock,
#endif
    const Size& report_top_hits)
  {  
    const int & exp_pc_charge = si.spec->getPrecursors()[0].getCharge();

    float total_loss_score(0),
      tlss_MIC(0),
      tlss_err(1.0),
      tlss_Morph(0),
      tlss_modds(0),
      pc_MIC(0),
      im_MIC(0);

    size_t n_theoretical_peaks(0);

    const Size L = total_loss_template_z1_b_ions.size();
    scratch.resetCandidate();
    scratch.intensity_sum.assign(L, 0.0);
    scratch.b.assign(L, 0.0);
    scratch.y.assign(L, 0.0);
    scratch.a.assign(L, 0.0);
    scratch.peak_matched.assign(si.mz.size(), 0);
    const vector<double>& intensity_sum = scratch.intensity_sum;

    scorePeptideIons_(
      si,
      total_loss_template_z1_b_ions,
      total_loss_template_z1_y_ions,
      current_peptide_mass_without_NA,
      exp_pc_charge,
      iip,
      fragment_mass_tolerance,
      fragment_mass_tolerance_unit_ppm,
      scratch,
      total_loss_score,
      tlss_MIC,
      tlss_Morph,
      tlss_modds,
      tlss_err,
      pc_MIC,
      im_MIC,
      n_theoretical_peaks
    );

    const double tlss_total_MIC = tlss_MIC + im_MIC + (pc_MIC - floor(pc_MIC));

    // early-out if super bad score
    if (badTotalLossScore(total_loss_score, tlss_Morph, tlss_total_MIC)) { return; }

    const double mass_error_ppm = (current_peptide_mass - exp_pc_mass) / exp_pc_mass * 1e6;
    const double mass_error_score = pdf(gaussian_mass_error, mass_error_ppm) / pdf(gaussian_mass_error, 0.0);

    // add peptide hit
    NuXLAnnotatedHit ah;
    ah.mass_error_p = mass_error_score;

    ah.sequence = sequence; // copy view
    ah.peptide_mod_index = mod_pep_idx;
    ah.total_loss_score = total_loss_score;

    ah.MIC = tlss_MIC;
    ah.err = tlss_err;
    ah.Morph = tlss_Morph;
    ah.modds = tlss_modds;
    ah.immonium_score = im_MIC;
    ah.precursor_score = pc_MIC;

    ah.total_MIC = tlss_total_MIC;

    ah.NA_mod_index = na_mod_idx;
    ah.isotope_error = isotope_error;
    ah.n_theoretical_peaks = n_theoretical_peaks;
    auto range = make_pair(intensity_sum.begin(), intensity_sum.end());
    ah.ladder_score = ladderScore_(range) / (double)intensity_sum.size(); 
    range = longestCompleteLadder_(intensity_sum.begin(), intensity_sum.end());
    if (range.second != range.first) // see Mascot Percolator paper
    {
      ah.sequence_score = ladderScore_(range) / (double)intensity_sum.size();
    }

    // simple combined score in fast scoring:
    ah.score = calculateFastScore(ah); 

  #ifdef DEBUG_OpenNuXL
    LOG_DEBUG << "best score in pre-score: " << score << endl;
  #endif

  #ifdef _OPENMP
    omp_set_lock(&(annotated_hits_lock));
  #endif
    {
      annotated_hits.emplace_back(move(ah));

      // prevent vector from growing indefinitly (memory) but don't shrink the vector every time
      if (annotated_hits.size() >= 2 * report_top_hits)
      {
        std::partial_sort(annotated_hits.begin(), annotated_hits.begin() + report_top_hits, annotated_hits.end(), NuXLAnnotatedHit::hasBetterScore);
        annotated_hits.resize(report_top_hits); 
      }
    }
  #ifdef _OPENMP
    omp_unset_lock(&(annotated_hits_lock));
  #endif
  }

  // check for misannotation (absolute m/z instead of offset) and correct
  void checkAndCorrectIsolationWindows_(MSExperiment& e) const
  {
    int isolation_windows_reannotated(0);
    int isolation_windows_reannotation_error(0);

    for (MSSpectrum & s : e)
    {
      if (s.getMSLevel() == 2 && s.getPrecursors().size() == 1)
      {
        Precursor& p = s.getPrecursors()[0];
        if (p.getIsolationWindowLowerOffset() > 100.0 && p.getIsolationWindowUpperOffset() > 100.0)
        {
          // in most cases lower and upper offset contain the absolute values.
          // if that is the case we use those
          double left = -(p.getIsolationWindowLowerOffset() - p.getMZ());
          double right = p.getIsolationWindowUpperOffset() - p.getMZ();
          if (left > 0.0 && right > 0.0)
          {
            p.setIsolationWindowLowerOffset(left);
            p.setIsolationWindowUpperOffset(right);
          }
          else // in some files from PD the target m/z is sometimes outside the isolation window (bug?)
          {
            double half_w = (right - left) / 2.0;
            left = p.getMZ() - half_w;
            right = p.getMZ() + half_w;
            p.setIsolationWindowLowerOffset(left);
            p.setIsolationWindowUpperOffset(right);
            isolation_windows_reannotation_error++;
          }
          isolation_windows_reannotated++;          
        }
      }
    }

    if (isolation_windows_reannotated > 0)
    {
      OPENMS_LOG_WARN << "Isolation windows format was incorrect. Reannotated " << isolation_windows_reannotated << " precursors windows. " << endl;
      if (isolation_windows_reannotation_error > 0)
      {
        OPENMS_LOG_WARN << "Reannotation failed for " << isolation_windows_reannotation_error 
          << " precursors windows because the target m/z was outside of boundaries." << endl;
      }
    }
  }

  // returns iterator on start of longest non-zero sequence and end on one-after non-zero sequence (complete ladder)
  template<class Iterator>
  static pair<Iterator, Iterator> longestCompleteLadder_(Iterator b, Iterator e)
  {
    int max_l = 0;
    Iterator best_start(b);
    for (auto i = b; i != e;) // iterate once over vector
    {
      for (; i != e && *i <= 0.0; ++i) {}; // skip zeros
      if (i == e) // end?
      {
        return make_pair(best_start, best_start + max_l);
      }

      int l = 0;
      Iterator start(i);
      for (; i != e && *i > 0.0; ++i) { ++l; } // count sequence of non-zeros
      if (l > max_l) // longer sequence found?  
      {
        best_start = start;
        max_l = l;
      }

      if (i == e) // end?
      {
        return make_pair(best_start, best_start + max_l);
      }
    }
    return make_pair(best_start, best_start + max_l);
  }

  template<class Iterator>
  static float ladderScore_(pair<Iterator, Iterator> p)
  {
    float MIC(0);
    int count(0);
    for (; p.first != p.second; ++p.first)
    {
      if (*p.first > 0.0)
      {
        MIC += *p.first;
        ++count;
      }
    }
    return count + MIC; // Morph score of matched (complete / partial) ladder
  }

  /// Converts the Thermo .raw file @p in with ThermoRawFileParser into '<in>.mzML' (reused if it exists), with
  /// @p noise_data the noise sampled by the instrument ('-N'; for the S/N of isobaric reporter ions)
  std::string convertRawFile_(const std::string& in, bool no_peak_picking = false, bool noise_data = false)
  {
    writeLogInfo_("RawFileReader reading tool. Copyright 2016 by Thermo Fisher Scientific, Inc. All rights reserved");
    std::string net_executable = getStringOption_("NET_executable");
    TOPPBase::ExitCodes exit_code;
    std::vector<std::string> arguments;
    std::string out = in + ".mzML";
    // check if this file exists and not empty so we can skip further conversions
    if (!File::empty(out))
    {
      if (noise_data)
      {
        OPENMS_LOG_WARN << "Warning: reusing '" << out << "', converted from the .raw file by an earlier run. If it was converted "
                           "without the noise arrays (before OpenNuXL asked ThermoRawFileParser for them with '-N', or without "
                           "isobaric:type), the reporter ions get no signal-to-noise ratios: delete it to convert the .raw file again." << endl;
      }
      return out;
    }
#ifdef OPENMS_WINDOWSPLATFORM
    if (net_executable.empty())
    { // default on Windows: if no mono executable is set use the "native" .NET one
      arguments = {"-i=" + in, "--output_file=" + out, "-f=2", "-e"};
      if (no_peak_picking)  { arguments.push_back("--noPeakPicking"); }
      if (noise_data) { arguments.push_back("-N"); }
      exit_code = runExternalProcess_(getStringOption_("ThermoRaw_executable"), arguments);
    }
    else
    { // use e.g., mono
      arguments = {getStringOption_("ThermoRaw_executable"), "-i=" + in, "--output_file=" + out, "-f=2", "-e"};
      if (no_peak_picking)  { arguments.push_back("--noPeakPicking"); }
      if (noise_data) { arguments.push_back("-N"); }
      exit_code = runExternalProcess_(net_executable, arguments);
    }
#else
    // default on Mac, Linux: use mono
    net_executable = net_executable.empty() ? "mono" : net_executable;
    arguments = {getStringOption_("ThermoRaw_executable"), "-i=" + in, "--output_file=" + out, "-f=2", "-e"};
    if (no_peak_picking)  { arguments.push_back("--noPeakPicking"); }
    if (noise_data) { arguments.push_back("-N"); }
    exit_code = runExternalProcess_(net_executable, arguments);
#endif
    if (exit_code != ExitCodes::EXECUTION_OK)
    {
      OPENMS_LOG_ERROR << "File conversion from RAW file to mzML failed." << endl;
    }
    else
    {
      OPENMS_LOG_INFO << "Raw File successfuly converted to mzML." << endl;
      OPENMS_LOG_INFO << "Please delete it if not needed anymore." << endl;
    }
    return out;
  }

  // datastructure to store longest tag in unshifte/shifted sequence and tag spanning the XL position
  struct XLTags
  {
    size_t tag_unshifted = 0;
    size_t tag_shifted = 0;
    size_t tag_XLed = 0;  // tag that contains the transition from unshifted to shifted
  };


  XLTags getLongestABYLadderWithShift(
       const vector<double>& ab, 
       const vector<double>& y, 
       const vector<double>& ab_xl, 
       const vector<double>& y_xl)
  {
    OPENMS_PRECONDITION(ab.size() == y.size(), "b and y ion arrays must have same size");
    OPENMS_PRECONDITION(ab_xl.size() == y_xl.size(), "cross-linked b and y ion arrays must have same size");

    XLTags tags;

    const int n = (int)ab.size();

    // calculate longest consecutive unshifted / shifted sequence and longest sequence spanning unshifted + shifted residues
    vector<int> runAB(n, 0);
    size_t run(0);
    size_t max_ab_run(0);

    for (int l = 0; l != n; ++l)
    {
      if (ab[l] == 0) { run = 0; continue; }
      ++run;
      runAB[l] = run;
      if (run > max_ab_run) max_ab_run = run;
    }
    // runAB[i] now contains current run length e.g.: 000123400100 for prefix ions

    vector<int> runY(n, 0);
    run = 0;
    size_t max_y_run(0);
    for (int l = (int)n - 1; l >= 0; --l)
    {
      if (y[l] == 0) { run = 0; continue; }
      ++run;
      runY[l] = run;
      if (run > max_y_run) max_y_run = run;
    }
    // runY[i] now contains current run length e.g.: 000432100100 for suffix ions

    tags.tag_unshifted = std::max(max_ab_run, max_y_run);

    const size_t n_xl = ab_xl.size();
    if (n_xl != 0)
    {
      OPENMS_PRECONDITION(n_xl == n, "xl and non-xl arrays need to have same size");

      // for XL we calculate the runs in reverse order so we can later quickly calculate the maximum run
      // through non-cross-linked and cross-linked ions

      vector<int> runAB_XL(n_xl, 0);
      run = 0;
      size_t max_ab_shifted(0);
      for (int x = (int)n_xl - 1; x >= 0; --x) // note the reverse order
      {
        if (ab_xl[x] == 0) { run = 0; continue; }
        ++run;
        runAB_XL[x] = run;
        if (run > max_ab_shifted) max_ab_shifted = run;
      }
      // max_ab_shifted contains longest run of shifted ab ions
      // runAB_XL[i] now contains the longest run in X starting at position i e.g.: 00003210000 for prefix ions
    
      vector<int> runY_XL(n_xl, 0);
      run = 0;
      size_t max_y_shifted(0);
      for (int x = 0; x != (int)n_xl; ++x)
      {
        if (y_xl[x] == 0) { run = 0; continue; }
        ++run;
        runY_XL[x] = run;
        if (run > max_y_shifted) max_y_shifted = run;
      }
      // runY_XL[i] now contains the longest run in X starting at position i e.g.: 00001230000 for suffix ions

      tags.tag_shifted = std::max(max_ab_shifted, max_y_shifted);

      size_t maximum_ab_tag_length(0);

      // calculate maximum tag that spans linear intensities and at least one XLed amino acid for prefix ions
      for (Size i = 0; i < n_xl - 1; ++i)
      {
        if (runAB[i] == 0 || runAB_XL[i + 1] == 0) continue; // must have one cross-linked amino acid next to non-cross-linked amino acid
        const size_t tag_length = runAB[i] + runAB_XL[i + 1]; // tag length if cross-link is introduced at amino acid i+1
        if (tag_length > maximum_ab_tag_length) maximum_ab_tag_length = tag_length; 
      }

      size_t maximum_y_tag_length(0);

      // same for suffix ions
      for (Size i = 0; i < n_xl - 1; ++i)
      {
        if (runY_XL[i] == 0 || runY[i + 1] == 0) continue; // must have one cross-linked amino acid next to non-cross-linked amino acid
        const size_t tag_length = runY_XL[i] + runY[i + 1]; // tag length with cross-linked part and non-cross-linked
        if (tag_length > maximum_y_tag_length) maximum_y_tag_length = tag_length; 
      }
      tags.tag_XLed = std::max(maximum_ab_tag_length, maximum_y_tag_length);
    }
     
    return tags;
  }

  XLTags getLongestLadderWithShift(const vector<double>& intL, const vector<double>& intXL)
  {
    // calculate longest consecutive unshifted / shifted sequence and longest sequence spanning unshifted + shifted residues
    XLTags tags;             
    vector<int> prefixRunL(intL.size(), 0);
    size_t run(0);
    for (int l = 0; l != (int)intL.size(); ++l)
    {
      if (intL[l] == 0) { run = 0; continue; }
      ++run;
      prefixRunL[l] = run;
      if (run > tags.tag_unshifted) tags.tag_unshifted = run;
    }
    // tags.tag_unshifted contains longest run
    // prefixRunL[i] now contains current run length e.g.: 000123400100 for prefix ions

    vector<int> suffixRunL(intL.size(), 0);
    run = 0;
    for (int l = (int)intL.size() - 1; l >= 0; --l)
    {
      if (intL[l] == 0) { run = 0; continue; }
      ++run;
      suffixRunL[l] = run;
    }
    // suffixRunL[i] now contains current run length e.g.: 000432100100 for suffix ions

    if (!intXL.empty())
    {
      // for XL we calculate the runs in reverse order so we can later quickly calculate the maximum run
      // through non-cross-linked and cross-linked ions

      vector<int> prefixRunX(intXL.size(), 0);
      run = 0;
      for (int x = (int)intXL.size() - 1; x >= 0; --x) // note the reverse order
      {
        if (intXL[x] == 0) { run = 0; continue; }
        ++run;
        prefixRunX[x] = run;
        if (run > tags.tag_shifted) tags.tag_shifted = run;
      }
      // tags.tag_shifted contains longest run
      // prefixRunX[i] now contains the longest run in X starting at position i e.g.: 00003210000 for prefix ions
    
      vector<int> suffixRunX(intXL.size(), 0);
      run = 0;
      for (int x = 0; x != (int)intXL.size(); ++x)
      {
        if (intXL[x] == 0) { run = 0; continue; }
        ++run;
        suffixRunX[x] = run;
      }
      // suffixRunX[i] now contains the longest run in X starting at position i e.g.: 00001230000 for suffix ions

      size_t maximum_tag_length(0);

      // calculate maximum tag that spans linear intensities and at least one XLed amino acid for prefix ions
      for (Size i = 0; i < intXL.size() - 1; ++i)
      {
        if ( prefixRunL[i] == 0 || prefixRunX[i + 1] == 0) continue; // must have one cross-linked amino acid next to non-cross-linked amino acid
        const size_t tag_length = prefixRunL[i] + prefixRunX[i + 1]; // tag length if cross-link is introduced at amino acid i+1
        if (tag_length > maximum_tag_length) maximum_tag_length = tag_length; 
      }

      // same for suffix ions
      for (Size i = 0; i < intXL.size() - 1; ++i)
      {
        if (suffixRunX[i] == 0 || suffixRunL[i + 1] == 0) continue; // must have one cross-linked amino acid next to non-cross-linked amino acid
        const size_t tag_length = suffixRunX[i] + suffixRunL[i + 1]; // tag length with cross-linked part and non-cross-linked
        if (tag_length > maximum_tag_length) maximum_tag_length = tag_length; 
      }
      tags.tag_XLed = maximum_tag_length;
    }
    return tags;
  }

  ExitCodes correctPrecursors(MSExperiment& ms_centroided)
  {
    //-------------------------------------------------------------
    // HighRes Precursor Mass Correction
    //-------------------------------------------------------------
    std::vector<double> deltaMZs, mzs, rts;
    std::set<Size> corrected_to_highest_intensity_peak = PrecursorCorrection::correctToHighestIntensityMS1Peak(
      ms_centroided, 
      0.01, // check if we can estimate this from data (here it is given in m/z not ppm)
      false, // is ppm = false
      deltaMZs, 
      mzs, 
      rts
      );      
    writeLogInfo_("Info: Corrected " + StringUtils::toStr(corrected_to_highest_intensity_peak.size()) + " precursors.");
    if (!deltaMZs.empty())
    {
      vector<double> deltaMZs_ppm, deltaMZs_ppmabs;
      for (Size i = 0; i != deltaMZs.size(); ++i)
      {
        deltaMZs_ppm.push_back(Math::getPPM(mzs[i], mzs[i] + deltaMZs[i]));
        deltaMZs_ppmabs.push_back(Math::getPPMAbs(mzs[i], mzs[i] + deltaMZs[i]));
      }

      double median = Math::median(deltaMZs_ppm.begin(), deltaMZs_ppm.end());
      double MAD =  Math::MAD(deltaMZs_ppm.begin(), deltaMZs_ppm.end(), median);
      double median_abs = Math::median(deltaMZs_ppmabs.begin(), deltaMZs_ppmabs.end());
      double MAD_abs = Math::MAD(deltaMZs_ppmabs.begin(), deltaMZs_ppmabs.end(), median_abs);
      writeLogInfo_("Precursor correction to highest intensity peak:\n  median delta m/z  = " 
        + StringUtils::toStr(median) + " ppm  MAD = " + StringUtils::toStr(MAD)
        + "\n  median delta m/z (abs.) = " + StringUtils::toStr(median_abs) 
        + " ppm  MAD = " + StringUtils::toStr(MAD_abs));
    }

      FeatureMap features;    
    {
      MSExperiment e(ms_centroided); // FFM seems to delete passed spectra
      FeatureFinderMultiplexAlgorithm algorithm;
      Param p = algorithm.getParameters();
      p.setValue("algorithm:labels", ""); // label-free
      p.setValue("algorithm:charge", "2:5");
      p.setValue("algorithm:rt_typical", 30.0);
      p.setValue("algorithm:rt_band", 3.0); // max 3 seconds shifts between isotopic traces
      p.setValue("algorithm:rt_min", 4.0);
      p.setValue("algorithm:spectrum_type", "centroid");
      algorithm.setParameters(p);
      algorithm.run(e, true);
      features = algorithm.getFeatureMap(); 
      writeLogInfo_("Detected peptides: " + StringUtils::toStr(features.size()));
    }

    set<Size> correct_to_nearest_feature = PrecursorCorrection::correctToNearestFeature(
      features, 
      ms_centroided, 
      20.0, 
      0.01, 
      false, 
      true, 
      false, 
      false, 
      3, 
      10);
    writeLogInfo_("Precursor correction to feature:\n  succesful in = " 
      + StringUtils::toStr(correct_to_nearest_feature.size()) + " cases.");

    return EXECUTION_OK;
  }

  void optimizeFDR(PeptideIdentificationList& peptide_ids)
  {
    size_t most_XLs{0};
    double best_p{1}, best_q{1};
  
    double max_rt = 0.01;  
    double max_pl_modds = 0.01;
    double max_modds = 0.01;
    double max_mass_error_p = 0.01;
//    double max_wTop50 = 0;
//    double max_length = 0;

    PeptideIdentificationList pids{peptide_ids};
    for (auto& pid : pids)
    {
      if (pid.getRT() > max_rt) max_rt = pid.getRT(); 
      auto hits = pid.getHits();
      for (auto& h : hits)
      {
//        if (h.getSequence().size() > max_length) max_length = h.getSequence().size();

        if ((double)h.getMetaValue("NuXL:pl_modds") > max_pl_modds) max_pl_modds = h.getMetaValue("NuXL:pl_modds");
        if ((double)h.getMetaValue("NuXL:modds") > max_modds) max_modds = h.getMetaValue("NuXL:modds");
        if ((double)h.getMetaValue("NuXL:mass_error_p") > max_mass_error_p) max_mass_error_p = h.getMetaValue("NuXL:mass_error_p");
//        if ((double)h.getMetaValue("NuXL:wTop50") > max_wTop50) max_wTop50 = h.getMetaValue("NuXL:wTop50");
      }
    }

    for (double q = 0.0; q < 1.01; q = q + 0.1)
    for (double p = 0.0; p < 1.01; p = p + 0.1)
    {
      PeptideIdentificationList pids{peptide_ids};
      for (auto& pid : pids)
      {
        auto hits = pid.getHits();
        for (auto& h : hits)
        {
          const double pl_modds = (double)h.getMetaValue("NuXL:pl_modds") / max_pl_modds;
          const double modds = (double)h.getMetaValue("NuXL:modds") / max_modds;
          const double pc_err = (double)h.getMetaValue("NuXL:mass_error_p") / max_mass_error_p;
//          const double wTop50 = (double)h.getMetaValue("NuXL:wTop50") / max_wTop50;
//          const double length = (double)h.getSequence().size() / max_length;
          const double w1 = (1.0 - p) * modds + p * pl_modds;
          const double w2 = (1.0 - q) * w1 + q * pc_err;
//          const double w2 = (1.0 - q) * w1 - q * length;
//          const double w2 = (1.0 - q) * w1 - q * wTop50;
          h.setScore(w2);
        }
        pid.setHits(hits);
        pid.sort();
        // iterate over peptide hits and set rank
        vector<PeptideHit>& phs = pid.getHits();
        for (Size r = 0; r != phs.size(); ++r) 
        { 
          phs[r].setRank(static_cast<int>(r)); 
        }
      }
      NuXLFDR fdr(1);
      PeptideIdentificationList pep_pi, xl_pi;
      fdr.calculatePeptideAndXLQValueAtPSMLevel(pids, pep_pi, xl_pi);
      IDFilter::keepNBestHits(xl_pi, 1);
      IDFilter::filterHitsByScore(pep_pi, 0.01); // 1% peptide FDR, TODO: pROC
      IDFilter::filterHitsByScore(xl_pi, 0.1); // 10% XL FDR, TODO: pROC
      IDFilter::removeEmptyIdentifications(xl_pi);
      IDFilter::removeEmptyIdentifications(pep_pi);
      //cout << "p/q: " << p << "/" << q << " most XLs: " << most_XLs << " current: " << xl_pi.size() << endl;
      if (xl_pi.size() + pep_pi.size() > most_XLs)
      {
        most_XLs = xl_pi.size() + pep_pi.size();
        best_p = p;
        best_q = q;
        OPENMS_LOG_DEBUG << "found better p/q: " << p << "/" << q << " most: " << most_XLs << " current: " << xl_pi.size() << endl;
      }
    }

    // apply best weighting
    for (auto& pid : peptide_ids)
    {
      auto hits = pid.getHits();
      for (auto& h : hits)
      {
        const double pl_modds = (double)h.getMetaValue("NuXL:pl_modds") / max_pl_modds;
        const double modds = (double)h.getMetaValue("NuXL:modds") / max_modds;
        const double pc_err = (double)h.getMetaValue("NuXL:mass_error_p") / max_mass_error_p;
//        const double length = (double)h.getSequence().size() / max_length;
//        const double wTop50 = (double)h.getMetaValue("NuXL:wTop50") / max_wTop50;
        const double w1 = (1.0 - best_p) * modds + best_p * pl_modds;
        const double w2 = (1.0 - best_q) * w1 + best_q * pc_err;
//        const double w2 = (1.0 - best_q) * w1 + best_q * length;
//        const double w2 = (1.0 - best_q) * w1 - best_q * wTop50;
        h.setScore(w2);
      }
      pid.setHits(hits);
      pid.sort();
    }
  }

  std::tuple<IMFormat, DriftTimeUnit> getMS2IMType(const MSExperiment& spectra)
  {
    IMFormat IM_format = IMTypes::determineIMFormat(spectra, 2);
    DriftTimeUnit IM_unit = DriftTimeUnit::NONE;
    if (IM_format == IMFormat::IM_SPECTRUM)
    {
      OPENMS_LOG_INFO << "Ion Mobility annotated at the spectrum level." << std::endl;

      auto im_it = std::find_if_not(spectra.begin(), spectra.end(), 
        [](const MSSpectrum& s) 
        {  // skip non-MS2 spectra and spectra without DriftTime annotation
          if (s.getMSLevel() != 2) 
            return true; 
          return s.getDriftTimeUnit() == DriftTimeUnit::NONE; 
        });

      if (im_it != spectra.end())
      {
        IM_unit = im_it->getDriftTimeUnit();      
      }
    }
    else if (IM_format == IMFormat::NONE)
    {
      OPENMS_LOG_INFO << "No Ion Mobility annotated at the spectrum level." << std::endl;
    }
    else if (IM_format == IMFormat::IM_PEAK)
    {
      OPENMS_LOG_INFO << "Per-peak Ion Mobility not supported. IM values need to be annotated at the spectrum level." << std::endl;
    }
    return make_tuple(IM_format, IM_unit);
  }

  void convertVSSCToCCS(MSExperiment& spectra)
  { // confirmed values with alpha and MaxQuant
    OPENMS_LOG_INFO << "Converting 1/k0 to CCS values." << std::endl;
    for (auto& s : spectra)
    {
      // spectra without convertible IM (no precursor / no IM / missing charge) get their IM cleared,
      // so downstream code (e.g. fillSpectrumID_) never mixes raw 1/K0 with CCS values.
      if (s.getPrecursors().empty())
      {
        s.setDriftTime(0.0);
        s.setDriftTimeUnit(DriftTimeUnit::NONE);
        continue;
      }
      const double IM = s.getDriftTime();
      const double mz = s.getPrecursors()[0].getMZ();
      const int charge = s.getPrecursors()[0].getCharge();
      if (IM <= 0.0 || mz <= 0.0 || charge == 0)
      {
        s.setDriftTime(0.0);
        s.setDriftTimeUnit(DriftTimeUnit::NONE);
        continue;
      }
      const double CCS = IMTypes::oneOverK0ToCCS(IM, mz, charge); // Mason-Schamp equation
      s.setDriftTime(CCS);
      s.setDriftTimeUnit(DriftTimeUnit::CCS);
    }
  }

  void filterPeakInterference_(PeakMap& spectra, const unordered_map<std::string, PrecursorPurity::PurityScores>& purities, double fragment_mass_tolerance = 20.0, bool fragment_mass_tolerance_unit_ppm = true)
  {
    double filtered_peaks_count{0};
    size_t filtered_spectra{0};
    for (auto& s : spectra)
    {
      unordered_set<size_t> idx_to_remove;
      auto it = purities.find(s.getNativeID());
      if (it != purities.end())
      {        
        for (const auto& interfering_peak : it->second.interfering_peaks)
        {
          const double max_dist_dalton = fragment_mass_tolerance_unit_ppm ? interfering_peak.getMZ()  * fragment_mass_tolerance * 1e-6 : fragment_mass_tolerance;
          auto pos = s.findNearest(interfering_peak.getMZ(), max_dist_dalton, max_dist_dalton); 
          if (pos != -1) 
          {
            idx_to_remove.insert(pos);
          }
        }
        vector<size_t> idx_to_keep; // inverse
        for (size_t i = 0; i != s.size(); ++i)
        { // add indices we don't want to remove
          if (!idx_to_remove.contains(i)) idx_to_keep.push_back(i);
        }
        filtered_peaks_count += idx_to_remove.size();
        s.select(idx_to_keep);
      }
      ++filtered_spectra;
    } 
    OPENMS_LOG_INFO << "Filtered out " << filtered_peaks_count << " peaks in total that matched to precursor interference." << endl;
    if (filtered_spectra > 0) OPENMS_LOG_INFO << "  On average " << filtered_peaks_count / (double)filtered_spectra << " peaks per MS2." << endl;
  }

  ExitCodes main_(int, const char**) override
  {
    ProgressLogger progresslogger;
    progresslogger.setLogType(log_type_);

    // Parameter: Input
    const std::string in = inputPath_();

    // The spectra read by all steps below: the input itself (mzML, Thermo .raw with native support, Bruker .d, mzPeak), the
    // mzML that ThermoRawFileParser converts a .raw input into (OpenMS without native Thermo RAW support), or the recalibrated
    // mzML written by 'pcrecalibration' (see below)
    std::string in_spectra = in;
#ifndef WITH_THERMO_RAW
    if (FileHandler::getType(in) == FileTypes::RAW)
    {
      // with the noise arrays for the S/N of the reporter ions
      in_spectra = convertRawFile_(in, false, getStringOption_("isobaric:type") != "none");
    }
#endif
    // -out_qpx: the QPX mz view of the PSMs' spectra, read again from this file (before 'pcrecalibration' replaces it)
    const std::string qpx_spectra_file = in_spectra;
    const std::string out_qpx_dir = getOutputDirOption("out_qpx"); // (empty if not set)

    std::string out_idxml = getStringOption_("out");
    std::string in_db = getStringOption_("database");

    std::string out_xl_idxml = getStringOption_("out_xls");

    // create extra output directory if set
    std::string extra_output_directory = getStringOption_("output_folder");
    if (!extra_output_directory.empty())
    {
      // convert path to absolute path
      extra_output_directory = File::absolutePath(extra_output_directory);

      // create directory if not present
      if (!File::exists(extra_output_directory))
      {
        File::makeDir(extra_output_directory);
      }
    }

    //
    Int min_precursor_charge = getIntOption_("precursor:min_charge");
    Int max_precursor_charge = getIntOption_("precursor:max_charge");
    double precursor_mass_tolerance = getDoubleOption_("precursor:mass_tolerance");
    double fragment_mass_tolerance = getDoubleOption_("fragment:mass_tolerance");
    bool fragment_mass_tolerance_unit_ppm = (getStringOption_("fragment:mass_tolerance_unit") == "ppm");
    bool generate_decoys = getStringOption_("NuXL:decoys") == "true";
    // with unspecific cleavage, the digest contains the peptides without the initial methionine already
    NuXLIsobaricQuantification::Settings isobaric_settings;
    isobaric_settings.type = getStringOption_("isobaric:type");
    isobaric_settings.isotope_correction = getStringOption_("isobaric:isotope_correction") == "true";
    isobaric_settings.correction_matrix = getStringList_("isobaric:correction_matrix");
    isobaric_settings.reporter_resolution = getStringOption_("isobaric:reporter_resolution");
    isobaric_settings.reporter_mass_shift = getDoubleOption_("isobaric:reporter_mass_shift");
    isobaric_settings.min_reporter_intensity = getDoubleOption_("isobaric:min_reporter_intensity");
    isobaric_settings.sn_subtract_baseline = getStringOption_("isobaric:sn_subtract_baseline") == "true";
    const std::vector<std::string> isobaric_channels = NuXLIsobaricQuantification::channelNames(isobaric_settings.type);
    if (isobaric_settings.reporter_resolution != "nominal" && isobaric_settings.type != "none" && isobaric_settings.type != "tmt6plex")
    {
      OPENMS_LOG_ERROR << "'isobaric:reporter_resolution' applies to TMT 6-plex only, not to " << isobaric_settings.type << "." << endl;
      return ILLEGAL_PARAMETERS;
    }
    try
    {
      NuXLIsobaricQuantification::checkSettings(isobaric_settings); // before the search, not after it
    }
    catch (const Exception::BaseException& e)
    {
      // e.g. a malformed 'isobaric:correction_matrix', or an 'isobaric:reporter_mass_shift' too wide for the channels
      OPENMS_LOG_ERROR << "Invalid isobaric settings for " << isobaric_settings.type << ": " << e.what() << endl;
      return ILLEGAL_PARAMETERS;
    }

    const bool lfq = getStringOption_("lfq:enabled") == "true";
    NuXLLabelFreeQuantification::Settings lfq_settings;
    lfq_settings.mz_window = getDoubleOption_("lfq:mz_window");
    lfq_settings.peak_width = getDoubleOption_("lfq:peak_width");
    lfq_settings.mapping_tolerance = getDoubleOption_("lfq:mapping_tolerance");
    lfq_settings.n_isotopes = static_cast<Size>(getIntOption_("lfq:n_isotopes"));

    const bool clip_nterm_methionine = getStringOption_("peptide:clip_nterm_methionine") == "true"
      && getStringOption_("peptide:enzyme") != EnzymaticDigestion::UnspecificCleavage;
    Size decoy_factor = static_cast<Size>(getIntOption_("NuXL:decoy_factor"));

    StringList filter = getStringList_("filter");
    bool filter_pc_mass_error = find(filter.begin(), filter.end(), "filter_pc_mass_error") != filter.end();
    bool impute_decoy_medians = find(filter.begin(), filter.end(), "impute_decoy_medians") != filter.end();
    bool filter_bad_partial_loss_scores = find(filter.begin(), filter.end(), "filter_bad_partial_loss_scores") != filter.end();

    bool autotune = find(filter.begin(), filter.end(), "autotune") != filter.end();
    bool idfilter = find(filter.begin(), filter.end(), "idfilter") != filter.end();
    bool spectrumclusterfilter = find(filter.begin(), filter.end(), "spectrumclusterfilter") != filter.end();
    bool pcrecalibration = find(filter.begin(), filter.end(), "pcrecalibration") != filter.end();
    bool optimize = find(filter.begin(), filter.end(), "optimize") != filter.end();
    bool RTpredict = find(filter.begin(), filter.end(), "RTpredict") != filter.end();

    if (pcrecalibration) 
    { // recalibrate data and store in file {input_file_name}_pc.mzML, next to the input (whatever its format: for a
      // natively read Thermo 'run.raw' or a Bruker 'run.d' directory it is 'run_pc.mzML' beside it), which all later steps read
      MSExperiment e;
      loadSpectra_(in_spectra, e);
      correctPrecursors(e);
      in_spectra = FileHandler::stripExtension(in_spectra) + "_pc.mzML";
      OPENMS_LOG_INFO << "Writing calibrated file to: " << in_spectra << endl;
      MzMLFile().store(in_spectra, e);
    }

    InternalCalibration ic; // only filled if pcrecalibration is set and there are enough calibrants

    // autotune (only works if non-XL peptides present)
    set<std::string> skip_peptide_spectrum;
    double global_fragment_error(0);
    double qpx_fragment_shift_ppm(0); // the global fragment error 'pcrecalibration' corrected the searched spectra by (-out_qpx)

    if (autotune || idfilter)
    {
      SimpleSearchEngineAlgorithm sse;
      vector<ProteinIdentification> prot_ids;
      PeptideIdentificationList pep_ids;
      Param p = sse.getParameters();
      p.setValue("precursor:mass_tolerance", precursor_mass_tolerance);
      p.setValue("precursor:mass_tolerance_unit", getStringOption_("precursor:mass_tolerance_unit"));
      p.setValue("fragment:mass_tolerance", fragment_mass_tolerance);
      p.setValue("fragment:mass_tolerance_unit", getStringOption_("fragment:mass_tolerance_unit"));
      auto var_mods = ListUtils::create<std::string>(getStringList_("modifications:variable"));
      if (find(var_mods.begin(), var_mods.end(), "Phospho (S)") == var_mods.end()) { var_mods.push_back("Phospho (S)"); }
      if (find(var_mods.begin(), var_mods.end(), "Phospho (T)") == var_mods.end()) { var_mods.push_back("Phospho (T)"); }
      if (find(var_mods.begin(), var_mods.end(), "Phospho (Y)") == var_mods.end()) { var_mods.push_back("Phospho (Y)"); }
      if (find(var_mods.begin(), var_mods.end(), "Oxidation (M)") == var_mods.end()) { var_mods.push_back("Oxidation (M)"); }
      auto fixed_mods = ListUtils::create<std::string>(getStringList_("modifications:fixed"));
      p.setValue("modifications:fixed", fixed_mods);
      p.setValue("modifications:variable", var_mods);
      p.setValue("modifications:variable_max_per_peptide", 2);
      p.setValue("peptide:missed_cleavages", 2);
      p.setValue("precursor:isotopes", IntList{0, 1});
      p.setValue("decoys", generate_decoys ? "true" : "false");
      p.setValue("FDR:PSM", 0.0); // disable built-in FDR — OpenNuXL handles FDR filtering separately
      p.setValue("enzyme", getStringOption_("peptide:enzyme"));
      p.setValue("annotate:PSM", 
        vector<string>{
          Constants::UserParam::FRAGMENT_ERROR_MEDIAN_PPM_USERPARAM, 
          Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM,
          Constants::UserParam::MATCHED_PREFIX_IONS_FRACTION,
          Constants::UserParam::MATCHED_SUFFIX_IONS_FRACTION
        });
      sse.setParameters(p);
      OPENMS_LOG_INFO << "Running autotune..." << endl;
      sse.search(in_spectra, in_db, prot_ids, pep_ids);      

      if (RTpredict)
      {
        NuXLRTPrediction rt_pred;
        auto peptides = pep_ids; 
        FalseDiscoveryRate().apply(peptides);
        IDFilter::filterHitsByScore(peptides, 0.05);
        IDFilter::removeDecoyHits(peptides);
         IDFilter::keepBestPerPeptide(peptides, true, true, 1);
        rt_pred.train(in_spectra, peptides, prot_ids);
        rt_pred.predict(pep_ids);

        // add RT prediction as extra feature for percolator      
        auto search_parameters = prot_ids[0].getSearchParameters();
        std::string new_features = StringUtils::toStr(search_parameters.getMetaValue("extra_features")) + std::string(",RT_error,RT_predict");
        search_parameters.setMetaValue("extra_features", new_features);
        prot_ids[0].setSearchParameters(search_parameters);
      }

/// try to run percolator
      {    
        vector<ProteinIdentification> perc_prot_ids;
        PeptideIdentificationList perc_pep_ids;

        bool sufficient_PSMs_for_score_recalibration = pep_ids.size() > 1000;
        // (not by replacing ".idXML": with another spelling of the extension, e.g. ".idxml", it would be the
        // PercolatorAdapter input and output)
        const std::string weights_out = FileHandler::stripExtension(out_idxml) + "_sse_perc.weights";
        std::string percolator_executable;
        // only try to call percolator if we have some PSMs
        const Recalibration_ recalibration = sufficient_PSMs_for_score_recalibration ? recalibration_(percolator_executable)
                                                                                     : Recalibration_::NONE;
        if (recalibration == Recalibration_::BUILTIN)
        {
          // in this process, on copies: the search's PSMs stay as they are
          perc_prot_ids = prot_ids;
          perc_pep_ids = pep_ids;
          if (rescoreInProcess_(perc_prot_ids, perc_pep_ids, "q-value", false, weights_out))
          {
            // generate filtered results
            IDFilter::keepNBestHits(perc_pep_ids, 1);
            IDFilter::removeUnreferencedProteins(perc_prot_ids, perc_pep_ids);
          }
          else
          {
            OPENMS_LOG_WARN << "Score recalibration failed in IDFilter. Using original results." << endl;
            perc_prot_ids.clear();
            perc_pep_ids.clear();
          }
        }
        else if (recalibration == Recalibration_::EXECUTABLE)
        {
          std::vector<std::string> process_params = percolatorExecutableParams_(percolator_executable, weights_out);
          std::string perc_in = out_idxml;
          StringUtils::substitute(perc_in, ".idXML", "_sse_perc_in.idXML");
          IdXMLFile().store(perc_in, prot_ids, pep_ids);

          // run percolator on idXML
          std::string perc_out = out_idxml;
          StringUtils::substitute(perc_out, ".idXML", "_sse_perc_out.idXML");
           
          process_params.insert(process_params.end(), {"-in", perc_in, "-out", perc_out,
                       "-train_best_positive",
                       "-score_type", "q-value",
                       "-post_processing_tdc"});

          if (getStringOption_("peptide:enzyme") == "Lys-C")
          {
            process_params.push_back("-enzyme"); process_params.push_back("lys-c");
          }

          TOPPBase::ExitCodes exit_code = runExternalProcess_(percolatorAdapterExecutable_(), process_params);

          if (exit_code != EXECUTION_OK) 
          { 
            OPENMS_LOG_WARN << "Score recalibration failed in IDFilter. Using original results." << endl; 
          }
          else
          { 
            // load back idXML
            IdXMLFile().load(perc_out, perc_prot_ids, perc_pep_ids);
 
            // generate filtered results
            IDFilter::keepNBestHits(perc_pep_ids, 1);
            IDFilter::removeUnreferencedProteins(perc_prot_ids, perc_pep_ids);
          }
        }

        OPENMS_LOG_INFO << "Filtering ..." << endl;
        IDFilter::filterHitsByScore(perc_pep_ids, 0.01); // 1% PSM-FDR
        IDFilter::removeEmptyIdentifications(perc_pep_ids);
        OPENMS_LOG_INFO << "Peptide PSMs at 1% FDR: " << perc_pep_ids.size() << endl;

        // ID-filter part for linear peptides
        if (idfilter)
        {
          for (const auto& pi : perc_pep_ids)
          {
            skip_peptide_spectrum.insert(StringUtils::toStr(pi.getMetaValue("spectrum_reference"))); // get native id
          }
        }

        if (spectrumclusterfilter)
        {
          Size skipped_similar_spectra(0);
          // load MS2 map
          PeakMap spectra;
          PeakFileOptions options;
          options.clearMSLevels();
          options.addMSLevel(2);
          loadSpectra_(in_spectra, spectra, options, log_type_);
          spectra.sortSpectra(true);
          SpectrumLookup lookup;
          lookup.readSpectra(spectra);
          // build kdtree
          Param p;
          p.setValue("rt_tol", 60.0);
          p.setValue("mz_tol", precursor_mass_tolerance);
          p.setValue("mz_unit", "ppm");
          FeatureMap fmap;
          for (Size i = 0; i != spectra.size(); ++i)
          {
            const MSSpectrum& s = spectra[i];
            
            Feature feat;
            feat.setMZ(s.getPrecursors()[0].getMZ());
            feat.setRT(s.getRT());
            feat.setMetaValue("native_id", s.getNativeID());
            fmap.push_back(feat);
          }
          vector<FeatureMap> fmaps;
          fmaps.push_back(std::move(fmap));
          KDTreeFeatureMaps kdtree(fmaps, p);

          // filter all coeluting MS2 with high spectral similarity to identified one
          for (const auto& pi : perc_pep_ids)
          {
            std::string this_native_id = StringUtils::toStr(pi.getMetaValue("spectrum_reference"));

            std::vector<Size> result_indices;

            // find neighbors
            double m = Math::ppmToMass(precursor_mass_tolerance, pi.getMZ());
            kdtree.queryRegion(pi.getRT() - 60.0, pi.getRT() + 60.0, pi.getMZ() - m, pi.getMZ() + m, result_indices);
            
            if (result_indices.size() > 1)
            {
              for (Size ix : result_indices)
              {
                auto f = kdtree.feature(ix);
                const std::string other_native_id = StringUtils::toStr(f->getMetaValue("native_id"));

                // skip self-comparison and already identified spectra
                if (this_native_id == other_native_id || skip_peptide_spectrum.contains(other_native_id)) continue;

                const MSSpectrum& this_spec = spectra[lookup.findByNativeID(this_native_id)];
                const MSSpectrum& other_spec = spectra[lookup.findByNativeID(other_native_id)];
                BinnedSpectrum bs1 (this_spec, BinnedSpectrum::DEFAULT_BIN_WIDTH_LOWRES, false, 1, BinnedSpectrum::DEFAULT_BIN_OFFSET_LOWRES);
                BinnedSpectrum bs2 (other_spec, BinnedSpectrum::DEFAULT_BIN_WIDTH_LOWRES, false, 1, BinnedSpectrum::DEFAULT_BIN_OFFSET_LOWRES); 
                const float contrast_angle = BinnedSpectralContrastAngle()(bs1, bs2);
                if (contrast_angle > 0.9) 
                {
                  skip_peptide_spectrum.insert(other_native_id);
                  skipped_similar_spectra++;
                }
              }
            }
          }
          OPENMS_LOG_INFO << "Excluded coelution precursors with high spectral similarity: " << skipped_similar_spectra << endl;           
        }
      }
////////// end percolator part

      OPENMS_LOG_INFO << "Calculating FDR..." << endl;
      FalseDiscoveryRate fdr;
      fdr.apply(pep_ids);
      OPENMS_LOG_INFO << "Filtering ..." << endl;
      IDFilter::filterHitsByScore(pep_ids, 0.01); // 1% PSM-FDR
      IDFilter::removeEmptyIdentifications(pep_ids);
      OPENMS_LOG_INFO << "Peptide PSMs at 1% FDR (no percolator): " << pep_ids.size() << endl;
 
      if (pep_ids.size() > 100)
      {
        vector<double> median_fragment_error_ppm_abs;
        vector<double> median_fragment_error_ppm;
        vector<double> precursor_error_ppm;
        double mean_prefix_ions_fraction{}, mean_suffix_ions_fraction{};
        for (const auto& pi : pep_ids)
        {
          const PeptideHit& ph = pi.getHits()[0];
          if (ph.metaValueExists(Constants::UserParam::MATCHED_PREFIX_IONS_FRACTION))
          {
            mean_prefix_ions_fraction += (double)ph.getMetaValue(Constants::UserParam::MATCHED_PREFIX_IONS_FRACTION);
          }

          if (ph.metaValueExists(Constants::UserParam::MATCHED_SUFFIX_IONS_FRACTION))
          {
            mean_suffix_ions_fraction += (double)ph.getMetaValue(Constants::UserParam::MATCHED_SUFFIX_IONS_FRACTION);
          }

          if (ph.metaValueExists(Constants::UserParam::FRAGMENT_ERROR_MEDIAN_PPM_USERPARAM))
          {
            //cout << ph.getMetaValue("median_fragment_error_ppm") << endl;
            double fragment_error = (double)ph.getMetaValue(Constants::UserParam::FRAGMENT_ERROR_MEDIAN_PPM_USERPARAM);
            median_fragment_error_ppm_abs.push_back(fabs(fragment_error));
            median_fragment_error_ppm.push_back(fragment_error);
          }
          if (ph.metaValueExists(Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM))
          {
            precursor_error_ppm.push_back((double)ph.getMetaValue(Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM));
          }
        }
        sort(median_fragment_error_ppm_abs.begin(), median_fragment_error_ppm_abs.end());
        sort(median_fragment_error_ppm.begin(), median_fragment_error_ppm.end());
        sort(precursor_error_ppm.begin(), precursor_error_ppm.end());

        // use 68-percentile as in identipy
        double new_fragment_mass_tolerance = 4.0 * median_fragment_error_ppm_abs[median_fragment_error_ppm_abs.size() * 0.68]; 
        global_fragment_error = median_fragment_error_ppm[median_fragment_error_ppm.size() * 0.5]; // median of all fragment errors
        double left_precursor_mass_tolerance = precursor_error_ppm[precursor_error_ppm.size() * 0.005];
        double median_precursor_mass_tolerance = precursor_error_ppm[precursor_error_ppm.size() * 0.5];
        double right_precursor_mass_tolerance = precursor_error_ppm[precursor_error_ppm.size() * 0.995];

        mean_suffix_ions_fraction /= (double) pep_ids.size();
        mean_prefix_ions_fraction /= (double) pep_ids.size();
        OPENMS_LOG_INFO << "Mean prefix/suffix ions fraction: " << mean_prefix_ions_fraction << "/" << mean_suffix_ions_fraction << endl;

        if (autotune)
        {
          fragment_mass_tolerance = new_fragment_mass_tolerance; // set new fragment mass tolerance
          fragment_mass_tolerance_unit_ppm = true; // new tolerance is in ppm
        }
        OPENMS_LOG_INFO << "New fragment mass tolerance (ppm): " << new_fragment_mass_tolerance << endl;
        OPENMS_LOG_INFO << "Global fragment mass shift (ppm): " << global_fragment_error << endl;
        OPENMS_LOG_INFO << "Estimated precursor mass tolerance (ppm): " << left_precursor_mass_tolerance << "\t" << median_precursor_mass_tolerance << "\t" << right_precursor_mass_tolerance << endl;
      }
      else
      {
         OPENMS_LOG_INFO << "autotune: too few non-cross-linked peptides found. Will keep parameters as-is." << endl;
      }

      if (pcrecalibration)
      {
        ic.setLogType(log_type_);
        ic.fillCalibrants(pep_ids, precursor_mass_tolerance);
        if (global_fragment_error != 0)
        {
          // in_spectra is the recalibrated '<input>_pc.mzML' here (pcrecalibration), never the original input
          PeakMap spectra;
          loadSpectra_(in_spectra, spectra);
          spectra.sortSpectra(true);
          for (auto & s : spectra)
          {
            if (s.getMSLevel() != 2) continue;
            for (auto & p : s)
            {
              p.setMZ(p.getMZ() - Math::ppmToMass(global_fragment_error, p.getMZ())); // correct global fragment error
            }
          }
          qpx_fragment_shift_ppm = global_fragment_error;
         MzMLFile().store(in_spectra, spectra); // TODO: do we really want to overwrite this?
        }
      }
    }
   
    OPENMS_LOG_INFO << "IDFilter excludes " << skip_peptide_spectrum.size() << " spectra." << endl;
 
    std::string out_tsv = getStringOption_("out_tsv");

    fast_scoring_ = getStringOption_("NuXL:scoring") == "fast" ? true : false;

    const std::string rescoring = getStringOption_("NuXL:rescoring");
    delta_score_ = rescoring != "none" && !fast_scoring_;
    ion_likelihood_enabled_ = rescoring != "none" && generate_decoys;
    native_rescoring_ = rescoring == "native";
    if (rescoring != "none" && fast_scoring_)
    {
      OPENMS_LOG_WARN << "NuXL:rescoring: the delta score needs slow scoring (NuXL:scoring slow) and is not annotated." << endl;
    }
    if (rescoring != "none" && !generate_decoys)
    {
      OPENMS_LOG_WARN << "NuXL:rescoring: the ion likelihood is trained on target-decoy q-values and needs NuXL:decoys true. It is not annotated." << endl;
    }
    if (native_rescoring_ && !generate_decoys)
    {
      OPENMS_LOG_WARN << "NuXL:rescoring native needs NuXL:decoys true: the hit scores are left unchanged (as with 'features')." << endl;
      native_rescoring_ = false;
    }

    // true positives: assumed gaussian distribution of mass error
    // with sigma^2 = precursor_mass_tolerance
    boost::math::normal gaussian_mass_error(0.0, sqrt(precursor_mass_tolerance));

    bool precursor_mass_tolerance_unit_ppm = (getStringOption_("precursor:mass_tolerance_unit") == "ppm");
    IntList precursor_isotopes = getIntList_("precursor:isotopes");

    double marker_ions_tolerance = getDoubleOption_("NuXL:marker_ions_tolerance");

    double small_peptide_mass_filter_threshold = getDoubleOption_("NuXL:filter_small_peptide_mass");

    StringList fixedModNames = getStringList_("modifications:fixed");
    set<std::string> fixed_unique(fixedModNames.begin(), fixedModNames.end());

    Size peptide_min_size = getIntOption_("peptide:min_size");

    if (fixed_unique.size() != fixedModNames.size())
    {
      OPENMS_LOG_WARN << "duplicate fixed modification provided." << endl;
      return ILLEGAL_PARAMETERS;
    }

    StringList varModNames = getStringList_("modifications:variable");
    set<std::string> var_unique(varModNames.begin(), varModNames.end());
    if (var_unique.size() != varModNames.size())
    {
      OPENMS_LOG_WARN << "duplicate variable modification provided." << endl;
      return ILLEGAL_PARAMETERS;
    }

    ModifiedPeptideGenerator::MapToResidueType fixed_modifications = ModifiedPeptideGenerator::getModifications(fixedModNames);
    ModifiedPeptideGenerator::MapToResidueType variable_modifications = ModifiedPeptideGenerator::getModifications(varModNames);
    Size max_variable_mods_per_peptide = getIntOption_("modifications:variable_max_per_peptide");

    size_t report_top_hits = (size_t)getIntOption_("report:top_hits");
    double peptide_FDR = getDoubleOption_("report:peptideFDR");

    DoubleList XL_FDR = getDoubleList_("report:xlFDR");
    if (XL_FDR.empty()) XL_FDR.push_back(1.0); // needs at least one entry - otherwise fails because no XL result file can be written to out_xls


    DoubleList XL_peptidelevel_FDR = getDoubleList_("report:xl_peptidelevel_FDR");
    if (XL_FDR.size() != XL_peptidelevel_FDR.size())
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, 
        "q-value list for PSMs and peptides differ in size.", 
        StringUtils::toStr(XL_FDR.size()) + "!=" + StringUtils::toStr(XL_peptidelevel_FDR.size())); 
    }

    // determine maximum FDR threshold used to create result files
    double xl_fdr_max{1.0};
    if (!XL_FDR.empty())
    {
      xl_fdr_max = *std::max_element(XL_FDR.begin(), XL_FDR.end());
    }

    StringList nt_groups = getStringList_("NuXL:nt_groups");

    // read list of nucleotides that can directly cross-link
    // these are responsible for shifted fragment ions. Their fragment adducts thus determine which shifts will be observed on b-,a-,y-ions
    StringList modifications;
    StringList fragment_adducts;
    std::string can_cross_link;
    std::string standalone; // nucleotides that only form adducts on their own (e.g., a cross-linker without nucleotide)
    std::string localization; // how cross-links are localized ("fragments", "loss_aware" or "NHS")
    std::string oligo_fragment_adducts; // nucleotides whose larger fragment adducts precursor adducts of two or more nucleotides get (empty: none)
    // string format:  target,formula e.g. "A=C10H14N5O7P", ..., "U=C10H14N5O7P", "X=C9H13N2O8PS"  where X represents tU
    StringList target_nucleotides;
    // string format:  source->target e.g. "A->A", ..., "U->U", "U->X"
    StringList mappings;

    ////////////////////////////////////////////////////////////////////
    // set user configuration or from presets
    bool isRNA{false};
    if (getStringOption_("NuXL:presets") == "none")
    {
      target_nucleotides = getStringList_("NuXL:target_nucleotides");
      mappings = getStringList_("NuXL:mapping");
      modifications = getStringList_("NuXL:modifications");
      fragment_adducts = getStringList_("NuXL:fragment_adducts");
      can_cross_link = getStringOption_("NuXL:can_cross_link");
      standalone = getStringOption_("NuXL:standalone");
      localization = getStringOption_("NuXL:localization");

      for (const auto& t : target_nucleotides) // TODO: improve: checking also formula is safe
      {
        if (StringUtils::hasPrefix(t, "U") || StringUtils::hasPrefix(t, "u"))
        {
          isRNA = true;
        } 
        else if (StringUtils::hasPrefix(t, "T") || StringUtils::hasPrefix(t, "t"))
        {
          isRNA = false;
        }
      }
    }
    else
    { // set from presets
      std::string p = getStringOption_("NuXL:presets");
      std::string custom_presets_file = getStringOption_("NuXL:presets_file");
      NuXLPresets::getPresets(p, custom_presets_file, target_nucleotides, mappings, modifications, fragment_adducts, can_cross_link, standalone, localization, oligo_fragment_adducts);
      // a preset that prescribes the localization (e.g. NHS for SDA) decides; otherwise the user's choice applies
      if (localization.empty()) { localization = getStringOption_("NuXL:localization"); }
      
      // set if DNA or RNA preset
      if (StringUtils::hasSubstring(p, "RNA"))
      {      
        isRNA = true;
      }
      else if (StringUtils::hasSubstring(p, "DNA"))
      {
        isRNA = false;
      }
    }
    // convert string to set
    for (const auto& c : can_cross_link) { can_xl_.insert(c); } // sort and make unique
    standalone_ = std::set<char>(standalone.begin(), standalone.end());
    if (localization != "fragments" && localization != "loss_aware" && localization != "NHS")
    {
      throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Unknown localization method (valid: 'fragments', 'loss_aware', 'NHS').", localization);
    }
    nhs_localization_ = localization == "NHS";
    loss_aware_localization_ = localization == "loss_aware";

    std::string sequence_restriction = getStringOption_("NuXL:sequence");

    Int max_nucleotide_length = getIntOption_("NuXL:length");

    bool cysteine_adduct = getFlag_("NuXL:CysteineAdduct");

    /////////////////////////////////////////////////////////////////////////////
    // Generation of Precursor/MS1 adduct to nucleotides to fragment adduct rules

    // generate mapping from empirical formula to mass and empirical formula to (one or more) precursor adducts
    NuXLModificationMassesResult mm;
    StringList precursor_modifications = modifications;
    if (getFlag_("NuXL:only_xl")) // adducts of only standalone nucleotides are no cross-links: don't search them
    {
      precursor_modifications.erase(std::remove_if(precursor_modifications.begin(), precursor_modifications.end(),
        [this](const std::string& m) { return !m.empty() && standalone_.contains(m[0]); }), precursor_modifications.end());
    }
    if (max_nucleotide_length != 0)
    {
      mm = NuXLModificationsGenerator::initModificationMassesNA(
            target_nucleotides,
            nt_groups, 
            can_xl_,
            mappings,
            precursor_modifications, 
            sequence_restriction, 
            cysteine_adduct, 
            max_nucleotide_length,
            standalone_);
    }

    if (!getFlag_("NuXL:only_xl"))
    {
      mm.formula2mass[""] = 0; // insert "null" modification otherwise peptides without NA will not be searched
      mm.mod_combinations[""].insert("none");
    }

    // parse tool parameter and generate all fragment adducts

    // first, we determine which fragments adducts can be generated from a single nucleotide (that has no losses)
    NuXLParameterParsing::NucleotideToFragmentAdductMap nucleotide_to_fragment_adducts = NuXLParameterParsing::getTargetNucleotideToFragmentAdducts(fragment_adducts);

    // standalone nucleotides only form adducts from their own modifications and are only scored with their own fragment adducts: reject configurations that would silently never search them
    for (const char c : standalone)
    {
      const bool has_formula = std::any_of(target_nucleotides.begin(), target_nucleotides.end(), [c](const std::string& t) { return !t.empty() && t[0] == c; });
      const bool has_modification = std::any_of(modifications.begin(), modifications.end(), [c](const std::string& m) { return m.size() >= 2 && m[0] == c && m[1] == ':'; });
      if (!has_formula || !has_modification || !can_xl_.contains(c) || !nucleotide_to_fragment_adducts.contains(c))
      {
        throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION,
          "Standalone nucleotides need a NuXL:target_nucleotides entry, NuXL:modifications and NuXL:fragment_adducts, and must be listed in NuXL:can_cross_link.", std::string(1, c));
      }
    }

    // the user's choice overrides the preset
    if (const std::string choice = getStringOption_("NuXL:oligo_fragment_adducts"); choice != "preset") { oligo_fragment_adducts = (choice == "none") ? "" : choice; }
    std::map<char, EmpiricalFormula> nucleotide_formulas; // from entries like "U=C9H13N2O9P"
    for (const std::string& t : target_nucleotides)
    {
      if (t.size() > 2 && t[1] == '=') { nucleotide_formulas[t[0]] = EmpiricalFormula(t.substr(2)); }
    }
    std::set<char> oligo_nucleotides;
    for (const char c : oligo_fragment_adducts)
    {
      if (!nucleotide_formulas.contains(c))
      {
        OPENMS_LOG_ERROR << "NuXL:oligo_fragment_adducts: '" << c << "' is not one of the target nucleotides." << std::endl;
        return ILLEGAL_PARAMETERS;
      }
      // only cross-linked nucleotides get fragment adducts: a nucleotide that can't cross-link would get none of its forms
      if (!can_xl_.contains(c))
      {
        OPENMS_LOG_ERROR << "NuXL:oligo_fragment_adducts: '" << c << "' is not one of the nucleotides that can cross-link (NuXL:can_cross_link: '" << can_cross_link << "')." << std::endl;
        return ILLEGAL_PARAMETERS;
      }
      oligo_nucleotides.insert(c);
    }

    // calculate all feasible fragment adducts from all possible precursor adducts
    NuXLParameterParsing::PrecursorsToMS2Adducts all_feasible_fragment_adducts = NuXLParameterParsing::getAllFeasibleFragmentAdducts(mm, nucleotide_to_fragment_adducts, can_xl_, true, isRNA, oligo_nucleotides, nucleotide_formulas);
    
    std::vector<NuXLFragmentAdductDefinition> all_possible_marker_ion_masses = NuXLParameterParsing::getMarkerIonsMassSet(all_feasible_fragment_adducts);
    PeakSpectrum all_possible_marker_ion_sub_score_spectrum_z1;   
    // add shifted marker ions of charge 1
    all_possible_marker_ion_sub_score_spectrum_z1.getStringDataArrays().resize(1); // annotation
    all_possible_marker_ion_sub_score_spectrum_z1.getIntegerDataArrays().resize(1); // annotation                   
    NuXLFragmentIonGenerator::addMS2MarkerIons(
      all_possible_marker_ion_masses,
      all_possible_marker_ion_sub_score_spectrum_z1,
      all_possible_marker_ion_sub_score_spectrum_z1.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX],
      all_possible_marker_ion_sub_score_spectrum_z1.getStringDataArrays()[0]);

    NuXLFDR fdr(report_top_hits, NuXLFDR::xlGroupsFromString(getStringOption_("report:xl_fdr_groups")));

    // load MS2 map
    PeakMap spectra;

    // Not for Bruker timsTOF input: its MS1 frames are not collapsed over ion mobility (one peak per TOF index and IM scan),
    // which PrecursorPurity does not handle (signal proportion near 0, the precursor's own isotopes counted as interference
    // and removed from the MS2 by filterPeakInterference_), and holding all of them in memory would take tens of GB for a
    // full run. Without purities, there is neither the 'precursor_purity' feature nor the interference filtering.
    unordered_map<std::string, PrecursorPurity::PurityScores> purities;
    NuXLIsobaricQuantification::Quantifications isobaric_quant; // MS2 native ID -> reporter ion intensities (isobaric:type)
    if (FileHandler::getType(in) == FileTypes::BRUKER_TDF)
    {
      OPENMS_LOG_INFO << "Bruker timsTOF input: no precursor purity calculation (MS1 not collapsed over ion mobility)." << endl;
      if (isobaric_settings.type != "none")
      {
        // only the MS2 (and MS3) spectra, for the reason above: no isobaric purity either. With 'pcrecalibration', the
        // peaks of in_spectra are shifted by the global fragment error, the reporter ions included: the original peaks
        PeakMap tmp_spectra;
        PeakFileOptions quant_options;
        quant_options.setMSLevels({2, 3});
        loadSpectra_(in_spectra, tmp_spectra, quant_options);
        if (qpx_spectra_file != in_spectra) { useOriginalPeaks_(tmp_spectra, qpx_spectra_file, quant_options); }
        isobaric_quant = NuXLIsobaricQuantification::quantify(tmp_spectra, isobaric_settings);
      }
    }
    else
    {
      purities = calculatePrecursorPurities_(in_spectra, precursor_mass_tolerance, precursor_mass_tolerance_unit_ppm, isobaric_settings, qpx_spectra_file, isobaric_quant);
    }

    // define percolator feature set
    StringList data_dependent_features; // percolator features that only exist e.g., if MS1 spectra were present
    if (!purities.empty()) data_dependent_features << "precursor_purity";

    PeakFileOptions options;
    options.clearMSLevels();
    options.addMSLevel(2);
    loadSpectra_(in_spectra, spectra, options, log_type_);
    spectra.sortSpectra(true);
    for (const auto& s : spectra) { if (!s.getIntegerDataArrays().empty()) throw Exception::IllegalArgument(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Input spectra must not contain integer data arrays."); } 

    // determine IM format (if any)
    auto [IM_format, IM_unit] =  getMS2IMType(spectra);
    has_IM_ = (IM_unit != DriftTimeUnit::NONE);

    if (has_IM_)
    {
      OPENMS_LOG_INFO << "Adding Ion Mobility to feature set." << std::endl;
      data_dependent_features << "IM";
    }

    // convert 1/k0 to CCS (skip if already CCS from newer MSConvert)
    if (IM_unit == DriftTimeUnit::VSSC)
    {
      convertVSSCToCCS(spectra);
    }
    else if (IM_unit == DriftTimeUnit::CCS)
    {
      OPENMS_LOG_INFO << "Ion Mobility already in CCS format, no conversion needed." << std::endl;
    }

    // all data dependent features (IM available or not, precursor intensities from MS1 available etc.) are known. We can define percolator features.
    definePercolatorFeatureSet_(data_dependent_features);


    // only executed if we have a pre-search with enough calibrants
    if (ic.getCalibrationPoints().size() > 1)
    {
      MZTrafoModel::MODELTYPE md = MZTrafoModel::MODELTYPE::LINEAR;
      bool use_RANSAC = true;

      Size RANSAC_initial_points = (md == MZTrafoModel::MODELTYPE::LINEAR) ? 2 : 3;
      Math::RANSACParam p(RANSAC_initial_points, 70, 10, 30, true); // TODO: check defaults (taken from tool)
      MZTrafoModel::setRANSACParams(p);

      // these limits are a little loose, but should prevent grossly wrong models without burdening the user with yet another parameter.
      MZTrafoModel::setCoefficientLimits(25.0, 25.0, 0.5); 

      IntList ms_level = {1};
      double rt_chunk = 300.0; // 5 minutes covered by each linear model
      std::string qc_residual_path, qc_residual_png_path;

      if (!ic.calibrate(spectra, ms_level, md, rt_chunk, use_RANSAC, 
              10.0,
              5.0, 
              "",                      
              "",
              qc_residual_path,
              qc_residual_png_path,
              "Rscript"))
      {
         OPENMS_LOG_WARN << "\nCalibration failed. See error message above!" << std::endl;
      }        
    }

    progresslogger.startProgress(0, 1, "Filtering spectra...");
    const double window_size = getDoubleOption_("window_size");
    const size_t peak_count = getIntOption_("peak_count");
    preprocessSpectra_(spectra, 
    //                   fragment_mass_tolerance, 
    //                   fragment_mass_tolerance_unit_ppm, 
                       false, // keep charge as is
                       true, window_size, peak_count, purities); // annotate charge  
    progresslogger.endProgress();

    progresslogger.startProgress(0, 1, "Calculate Nucleotide Tags...");
    calculateNucleotideTags_(spectra, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm, nucleotide_to_fragment_adducts);
    progresslogger.endProgress();

    // calculate peak intensity ranks and store in spec.getIntegerDataArrays()[NuXLConstants::IA_RANK_INDEX] / name "intensity_rank"
    progresslogger.startProgress(0, 1, "Calculate intensity ranks...");
    calculateIntensityRanks(spectra);
    progresslogger.endProgress();

    // calculate longest AA sequence tag and annotates it length in  spec.getIntegerDataArrays()[NuXLConstants::IA_DENOVO_TAG_INDEX][0]
    progresslogger.startProgress(0, 1, "Calculate AA Tags...");
    calculateLongestAASequenceTag(spectra);
    progresslogger.endProgress();

    // build multimap of precursor mass to scan index (and perform some mass and length based filtering)
    progresslogger.startProgress(0, 1, "Mapping precursors to scan...");
    using MassToScanMultiMap = multimap<double, pair<Size, int>>;
    MassToScanMultiMap multimap_mass_2_scan_index;  // map precursor mass to scan index and (potential) isotopic missassignment
    mapPrecursorMassesToScans(min_precursor_charge,
                              max_precursor_charge,
                              precursor_isotopes,
                              small_peptide_mass_filter_threshold,
                              peptide_min_size,
                              spectra,
                              multimap_mass_2_scan_index);
    progresslogger.endProgress();

    // search-time lookup structures (they only change how values are looked up, not what is computed; see NuXLSearchIndex.h)
    progresslogger.startProgress(0, 1, "Indexing spectra...");
    NuXLPrecursorIndex precursor_index; // same order as multimap_mass_2_scan_index
    precursor_index.build(multimap_mass_2_scan_index);

    // IDFilter: spectra excluded from cross-link scoring, by scan index
    vector<char> skip_xl_search(spectra.size(), 0);
    if (!skip_peptide_spectrum.empty())
    {
      for (size_t i = 0; i != spectra.size(); ++i) { skip_xl_search[i] = skip_peptide_spectrum.contains(spectra[i].getNativeID()); }
    }

    // fragment adducts of every precursor adduct, with registry ids and ranks
    NuXLFragmentAdductRegistry fa_registry;
    map<std::string, vector<NuXLIndexedAdductList>> indexed_adducts; // precursor adduct (e.g., "U-H2O") -> one list per cross-linkable nucleotide
    for (const auto& [pc_adduct, ms2_adducts] : all_feasible_fragment_adducts)
    {
      auto& lists = indexed_adducts[pc_adduct];
      for (const auto& [nucleotide, fas] : ms2_adducts.feasible_adducts)
      {
        NuXLIndexedAdductList l;
        l.nucleotide = nucleotide;
        l.fas = &fas;
        for (const auto& fa : fas) { l.name_ids.push_back(fa_registry.add(&fa)); } // registry id, replaced by name id below
        lists.push_back(std::move(l));
      }
    }
    fa_registry.finalize(fragment_adduct2block_if_masses_present);
    for (auto& [pc_adduct, lists] : indexed_adducts)
    {
      for (auto& l : lists)
      {
        for (int& id : l.name_ids) { l.ranks.push_back(fa_registry.rank[id]); id = fa_registry.id_to_name_id[id]; }
      }
    }

    // sum formulas in NA_mod_index order with their (ambiguous) precursor adducts
    struct IndexedSumFormula
    {
      double mass;
      const NuXLModificationMassesResult::NucleotideFormulas* adducts;
      vector<const vector<NuXLIndexedAdductList>*> xl_adducts; // per entry of adducts (nullptr for "none")
    };
    vector<IndexedSumFormula> sum_formulas;
    {
      auto mc_it = mm.mod_combinations.cbegin();
      for (auto f_it = mm.formula2mass.cbegin(); f_it != mm.formula2mass.cend(); ++f_it, ++mc_it)
      {
        if (mc_it == mm.mod_combinations.cend() || mc_it->first != f_it->first)
        {
          throw Exception::InvalidValue(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "Sum formulas of precursor adduct masses and combinations differ.", f_it->first);
        }
        IndexedSumFormula f{f_it->second, &mc_it->second, {}};
        for (const auto& name : mc_it->second) { f.xl_adducts.push_back(name == "none" ? nullptr : &indexed_adducts.at(name)); }
        sum_formulas.push_back(std::move(f));
      }
    }

    // per spectrum: nearest-peak index, marker ion score (does not depend on the candidate), nucleotide tags
    vector<NuXLSpectrumIndex> spectrum_index(spectra.size());
#pragma omp parallel for
    for (SignedSize i = 0; i < (SignedSize)spectra.size(); ++i)
    {
      const PeakSpectrum& s = spectra[i];
      if (s.empty() || s.getIntegerDataArrays().size() <= NuXLConstants::IA_CHARGE_INDEX) continue;
      spectrum_index[i].build(s);
      fa_registry.annotateSpectrum(spectrum_index[i]);
      if (!all_possible_marker_ion_sub_score_spectrum_z1.empty())
      {
        auto const & r = MorpheusScore::compute(fragment_mass_tolerance * 2.0,
                                               fragment_mass_tolerance_unit_ppm,
                                               s,
                                               s.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX],
                                               all_possible_marker_ion_sub_score_spectrum_z1,
                                               all_possible_marker_ion_sub_score_spectrum_z1.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX]);
        spectrum_index[i].marker_ions_sub_score = r.TIC != 0 ? r.MIC / r.TIC : 0;
      }
    }
    progresslogger.endProgress();

    // preallocate storage for PSMs
    vector<size_t> nr_candidates(spectra.size(), 0);
    vector<size_t> matched_peaks(spectra.size(), 0);
    vector<vector<NuXLAnnotatedHit> > annotated_XLs(spectra.size(), vector<NuXLAnnotatedHit>());
    for (auto & a : annotated_XLs) { a.reserve(2 * report_top_hits); }
    vector<vector<NuXLAnnotatedHit> > annotated_peptides(spectra.size(), vector<NuXLAnnotatedHit>());
    for (auto & a : annotated_peptides) { a.reserve(2 * report_top_hits); }
    // best score and best score of another sequence per spectrum (for the delta score), updated under the hit locks
    vector<NuXLRescoring::ScoreGap> xl_gaps(delta_score_ ? spectra.size() : 0);
    vector<NuXLRescoring::ScoreGap> peptide_gaps(delta_score_ ? spectra.size() : 0);
#ifdef _OPENMP     
    // locking is done at the spectrum level to ensure good parallelisation 
    vector<omp_lock_t> annotated_XLs_lock(annotated_XLs.size());
    for (size_t i = 0; i != annotated_XLs_lock.size(); i++) { omp_init_lock(&(annotated_XLs_lock[i])); }
    vector<omp_lock_t> annotated_peptides_lock(annotated_peptides.size());
    for (size_t i = 0; i != annotated_peptides_lock.size(); i++) { omp_init_lock(&(annotated_peptides_lock[i])); }
#endif

    // load fasta file
    progresslogger.startProgress(0, 1, "Load database from FASTA file...");
    FASTAFile fastaFile;
    vector<FASTAFile::FASTAEntry> fasta_db;
    fastaFile.load(in_db, fasta_db);
    progresslogger.endProgress();

    // Supplied decoys are recognized as in PeptideIndexing below (e.g. DECOY_, decoy_, rev_, XXX_), generated ones by DECOY_
    DecoyHelper::Result decoy_affix{true, "DECOY_", true};
    if (!generate_decoys)
    {
      FASTAContainer<TFI_Vector> proteins(fasta_db);
      const DecoyHelper::Result found = DecoyHelper::findDecoyString(proteins, true);
      if (found.success) { decoy_affix = found; }
    }
    const auto is_decoy_protein = [&decoy_affix](const std::string& identifier)
    {
      return decoy_affix.is_prefix ? StringUtils::hasPrefix(identifier, decoy_affix.name) : StringUtils::hasSuffix(identifier, decoy_affix.name);
    };

    // Supplied decoys often don't start with M (a reversed protein ends with it): then clipping the initial
    // methionine adds target peptides without decoy counterparts. Warn if the share of decoys starting with M
    // is below half that of targets (as ProSE does).
    if (clip_nterm_methionine && !generate_decoys)
    {
      Size targets = 0, targets_with_met = 0, decoys = 0, decoys_with_met = 0;
      for (const auto& e : fasta_db)
      {
        const bool is_decoy = is_decoy_protein(e.identifier);
        (is_decoy ? decoys : targets) += 1;
        (is_decoy ? decoys_with_met : targets_with_met) += (e.sequence.size() > 1 && e.sequence[0] == 'M') ? 1 : 0;
      }
      if (decoys > 0 && targets_with_met > 0 && 2 * decoys_with_met * targets < targets_with_met * decoys)
      {
        OPENMS_LOG_WARN << "peptide:clip_nterm_methionine: " << targets_with_met << " of " << targets
                        << " target proteins but only " << decoys_with_met << " of " << decoys << " decoy proteins "
                        << "in the database start with M. Removing the initial methionine adds N-terminal peptides to the "
                        << "targets that have no decoy counterpart, which makes the FDR estimates slightly optimistic. "
                        << "Use '-NuXL:decoys true' (generated decoys keep the initial methionine) or "
                        << "'-peptide:clip_nterm_methionine false' for a symmetric search space." << endl;
      }
    }

    // generate decoy protein sequences
    if (generate_decoys)
    {
      progresslogger.startProgress(0, 1, "Generating decoys...");
      ProteaseDigestion digestor;
      const std::string enzyme = getStringOption_("peptide:enzyme");
      digestor.setEnzyme(enzyme);
      digestor.setMissedCleavages(0);  // for decoy generation disable missed cleavages

      // append decoy proteins
      const size_t old_size = fasta_db.size();
      for (size_t i = 0; i != old_size; ++i)
      {
        FASTAFile::FASTAEntry e = fasta_db[i];

        // 'unspecific cleavage': its digest is every subsequence of the protein, not a partition of it, so the
        // whole protein is shuffled as one sequence. Each of the decoy_factor shuffles is its own entry: concatenated,
        // they would be longer than the target and give peptides across the junctions.
        if (enzyme == EnzymaticDigestion::UnspecificCleavage)
        {
          DecoyGenerator dg;
          const auto decoys = dg.shuffle(AASequence::fromString(e.sequence), enzyme, static_cast<int>(decoy_factor));
          const std::string identifier = e.identifier;
          for (Size d = 0; d < decoys.size(); ++d)
          {
            e.sequence = decoys[d].toUnmodifiedString();
            e.identifier = "DECOY_" + identifier + (d == 0 ? std::string() : "_" + std::to_string(d + 1));
            fasta_db.push_back(e);
          }
          continue;
        }

        // keep an initial methionine on the decoy as well: otherwise clipping it adds target peptides without decoys
        const bool preserve_met = clip_nterm_methionine && e.sequence.size() > 1 && e.sequence[0] == 'M';
        if (preserve_met) { e.sequence.erase(0, 1); }

        std::vector<AASequence> output;
        digestor.digest(AASequence::fromString(e.sequence), output);

        // generate decoy peptides from current digest
        e.sequence = preserve_met ? "M" : "";
        for (const auto & aas : output)
        {
          if (aas.size() <= 2) { e.sequence += aas.toUnmodifiedString(); continue; }

          // static const DecoyGenerator dg;
          // e.sequence += dg.reversePeptides(aas, enzyme).toUnmodifiedString();
          
          DecoyGenerator dg; // important to create inside the loop with same seed. Otherwise same peptides end up creating different decoys -> much more decoys than targets
          dg.setSeed(4711);
          for (Size i = 0; i < decoy_factor; ++i) // decoy_factor = how many decoys to generate per target
          {
            e.sequence += dg.shufflePeptides(aas, enzyme).toUnmodifiedString();
          }            
        }
        e.identifier = "DECOY_" + e.identifier;
        fasta_db.push_back(e);
      }
      // randomize order of targets and decoys to introduce no global 
      // bias in cases where a target has same score as decoy. (we always take the first best scoring one)
      Math::RandomShuffler r{4711};
      r.portable_random_shuffle(fasta_db.begin(),fasta_db.end());
      progresslogger.endProgress();
    }

    // set up enzyme
    const Size missed_cleavages = getIntOption_("peptide:missed_cleavages");
    ProteaseDigestion digestor;
    digestor.setEnzyme(getStringOption_("peptide:enzyme"));
    digestor.setMissedCleavages(missed_cleavages);

    progresslogger.startProgress(0, (Size)(fasta_db.end() - fasta_db.begin()), "Scoring peptide models against spectra...");

    // lookup for processed peptides. must be defined outside of omp section and synchronized
    set<std::string_view> processed_petides;

    // set minimum size of peptide after digestion
    Size min_peptide_length = (Size)getIntOption_("peptide:min_size");
    Size max_peptide_length = (Size)getIntOption_("peptide:max_size");

    // NHS localization: protein N-terminal peptides (targets and decoys) can carry the cross-link on their free N-terminus
    if (nhs_localization_ || loss_aware_localization_)
    {
      vector<std::string_view> protein_sequences;
      protein_sequences.reserve(fasta_db.size());
      for (const auto& e : fasta_db) { protein_sequences.emplace_back(e.sequence); }
      protein_termini_ = NuXLSiteLocalization::proteinTermini(protein_sequences, digestor, min_peptide_length, max_peptide_length,
        clip_nterm_methionine);

      // the enzyme (e.g. trypsin) doesn't cleave after a lysine modified by the cross-linker: a C-terminal
      // lysine can then only carry it at a protein C-terminus
      const std::string enzyme = getStringOption_("peptide:enzyme");
      enzyme_cleaves_after_lysine_ = enzyme != EnzymaticDigestion::UnspecificCleavage && digestor.countInternalCleavageSites("KA") > 0;

      // loss-aware localization: the same holds for every residue the enzyme cleaves after
      enzyme_cleavage_residues_.clear();
      if (loss_aware_localization_ && enzyme != EnzymaticDigestion::UnspecificCleavage)
      {
        for (const char residue : std::string("ACDEFGHIKLMNPQRSTVWY"))
        {
          if (digestor.countInternalCleavageSites(std::string(1, residue) + "A") > 0) { enzyme_cleavage_residues_ += residue; }
        }
      }
    }

    Size count_proteins(0), count_peptides(0);
    Size count_decoy_peptides(0), count_target_peptides(0);

#ifdef _OPENMP
#pragma omp parallel
#endif
    {
    NuXLScoringScratch scratch; // per thread
#ifdef _OPENMP
#pragma omp for schedule(guided)
#endif
    for (SignedSize fasta_index = 0; fasta_index < (SignedSize)fasta_db.size(); ++fasta_index) // iterate over all proteins from the fasta file
    {
#ifdef _OPENMP
#pragma omp atomic
#endif
      ++count_proteins;

      IF_MASTERTHREAD
      {
        progresslogger.setProgress((SignedSize)count_proteins);
      }

      vector<std::string_view> current_digest;

      auto const & current_fasta_entry = fasta_db[fasta_index];

      const bool is_decoy = is_decoy_protein(current_fasta_entry.identifier);

      // digest the protein into peptides (filter out too short or too long peptides), also without its initial methionine
      NuXLSiteLocalization::digestProtein(digestor, current_fasta_entry.sequence, min_peptide_length, max_peptide_length,
        clip_nterm_methionine, current_digest);

      // for each peptide of the current digest
      for (auto cit = current_digest.begin(); cit != current_digest.end(); ++cit)
      {
        bool already_processed = false;
#ifdef _OPENMP
#pragma omp critical (processed_peptides_access)
#endif
        {
          // skip peptide (and all modified variants) if already processed
          if (processed_petides.contains(*cit))
          {
            already_processed = true;
          }
          else
          {
            processed_petides.insert(*cit);
          }
        }

        if (already_processed) { continue; }

#ifdef _OPENMP
#pragma omp atomic
#endif
        ++count_peptides;

        if (is_decoy)
        {
#ifdef _OPENMP
#pragma omp atomic
#endif
          ++count_decoy_peptides;
        }
        else
        {
#ifdef _OPENMP
#pragma omp atomic
#endif
          ++count_target_peptides;
        }

        const std::string unmodified_sequence = std::string(*cit);

         // only process peptides without ambiguous amino acids (placeholder / any amino acid)
        if (unmodified_sequence.find_first_of("XBZ") != std::string::npos) continue;

        // determine which residues might give rise to an immonium ion
        ImmoniumIonsInPeptide iip(unmodified_sequence);

	// create an AASequence object from the peptide sequence and modify it to contain static modification
        AASequence aas = AASequence::fromString(unmodified_sequence);	
        ModifiedPeptideGenerator::applyFixedModifications(fixed_modifications, aas);
	// use the peptide with fixed modification(s) to generate all variably modified versions of the peptide (e.g., with Oxidiation (M) )
        vector<AASequence> all_modified_peptides;
        ModifiedPeptideGenerator::applyVariableModifications(variable_modifications, aas, max_variable_mods_per_peptide, all_modified_peptides);
        
        for (SignedSize mod_pep_idx = 0; mod_pep_idx < (SignedSize)all_modified_peptides.size(); ++mod_pep_idx)
        { // for all (modified) peptide sequences in the digest of the current protein
          const AASequence& fixed_and_variable_modified_peptide = all_modified_peptides[mod_pep_idx];
          double current_peptide_mass_without_NA = fixed_and_variable_modified_peptide.getMonoWeight();

          //create an empty theoretical spectrum.  total_loss_spectrum_z2 contains both charge 1 and charge 2 peaks
          vector<double> total_loss_template_z1_b_ions, total_loss_template_z1_y_ions;

          // spectrum containing additional peaks for sub scoring
          PeakSpectrum marker_ions_sub_score_spectrum;

          // iterate over all NA sequences, calculate peptide mass, and generate complete loss spectrum only once as this can potentially be reused
          Size NA_mod_index = 0;

	  // for the current variably and statically modified peptide, apply all precursor adducts (RNA/DNA oligos with/without losses)
          for (const IndexedSumFormula& sum_formula : sum_formulas)
          {
            const Size NA_mod_index_current = NA_mod_index++;
            const double precursor_na_mass = sum_formula.mass;
            const double current_peptide_mass = current_peptide_mass_without_NA + precursor_na_mass; // add NA mass

            // determine MS2 precursors that match to the current peptide mass
            size_t low_idx, up_idx;
            if (precursor_mass_tolerance_unit_ppm) // ppm
            {
              low_idx = precursor_index.lowerBound(current_peptide_mass - current_peptide_mass * precursor_mass_tolerance * 1e-6);
              up_idx = precursor_index.upperBound(current_peptide_mass + current_peptide_mass * precursor_mass_tolerance * 1e-6);
            }
            else // Dalton
            {
              low_idx = precursor_index.lowerBound(current_peptide_mass - precursor_mass_tolerance);
              up_idx = precursor_index.upperBound(current_peptide_mass + precursor_mass_tolerance);
            }

            if (low_idx == up_idx) { continue; } // no matching precursor in data

            // only create complete loss spectrum (=without RNA/RNA) once as this is rather costly and needs only to be done once per peptide
            if (total_loss_template_z1_b_ions.empty())
            {
              generateTheoreticalMZsZ1_(fixed_and_variable_modified_peptide, Residue::ResidueType::BIon, total_loss_template_z1_b_ions);
              generateTheoreticalMZsZ1_(fixed_and_variable_modified_peptide, Residue::ResidueType::YIon, total_loss_template_z1_y_ions);
            }
            const Size L = total_loss_template_z1_b_ions.size();

            ////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
            // all ion scoring
            //
            if (!fast_scoring_)
            {
              const auto& NA_adducts = *sum_formula.adducts; // set of all NA adducts for current sum formula (e.g, U-H2O and C-NH3 have same elemental composition)

              // count candidate once per spectrum for this peptide and sum formula (as in fast scoring), not once per adduct and nucleotide scored below
              const bool is_unmodified = *NA_adducts.begin() == "none";
              for (size_t l = low_idx; l != up_idx; ++l)
              {
                const Size & scan_index = precursor_index.scan_and_isotope[l].first;
                if (!is_unmodified && skip_xl_search[scan_index]) { continue; }
#pragma omp atomic
                ++nr_candidates[scan_index];
              }

              bool has_xl_adducts = false;
              for (size_t NA_adduct_amb_index = 0; NA_adduct_amb_index != NA_adducts.size(); ++NA_adduct_amb_index)
              { // for all NA adducts with current sum formula (e.g, U-H2O and C-NH3)
                if (sum_formula.xl_adducts[NA_adduct_amb_index] != nullptr) { has_xl_adducts = true; continue; } // scored below

                // score peptide without NA (same method as fast scoring)
                for (size_t l = low_idx; l != up_idx; ++l)
                {
                  const Size & scan_index = precursor_index.scan_and_isotope[l].first;
                  const NuXLSpectrumIndex& si = spectrum_index[scan_index];
                  const PeakSpectrum & exp_spectrum = spectra[scan_index];
                  const int & isotope_error = precursor_index.scan_and_isotope[l].second;
                  const int & exp_pc_charge = exp_spectrum.getPrecursors()[0].getCharge();

                  float total_loss_score(0),
                        tlss_MIC(0),
                        tlss_err(0),
                        tlss_Morph(0),
                        tlss_modds(0),
                        pc_MIC(0),
                        im_MIC(0);
                  size_t n_theoretical_peaks(0);

                  scratch.resetCandidate();
                  scratch.intensity_sum.assign(L, 0.0);
                  scratch.b.assign(L, 0.0);
                  scratch.y.assign(L, 0.0);
                  scratch.a.assign(L, 0.0);
                  scratch.peak_matched.assign(exp_spectrum.size(), 0);
                  scorePeptideIons_(si,
                    total_loss_template_z1_b_ions,
                    total_loss_template_z1_y_ions,
                    current_peptide_mass_without_NA,
                    exp_pc_charge,
                    iip,
                    fragment_mass_tolerance,
                    fragment_mass_tolerance_unit_ppm,
                    scratch,
                    total_loss_score,
                    tlss_MIC,
                    tlss_Morph,
                    tlss_modds,
                    tlss_err,
                    pc_MIC,
                    im_MIC,
                    n_theoretical_peaks);
                  const vector<double>& intensity_linear = scratch.intensity_sum;

                  const double tlss_total_MIC = tlss_MIC + im_MIC + (pc_MIC - floor(pc_MIC));

                  if (badTotalLossScore(total_loss_score, tlss_Morph, tlss_total_MIC)) { continue; }

                  const double exp_pc_mass = precursor_index.mass[l];
                  const double mass_error_ppm = (current_peptide_mass - exp_pc_mass) / exp_pc_mass * 1e6;
                  const double mass_error_score = pdf(gaussian_mass_error, mass_error_ppm) / pdf(gaussian_mass_error, 0.0);

                  // add peptide hit
                  NuXLAnnotatedHit ah;
                  ah.NA_adduct_amb_index = NA_adduct_amb_index; // store index the entry in the set of ambiguous precursor adducts
                  ah.mass_error_p = mass_error_score;
                  ah.sequence = *cit; // copy view
                  ah.peptide_mod_index = mod_pep_idx;
                  ah.MIC = tlss_MIC;
                  ah.err = tlss_err;
                  ah.Morph = tlss_Morph;
                  ah.modds = tlss_modds;
                  ah.total_loss_score = total_loss_score;
                  ah.immonium_score = im_MIC;
                  ah.precursor_score = pc_MIC;
                  ah.total_MIC = tlss_total_MIC;

                  ah.NA_mod_index = NA_mod_index_current;
                  ah.isotope_error = isotope_error;

                  auto range = make_pair(intensity_linear.begin(), intensity_linear.end());
                  ah.ladder_score = ladderScore_(range) / (double)intensity_linear.size();
                  range = longestCompleteLadder_(intensity_linear.begin(), intensity_linear.end());
                  if (range.second != range.first)
                  {
                    ah.sequence_score = ladderScore_(range) / (double)intensity_linear.size();
                  }

                  RankScores rankscores = rankScores_(si, scratch.peak_matched);
                  ah.explained_peak_fraction = rankscores.explained_peak_fraction;
                  if (rankscores.explained_peaks > 0) ah.matched_theo_fraction = rankscores.explained_peaks / (float)n_theoretical_peaks;
                  ah.wTop50 = rankscores.wTop50;

                  const XLTags longest_tags = getLongestABYLadderWithShift(scratch.b, scratch.y, vector<double>(), vector<double>());
#ifdef FILTER_BAD_SCORES_ID_TAGS
                  if (longest_tags.tag_unshifted == 0) continue;
#endif
                  ah.tag_XLed = longest_tags.tag_XLed;
                  ah.tag_unshifted = longest_tags.tag_unshifted;
                  ah.tag_shifted = longest_tags.tag_shifted;
                  ah.n_theoretical_peaks = n_theoretical_peaks;

#pragma omp atomic
                  matched_peaks[scan_index] += (size_t)ah.Morph;

                  ah.score = OpenNuXL::calculateCombinedScore(ah);

#ifdef _OPENMP
                  omp_set_lock(&(annotated_peptides_lock[scan_index]));
#endif
                  {
                    if (delta_score_) { peptide_gaps[scan_index].add(ah.score, ah.sequence); }
                    annotated_peptides[scan_index].emplace_back(move(ah));

                    // prevent vector from growing indefinitly (memory) but don't shrink the vector every time
                    if (annotated_peptides[scan_index].size() >= 2 * report_top_hits)
                    {
                      std::partial_sort(annotated_peptides[scan_index].begin(), annotated_peptides[scan_index].begin() + report_top_hits, annotated_peptides[scan_index].end(), NuXLAnnotatedHit::hasBetterScore);
                      annotated_peptides[scan_index].resize(report_top_hits);
                    }
                  }
#ifdef _OPENMP
                  omp_unset_lock(&(annotated_peptides_lock[scan_index]));
#endif
                }
              }

              // score cross-links: the total loss part only depends on peptide and spectrum and is scored once per spectrum,
              // the partial loss part is scored for every adduct with this sum formula and every cross-linkable nucleotide
              for (size_t l = low_idx; has_xl_adducts && l != up_idx; ++l)
              {
                const Size & scan_index = precursor_index.scan_and_isotope[l].first;
                //////////////////////////////////////////
                //               ID-Filter
                if (skip_xl_search[scan_index]) { continue; }

                const NuXLSpectrumIndex& si = spectrum_index[scan_index];
                const PeakSpectrum & exp_spectrum = spectra[scan_index];
                const int & isotope_error = precursor_index.scan_and_isotope[l].second;
                float tlss_MIC(0),
                  tlss_err(1.0),
                  tlss_Morph(0),
                  tlss_modds(0),
                  total_loss_score(0),
                  pc_MIC(0),
                  im_MIC(0);
                size_t n_theoretical_peaks(0);

                const int & exp_pc_charge = exp_spectrum.getPrecursors()[0].getCharge();

                scratch.resetCandidate();
                scratch.intensity_sum.assign(L, 0.0);
                scratch.b.assign(L, 0.0);
                scratch.y.assign(L, 0.0);
                scratch.a.assign(L, 0.0);
                scratch.peak_matched.assign(exp_spectrum.size(), 0);
                scorePeptideIons_(si,
                  total_loss_template_z1_b_ions,
                  total_loss_template_z1_y_ions,
                  current_peptide_mass_without_NA,
                  exp_pc_charge,
                  iip,
                  fragment_mass_tolerance,
                  fragment_mass_tolerance_unit_ppm,
                  scratch,
                  total_loss_score,
                  tlss_MIC,
                  tlss_Morph,
                  tlss_modds,
                  tlss_err,
                  pc_MIC,
                  im_MIC,
                  n_theoretical_peaks);
                const vector<double>& intensity_linear = scratch.intensity_sum;

                const double tlss_total_MIC = tlss_MIC + im_MIC + (pc_MIC - floor(pc_MIC));

                if (badTotalLossScore(total_loss_score, tlss_Morph, tlss_total_MIC)) { continue; }

                const double exp_pc_mass = precursor_index.mass[l];
                const double mass_error_ppm = (current_peptide_mass - exp_pc_mass) / exp_pc_mass * 1e6;
                const double mass_error_score = pdf(gaussian_mass_error, mass_error_ppm) / pdf(gaussian_mass_error, 0.0);

                float ladder_score(0), sequence_score(0);
                auto range = make_pair(intensity_linear.begin(), intensity_linear.end());
                ladder_score = ladderScore_(range) / (double)intensity_linear.size();
                range = longestCompleteLadder_(intensity_linear.begin(), intensity_linear.end());
                if (range.second != range.first)
                {
                  sequence_score = ladderScore_(range) / (double)intensity_linear.size();
                }

                for (size_t NA_adduct_amb_index = 0; NA_adduct_amb_index != sum_formula.xl_adducts.size(); ++NA_adduct_amb_index)
                {
                  const vector<NuXLIndexedAdductList>* xl_adduct = sum_formula.xl_adducts[NA_adduct_amb_index];
                  if (xl_adduct == nullptr) { continue; } // "none"

                  // score individually for every nucleotide
                  for (const NuXLIndexedAdductList& nuc_2_adducts : *xl_adduct)
                  {
                    const char& cross_linked_nucleotide = nuc_2_adducts.nucleotide;

                    assert(!nuc_2_adducts.fas->empty());
                    if (nuc_2_adducts.fas->empty()) OPENMS_LOG_ERROR << "Empty partial loss modification" << endl;

                    // partial loss scoring adds to the peaks matched by the total loss ions
                    scratch.peak_matched_xl = scratch.peak_matched;
                    size_t n_theoretical_peaks_xl = n_theoretical_peaks;
                    scratch.intensity_xl.assign(L, 0.0);
                    scratch.b_xl.assign(L, 0.0);
                    scratch.y_xl.assign(L, 0.0);
                    scratch.a_xl.assign(L, 0.0);

                    float partial_loss_sub_score(0),
                      marker_ions_sub_score(0),
                      plss_MIC(0),
                      plss_err(fragment_mass_tolerance),
                      plss_Morph(0),
                      plss_modds(0),
                      plss_pc_MIC(0),
                      plss_im_MIC(0);

                    // marker ion score of the spectrum (does not depend on the candidate; precomputed per spectrum)
                    if (!all_possible_marker_ion_sub_score_spectrum_z1.empty()) { marker_ions_sub_score = si.marker_ions_sub_score; }

                    // the partial loss ions are shifted from the same b- and y-ion ladders as the total loss ions
                    scoreShiftedLadderIons_(fa_registry,
                                nuc_2_adducts,
                                total_loss_template_z1_b_ions,
                                total_loss_template_z1_y_ions,
                                current_peptide_mass_without_NA,
                                exp_pc_charge,
                                iip,
                                fragment_mass_tolerance,
                                fragment_mass_tolerance_unit_ppm,
                                si,
                                scratch,
                                partial_loss_sub_score,
                                plss_MIC,
                                plss_Morph,
                                plss_err,
                                plss_modds,
                                plss_pc_MIC,
                                plss_im_MIC,
                                n_theoretical_peaks_xl);

                    const double total_MIC = tlss_MIC + im_MIC + (pc_MIC - floor(pc_MIC)) + plss_MIC + (plss_pc_MIC - floor(plss_pc_MIC)) + plss_im_MIC + marker_ions_sub_score;

                    // decreases number of hits (especially difficult cases - but also number of false discoveries)
                    if (filter_bad_partial_loss_scores && badPartialLossScore(tlss_Morph, plss_Morph, plss_MIC, plss_im_MIC, (plss_pc_MIC - floor(plss_pc_MIC)), marker_ions_sub_score))
                    {
                      continue;
                    }

                    // add peptide hit
                    NuXLAnnotatedHit ah;
                    ah.NA_adduct_amb_index = NA_adduct_amb_index; // store index the entry in the set of ambiguous precursor adducts
                    ah.mass_error_p = mass_error_score;

                    ah.sequence = *cit; // copy view
                    ah.peptide_mod_index = mod_pep_idx;
                    ah.total_loss_score = total_loss_score;
                    ah.MIC = tlss_MIC;
                    ah.immonium_score = im_MIC;
                    ah.precursor_score = pc_MIC;
                    ah.err = tlss_err;
                    ah.Morph = tlss_Morph;
                    ah.modds = tlss_modds;
                    ah.pl_MIC = plss_MIC;
                    ah.pl_err = plss_err;
                    ah.pl_Morph = plss_Morph;
                    ah.pl_modds = plss_modds;
                    ah.pl_pc_MIC = plss_pc_MIC;
                    ah.pl_im_MIC = plss_im_MIC;
                    ah.cross_linked_nucleotide = cross_linked_nucleotide;
                    ah.total_MIC = total_MIC;
                    // scores from shifted peaks
                    ah.marker_ions_score = marker_ions_sub_score;
                    ah.partial_loss_score = partial_loss_sub_score;

                    ah.NA_mod_index = NA_mod_index_current;
                    ah.isotope_error = isotope_error;

                    ah.ladder_score = ladder_score;
                    ah.sequence_score = sequence_score;

                    RankScores rankscores = rankScores_(si, scratch.peak_matched_xl);
                    ah.explained_peak_fraction = rankscores.explained_peak_fraction;
                    if (rankscores.explained_peaks > 0) ah.matched_theo_fraction = rankscores.explained_peaks / (float)n_theoretical_peaks_xl;
                    ah.wTop50 = rankscores.wTop50;

                    // does it have at least one shift from non-cross-linked AA to the neighboring cross-linked one
                    const XLTags longest_tags = getLongestABYLadderWithShift(scratch.b, scratch.y, scratch.b_xl, scratch.y_xl);

#ifdef FILTER_BAD_SCORES_ID_TAGS
                    if (longest_tags.tag_XLed == 0) { continue; }
#endif
                    ah.tag_XLed = longest_tags.tag_XLed;
                    ah.tag_unshifted = longest_tags.tag_unshifted;
                    ah.tag_shifted = longest_tags.tag_shifted;

                    ah.n_theoretical_peaks = n_theoretical_peaks_xl;

#pragma omp atomic
                    matched_peaks[scan_index] += (size_t)ah.Morph + (size_t)ah.pl_Morph ;

                    ah.score = OpenNuXL::calculateCombinedScore(ah);

#ifdef _OPENMP
                    omp_set_lock(&(annotated_XLs_lock[scan_index]));
#endif
                    {
                      if (delta_score_) { xl_gaps[scan_index].add(ah.score, ah.sequence); }
                      annotated_XLs[scan_index].emplace_back(move(ah));

                      // prevent vector from growing indefinitely (memory) but don't shrink the vector every time
                      if (annotated_XLs[scan_index].size() >= 2 * report_top_hits)
                      {
                        keepTopUniqueHits_(annotated_XLs[scan_index], report_top_hits);
                      }
                    }
#ifdef _OPENMP
                    omp_unset_lock(&(annotated_XLs_lock[scan_index]));
#endif
                  } // for every nucleotide in the precursor adduct
                } // for every adduct with this sum formula
              }
            }
            else // fast scoring
            {
              for (size_t l = low_idx; l != up_idx; ++l)
              {
                const Size & scan_index = precursor_index.scan_and_isotope[l].first;
                const std::string& precursor_na_adduct = *sum_formula.adducts->begin(); // For fast scoring it should be sufficient to only consider any of the adducts for this mass and formula (e.g., C-H3N vs U-H2O)

                if (precursor_na_adduct != "none" && skip_xl_search[scan_index]) continue;

#pragma omp atomic
                ++nr_candidates[scan_index];

                const int & isotope_error = precursor_index.scan_and_isotope[l].second;
                const double & exp_pc_mass = precursor_index.mass[l];

                // generate PSMs for spectrum[scan_index] and add them to annotated hits
                addPSMsTotalLossScoring_(
                  spectrum_index[scan_index],
                  scratch,
                  *cit, // string view on unmodified sequence
                  mod_pep_idx, // index of peptide mod
                  NA_mod_index_current, // index of NA mod
                  current_peptide_mass,
                  current_peptide_mass_without_NA,
                  exp_pc_mass,
                  iip,
                  isotope_error,
                  total_loss_template_z1_b_ions,
                  total_loss_template_z1_y_ions,
                  gaussian_mass_error,
                  fragment_mass_tolerance,
                  fragment_mass_tolerance_unit_ppm,
                  annotated_peptides[scan_index],
#ifdef _OPENMP
                  annotated_peptides_lock[scan_index],
#endif
                  report_top_hits
                );
              }
            }
          }
        }
      }
    } // end: all proteins have been processed
    } // end: parallel region
    progresslogger.endProgress();
    spectrum_index.clear(); spectrum_index.shrink_to_fit();

    OPENMS_LOG_INFO << "Proteins: " << count_proteins << endl;
    OPENMS_LOG_INFO << "Peptides: " << count_peptides << endl;
    OPENMS_LOG_INFO << "Peptides (targets): " << count_target_peptides << endl;
    OPENMS_LOG_INFO << "Peptides (decoys): " << count_decoy_peptides << endl;
    OPENMS_LOG_INFO << "Processed peptides: " << processed_petides.size() << endl;

    PeptideIdentificationList peptide_ids;
    vector<ProteinIdentification> protein_ids;
    progresslogger.startProgress(0, 1, "Post-processing PSMs... (spectra filtering)");

    ///////////////////////////////////////////////////////////////////////////////////////////////////
    // Localization
    //

    // reload spectra from disc with same settings as before (important to keep same spectrum indices)
    spectra.clear(true);
    loadSpectra_(in_spectra, spectra, options, log_type_);
    spectra.sortSpectra(true);
    //auto [IM_format, IM_unit] = getMS2IMType(spectra);

    // convert 1/k0 to CCS (skip if already CCS from newer MSConvert)
    if (IM_unit == DriftTimeUnit::VSSC)
    {
      convertVSSCToCCS(spectra);
    }
    // Note: if IM_unit == DriftTimeUnit::CCS, data is already in correct format

    preprocessSpectra_(spectra, 
    //                   fragment_mass_tolerance, 
    //                   fragment_mass_tolerance_unit_ppm, 
                       false, // no single charge (false)
                       true, window_size, peak_count, purities); // annotate charge (true)

    calculateNucleotideTags_(spectra, fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm, nucleotide_to_fragment_adducts);
    calculateIntensityRanks(spectra);
    calculateLongestAASequenceTag(spectra);
    progresslogger.endProgress();

    progresslogger.startProgress(0, 1, "Post-processing PSMs... (localization of cross-links)");
    assert(spectra.size() == annotated_XLs.size());
    assert(spectra.size() == annotated_peptides.size());

    // remove all but top n scoring for localization (usually all but the first one)
    filterTopNAnnotations_(annotated_XLs, report_top_hits);
    filterTopNAnnotations_(annotated_peptides, report_top_hits);

    postScoreHits_(spectra, 
                   annotated_XLs, 
                   annotated_peptides, 
                   mm, 
                   fixed_modifications, 
                   variable_modifications, 
                   max_variable_mods_per_peptide, 
                   fragment_mass_tolerance, 
                   fragment_mass_tolerance_unit_ppm, 
                   all_feasible_fragment_adducts);

    progresslogger.endProgress();

    progresslogger.startProgress(0, 1, "Post-processing PSMs... (annotation)");
    // remove all but top n scoring PSMs again
    // Note: this is currently necessary as postScoreHits_ might reintroduce nucleotide specific hits for fast scoring
    filterTopNAnnotations_(annotated_XLs, report_top_hits);
    filterTopNAnnotations_(annotated_peptides, report_top_hits);

    xl_gaps_ = delta_score_ ? &xl_gaps : nullptr;
    peptide_gaps_ = delta_score_ ? &peptide_gaps : nullptr;
    if (ion_likelihood_enabled_)
    {
      feasible_adducts_ = &all_feasible_fragment_adducts;
      ion_likelihood_ = std::make_unique<NuXLIonLikelihood>(fragment_mass_tolerance, fragment_mass_tolerance_unit_ppm);
      ion_likelihood_->setSpectra(spectra);
    }

    postProcessHits_(spectra, 
                     annotated_XLs, 
                     annotated_peptides, 
                     protein_ids, 
                     peptide_ids, 
                     mm, 
                     fixed_modifications, 
                     variable_modifications, 
                     max_variable_mods_per_peptide,
                     purities,
                     nr_candidates,
                     matched_peaks);

    progresslogger.endProgress();

    protein_ids[0].setPrimaryMSRunPath({"file://" + File::basename(in_spectra)});

    // reindex ids
    PeptideIndexing indexer;
    Param param_pi = indexer.getParameters();
    param_pi.setValue("decoy_string_position", "prefix");
    param_pi.setValue("enzyme:name", getStringOption_("peptide:enzyme"));
    param_pi.setValue("enzyme:specificity", "full");
    param_pi.setValue("missing_decoy_action", "silent");
    param_pi.setValue("write_protein_sequence", "true");
    param_pi.setValue("write_protein_description", "true");
    indexer.setParameters(param_pi);

    PeptideIndexing::ExitCodes indexer_exit = indexer.run(fasta_db, protein_ids, peptide_ids);

    if ((indexer_exit != PeptideIndexing::ExitCodes::EXECUTION_OK) &&
        (indexer_exit != PeptideIndexing::ExitCodes::PEPTIDE_IDS_EMPTY))
    {
      if (indexer_exit == PeptideIndexing::ExitCodes::DATABASE_EMPTY)
      {
        return INPUT_FILE_EMPTY;
      }
      else if (indexer_exit == PeptideIndexing::ExitCodes::UNEXPECTED_RESULT)
      {
        return UNEXPECTED_RESULT;
      }
      else
      {
        return UNKNOWN_ERROR;
      }
    } 

    StringList meta_values_to_export;
    meta_values_to_export.push_back("NuXL:total_loss_score");  
    meta_values_to_export.push_back("NuXL:partial_loss_score");  
    meta_values_to_export.push_back("CountSequenceIsTop");  
    meta_values_to_export.push_back("CountSequenceCharges");  
    meta_values_to_export.push_back("CountSequenceIsXL");  
    meta_values_to_export.push_back("CountSequenceIsPeptide");  
    meta_values_to_export.push_back("NuXL:MIC");  
    meta_values_to_export.push_back("NuXL:pl_pc_MIC");  
    meta_values_to_export.push_back("NuXL:pl_MIC");  
    meta_values_to_export.push_back("nr_candidates");
    meta_values_to_export.push_back("-ln(poisson)");
    meta_values_to_export.push_back("isotope_error");  
   
    if (RTpredict)
    {
      meta_values_to_export.push_back("RT_predict");
      meta_values_to_export.push_back("RT_error");
    }

    // NuXL:rescoring (needs the target/decoy labels): before the report, so that the TSV report, the idXML and the FDR
    // filtered outputs share the native score and the ranks
    if (ion_likelihood_) { annotateIonLikelihood_(peptide_ids); }
    if (native_rescoring_) { NuXLRescoring::rescoreHits(peptide_ids); }

    // isobaric quantification: annotated to all hits (the filtered outputs and the reports below carry it)
    if (!isobaric_channels.empty())
    {
      const Size annotated = NuXLIsobaricQuantification::annotate(peptide_ids, isobaric_quant, isobaric_channels);
      OPENMS_LOG_INFO << "Isobaric quantification annotated to the PSMs of " << annotated << " of " << peptide_ids.size() << " spectra." << endl;
      for (const std::string& mv : NuXLIsobaricQuantification::metaValueNames(isobaric_settings.type)) meta_values_to_export.push_back(mv);
    }

    // label-free quantification: the precursors of the identified spectra in the MS1 spectra of the input
    NuXLLabelFreeQuantification::Quantifications lfq_quant; // spectrum reference -> its precursor and its feature's intensity
    NuXLLabelFreeQuantification::AdductFormulas lfq_adduct_formulas; // adduct -> sum formula
    if (lfq)
    {
      if (FileHandler::getType(in) == FileTypes::BRUKER_TDF)
      {
        OPENMS_LOG_WARN << "Label-free quantification is not available for Bruker timsTOF input: no 'lfq_intensity'." << endl;
      }
      else
      {
        for (const auto& [formula, adducts] : mm.mod_combinations)
        {
          for (const std::string& adduct : adducts) { lfq_adduct_formulas[adduct] = EmpiricalFormula(formula); }
        }
        // the MS1 spectra of the input as read (the mzML converted from a .raw input without native support; not the
        // 'pcrecalibration' file, which is written from the precursor-corrected spectra)
        PeakMap ms1;
        PeakFileOptions ms1_options;
        ms1_options.clearMSLevels();
        ms1_options.addMSLevel(1);
        loadSpectra_(qpx_spectra_file, ms1, ms1_options);
        if (ms1.empty())
        {
          OPENMS_LOG_WARN << "Label-free quantification: the input has no MS1 spectra, no 'lfq_intensity'." << endl;
        }
        else
        {
          // FAIMS: the compensation voltage of each identified spectrum, so that its precursor is quantified in that CV
          // group (an identification without one would be quantified in every group)
          if (!FAIMSHelper::getCompensationVoltages(ms1).empty())
          {
            // the MS1 and MS2 spectra without peaks, in acquisition order: their native IDs and compensation voltages
            // (an MS2 spectrum without its own CV takes the one of the spectrum before it, as the MS1 of its cycle)
            PeakMap run_meta;
            PeakFileOptions meta_options;
            meta_options.clearMSLevels();
            meta_options.addMSLevel(1);
            meta_options.addMSLevel(2);
            meta_options.setFillData(false);
            loadSpectra_(qpx_spectra_file, run_meta, meta_options);
            SpectrumMetaDataLookup::addMissingFAIMSToPeptideIDs(peptide_ids, run_meta);
          }
          lfq_quant = NuXLLabelFreeQuantification::quantify(peptide_ids, protein_ids, std::move(ms1), lfq_adduct_formulas, lfq_settings);
          const Size annotated = NuXLLabelFreeQuantification::annotate(peptide_ids, lfq_quant, lfq_adduct_formulas);
          OPENMS_LOG_INFO << "Label-free quantification annotated to the PSMs of " << annotated << " of " << peptide_ids.size() << " spectra." << endl;
        }
      }
      meta_values_to_export.push_back(NuXLLabelFreeQuantification::INTENSITY);
      meta_values_to_export.push_back(NuXLLabelFreeQuantification::PRECURSOR);
      meta_values_to_export.push_back(NuXLLabelFreeQuantification::FEATURE);
    }

    // annotate NuXL related information to hits and create report
    vector<NuXLReportRow> csv_rows = NuXLReport::annotate(spectra, peptide_ids, meta_values_to_export, marker_ions_tolerance);

  // -out_qpx: the PSMs of -out (taken when it is written), whose spectra the QPX mz view has
  PeptideIdentificationList qpx_psms;
  if (generate_decoys) 
  {
      map<double, double, std::greater<double>> map_score2ppm;
      for (size_t index = 0; index != peptide_ids.size(); ++index)
      {
         if (peptide_ids[index].getHits().empty()) continue;
         if (!peptide_ids[index].getHits()[0].isDecoy())
         {
           double ppm_error = peptide_ids[index].getHits()[0].getMetaValue(OpenMS::Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM);
           map_score2ppm[peptide_ids[index].getHits()[0].getScore()] = ppm_error; 
         }
      }

      // calculate mean ppm error from top scoring PSMs (max. 1000 considered)
      double mean(0), mean_negative(0), mean_positive(0);
      size_t c(0), c_negative(0), c_positive(0);
      for (auto it = map_score2ppm.begin(); it != map_score2ppm.end(); ++it)
      {
         mean += it->second;
         ++c;
         if (c >= 1000) break;
      }
      if (c != 0) { mean /= c; }

      for (auto it = map_score2ppm.begin(); it != map_score2ppm.end(); ++it)
      {
         if (it->second > 0) continue; // skip positive ppm
         mean_negative += it->second;
         ++c_negative;
         if (c_negative >= 1000) break;
      }
      if (c_negative != 0) { mean_negative /= c_negative; }

      for (auto it = map_score2ppm.begin(); it != map_score2ppm.end(); ++it)
      {
         if (it->second < 0) continue; // skip negative ppm
         mean_positive += it->second;
         ++c_positive;
         if (c_positive >= 1000) break;
      }
      if (c_positive != 0) { mean_positive /= c_positive; }

      double sd(0), sd_negative(0), sd_positive(0);
      auto it = map_score2ppm.begin();
      for (size_t i = 0; i != c; ++i)
      {
         sd += pow(it->second - mean, 2.0);
         if (it->second < 0) sd_negative += pow(it->second - mean, 2.0);
         if (it->second > 0) sd_positive += pow(it->second - mean, 2.0);
         ++it;
      }

      if (c != 0) 
      { 
        sd = sqrt(1.0/static_cast<double>(c) * sd); 
        if (c_negative != 0) 
        { 
          sd_negative = sqrt(1.0/static_cast<double>(c_negative) * sd_negative);
        }
        if (c_positive != 0) 
        { 
          sd_positive = sqrt(1.0/static_cast<double>(c_positive) * sd_positive);
        }
        OPENMS_LOG_INFO << "mean ppm error: " << mean << " sd: " << sd << " 5*sd: " << 5*sd << " calculated based on " << c << " best ids." << endl;
        OPENMS_LOG_INFO << "mean negative ppm error: " << mean_negative << " sd: " << sd_negative << " 5*sd: " << 5*sd_negative << " calculated based on " << c_negative << " best ids." << endl;
        OPENMS_LOG_INFO << "mean positive ppm error: " << mean_positive << " sd: " << sd_positive << " 5*sd: " << 5*sd_positive << " calculated based on " << c_positive << " best ids." << endl;
      } 
  
      if (filter_pc_mass_error && c != 0)
      {
        // as we are dealing with a very large search space, filter out all PSMs with mass error > 5 *sd
        for (size_t index = 0; index != peptide_ids.size(); ++index)
        {
          vector<PeptideHit>& phs = peptide_ids[index].getHits();
          if (phs.empty()) continue;
          auto new_end = std::remove_if(phs.begin(), phs.end(),
              [&sd, &mean](const PeptideHit & ph) 
            { 
             return fabs((double)ph.getMetaValue(Constants::UserParam::PRECURSOR_ERROR_PPM_USERPARAM)) - fabs(mean) > 5.0*sd; 
            });
          phs.erase(new_end, phs.end());
        }
        IDFilter::removeEmptyIdentifications(peptide_ids);
      }
      map_score2ppm.clear(); 

      if (impute_decoy_medians)
      {
        OPENMS_LOG_INFO << "Imputing decoy medians." << endl;
        // calculate median score of decoys for specific meta value
        auto metaMedian = [](const PeptideIdentificationList & peptide_ids, const std::string name)->double
        {
          vector<double> decoy_XL_scores;
          for (const auto & pi : peptide_ids)
          {
            for (const auto & ph : pi.getHits())
            {
              const bool has_adduct = static_cast<double>(ph.getMetaValue("NuXL:NA_MASS_z0", 0.0)) > 0; // cross-links and standalone adducts
              if (!has_adduct) continue; // skip linear peptides as these don't have the XL values set
              if (!ph.isDecoy()) continue;
              double score = ph.getMetaValue(name);
              decoy_XL_scores.push_back(score); 
            }
          }
          std::sort(decoy_XL_scores.begin(), decoy_XL_scores.end(), greater<double>());
          return Math::median(decoy_XL_scores.begin(), decoy_XL_scores.end());
        };
     
/*
        // all medians 
        auto metaMean = [](const PeptideIdentificationList & peptide_ids, const std::string name)->double
        {
          vector<double> decoy_XL_scores;
          for (const auto & pi : peptide_ids)
          {
            for (const auto & ph : pi.getHits())
            {
              const bool is_XL = !(static_cast<int>(ph.getMetaValue("NuXL:isXL")) == 0);
              if (!is_XL) continue; // skip linear peptides as these don't have the XL values set
              if (!ph.isDecoy()) continue;
              double score = ph.getMetaValue(name);
              decoy_XL_scores.push_back(score); 
            }
          }
          std::sort(decoy_XL_scores.begin(), decoy_XL_scores.end(), greater<double>());
          return Math::mean(decoy_XL_scores.begin(), decoy_XL_scores.end());
        };
*/
        map<std::string, double> medians;
        for (const std::string mn : { "NuXL:marker_ions_score", "NuXL:partial_loss_score", "NuXL:pl_MIC", "NuXL:pl_err", "NuXL:pl_Morph", "NuXL:pl_modds", "NuXL:pl_pc_MIC", "NuXL:pl_im_MIC" })
        {
           medians[mn] = metaMedian(peptide_ids, mn);
           OPENMS_LOG_DEBUG << "median(" << mn << "):" << medians[mn] << endl;
           //medians[mn] = metaMean(peptide_ids, mn);
        }

        size_t imputed(0);
        for (auto & pi : peptide_ids)
        {
          for (auto & ph : pi.getHits())
          {
             const bool is_XL = !(static_cast<int>(ph.getMetaValue("NuXL:isXL")) == 0);
             const bool has_adduct = static_cast<double>(ph.getMetaValue("NuXL:NA_MASS_z0", 0.0)) > 0; // e.g. standalone adducts: not cross-links, but scored with fragment adducts
             if (!is_XL && !has_adduct) 
             { 
               for (const std::string mn : { "NuXL:marker_ions_score", "NuXL:partial_loss_score", "NuXL:pl_MIC", "NuXL:pl_err", "NuXL:pl_Morph", "NuXL:pl_modds", "NuXL:pl_pc_MIC", "NuXL:pl_im_MIC" })
               {
                 ph.setMetaValue(mn, medians[mn]);   // impute missing with medians
               }
               ++imputed;
             }
          }
          pi.sort();
          // iterate over peptide hits and set rank
          vector<PeptideHit>& phs = pi.getHits();
          for (Size r = 0; r != phs.size(); ++r) 
          { 
            phs[r].setRank(static_cast<int>(r)); 
          }

        }
        OPENMS_LOG_INFO << "Imputed XL features in " << imputed << " linear peptides." << endl;
      }


      // q-value at PSM level irrespective of class (XL/non-XL)
      //fdr.QValueAtPSMLevel(peptide_ids); 

      if (optimize)
      {
        OPENMS_LOG_INFO << "Parameter optimization." << endl;
        //optimizeFDR(peptide_ids);
        NuXLLinearRescore::apply(peptide_ids);
        OPENMS_LOG_DEBUG << "done." << endl;
      }
     
/* 
      PeptideIdentificationList pep_pi, xl_pi;
      fdr.calculatePeptideAndXLQValueAtPSMLevel(peptide_ids, pep_pi, xl_pi);
      fdr.mergePeptidesAndXLs(pep_pi, xl_pi, peptide_ids);
      xl_pi.clear();
      pep_pi.clear();
*/
     vector<string> positive_weights_features = 
        { "NuXL:mass_error_p", 
          "NuXL:total_loss_score", 
          "NuXL:modds", 
          "NuXL:immonium_score", 
          "NuXL:MIC", 
          "NuXL:Morph", 
          "NuXL:total_MIC", 
          "NuXL:ladder_score", 
          "NuXL:sequence_score",
          "NuXL:total_Morph",  
          "NuXL:total_HS", 
          "NuXL:tag_XLed", 
          "NuXL:tag_unshifted", 
          "NuXL:tag_shifted", 
          "NuXL:explained_peak_fraction", 
          "NuXL:theo_peak_fraction",
          "NuXL:marker_ions_score", 
          "NuXL:partial_loss_score", 
          "NuXL:pl_MIC", 
          "NuXL:pl_Morph", 
          "NuXL:pl_modds", 
          "NuXL:pl_pc_MIC", 
          "NuXL:pl_im_MIC", 
          "NuXL:score" };

     vector<string> negative_weights_features = 
        { "NuXL:err",
          "variable_modifications",
          "isotope_error" };
 
/*Neutral?
       << "NuXL:err"
       << "NuXL:immonium_score"
       << "NuXL:precursor_score"
       << "NuXL:aminoacid_max_tag"
       << "NuXL:aminoacid_id_to_max_tag_ratio"
       << "nr_candidates"
       << "NuXL:wTop50"

       << "NuXL:isPhospho" 
       << "NuXL:isXL" 
       << "isotope_error"
       << "variable_modifications"
       << "precursor_intensity_log10"
       << "NuXL:NA_MASS_z0"
       << "NuXL:NA_length"   
       << "nucleotide_mass_tags"
       << "n_theoretical_peaks";
*/


      if (RTpredict)
      {
        NuXLFDR fdr(1); // 1=keep only top scoring per spectrum
        PeptideIdentificationList pep_pi, xl_pi;
        fdr.calculatePeptideAndXLQValueAtPSMLevel(peptide_ids, pep_pi, xl_pi);
        IDFilter::keepNBestHits(xl_pi, 1);
        IDFilter::filterHitsByScore(pep_pi, 0.05);
        IDFilter::filterHitsByScore(xl_pi, 0.05);
        IDFilter::removeEmptyIdentifications(xl_pi);
        IDFilter::removeEmptyIdentifications(pep_pi);
        
        pep_pi.insert(std::end(pep_pi),
                             std::make_move_iterator(std::begin(xl_pi)),
                             std::make_move_iterator(std::end(xl_pi)));

        NuXLRTPrediction rt_pred;
        rt_pred.train(in_spectra, pep_pi, protein_ids); // train on best XLs and best peptides
        rt_pred.predict(peptide_ids); // predict on all

        // add RT prediction as extra feature for percolator      
        auto search_parameters = protein_ids[0].getSearchParameters();
        std::string new_features = StringUtils::toStr(search_parameters.getMetaValue("extra_features")) + std::string(",RT_error,RT_predict");
        search_parameters.setMetaValue("extra_features", new_features);
        protein_ids[0].setSearchParameters(search_parameters);
      }

      // write ProteinIdentifications and PeptideIdentifications to IdXML
      IdXMLFile().store(out_idxml, protein_ids, peptide_ids);
      if (!out_qpx_dir.empty()) { qpx_psms = qpxPSMs_(peptide_ids, qpx_fragment_shift_ppm); }

      // generate filtered results
      IDFilter::keepNBestHits(peptide_ids, 1);
      IDFilter::removeUnreferencedProteins(protein_ids, peptide_ids);

      // split PSMs into XLs and non-XLs but keep only best one of both
      OPENMS_LOG_INFO << "Calculating peptide and XL q-values." << endl;
      std::string original_PSM_output_filename(out_idxml);
      StringUtils::substitute(original_PSM_output_filename, ".idXML", "_");
      PeptideIdentificationList pep_pi, xl_pi;
      if (extra_output_directory.empty())
      {
        fdr.calculatePeptideAndXLQValueAndFilterAtPSMLevel(protein_ids,
          peptide_ids,
          pep_pi, 
          peptide_FDR,
          peptide_FDR, // for now we choose same peptide-level FDR = PSM-level FDR for non-cross-links
          xl_pi,
          XL_FDR,
          XL_peptidelevel_FDR,
          original_PSM_output_filename,
          decoy_factor);
        // copy XL results (with highest threshold=little filtering) to output
        if (!out_xl_idxml.empty())
        {
          File::copy(original_PSM_output_filename + StringUtils::number(xl_fdr_max, 4) + "_XLs.idXML", out_xl_idxml);
        }
      }
      else
      { // use output_folder
        std::string id_xml_out = extra_output_directory;
        StringUtils::ensureLastChar(id_xml_out, '/');
        id_xml_out += StringUtils::substituted(File::basename(out_idxml), ".idXML", "_");

        fdr.calculatePeptideAndXLQValueAndFilterAtPSMLevel(protein_ids,
          peptide_ids,
          pep_pi, 
          peptide_FDR,
          peptide_FDR, // for now we choose same peptide-level FDR = PSM-level FDR for non-cross-links
          xl_pi,
          XL_FDR,
          XL_peptidelevel_FDR,
          id_xml_out,
          decoy_factor);
        // copy XL results (with highest threshold=little filtering) to output
        if (!out_xl_idxml.empty())
        {
          File::copy(id_xml_out + StringUtils::number(xl_fdr_max, 4) + "_XLs.idXML", out_xl_idxml);
        }
      }

      OPENMS_LOG_INFO << "done." << endl;

      ///////////////////////////////////////////////////////////////////////////////////////////////////////////////////////////
      // score recalibration with percolator

      bool sufficient_PSMs_for_score_recalibration = (xl_pi.size() + pep_pi.size()) >= 1000;
      const std::string weights_out = FileHandler::stripExtension(out_idxml) + ".weights"; // (see the autotune step)
      std::string percolator_executable;
      const Recalibration_ recalibration = recalibration_(percolator_executable);
      if (recalibration != Recalibration_::NONE && sufficient_PSMs_for_score_recalibration) // only try to call percolator if we have some PSMs
      {
        // run percolator on idXML
        std::string perc_out = out_idxml;
        StringUtils::substitute(perc_out, ".idXML", "_perc.idXML");
        std::string pin = out_idxml;
        StringUtils::substitute(pin, ".idXML", ".tsv");

        bool recalibrated = false;
        OPENMS_LOG_INFO << "Running percolator." << endl;
        if (recalibration == Recalibration_::BUILTIN)
        {
          // In this process. The PSMs are those of out_idxml, with all their hits, as PercolatorAdapter read them
          // (protein_ids and peptide_ids are filtered by now).
          vector<ProteinIdentification> perc_protein_ids;
          PeptideIdentificationList perc_peptide_ids;
          IdXMLFile().load(out_idxml, perc_protein_ids, perc_peptide_ids);
          if (rescoreInProcess_(perc_protein_ids, perc_peptide_ids, "svm", true, weights_out, pin))
          {
            // the rescored PSMs, as PercolatorAdapter wrote them
            IdXMLFile().store(perc_out, perc_protein_ids, perc_peptide_ids);
            protein_ids = std::move(perc_protein_ids);
            peptide_ids = std::move(perc_peptide_ids);
            recalibrated = true;
          }
        }
        else
        {
          std::vector<std::string> process_params = percolatorExecutableParams_(percolator_executable, weights_out);
          process_params.insert(process_params.end(), {"-in", out_idxml, "-out", perc_out,
                         "-train_best_positive",
                         "-score_type", "svm",
                         "-unitnorm",
                         "-post_processing_tdc",
                         "-out_pin", pin});

          if (getStringOption_("peptide:enzyme") == "Lys-C")
          {
            process_params.push_back("-enzyme"); process_params.push_back("lys-c");
          }

          if (runExternalProcess_(percolatorAdapterExecutable_(), process_params) == EXECUTION_OK)
          {
            // load back idXML
            IdXMLFile().load(perc_out, protein_ids, peptide_ids);
            recalibrated = true;
          }
        }
        OPENMS_LOG_INFO << "done." << endl;

        if (!recalibrated)
        { 
          OPENMS_LOG_WARN << "Score recalibration failed." << endl; 
        }
        else
        { 
          // generate filtered results
          IDFilter::keepNBestHits(peptide_ids, 1);
          IDFilter::removeUnreferencedProteins(protein_ids, peptide_ids);

          // the isobaric quantification again, in case the rescoring did not keep the meta values of the hits
          if (!isobaric_channels.empty()) { NuXLIsobaricQuantification::annotate(peptide_ids, isobaric_quant, isobaric_channels); }
          if (!lfq_quant.empty()) { NuXLLabelFreeQuantification::annotate(peptide_ids, lfq_quant, lfq_adduct_formulas); }

	        // annotate NuXL related information to hits and create report
          vector<NuXLReportRow> csv_rows_percolator = NuXLReport::annotate(spectra, peptide_ids, meta_values_to_export, marker_ions_tolerance);

          // save report
          if (!out_tsv.empty())
          {
            TextFile csv_file;
            csv_file.addLine(NuXLReportRowHeader().getString("\t", meta_values_to_export));
            for (const NuXLReportRow& r : csv_rows_percolator)
            {
              csv_file.addLine(r.getString("\t"));
            }
            const std::string out_percolator_tsv = FileHandler::stripExtension(out_tsv) + "_perc.tsv";
            csv_file.store(out_percolator_tsv);
          }

          PeptideIdentificationList pep_pi, xl_pi;
          
          std::string percolator_PSM_output_filename(out_idxml);
          StringUtils::substitute(percolator_PSM_output_filename, ".idXML", "_perc_");
          OPENMS_LOG_INFO << "Calculating peptide and XL q-values for percolator results." << endl;

          if (extra_output_directory.empty())
          {
            fdr.calculatePeptideAndXLQValueAndFilterAtPSMLevel(protein_ids,
              peptide_ids,
              pep_pi, 
              peptide_FDR,
              peptide_FDR, // for now we choose same peptide-level FDR = PSM-level FDR for non-cross-links
              xl_pi,
              XL_FDR,
              XL_peptidelevel_FDR,
              percolator_PSM_output_filename,
              decoy_factor);

            // copy XL results (with highest threshold=little filtering) to outut TODO: first copy would not be needed
            if (!out_xl_idxml.empty())
            {
              File::copy(percolator_PSM_output_filename + StringUtils::number(xl_fdr_max, 4) + "_XLs.idXML", out_xl_idxml);
            }
          }
          else
          { // use output_folder
            std::string id_xml_out = extra_output_directory;
            StringUtils::ensureLastChar(id_xml_out, '/');
            id_xml_out += StringUtils::substituted(File::basename(out_idxml), ".idXML", "_perc_");

            fdr.calculatePeptideAndXLQValueAndFilterAtPSMLevel(protein_ids,
              peptide_ids,
              pep_pi, 
              peptide_FDR,
              peptide_FDR, // for now we choose same peptide-level FDR = PSM-level FDR for non-cross-links
              xl_pi,
              XL_FDR,
              XL_peptidelevel_FDR,
              id_xml_out,
              decoy_factor);


            // copy XL results (with highest threshold=little filtering) to output TODO: first copy would not be needed if percolator succeeds
            if (!out_xl_idxml.empty())
            {
              File::copy(id_xml_out + StringUtils::number(xl_fdr_max, 4) + "_XLs.idXML", out_xl_idxml);
            }
          }
          OPENMS_LOG_INFO << "done." << endl;
        }
      }
      else
      {
        if (sufficient_PSMs_for_score_recalibration == false) 
        {
          OPENMS_LOG_WARN << "Too few PSMs for score recalibration. Skipped." << endl;
        }
      }
    }
    else  // no decoys
    {
      // write ProteinIdentifications and PeptideIdentifications to IdXML
      IdXMLFile().store(out_idxml, protein_ids, peptide_ids);
      if (!out_qpx_dir.empty()) { qpx_psms = qpxPSMs_(peptide_ids, qpx_fragment_shift_ppm); }
      // TODO: probably not supported / wrong at this point
    }

    // save report
    if (!out_tsv.empty())
    {
      TextFile csv_file;
      csv_file.addLine(NuXLReportRowHeader().getString("\t", meta_values_to_export));
      for (Size i = 0; i != csv_rows.size(); ++i)
      {
        csv_file.addLine(csv_rows[i].getString("\t"));
      }

      csv_file.store(out_tsv);
    }

 
 #ifdef _OPENMP
    // free locks
    for (size_t i = 0; i != annotated_XLs_lock.size(); i++) { omp_destroy_lock(&(annotated_XLs_lock[i])); }
    for (size_t i = 0; i != annotated_peptides_lock.size(); i++) { omp_destroy_lock(&(annotated_peptides_lock[i])); }
 #endif

    // -out_qpx: the QPX mz view of the spectra of the PSMs of -out, once all other outputs are written (never fails the run)
    if (!out_qpx_dir.empty())
    {
      writeQPXMzView_(out_qpx_dir, in, qpx_spectra_file, qpx_psms);
    }

    return EXECUTION_OK;
  }

  // only used for fast scoring
  static void postScorePartialLossFragments_(const Size peptide_size,
                                  const PeakSpectrum &exp_spectrum,
                                  double fragment_mass_tolerance,
                                  bool fragment_mass_tolerance_unit_ppm,
                                  const PeakSpectrum &partial_loss_spectrum_z1,
                                  const PeakSpectrum &partial_loss_spectrum_z2,
                                  const PeakSpectrum &marker_ions_sub_score_spectrum_z1,
                                  float &partial_loss_sub_score,
                                  float &marker_ions_sub_score,
                                  float &plss_MIC, 
                                  //float &plss_err, 
                                  float &plss_Morph,
                                  float &plss_modds) 
  {
    OPENMS_PRECONDITION(fragment_mass_tolerance_unit_ppm, "absolute fragment mass toleranes not implemented.");
    const SignedSize& exp_pc_charge = exp_spectrum.getPrecursors()[0].getCharge();

    if (!marker_ions_sub_score_spectrum_z1.empty())
    {
      auto const & r = MorpheusScore::compute(fragment_mass_tolerance * 2.0,
                                             fragment_mass_tolerance_unit_ppm,
                                             exp_spectrum,
                                             exp_spectrum.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX],
                                             marker_ions_sub_score_spectrum_z1,
                                             marker_ions_sub_score_spectrum_z1.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX]);
      marker_ions_sub_score = r.TIC != 0 ? r.MIC / r.TIC : 0;
    }

    if (!partial_loss_spectrum_z1.empty()) // check if we generated partial loss spectra
    {
      vector<double> intensity_sum(peptide_size, 0.0);
      MSSpectrum const * pl_spec = &partial_loss_spectrum_z1;
      if (exp_pc_charge >= 3)
      {
        pl_spec = &partial_loss_spectrum_z2;
      }
      partial_loss_sub_score = HyperScore::compute(fragment_mass_tolerance, 
                                                    fragment_mass_tolerance_unit_ppm,
                                                    exp_spectrum, 
                                                    exp_spectrum.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX],
                                                    *pl_spec,
                                                    pl_spec->getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX],
                                                    intensity_sum);
                                                    
      auto const & pl_sub_scores = MorpheusScore::compute(fragment_mass_tolerance,
                                                          fragment_mass_tolerance_unit_ppm,
                                                          exp_spectrum,
                                                          exp_spectrum.getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX],
                                                          *pl_spec,
                                                          pl_spec->getIntegerDataArrays()[NuXLConstants::IA_CHARGE_INDEX]);      
      plss_MIC = pl_sub_scores.TIC != 0 ? pl_sub_scores.MIC / pl_sub_scores.TIC : 0;
      plss_Morph = pl_sub_scores.score;

      // if we only have 1 peak assume some kind of average error to not underestimate the real error to much
//      plss_err = plss_Morph > 2 ? pl_sub_scores.err_ppm : fragment_mass_tolerance;

      //const double p_random_match = exp_spectrum.getFloatDataArrays()[1][0];
      const double p_random_match = 1e-3;
      plss_modds = matchOddsScore_(pl_spec->size(), (int)plss_Morph, p_random_match);
    }
#ifdef DEBUG_OpenNuXL
    OPENMS_LOG_DEBUG << "scan index: " << scan_index << " achieved score: " << score << endl;
#endif
  }
};

map<std::string, vector<vector<double>>> OpenNuXL::fragment_adduct2block_if_masses_present = {};

int main(int argc, const char** argv)
{
  OpenNuXL tool;
  return tool.main(argc, argv);
}

/// @endcond
