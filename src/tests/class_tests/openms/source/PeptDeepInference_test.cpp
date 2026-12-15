// Copyright (c) 2002-present, OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepCCSInference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepRTInference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepMS2Inference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepInput.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#include <OpenMS/CHEMISTRY/AASequence.h>
#include <OpenMS/CHEMISTRY/EmpiricalFormula.h>
#include <OpenMS/CHEMISTRY/TheoreticalSpectrumGenerator.h>
#include <OpenMS/CONCEPT/Constants.h>
#include <OpenMS/KERNEL/MSSpectrum.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <set>
#include <stdexcept>
#include <sstream>
#include <string_view>
#include <tuple>

using namespace OpenMS;
using namespace std;

static vector<string> splitCSVLine(const string& line)
{
    vector<string> fields;
    string field;
    stringstream stream(line);
    while (getline(stream, field, ','))
    {
        fields.push_back(field);
    }
    return fields;
}

static map<string, size_t> csvHeaderIndex(const string& header)
{
    vector<string> fields = splitCSVLine(header);
    map<string, size_t> index;
    for (size_t i = 0; i < fields.size(); ++i)
    {
        index[fields[i]] = i;
    }
    return index;
}

static const string& csvField(const vector<string>& fields, const map<string, size_t>& index, const string& name)
{
    auto it = index.find(name);
    if (it == index.end())
    {
        throw runtime_error("Missing CSV column: " + name);
    }
    if (it->second >= fields.size())
    {
        throw runtime_error("CSV row has too few fields for column: " + name);
    }
    return fields[it->second];
}

// Helper to pull AlphaPeptDeep modified sequences and strip terminal underscores
static string getSequenceFromCSV(const vector<string>& fields, const map<string, size_t>& index)
{
    string pep_seq;
    if (index.find("modified_sequence") != index.end()) {
        pep_seq = csvField(fields, index, "modified_sequence");
        if (!pep_seq.empty() && pep_seq.front() == '_') pep_seq.erase(0, 1);
        if (!pep_seq.empty() && pep_seq.back() == '_') pep_seq.pop_back();
    } else {
        pep_seq = csvField(fields, index, "sequence");
    }
    return pep_seq;
}

// Helper to parse strings into OpenMS::AASequence objects for builder tests
static std::vector<OpenMS::AASequence> parsePeptides(const std::vector<std::string>& peptides)
{
    std::vector<OpenMS::AASequence> parsed;
    parsed.reserve(peptides.size());
    for (const std::string& p : peptides)
    {
        parsed.push_back(OpenMS::AASequence::fromString(p));
    }
    return parsed;
}

START_TEST(PeptDeepInference, "$Id$")

// Note: These paths will be resolved by the OpenMS CMake testing environment
const string rt_model = "data/peptdeep_rt_dynamic.onnx";
const string ccs_model = "data/peptdeep_ccs_dynamic.onnx";
const string ms2_model = "data/peptdeep_ms2_dynamic.onnx";
const string irt_reference_data = OPENMS_GET_TEST_DATA_PATH("peptdeep_irt_peptides_predicted.csv");
const string rt_reference_data = OPENMS_GET_TEST_DATA_PATH("proteomicsml_test_data_retention_time_predicted.csv");
const string ccs_reference_data = OPENMS_GET_TEST_DATA_PATH("proteomicsml_test_data_ccs_predicted.csv");
const string ms2_spectra_data = OPENMS_GET_TEST_DATA_PATH("proteomicsml_test_data_ms2_spectra.csv");
const string ms2_reference_data = OPENMS_GET_TEST_DATA_PATH("proteomicsml_test_data_ms2_predicted_intensities.csv");

START_SECTION(AminoAcidVocabulary and Utilities)
    STATUS("Testing vocabulary tokenization for 'AGHCEWQMKYR'...");
    string pep = "AGHCEWQMKYR";

    vector<Int64> expected = {0, 1, 7, 8, 3, 5, 23, 17, 13, 11, 25, 18, 0};

    vector<Int64> actual;
    actual.push_back(0); // N-term padding
    for (char aa : pep) {
        actual.push_back(ML::getAAIndex(aa));
    }
    actual.push_back(0); // C-term padding

    TEST_EQUAL(actual.size(), expected.size());
    for (size_t i = 0; i < expected.size(); ++i) {
        TEST_EQUAL(actual[i], expected[i]);
    }
END_SECTION

START_SECTION(InstrumentEncoding)
    STATUS("Testing peptdeep's instrument encoding...");

    // These indices are peptdeep's, from model_const.yaml, and the models are trained against
    // them -- "We MUST keep the order of these instruments for models", as that file puts it. The
    // MS2 reference fixture agrees: every row of proteomicsml_test_data_ms2_spectra.csv pairs
    // instrument "QE" with instrument_index 0.
    TEST_EQUAL(ML::instrumentIndex("QE"), 0)
    TEST_EQUAL(ML::instrumentIndex("Lumos"), 1)
    TEST_EQUAL(ML::instrumentIndex("timsTOF"), 2)
    TEST_EQUAL(ML::instrumentIndex("SciexTOF"), 3)
    TEST_EQUAL(ML::instrumentIndex("ThermoTOF"), 4)

    // Case-insensitive, as peptdeep's own parse_instrument_indices() is.
    TEST_EQUAL(ML::instrumentIndex("qe"), 0)
    TEST_EQUAL(ML::instrumentIndex("TIMSTOF"), 2)
    TEST_EQUAL(ML::instrumentIndex("sciextof"), 3)

    // peptdeep's instrument_group (default_settings.yaml): instruments it predicts as one of the classes.
    TEST_EQUAL(ML::instrumentIndex("Astral"), 1)
    TEST_EQUAL(ML::instrumentIndex("Eclipse"), 1)
    TEST_EQUAL(ML::instrumentIndex("QEHFX"), 0)
    TEST_EQUAL(ML::instrumentIndex("Exploris480"), 0)
    TEST_EQUAL(ML::instrumentIndex("QE+"), 0)
    // ... also as vendors and mzML files spell them: case, spaces, '-', '_' and "Orbitrap" do not matter.
    TEST_EQUAL(ML::instrumentIndex("Orbitrap Astral"), 1)
    TEST_EQUAL(ML::instrumentIndex("Orbitrap Fusion Lumos"), 1)
    TEST_EQUAL(ML::instrumentIndex("Orbitrap Exploris 480"), 0)
    TEST_EQUAL(ML::instrumentIndex("Q Exactive HF-X"), 0)
    TEST_EQUAL(ML::instrumentIndex("q_exactive_plus"), 0)
    TEST_EQUAL(ML::instrumentIndex("timsTOF Pro 2"), 2)
    TEST_EQUAL(ML::resolveInstrument("Orbitrap Astral"), "Lumos")
    TEST_EQUAL(ML::resolveInstrument("sciextof"), "SciexTOF")
    TEST_EQUAL(ML::normalizeInstrumentName("Orbitrap Exploris 480"), "EXPLORIS480")

    // Every alias has to name one of the classes.
    for (const ML::PeptDeepInstrumentAlias& alias : ML::ALPHAPEPTDEEP_INSTRUMENT_ALIASES)
    {
        TEST_EQUAL(std::find(ML::ALPHAPEPTDEEP_INSTRUMENTS.begin(), ML::ALPHAPEPTDEEP_INSTRUMENTS.end(), alias.instrument)
                   != ML::ALPHAPEPTDEEP_INSTRUMENTS.end(), true)
    }

    // An unknown name is refused rather than given the catch-all slot: a misspelt or unlisted instrument
    // would otherwise be predicted without its instrument, and a name merely close to a known one must not
    // be rounded onto it.
    TEST_EXCEPTION(Exception::IllegalArgument, ML::instrumentIndex("Q"))
    TEST_EXCEPTION(Exception::IllegalArgument, ML::instrumentIndex("QE2"))
    TEST_EXCEPTION(Exception::IllegalArgument, ML::instrumentIndex("Orbitrap"))
    TEST_EXCEPTION(Exception::IllegalArgument, ML::instrumentIndex(""))
    TEST_EQUAL(ML::PEPTDEEP_UNKNOWN_INSTRUMENT_INDEX, 7)

    // Every name has to be encodable, and no two may share a slot.
    TEST_EQUAL(ML::ALPHAPEPTDEEP_INSTRUMENTS.size() <= size_t(ML::PEPTDEEP_MAX_INSTRUMENT_NUM), true)
    set<int64_t> indices;
    for (const std::string_view name : ML::ALPHAPEPTDEEP_INSTRUMENTS)
    {
        const int64_t index = ML::instrumentIndex(name);
        TEST_EQUAL(index >= 0 && index < ML::PEPTDEEP_MAX_INSTRUMENT_NUM, true)
        indices.insert(index);
    }
    TEST_EQUAL(indices.size(), ML::ALPHAPEPTDEEP_INSTRUMENTS.size())

    // An index the one-hot cannot represent has to be refused here: ONNX's OneHot would answer it
    // with an all-off row, dropping the instrument from the prediction instead of failing.
    vector<int64_t> every_slot;
    for (int64_t i = 0; i < ML::PEPTDEEP_MAX_INSTRUMENT_NUM; ++i) { every_slot.push_back(i); }
    ML::validateInstrumentIndices(every_slot);
    TEST_EQUAL(every_slot.size(), size_t(ML::PEPTDEEP_MAX_INSTRUMENT_NUM))

    const vector<int64_t> one_past_the_last = {ML::PEPTDEEP_MAX_INSTRUMENT_NUM};
    const vector<int64_t> negative = {-1};
    const vector<int64_t> good_then_bad = {0, 1, 99};
    TEST_EXCEPTION(Exception::IllegalArgument, ML::validateInstrumentIndices(one_past_the_last))
    TEST_EXCEPTION(Exception::IllegalArgument, ML::validateInstrumentIndices(negative))
    TEST_EXCEPTION(Exception::IllegalArgument, ML::validateInstrumentIndices(good_then_bad))
END_SECTION

START_SECTION(PeptDeepInputBuilder)
    STATUS("Testing shared PeptDeep input featurization...");

    vector<string> peptides = {"AGHCEWQMKYR", "PEPTIDE"};
    ML::PeptDeepInputBatch batch = ML::PeptDeepInputBuilder::buildPeptideBatch(parsePeptides(peptides));

    TEST_EQUAL(batch.batch_size, 2);
    TEST_EQUAL(batch.sequence_length, 13);
    TEST_EQUAL(batch.aa_indices.size(), 26);
    TEST_EQUAL(batch.mod_x.size(), 2 * 13 * ML::PEPTDEEP_MOD_ELEMENTS);

    vector<int64_t> expected_first = {0, 1, 7, 8, 3, 5, 23, 17, 13, 11, 25, 18, 0};
    for (size_t i = 0; i < expected_first.size(); ++i)
    {
        TEST_EQUAL(batch.aa_indices[i], expected_first[i]);
    }

    vector<float> charges = {2.0f, 3.0f};
    vector<float> nces = {30.0f, 27.0f};
    vector<int64_t> instruments = {0, 2};

    ML::PeptDeepInputBatch instrument_batch = ML::PeptDeepInputBuilder::buildProductMetaBatch(parsePeptides(peptides), charges, nces, instruments);

    TEST_REAL_SIMILAR(instrument_batch.charges[0], 0.2f);
    TEST_REAL_SIMILAR(instrument_batch.charges[1], 0.3f);
    TEST_REAL_SIMILAR(instrument_batch.nces[0], 0.3f);
    TEST_REAL_SIMILAR(instrument_batch.nces[1], 0.27f);
    TEST_EQUAL(instrument_batch.instrument_indices[1], 2);

    STATUS("Testing native getDiffFormula() modification featurization (mod_x tensor)...");

    std::vector<std::string> mod_peptides = {"PEP(Oxidation)TIDE", "M(Oxidation)Y(Phospho)PEP"};
    ML::PeptDeepInputBatch mod_batch = ML::PeptDeepInputBuilder::buildPeptideBatch(parsePeptides(mod_peptides));

    TEST_EQUAL(mod_batch.batch_size, 2);
    TEST_EQUAL(mod_batch.sequence_length, 9);
    TEST_EQUAL(mod_batch.mod_x.size(), 2 * 9 * ML::PEPTDEEP_MOD_ELEMENTS);

    // 1. Verify "PEP(Oxidation)TIDE"
    size_t pep_mod_pos = 3;
    size_t pep_oxygen_idx = (0 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (pep_mod_pos * ML::PEPTDEEP_MOD_ELEMENTS) + 3;
    TEST_REAL_SIMILAR(mod_batch.mod_x[pep_oxygen_idx], 1.0f);
    TEST_REAL_SIMILAR(mod_batch.mod_x[pep_oxygen_idx - 1], 0.0f);

    // 2. Verify "M(Oxidation)Y(Phospho)PEP"
    size_t phos_mod_pos = 2;
    size_t phos_h_idx = (1 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (phos_mod_pos * ML::PEPTDEEP_MOD_ELEMENTS) + 1;
    size_t phos_o_idx = (1 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (phos_mod_pos * ML::PEPTDEEP_MOD_ELEMENTS) + 3;
    size_t phos_p_idx = (1 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (phos_mod_pos * ML::PEPTDEEP_MOD_ELEMENTS) + 4;

    TEST_REAL_SIMILAR(mod_batch.mod_x[phos_h_idx], 1.0f);
    TEST_REAL_SIMILAR(mod_batch.mod_x[phos_o_idx], 3.0f);
    TEST_REAL_SIMILAR(mod_batch.mod_x[phos_p_idx], 1.0f);

    STATUS("Testing terminal modifications...");
    std::vector<std::string> term_peptides = {"(Acetyl)PEPTIDE"};
    ML::PeptDeepInputBatch term_batch = ML::PeptDeepInputBuilder::buildPeptideBatch(parsePeptides(term_peptides));

    size_t acetyl_c_idx = (0 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (0 * ML::PEPTDEEP_MOD_ELEMENTS) + 0;
    size_t acetyl_h_idx = (0 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (0 * ML::PEPTDEEP_MOD_ELEMENTS) + 1;
    size_t acetyl_o_idx = (0 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (0 * ML::PEPTDEEP_MOD_ELEMENTS) + 3;

    TEST_REAL_SIMILAR(term_batch.mod_x[acetyl_c_idx], 2.0f);
    TEST_REAL_SIMILAR(term_batch.mod_x[acetyl_h_idx], 2.0f);
    TEST_REAL_SIMILAR(term_batch.mod_x[acetyl_o_idx], 1.0f);

    STATUS("Testing isotope tracking to specific channels...");
    std::vector<std::string> iso_peptides = {"K(Label:13C(6)15N(2))PEPTIDE"};
    ML::PeptDeepInputBatch iso_batch = ML::PeptDeepInputBuilder::buildPeptideBatch(parsePeptides(iso_peptides));

    size_t k_mod_pos = 1; // K is at index 1 (N-term padding is 0)
    size_t iso_13c_idx = (0 * 10 * ML::PEPTDEEP_MOD_ELEMENTS) + (k_mod_pos * ML::PEPTDEEP_MOD_ELEMENTS) + 105;
    size_t iso_15n_idx = (0 * 10 * ML::PEPTDEEP_MOD_ELEMENTS) + (k_mod_pos * ML::PEPTDEEP_MOD_ELEMENTS) + 106;

    TEST_REAL_SIMILAR(iso_batch.mod_x[iso_13c_idx], 6.0f);
    TEST_REAL_SIMILAR(iso_batch.mod_x[iso_15n_idx], 2.0f);

    STATUS("Testing parsed-length grouping logic...");
    std::vector<std::string> length_peptides = {"M(Oxidation)PEPT"};
    ML::PeptDeepInputBatch length_batch = ML::PeptDeepInputBuilder::buildPeptideBatch(parsePeptides(length_peptides));
    TEST_EQUAL(length_batch.sequence_length, 7);

    STATUS("Testing engine boundaries: Multi-modifications, batch mixing, and exceptions...");
    std::vector<std::string> mixed_peptides = {
        "PEPTIDE",                             // Row 0: No mods
        "M(Oxidation)M(Oxidation)M(Oxidation)" // Row 1: Max mods
    };
    ML::PeptDeepInputBatch mixed_batch = ML::PeptDeepInputBuilder::buildPeptideBatch(parsePeptides(mixed_peptides));

    TEST_EQUAL(mixed_batch.batch_size, 2);
    TEST_EQUAL(mixed_batch.sequence_length, 9);
    TEST_EQUAL(mixed_batch.mod_x.size(), 2 * 9 * ML::PEPTDEEP_MOD_ELEMENTS);

    size_t row0_oxygen_idx = (0 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (1 * ML::PEPTDEEP_MOD_ELEMENTS) + 3;
    TEST_REAL_SIMILAR(mixed_batch.mod_x[row0_oxygen_idx], 0.0f);

    size_t row1_m1_oxygen_idx = (1 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (1 * ML::PEPTDEEP_MOD_ELEMENTS) + 3;
    size_t row1_m3_oxygen_idx = (1 * 9 * ML::PEPTDEEP_MOD_ELEMENTS) + (3 * ML::PEPTDEEP_MOD_ELEMENTS) + 3;
    TEST_REAL_SIMILAR(mixed_batch.mod_x[row1_m1_oxygen_idx], 1.0f);
    TEST_REAL_SIMILAR(mixed_batch.mod_x[row1_m3_oxygen_idx], 1.0f);

    STATUS("Testing out-of-bounds heap corruption guard and invalid modification traps...");
    ML::PeptDeepInputConfig strict_config;
    strict_config.fixed_sequence_length = 5;
    std::vector<std::string> long_peptides = {"PEPTIDEK"};
    TEST_EXCEPTION(Exception::IllegalArgument, ML::PeptDeepInputBuilder::buildPeptideBatch(parsePeptides(long_peptides), strict_config));

    std::vector<std::string> fake_peptides = {"PEP(FakeMod)TIDE"};
    TEST_EXCEPTION(Exception::InvalidValue, parsePeptides(fake_peptides));

END_SECTION

START_SECTION(PeptDeepRTInference)
    STATUS("Verifying RT prediction for iRT peptide LGGNEQVTR against Python ONNX Runtime...");

    ifstream input(irt_reference_data);
    TEST_EQUAL(input.good(), true);

    if (input.good())
    {
        string header;
        getline(input, header);
        map<string, size_t> index = csvHeaderIndex(header);

        string sequence;
        float expected_rt_pred = 0.0f;

        string line;
        while (getline(input, line))
        {
            if (line.empty())
            {
                continue;
            }

            vector<string> fields = splitCSVLine(line);
            if (csvField(fields, index, "sequence") == "LGGNEQVTR")
            {
                sequence = csvField(fields, index, "sequence");
                expected_rt_pred = static_cast<float>(stod(csvField(fields, index, "rt_pred_onnx")));
                break;
            }
        }

        TEST_EQUAL(sequence.empty(), false);

        PeptDeepRTInference rt_engine(rt_model);
        auto rt_preds = rt_engine.predictRT({sequence});

        TEST_EQUAL(rt_preds.size(), 1);
        TEST_REAL_SIMILAR(rt_preds[0], expected_rt_pred);

        // the same value, bit for bit, alone and in a model run with other peptides of its length: ONNX Runtime takes
        // another kernel for a run of one row, so a single peptide runs as two copies of itself (without this, the RT
        // of SAMPLEPEK and the CCS of PEPTIDEKR alone differ in the last bits on x86-64)
        const vector<string> nine = {"SAMPLEPEK", "PEPTIDEKR", sequence};
        TEST_EQUAL(rt_engine.predictRT({nine[0]})[0], rt_engine.predictRT(nine)[0])
        PeptDeepCCSInference ccs_engine(ccs_model);
        TEST_EQUAL(ccs_engine.predictCCS({nine[1]}, {2.0f})[0], ccs_engine.predictCCS({nine[1], nine[0], nine[2]}, {2.0f, 2.0f, 2.0f})[0])
    }
END_SECTION

START_SECTION(PeptDeepRTInference ONNX parity with AlphaPeptDeep Python predictions)
    STATUS("Verifying RT predictions against saved Python ONNX Runtime rt_pred_onnx values...");

    ifstream input(rt_reference_data);
    if (!input.good())
    {
        TEST_EQUAL(input.good(), true);
    }
    else
    {
        string header;
        getline(input, header);
        map<string, size_t> index = csvHeaderIndex(header);

        vector<string> peptides;
        vector<float> expected_rt_preds;

        string line;
        while (getline(input, line))
        {
            if (line.empty())
            {
                continue;
            }

            vector<string> fields = splitCSVLine(line);
            peptides.push_back(getSequenceFromCSV(fields, index));
            expected_rt_preds.push_back(static_cast<float>(stod(csvField(fields, index, "rt_pred_onnx"))));
        }

        TEST_EQUAL(peptides.empty(), false);

        PeptDeepRTInference rt_engine(rt_model);
        vector<float> actual_rt_preds = rt_engine.predictRT(peptides);

        TEST_EQUAL(actual_rt_preds.size(), expected_rt_preds.size());

        float max_abs_error = 0.0f;
        for (size_t i = 0; i < actual_rt_preds.size(); ++i)
        {
            max_abs_error = max(max_abs_error, static_cast<float>(fabs(actual_rt_preds[i] - expected_rt_preds[i])));
        }

        STATUS("Maximum absolute RT prediction error: " << max_abs_error);
        TEST_EQUAL(max_abs_error < 1e-4f, true);
    }
END_SECTION

START_SECTION(PeptDeepCCSInference ONNX parity with AlphaPeptDeep Python predictions)
    STATUS("Verifying CCS predictions against saved Python ONNX Runtime ccs_pred_onnx values...");

    ifstream input(ccs_reference_data);
    if (!input.good())
    {
        TEST_EQUAL(input.good(), true);
    }
    else
    {
        string header;
        getline(input, header);
        map<string, size_t> index = csvHeaderIndex(header);

        vector<string> peptides;
        vector<float> charges;
        vector<float> expected_ccs_preds;

        string line;
        while (getline(input, line))
        {
            if (line.empty())
            {
                continue;
            }

            vector<string> fields = splitCSVLine(line);
            peptides.push_back(getSequenceFromCSV(fields, index));
            charges.push_back(static_cast<float>(stod(csvField(fields, index, "charge"))));
            expected_ccs_preds.push_back(static_cast<float>(stod(csvField(fields, index, "ccs_pred_onnx"))));
        }

        TEST_EQUAL(peptides.empty(), false);

        PeptDeepCCSInference ccs_engine(ccs_model);
        vector<float> actual_ccs_preds = ccs_engine.predictCCS(peptides, charges);

        TEST_EQUAL(actual_ccs_preds.size(), expected_ccs_preds.size());

        float max_abs_error = 0.0f;
        for (size_t i = 0; i < actual_ccs_preds.size(); ++i)
        {
            max_abs_error = max(max_abs_error, static_cast<float>(fabs(actual_ccs_preds[i] - expected_ccs_preds[i])));
        }

        STATUS("Maximum absolute CCS prediction error: " << max_abs_error);
        TEST_EQUAL(max_abs_error < 1e-3f, true);
    }
END_SECTION

START_SECTION(PeptDeepMS2Inference)
    STATUS("Verifying MS2 fragment intensity array lengths and math...");
    PeptDeepMS2Inference ms2_engine(ms2_model);

    vector<string> ms2_peptides = {"PEPTIDEK"};
    vector<float> charges = {2.0f};
    vector<float> nces = {30.0f};
    vector<int64_t> instruments = {ML::instrumentIndex("QE")}; // 0, see ML::ALPHAPEPTDEEP_INSTRUMENTS

    auto ms2_preds = ms2_engine.predictMS2(ms2_peptides, charges, nces, instruments);

    TEST_EQUAL(ms2_preds.size(), 1);

    // PEPTIDEK length = 8. Valid fragments = 7.
    size_t expected_length = (ms2_peptides[0].length() - 1) * 8;
    TEST_EQUAL(ms2_preds[0].size(), expected_length);

    float max_intensity = 0.0f;
    for (float val : ms2_preds[0]) {
        if (val > max_intensity) {
            max_intensity = val;
        }
    }
    TEST_REAL_SIMILAR(max_intensity, 1.0f);

END_SECTION

START_SECTION(std::vector<MSSpectrum> predictSpectra(const std::vector<std::string>& peptides, const std::vector<int>& charges, const std::vector<float>& nces, const std::vector<int64_t>& instrument_indices, double min_intensity = 0.01, bool modloss = false))
    PeptDeepMS2Inference ms2_engine(ms2_model);
    const int64_t qe = ML::instrumentIndex("QE");

    vector<MSSpectrum> spectra = ms2_engine.predictSpectra({"PEPTIDEK", "PEPTIDEK"}, {2, 1}, {30.0f, 30.0f}, {qe, qe});
    TEST_EQUAL(spectra.size(), 2)

    // annotated as TheoreticalSpectrumGenerator annotates its spectra
    const MSSpectrum& z2 = spectra[0];
    TEST_EQUAL(z2.getMSLevel(), 2)
    TEST_EQUAL(z2.getName(), "PEPTIDEK/2")
    TEST_EQUAL(z2.isSorted(), true)
    TEST_EQUAL(z2.getStringDataArrays().size(), 1)
    TEST_EQUAL(z2.getStringDataArrays()[0].getName(), Constants::UserParam::IonNames)
    TEST_EQUAL(z2.getStringDataArrays()[0].size(), z2.size())
    TEST_EQUAL(z2.getIntegerDataArrays()[0].getName(), "Charges")
    TEST_EQUAL(z2.getIntegerDataArrays()[0].size(), z2.size())
    TEST_EQUAL(z2.getPrecursors().size(), 1)
    TEST_EQUAL(z2.getPrecursors()[0].getCharge(), 2)
    TEST_REAL_SIMILAR(z2.getPrecursors()[0].getMZ(), AASequence::fromString("PEPTIDEK").getMZ(2))

    // the base peak is y6+ (Python ONNX Runtime reference) at intensity 1, at the m/z of y6+
    TEST_EQUAL(z2.empty(), false)
    ABORT_IF(z2.empty()) // the base peak checks below need a peak
    const Size base = std::max_element(z2.begin(), z2.end(), [](const Peak1D& a, const Peak1D& b) { return a.getIntensity() < b.getIntensity(); }) - z2.begin();
    TEST_EQUAL(z2.getStringDataArrays()[0][base], "y6+")
    TEST_REAL_SIMILAR(z2[base].getIntensity(), 1.0)
    TEST_REAL_SIMILAR(z2[base].getMZ(), AASequence::fromString("PTIDEK").getMZ(1, Residue::YIon))

    // the intensities are those of predictMS2(), at the fragments ionIndex() names
    const vector<float> raw = ms2_engine.predictMS2({"PEPTIDEK"}, {2.0f}, {30.0f}, {qe})[0];
    for (Size i = 0; i < z2.size(); ++i)
    {
      const std::string name = z2.getStringDataArrays()[0][i];
      const int charge = z2.getIntegerDataArrays()[0][i];
      const size_t ordinal = std::stoul(name.substr(1, name.size() - 1 - charge));
      const size_t index = PeptDeepMS2Inference::ionIndex(8, name[0], ordinal, charge);
      TEST_REAL_SIMILAR(z2[i].getIntensity(), raw[index] / raw[PeptDeepMS2Inference::ionIndex(8, 'y', 6, 1)])
      TEST_EQUAL(z2[i].getIntensity() >= 0.01, true)
    }

    // a singly charged precursor gets no doubly charged fragments
    const MSSpectrum& z1 = spectra[1];
    TEST_EQUAL(z1.getName(), "PEPTIDEK/1")
    TEST_EQUAL(z1.empty(), false)
    TEST_EQUAL(std::all_of(z1.getIntegerDataArrays()[0].begin(), z1.getIntegerDataArrays()[0].end(), [](int c) { return c == 1; }), true)

    // min_intensity 0 keeps every fragment predicted above zero, so more than the default 0.01
    TEST_EQUAL(ms2_engine.predictSpectra({"PEPTIDEK"}, {2}, {30.0f}, {qe}, 0.0)[0].size() >= z2.size(), true)
    // modified peptides: the modification moves the fragment m/z
    const MSSpectrum ox = ms2_engine.predictSpectra({"PEPTM(Oxidation)IDEK"}, {2}, {30.0f}, {qe}, 0.0, true)[0];
    TEST_EQUAL(ox.getName(), "PEPTM(Oxidation)IDEK/2")

    auto loss_peaks = [](const MSSpectrum& s) {
      vector<std::string> names;
      for (const std::string& name : s.getStringDataArrays()[0]) { if (name.find('-') != std::string::npos) { names.push_back(name); } }
      return names;
    };
    // peptdeep has no modloss for Oxidation@M (importance below its modloss_importance_level), although the model
    // predicts values in those channels, nor for unmodified peptides
    TEST_EQUAL(loss_peaks(ox).empty(), true)
    TEST_EQUAL(loss_peaks(z2).empty(), true)

    // modloss: the fragments that contain a phosphorylated S lose H3PO4; in PEPS(Phospho)TIDEK these are b4-b8 and
    // y6-y8, and the base peak is y7 - H3PO4 (Python ONNX Runtime reference)
    const int64_t lumos = ML::instrumentIndex("Lumos");
    const MSSpectrum phospho = ms2_engine.predictSpectra({"PEPS(Phospho)TIDEK"}, {2}, {30.0f}, {lumos}, 0.0, true)[0];
    const vector<std::string> losses = loss_peaks(phospho);
    TEST_EQUAL(losses.empty(), false)
    for (const std::string& name : losses)
    {
      TEST_EQUAL(name.find("-H3O4P1+") != std::string::npos, true)
      const size_t ordinal = std::stoul(name.substr(1, name.find('-') - 1));
      TEST_EQUAL(name[0] == 'b' ? ordinal >= 4 : ordinal >= 6, true) // contains S4
    }
    const vector<float> phospho_raw = ms2_engine.predictMS2({"PEPS(Phospho)TIDEK"}, {2.0f}, {30.0f}, {lumos})[0];
    TEST_EQUAL(phospho.empty(), false)
    ABORT_IF(phospho.empty())
    const Size ph_base = std::max_element(phospho.begin(), phospho.end(), [](const Peak1D& a, const Peak1D& b) { return a.getIntensity() < b.getIntensity(); }) - phospho.begin();
    TEST_EQUAL(phospho.getStringDataArrays()[0][ph_base], "y7-H3O4P1+")
    TEST_REAL_SIMILAR(phospho[ph_base].getIntensity(), 1.0)
    TEST_REAL_SIMILAR(phospho_raw[PeptDeepMS2Inference::ionIndex(9, 'y', 7, 1) + PeptDeepMS2Inference::MODLOSS_OFFSET], 1.0)
    TEST_REAL_SIMILAR(phospho[ph_base].getMZ(),
                      AASequence::fromString("PS(Phospho)TIDEK").getMZ(1, Residue::YIon) - EmpiricalFormula("H3PO4").getMonoWeight())
    // without modloss: only the b and y ions, rescaled to their own base peak
    const MSSpectrum phospho_plain = ms2_engine.predictSpectra({"PEPS(Phospho)TIDEK"}, {2}, {30.0f}, {lumos}, 0.0, false)[0];
    TEST_EQUAL(loss_peaks(phospho_plain).empty(), true)
    TEST_EQUAL(phospho_plain.size(), phospho.size() - losses.size())
    TEST_EQUAL(phospho_plain.empty(), false)
    ABORT_IF(phospho_plain.empty())
    TEST_REAL_SIMILAR(std::max_element(phospho_plain.begin(), phospho_plain.end(), [](const Peak1D& a, const Peak1D& b) { return a.getIntensity() < b.getIntensity(); })->getIntensity(), 1.0)

    // modloss is off by default (as in peptdeep, ProSE and PeptDeepRescoring)
    const MSSpectrum phospho_default = ms2_engine.predictSpectra({"PEPS(Phospho)TIDEK"}, {2}, {30.0f}, {lumos}, 0.0)[0];
    TEST_EQUAL(phospho_default.size(), phospho_plain.size())
    TEST_EQUAL(loss_peaks(phospho_default).empty(), true)

    TEST_EXCEPTION(Exception::IllegalArgument, ms2_engine.predictSpectra({"PEPTIDEK"}, {0}, {30.0f}, {qe}))
END_SECTION

START_SECTION(static MSSpectrum toSpectrum(const AASequence& peptide, int charge, const std::vector<float>& prediction, double min_intensity = 0.01, bool modloss = false))
    PeptDeepMS2Inference ms2_engine(ms2_model);
    const int64_t lumos = ML::instrumentIndex("Lumos");
    const vector<string> peptides = {"PEPTIDEK", "AGHS(Phospho)EWQK", "PEPS(Phospho)TIDEK"};
    const vector<int> charges = {2, 3, 1};
    const vector<vector<float>> predictions = ms2_engine.predictMS2(peptides, {2.0f, 3.0f, 1.0f}, {30.0f, 30.0f, 30.0f}, {lumos, lumos, lumos});
    for (const bool modloss : {false, true})
    {
      const vector<MSSpectrum> spectra = ms2_engine.predictSpectra(peptides, charges, {30.0f, 30.0f, 30.0f}, {lumos, lumos, lumos}, 0.01, modloss);
      for (Size i = 0; i < peptides.size(); ++i)
      {
        // predictSpectra() is predictMS2() followed by toSpectrum()
        const MSSpectrum decoded = PeptDeepMS2Inference::toSpectrum(AASequence::fromString(peptides[i]), charges[i], predictions[i], 0.01, modloss);
        TEST_EQUAL(decoded == spectra[i], true)
      }
    }

    // the m/z and names are TheoreticalSpectrumGenerator's: of every b/y ion of charge 1 and 2 it makes, the predicted ones
    const MSSpectrum all = PeptDeepMS2Inference::toSpectrum(AASequence::fromString("PEPTIDEK"), 2, predictions[0], 0.0);
    Param p = TheoreticalSpectrumGenerator().getParameters();
    p.setValue("add_first_prefix_ion", "true");
    p.setValue("add_metainfo", "true");
    TheoreticalSpectrumGenerator generator;
    generator.setParameters(p);
    PeakSpectrum theoretical;
    generator.getSpectrum(theoretical, AASequence::fromString("PEPTIDEK"), 1, 2);
    std::map<std::string, double> mz_of;
    for (Size t = 0; t < theoretical.size(); ++t) { mz_of[theoretical.getStringDataArrays()[0][t]] = theoretical[t].getMZ(); }
    for (Size i = 0; i < all.size(); ++i)
    {
      TEST_EQUAL(all[i].getMZ(), mz_of.at(all.getStringDataArrays()[0][i])) // exactly
    }

    // fragments at exactly min_intensity are left out (as ProSE leaves out those at 0.01)
    vector<float> synthetic(7 * PeptDeepMS2Inference::ION_CHANNELS, 0.0f);
    synthetic[PeptDeepMS2Inference::ionIndex(8, 'y', 2, 1)] = 1.0f;
    synthetic[PeptDeepMS2Inference::ionIndex(8, 'b', 1, 1)] = 0.5f;
    synthetic[PeptDeepMS2Inference::ionIndex(8, 'b', 2, 1)] = 0.25f;
    TEST_EQUAL(PeptDeepMS2Inference::toSpectrum(AASequence::fromString("PEPTIDEK"), 2, synthetic, 0.5).size(), 1)
    TEST_EQUAL(PeptDeepMS2Inference::toSpectrum(AASequence::fromString("PEPTIDEK"), 2, synthetic, 0.25).size(), 2)
    TEST_EQUAL(PeptDeepMS2Inference::toSpectrum(AASequence::fromString("PEPTIDEK"), 2, synthetic, 0.0).size(), 3)
    // no predicted intensity: no peaks, but the precursor
    const MSSpectrum empty = PeptDeepMS2Inference::toSpectrum(AASequence::fromString("PEPTIDEK"), 2, vector<float>(56, 0.0f));
    TEST_EQUAL(empty.empty(), true)
    TEST_EQUAL(empty.getPrecursors().size(), 1)

    TEST_EXCEPTION(Exception::InvalidValue, PeptDeepMS2Inference::toSpectrum(AASequence::fromString("PEPTIDEKK"), 2, predictions[0]))
    // a one-residue peptide has no cleavage position: no fragment peaks, the precursor only; a batch with one decodes
    const MSSpectrum single = PeptDeepMS2Inference::toSpectrum(AASequence::fromString("K"), 1, {});
    TEST_EQUAL(single.empty(), true)
    TEST_EQUAL(single.getPrecursors().size(), 1)
    TEST_EXCEPTION(Exception::InvalidValue, PeptDeepMS2Inference::toSpectrum(AASequence::fromString("K"), 1, predictions[0]))
    const vector<MSSpectrum> with_single = ms2_engine.predictSpectra({"K", "PEPTIDEK"}, {1, 2}, {30.0f, 30.0f}, {lumos, lumos});
    TEST_EQUAL(with_single.size(), 2)
    TEST_EQUAL(with_single[0].empty(), true)
    TEST_EQUAL(with_single[1] == ms2_engine.predictSpectra({"PEPTIDEK"}, {2}, {30.0f}, {lumos})[0], true)
    TEST_EXCEPTION(Exception::IllegalArgument, PeptDeepMS2Inference::toSpectrum(AASequence::fromString("PEPTIDEK"), 0, predictions[0]))
END_SECTION

START_SECTION(static int maxFragmentCharge(int precursor_charge))
    TEST_EQUAL(PeptDeepMS2Inference::maxFragmentCharge(1), 1)
    TEST_EQUAL(PeptDeepMS2Inference::maxFragmentCharge(2), 2)
    TEST_EQUAL(PeptDeepMS2Inference::maxFragmentCharge(5), 2)
END_SECTION

START_SECTION([EXTRA] predictSpectra() reproduces the fragment ions of peptdeep itself)
    // peptdeep_reference_ions.tsv (tools/scripts/make_peptdeep_reference_ions.py): the ions peptdeep itself (PyTorch,
    // its generic models, mask_modloss=False) reports for 23 (phospho)peptides at precursor charges 1 to 4, with
    // NCEs and instruments varied: m/z, and intensity relative to the most intense ion, down to 0.001. The decoding
    // follows peptdeep: no charge 2 fragments of singly charged precursors, H3PO4 losses exactly on the fragments
    // that contain a phosphorylated S or T, the same normalisation.
    ifstream input(OPENMS_GET_TEST_DATA_PATH("peptdeep_reference_ions.tsv"));
    TEST_EQUAL(input.good(), true)
    using Ion = std::tuple<char, int, int, bool>; // type, ordinal, fragment charge, H3PO4 loss
    std::map<std::tuple<string, int, float, string>, std::map<Ion, std::pair<double, double>>> reference;
    string line;
    while (getline(input, line))
    {
      if (line.empty() || line[0] == '#' || line.rfind("peptide\t", 0) == 0) { continue; }
      vector<string> f;
      std::stringstream fields(line);
      for (string field; getline(fields, field, '\t');) { f.push_back(field); }
      ABORT_IF(f.size() != 10)
      reference[{f[0], std::stoi(f[1]), std::stof(f[2]), f[3]}][{f[4][0], std::stoi(f[5]), std::stoi(f[6]), f[7] == "H3PO4"}] =
        {std::stod(f[8]), std::stod(f[9])};
    }
    TEST_EQUAL(reference.size(), 92)

    vector<string> peptides;
    vector<int> charges;
    vector<float> nces;
    vector<int64_t> instruments;
    for (const auto& [precursor, ions] : reference)
    {
      peptides.push_back(std::get<0>(precursor));
      charges.push_back(std::get<1>(precursor));
      nces.push_back(std::get<2>(precursor));
      instruments.push_back(ML::instrumentIndex(std::get<3>(precursor)));
    }
    PeptDeepMS2Inference ms2_engine(ms2_model, 2);
    const vector<MSSpectrum> spectra = ms2_engine.predictSpectra(peptides, charges, nces, instruments, 0.01, true);
    TEST_EQUAL(spectra.size(), 92)

    // ions within 0.0005 of the 0.01 threshold may fall on either side (another ONNX Runtime, another CPU)
    const double threshold = 0.01, margin = 0.0005;
    Size compared = 0, missing = 0, extra = 0, h3po4 = 0, doubly_of_singly = 0;
    double max_mz_error = 0.0, max_intensity_error = 0.0;
    Size k = 0;
    for (const auto& [precursor, ions] : reference)
    {
      const MSSpectrum& spectrum = spectra[k++];
      std::set<Ion> predicted;
      for (Size i = 0; i < spectrum.size(); ++i)
      {
        const string& name = spectrum.getStringDataArrays()[0][i];
        Size digits = 1;
        while (digits < name.size() && std::isdigit(static_cast<unsigned char>(name[digits]))) { ++digits; }
        const Ion ion{name[0], std::stoi(name.substr(1, digits - 1)), static_cast<int>(std::count(name.begin(), name.end(), '+')),
                      name.find('-') != string::npos};
        predicted.insert(ion);
        if (std::get<3>(ion)) { ++h3po4; }
        if (std::get<1>(precursor) == 1 && std::get<2>(ion) == 2) { ++doubly_of_singly; }
        const auto ref = ions.find(ion);
        if (ref == ions.end() || ref->second.second < threshold - margin) { ++extra; continue; }
        max_mz_error = std::max(max_mz_error, std::fabs(spectrum[i].getMZ() - ref->second.first));
        max_intensity_error = std::max(max_intensity_error, std::fabs(spectrum[i].getIntensity() - ref->second.second));
        ++compared;
      }
      for (const auto& [ion, value] : ions)
      {
        if (value.second > threshold + margin && predicted.count(ion) == 0) { ++missing; }
      }
    }
    TEST_EQUAL(missing, 0)
    TEST_EQUAL(extra, 0)
    TEST_EQUAL(doubly_of_singly, 0)
    TEST_EQUAL(compared > 1500, true)
    TEST_EQUAL(h3po4 > 50, true)
    TEST_EQUAL(max_mz_error < 5e-4, true)      // peptdeep keeps m/z as float32
    TEST_EQUAL(max_intensity_error < 1e-4, true)
    STATUS("compared " << compared << " ions (" << h3po4 << " H3PO4 losses): max m/z error " << max_mz_error
           << ", max intensity error " << max_intensity_error)
END_SECTION

START_SECTION(PeptDeepMS2Inference refuses MS2 output layouts it cannot decode)
    // Models (tools/scripts/make_peptdeep_layout_test_models.py) whose output is decoded with PeptDeep's layout
    // would attach their values to the wrong ions (four channels: b2+ would read the b_z1 value of the third
    // cleavage position) or drop the last positions (too few rows): an exception rather than wrong spectra.
    const vector<int64_t> qe = {ML::instrumentIndex("QE")};
    PeptDeepMS2Inference four_channels(OPENMS_GET_TEST_DATA_PATH("peptdeep_ms2_layout_4channels.onnx"));
    TEST_EXCEPTION(Exception::InvalidValue, four_channels.predictMS2({"PEPTIDEK"}, {2.0f}, {30.0f}, qe))
    TEST_EXCEPTION(Exception::InvalidValue, four_channels.predictSpectra({"PEPTIDEK"}, {2}, {30.0f}, qe))
    TEST_EXCEPTION(Exception::InvalidValue, four_channels.predictSpectra({"PEPTIDEK"}, {2}, {30.0f}, qe, 0.01, false))

    // too few rows depends on the peptide (IllegalArgument, as a too long peptide): a model with a fixed number of
    // rows predicts the peptides that fit, and refuses the longer ones
    PeptDeepMS2Inference short_rows(OPENMS_GET_TEST_DATA_PATH("peptdeep_ms2_layout_short.onnx"));
    TEST_EXCEPTION(Exception::IllegalArgument, short_rows.predictMS2({"PEPTIDEK"}, {2.0f}, {30.0f}, qe))
    TEST_EXCEPTION(Exception::IllegalArgument, short_rows.predictSpectra({"PEPTIDEK"}, {2}, {30.0f}, qe))
    PeptDeepMS2Inference fixed_rows(OPENMS_GET_TEST_DATA_PATH("peptdeep_ms2_layout_7rows.onnx"));
    const vector<vector<float>> fits = fixed_rows.predictMS2({"PEPTIDEK", "PEPTIDE"}, {2.0f, 2.0f}, {30.0f, 30.0f}, {qe[0], qe[0]});
    TEST_EQUAL(fits[0].size(), 7 * PeptDeepMS2Inference::ION_CHANNELS)
    TEST_EQUAL(fits[1].size(), 6 * PeptDeepMS2Inference::ION_CHANNELS)
    TEST_EXCEPTION(Exception::IllegalArgument, fixed_rows.predictMS2({"PEPTIDEK", "PEPTIDEKK"}, {2.0f, 2.0f}, {30.0f, 30.0f}, {qe[0], qe[0]}))

    // the right shape, but float16 values, which a float32 read would misinterpret (RT and CCS read theirs alike)
    PeptDeepMS2Inference float16(OPENMS_GET_TEST_DATA_PATH("peptdeep_ms2_layout_float16.onnx"));
    TEST_EXCEPTION(Exception::InvalidValue, float16.predictMS2({"PEPTIDEK"}, {2.0f}, {30.0f}, qe))
    TEST_EXCEPTION(Exception::InvalidValue, float16.predictSpectra({"PEPTIDEK"}, {2}, {30.0f}, qe))
    PeptDeepRTInference float16_rt(OPENMS_GET_TEST_DATA_PATH("peptdeep_ms2_layout_float16.onnx"));
    TEST_EXCEPTION(Exception::InvalidValue, float16_rt.predictRT({"PEPTIDEK"}))
END_SECTION

START_SECTION(PeptDeepRTInference and PeptDeepCCSInference refuse outputs that are not one value per peptide)
    // a constant [1] output would be read past its end for the second peptide of a batch; a [batch, 2] output would
    // give the second peptide the first one's second value
    const vector<string> same_length = {"PEPTIDEK", "PEPTIDER"};
    for (const char* fixture : {"peptdeep_scalar_layout_constant.onnx", "peptdeep_scalar_layout_2channels.onnx",
                                "peptdeep_ms2_layout_short.onnx"})
    {
      PeptDeepRTInference rt(OPENMS_GET_TEST_DATA_PATH(string(fixture)), 1);
      TEST_EXCEPTION(Exception::InvalidValue, rt.predictRT(same_length))
      PeptDeepCCSInference ccs(OPENMS_GET_TEST_DATA_PATH(string(fixture)), 1);
      TEST_EXCEPTION(Exception::InvalidValue, ccs.predictCCS(same_length, {2.0f, 2.0f}))
    }
    // a batch of one peptide runs as two copies of the peptide (the model has a dynamic batch dimension), so a
    // constant [1] output is also refused for one peptide
    PeptDeepRTInference constant_rt(OPENMS_GET_TEST_DATA_PATH("peptdeep_scalar_layout_constant.onnx"), 1);
    TEST_EXCEPTION(Exception::InvalidValue, constant_rt.predictRT({"PEPTIDEK"}))
    // an explicit batch size of one runs a peptide alone, without a second copy
    PeptDeepRTInference constant_rt_one(OPENMS_GET_TEST_DATA_PATH("peptdeep_scalar_layout_constant.onnx"), 1, 1);
    TEST_REAL_SIMILAR(constant_rt_one.predictRT({"PEPTIDEK"})[0], 0.5)
    // a model with a fixed batch dimension of one ([1, length] input, [1] output) runs each peptide alone, also with
    // the default batch size
    for (const size_t batch_size : {size_t(1), size_t(500)})
    {
      PeptDeepRTInference batch1_rt(OPENMS_GET_TEST_DATA_PATH("peptdeep_scalar_layout_batch1.onnx"), 1, batch_size);
      TEST_REAL_SIMILAR(batch1_rt.predictRT({"PEPTIDEK"})[0], 0.5)
      PeptDeepCCSInference batch1_ccs(OPENMS_GET_TEST_DATA_PATH("peptdeep_scalar_layout_batch1.onnx"), 1, batch_size);
      TEST_REAL_SIMILAR(batch1_ccs.predictCCS({"PEPTIDEK"}, {2.0f})[0], 0.5)
    }
    PeptDeepRTInference batch1_rt(OPENMS_GET_TEST_DATA_PATH("peptdeep_scalar_layout_batch1.onnx"), 1, 1);
    const vector<float> two = batch1_rt.predictRT(same_length);
    TEST_EQUAL(two.size(), 2)
    TEST_REAL_SIMILAR(two[1], 0.5)
END_SECTION

START_SECTION(PeptDeepMS2Inference ONNX parity with Python ONNX Runtime predictions)
    STATUS("Verifying MS2 fragment intensities against saved Python ONNX Runtime intensity_onnx values using forced chunking (batch_size=2)...");

    ifstream spectra_input(ms2_spectra_data);
    ifstream expected_input(ms2_reference_data);

    TEST_EQUAL(spectra_input.good(), true);
    TEST_EQUAL(expected_input.good(), true);

    if (spectra_input.good() && expected_input.good())
    {
        string spectra_header;
        getline(spectra_input, spectra_header);
        map<string, size_t> spectra_index = csvHeaderIndex(spectra_header);

        vector<string> peptides;
        vector<float> charges;
        vector<float> nces;
        vector<int64_t> instruments;

        string line;
        while (getline(spectra_input, line))
        {
            if (line.empty())
            {
                continue;
            }

            vector<string> fields = splitCSVLine(line);
            peptides.push_back(getSequenceFromCSV(fields, spectra_index));
            charges.push_back(static_cast<float>(stod(csvField(fields, spectra_index, "charge"))));
            nces.push_back(static_cast<float>(stod(csvField(fields, spectra_index, "nce"))));
            instruments.push_back(static_cast<int64_t>(stoll(csvField(fields, spectra_index, "instrument_index"))));
        }

        TEST_EQUAL(peptides.empty(), false);

        string expected_header;
        getline(expected_input, expected_header);
        map<string, size_t> expected_index = csvHeaderIndex(expected_header);

        vector<vector<float>> expected_intensities(peptides.size());
        while (getline(expected_input, line))
        {
            if (line.empty())
            {
                continue;
            }

            vector<string> fields = splitCSVLine(line);
            size_t row_id = static_cast<size_t>(stoul(csvField(fields, expected_index, "row_id")));
            size_t fragment_position = static_cast<size_t>(stoul(csvField(fields, expected_index, "fragment_position")));
            size_t ion_index = static_cast<size_t>(stoul(csvField(fields, expected_index, "ion_index")));
            float intensity = static_cast<float>(stod(csvField(fields, expected_index, "intensity_onnx")));

            TEST_EQUAL(row_id < expected_intensities.size(), true);
            if (row_id >= expected_intensities.size())
            {
                continue;
            }

            size_t offset = fragment_position * 8 + ion_index;
            if (expected_intensities[row_id].size() <= offset)
            {
                expected_intensities[row_id].resize(offset + 1, 0.0f);
            }
            expected_intensities[row_id][offset] = intensity;
        }

        // Initialize engine with a forced batch size of 2 to exercise the batch chunking logic on mixed sequence lengths
        PeptDeepMS2Inference ms2_engine(ms2_model, 1, 2);

        float max_abs_error = 0.0f;
        auto actual_batched = ms2_engine.predictMS2(peptides, charges, nces, instruments);

        TEST_EQUAL(actual_batched.size(), peptides.size());

        for (size_t i = 0; i < peptides.size(); ++i)
        {
            TEST_EQUAL(actual_batched[i].size(), expected_intensities[i].size());

            const size_t n = min(actual_batched[i].size(), expected_intensities[i].size());
            for (size_t j = 0; j < n; ++j)
            {
                max_abs_error = max(max_abs_error, static_cast<float>(fabs(actual_batched[i][j] - expected_intensities[i][j])));
            }
        }

        STATUS("Maximum absolute MS2 intensity error across batched sets: " << max_abs_error);
        TEST_EQUAL(max_abs_error < 1e-4f, true);
    }
END_SECTION

END_TEST