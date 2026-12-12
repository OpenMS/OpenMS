// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// -----------------------------------------
// $Maintainer: Lukas Zimmermann $
// $Authors: Lukas Zimmermann $
// --------------------------------------------------------------------------
#include <OpenMS/APPLICATIONS/TOPPExternalToolBase.h>
#include <fstream>
#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SystemSettings.h>

#include <filesystem>
#include <sstream>

using namespace OpenMS;
using namespace std;

//-------------------------------------------------------------
// Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_SpectraSTSearchAdapter SpectraSTSearchAdapter

@brief This util provides an interface to the 'SEARCH' mode of the SpectraST program.
       All non-advanced parameters of the executable of SpectraST were translated into
       parameters of this util.

SpectraST: Version: 5

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_SpectraSTSearchAdapter.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_SpectraSTSearchAdapter.html
*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class TOPPSpectraSTSearchAdapter :
  public TOPPExternalToolBase
{
 public:
  // Define parameter name
  static const std::string param_executable;
  static const std::string param_spectra_files;
  static const std::string param_library_file;
  static const std::string param_sequence_database_file;
  static const std::string param_sequence_database_type;
  static const std::string param_search_file;
  static const std::string param_params_file;
  static const std::string param_precursor_mz_tolerance;
  static const std::string param_use_isotopically_averaged_mass;
  static const std::string param_use_all_charge_states;
  static const std::string param_output_files;
  static const vector<std::string> param_output_file_formats;
  static const vector<std::string> param_input_file_formats;
  static const std::string param_user_mod_file;

  TOPPSpectraSTSearchAdapter() :
    TOPPExternalToolBase("SpectraSTSearchAdapter", "Interface to the SEARCH Mode of the SpectraST executable")
  {
  }

protected:

  // this function will be used to register the tool parameters
  // it gets automatically called on tool execution
  void registerOptionsAndFlags_() override
  {
      StringList empty;

      // Handle executable
      registerInputFile_(TOPPSpectraSTSearchAdapter::param_executable, "<path>", "spectrast", "Path to the SpectraST executable to use; may be empty if the executable is globally available.", true, false, ListUtils::create<std::string>("skipexists"));

      // register spectra input files
      registerInputFileList_(TOPPSpectraSTSearchAdapter::param_spectra_files, "<SearchFileName1> [ <SearchFileName2> ... <SearchFileNameN> ]", empty, "File names(s) of spectra to be searched.", true, false);
      setValidFormats_(TOPPSpectraSTSearchAdapter::param_spectra_files, ListUtils::create<std::string>(TOPPSpectraSTSearchAdapter::param_input_file_formats), false);

      // register Output files
      registerOutputFileList_(TOPPSpectraSTSearchAdapter::param_output_files, "<OutputFile1> [ <OutputFileName2> ... <OutputFileNameN> ]", empty, "Output files. Make sure to specify one output file for each input file", true, false);
      setValidFormats_(TOPPSpectraSTSearchAdapter::param_output_files, TOPPSpectraSTSearchAdapter::param_output_file_formats, false);

      // Require library file to be searched
      registerInputFile_(TOPPSpectraSTSearchAdapter::param_library_file, "<lib_file>.splib", "", "Specify library file.", true, false);
      setValidFormats_(TOPPSpectraSTSearchAdapter::param_library_file, ListUtils::create<std::string>("splib"), false);

      // Sequence database file
      registerInputFile_(TOPPSpectraSTSearchAdapter::param_sequence_database_file, "<sequencedb_file>.fasta", "", "The sequence database.", false, false);
      setValidFormats_(TOPPSpectraSTSearchAdapter::param_sequence_database_file, ListUtils::create<std::string>("fasta"), false);

      registerStringOption_(TOPPSpectraSTSearchAdapter::param_sequence_database_type, "<sequencedb_type>", "AA", "Specify type of sequence database", false, false);
      setValidStrings_(TOPPSpectraSTSearchAdapter::param_sequence_database_type, ListUtils::create<std::string>("DNA,AA"));

      // Search file
      registerInputFile_(TOPPSpectraSTSearchAdapter::param_search_file, "<search_file>", "", "Only search a subset of the query spectra in the search file", false, false);
      setValidFormats_(TOPPSpectraSTSearchAdapter::param_search_file, ListUtils::create<std::string>("txt, dat"), false);

      // params file
      registerInputFile_(TOPPSpectraSTSearchAdapter::param_params_file, "<params_file>", "", "Read search options from file. All options set in the file will be overridden by command-line options, if specified.", false, false);
      setValidFormats_(TOPPSpectraSTSearchAdapter::param_params_file, ListUtils::create<std::string>("params"), false);

      // Precursor m/z tolerance
      registerDoubleOption_(TOPPSpectraSTSearchAdapter::param_precursor_mz_tolerance, "<precursor_mz_tolerance>", 3, "m/z (in Th) tolerance within which candidate entries are compared to the query. Monoisotopic mass is assumed.", false, false);
      setMinFloat_(TOPPSpectraSTSearchAdapter::param_precursor_mz_tolerance, 0);

      //Whether to use isotope average instead of monoisotopic mass
      registerFlag_(TOPPSpectraSTSearchAdapter::param_use_isotopically_averaged_mass, "Use isotopically averaged mass instead of monoisotopic mass", true);

      // Whether to use all charge states
      registerFlag_(TOPPSpectraSTSearchAdapter::param_use_all_charge_states, "Search library spectra of all charge states, i.e., ignore specified charge state (if any) of the query spectrum", true);

      // User defined modifications file
      registerInputFile_(TOPPSpectraSTSearchAdapter::param_user_mod_file, "<user_mod_file>", "", "Specify name of user-defined modifications file. Default is \"spectrast.usermods\".", false, true);
  }

  // the main_ function is called after all parameters are read
  ExitCodes main_(int, const char **) override
  {
     // Assemble command line for SpectraST
     std::vector<std::string> arguments;

     // Executable
     std::string executable = getStringOption_(TOPPSpectraSTSearchAdapter::param_executable);
     if (executable.empty())
     {
         executable = "spectrast";
     }

     // Make Search Mode explicit
     arguments.push_back("-s");

     double precursor_mz_tolerance = getDoubleOption_(TOPPSpectraSTSearchAdapter::param_precursor_mz_tolerance);
     arguments.push_back("-sM" + StringUtils::toStr(precursor_mz_tolerance));

     // Set the parameter file if present
     std::string params_file = getStringOption_(TOPPSpectraSTSearchAdapter::param_params_file);
     if (! params_file.empty())
     {
         arguments.push_back("-sF" + params_file);
     }

     // Add library file argument, terminate if the corresponding spidx is not present
     std::string library_file = getStringOption_(TOPPSpectraSTSearchAdapter::param_library_file);
     std::string index_file = FileHandler::stripExtension(library_file).append(".spidx");
     if (! File::exists(index_file))
     {
         OPENMS_LOG_ERROR << "ERROR: Index file required by spectrast not found:\n" << index_file << endl;
         return INPUT_FILE_NOT_FOUND;
     }
     arguments.push_back("-sL" + library_file);

     // Add Sequence Database file if exists
     std::string sequence_database_file  = getStringOption_(TOPPSpectraSTSearchAdapter::param_sequence_database_file);
     if (! sequence_database_file.empty())
     {
         std::string sequence_database_type = getStringOption_(TOPPSpectraSTSearchAdapter::param_sequence_database_type);

         // Check empty or invalid sequence database type
         if (sequence_database_type.empty())
         {
            OPENMS_LOG_ERROR << "ERROR: Sequence database type invalid or not provided" << endl;
            return MISSING_PARAMETERS;
         }
         arguments.push_back("-sT" + sequence_database_type);
         arguments.push_back("-sD" + sequence_database_file);
     }

     // Set the number of threads in SpectraST
     Int threads = getIntOption_("threads");
     arguments.push_back(threads > 1 ? "-sP" + StringUtils::toStr(threads) : "-sP!");

     // Set the search file
     std::string search_file = getStringOption_(TOPPSpectraSTSearchAdapter::param_search_file);
     if (! search_file.empty())
     {
         arguments.push_back("-sS" + search_file);
     }

     // Flags
     arguments.push_back(getFlag_(TOPPSpectraSTSearchAdapter::param_use_isotopically_averaged_mass) ? "-sA" : "-sA!");
     arguments.push_back(getFlag_(TOPPSpectraSTSearchAdapter::param_use_all_charge_states) ? "-sz" : "-sz!");

     // User mod file
     std::string user_mod_file = getStringOption_(TOPPSpectraSTSearchAdapter::param_user_mod_file);
     if (! user_mod_file.empty())
     {
        arguments.push_back("-M" + user_mod_file);
     }

     // Input and output files, errors if lists are not equally long
     StringList spectra_files = getStringList_(TOPPSpectraSTSearchAdapter::param_spectra_files);
     StringList output_files = getStringList_(TOPPSpectraSTSearchAdapter::param_output_files);
     if (spectra_files.size() != output_files.size())
     {
        OPENMS_LOG_ERROR << "ERROR: Number of output files does not match number of input files." << endl;
        return ILLEGAL_PARAMETERS;
     }
     if (spectra_files.empty())
     {
         OPENMS_LOG_ERROR << "ERROR: At least one file containing spectra to be searched must be provided." << endl;
         return ILLEGAL_PARAMETERS;
     }
     std::string first_output_file = output_files[0];
     std::string outputFormat;
     // Determine the output format with the first file
     for (StringList::const_iterator it = TOPPSpectraSTSearchAdapter::param_output_file_formats.begin();
         it != TOPPSpectraSTSearchAdapter::param_output_file_formats.end(); ++it)
     {
          std::string format = *it;
          if (StringUtils::hasSuffix(first_output_file, format))
          {
              outputFormat = format;
          }
     }
     if (outputFormat.empty())
     {
         OPENMS_LOG_ERROR << "ERROR: Unrecognized output format from file: " << first_output_file << endl;
         return ILLEGAL_PARAMETERS;
     }
     // Output files must agree on format
     for (StringList::const_iterator it = output_files.begin(); it != output_files.end(); ++it)
     {
         std::string output_file = *it;
         if (! StringUtils::hasSuffix(output_file, outputFormat))
         {
             OPENMS_LOG_ERROR << "ERROR: Output filename does not agree in format: "
                       << output_file << " is not " << outputFormat << endl;
             return ILLEGAL_PARAMETERS;
         }
     }

     std::string temp_dir = SystemSettings::getTempDirectory();
     arguments.push_back("-sE" + outputFormat);
     arguments.push_back("-sO" + temp_dir);

     // Check whether input files agree in format
     std::string first_input_file = spectra_files[0];
     std::string inputFormat;

     // Determine the output format with the first file
     for (StringList::const_iterator it = TOPPSpectraSTSearchAdapter::param_input_file_formats.begin();
         it != TOPPSpectraSTSearchAdapter::param_input_file_formats.end(); ++it)
     {
          std::string format = *it;
          if (StringUtils::hasSuffix(first_input_file, format))
          {
              inputFormat = format;
          }
     }

     // Exit if the input file format is invalid
     if (inputFormat.empty())
     {
         OPENMS_LOG_ERROR << "ERROR: Unrecognized input format from file: " << first_input_file << endl;
         return ILLEGAL_PARAMETERS;
     }

     for (vector<std::string>::const_iterator it = spectra_files.begin(); it != spectra_files.end(); ++it)
     {
      std::string input_file = *it;
      if (! StringUtils::hasSuffix(input_file, inputFormat))
      {
        OPENMS_LOG_ERROR << "ERROR: Input filename does not agree in format: "
                       << input_file << " is not " << inputFormat << endl;
        return ILLEGAL_PARAMETERS;
      }
      arguments.push_back(input_file);
     }

     // Writing the final SpectraST command to the DEBUG LOG
     std::stringstream ss;
     ss << "COMMAND: " << executable;
     for (const auto& arg : arguments)
     {
         ss << " " << arg;
     }
     OPENMS_LOG_DEBUG << ss.str() << endl;

     // Run SpectraST
     TOPPBase::ExitCodes exit_code = runExternalProcess_(executable, arguments);
     if (exit_code != EXECUTION_OK)
     {
       return exit_code;
     }

     // Copy the output files to the specified location
     std::filesystem::path temp_dir_path = to_path(temp_dir);
     for (size_t i = 0; i < spectra_files.size(); i++)
     {
        std::string spectra_file = spectra_files[i];
        std::filesystem::path actual_path = temp_dir_path / to_path(static_cast<std::string>(File::stemName(spectra_file)) + "." + static_cast<std::string>(outputFormat));

        if (!std::filesystem::exists(actual_path))
        {
          OPENMS_LOG_ERROR << "Expected output file '" << from_path(actual_path) << "' was not created by SpectraST for input '" << spectra_file << "'." << std::endl;
          return INPUT_FILE_NOT_FOUND;
        }
        std::ifstream ifs(actual_path, std::ios::in | std::ios::binary);
        if (!ifs.is_open())
        {
          OPENMS_LOG_ERROR << "Could not open SpectraST output file '" << from_path(actual_path) << "' for reading." << std::endl;
          return INPUT_FILE_NOT_FOUND;
        }
        std::ofstream ofs(to_path(output_files[i]), std::ios::out | std::ios::binary);
        if (!ofs.is_open())
        {
          OPENMS_LOG_ERROR << "Could not open output file '" << output_files[i] << "' for writing." << std::endl;
          return CANNOT_WRITE_OUTPUT_FILE;
        }
        ofs << ifs.rdbuf();
     }

    // Exit the tool
    return EXECUTION_OK;
  }

};
// End of Tool definition

// Definition of static members
const std::string TOPPSpectraSTSearchAdapter::param_executable = "executable";
const std::string TOPPSpectraSTSearchAdapter::param_spectra_files = "spectra_files";
const std::string TOPPSpectraSTSearchAdapter::param_library_file = "library_file";
const std::string TOPPSpectraSTSearchAdapter::param_sequence_database_file = "sequence_database_file";
const std::string TOPPSpectraSTSearchAdapter::param_sequence_database_type = "sequence_database_type";
const std::string TOPPSpectraSTSearchAdapter::param_search_file = "search_file";
const std::string TOPPSpectraSTSearchAdapter::param_params_file = "params_file";
const std::string TOPPSpectraSTSearchAdapter::param_precursor_mz_tolerance = "precursor_mz_tolerance";
const std::string TOPPSpectraSTSearchAdapter::param_use_isotopically_averaged_mass = "use_isotopically_averaged_mass";
const std::string TOPPSpectraSTSearchAdapter::param_use_all_charge_states = "use_all_charge_states";
const std::string TOPPSpectraSTSearchAdapter::param_output_files = "output_files";
const std::string TOPPSpectraSTSearchAdapter::param_user_mod_file = "user_mod_file";
const StringList TOPPSpectraSTSearchAdapter::param_output_file_formats = ListUtils::create<std::string>("txt,tsv,xml,pepXML,html");
const StringList TOPPSpectraSTSearchAdapter::param_input_file_formats = ListUtils::create<std::string>("mzML,mzXML,mzData,mgf,dta,msp");

// the actual main function needed to create an executable
int main(int argc, const char ** argv)
{
  TOPPSpectraSTSearchAdapter tool;
  return tool.main(argc, argv);
}

///@endcond
