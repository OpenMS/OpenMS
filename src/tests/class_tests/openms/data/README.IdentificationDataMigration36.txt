Test data of IdentificationDataMigration_test: .oms test files converted by OpenMS 3.6.0, and
feature and consensus maps of OpenMS 3.6.0

The .oms files are those of OpenMS develop at commit f76c870e, which still has them:
src/tests/topp/IDMerger_6_input1.oms, JSONExporter_RNA.oms and
JSONExporter_protein.oms, and src/tests/class_tests/openms/data/MzTabMFile_input_1.oms
(sha256 3cfc9e34..., 8f8f2e78..., 9e70860f..., dc8ad5b7...). They were converted with
OpenMS 3.6.0, the Debian package of the GitHub release v3.6.0
(OpenMS-3.6.0-Debian-Linux-x86_64.deb, sha256 e6ef1556...55c8), unpacked with
"dpkg-deb -x" into a directory R, not installed. The files are unchanged outputs.

IdentificationDataMigration36_IDMerger_6_input1.idXML
IdentificationDataMigration36_JSONExporter_RNA.idXML
IdentificationDataMigration36_JSONExporter_protein.idXML
  IDFileConverter of 3.6, as the migration notes describe it:
    LD_LIBRARY_PATH=$R/usr/lib OPENMS_DATA_PATH=$R/usr/share/OpenMS \
      $R/usr/bin/IDFileConverter -in X.oms -out X.idXML
  A second run gave byte-identical files.

IdentificationDataMigration36_MzTabMFile_input_1.featureXML
  No tool of 3.6 reads feature maps from .oms (FileConverter lists the format as input,
  but fails with "type is not supported for loading experiments"). This program, built
  against the package's headers and libOpenMS.so (g++ -std=c++20 -O1 -fopenmp -DNDEBUG
  -I$R/usr/include -I$R/usr/include/OpenMS/thirdparty/evergreen, the Eigen headers and
  the vcpkg include directory of a current OpenMS build for the other third-party
  headers, -L$R/usr/lib -lOpenMS -lOpenSwathAlgo), does what the migration notes give
  for feature maps:

    #include <OpenMS/FORMAT/OMSFile.h>
    #include <OpenMS/FORMAT/FeatureXMLFile.h>
    #include <OpenMS/METADATA/ID/IdentificationDataConverter.h>
    #include <OpenMS/KERNEL/FeatureMap.h>
    int main(int argc, char** argv)
    {
      OpenMS::FeatureMap features;
      OpenMS::OMSFile().load(argv[1], features);
      OpenMS::IdentificationDataConverter::exportFeatureIDs(features);
      OpenMS::FeatureXMLFile().store(argv[2], features);
    }

  run as "oms2featurexml MzTabMFile_input_1.oms X.featureXML"; a second run gave a
  byte-identical file.

The native fixtures src/tests/topp/IDMerger_6_input1.idparquet and
MzTabMFile_input_1.featureparquet were converted from the same .oms files on another
route; the test compares them.

IdentificationDataMigration36_IDMapper_1_output.featureXML
IdentificationDataMigration36_AccurateMassSearch_2_output.featureXML
IdentificationDataMigration36_ProteinQuantifier_input.consensusXML
  Unchanged copies of src/tests/topp/<name without the prefix> at the tag v3.6.0. Their
  peptide identifications have hits but no score type, and the compounds of
  AccurateMassSearch have no meta values "molecule_type" and "label". Do not add them:
  the files stand for those that users have.
