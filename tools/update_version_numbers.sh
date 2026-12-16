#!/usr/bin/env bash

################################################################################
set -eu
set -o pipefail

################################################################################
usage() {
  cat <<EOF
Usage: $(basename "$0") [options] major minor patch

  -h      This message

Update the OpenMS version number.

EOF
}

################################################################################
while getopts "h" o; do
  case "${o}" in
  h)
    usage
    exit
    ;;

  *)
    exit 1
    ;;
  esac
done

shift $((OPTIND - 1))

if [ $# -ne 3 ]; then
  echo >&2 "ERROR: please provide three numbers (use --help for more info)"
  exit 1
fi

################################################################################
package_version_major=$1
package_version_minor=$2
package_version_patch=$3
package_version="$1.$2.$3"

echo "Setting version $package_version"

# Never move the tree backwards. update_version_numbers.yml runs this script on develop for every
# release tag, and for a tag of an older release line (e.g. a patch of X.(Y-1) after X.Y is out)
# it computes a version develop is already past. A tag push runs the workflow file of the tagged
# commit, so only this script, which the workflow takes from develop, can stop that for every line.
current_version=$(sed -nE 's/^set\(OPENMS_PACKAGE_VERSION_(MAJOR|MINOR|PATCH) "([0-9]+)"\)$/\2/p' CMakeLists.txt | paste -sd. -)
if [[ -n "$current_version" && "$(printf '%s\n' "$current_version" "$package_version" | sort -V | tail -n 1)" != "$package_version" ]]; then
  echo "This tree is at $current_version, past $package_version. Not moving it backwards."
  exit 0
fi

################################################################################
# update main cmakelist
sed -i -e "s#.*set(OPENMS_PACKAGE_VERSION_MAJOR.*#set(OPENMS_PACKAGE_VERSION_MAJOR \"$package_version_major\")#" CMakeLists.txt
sed -i -e "s#.*set(OPENMS_PACKAGE_VERSION_MINOR.*#set(OPENMS_PACKAGE_VERSION_MINOR \"$package_version_minor\")#" CMakeLists.txt
sed -i -e "s#.*set(OPENMS_PACKAGE_VERSION_PATCH.*#set(OPENMS_PACKAGE_VERSION_PATCH \"$package_version_patch\")#" CMakeLists.txt

# update version info test
sed -i -e "s#detail.version_major =.*#detail.version_major = $package_version_major;#" ./src/tests/class_tests/openms/source/VersionInfo_test.cpp
sed -i -e "s#detail.version_minor =.*#detail.version_minor = $package_version_minor;#" ./src/tests/class_tests/openms/source/VersionInfo_test.cpp
sed -i -e "s#detail.version_patch =.*#detail.version_patch = $package_version_patch;#" ./src/tests/class_tests/openms/source/VersionInfo_test.cpp

# update vcpkg.json
sed -i -e "s/\"version-string\": \".*\"/\"version-string\": \"$package_version\"/" vcpkg.json

# update test write ini out:
sed -i -e "s#<ITEM name=\"version\" value=\".*\" type=\"string\"#<ITEM name=\"version\" value=\"$package_version\" type=\"string\"#g" ./src/tests/topp/WRITE_INI_OUT.ini
# update INIUpdater version
sed -i -e "s#<ITEM name=\"version\" value=\".*\" type=\"string\"#<ITEM name=\"version\" value=\"$package_version\" type=\"string\"#g" ./src/tests/topp/INIUpdater_1_noupdate.toppas

# update INIs in tests topp:
find ./src/tests/topp/ \
  -type f \
  -name '*.ini' \
  -exec grep -q "<ITEM name=\"version\" value=\".*\" type=\"string\"" {} \; \
  -exec sed -i -e "s#<ITEM name=\"version\" value=\".*\" type=\"string\"#<ITEM name=\"version\" value=\"$package_version\" type=\"string\"#g" {} \;

# update the Sphinx documentation (OpenMS and pyOpenMS on readthedocs)
sed -i -E -e "s#^version = '[^']*'#version = '$package_version'#" \
  -e "s#^release = '[^']*'#release = '$package_version'#" doc/openms/docs/conf.py
sed -i -E -e "s#^version = \"[^\"]*\"#version = \"$package_version\"#" doc/pyopenms/docs/source/conf.py
# the nightly entry of the pyOpenMS version switcher: the readthedocs build of develop
# reports <version>dev (doc/pyopenms/docs/source/conf.py), and the switcher marks the entry
# whose version matches. Every published version reads this file from develop.
sed -i -E -e "/\"name\": \"nightly\"/,/}/ s#\"version\": \"[^\"]*\"#\"version\": \"${package_version}dev\"#" \
  doc/pyopenms/docs/source/_static/switcher.json

# update the pyOpenMS package metadata (wheel builds overwrite it, but it should not lag behind)
sed -i -E -e "s#^version = \"[^\"]*\"#version = \"$package_version\"#" src/pyOpenMS/pyproject.toml

# update the stub OpenMS of the package-layer tests
sed -i -E -e "s#^set\(OPENMS_PACKAGE_VERSION [^)]*\)#set(OPENMS_PACKAGE_VERSION $package_version)#" \
  src/tests/package_layers/CMakeLists.txt

# Update Changelog
#
# A version that already has a section keeps it: the tag of a patch release starts
# update_version_numbers.yml, which runs this script on develop for a version develop may
# already have, and a second heading would make the release notes of that version empty.
if grep -qE "^-{4} +OpenMS ${package_version//./\\.} " CHANGELOG; then
  echo "CHANGELOG already has a section for $package_version; not adding another."
  echo "done."
  exit 0
fi

# Create a banner with line endings that sed wants (add a backslash
# in front of each newline except the last.
section_header=$(
  sed -Ee '$!s/$/\\/' <<<"
------------------------------------------------------------------------------------------
----                                OpenMS ${package_version}     (under development)              ----
------------------------------------------------------------------------------------------

 " # NOTE: this line should start with a single blank space!
)

# Get the line number of the first line starting with more than 10 "-"
line_num=$(
  grep \
    --extended-regexp \
    --line-number \
    --max-count=1 "^-{10,}" CHANGELOG |
    cut -d: -f1
)

sed -i \
  -e "${line_num}i $section_header" \
  CHANGELOG

################################################################################
echo "done."
