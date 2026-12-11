// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Anton Pervukhin <Anton.Pervukhin@CeBiTec.Uni-Bielefeld.DE> ?? $
// --------------------------------------------------------------------------
//

#include <sstream>

#include <OpenMS/CHEMISTRY/MASSDECOMPOSITION/IMS/IMSAlphabetTextParser.h>
#include <OpenMS/CONCEPT/Exception.h>

/**
  Parses the data from the stream @c is .
  While loading the following is ignored:
    - white space
    - lines containing only white space
    - lines starting with '#' (even after leading whitespace, but not after anything else)

  Every other line must start with an element name followed by its mass.

  @param[in] is The input stream to be parsed.
  @exception Exception::ParseError if a line does not contain a name and a mass
*/
void OpenMS::ims::IMSAlphabetTextParser::parse(std::istream & is)
{
  // first make sure the store is empty
  elements_.clear();
  std::string line;
  const std::string delimits(" \t\r\v\f"), comments("#"); // all whitespace, incl. \r of CRLF line endings
  while (std::getline(is, line))
  {
    std::string::size_type i = line.find_first_not_of(delimits);
    if (i == std::string::npos || comments.contains(line[i]))
    {
      continue;       // skip comment lines
    }
    std::istringstream input(line);
    std::string name;
    double mass;
    if (!(input >> name >> mass))
    {
      throw Exception::ParseError(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, line, "Expected an element name followed by its mass.");
    }
    elements_.insert(std::make_pair(name, mass));
  }
}
