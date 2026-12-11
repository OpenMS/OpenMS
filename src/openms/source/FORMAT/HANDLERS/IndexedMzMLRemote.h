// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Hannes Roest $
// --------------------------------------------------------------------------

#pragma once

#include <OpenMS/FORMAT/DATAACCESS/HTTPInputSource.h>
#include <OpenMS/FORMAT/DATAACCESS/S3InputSource.h>

namespace OpenMS::Internal::IndexedMzMLRemote
{
  inline bool isRemote(const std::string& filename)
  {
    return S3InputSource::isS3URI(filename) || HTTPInputSource::isURL(filename);
  }

  inline Int64 size(const std::string& filename)
  {
    return S3InputSource::isS3URI(filename) ? S3InputSource::objectSize(filename)
                                          : HTTPInputSource::objectSize(filename);
  }

  inline std::string readRange(const std::string& filename, Int64 offset, Int64 length)
  {
    return S3InputSource::isS3URI(filename) ? S3InputSource::readRange(filename, offset, length)
                                          : HTTPInputSource::readRange(filename, offset, length);
  }
}
