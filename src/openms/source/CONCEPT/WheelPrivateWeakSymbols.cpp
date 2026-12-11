// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Julianus Pfeuffer $
// --------------------------------------------------------------------------

// An ELF version script hides definitions, not undefined weak references.
// Mark these optional references hidden so the linker resolves them to null
// when absent instead of letting the loader search other libraries. The dummy
// relocations make the assembler emit the symbols even without definitions.
#define OPENMS_LOCAL_WEAK_REFERENCE(symbol) \
  __asm__(".pushsection .openms_hidden_weak,\"\"\n" \
          ".weak " #symbol "\n" \
          ".hidden " #symbol "\n" \
          ".quad " #symbol "\n" \
          ".popsection\n")

// aws-c-cal probes these OpenSSL 1.0.2 entry points. The wheel links OpenSSL 3.
OPENMS_LOCAL_WEAK_REFERENCE(EVP_MD_CTX_create);
OPENMS_LOCAL_WEAK_REFERENCE(EVP_MD_CTX_destroy);

// Zstd tracing is not used by the wheel.
OPENMS_LOCAL_WEAK_REFERENCE(ZSTD_trace_compress_begin);
OPENMS_LOCAL_WEAK_REFERENCE(ZSTD_trace_compress_end);
OPENMS_LOCAL_WEAK_REFERENCE(ZSTD_trace_decompress_begin);
OPENMS_LOCAL_WEAK_REFERENCE(ZSTD_trace_decompress_end);

#undef OPENMS_LOCAL_WEAK_REFERENCE
