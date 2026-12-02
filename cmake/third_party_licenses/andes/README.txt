andes, a proteomics search engine (https://github.com/bigbio/andes). The native SCIEX .wiff/.wiff.scan
reader of OpenMS (SciexWiffFile, built with WITH_SCIEX_WIFF) is a C++ port of the SCIEX reader of andes
(crates/input/src/sciex/, contributed in bigbio/andes pull request 627), including its TOF centroider.

The Apache License 2.0 is in LICENSE.txt, next to this file. The port translates the Rust code to
C++ and adapts it to the OpenMS data structures and error handling; its source code is part of the
OpenMS source code (https://github.com/OpenMS/OpenMS), in src/openms/source/FORMAT/SciexWiffFile.cpp
and the files it uses.

The parts of the andes NOTICE file that apply to the port follow, verbatim (its header, and the
paragraph on the SCIEX reader; the other paragraphs are about parts of andes that OpenMS does not use):

--------------------------------------------------------------------------------
andes
Copyright 2026 The andes authors.

Licensed under the Apache License, Version 2.0 (the "License");
you may not use this file except in compliance with the License.
You may obtain a copy of the License at

    http://www.apache.org/licenses/LICENSE-2.0

[...]

The optional native SCIEX `.wiff`/`.wiff.scan` reader in `crates/input/src/sciex/`
uses binary container, index, and self-synchronizing block framing documented
by Sigilweaver's OpenSXRaw project (https://github.com/Sigilweaver/OpenSXRaw),
licensed under the Apache License, Version 2.0.
--------------------------------------------------------------------------------
