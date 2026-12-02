andes, a proteomics search engine (https://github.com/bigbio/andes). The native SCIEX .wiff/.wiff.scan
reader of OpenMS (SciexWiffFile, built with WITH_SCIEX_WIFF) is a C++ port of the SCIEX reader of andes
(crates/input/src/sciex/, contributed in bigbio/andes pull request 627), including its TOF centroider.
andes carries this notice:

  andes
  Copyright 2026 The andes authors.

  Licensed under the Apache License, Version 2.0 (the "License");
  you may not use this file except in compliance with the License.
  You may obtain a copy of the License at

      http://www.apache.org/licenses/LICENSE-2.0

  Unless required by applicable law or agreed to in writing, software
  distributed under the License is distributed on an "AS IS" BASIS,
  WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
  See the License for the specific language governing permissions and
  limitations under the License.

The andes reader, and therefore the port, uses the binary container, index and self-synchronizing
block framing of the .wiff/.wiff.scan files documented by Sigilweaver's OpenSXRaw project
(https://github.com/Sigilweaver/OpenSXRaw), licensed under the Apache License, Version 2.0.

The Apache License 2.0 is in LICENSE.txt, next to this file. The port translates the Rust code to
C++ and adapts it to the OpenMS data structures and error handling; its source code is part of the
OpenMS source code (https://github.com/OpenMS/OpenMS), in src/openms/source/FORMAT/SciexWiffFile.cpp
and the files it uses.
