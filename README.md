<!--
  ~ Copyright 2022 NWChemEx-Project
  ~
  ~ Licensed under the Apache License, Version 2.0 (the "License");
  ~ you may not use this file except in compliance with the License.
  ~ You may obtain a copy of the License at
  ~
  ~ http://www.apache.org/licenses/LICENSE-2.0
  ~
  ~ Unless required by applicable law or agreed to in writing, software
  ~ distributed under the License is distributed on an "AS IS" BASIS,
  ~ WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
  ~ See the License for the specific language governing permissions and
  ~ limitations under the License.
-->

ChemCache
=========

[![Nightly Workflow](https://github.com/NWChemEx/ChemCache/actions/workflows/nightly.yaml/badge.svg)](https://github.com/NWChemEx/ChemCache/actions/workflows/nightly.yaml)

[Documentation](https://nwchemex.github.io/ChemCache)

This repo contains chemical reference data, *e.g.*, atomic basis sets, physical
constants, molecular geometries, *etc.*.

# Repo structure

ChemCache embeds its reference data in the library. At configure time,
`utils/data_management/pack_data.py` writes the data as C++ source in the build
directory. Basis sets come from the pinned `basis_set_exchange` Python package
(the list of shipped sets is `reference_data/basis_sets.txt`); molecules and
atomic density matrices come from the files in `reference_data`. Every basis
set is shipped by default. See the
[embedded data design](https://nwchemex.github.io/ChemCache/design/embedded_data.html)
for details.

# Installation

As with the majority of the NWChemEx stack, ChemCache uses CMake and the
[CMaize](https://github.com/CMakePP/CMaize) library for configuration and
building. This means that installation is usually achieved via a variation on:

```.sh
git clone https://github.com/NWChemEx/ChemCache
cd ChemCache
cmake -H. -Bbuild -D...
cmake --build build --target install
```
More detailed install instructions can be found
[here](https://nwchemex.github.io/ChemCache/installation.html).

# Contributing

- [Contributor Guidelines](https://github.com/NWChemEx/.github/blob/1a883d64519f62da7c8ba2b28aabda7c6f196b2c/.github/CONTRIBUTING.md)
- [Contributor License Agreement](https://github.com/NWChemEx/.github/blob/master/.github/CONTRIBUTING.md#contributor-license-agreement-cla)
- [Developer Documentation](https://nwchemex.github.io/ChemCache)
- [Code of Conduct](https://github.com/NWChemEx/.github/blob/master/.github/CODE_OF_CONDUCT.md)

# Acknowledgments

This research was supported by the Exascale Computing Project (17-SC-20-SC), a
collaborative effort of the U.S. Department of Energy Office of Science and the
National Nuclear Security Administration.
