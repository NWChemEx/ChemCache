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

Data Management
===============

`pack_data.py` turns ChemCache's reference data into C++ source. CMake runs it
at configure time, so there is normally no need to run it by hand. To look at
the generated source, run it from the repository root (it needs the pinned
`basis_set_exchange` package, see `requirements.txt` at the repo root):

```
python3 utils/data_management/pack_data.py bases \
    reference_data/basis_sets.txt bases_data.cpp
python3 utils/data_management/pack_data.py molecules \
    reference_data/molecules molecules_data.cpp
python3 utils/data_management/pack_data.py densities \
    reference_data/atomic_densities reference_data/basis_sets.txt \
    densities_data.cpp
```

To ship another basis set, add its Basis Set Exchange name to
`reference_data/basis_sets.txt`. The atomic data (masses, isotopes, ...) is
still generated with `generate_atomicinfo.py` and committed.
