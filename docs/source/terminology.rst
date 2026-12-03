.. Copyright 2026 NWChemEx-Project
..
.. Licensed under the Apache License, Version 2.0 (the "License");
.. you may not use this file except in compliance with the License.
.. You may obtain a copy of the License at
..
.. http://www.apache.org/licenses/LICENSE-2.0
..
.. Unless required by applicable law or agreed to in writing, software
.. distributed under the License is distributed on an "AS IS" BASIS,
.. WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
.. See the License for the specific language governing permissions and
.. limitations under the License.

.. _chemcache_terminology:

#####################
ChemCache Terminology
#####################

This page defines terms and concepts used throughout the ChemCache library and
the documentation. Terms are listed alphabetically.

.. _term_embedded_data:

*************
embedded data
*************

Reference data (*e.g.*, basis sets, molecules, or atomic density matrices)
that is stored inside the ChemCache library itself, rather than being read from
files at runtime. Because the data is part of the compiled library, using it
does not require locating, opening, or parsing any files. The data is still
converted into Chemist objects (*e.g.*, ``chemist::AtomicBasisSet``) when it
is requested.
