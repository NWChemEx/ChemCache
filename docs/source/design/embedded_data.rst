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

######################
Embedded Data Strategy
######################

This page describes how ChemCache stores its reference data (basis sets,
molecules, and atomic density matrices) inside the ChemCache library, and how
that data becomes Chemist objects at runtime.

.. note::

   This is a design proposal. None of it is implemented yet. The current
   implementation is described on the parent page.

*****************
Executive Summary
*****************

- At configure time, a Python script writes the data as header-free C++ array
  literals: plain record structs and ``double`` arrays. These are written to
  the build directory and never committed.
- The generated files are compiled into the library like any other source.
  This works with every compiler, including MSVC.
- A small amount of hand-written C++ turns records into Chemist objects on
  request.

************
Motivation
************

:ref:`term_embedded_data` is reference data that is part of the ChemCache
shared library itself, rather than being read from files at runtime. When
NWChemEx was originally designed, the architects were afraid that needing
to parse files at runtime would be too slow. This fear was grounded on past
experience with developing NWChem. The decision was made to avoid file parsing
at all costs, even if it meant embedding reference data in the library.

While the original performance concerns seem to be unfounded on modern
supercomputers, embedding at least some of the reference data is still
desirable as it simplifies the build, deployment, provisioning, and use of
ChemCache.

Ultimately, the data itself is small. At the time of writing, there were 92
basis set files in ``reference_data/basis_sets`` (containing 322,533 numbers)
totally 2.6 MB of data when expressed as ``double`` objects. A header-free
``.cpp`` file that defines all of them as one ``extern "C"`` array compiles in
less than 1 second.

**************
Past Solutions
**************

ChemCache shipped with Python scripts that scraped the MolSSI Basis Set Exchange
(BSE) and stored the basis sets in the ``reference_data`` directory. Molecular
geometries, atomic density matrices, and other reference data was stored
similarly. Different scripts, then parsed the data and generated C++ source
code. The C++ code hard-coded the reference data in a manner that initialized
Chemist objects at runtime. This approach made compilation slow so by default,
ChemCache only shipped with a subset of the reference data. Users had to either
run the Python scripts themselves or use a special branch of the repository to
get the full set of reference data. This approach was error-prone and difficult
to maintain.

An important design goal of ChemCache is how it integrates with the rest of the
NWChemEx ecosystem. Previously, we had opted for each basis set to be its own
module. This is a lot of modules to maintain and register. Past versions of
PluginPlay made it easier to swap modules in and out than to work with module-
specific inputs. The addition of the call-graph feature negates this point and
a single generic module is now just as easy for user to work with.

*****************
Statement of Need
*****************

Embedded data is needed to simplify the build, deployment, provisioning, and use
of ChemCache. Additionally, embedded data avoids runtime file parsing, which may
be an issue on some platforms.

**************
Considerations
**************

.. _ed_build_time:

Build time
   Adding reference data must not noticeably increase build time.

.. _ed_ship_everything:

Ship everything
   All reference data should be included by default. Multiple configurations
   (e.g., the previous ``generated_data`` branch) are confusing and error-prone.

.. _ed_portable:

Portable
   Conceptually, ChemCache should be able to build on a wide variety of
   platforms (Linux, macOS, and Windows; x86_64 and arm64; GCC, Clang, and
   MSVC). This rules out platform-specific pre-compiled objects and assembler-
   or linker-specific embedding tricks.

.. _ed_reproducible:

Reproducible data
   The numbers in a build must be traceable to a specific, versioned source.

.. _ed_object_oriented_api:

Object-oriented API
   In the NWChemEx ecosystem, the data is used to populate Chemist objects.
   There should be a mechanism for users of ChemCache to get Chemist objects
   back from ChemCache without having to assemble the objects themselves.

.. _ed_role:

Basis set role
   At present, orbital basis sets and fitting basis sets satisfy the same
   property types. It should be hard to use an RI fitting basis where an
   orbital basis is expected, and the reverse.

.. _ed_compatible:

Backward-compatible module keys
   Much of our ecosystem is built on the assumption that there was one module
   per basis set. We will deprecate that assumption, but will not break it yet.
   We need to register an STO-3G module in addition to the generic module.
   Since ChemCache only shipped with STO-3G, upstream repos should never have
   assumed that any other basis set was available.

****************
Existing Options
****************

Ways to get data into a library without generating C++ that builds objects:

Array literals in header-free C++
   The generator writes ``const double data[] = {...};`` with no includes.
   This works with every compiler and compiles quickly, but the arrays are
   still generated C++ source. The bigger problem is that this is a fairly
   significant amount of text that developers have to wade through. That
   problem goes away if the files are generated at configure time into the
   build directory and never committed.

``#embed``
   C23 and C++26. Clang 19+ accepts it in C++ as an extension, and GCC 15
   supports it. Relying on (at present) bleeding-edge compilers will make our
   stack significantly harder to use.

``ld -r -b binary``
   Turns any file into an object file. Only GNU ld on ELF supports this, so
   it does not work on macOS.

``.incbin``
   An assembler directive that copies a file's bytes into a section. GNU as
   and Clang's integrated assembler support it on both ELF and Mach-O. MSVC's
   assembler does not, which violates :ref:`ed_portable`.

Pre-compiled objects per platform
   Ship ``.o`` files for each OS and architecture. Data-only objects have no
   C++ ABI issues, but this needs 4–6 artifacts plus download machinery to
   save a compile step that header-free array literals already make cheap.

Memory-map a file at runtime
   No parsing, but the data is not part of the library, so the file must be
   provisioned and located at runtime.

********
Strategy
********

The current design uses header-free array literals, generated at configure time,
for embedding, and the ``basis_set_exchange`` package as the basis set source.
Data for molecules and atomic density matrices is still committed to the
repository.

Overview
========

.. code-block:: text

   basis_set_exchange (pinned)   reference_data/molecules/*.xyz
   + basis_sets.txt              reference_data/atomic_densities/*.dat
            \                      /
             v                    v
          pack_data.py  (configure time, Python)
             |
             v
   bases_data.cpp  molecules_data.cpp  densities_data.cpp  (build directory)
             |
             v
   compiled into libchemcache (includes only records.hpp)
             |
             v
   lookup functions (binary search over sorted name and Z arrays)
             |
             v
   converters --> chemist::AtomicBasisSet / Molecule / density tensor
             |
             v
   generic modules (one class per basis role, "basis name" input)

Data Sources
============

Basis sets
   Previously we scraped the MolSSI Basis Set Exchange (BSE) for basis set data,
   but this is unnecessary. The BSE ships its whole library as the
   ``basis_set_exchange`` Python package. The package has an offline API
   (``get_basis(name)``) that returns the BSE JSON schema. That JSON records
   each basis set's ``role`` (``orbital``, ``rifit``, ``jkfit``,
   ``optri``, ...), whether each shell is pure or Cartesian, and any ECPs.
   Pinning to an exact version (``basis_set_exchange==0.12`` at the time of
   writing) satisfies the :ref:`ed_reproducible` requirement. A committed text
   file, ``reference_data/basis_sets.txt``, lists the basis sets to ship, one
   BSE name per line. Its initial contents are the current list: the 92 sets in
   ``reference_data/basis_sets`` plus ``sto-3g`` and ``mini``, minus the 16
   ``*-pp`` sets (see `ECPs`_). That leaves 78 sets. In BSE 0.12, all 94
   current names exist, and their roles are 50 non-ECP orbital, 18 ``rifit``,
   3 ``jkfit``, and 7 ``optri``.

Molecules
   The committed ``reference_data/molecules/*.xyz`` files, unchanged.

Atomic densities
   The committed ``reference_data/atomic_densities/*.dat`` files,
   unchanged. Each file is named after the basis set its matrices are
   expressed in.

The ``basis_set_exchange`` package is a hard build requirement. It goes in
``pyproject.toml``'s ``[build-system].requires`` and in ``requirements.txt``.

Configure-Time Packing
======================

A single script, ``utils/data_management/pack_data.py``, is responsible for
producing the ``.cpp`` files. It has one sub-command per data kind and writes
``<build>/chemcache_data/{bases,molecules,densities}_data.cpp``. The packing
script is responsible for generating files in a way that makes them as easy to
parse/compile as possible. CMake runs it with ``execute_process`` at configure
time. The input files and the script
itself are added to ``CMAKE_CONFIGURE_DEPENDS``, so editing them triggers a
re-configure. The generated files are never committed.

The packer does all parsing, validation, and normalization, so the C++ side
only ever sees finished records:

Basis sets
   For each name in ``basis_sets.txt``, call ``bse.get_basis(name)``.
   Then:

   - Reject the set if its role is not one of ``orbital``, ``rifit``,
     ``jkfit``, or ``optri``, or if it has ECPs.
   - Split general contractions into segmented shells and drop primitives
     whose coefficient is zero.
   - An SP shell (``angular_momentum: [0, 1]``) becomes one shell per angular
     momentum.
   - A shell whose BSE ``function_type`` is ``gto_cartesian`` is Cartesian;
     every other shell is pure.
   - Numbers are converted with Python's correctly rounded ``float()`` on
     BSE's strings and written as ``repr(float)``. That is the shortest
     decimal that parses back to exactly the same ``double``, so the C++
     compiler reproduces Python's value bit for bit.

Molecules
   Parse each ``.xyz`` and convert Ångström to bohr with the factor
   (1.8897161646320724). Store Z and the coordinates.

Atomic densities
   Parse each ``.dat``. For every element, check that the matrix is square
   and that its dimension equals the number of AOs that element has in the
   basis set of the same name. Mismatches are errors. See the open questions
   for current data that fails this check.

Data Layout
===========

The data is stored as flat arrays of small record structs, which refer to each
other by index, plus ``double`` arrays for the numbers. The structs live in a
hand-written header, ``cxx/src/chemcache/data/records.hpp``, whose only
include is ``<cstddef>``/``<cstdint>``. That header is the only thing the
generated files include, which keeps them fast to compile.

.. code-block:: c++

   namespace chemcache::data {

   // One entry per basis set, molecule, or density set. Each name array is
   // sorted by name (byte-wise), so looking up a name is a binary search.
   struct NameRecord {
       const char*   name;   // NUL-terminated string literal
       std::uint32_t first;  // index of the first child record
       std::uint32_t count;  // number of child records
   };

   }

Every generated file defines its arrays at namespace scope with ``extern
const``, plus a matching ``extern const std::size_t`` count for each array.
``extern`` is required because a namespace-scope ``const`` otherwise has
internal linkage. ``records.hpp`` declares the same arrays, so the
hand-written code can use them.

Bases (``bases_data.cpp``)
--------------------------

.. code-block:: c++

   enum class Role : std::uint8_t { orbital, rifit, jkfit, optri };

   struct AtomRecord {
       std::uint16_t Z;
       std::uint16_t n_shells;
       std::uint32_t first_shell;  // index into basis_shells
   };

   struct ShellRecord {
       std::uint8_t  l;
       std::uint8_t  pure;         // 1 = pure, 0 = Cartesian
       std::uint16_t n_prims;
       std::uint32_t prim_off;     // index into basis_prims
   };

   extern const NameRecord  basis_names[];   // children: basis_atoms
   extern const Role        basis_roles[];   // parallel to basis_names
   extern const AtomRecord  basis_atoms[];   // sorted by Z within a set
   extern const ShellRecord basis_shells[];
   extern const double      basis_prims[];

A shell's exponents are ``basis_prims[prim_off, prim_off + n_prims)``,
followed immediately by its coefficients
``basis_prims[prim_off + n_prims, prim_off + 2 * n_prims)``. A basis set's
atoms are sorted by Z, so finding an element is also a binary search.


Molecules (``molecules_data.cpp``)
----------------------------------

.. code-block:: c++

   struct MoleculeAtomRecord {
       double        x, y, z;  // bohr
       std::uint32_t Z;
   };

   extern const NameRecord         molecule_names[];  // children: atoms
   extern const MoleculeAtomRecord molecule_atoms[];  // in file order

Densities (``densities_data.cpp``)
----------------------------------

.. code-block:: c++

   struct DensityAtomRecord {
       std::uint16_t Z;
       std::uint32_t n_ao;
       std::uint64_t data_off;  // index into density_values
   };

   extern const NameRecord        density_names[];  // basis set names
   extern const DensityAtomRecord density_atoms[];  // sorted by Z
   extern const double            density_values[];

An element's matrix is ``n_ao * n_ao`` doubles in row-major order, starting at
``data_off``.

Compiling the Data
==================

CMake adds the three generated files to the ``chemcache`` target with
``target_sources``. They are ordinary C++ files that include nothing but
``records.hpp``, so no assembler, linker flags, or platform-specific code is
needed, and every compiler, MSVC included, handles them the same way. The
data ends up in the library's read-only data section, inside
``libchemcache``, so Python wheels need no extra files.

Because the data is ordinary typed C++, there is no binary format to
validate: no magic number, byte order, alignment, or ``reinterpret_cast``.
The compiler checks the record types when it compiles the generated files.

C++ Access Layer
================

New, hand-written code in ``cxx/src/chemcache/data/``:

``records.hpp``
   The record structs and the ``extern`` declarations of every generated
   array and count. No heavy includes.

``lookup.hpp`` / ``lookup.cpp``
   ``find_basis(std::string_view)``, ``find_molecule(std::string_view)``,
   and ``find_density(std::string_view)`` use ``std::lower_bound`` over the
   sorted name arrays and return ``const NameRecord*`` (``nullptr`` if the
   name is absent). ``find_atom(const NameRecord&, Z)`` does the same over a
   set's Z-sorted children. ``basis_role(const NameRecord&)`` returns
   ``basis_roles[&record - basis_names]``. ``basis_names()`` and similar
   functions give registration a range over each name array.

``converters.hpp`` / ``converters.cpp``
   - ``make_atomic_basis_set(name, Z) -> simde::type::atomic_basis_set``.
     It builds each shell with Chemist's iterator constructor
     (``shell_t(pure, l, c, c + n, e, e + n, r0)``), passing pointers into
     ``basis_prims`` as iterators, so no intermediate vectors are created.
   - ``make_molecule(name, atom_module) -> simde::type::molecule``. It gets each
     atom from the ``"Atoms"`` submodule, as today, and sets its
     coordinates.
   - ``make_atomic_density(name, Z) -> simde::type::tensor``. It copies the
     n_ao x n_ao block into a ``tensorwrapper::buffer::Contiguous``.

Only the requested basis set and element is ever turned into Chemist objects,
so nothing is converted at startup.

Modules
=======

Basis set modules
-----------------

Each of the four roles gets its own module types, generated from two class
templates:

``AtomicBasisModule<Role R>``
   - Satisfies ``simde::AtomicBasisSetFromZ``.
   - Adds a module-specific input ``"basis name"`` (``std::string``).
   - Run: look up the name. Throw if it is absent, or if its role is not
     ``R``. The role-mismatch message names the module that serves that role,
     e.g., ``"cc-pvdz-rifit" is an RI fitting basis set; use "RI Fitting
     Atomic Basis"``. Then call ``make_atomic_basis_set``. Throw
     ``std::out_of_range`` if the element is missing.

``MolecularBasisModule<Role R>``
   - Satisfies ``simde::MolecularBasisSet``.
   - Has an ``"Atomic Basis"`` submodule (``AtomicBasisSetFromZ``), as today's
     ``molecular_basis`` does, so another atomic-basis provider can still be
     swapped in.
   - Run: Loop over the atoms in the molecule. For each atom, call the
     ``"Atomic Basis"`` submodule on the atom's Z. Rely on the submodule to
     throw if the element is missing or if the basis set is the wrong role.
     Assemble the atomic bases into a ``simde::type::molecular_basis_set`` and
     return it.

The role check is the only difference between roles. Every role uses the
existing SimDE property types, and SimDE does not change.

Atomic density modules
----------------------

``AtomicDensityModule``
   - Satisfies ``simde::AtomicDensityMatrixFromZ``.
   - Adds a ``"basis name"`` input.
   - Keeps today's ``"UQ Initializer"`` submodule and ``make_uncertain``
     step.

``SADDensityDriver``
   - Today's ``sad_density``, as a driver module, with a ``"basis name"`` input.
   - ``"basis name"`` is wired to the ``"basis name"`` inputs of the
     ``"Atomic Density"`` and ``"Atomic Basis"`` submodules.

Molecules module
----------------

``"NWX Molecules"`` keeps its interface. ``MoleculeFromString`` already takes
the name as its input, so there is no module-specific input. Only the data
source changes: the ``if(name == ...)`` chain in ``molecules.cpp`` is
replaced by ``find_molecule``.

Registration
------------

``load_modules`` iterates over each name array, so no registration code is
generated. Every class is registered twice: once generically,
where the caller sets ``"basis name"``, and once per name, with
``"basis name"`` pre-bound through ``ModuleManager::change_input``. The role is
known only at runtime, so a ``switch`` on ``Role`` picks the template
instantiation.

.. list-table::
   :header-rows: 1
   :widths: 30 35 35

   * - Class
     - Generic key
     - Per-name key (``"basis name"`` bound)
   * - ``MolecularBasisModule<orbital>``
     - ``"Orbital Basis"``
     - ``"<name>"`` (e.g., ``"cc-pvdz"``)
   * - ``AtomicBasisModule<orbital>``
     - ``"Orbital Atomic Basis"``
     - ``"<name> atomic basis"``
   * - ``MolecularBasisModule<rifit>``
     - ``"RI Fitting Basis"``
     - ``"<name>"`` (e.g., ``"cc-pvdz-rifit"``)
   * - ``AtomicBasisModule<rifit>``
     - ``"RI Fitting Atomic Basis"``
     - ``"<name> atomic basis"``
   * - ``MolecularBasisModule<jkfit>``
     - ``"JK Fitting Basis"``
     - ``"<name>"``
   * - ``AtomicBasisModule<jkfit>``
     - ``"JK Fitting Atomic Basis"``
     - ``"<name> atomic basis"``
   * - ``MolecularBasisModule<optri>``
     - ``"OptRI Basis"``
     - ``"<name>"``
   * - ``AtomicBasisModule<optri>``
     - ``"OptRI Atomic Basis"``
     - ``"<name> atomic basis"``
   * - ``AtomicDensityModule``
     - ``"Atomic Density Matrix"``
     - ``"<name> atomic density matrix"``
   * - ``SADDensityDriver``
     - ``"SAD Density"``
     - ``"<name> SAD density"``

Default submodules keep today's wiring:

- ``"<name>"`` uses ``"<name> atomic basis"``.
- ``"<name> SAD density"`` uses ``"<name> atomic basis"`` and ``"<name> atomic
  density matrix"``.
- The generic molecular and SAD modules use the generic atomic modules of
  the same role.

Python
======

All modules are reached through the ``ModuleManager``, so the Python
bindings do not change.

What Goes Away
==============

- The generated sources: ``cxx/src/chemcache/bases/sto_dash_3g/``,
  ``cxx/src/chemcache/density/sto_dash_3g/``, the generated body of
  ``molecules/molecules.cpp``, and the generated ``bases.hpp`` and
  ``density.hpp``. The module registration headers become hand-written.
- ``generate_basis.py``, ``generate_densities.py``,
  ``generate_molecules.py``, and ``scrape_bse.py``, which are replaced by
  ``pack_data.py``.
- ``reference_data/basis_sets/**/*.nw``, which is replaced by
  ``basis_sets.txt`` plus the pinned package.
- The ``generated_data`` branch, and the parts of ``design.rst`` that
  describe it.

**********************
Further Considerations
**********************

ECPs
====

BSE marks 16 of the current basis sets (``seg-cc-*-pp`` and
``aug-seg-cc-*-pp``) as having ECPs. Chemist has no ECP type, and today's
generator silently drops the ECP blocks, so those sets ship without ECPs.
This design does not ship them at all until Chemist can represent ECPs. When
it can, ECP record arrays are added to ``records.hpp`` and the generated
bases file.

Out of Scope
============

- Atomic data (``atoms_isotope.cpp``, ``atoms_average.cpp``). It is generated
  the same way today and could follow this pattern later.
- BSE roles other than the four above (e.g., ``admmfit``, ``dftxfit``,
  ``guess``).
- User-supplied basis sets. A later design could read records with the same
  layout from a file at runtime.
