/*
 * Copyright 2026 NWChemEx-Project
 *
 * Licensed under the Apache License, Version 2.0 (the "License");
 * you may not use this file except in compliance with the License.
 * You may obtain a copy of the License at
 *
 * http://www.apache.org/licenses/LICENSE-2.0
 *
 * Unless required by applicable law or agreed to in writing, software
 * distributed under the License is distributed on an "AS IS" BASIS,
 * WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
 * See the License for the specific language governing permissions and
 * limitations under the License.
 */

#pragma once
#include <cstddef>
#include <cstdint>

/** @file records.hpp
 *  @brief The records of ChemCache's embedded data.
 *
 *  The arrays declared here are defined in source files that
 *  utils/data_management/pack_data.py generates at configure time. Those
 *  files include only this header, so it must not include anything heavier
 *  than <cstddef> and <cstdint>. Records refer to each other by index.
 */

namespace chemcache::data {

/** @brief One basis set, molecule, or set of atomic density matrices.
 *
 *  Each array of NameRecord objects is sorted byte-wise by name.
 */
struct NameRecord {
    /// The name, a NUL-terminated string literal
    const char* name;

    /// The index of the first child record (atom, element, ...)
    std::uint32_t first;

    /// The number of child records
    std::uint32_t count;
};

/// What a basis set is for, from the Basis Set Exchange's "role"
enum class Role : std::uint8_t { orbital, rifit, jkfit, optri };

/// The shells of one element in a basis set
struct AtomRecord {
    /// The atomic number
    std::uint16_t Z;

    /// The number of shells
    std::uint16_t n_shells;

    /// The index of the first shell in basis_shells
    std::uint32_t first_shell;
};

/** @brief One segmented shell.
 *
 *  The exponents are basis_prims[prim_off, prim_off + n_prims) and the
 *  coefficients follow immediately, at basis_prims[prim_off + n_prims,
 *  prim_off + 2 * n_prims).
 */
struct ShellRecord {
    /// The total angular momentum
    std::uint8_t l;

    /// 1 if the shell is pure (spherical), 0 if it is Cartesian
    std::uint8_t pure;

    /// The number of primitives
    std::uint16_t n_prims;

    /// The index of the first exponent in basis_prims
    std::uint32_t prim_off;
};

/// One atom of a molecule
struct MoleculeAtomRecord {
    /// The Cartesian coordinates, in bohr
    double x, y, z;

    /// The atomic number
    std::uint32_t Z;
};

/** @brief The atomic density matrix of one element.
 *
 *  The matrix is density_values[data_off, data_off + n_ao * n_ao), in
 *  row-major order.
 */
struct DensityAtomRecord {
    /// The atomic number
    std::uint16_t Z;

    /// The number of AOs, i.e., rows and columns, of the matrix
    std::uint32_t n_ao;

    /// The index of the first value in density_values
    std::uint64_t data_off;
};

// Basis sets. basis_roles[i] is the role of basis_names[i]. The atoms of a
// basis set are sorted by Z.
extern const NameRecord basis_names[];
extern const std::size_t n_basis_names;
extern const Role basis_roles[];
extern const std::size_t n_basis_roles;
extern const AtomRecord basis_atoms[];
extern const std::size_t n_basis_atoms;
extern const ShellRecord basis_shells[];
extern const std::size_t n_basis_shells;
extern const double basis_prims[];
extern const std::size_t n_basis_prims;

// Molecules. The atoms of a molecule are in the order of its file.
extern const NameRecord molecule_names[];
extern const std::size_t n_molecule_names;
extern const MoleculeAtomRecord molecule_atoms[];
extern const std::size_t n_molecule_atoms;

// Atomic density matrices, named after their basis set. The elements of a
// set are sorted by Z.
extern const NameRecord density_names[];
extern const std::size_t n_density_names;
extern const DensityAtomRecord density_atoms[];
extern const std::size_t n_density_atoms;
extern const double density_values[];
extern const std::size_t n_density_values;

} // namespace chemcache::data
