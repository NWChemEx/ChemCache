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
#include "records.hpp"
#include <string_view>

/** @file lookup.hpp
 *  @brief Finds records in ChemCache's embedded data.
 *
 *  Lookups are binary searches over the sorted name and atomic number
 *  arrays. Functions returning a pointer return nullptr if there is no such
 *  record.
 */

namespace chemcache::data {

/// A range of NameRecord objects, usable in a range-based for loop
struct NameRange {
    /// The first record of the range
    const NameRecord* m_begin;

    /// Just past the last record of the range
    const NameRecord* m_end;

    /// The first record of the range
    const NameRecord* begin() const noexcept { return m_begin; }

    /// Just past the last record of the range
    const NameRecord* end() const noexcept { return m_end; }

    /// The number of records in the range
    std::size_t size() const noexcept { return m_end - m_begin; }
};

/// All basis sets
NameRange basis_sets() noexcept;

/// All molecules
NameRange molecules() noexcept;

/// All sets of atomic density matrices
NameRange density_sets() noexcept;

/// The basis set named @p name
const NameRecord* find_basis(std::string_view name) noexcept;

/// The molecule named @p name
const NameRecord* find_molecule(std::string_view name) noexcept;

/// The atomic density matrices in the basis set named @p name
const NameRecord* find_density(std::string_view name) noexcept;

/// The shells of element @p Z in @p basis, which must be in basis_sets()
const AtomRecord* find_basis_atom(const NameRecord& basis,
                                  std::size_t Z) noexcept;

/// The density matrix of element @p Z in @p set, from density_sets()
const DensityAtomRecord* find_density_atom(const NameRecord& set,
                                           std::size_t Z) noexcept;

/// The role of @p basis, which must be in basis_sets()
Role basis_role(const NameRecord& basis) noexcept;

/// The name of @p role used in module keys, e.g., "RI Fitting"
std::string_view role_name(Role role) noexcept;

} // namespace chemcache::data
