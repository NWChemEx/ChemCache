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
#include <array>
#include <simde/types.hpp>
#include <utility>
#include <vector>

/** @file converters.hpp
 *  @brief Helpers used to turn ChemCache's embedded data into Chemist objects.
 */

namespace chemcache::data {

/** @brief The basis set @p basis for element @p Z, centered on the origin.
 *
 *  @param[in] basis A record from basis_sets().
 *  @param[in] Z The atomic number.
 *
 *  @return The atomic basis set, named after @p basis.
 *
 *  @throw std::out_of_range if @p basis has no basis functions for @p Z.
 *                           Strong throw guarantee.
 */
simde::type::atomic_basis_set make_atomic_basis_set(
  const NameRecord& basis, simde::type::atomic_number Z);

/// The atomic numbers, and the Cartesian coordinates in bohr, of the atoms
using molecule_data = std::pair<std::vector<simde::type::atomic_number>,
                                std::vector<std::array<double, 3>>>;

/** @brief The atoms of the molecule @p molecule.
 *
 *  Building the atoms themselves (masses, etc.) is left to the caller.
 *
 *  @param[in] molecule A record from molecules().
 *
 *  @return The atomic numbers and the coordinates of the atoms, in the order
 *          of the molecule's file.
 *
 *  @throw std::bad_alloc if there is a problem allocating the result. Strong
 *                        throw guarantee.
 */
molecule_data make_molecule(const NameRecord& molecule);

/** @brief The atomic density matrix of element @p Z in @p set.
 *
 *  @param[in] set A record from density_sets().
 *  @param[in] Z The atomic number.
 *
 *  @return The n_ao by n_ao density matrix, holding doubles.
 *
 *  @throw std::out_of_range if @p set has no density matrix for @p Z. Strong
 *                           throw guarantee.
 */
simde::type::tensor make_atomic_density(const NameRecord& set,
                                        simde::type::atomic_number Z);

} // namespace chemcache::data
