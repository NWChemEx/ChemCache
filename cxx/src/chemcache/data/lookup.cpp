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

#include "lookup.hpp"
#include <algorithm>

namespace chemcache::data {
namespace {

const NameRecord* find_name(NameRange range, std::string_view name) {
    auto itr = std::lower_bound(range.begin(), range.end(), name,
                                [](const NameRecord& r, std::string_view n) {
                                    return std::string_view(r.name) < n;
                                });
    if(itr == range.end() || std::string_view(itr->name) != name)
        return nullptr;
    return itr;
}

template<typename RecordType>
const RecordType* find_z(const RecordType* records, const NameRecord& set,
                         std::size_t Z) {
    const auto* begin = records + set.first;
    const auto* end   = begin + set.count;
    auto itr =
      std::lower_bound(begin, end, Z, [](const RecordType& r, std::size_t z) {
          return r.Z < z;
      });
    if(itr == end || itr->Z != Z) return nullptr;
    return itr;
}

} // namespace

NameRange basis_sets() noexcept {
    return {basis_names, basis_names + n_basis_names};
}

NameRange molecules() noexcept {
    return {molecule_names, molecule_names + n_molecule_names};
}

NameRange density_sets() noexcept {
    return {density_names, density_names + n_density_names};
}

const NameRecord* find_basis(std::string_view name) noexcept {
    return find_name(basis_sets(), name);
}

const NameRecord* find_molecule(std::string_view name) noexcept {
    return find_name(molecules(), name);
}

const NameRecord* find_density(std::string_view name) noexcept {
    return find_name(density_sets(), name);
}

const AtomRecord* find_basis_atom(const NameRecord& basis,
                                  std::size_t Z) noexcept {
    return find_z(basis_atoms, basis, Z);
}

const DensityAtomRecord* find_density_atom(const NameRecord& set,
                                           std::size_t Z) noexcept {
    return find_z(density_atoms, set, Z);
}

Role basis_role(const NameRecord& basis) noexcept {
    return basis_roles[&basis - basis_names];
}

std::string_view role_name(Role role) noexcept {
    switch(role) {
        case Role::orbital: return "Orbital";
        case Role::rifit: return "RI Fitting";
        case Role::jkfit: return "JK Fitting";
        case Role::optri: return "OptRI";
    }
    return "";
}

} // namespace chemcache::data
