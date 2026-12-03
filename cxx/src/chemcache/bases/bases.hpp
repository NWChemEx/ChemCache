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
#include "../data/lookup.hpp"
#include <pluginplay/pluginplay.hpp>
#include <string>

namespace chemcache {

/** @brief Returns the atomic basis set of an element.
 *
 *  The basis set is the one named by the "basis name" input, which must have
 *  role @p R.
 */
template<data::Role R>
DECLARE_MODULE(AtomicBasisModule);

/** @brief Returns the basis set of a molecule.
 *
 *  Builds the basis set from the "Atomic Basis" submodule, which by default
 *  is the AtomicBasisModule of role @p R.
 */
template<data::Role R>
DECLARE_MODULE(MolecularBasisModule);

namespace bases_mods {

/// The key of the generic AtomicBasisModule of @p role
inline std::string atomic_basis_key(data::Role role) {
    return std::string(data::role_name(role)) + " Atomic Basis";
}

/// The key of the generic MolecularBasisModule of @p role
inline std::string molecular_basis_key(data::Role role) {
    return std::string(data::role_name(role)) + " Basis";
}

/// The basis set that keeps its per-name module keys, e.g., "sto-3g"
inline const std::string legacy_basis = "sto-3g";

inline void load_modules(pluginplay::ModuleMap& modules) {
    using data::Role;
    modules.add_module<AtomicBasisModule<Role::orbital>>(
      atomic_basis_key(Role::orbital));
    modules.add_module<AtomicBasisModule<Role::rifit>>(
      atomic_basis_key(Role::rifit));
    modules.add_module<AtomicBasisModule<Role::jkfit>>(
      atomic_basis_key(Role::jkfit));
    modules.add_module<AtomicBasisModule<Role::optri>>(
      atomic_basis_key(Role::optri));

    modules.add_module<MolecularBasisModule<Role::orbital>>(
      molecular_basis_key(Role::orbital));
    modules.add_module<MolecularBasisModule<Role::rifit>>(
      molecular_basis_key(Role::rifit));
    modules.add_module<MolecularBasisModule<Role::jkfit>>(
      molecular_basis_key(Role::jkfit));
    modules.add_module<MolecularBasisModule<Role::optri>>(
      molecular_basis_key(Role::optri));

    // Deprecated per-name keys, kept for backwards compatibility
    const auto atomic_key = legacy_basis + " atomic basis";
    modules.add_module<AtomicBasisModule<Role::orbital>>(atomic_key);
    modules.change_input(atomic_key, "basis name", legacy_basis);
    modules.add_module<MolecularBasisModule<Role::orbital>>(legacy_basis);
}

inline void set_defaults(pluginplay::ModuleMap& modules) {
    using data::Role;
    for(auto role : {Role::orbital, Role::rifit, Role::jkfit, Role::optri})
        modules.change_submod(molecular_basis_key(role), "Atomic Basis",
                              atomic_basis_key(role));
    modules.change_submod(legacy_basis, "Atomic Basis",
                          legacy_basis + " atomic basis");
}

} // namespace bases_mods
} // namespace chemcache
