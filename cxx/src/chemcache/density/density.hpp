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
#include "../bases/bases.hpp"
#include <pluginplay/pluginplay.hpp>
#include <string>

namespace chemcache {

/// Returns the atomic density matrix of an element in a basis set
DECLARE_MODULE(AtomicDensityModule);

/// Returns a superposition-of-atomic-densities (SAD) guess density
DECLARE_DRIVER(SADDensityDriver);

namespace density_mods {

/// Key of the generic AtomicDensityModule
inline const std::string atomic_density_key = "Atomic Density Matrix";

/// Key of the generic SADDensityDriver
inline const std::string sad_density_key = "SAD Density";

inline void load_modules(pluginplay::ModuleMap& modules) {
    modules.add_module<AtomicDensityModule>(atomic_density_key);
    modules.add_module<SADDensityDriver>(sad_density_key);

    // Deprecated per-name keys, kept for backwards compatibility
    const auto& name   = bases_mods::legacy_basis;
    const auto dm_key  = name + " atomic density matrix";
    const auto sad_key = name + " SAD density";
    modules.add_module<AtomicDensityModule>(dm_key);
    modules.change_input(dm_key, "basis name", name);
    modules.add_module<SADDensityDriver>(sad_key);
    modules.change_input(sad_key, "basis name", name);
}

inline void set_defaults(pluginplay::ModuleMap& modules) {
    // The driver forwards its "basis name" to the generic modules
    const auto basis_key = bases_mods::atomic_basis_key(data::Role::orbital);
    const auto sad_key   = bases_mods::legacy_basis + " SAD density";
    for(const auto& key : {sad_density_key, sad_key}) {
        modules.change_submod(key, "Atomic Basis", basis_key);
        modules.change_submod(key, "Atomic Density", atomic_density_key);
    }
}

} // namespace density_mods
} // namespace chemcache
