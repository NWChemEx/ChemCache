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

#include "bases.hpp"
#include <simde/simde.hpp>

namespace chemcache {

using molecular_basis_pt = simde::MolecularBasisSet;
using molecular_basis_t  = simde::type::ao_basis_set;
using atomic_basis_pt    = simde::AtomicBasisSetFromZ;
using atomic_basis_t     = simde::type::atomic_basis_set;

namespace {

std::string module_desc(data::Role role) {
    auto name = std::string(data::role_name(role));
    return name + " Molecular Basis Set\n" + std::string(name.size(), '-') +
           "--------------------\n\n"
           "Returns the basis set of a molecule, made of the atomic basis sets "
           "the \"Atomic Basis\" submodule returns for its atoms. By default "
           "that submodule is \"" +
           bases_mods::atomic_basis_key(role) +
           "\", whose \"basis name\" input selects the basis set.\n";
}

} // namespace

template<data::Role R>
TEMPLATED_MODULE_CTOR(MolecularBasisModule, R) {
    description(module_desc(R));
    satisfies_property_type<molecular_basis_pt>();
    add_submodule<atomic_basis_pt>("Atomic Basis")
      .set_description("Returns the basis set of each atom");
}

template<data::Role R>
TEMPLATED_MODULE_RUN(MolecularBasisModule, R) {
    const auto& [mol] = molecular_basis_pt::unwrap_inputs(inputs);
    auto& atoms_mod   = submods.at("Atomic Basis");

    atomic_basis_t ci;
    molecular_basis_t aobs;
    for(const auto& ai : mol) {
        ci = atoms_mod.run_as<atomic_basis_pt>(ai.Z());
        for(auto i : {0, 1, 2}) ci.center().coord(i) = ai.coord(i);
        aobs.add_center(ci);
    }

    auto rv = results();
    return molecular_basis_pt::wrap_results(rv, aobs);
}

template struct MolecularBasisModule<data::Role::orbital>;
template struct MolecularBasisModule<data::Role::rifit>;
template struct MolecularBasisModule<data::Role::jkfit>;
template struct MolecularBasisModule<data::Role::optri>;

} // namespace chemcache
