/*
 * Copyright 2022 NWChemEx-Project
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

#include "../data/converters.hpp"
#include "../data/lookup.hpp"
#include "molecules.hpp"
#include <simde/chemical_system/atom.hpp>
#include <simde/chemical_system/molecule_from_string.hpp>
#include <simde/types.hpp>
#include <stdexcept>

namespace chemcache {

using molecule_pt = simde::MoleculeFromString;
using atom_pt     = simde::AtomFromZ;
using z_t         = simde::type::atomic_number;

static constexpr auto module_desc = R"(
NWChemEx Molecules
---------------------------------

Returns one of the molecules shipped with ChemCache, by name, e.g., "water".
Each atom comes from the "Atoms" submodule. Coordinates are in bohr.
)";

MODULE_CTOR(default_molecules) {
    description(module_desc);
    satisfies_property_type<molecule_pt>();
    add_submodule<atom_pt>("Atoms");
}

MODULE_RUN(default_molecules) {
    const auto& [name] = molecule_pt::unwrap_inputs(inputs);
    auto& atoms_mod    = submods.at("Atoms");

    const auto* molecule = data::find_molecule(name);
    if(molecule == nullptr)
        throw std::out_of_range("No molecule found for name: " + name);

    const auto [Zs, coords] = data::make_molecule(*molecule);
    simde::type::molecule mol;
    for(std::size_t i = 0; i < Zs.size(); ++i) {
        auto atom = atoms_mod.run_as<atom_pt>(Zs[i]);
        atom.x()  = coords[i][0];
        atom.y()  = coords[i][1];
        atom.z()  = coords[i][2];
        mol.push_back(atom);
    }

    auto rv = results();
    return molecule_pt::wrap_results(rv, mol);
}

} // namespace chemcache
