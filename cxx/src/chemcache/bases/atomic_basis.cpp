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

#include "../data/converters.hpp"
#include "bases.hpp"
#include <simde/simde.hpp>
#include <stdexcept>

namespace chemcache {

using atomic_basis_pt = simde::AtomicBasisSetFromZ;

namespace {

std::string module_desc(data::Role role) {
    auto name = std::string(data::role_name(role));
    return name + " Atomic Basis Set\n" + std::string(name.size(), '-') +
           "------------------\n\n"
           "Returns the atomic basis set of an element. The basis set is the "
           "one named by the \"basis name\" input, which must be a " +
           name + " basis set shipped with ChemCache.\n";
}

} // namespace

template<data::Role R>
TEMPLATED_MODULE_CTOR(AtomicBasisModule, R) {
    description(module_desc(R));
    satisfies_property_type<atomic_basis_pt>();
    add_input<std::string>("basis name")
      .set_description("The name of the basis set, e.g., \"cc-pvdz\"");
}

template<data::Role R>
TEMPLATED_MODULE_RUN(AtomicBasisModule, R) {
    const auto& [Z] = atomic_basis_pt::unwrap_inputs(inputs);
    const auto name = inputs.at("basis name").value<std::string>();

    const auto* basis = data::find_basis(name);
    if(basis == nullptr)
        throw std::out_of_range("ChemCache has no basis set named \"" + name +
                                "\"");

    const auto role = data::basis_role(*basis);
    if(role != R)
        throw std::invalid_argument(
          "The basis set \"" + name + "\" has the role " +
          std::string(data::role_name(role)) + ", not " +
          std::string(data::role_name(R)) + ". Use the \"" +
          bases_mods::atomic_basis_key(role) + "\" module.");

    auto rv = results();
    return atomic_basis_pt::wrap_results(
      rv, data::make_atomic_basis_set(*basis, Z));
}

template struct AtomicBasisModule<data::Role::orbital>;
template struct AtomicBasisModule<data::Role::rifit>;
template struct AtomicBasisModule<data::Role::jkfit>;
template struct AtomicBasisModule<data::Role::optri>;

} // namespace chemcache
