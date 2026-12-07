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
#include "density.hpp"
#include "make_uncertain.hpp"
#include <simde/simde.hpp>
#include <stdexcept>

namespace chemcache {

using atomic_den_pt = simde::AtomicDensityMatrixFromZ;

static constexpr auto module_desc = R"(
Atomic Density Matrix
---------------------

Returns a precomputed atomic density matrix of an element, in the basis set
named by the "basis name" input. ChemCache ships atomic density matrices for
the sto-3g and mini basis sets, for H through Ca.
)";

MODULE_CTOR(AtomicDensityModule) {
    description(module_desc);
    satisfies_property_type<atomic_den_pt>();
    add_input<std::string>("basis name")
      .set_description("The basis set of the density matrix, e.g., \"sto-3g\"");
    add_submodule<simde::UQInitializer>("UQ Initializer")
      .set_description(
        "Makes the factory whose kind is the type of the density matrix");
}

MODULE_RUN(AtomicDensityModule) {
    const auto& [Z] = atomic_den_pt::unwrap_inputs(inputs);
    const auto name = inputs.at("basis name").value<std::string>();
    const auto& factory =
      submods.at("UQ Initializer").run_as<simde::UQInitializer>();

    const auto* set = data::find_density(name);
    if(set == nullptr)
        throw std::out_of_range(
          "ChemCache has no atomic density matrices in the basis set \"" +
          name + "\"");

    auto result = data::make_atomic_density(*set, Z);
    auto rv     = results();
    return atomic_den_pt::wrap_results(rv, make_uncertain(result, factory));
}

} // namespace chemcache
