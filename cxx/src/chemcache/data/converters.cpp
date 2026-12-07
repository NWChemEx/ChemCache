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

#include "converters.hpp"
#include "lookup.hpp"
#include <simde/simde.hpp>
#include <stdexcept>
#include <string>
#include <vector>

namespace chemcache::data {

simde::type::atomic_basis_set make_atomic_basis_set(
  const NameRecord& basis, simde::type::atomic_number Z) {
    using abs_t    = simde::type::atomic_basis_set;
    using shell_t  = simde::type::shell;
    using center_t = simde::type::point;

    const auto* atom = find_basis_atom(basis, Z);
    if(atom == nullptr)
        throw std::out_of_range("Basis Set not available for Z: " +
                                std::to_string(Z));

    center_t r0(0.0, 0.0, 0.0);
    std::vector<shell_t> shells;
    shells.reserve(atom->n_shells);
    const auto* first = basis_shells + atom->first_shell;
    for(const auto* s = first; s != first + atom->n_shells; ++s) {
        const double* exps  = basis_prims + s->prim_off;
        const double* coefs = exps + s->n_prims;
        auto pure =
          s->pure ? chemist::ShellType::pure : chemist::ShellType::cartesian;
        shells.emplace_back(pure, s->l, coefs, coefs + s->n_prims, exps,
                            exps + s->n_prims, r0);
    }
    return abs_t(std::string(basis.name), Z, r0, shells.begin(), shells.end());
}

molecule_data make_molecule(const NameRecord& molecule) {
    molecule_data rv;
    auto& [Zs, coords] = rv;
    Zs.reserve(molecule.count);
    coords.reserve(molecule.count);
    const auto* first = molecule_atoms + molecule.first;
    for(const auto* a = first; a != first + molecule.count; ++a) {
        Zs.push_back(a->Z);
        coords.push_back({a->x, a->y, a->z});
    }
    return rv;
}

simde::type::tensor make_atomic_density(const NameRecord& set,
                                        simde::type::atomic_number Z) {
    const auto* atom = find_density_atom(set, Z);
    if(atom == nullptr)
        throw std::out_of_range("Atomic Density not available for Z");

    const std::size_t n = atom->n_ao;
    const double* begin = density_values + atom->data_off;
    std::vector<double> data(begin, begin + n * n);
    tensorwrapper::shape::Smooth shape{n, n};
    tensorwrapper::buffer::Contiguous buffer(std::move(data), shape);
    return simde::type::tensor(shape, std::move(buffer));
}

} // namespace chemcache::data
