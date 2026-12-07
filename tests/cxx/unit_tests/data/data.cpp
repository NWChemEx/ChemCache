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

#include "../catch.hpp"
#include "chemcache/data/converters.hpp"
#include "chemcache/data/lookup.hpp"
#include <simde/simde.hpp>
#include <string_view>

using namespace chemcache::data;
using Catch::Matchers::Message;

namespace {

template<typename RangeType>
bool is_sorted_by_name(RangeType&& range) {
    std::string_view previous;
    for(const auto& record : range) {
        if(std::string_view(record.name) <= previous) return false;
        previous = record.name;
    }
    return true;
}

} // namespace

TEST_CASE("Name lookups") {
    SECTION("Name arrays are sorted") {
        REQUIRE(basis_sets().size() == 78);
        REQUIRE(is_sorted_by_name(basis_sets()));
        REQUIRE(is_sorted_by_name(molecules()));
        REQUIRE(is_sorted_by_name(density_sets()));
    }

    SECTION("Every name is found") {
        for(const auto& r : basis_sets()) REQUIRE(find_basis(r.name) == &r);
        for(const auto& r : molecules()) REQUIRE(find_molecule(r.name) == &r);
        for(const auto& r : density_sets()) REQUIRE(find_density(r.name) == &r);
    }

    SECTION("Missing names") {
        REQUIRE(find_basis("not a basis set") == nullptr);
        REQUIRE(find_basis("") == nullptr);
        REQUIRE(find_basis("zzz") == nullptr);
        REQUIRE(find_molecule("Nothing") == nullptr);
        REQUIRE(find_density("cc-pvdz") == nullptr);
    }

    SECTION("ECP basis sets are not shipped") {
        REQUIRE(find_basis("seg-cc-pvdz-pp") == nullptr);
    }
}

TEST_CASE("basis_role") {
    REQUIRE(basis_role(*find_basis("sto-3g")) == Role::orbital);
    REQUIRE(basis_role(*find_basis("cc-pvdz")) == Role::orbital);
    REQUIRE(basis_role(*find_basis("cc-pvdz-rifit")) == Role::rifit);
    REQUIRE(basis_role(*find_basis("cc-pvtz-jkfit")) == Role::jkfit);
    REQUIRE(basis_role(*find_basis("aug-cc-pvdz-optri")) == Role::optri);

    std::size_t counts[4] = {0, 0, 0, 0};
    for(const auto& r : basis_sets())
        ++counts[static_cast<std::size_t>(basis_role(r))];
    REQUIRE(counts[0] == 50);
    REQUIRE(counts[1] == 18);
    REQUIRE(counts[2] == 3);
    REQUIRE(counts[3] == 7);
}

TEST_CASE("role_name") {
    REQUIRE(role_name(Role::orbital) == "Orbital");
    REQUIRE(role_name(Role::rifit) == "RI Fitting");
    REQUIRE(role_name(Role::jkfit) == "JK Fitting");
    REQUIRE(role_name(Role::optri) == "OptRI");
}

TEST_CASE("make_atomic_basis_set") {
    const auto& sto3g = *find_basis("sto-3g");

    SECTION("Hydrogen") {
        auto rv = make_atomic_basis_set(sto3g, 1);
        REQUIRE(rv.basis_set_name() == "sto-3g");
        REQUIRE(rv.atomic_number() == 1);
        REQUIRE(rv.size() == 1);
        REQUIRE(rv.n_aos() == 1);
    }

    SECTION("Oxygen: the SP shell becomes an S and a P shell") {
        auto rv = make_atomic_basis_set(sto3g, 8);
        REQUIRE(rv.size() == 3);
        REQUIRE(rv.n_aos() == 5);
    }

    SECTION("General contractions are split") {
        // cc-pVDZ H is [2s1p] from one general contraction of 4 primitives
        auto rv = make_atomic_basis_set(*find_basis("cc-pvdz"), 1);
        REQUIRE(rv.size() == 3);
        REQUIRE(rv.n_aos() == 5);
        // The second s shell keeps only its non-zero primitive
        REQUIRE(rv[0].n_primitives() == 4);
        REQUIRE(rv[1].n_primitives() == 1);
    }

    SECTION("Missing element") {
        REQUIRE_THROWS_MATCHES(make_atomic_basis_set(sto3g, 1000),
                               std::out_of_range,
                               Message("Basis Set not available for Z: 1000"));
    }

    SECTION("Every element of every basis set") {
        for(const auto& basis : basis_sets()) {
            for(auto i = basis.first; i < basis.first + basis.count; ++i) {
                const auto& atom = basis_atoms[i];
                auto rv          = make_atomic_basis_set(basis, atom.Z);
                REQUIRE(rv.size() == atom.n_shells);
            }
        }
    }
}

TEST_CASE("make_molecule") {
    SECTION("Water") {
        const auto [Zs, coords] = make_molecule(*find_molecule("water"));
        using Z_t               = simde::type::atomic_number;
        REQUIRE(Zs == std::vector<Z_t>{8, 1, 1});
        REQUIRE(coords[0] ==
                std::array<double, 3>{0.0, -0.1432223429807816, 0.0});
        REQUIRE(coords[1] == std::array<double, 3>{1.6380335020342418,
                                                   1.1365568803584036, 0.0});
        REQUIRE(coords[2] == std::array<double, 3>{-1.6380335020342418,
                                                   1.1365568803584036, 0.0});
    }

    SECTION("Every molecule") {
        for(const auto& r : molecules()) {
            const auto [Zs, coords] = make_molecule(r);
            REQUIRE(Zs.size() == r.count);
            REQUIRE(coords.size() == r.count);
        }
    }
}

TEST_CASE("make_atomic_density") {
    using shape_t = tensorwrapper::shape::Smooth;

    SECTION("Hydrogen") {
        auto rv = make_atomic_density(*find_density("sto-3g"), 1);
        shape_t shape{1, 1};
        tensorwrapper::buffer::Contiguous buffer(std::vector<double>{1.0},
                                                 shape);
        REQUIRE(rv == simde::type::tensor(shape, std::move(buffer)));
    }

    SECTION("Only H through Ca are shipped") {
        for(const auto& set : density_sets()) {
            REQUIRE(set.count == 20);
            REQUIRE(find_density_atom(set, 20) != nullptr);
            REQUIRE(find_density_atom(set, 21) == nullptr);
        }
    }

    SECTION("Matrices match the basis set's number of AOs") {
        for(const auto& set : density_sets()) {
            const auto& basis = *find_basis(set.name);
            for(auto i = set.first; i < set.first + set.count; ++i) {
                const auto& atom = density_atoms[i];
                auto aos         = make_atomic_basis_set(basis, atom.Z);
                REQUIRE(aos.n_aos() == atom.n_ao);
            }
        }
    }

    SECTION("Missing element") {
        REQUIRE_THROWS_MATCHES(make_atomic_density(*find_density("mini"), 21),
                               std::out_of_range,
                               Message("Atomic Density not available for Z"));
    }
}
