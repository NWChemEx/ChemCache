/*
 * Copyright 2025 NWChemEx-Project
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
#include "chemcache/chemcache.hpp"
#include <simde/basis_set/basis_set.hpp>
#include <simde/chemical_system/atomic_density_matrix.hpp>
#include <simde/density/initial_density.hpp>
#include <simde/types.hpp>
#include <simde/uncertainty/uncertainty.hpp>

using atomic_dm_pt       = simde::AtomicDensityMatrixFromZ;
using sad_rho_pt         = simde::InitialDensity;
using molecular_basis_pt = simde::MolecularBasisSet;
using atomic_number_t    = simde::type::atomic_number;
using molecule_t         = simde::type::molecule;
using atom_t             = simde::type::atom;
using hamiltonian_t      = simde::type::electronic_hamiltonian;
using V_en_t             = simde::type::V_en_type;
using aos_t              = simde::type::aos;
using udouble_t          = tensorwrapper::types::udouble;
using shape_t            = tensorwrapper::shape::Smooth;

using Catch::Matchers::Message;

namespace {

// Binds a UQ Initializer making @p kind to the atomic density matrices of @p mm
void bind_uq_initializer(pluginplay::ModuleManager& mm,
                         simde::UQKind kind = simde::UQKind::none) {
    auto uq_initializer = std::make_shared<pluginplay::Module>(
      pluginplay::make_lambda<simde::UQInitializer>(
        [kind]() { return simde::UQFactory(kind); }));
    for(const auto* key :
        {"sto-3g atomic density matrix", "Atomic Density Matrix"})
        mm.at(key).change_submod("UQ Initializer", uq_initializer);
}

// The electronic Hamiltonian of @p mol, without the nuclear repulsion
hamiltonian_t make_hamiltonian(const molecule_t& mol) {
    hamiltonian_t H;
    H.emplace_back(
      1.0, std::make_unique<V_en_t>(mol.electrons(), mol.nuclei().as_nuclei()));
    return H;
}

} // namespace

TEST_CASE("sto-3g atomic density matrix") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<chemcache::ChemCache>();
    bind_uq_initializer(mm);
    auto& atom_dm_mod = mm.at("sto-3g atomic density matrix");
    auto rt           = mm.get_runtime();

    SECTION("Hydrogen") {
        atomic_number_t Z = 1;
        shape_t shape{1, 1};
        SECTION("Exact Values") {
            const auto& rv = atom_dm_mod.run_as<atomic_dm_pt>(Z);
            std::vector<double> data{1.0};
            tensorwrapper::buffer::Contiguous buffer(std::move(data), shape);
            simde::type::tensor corr(shape, std::move(buffer));
            REQUIRE(rv == corr);
        }
        SECTION("Uncertain Values") {
            bind_uq_initializer(mm, simde::UQKind::uncertain);
            const auto& rv = atom_dm_mod.run_as<atomic_dm_pt>(Z);
            std::vector<udouble_t> data{udouble_t{1.0}};
            tensorwrapper::buffer::Contiguous buffer(std::move(data), shape);
            simde::type::tensor corr(shape, std::move(buffer));
            REQUIRE(rv == corr);
        }
    }

    SECTION("Out of Range") {
        atomic_number_t Z = 1000;
        REQUIRE_THROWS_MATCHES(atom_dm_mod.run_as<atomic_dm_pt>(Z),
                               std::out_of_range,
                               Message("Atomic Density not available for Z"));
    }
}

TEST_CASE("SAD Density") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<chemcache::ChemCache>();
    bind_uq_initializer(mm);
    auto rt = mm.get_runtime();

    atom_t h1{"H", 1, 0.0, 1.0, 1.0, 1.0};
    atom_t h2{"H", 1, 0.0, 2.0, 2.0, 2.0};
    molecule_t mol{h1, h2};
    hamiltonian_t H;
    H.emplace_back(
      1.0, std::make_unique<V_en_t>(mol.electrons(), mol.nuclei().as_nuclei()));

    // Correct values: Density Matrix (2x2 identity) and AOs
    shape_t shape{2, 2};
    std::vector<double> data{0.5, 0.0, 0.0, 0.5};
    tensorwrapper::buffer::Contiguous buffer(std::move(data), shape);
    simde::type::tensor corr_value(shape, std::move(buffer));

    auto& mol_bs_mod = mm.at("sto-3g");
    auto aobs        = mol_bs_mod.run_as<molecular_basis_pt>(mol);
    aos_t corr_aos(aobs);

    // Run the module
    const auto& rv = mm.run_as<sad_rho_pt>("sto-3g SAD density", H);
    REQUIRE(rv.value() == corr_value);
    REQUIRE(rv.basis_set() == corr_aos);
}

TEST_CASE("Atomic Density Matrix") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<chemcache::ChemCache>();
    bind_uq_initializer(mm);
    auto& atom_dm_mod = mm.at("Atomic Density Matrix");
    atomic_number_t Z{3};

    SECTION("Same result as the per-name module") {
        atom_dm_mod.change_input("basis name", std::string("sto-3g"));
        auto corr =
          mm.at("sto-3g atomic density matrix").run_as<atomic_dm_pt>(Z);
        REQUIRE(atom_dm_mod.run_as<atomic_dm_pt>(Z) == corr);
    }

    SECTION("mini") {
        atom_dm_mod.change_input("basis name", std::string("mini"));
        const auto& rv = atom_dm_mod.run_as<atomic_dm_pt>(Z);
        shape_t shape{2, 2};
        std::vector<double> data{2.01173079, -0.11671252, -0.11671252,
                                 1.02147917};
        tensorwrapper::buffer::Contiguous buffer(std::move(data), shape);
        REQUIRE(rv == simde::type::tensor(shape, std::move(buffer)));
    }

    SECTION("No densities in the basis set") {
        atom_dm_mod.change_input("basis name", std::string("cc-pvdz"));
        REQUIRE_THROWS_MATCHES(
          atom_dm_mod.run_as<atomic_dm_pt>(Z), std::out_of_range,
          Message("ChemCache has no atomic density matrices in the basis set "
                  "\"cc-pvdz\""));
    }
}

TEST_CASE("SAD Density driver") {
    pluginplay::ModuleManager mm;
    mm.load_plugin<chemcache::ChemCache>();
    bind_uq_initializer(mm);

    // LiH: Li has 5 AOs in sto-3g, but 2 in mini
    atom_t li{"Li", 3, 0.0, 0.0, 0.0, 0.0};
    atom_t h{"H", 1, 0.0, 0.0, 0.0, 3.0};
    molecule_t mol{li, h};
    auto H = make_hamiltonian(mol);

    // The AOs of mol in basis set @p name, from a separate ModuleManager so the
    // driver's ModuleManager is untouched
    auto aos_in = [&](const std::string& name) {
        pluginplay::ModuleManager other;
        other.load_plugin<chemcache::ChemCache>();
        other.change_input("Orbital Atomic Basis", "basis name", name);
        auto aobs = other.at("Orbital Basis").run_as<molecular_basis_pt>(mol);
        return aos_t(aobs);
    };

    SECTION("The per-name driver matches the generic driver") {
        mm.change_input("SAD Density", "basis name", std::string("sto-3g"));
        const auto& corr = mm.run_as<sad_rho_pt>("sto-3g SAD density", H);
        const auto& rv   = mm.run_as<sad_rho_pt>("SAD Density", H);
        REQUIRE(rv.value() == corr.value());
        REQUIRE(rv.basis_set() == corr.basis_set());
        REQUIRE(rv.basis_set() == aos_in("sto-3g"));
    }

    SECTION("The nuclei come from the electron-nuclear attraction") {
        mm.change_input("SAD Density", "basis name", std::string("sto-3g"));
        REQUIRE_THROWS_MATCHES(
          mm.run_as<sad_rho_pt>("SAD Density", hamiltonian_t{}),
          std::runtime_error,
          Message("SAD density: the Hamiltonian has no electron-nuclear "
                  "attraction term to take the nuclei from"));
    }

    SECTION("basis name reaches both submodules") {
        mm.change_input("SAD Density", "basis name", std::string("mini"));
        const auto& rv = mm.run_as<sad_rho_pt>("SAD Density", H);
        // Li (2 x 2) and H (1 x 1) blocks, scaled by 1/2
        shape_t shape{3, 3};
        std::vector<double> data{2.01173079 * 0.5,
                                 -0.11671252 * 0.5,
                                 0.0,
                                 -0.11671252 * 0.5,
                                 1.02147917 * 0.5,
                                 0.0,
                                 0.0,
                                 0.0,
                                 0.5};
        tensorwrapper::buffer::Contiguous buffer(std::move(data), shape);
        simde::type::tensor corr(shape, std::move(buffer));
        REQUIRE(rv.value() == corr);
        REQUIRE(rv.basis_set() == aos_in("mini"));
    }
}
