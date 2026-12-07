#
# Copyright 2024 NWChemEx-Project
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
# http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#

import unittest

from chemcache import ChemCache
from chemist import Atom, Molecule, PointD, ShellType
from chemist.basis_set import AOBasisSetD, AtomicBasisSetD, ShellD
from pluginplay import ModuleManager
from simde import AtomicBasisSetFromZ, MolecularBasisSet


class TestBases(unittest.TestCase):
    def test_atomic_basis_set(self):
        rv_bs = self.mm.run_as(AtomicBasisSetFromZ(), "sto-3g atomic basis", 1)
        self.assertEqual(rv_bs, self._h(0.0))

        rv_bs = self.mm.run_as(AtomicBasisSetFromZ(), "sto-3g atomic basis", 8)

        with self.assertRaises(IndexError):
            self.mm.run_as(AtomicBasisSetFromZ(), "sto-3g atomic basis", 1000)

    def test_molecular_basis_set(self):
        h1 = Atom("H", 1, 0.0, 1.0, 1.0, 1.0)
        h2 = Atom("H", 1, 0.0, 2.0, 2.0, 2.0)
        inp = Molecule()
        inp.push_back(h1)
        inp.push_back(h2)

        rv_bs = self.mm.run_as(MolecularBasisSet(), "sto-3g", inp)

        corr_bs = AOBasisSetD()
        corr_bs.add_center(self._h(1.0))
        corr_bs.add_center(self._h(2.0))

        self.assertEqual(rv_bs, corr_bs)

    def test_generic_atomic_basis_set(self):
        key = "Orbital Atomic Basis"
        self.mm.change_input(key, "basis name", "sto-3g")
        rv_bs = self.mm.run_as(AtomicBasisSetFromZ(), key, 1)
        self.assertEqual(rv_bs, self._h(0.0))

    def test_generic_molecular_basis_set(self):
        h = Atom("H", 1, 0.0, 0.0, 0.0, 0.0)
        inp = Molecule()
        inp.push_back(h)

        self.mm.change_input(
            "RI Fitting Atomic Basis", "basis name", "cc-pvdz-rifit"
        )
        rv_bs = self.mm.run_as(MolecularBasisSet(), "RI Fitting Basis", inp)
        self.assertEqual(rv_bs.n_aos(), 14)

    def test_wrong_role(self):
        key = "JK Fitting Atomic Basis"
        self.mm.change_input(key, "basis name", "cc-pvdz")
        with self.assertRaises(ValueError):
            self.mm.run_as(AtomicBasisSetFromZ(), key, 1)

    def _h(self, r):
        cs = [1.5432896730e-01, 5.3532814230e-01, 4.4463454220e-01]
        es = [3.4252509140e00, 6.2391372980e-01, 1.6885540400e-01]
        shell = ShellD(ShellType.pure, 0, cs, es, r, r, r)
        h = AtomicBasisSetD("sto-3g", 1, PointD(r, r, r), [shell])
        return h

    def setUp(self):
        self.mm = ModuleManager()
        self.mm.load_plugin(ChemCache())
