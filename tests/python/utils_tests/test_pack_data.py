# Copyright 2026 NWChemEx-Project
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

import os
import tempfile
import unittest

from data_management import pack_data


def _shell(ls, exponents, coefficients, function_type="gto"):
    return {
        "function_type": function_type,
        "angular_momentum": ls,
        "exponents": exponents,
        "coefficients": coefficients,
    }


def _basis(shells, role="orbital", z="1", **extra):
    element = {"electron_shells": shells}
    element.update(extra)
    return {"role": role, "elements": {z: element}}


class TestNormalizeBasis(unittest.TestCase):
    def test_segmented(self):
        basis = _basis([_shell([0], ["2.0", "1.0"], [["0.5", "0.6"]])])
        role, elements = pack_data.normalize_basis(basis, "test")
        self.assertEqual(role, "orbital")
        self.assertEqual(elements, {1: [(0, True, [2.0, 1.0], [0.5, 0.6])]})

    def test_general_contraction_is_split_and_zeros_dropped(self):
        shell = _shell(
            [0],
            ["3.0", "2.0", "1.0"],
            [["0.1", "0.2", "0.0"], ["0", "0", "1"]],
        )
        _, elements = pack_data.normalize_basis(_basis([shell]), "test")
        self.assertEqual(
            elements[1],
            [(0, True, [3.0, 2.0], [0.1, 0.2]), (0, True, [1.0], [1.0])],
        )

    def test_sp_shell_is_split(self):
        shell = _shell([0, 1], ["2.0"], [["0.5"], ["0.7"]])
        _, elements = pack_data.normalize_basis(_basis([shell]), "test")
        self.assertEqual(
            elements[1], [(0, True, [2.0], [0.5]), (1, True, [2.0], [0.7])]
        )

    def test_cartesian(self):
        shell = _shell([2], ["1.0"], [["1.0"]], "gto_cartesian")
        _, elements = pack_data.normalize_basis(_basis([shell]), "test")
        self.assertEqual(elements[1], [(2, False, [1.0], [1.0])])

    def test_fortran_exponent(self):
        shell = _shell([0], ["1.5D+01"], [["1.0d0"]])
        _, elements = pack_data.normalize_basis(_basis([shell]), "test")
        self.assertEqual(elements[1], [(0, True, [15.0], [1.0])])

    def test_unsupported_role(self):
        basis = _basis([], role="admmfit")
        with self.assertRaises(ValueError):
            pack_data.normalize_basis(basis, "test")

    def test_ecp(self):
        basis = _basis([], ecp_potentials=[], ecp_electrons=10)
        with self.assertRaises(ValueError):
            pack_data.normalize_basis(basis, "test")

    def test_n_aos(self):
        shells = [(0, True, [], []), (2, True, [], []), (2, False, [], [])]
        self.assertEqual(pack_data.n_aos(shells), 1 + 5 + 6)


class TestFiles(unittest.TestCase):
    def setUp(self):
        self.dir = tempfile.TemporaryDirectory()

    def tearDown(self):
        self.dir.cleanup()

    def _write(self, name, text):
        path = os.path.join(self.dir.name, name)
        with open(path, "w") as fout:
            fout.write(text)
        return path

    def test_read_basis_list(self):
        path = self._write("list.txt", "# comment\nsto-3g\n\n  cc-pvdz \n")
        self.assertEqual(
            pack_data.read_basis_list(path), ["sto-3g", "cc-pvdz"]
        )

    def test_read_xyz(self):
        path = self._write(
            "h2.xyz", "2\nhydrogen\nH 0.0 0.0 0.0\nh 0.0 0.0 1.0\n"
        )
        atoms = pack_data.read_xyz(path)
        self.assertEqual(
            atoms, [(1, 0.0, 0.0, 0.0), (1, 0.0, 0.0, pack_data.ANG2AU)]
        )

    def test_read_dat(self):
        path = self._write("b.dat", "H\n  1.0\n\nLi\n 1.0 2.0\n 3.0\n 4.0\n")
        self.assertEqual(
            pack_data.read_dat(path),
            {1: (1, [1.0]), 3: (2, [1.0, 2.0, 3.0, 4.0])},
        )

    def test_read_dat_not_square(self):
        path = self._write("b.dat", "Li\n 1.0 2.0\n")
        with self.assertRaises(ValueError):
            pack_data.read_dat(path)

    def test_pack_densities_checks_dimensions(self):
        path = self._write("b.dat", "H\n 1.0 0.0\n 0.0 1.0\n")
        one_s = _basis([_shell([0], ["1.0"], [["1.0"]])])
        with self.assertRaises(ValueError):
            pack_data.pack_densities([path], lambda name: one_s)

    def test_pack_densities_needs_basis_functions(self):
        path = self._write("b.dat", "He\n 1.0\n")
        one_s = _basis([_shell([0], ["1.0"], [["1.0"]])])
        with self.assertRaises(ValueError):
            pack_data.pack_densities([path], lambda name: one_s)

    def test_write_if_changed(self):
        path = os.path.join(self.dir.name, "sub", "out.cpp")
        pack_data.write_if_changed(path, "a")
        mtime = os.stat(path).st_mtime_ns
        pack_data.write_if_changed(path, "a")
        self.assertEqual(os.stat(path).st_mtime_ns, mtime)
        pack_data.write_if_changed(path, "b")
        with open(path) as fin:
            self.assertEqual(fin.read(), "b")


class TestPack(unittest.TestCase):
    def test_pack_bases(self):
        bases = {
            "b": _basis([_shell([0], ["1.0"], [["1.0"]])], role="rifit"),
            "a": _basis([_shell([1], ["2.0"], [["0.5"]])]),
        }
        text = pack_data.pack_bases(["b", "a"], bases.__getitem__)
        # Names are sorted, and each array has its size
        self.assertIn('{"a", 0, 1}, {"b", 1, 1},', text)
        self.assertIn("Role::orbital, Role::rifit,", text)
        self.assertIn("{1, 1, 1, 0}, {0, 1, 1, 2},", text)
        self.assertIn("2.0, 0.5, 1.0, 1.0,", text)
        self.assertIn("n_basis_prims = 4;", text)
        self.assertIn('#include "data/records.hpp"', text)

    def test_names_sorted_bytewise(self):
        self.assertEqual(
            pack_data._sorted_names(["b", "B", "a("]), ["B", "a(", "b"]
        )

    def test_unsupported_name(self):
        with self.assertRaises(ValueError):
            pack_data._sorted_names(['a"b'])

    def test_empty_array(self):
        with self.assertRaises(ValueError):
            pack_data._array("double", "x", [], repr)
