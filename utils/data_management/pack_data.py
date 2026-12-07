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

"""Writes ChemCache's embedded data as header-free C++ source.

CMake runs this script at configure time. Each sub-command reads one kind of
reference data, validates and normalizes it, and writes a ``.cpp`` file
defining the arrays declared in ``cxx/src/chemcache/data/records.hpp``.

Usage
-----

::

   pack_data.py bases BASIS_LIST OUTPUT
   pack_data.py molecules MOLECULE_DIR OUTPUT
   pack_data.py densities DENSITY_DIR BASIS_LIST OUTPUT

Basis sets come from the ``basis_set_exchange`` package, which must be the
version in ``BSE_VERSION``. Molecules come from ``.xyz`` files (Angstrom) and
atomic density matrices from ``.dat`` files, each named after its basis set.
The output file is only rewritten if its contents change, so re-configuring
does not trigger a rebuild.
"""

import argparse
import math
import os
import re
import sys

#: The basis_set_exchange version ChemCache's basis sets come from
BSE_VERSION = "0.12"

#: Maps the BSE roles ChemCache ships to the C++ ``Role`` enumerators
ROLES = {
    "orbital": "Role::orbital",
    "rifit": "Role::rifit",
    "jkfit": "Role::jkfit",
    "optri": "Role::optri",
}

#: Converts Angstrom to bohr
ANG2AU = 1.8897161646320724

#: Number of values written per line of a generated array
VALUES_PER_LINE = 4


def _bse():
    """Imports basis_set_exchange and checks that it is the pinned version.

    :return: The basis_set_exchange module.
    :raises SystemExit: If the package is missing or has the wrong version.
    """
    try:
        import basis_set_exchange
    except ImportError:
        sys.exit(
            "pack_data.py needs the basis_set_exchange package: "
            f"pip install basis_set_exchange=={BSE_VERSION}"
        )
    if basis_set_exchange.version() != BSE_VERSION:
        sys.exit(
            f"pack_data.py needs basis_set_exchange {BSE_VERSION}, found "
            f"{basis_set_exchange.version()}"
        )
    return basis_set_exchange


def element_z(symbol):
    """Returns the atomic number of an element symbol (any case).

    :param symbol: The element symbol, e.g., ``"he"`` or ``"He"``.
    :type symbol: str
    :return: The atomic number.
    :rtype: int
    :raises ValueError: If @p symbol is not an element symbol.
    """
    from basis_set_exchange import lut

    try:
        return lut.element_Z_from_sym(symbol.lower())
    except KeyError:
        raise ValueError(f"Not an element symbol: {symbol}") from None


def read_basis_list(path):
    """Reads the names of the basis sets to ship.

    :param path: File with one BSE basis set name per line. Blank lines and
        lines starting with ``#`` are ignored.
    :type path: str
    :return: The names, in file order.
    :rtype: list of str
    """
    names = []
    with open(path) as fin:
        for line in fin:
            line = line.strip()
            if line and not line.startswith("#"):
                names.append(line)
    return names


def normalize_basis(bse_basis, name):
    """Converts a basis set in the BSE JSON schema to ChemCache's shells.

    General contractions are split into one shell per contraction, and a
    shell with several angular momenta (e.g., SP) into one shell per angular
    momentum. Primitives whose coefficient is zero are dropped from a shell.

    :param bse_basis: The basis set, as returned by ``get_basis``.
    :type bse_basis: dict
    :param name: The basis set's name, used in error messages.
    :type name: str
    :return: The BSE role, and a dict from atomic number to a list of shells.
        Each shell is ``(l, pure, exponents, coefficients)``.
    :rtype: tuple(str, dict)
    :raises ValueError: If the role is not shipped, or the basis set has an
        ECP or a function type ChemCache can not represent.
    """
    role = bse_basis["role"]
    if role not in ROLES:
        raise ValueError(f"{name}: role {role} is not supported")

    elements = {}
    for z_str, element in bse_basis["elements"].items():
        if "ecp_potentials" in element:
            raise ValueError(f"{name}: ECPs are not supported")
        shells = []
        for shell in element.get("electron_shells", []):
            function_type = shell["function_type"]
            if function_type not in ("gto", "gto_spherical", "gto_cartesian"):
                raise ValueError(
                    f"{name}: function type {function_type} is not supported"
                )
            pure = function_type != "gto_cartesian"
            ls = shell["angular_momentum"]
            exponents = [_to_float(x) for x in shell["exponents"]]
            rows = shell["coefficients"]
            if len(ls) == 1:
                pairs = [(ls[0], row) for row in rows]
            elif len(ls) == len(rows):
                pairs = list(zip(ls, rows))
            else:
                raise ValueError(f"{name}: malformed shell for Z = {z_str}")
            for l, row in pairs:
                coefs = [_to_float(c) for c in row]
                keep = [i for i, c in enumerate(coefs) if c != 0.0]
                shells.append(
                    (
                        l,
                        pure,
                        [exponents[i] for i in keep],
                        [coefs[i] for i in keep],
                    )
                )
        elements[int(z_str)] = shells
    return role, elements


def n_aos(shells):
    """The number of AOs in a list of shells from normalize_basis.

    :param shells: The shells of one element.
    :type shells: list
    :return: The number of AOs.
    :rtype: int
    """
    total = 0
    for l, pure, _, _ in shells:
        total += 2 * l + 1 if pure else (l + 1) * (l + 2) // 2
    return total


def read_xyz(path):
    """Reads a molecule from an ``.xyz`` file.

    :param path: The file. Coordinates are in Angstrom.
    :type path: str
    :return: The atoms, as ``(Z, x, y, z)`` with coordinates in bohr.
    :rtype: list of tuple
    """
    an_atom = re.compile(r"^\s*([A-Za-z]{1,2})((?:\s+-?\d*\.\d+)+)\s*$")
    atoms = []
    with open(path) as fin:
        for line in fin:
            match = an_atom.match(line)
            if match:
                symbol, carts = match.groups()
                x, y, z = (float(c) * ANG2AU for c in carts.split())
                atoms.append((element_z(symbol), x, y, z))
    return atoms


def read_dat(path):
    """Reads atomic density matrices from a ``.dat`` file.

    Each element starts with a line holding only its symbol, followed by the
    matrix's values, row by row, until a blank line.

    :param path: The file.
    :type path: str
    :return: A dict from atomic number to the matrix's dimension and values.
    :rtype: dict
    :raises ValueError: If a matrix is not square.
    """
    matrices = {}
    z = None
    with open(path) as fin:
        for line in fin:
            tokens = line.split()
            if len(tokens) == 1 and tokens[0].isalpha():
                z = element_z(tokens[0])
                matrices[z] = []
            elif tokens and z is not None:
                matrices[z].extend(_to_float(t) for t in tokens)
    result = {}
    for z, values in matrices.items():
        dim = math.isqrt(len(values))
        if dim * dim != len(values):
            raise ValueError(f"{path}: the matrix for Z = {z} is not square")
        result[z] = (dim, values)
    return result


def pack_bases(names, get_basis):
    """Makes the source defining the basis set arrays.

    :param names: The basis sets to ship.
    :type names: list of str
    :param get_basis: Returns the BSE JSON of the basis set with a name.
    :type get_basis: callable
    :return: The source.
    :rtype: str
    """
    records, roles, atoms, shells, prims = [], [], [], [], []
    for name in _sorted_names(names):
        role, elements = normalize_basis(get_basis(name), name)
        records.append((name, len(atoms), len(elements)))
        roles.append(ROLES[role])
        for z in sorted(elements):
            atoms.append((z, len(elements[z]), len(shells)))
            for l, pure, exponents, coefs in elements[z]:
                shells.append((l, int(pure), len(exponents), len(prims)))
                prims.extend(exponents)
                prims.extend(coefs)

    return _source(
        _names_array("basis_names", records),
        _array("Role", "basis_roles", roles, str),
        _array("AtomRecord", "basis_atoms", atoms, _struct),
        _array("ShellRecord", "basis_shells", shells, _struct),
        _array("double", "basis_prims", prims, repr),
    )


def pack_molecules(paths):
    """Makes the source defining the molecule arrays.

    :param paths: The ``.xyz`` files. Each molecule is named after its file.
    :type paths: list of str
    :return: The source.
    :rtype: str
    """
    by_name = {_stem(path): path for path in paths}
    records, atoms = [], []
    for name in _sorted_names(by_name):
        mol = read_xyz(by_name[name])
        records.append((name, len(atoms), len(mol)))
        atoms.extend((x, y, z, Z) for Z, x, y, z in mol)

    return _source(
        _names_array("molecule_names", records),
        _array("MoleculeAtomRecord", "molecule_atoms", atoms, _struct),
    )


def pack_densities(paths, get_basis):
    """Makes the source defining the atomic density matrix arrays.

    :param paths: The ``.dat`` files. Each is named after its basis set.
    :type paths: list of str
    :param get_basis: Returns the BSE JSON of the basis set with a name.
    :type get_basis: callable
    :return: The source.
    :rtype: str
    :raises ValueError: If an element has no basis functions in the basis
        set, or its matrix's dimension is not the element's number of AOs.
    """
    by_name = {_stem(path): path for path in paths}
    records, atoms, values = [], [], []
    for name in _sorted_names(by_name):
        _, elements = normalize_basis(get_basis(name), name)
        matrices = read_dat(by_name[name])
        records.append((name, len(atoms), len(matrices)))
        for z in sorted(matrices):
            dim, data = matrices[z]
            if z not in elements:
                raise ValueError(f"{name}: no basis functions for Z = {z}")
            if dim != n_aos(elements[z]):
                raise ValueError(
                    f"{name}: the density matrix for Z = {z} is {dim} x "
                    f"{dim}, but the element has {n_aos(elements[z])} AOs"
                )
            atoms.append((z, dim, len(values)))
            values.extend(data)

    return _source(
        _names_array("density_names", records),
        _array("DensityAtomRecord", "density_atoms", atoms, _struct),
        _array("double", "density_values", values, repr),
    )


def write_if_changed(path, text):
    """Writes @p text to @p path, unless @p path already holds it.

    :param path: The file to write.
    :type path: str
    :param text: The contents.
    :type text: str
    """
    if os.path.exists(path):
        with open(path) as fin:
            if fin.read() == text:
                return
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w") as fout:
        fout.write(text)


def _to_float(text):
    """Converts a number in a data file, possibly in Fortran's D notation."""
    return float(text.replace("D", "E").replace("d", "e"))


def _stem(path):
    """The name of a file without its directory and extension."""
    return os.path.splitext(os.path.basename(path))[0]


def _sorted_names(names):
    """Sorts names byte-wise, as the C++ lookups expect."""
    for name in names:
        if not name.isascii() or '"' in name or "\\" in name:
            raise ValueError(f"Unsupported name: {name}")
    return sorted(names, key=lambda name: name.encode())


def _struct(fields):
    """Formats a tuple as a brace-enclosed C++ initializer."""
    return "{" + ", ".join(repr(f) for f in fields) + "}"


def _names_array(variable, records):
    """Formats the name records of one kind of data."""
    return _array(
        "NameRecord",
        variable,
        records,
        lambda r: f'{{"{r[0]}", {r[1]}, {r[2]}}}',
    )


def _array(type_name, variable, values, fmt):
    """Formats an array, and its size, as C++ definitions.

    :raises ValueError: If @p values is empty, since C++ has no empty arrays.
    """
    if not values:
        raise ValueError(f"{variable} would be empty")
    items = [fmt(v) for v in values]
    lines = [
        "    " + ", ".join(items[i : i + VALUES_PER_LINE]) + ","
        for i in range(0, len(items), VALUES_PER_LINE)
    ]
    return (
        f"extern const {type_name} {variable}[] = {{\n"
        + "\n".join(lines)
        + "\n};\n"
        + f"extern const std::size_t n_{variable} = {len(values)};\n"
    )


def _source(*arrays):
    """Assembles a generated source file from formatted arrays."""
    header = (
        "// Generated by utils/data_management/pack_data.py. Do not edit.\n"
        '#include "data/records.hpp"\n\n'
        "namespace chemcache::data {\n\n"
    )
    return header + "\n".join(arrays) + "\n} // namespace chemcache::data\n"


def _glob(directory, extension):
    """The files in @p directory (recursively) with @p extension, sorted."""
    found = []
    for root, _, files in os.walk(directory):
        found.extend(
            os.path.join(root, f) for f in files if f.endswith(extension)
        )
    return sorted(found)


def main(argv=None):
    """Entry point. See the module docstring for the usage."""
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="kind", required=True)
    bases = sub.add_parser("bases", help="pack basis sets")
    bases.add_argument("basis_list")
    bases.add_argument("output")
    mols = sub.add_parser("molecules", help="pack molecules")
    mols.add_argument("molecule_dir")
    mols.add_argument("output")
    dens = sub.add_parser("densities", help="pack atomic density matrices")
    dens.add_argument("density_dir")
    dens.add_argument("basis_list")
    dens.add_argument("output")
    args = parser.parse_args(argv)

    if args.kind == "molecules":
        _bse()  # for the element symbols
        text = pack_molecules(_glob(args.molecule_dir, ".xyz"))
    else:
        bse = _bse()
        shipped = set(read_basis_list(args.basis_list))

        def get_basis(name):
            if name not in shipped:
                raise ValueError(f"{name} is not in {args.basis_list}")
            return bse.get_basis(name)

        if args.kind == "bases":
            text = pack_bases(read_basis_list(args.basis_list), get_basis)
        else:
            text = pack_densities(_glob(args.density_dir, ".dat"), get_basis)
    write_if_changed(args.output, text)


if __name__ == "__main__":
    main()
