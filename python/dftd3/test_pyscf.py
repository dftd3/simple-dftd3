# This file is part of s-dftd3.
# SPDX-Identifier: LGPL-3.0-or-later
#
# s-dftd3 is free software: you can redistribute it and/or modify it under
# the terms of the Lesser GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# s-dftd3 is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# Lesser GNU General Public License for more details.
#
# You should have received a copy of the Lesser GNU General Public License
# along with s-dftd3.  If not, see <https://www.gnu.org/licenses/>.

from typing import Optional

import numpy as np
import pytest
from pytest import approx, raises

try:
    import pyscf
    from pyscf import gto, scf, pbc
    import dftd3.pyscf as disp
except ModuleNotFoundError:
    pyscf = None


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("wrapper", ["energy", "grad", "hess"])
def test_d3_reset(wrapper: str) -> None:
    mol = gto.M(atom="He 0 0 0; He 0 0 2", verbose=0)
    mf = scf.RHF(mol)
    if wrapper == "energy":
        obj = disp.d3_energy(mf)
    elif wrapper == "grad":
        obj = disp.d3_grad(mf.nuc_grad_method())
    else:
        obj = disp.d3_hess(mf.Hessian())
    base = obj if wrapper == "energy" else obj.base

    assert obj.reset() is obj
    assert base.with_dftd3.mol is mol

    new_mol = mol.set_geom_("He 0 0 0; He 0 0 3", inplace=False)
    assert obj.reset(new_mol) is obj
    assert obj.mol is new_mol
    assert base.mol is new_mol
    assert base.with_dftd3.mol is new_mol
    assert base.with_dftd3.kernel()[0] == approx(
        disp.DFTD3Dispersion(new_mol).kernel()[0], abs=1.0e-14
    )

    assert obj.reset() is obj
    assert base.with_dftd3.mol is new_mol


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("gradient", [False, True])
def test_d3_scanner_reset(gradient: bool) -> None:
    mol = gto.M(atom="He 0 0 0; He 0 0 2", verbose=0)
    mf = disp.d3_energy(scf.RHF(mol))
    scanner = (mf.nuc_grad_method() if gradient else mf).as_scanner()

    for distance in [3, 4]:
        new_mol = mol.set_geom_(f"He 0 0 0; He 0 0 {distance}", inplace=False)
        result = scanner(new_mol)
        base = scanner.base if gradient else scanner
        assert base.with_dftd3.mol is new_mol

        reference = disp.d3_energy(scf.RHF(new_mol)).run()
        energy = result[0] if gradient else result
        assert energy == approx(reference.e_tot, abs=1.0e-10)
        if gradient:
            assert result[1] == approx(
                reference.nuc_grad_method().kernel(), abs=1.0e-10
            )


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_hessian_layout() -> None:
    """The dispersion hessian must use the pyscf (natm, natm, 3, 3) layout"""
    from dftd3.interface import DispersionModel, RationalDampingParam

    mol = gto.M(
        atom="""
             O  0.00000000  0.00000000 -0.73578586
             H  1.44183152  0.00000000  0.36789293
             H -1.44183152  0.00000000  0.36789293
             """,
        unit="Bohr",
    )

    d3 = disp.DFTD3Dispersion(mol, xc="PBE0", atm=True)
    hess = d3.hessian()

    assert hess.shape == (mol.natm, mol.natm, 3, 3)
    assert not np.isnan(hess).any()
    # hessian is symmetric under exchange of (atom, component) pairs
    assert hess == approx(hess.transpose(1, 0, 3, 2), abs=1.0e-12)

    model = DispersionModel(
        np.array([gto.charge(mol.atom_symbol(ia)) for ia in range(mol.natm)]),
        mol.atom_coords(),
    )
    ref = model.get_hessian(RationalDampingParam(method="pbe0", atm=True))["hessian"]
    assert hess == approx(
        ref.reshape(mol.natm, 3, mol.natm, 3).transpose(0, 2, 1, 3), abs=1.0e-14
    )


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_hessian_vs_findiff() -> None:
    """The dispersion hessian must match finite differences of the gradient"""
    step = 1.0e-5

    coords = np.array(
        [
            [+0.00000000, +0.00000000, -0.73578586],
            [+1.44183152, +0.00000000, +0.36789293],
            [-1.44183152, +0.00000000, +0.36789293],
        ]
    )
    symbols = ["O", "H", "H"]

    def make(xyz):
        return gto.M(
            atom=[(s, tuple(c)) for s, c in zip(symbols, xyz)],
            unit="Bohr",
        )

    hess = disp.DFTD3Dispersion(make(coords), xc="PBE0", atm=True).hessian()

    nat = len(symbols)
    numhess = np.zeros((nat, nat, 3, 3))
    for iat in range(nat):
        for ic in range(3):
            xyz = coords.copy()
            xyz[iat, ic] += step
            gr = disp.DFTD3Dispersion(make(xyz), xc="PBE0", atm=True).kernel()[1]
            xyz[iat, ic] -= 2 * step
            gl = disp.DFTD3Dispersion(make(xyz), xc="PBE0", atm=True).kernel()[1]
            numhess[iat, :, ic, :] = 0.5 * (gr - gl) / step

    assert hess == approx(numhess, abs=1.0e-6)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_hessian_method_wiring() -> None:
    """The dispersion contribution must reach the SCF hessian via hess_nuc"""
    mol = gto.M(
        atom="""
             O  0.00000000  0.00000000 -0.73578586
             H  1.44183152  0.00000000  0.36789293
             H -1.44183152  0.00000000  0.36789293
             """,
        unit="Bohr",
        basis="sto-3g",
    )

    mf = disp.d3_energy(scf.RHF(mol), method="pbe0").run()
    hobj = mf.Hessian()

    plain = scf.RHF(mol).run().Hessian()
    delta = hobj.hess_nuc(mol) - plain.hess_nuc(mol)
    expected = hobj.base.with_dftd3.hessian()

    assert delta == approx(expected, abs=1.0e-12)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_gcp_hessian_layout() -> None:
    """The counter-poise hessian must use the pyscf (natm, natm, 3, 3) layout"""
    from dftd3.interface import GeometricCounterpoise

    mol = gto.M(
        atom="""
             O  0.00000000  0.00000000 -0.73578586
             H  1.44183152  0.00000000  0.36789293
             H -1.44183152  0.00000000  0.36789293
             """,
        unit="Bohr",
    )

    gcp = disp.GeometricCounterpoiseCorrection(mol, "hf3c", "minix")
    hess = gcp.hessian()

    assert hess.shape == (mol.natm, mol.natm, 3, 3)
    assert not np.isnan(hess).any()
    # hessian is symmetric under exchange of (atom, component) pairs
    assert hess == approx(hess.transpose(1, 0, 3, 2), abs=1.0e-12)

    model = GeometricCounterpoise(
        np.array([gto.charge(mol.atom_symbol(ia)) for ia in range(mol.natm)]),
        mol.atom_coords(),
        method="hf3c",
        basis="minix",
    )
    ref = model.get_hessian()["hessian"]
    assert hess == approx(
        ref.reshape(mol.natm, 3, mol.natm, 3).transpose(0, 2, 1, 3), abs=1.0e-14
    )


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_gcp_hessian_vs_findiff() -> None:
    """The counter-poise hessian must match finite differences of the gradient"""
    step = 1.0e-5

    coords = np.array(
        [
            [+0.00000000, +0.00000000, -0.73578586],
            [+1.44183152, +0.00000000, +0.36789293],
            [-1.44183152, +0.00000000, +0.36789293],
        ]
    )
    symbols = ["O", "H", "H"]

    def make(xyz):
        return gto.M(
            atom=[(s, tuple(c)) for s, c in zip(symbols, xyz)],
            unit="Bohr",
        )

    hess = disp.GeometricCounterpoiseCorrection(make(coords), "hf3c", "minix").hessian()

    nat = len(symbols)
    numhess = np.zeros((nat, nat, 3, 3))
    for iat in range(nat):
        for ic in range(3):
            xyz = coords.copy()
            xyz[iat, ic] += step
            gr = disp.GeometricCounterpoiseCorrection(
                make(xyz), "hf3c", "minix"
            ).kernel()[1]
            xyz[iat, ic] -= 2 * step
            gl = disp.GeometricCounterpoiseCorrection(
                make(xyz), "hf3c", "minix"
            ).kernel()[1]
            numhess[iat, :, ic, :] = 0.5 * (gr - gl) / step

    assert hess == approx(numhess, abs=1.0e-6)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_gcp_hessian_method_wiring() -> None:
    """The counter-poise contribution must reach the SCF hessian via hess_nuc"""
    mol = gto.M(
        atom="""
             O  0.00000000  0.00000000 -0.73578586
             H  1.44183152  0.00000000  0.36789293
             H -1.44183152  0.00000000  0.36789293
             """,
        unit="Bohr",
        basis="sto-3g",
    )

    mf = disp.gcp_energy(scf.RHF(mol), method="hf3c", basis="minix").run()
    hobj = mf.Hessian()

    plain = scf.RHF(mol).run().Hessian()
    delta = hobj.hess_nuc(mol) - plain.hess_nuc(mol)
    expected = hobj.base.with_gcp.hessian()

    assert delta == approx(expected, abs=1.0e-12)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_energy_r2scan_d3() -> None:

    mol = gto.M(
        atom="""
             C   -0.755422531  -0.796459123  -1.023590391
             C    0.634274834  -0.880017014  -1.075233285
             C    1.406955202   0.199695367  -0.653144334
             C    0.798863737   1.361204515  -0.180597909
             C   -0.593166787   1.434312023  -0.133597923
             C   -1.376239198   0.359205222  -0.553258516
             I   -1.514344238   3.173268101   0.573601106
             H    1.110906949  -1.778801728  -1.440619836
             H    1.399172302   2.197767355   0.147412751
             H    2.486417780   0.142466525  -0.689380574
             H   -2.454252250   0.422581120  -0.512807958
             H   -1.362353593  -1.630564523  -1.348743149
             S   -3.112683203   6.289227834   1.226984439
             H   -4.328789697   5.797771251   0.973373089
             C   -2.689135032   6.703163830  -0.489062886
             H   -1.684433029   7.115457372  -0.460265708
             H   -2.683867206   5.816530502  -1.115183775
             H   -3.365330613   7.451201412  -0.890098894
             """
    )

    d3 = disp.DFTD3Dispersion(mol, xc="r2SCAN")
    assert d3.kernel()[0] == approx(-0.00578401192369041, abs=1.0e-7)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_energy_ewald() -> None:
    """The reciprocal space summation reproduces a converged real space sum."""

    cell = pbc.gto.Cell()
    cell.atom = """
        C 0.211665 0.423330 0.634995
        O 2.328315 1.481655 1.904985
        """
    cell.a = np.diag(np.full(3, 4.2333))
    cell.basis = "sto-3g"
    cell.build()

    truncated = disp.DFTD3Dispersion(cell, xc="PBE").kernel()[0]
    ewald = disp.DFTD3Dispersion(cell, xc="PBE", ewald={"kcut": 10.0}).kernel()[0]

    assert ewald != approx(truncated, abs=1.0e-6)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_energy_ewald_molecular() -> None:
    """A finite system has no reciprocal lattice to sum over."""

    mol = gto.M(atom="He 0 0 0; He 0 0 2")

    with raises(ValueError, match="Ewald summation"):
        disp.DFTD3Dispersion(mol, xc="PBE", ewald={}).kernel()


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("dimension", [0, 1, 2])
def test_energy_ewald_low_dimensional(dimension: int) -> None:
    """The reciprocal space summation needs periodicity in all directions."""

    cell = low_dimensional_cell(dimension, 20.0)

    with raises(ValueError, match="Ewald summation"):
        disp.DFTD3Dispersion(cell, xc="PBE", ewald={}).kernel()


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("atm", [True, False])
def test_energy_bp_d3zero(atm: bool) -> None:
    thr = 1e-9

    mol = gto.M(
        atom=[
            ("C", [-1.42754169820131, -1.50508961850828, -1.93430551124333]),
            ("C", [+1.19860572924150, -1.66299114873979, -2.03189643761298]),
            ("C", [+2.65876001301880, +0.37736955363609, -1.23426391650599]),
            ("C", [+1.50963368042358, +2.57230374419743, -0.34128058818180]),
            ("C", [-1.12092277855371, +2.71045691257517, -0.25246348639234]),
            ("C", [-2.60071517756218, +0.67879949508239, -1.04550707592673]),
            ("I", [-2.86169588073340, +5.99660765711210, +1.08394899986031]),
            ("H", [+2.09930989272956, -3.36144811062374, -2.72237695164263]),
            ("H", [+2.64405246349916, +4.15317840474646, +0.27856972788526]),
            ("H", [+4.69864865613751, +0.26922271535391, -1.30274048619151]),
            ("H", [-4.63786461351839, +0.79856258572808, -0.96906659938432]),
            ("H", [-2.57447518692275, -3.08132039046931, -2.54875517521577]),
            ("S", [-5.88211879210329, 11.88491819358157, +2.31866455902233]),
            ("H", [-8.18022701418703, 10.95619984550779, +1.83940856333092]),
            ("C", [-5.08172874482867, 12.66714386256482, -0.92419491629867]),
            ("H", [-3.18311711399702, 13.44626574330220, -0.86977613647871]),
            ("H", [-5.07177399637298, 10.99164969235585, -2.10739192258756]),
            ("H", [-6.35955320518616, 14.08073002965080, -1.68204314084441]),
        ],
        unit="bohr",
    )

    d3 = disp.DFTD3Dispersion(
        mol,
        param={
            "s6": 1.0,
            "s8": 1.683,
            "rs6": 1.139,
            "rs8": 1.0,
            "alp": 14.0,
            "s9": 1.0 if atm else 0.0,
        },
        version="d3zero",
    )
    ref = -0.01410721853585842 if atm else -0.014100267345314462

    assert approx(d3.kernel()[0], abs=thr) == ref


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("xc", ["b3lyp", "b3lypg", "b3lyp5", "b3lyp3"])
def test_energy_b3lyp_d3(xc: str) -> None:

    mol = gto.M(
        atom="""
             C   -0.755422531  -0.796459123  -1.023590391
             C    0.634274834  -0.880017014  -1.075233285
             C    1.406955202   0.199695367  -0.653144334
             C    0.798863737   1.361204515  -0.180597909
             C   -0.593166787   1.434312023  -0.133597923
             C   -1.376239198   0.359205222  -0.553258516
             I   -1.514344238   3.173268101   0.573601106
             H    1.110906949  -1.778801728  -1.440619836
             H    1.399172302   2.197767355   0.147412751
             H    2.486417780   0.142466525  -0.689380574
             H   -2.454252250   0.422581120  -0.512807958
             H   -1.362353593  -1.630564523  -1.348743149
             S   -3.112683203   6.289227834   1.226984439
             H   -4.328789697   5.797771251   0.973373089
             C   -2.689135032   6.703163830  -0.489062886
             H   -1.684433029   7.115457372  -0.460265708
             H   -2.683867206   5.816530502  -1.115183775
             H   -3.365330613   7.451201412  -0.890098894
             """
    )

    d3 = disp.DFTD3Dispersion(mol, xc=xc)
    assert d3.kernel()[0] == approx(-0.034889411100056264, abs=1.0e-7)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_gradient_b97m_d3() -> None:
    mol = gto.M(
        atom="""
             H    0.002144194   0.361043475   0.029799709
             C    0.015020592   0.274789738   1.107648016
             C    1.227632658   0.296655040   1.794629427
             C    1.243958826   0.183702791   3.183703934
             C    0.047958213   0.048915002   3.886484583
             C   -1.165135654   0.026954348   3.200213281
             C   -1.181832083   0.139828643   1.810376587
             H    2.155807907   0.399177037   1.249441585
             H    2.184979344   0.198598553   3.716170761
             H    0.060934662  -0.040672756   4.964014252
             H   -2.093220602  -0.078628959   3.745125056
             H   -2.122845437   0.123257119   1.277645797
             Br  -0.268325907  -3.194209024   1.994458950
             C    0.049999933  -5.089197474   1.929391171
             F    0.078949601  -5.512441335   0.671851563
             F    1.211983937  -5.383996300   2.498664481
             F   -0.909987405  -5.743747328   2.570721738
             """
    )
    ref = np.array(
        [
            [+7.13721248e-07, +2.19571763e-05, -3.77372946e-05],
            [+9.19838860e-07, +3.53459763e-05, -1.43306994e-06],
            [+7.43860881e-06, +3.78237447e-05, +8.46031238e-07],
            [+8.06120927e-06, +3.79834948e-05, +8.58427570e-06],
            [+1.16592466e-06, +3.62585085e-05, +1.16326308e-05],
            [-3.69381337e-06, +3.39047971e-05, +6.92483428e-06],
            [-3.05404225e-06, +3.29484247e-05, +1.80766271e-06],
            [+3.51228183e-05, +2.08136972e-05, -1.76546837e-05],
            [+3.49762054e-05, +1.66544908e-05, +2.14435772e-05],
            [+1.57516340e-06, +1.41373959e-05, +4.21574793e-05],
            [-3.35392428e-05, +1.49030766e-05, +2.29976305e-05],
            [-3.38817253e-05, +1.82002569e-05, -1.72487448e-05],
            [-2.15610724e-05, -1.87935101e-04, -3.02815495e-05],
            [+1.27580963e-06, -5.96841724e-05, -5.99713166e-06],
            [+9.01173808e-07, -2.23010304e-05, -7.96228701e-06],
            [+7.42062176e-06, -2.79631452e-05, +7.03703317e-07],
            [-3.84119900e-06, -2.30475903e-05, +1.21693625e-06],
        ]
    )

    d3 = disp.DFTD3Dispersion(mol, xc="r2SCAN")
    assert d3.kernel()[1] == approx(ref, abs=1.0e-7)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("method", ["hf", None])
def test_energy_hf(method: Optional[str]) -> None:
    mol = gto.M(
        atom="""
             N  -1.57871857  -0.04661102   0.00000000
             N   1.57871857   0.04661102   0.00000000
             H  -2.15862174   0.13639605   0.80956529
             H  -0.84947130   0.65819321   0.00000000
             H  -2.15862174   0.13639605  -0.80956529
             H   2.15862174  -0.13639605  -0.80956529
             H   0.84947130  -0.65819321   0.00000000
             H   2.15862174  -0.13639605   0.80956529
             """
    )
    mf = disp.d3_energy(scf.RHF(mol), method=method)
    assert mf.kernel() == approx(-110.93260361702605, abs=1.0e-8)
    assert "dispersion" in mf.scf_summary


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_gradient_hf():
    mol = gto.M(
        atom="""
             O  -1.65542061  -0.12330038   0.00000000
             O   1.24621244   0.10268870   0.00000000
             H  -0.70409026   0.03193167   0.00000000
             H  -2.03867273   0.75372294   0.00000000
             H   1.57598558  -0.38252146  -0.75856129
             H   1.57598558  -0.38252146   0.75856129
             """
    )
    ref = np.array(
        [
            [+1.71886976e-02, +5.06606246e-02, +3.88042826e-16],
            [+3.83596853e-02, -4.59057549e-02, -1.90819582e-16],
            [-3.13133974e-02, -1.25865676e-02, -2.79182059e-16],
            [+6.67057892e-03, -3.80501872e-02, -9.99808574e-17],
            [-1.54527822e-02, +2.29409425e-02, +2.15141991e-02],
            [-1.54527822e-02, +2.29409425e-02, -2.15141991e-02],
        ]
    )
    grad = disp.d3_energy(scf.RHF(mol)).run().nuc_grad_method()
    assert grad.kernel() == approx(ref, abs=1.0e-7)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_issue_gh73() -> None:
    mol = gto.M(
        atom="""
             O  -1.6256  -0.0413   0.3705
             H  -0.7061  -0.0938   0.0934
             H  -2.0618  -0.7328  -0.1359
             """,
        basis="def2-tzvp",
    )

    pmol = pbc.gto.M(
        atom="""
             O  -1.6256  -0.0413   0.3705
             H  -0.7061  -0.0938   0.0934
             H  -2.0618  -0.7328  -0.1359
             """,
        basis="def2-tzvp",
        a=[[3, 0, 0], [0, 3, 0], [0, 0, 3]],
    )

    xc = "pbe"

    e_mol_disp = disp.DFTD3Dispersion(mol, xc=xc, version="d3bj").kernel()[0]
    e_pbc_disp = disp.DFTD3Dispersion(pmol, xc=xc, version="d3bj").kernel()[0]

    assert e_mol_disp != e_pbc_disp


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
def test_pbc_interface() -> None:

    cell = pbc.gto.M(
        atom="Ne 0. 0. 0.",
        basis="def2-tzvp",
        a=4.5
        * np.asarray([[0.0 if i == j else 0.5 for j in range(3)] for i in range(3)]),
        verbose=0,
    )
    cell.build()

    energy, grad, stress = disp.DFTD3Dispersion(cell, xc="pbe", version="d3bj").kernel()

    assert np.allclose(-0.00067729, energy, atol=1e-6)
    assert np.allclose(grad, np.zeros((1, 3)), atol=1e-6)
    assert np.allclose(
        [
            [8.60843350e-04, -1.07189036e-19, 4.98104900e-20],
            [-1.07642383e-19, 8.60843350e-04, -5.51638996e-20],
            [4.97012764e-20, -5.52101958e-20, 8.60843350e-04],
        ],
        stress,
        atol=1e-6,
    )
    assert np.allclose(stress.T, stress, atol=1e-6)


def low_dimensional_cell(dimension: int, length: float) -> "pbc.gto.Cell":
    """H2 along z, `length` is the lattice vector of the non-periodic directions"""

    return pbc.gto.M(
        atom="H 0 0 -0.9; H 0 0 0.9",
        basis="sto-3g",
        a=np.diag([4.0 if i < dimension else length for i in range(3)]),
        unit="B",
        dimension=dimension,
        low_dim_ft_type="inf_vacuum" if dimension < 2 else None,
        verbose=0,
    )


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("dimension", [0, 1, 2])
def test_low_dimensional_energy(dimension: int) -> None:
    """Lattice vectors of the non-periodic directions do not change the energy"""

    # shorter than the molecule, as in the low-dimensional examples of PySCF
    short = low_dimensional_cell(dimension, 1.0)
    # images are outside of the realspace cutoff, even if treated as periodic
    long = low_dimensional_cell(dimension, 200.0)

    energy, grad = disp.DFTD3Dispersion(short, xc="PBE").kernel()[:2]
    ref, ref_grad = disp.DFTD3Dispersion(long, xc="PBE").kernel()[:2]

    assert energy == approx(ref, abs=1.0e-10)
    assert grad == approx(ref_grad, abs=1.0e-10)

    if dimension == 0:
        mol = disp.DFTD3Dispersion(short.to_mol(), xc="PBE").kernel()[0]
        assert energy == approx(mol, abs=1.0e-10)


@pytest.mark.skipif(pyscf is None, reason="requires pyscf")
@pytest.mark.parametrize("dimension", [0, 1, 2])
def test_low_dimensional_gcp(dimension: int) -> None:
    """Lattice vectors of the non-periodic directions do not change the energy"""

    short = low_dimensional_cell(dimension, 1.0)
    long = low_dimensional_cell(dimension, 200.0)

    energy = disp.GeometricCounterpoiseCorrection(short, "hf3c", "minix").kernel()[0]
    ref = disp.GeometricCounterpoiseCorrection(long, "hf3c", "minix").kernel()[0]

    assert energy == approx(ref, abs=1.0e-10)
