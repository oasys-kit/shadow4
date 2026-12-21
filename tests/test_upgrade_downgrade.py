# SPDX-License-Identifier: CECILL-2.1
# Copyright (c) 2026 ESRF - the European Synchrotron
"""
Plain syned <-> shadow4: shadow4.tools.json_upgrade and syned.util.downgrade.

Each syned object of the catalog is upgraded (a shadow4 object, not a placeholder, that traces) and downgraded
again: the result is the original syned object (same json).
"""
import io
import contextlib
import json
import warnings

import numpy
import pytest

from syned.beamline.beamline import Beamline
from syned.beamline.beamline_element import BeamlineElement
from syned.beamline.element_coordinates import ElementCoordinates
from syned.beamline.shape import (Rectangle, Ellipse, Plane, Sphere, SphericalCylinder, Ellipsoid, EllipticalCylinder,
                                  Hyperboloid, HyperbolicCylinder, Paraboloid, ParabolicCylinder, Toroid, Conic,
                                  NumericalMesh, Convexity, Direction, Side)
from syned.beamline.optical_elements.ideal_elements.screen import Screen
from syned.beamline.optical_elements.ideal_elements.ideal_lens import IdealLens
from syned.beamline.optical_elements.ideal_elements.ideal_fzp import IdealFZP
from syned.beamline.optical_elements.absorbers.slit import Slit
from syned.beamline.optical_elements.absorbers.beam_stopper import BeamStopper
from syned.beamline.optical_elements.absorbers.filter import Filter
from syned.beamline.optical_elements.absorbers.filter_with_density import FilterWithDensity
from syned.beamline.optical_elements.mirrors.mirror import Mirror
from syned.beamline.optical_elements.crystals.crystal import Crystal, DiffractionGeometry
from syned.beamline.optical_elements.gratings.grating import Grating, GratingVLS
from syned.beamline.optical_elements.multilayers.multilayer import Multilayer
from syned.beamline.optical_elements.refractors.lens import Lens
from syned.beamline.optical_elements.refractors.crl import CRL
from syned.storage_ring.light_source import LightSource
from syned.storage_ring.electron_beam import ElectronBeam
from syned.storage_ring.empty_light_source import EmptyLightSource
from syned.storage_ring.magnetic_structures.bending_magnet import BendingMagnet
from syned.storage_ring.magnetic_structures.undulator import Undulator
from syned.storage_ring.magnetic_structures.wiggler import Wiggler
from syned.util.downgrade import downgrade

from shadow4.tools.json_upgrade import upgrade, material_density
from shadow4.beamline.optical_elements.absorbers.s4_screen import S4Screen
from shadow4.sources.source_geometrical.source_geometrical import SourceGeometrical


def quiet(function, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return function(*args, **kwargs)


def json_of(obj):
    """The json dictionary; a mesh without file has surface_data_file "" in shadow4 and None in syned: same."""
    def normalize(value):
        if isinstance(value, dict):
            return {k: ("" if k == "surface_data_file" and v is None else normalize(v)) for k, v in value.items()}
        if isinstance(value, list): return [normalize(v) for v in value]
        return value
    d = normalize(json.loads(obj.to_json()))
    d.pop("SYNED_JSON_VERSION", None)
    return d


GRAZING = 0.003
BOX = Rectangle(-5e-3, 5e-3, -0.1, 0.1)
CONIC = [1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -20.0, 0.0]
XX = numpy.linspace(-5e-3, 5e-3, 11)
YY = numpy.linspace(-0.1, 0.1, 21)
ZZ = 1e-8 * numpy.outer(numpy.ones_like(YY), XX)  # (ny, nx)


def reflecting(grazing=GRAZING):
    return ElementCoordinates(p=10.0, q=5.0, angle_radial=numpy.pi / 2 - grazing, angle_azimuthal=0.0,
                              angle_radial_out=numpy.pi / 2 - grazing)


def normal():
    return ElementCoordinates(p=10.0, q=1.0, angle_radial=0.0, angle_azimuthal=0.0, angle_radial_out=numpy.pi)


SHAPES = {
    "plane":       Plane(),
    "sphere":      Sphere(radius=3333.0, convexity=Convexity.UPWARD),
    "sphere_cyl":  SphericalCylinder(radius=3333.0, convexity=Convexity.UPWARD, cylinder_direction=Direction.TANGENTIAL),
    "ellipsoid":   Ellipsoid(min_axis=0.1, maj_axis=15.0, p_focus=10.0, convexity=Convexity.UPWARD),
    "ellipse_cyl": EllipticalCylinder(min_axis=0.1, maj_axis=15.0, p_focus=10.0, convexity=Convexity.UPWARD,
                                      cylinder_direction=Direction.TANGENTIAL),
    "hyperboloid": Hyperboloid(min_axis=0.04, maj_axis=5.0, p_focus=10.0, convexity=Convexity.UPWARD),
    "hyperb_cyl":  HyperbolicCylinder(min_axis=0.04, maj_axis=5.0, p_focus=10.0, convexity=Convexity.UPWARD,
                                      cylinder_direction=Direction.TANGENTIAL),
    "paraboloid":  Paraboloid(parabola_parameter=0.0004, at_infinity=Side.SOURCE, pole_to_focus=10.0, convexity=Convexity.UPWARD),
    "parab_cyl":   ParabolicCylinder(parabola_parameter=0.0004, at_infinity=Side.SOURCE, pole_to_focus=10.0,
                                     convexity=Convexity.UPWARD, cylinder_direction=Direction.TANGENTIAL),
    "toroid":      Toroid(min_radius=0.3, maj_radius=3333.0),
    "conic":       Conic(conic_coefficients=CONIC),
    "mesh":        NumericalMesh(xx=XX, yy=YY, zz=ZZ),
}

ELEMENTS = {}
for _name, _shape in SHAPES.items():
    ELEMENTS["mirror_" + _name] = lambda s=_shape: BeamlineElement(
        Mirror(name="m1", surface_shape=s, boundary_shape=BOX, coating="Rh"), reflecting())
    ELEMENTS["grating_" + _name] = lambda s=_shape: BeamlineElement(
        GratingVLS(name="g1", surface_shape=s, boundary_shape=BOX, ruling=600000.0, ruling_coeff_linear=1.0), reflecting(0.02))
    ELEMENTS["multilayer_" + _name] = lambda s=_shape: BeamlineElement(
        Multilayer(name="ml", surface_shape=s, boundary_shape=BOX, structure="[B,W]x30+Si", period=30.0, Gamma=0.4), reflecting(0.02))
    ELEMENTS["crystal_" + _name] = lambda s=_shape: BeamlineElement(
        Crystal(name="c1", surface_shape=s, boundary_shape=BOX, material="Si", diffraction_geometry=DiffractionGeometry.BRAGG,
                miller_index_h=1, miller_index_k=1, miller_index_l=1, asymmetry_angle=0.0, thickness=0.01),
        ElementCoordinates(p=10.0, q=2.0, angle_radial=numpy.pi / 2 - 0.2473, angle_azimuthal=0.0,
                           angle_radial_out=numpy.pi / 2 - 0.2473))
ELEMENTS.update({
    "grating_plain": lambda: BeamlineElement(Grating(name="g0", surface_shape=Plane(), boundary_shape=BOX, ruling=600000.0),
                                             reflecting(0.02)),
    "screen":       lambda: BeamlineElement(Screen(name="screen"), normal()),
    "slit":         lambda: BeamlineElement(Slit(name="slit", boundary_shape=Rectangle(-2e-5, 3e-5, -1e-5, 1e-5)), normal()),
    "beam_stopper": lambda: BeamlineElement(BeamStopper(name="stop", boundary_shape=Ellipse(-1e-6, 1e-6, -1e-6, 1e-6)), normal()),
    "filter":       lambda: BeamlineElement(Filter(name="filter", material="Be", thickness=1e-3), normal()),
    "filter_density": lambda: BeamlineElement(FilterWithDensity(name="filter2", material="C", thickness=1e-4, density=3.5), normal()),
    "ideal_lens":   lambda: BeamlineElement(IdealLens(name="il", focal_x=5.0, focal_y=7.0), normal()),
    "ideal_fzp":    lambda: BeamlineElement(IdealFZP(name="fzp", focusing_direction=3, focal=0.5, nominal_wavelength=1.55e-10,
                                                     diameter=2e-4), normal()),
    "lens":         lambda: BeamlineElement(Lens(name="lens", boundary_shape=Ellipse(-5e-4, 5e-4, -5e-4, 5e-4),
                                                 surface_shape1=Conic([1, 1, 0, 0, 0, 0, 0, 0, -4e-4, 0]),
                                                 surface_shape2=Conic([1, 1, 0, 0, 0, 0, 0, 0, 4e-4, 0]),
                                                 material="Be", thickness=3e-5), normal()),
    "crl":          lambda: BeamlineElement(CRL(name="crl", n_lens=5, boundary_shape=Ellipse(-5e-4, 5e-4, -5e-4, 5e-4),
                                                surface_shape1=Conic([1, 1, 0, 0, 0, 0, 0, 0, -4e-4, 0]),
                                                surface_shape2=Conic([1, 1, 0, 0, 0, 0, 0, 0, 4e-4, 0]),
                                                material="Be", thickness=3e-5, piling_thickness=2e-3), normal()),
})


def electron_beam():
    eb = ElectronBeam(energy_in_GeV=6.0, energy_spread=1e-3, current=0.2)
    eb.set_sigmas_all(sigma_x=3e-5, sigma_xp=4e-6, sigma_y=3.6e-6, sigma_yp=1.4e-6)
    return eb


SOURCES = {
    "bending_magnet": lambda: LightSource(name="BM", electron_beam=electron_beam(),
                                          magnetic_structure=BendingMagnet(radius=25.0, magnetic_field=0.8, length=0.05)),
    "undulator":      lambda: LightSource(name="U42", electron_beam=electron_beam(),
                                          magnetic_structure=Undulator(K_vertical=1.2, period_length=0.042, number_of_periods=40)),
    "wiggler":        lambda: LightSource(name="W", electron_beam=electron_beam(),
                                          magnetic_structure=Wiggler(K_vertical=8.0, period_length=0.1, number_of_periods=5)),
    "empty":          lambda: EmptyLightSource(name="nothing"),
}

# not given back by the downgrade (xfail, strict)
KNOWN = {"grating_plain": "a plain syned Grating becomes S4PlaneGrating, a GratingVLS: downgraded to GratingVLS"}


def cases(names):
    return [pytest.param(n, marks=pytest.mark.xfail(reason=KNOWN[n], strict=True)) if n in KNOWN else n for n in names]


@pytest.fixture(scope="module")
def beam():
    source = SourceGeometrical(name="source", nrays=200, seed=5676561)
    source.set_spatial_type_gaussian(sigma_h=1e-5, sigma_v=5e-6)
    source.set_angular_distribution_gaussian(sigdix=1e-5, sigdiz=5e-6)
    source.set_energy_distribution_singleline(8000.0, unit="eV")
    return quiet(source.get_beam)


@pytest.mark.parametrize("name", cases(ELEMENTS.keys()))
def test_element_upgrade_downgrade(name, beam):
    syned_element = ELEMENTS[name]()
    shadow4_element, report = quiet(upgrade, syned_element)
    optical_element = shadow4_element.get_optical_element()
    assert type(optical_element).__module__.startswith("shadow4"), report
    assert not any("replaced by an S4Screen" in line for line in report), report
    if not isinstance(syned_element.get_optical_element(), (Screen, Slit, BeamStopper, Filter)):
        assert not isinstance(optical_element, S4Screen), report

    shadow4_element.set_input_beam(beam.duplicate())  # it traces
    quiet(shadow4_element.trace_beam)

    plain, _ = downgrade(shadow4_element)
    assert json_of(plain) == json_of(syned_element)


@pytest.mark.parametrize("name", SOURCES.keys())
def test_source_upgrade_downgrade(name):
    syned_source = SOURCES[name]()
    shadow4_source, report = quiet(upgrade, syned_source, light_source_parameters={"nrays": 100, "seed": 1234})
    if name != "empty":
        assert type(shadow4_source).__module__.startswith("shadow4"), report
        assert quiet(shadow4_source.get_beam).get_number_of_rays() == 100
    plain, _ = downgrade(shadow4_source)
    assert json_of(plain) == json_of(syned_source)


def test_beamline_upgrade_downgrade():
    beamline = Beamline(light_source=SOURCES["bending_magnet"]())
    for name in ("slit", "mirror_sphere", "ideal_lens"):
        beamline.append_beamline_element(ELEMENTS[name]())
    shadow4_beamline, report = quiet(upgrade, beamline, light_source_parameters={"nrays": 200})
    beam, _ = quiet(shadow4_beamline.run_beamline)
    assert beam.get_number_of_rays() == 200
    plain, _ = downgrade(shadow4_beamline)
    assert json_of(plain) == json_of(beamline)


def test_downgrade_report_screen_and_movements():
    from shadow4.beamline.optical_elements.absorbers.s4_screen import S4ScreenElement
    from shadow4.beamline.optical_elements.mirrors.s4_plane_mirror import S4PlaneMirror, S4PlaneMirrorElement
    from shadow4.beamline.s4_beamline_element_movements import S4BeamlineElementMovements
    for i_stop, syned_class in ((0, Slit), (1, BeamStopper)):
        element = S4ScreenElement(optical_element=S4Screen(name="s", boundary_shape=Rectangle(-1e-5, 1e-5, -1e-5, 1e-5),
                                                           i_stop=i_stop), coordinates=normal())
        assert type(downgrade(element)[0].get_optical_element()) is syned_class
    assert type(downgrade(S4Screen(name="s"))[0]) is Screen
    element = S4PlaneMirrorElement(optical_element=S4PlaneMirror(name="m"), coordinates=reflecting(),
                                   movements=S4BeamlineElementMovements(f_move=1, offset_x=1e-6))
    plain, report = downgrade(element)
    assert any("movements" in line for line in report), report


def test_material_density():
    assert abs(material_density("Be") - 1.85) < 0.01
    assert material_density("not a material") is None
