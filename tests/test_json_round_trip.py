# SPDX-License-Identifier: CECILL-2.1
# Copyright (c) 2026 ESRF - the European Synchrotron
"""
JSON round trip of shadow4 objects (syned json, syned.util.json_tools).

Every concrete optical element is built with non-default values, inside its beamline element (with movements
when the element has them), written to json, reloaded and compared with the original:

* same class;
* same python code (to_python_code() lists every constructor argument, the coordinates and the movements);
* same traced beam (same input beam).

Sources: same class, same python code, same generated beam (fixed seed). Beamline: same python code and same
final beam. Known failures are marked xfail (strict): remove the mark when fixed.
"""
import io
import os
import contextlib
import inspect
import importlib
import tempfile
import warnings

import h5py
import numpy
import pytest

from syned.beamline.element_coordinates import ElementCoordinates
from syned.beamline.shape import Rectangle, Ellipse
from syned.util.json_tools import load_from_json_text

from shadow4.beamline.s4_beamline import S4Beamline
from shadow4.beamline.s4_beamline_element_movements import S4BeamlineElementMovements
from shadow4.sources.source_geometrical.source_geometrical import SourceGeometrical

OE = "shadow4.beamline.optical_elements."
GRAZING = 0.003
MOVEMENTS = dict(f_move=1, offset_x=1e-6, offset_y=2e-6, offset_z=-1e-6, rotation_x=1e-5, rotation_y=-2e-5, rotation_z=3e-5)
BOX = Rectangle(-5e-3, 5e-3, -0.1, 0.1)
CRYSTAL = dict(material="Si", miller_index_h=1, miller_index_k=1, miller_index_l=1, asymmetry_angle=0.0, thickness=0.010,
               f_central=True, f_phot_cent=0, phot_cent=8000.0, f_bragg_a=False, f_ext=0, material_constants_library_flag=1)
MOSAIC = dict(material="graphite", miller_index_h=0, miller_index_k=0, miller_index_l=2, thickness=0.002, f_central=True,
              f_phot_cent=0, phot_cent=8000.0, material_constants_library_flag=1, mosaicity_fwhm_deg=0.3)
MULTILAYER = dict(f_refl=4, structure="[B,W]x30+Si", period=30.0, Gamma=0.4)  # 4: xraylib
GRATING = dict(ruling=600000.0, ruling_coeff_linear=1.0, ruling_coeff_quadratic=0.5, order=-1, f_ruling=1)
COATING = dict(f_reflec=1, f_refl=5, coating_material="Rh", coating_density=12.4, coating_roughness=1e-10)


# ----------------------------------------------------------------------------------------------------------
# helpers
# ----------------------------------------------------------------------------------------------------------

def quiet(function, *args, **kwargs):
    with contextlib.redirect_stdout(io.StringIO()), warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return function(*args, **kwargs)


def oe_class(path):
    module, name = path.rsplit(".", 1)
    return getattr(importlib.import_module(OE + module), name)


def make_element(optical_element, coordinates, movements=True):
    """The beamline element of the optical element (class <OpticalElementClass>Element of the same module)."""
    module = importlib.import_module(type(optical_element).__module__)
    element_class = getattr(module, type(optical_element).__name__ + "Element")
    kwargs = dict(optical_element=optical_element, coordinates=coordinates)
    if movements and "movements" in inspect.signature(element_class.__init__).parameters:
        kwargs["movements"] = S4BeamlineElementMovements(**MOVEMENTS)
    return element_class(**kwargs)


def reflecting(p=10.0, q=5.0, grazing=GRAZING):
    angle = numpy.pi / 2 - grazing
    return ElementCoordinates(p=p, q=q, angle_radial=angle, angle_azimuthal=0.0, angle_radial_out=angle)


def normal(p=10.0, q=1.0):
    return ElementCoordinates(p=p, q=q, angle_radial=0.0, angle_azimuthal=0.0, angle_radial_out=numpy.pi)


def mesh_arrays():
    xx = numpy.linspace(-5e-3, 5e-3, 21)
    yy = numpy.linspace(-0.1, 0.1, 41)
    X, Y = numpy.meshgrid(xx, yy, indexing="ij")
    return xx, yy, 1e-7 * numpy.sin(2 * numpy.pi * Y / 0.05) * numpy.cos(2 * numpy.pi * X / 0.01)  # (nx, ny)


MESH_DIR = tempfile.mkdtemp(prefix="shadow4_json_test_")
MESH_FILE = os.path.join(MESH_DIR, "mesh.h5")
with h5py.File(MESH_FILE, "w") as f:
    _xx, _yy, _zz = mesh_arrays()
    f["/surface_file/X"], f["/surface_file/Y"], f["/surface_file/Z"] = _xx, _yy, _zz.T.copy()


def input_beam(nrays=500):
    source = SourceGeometrical(name="source", nrays=nrays, seed=5676561)
    source.set_spatial_type_gaussian(sigma_h=1e-5, sigma_v=5e-6)
    source.set_angular_distribution_gaussian(sigdix=1e-5, sigdiz=5e-6)
    source.set_energy_distribution_singleline(8000.0, unit="eV")
    return quiet(source.get_beam)


# ----------------------------------------------------------------------------------------------------------
# catalog: id -> function returning the beamline element (non-default values)
# ----------------------------------------------------------------------------------------------------------

def mirror(name, **kw):           return make_element(oe_class(name)(name="m1", boundary_shape=BOX, **COATING, **kw), reflecting())
def multilayer(name, **kw):       return make_element(oe_class(name)(name="ml1", boundary_shape=BOX, **MULTILAYER, **kw), reflecting(grazing=0.02))
def grating(name, **kw):          return make_element(oe_class(name)(name="g1", boundary_shape=BOX, **GRATING, **kw), reflecting(grazing=0.02))
def crystal(name, **kw):          return make_element(oe_class(name)(name="c1", **CRYSTAL, **kw), ElementCoordinates(p=10.0, q=2.0))
def mosaic(name, **kw):           return make_element(oe_class(name)(name="mc1", **MOSAIC, **kw), ElementCoordinates(p=10.0, q=2.0))

FOCUS   = dict(surface_calculation=0, p_focus=10.0, q_focus=5.0, grazing_angle=GRAZING)
FOCUS20 = dict(surface_calculation=0, p_focus=10.0, q_focus=5.0, grazing_angle=0.02)
CONIC   = [1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -20.0, 0.0]

ELEMENTS = {
    # mirrors
    "mirror_plane":        lambda: mirror("mirrors.s4_plane_mirror.S4PlaneMirror"),
    "mirror_sphere":       lambda: mirror("mirrors.s4_sphere_mirror.S4SphereMirror", is_cylinder=1, cylinder_direction=0, **FOCUS),
    "mirror_sphere_ext":   lambda: mirror("mirrors.s4_sphere_mirror.S4SphereMirror", surface_calculation=1, radius=3333.0, convexity=1),
    "mirror_ellipsoid":    lambda: mirror("mirrors.s4_ellipsoid_mirror.S4EllipsoidMirror", is_cylinder=1, **FOCUS),
    "mirror_hyperboloid":  lambda: mirror("mirrors.s4_hyperboloid_mirror.S4HyperboloidMirror", is_cylinder=1, **dict(FOCUS, q_focus=2.0)),
    "mirror_paraboloid":   lambda: mirror("mirrors.s4_paraboloid_mirror.S4ParaboloidMirror", at_infinity=1, is_cylinder=1, **FOCUS),
    "mirror_toroid":       lambda: mirror("mirrors.s4_toroid_mirror.S4ToroidMirror", **FOCUS),
    "mirror_conic":        lambda: mirror("mirrors.s4_conic_mirror.S4ConicMirror", conic_coefficients=CONIC),
    "mirror_mesh_arrays":  lambda: mirror("mirrors.s4_numerical_mesh_mirror.S4NumericalMeshMirror",
                                          **dict(zip(("xx", "yy", "zz"), mesh_arrays()[:2] + (mesh_arrays()[2].T,)))),  # zz: (ny, nx)
    "mirror_mesh_file":    lambda: mirror("mirrors.s4_numerical_mesh_mirror.S4NumericalMeshMirror", surface_data_file=MESH_FILE),
    "mirror_plus_mesh":    lambda: make_element(oe_class("mirrors.s4_additional_numerical_mesh_mirror.S4AdditionalNumericalMeshMirror")(
                               name="m+", ideal_mirror=oe_class("mirrors.s4_sphere_mirror.S4SphereMirror")(name="i", boundary_shape=BOX, **FOCUS),
                               numerical_mesh_mirror=oe_class("mirrors.s4_numerical_mesh_mirror.S4NumericalMeshMirror")(name="e", surface_data_file=MESH_FILE)),
                               reflecting()),
    # multilayers
    "multilayer_plane":       lambda: multilayer("multilayers.s4_plane_multilayer.S4PlaneMultilayer"),
    "multilayer_sphere":      lambda: multilayer("multilayers.s4_sphere_multilayer.S4SphereMultilayer", is_cylinder=1, **FOCUS20),
    "multilayer_ellipsoid":   lambda: multilayer("multilayers.s4_ellipsoid_multilayer.S4EllipsoidMultilayer", is_cylinder=1, **FOCUS20),
    "multilayer_hyperboloid": lambda: multilayer("multilayers.s4_hyperboloid_multilayer.S4HyperboloidMultilayer", is_cylinder=1, **dict(FOCUS20, q_focus=2.0)),
    "multilayer_paraboloid":  lambda: multilayer("multilayers.s4_paraboloid_multilayer.S4ParaboloidMultilayer", at_infinity=1, is_cylinder=1, **FOCUS20),
    "multilayer_toroid":      lambda: multilayer("multilayers.s4_toroid_multilayer.S4ToroidMultilayer", **FOCUS20),
    "multilayer_conic":       lambda: multilayer("multilayers.s4_conic_multilayer.S4ConicMultilayer", conic_coefficients=CONIC),
    "multilayer_mesh_file":   lambda: multilayer("multilayers.s4_numerical_mesh_multilayer.S4NumericalMeshMultilayer", surface_data_file=MESH_FILE),
    # gratings
    "grating_plane":       lambda: grating("gratings.s4_plane_grating.S4PlaneGrating"),
    "grating_sphere":      lambda: grating("gratings.s4_sphere_grating.S4SphereGrating", radius=250.0, is_cylinder=1, convexity=0),
    "grating_ellipsoid":   lambda: grating("gratings.s4_ellipsoid_grating.S4EllipsoidGrating", min_axis=0.4, maj_axis=15.0, pole_to_focus=10.0, is_cylinder=1),
    "grating_hyperboloid": lambda: grating("gratings.s4_hyperboloid_grating.S4HyperboloidGrating", min_axis=0.4, maj_axis=5.0, pole_to_focus=10.0, is_cylinder=1),
    "grating_paraboloid":  lambda: grating("gratings.s4_paraboloid_grating.S4ParaboloidGrating", at_infinity=1, parabola_parameter=0.2, pole_to_focus=10.0, is_cylinder=1),
    "grating_toroid":      lambda: grating("gratings.s4_toroid_grating.S4ToroidGrating", min_radius=0.3, maj_radius=300.0),
    "grating_conic":       lambda: grating("gratings.s4_conic_grating.S4ConicGrating", conic_coefficients=CONIC),
    "grating_mesh_file":   lambda: grating("gratings.s4_numerical_mesh_grating.S4NumericalMeshGrating", surface_data_file=MESH_FILE),
    # crystals
    "crystal_plane":       lambda: crystal("crystals.s4_plane_crystal.S4PlaneCrystal"),
    "crystal_sphere":      lambda: crystal("crystals.s4_sphere_crystal.S4SphereCrystal", radius=50.0, is_cylinder=1),
    "crystal_ellipsoid":   lambda: crystal("crystals.s4_ellipsoid_crystal.S4EllipsoidCrystal", min_axis=2.0, maj_axis=12.0, pole_to_focus=10.0, is_cylinder=1),
    "crystal_hyperboloid": lambda: crystal("crystals.s4_hyperboloid_crystal.S4HyperboloidCrystal", min_axis=2.0, maj_axis=4.0, pole_to_focus=10.0, is_cylinder=1),
    "crystal_paraboloid":  lambda: crystal("crystals.s4_paraboloid_crystal.S4ParaboloidCrystal", at_infinity=1, parabola_parameter=1.0, pole_to_focus=10.0, is_cylinder=1),
    "crystal_toroid":      lambda: crystal("crystals.s4_toroid_crystal.S4ToroidCrystal", min_radius=5.0, maj_radius=50.0),
    "crystal_conic":       lambda: crystal("crystals.s4_conic_crystal.S4ConicCrystal", conic_coefficients=CONIC),
    "crystal_mesh_file":   lambda: crystal("crystals.s4_numerical_mesh_crystal.S4NumericalMeshCrystal", surface_data_file=MESH_FILE),
    "phase_plate":         lambda: make_element(oe_class("phase_plate_crystals.s4_plane_phase_plate_crystal.S4PlanePhasePlateCrystal")(
                               name="pp", material="Diamond", miller_index_h=1, miller_index_k=1, miller_index_l=1, thickness=1e-4,
                               f_central=True, phot_cent=8000.0, f_detune=1, detune_angle=2e-5, material_constants_library_flag=1),
                               ElementCoordinates(p=10.0, q=2.0)),
    # mosaic crystals
    "mosaic_plane":        lambda: mosaic("mosaic_crystals.s4_plane_mosaic_crystal.S4PlaneMosaicCrystal"),
    "mosaic_sphere":       lambda: mosaic("mosaic_crystals.s4_sphere_mosaic_crystal.S4SphereMosaicCrystal", radius=50.0, is_cylinder=1),
    # refractors
    "interface":           lambda: make_element(oe_class("refractors.s4_conic_interface.S4ConicInterface")(
                               name="if", boundary_shape=Ellipse(-1e-3, 1e-3, -1e-3, 1e-3), material_object="vacuum", material_image="Be",
                               f_r_ind=0, r_ind_obj=1.0, r_ind_ima=1 - 5e-6, r_attenuation_obj=0.0, r_attenuation_ima=10.0,
                               conic_coefficients=[1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, -2e-3, 0.0]), normal()),
    "lens":                lambda: make_element(oe_class("refractors.s4_lens.S4Lens")(
                               name="lens", boundary_shape=Ellipse(-5e-4, 5e-4, -5e-4, 5e-4), thickness=3e-5, surface_shape=1,
                               convex_to_the_beam=0, cylinder_angle=1, ri_calculation_mode=0, refraction_index=1 - 5e-6,
                               attenuation_coefficient=50.0, radius=2e-4), normal()),
    "crl":                 lambda: make_element(oe_class("refractors.s4_crl.S4CRL")(
                               name="crl", n_lens=5, piling_thickness=2e-3, boundary_shape=Ellipse(-5e-4, 5e-4, -5e-4, 5e-4),
                               thickness=3e-5, surface_shape=1, ri_calculation_mode=0, refraction_index=1 - 5e-6,
                               attenuation_coefficient=50.0, radius=2e-4), normal()),
    "transfocator":        lambda: make_element(oe_class("refractors.s4_transfocator.S4Transfocator")(
                               name="tf", n_lens=[2, 3], piling_thickness=[2e-3, 2e-3], thickness=[3e-5, 3e-5], surface_shape=[1, 1],
                               convex_to_the_beam=[1, 1], cylinder_angle=[0, 0], ri_calculation_mode=[0, 0], prerefl_file=[None, None],
                               refraction_index=[1 - 5e-6, 1 - 5e-6], attenuation_coefficient=[50.0, 50.0], radius=[2e-4, 3e-4],
                               conic_coefficients1=[None, None], conic_coefficients2=[None, None], material=["", ""], density=[1.0, 1.0],
                               empty_space_after_last_interface=[0.1, 0.0]), normal()),
    # absorbers, ideal elements
    "screen_slit":         lambda: make_element(oe_class("absorbers.s4_screen.S4Screen")(
                               name="slit", boundary_shape=Rectangle(-2e-5, 3e-5, -1e-5, 1e-5), i_abs=0, i_stop=0), normal(p=5.0, q=0.0)),
    "screen_stop":         lambda: make_element(oe_class("absorbers.s4_screen.S4Screen")(
                               name="stop", boundary_shape=Rectangle(-2e-6, 2e-6, -1e-6, 1e-6), i_abs=0, i_stop=1), normal(p=5.0, q=0.0)),
    "empty":               lambda: make_element(oe_class("ideal_elements.s4_empty.S4Empty")(name="empty"),
                               ElementCoordinates(p=3.0, q=1.0, angle_radial=0.1, angle_azimuthal=0.2, angle_radial_out=0.3)),
    "beam_movement":       lambda: make_element(oe_class("ideal_elements.s4_beam_movement.S4BeamMovement")(
                               name="mv", apply_flag=1, translation_x=1e-6, translation_y=0.0, translation_z=2e-6,
                               rotation_x=1e-5, rotation_y=0.0, rotation_z=-1e-5), normal(p=0.0, q=0.0)),
    "ideal_lens":          lambda: make_element(oe_class("ideal_elements.s4_ideal_lens.S4IdealLens")(name="il", focal_x=5.0, focal_y=7.0), normal()),
    "super_ideal_lens":    lambda: make_element(oe_class("ideal_elements.s4_ideal_lens.S4SuperIdealLens")(
                               name="sil", focal_p_x=10.0, focal_p_y=11.0, focal_q_x=5.0, focal_q_y=6.0), normal()),
    "ideal_fzp":           lambda: make_element(oe_class("ideal_elements.s4_ideal_fzp.S4IdealFZP")(
                               name="fzp", focusing_direction=3, focal=0.5, nominal_wavelength=1.55e-10, diameter=2e-4), normal()),
}


def reload(obj):
    return quiet(load_from_json_text, quiet(obj.to_json))


def trace(element, beam):
    element.set_input_beam(beam.duplicate())
    return quiet(element.trace_beam)[0]


R_ARGS  = "constructor arguments not saved (kept in the private __inputs dict): python code differs"
R_TRACE = "reloaded element not rebuilt from its constructor arguments: traces differently"
R_MESH  = "numerical mesh (file name or arrays) not saved: reloaded element cannot trace"
R_PARAB = "paraboloid parameters not saved: reloaded element cannot trace (division by zero)"

# known failures (xfail, strict): remove an entry when it is fixed
XFAIL = {
    'code:mirror_plane':             R_ARGS,
    'code:mirror_sphere':            R_ARGS,
    'code:mirror_sphere_ext':        R_ARGS,
    'code:mirror_ellipsoid':         R_ARGS,
    'code:mirror_hyperboloid':       R_ARGS,
    'code:mirror_paraboloid':        R_ARGS,
    'code:mirror_toroid':            R_ARGS,
    'code:mirror_conic':             R_ARGS,
    'code:mirror_mesh_arrays':       R_ARGS,
    'code:mirror_mesh_file':         R_ARGS,
    'code:mirror_plus_mesh':         'ideal and mesh mirrors of S4AdditionalNumericalMeshMirror not saved',
    'code:multilayer_plane':         R_ARGS,
    'code:multilayer_sphere':        R_ARGS,
    'code:multilayer_ellipsoid':     R_ARGS,
    'code:multilayer_hyperboloid':   R_ARGS,
    'code:multilayer_paraboloid':    R_ARGS,
    'code:multilayer_toroid':        R_ARGS,
    'code:multilayer_conic':         R_ARGS,
    'code:multilayer_mesh_file':     R_ARGS,
    'code:grating_plane':            R_ARGS,
    'code:grating_sphere':           R_ARGS,
    'code:grating_ellipsoid':        R_ARGS,
    'code:grating_hyperboloid':      R_ARGS,
    'code:grating_paraboloid':       R_ARGS,
    'code:grating_toroid':           R_ARGS,
    'code:grating_conic':            R_ARGS,
    'code:grating_mesh_file':        R_ARGS,
    'code:crystal_plane':            R_ARGS,
    'code:crystal_sphere':           R_ARGS,
    'code:crystal_ellipsoid':        R_ARGS,
    'code:crystal_hyperboloid':      R_ARGS,
    'code:crystal_paraboloid':       R_ARGS,
    'code:crystal_toroid':           R_ARGS,
    'code:crystal_conic':            R_ARGS,
    'code:crystal_mesh_file':        R_ARGS,
    'code:phase_plate':              R_ARGS,
    'code:mosaic_plane':             R_ARGS,
    'code:mosaic_sphere':            R_ARGS,
    'code:interface':                R_ARGS,
    'code:lens':                     R_ARGS,
    'code:crl':                      R_ARGS,
    'code:transfocator':             R_ARGS,
    'code:screen_slit':              R_ARGS,
    'code:screen_stop':              R_ARGS,
    'code:beam_movement':            R_ARGS,
    'code:super_ideal_lens':         R_ARGS,
    'trace:mirror_plane':            R_TRACE,
    'trace:mirror_sphere':           R_TRACE,
    'trace:mirror_sphere_ext':       R_TRACE,
    'trace:mirror_ellipsoid':        R_TRACE,
    'trace:mirror_hyperboloid':      R_TRACE,
    'trace:mirror_paraboloid':       R_TRACE,
    'trace:mirror_toroid':           R_TRACE,
    'trace:mirror_conic':            R_TRACE,
    'trace:mirror_mesh_arrays':      R_MESH,
    'trace:mirror_mesh_file':        R_MESH,
    'trace:mirror_plus_mesh':        R_MESH,
    'trace:multilayer_plane':        R_TRACE,
    'trace:multilayer_sphere':       R_TRACE,
    'trace:multilayer_ellipsoid':    R_TRACE,
    'trace:multilayer_hyperboloid':  R_TRACE,
    'trace:multilayer_paraboloid':   R_TRACE,
    'trace:multilayer_toroid':       R_TRACE,
    'trace:multilayer_conic':        R_TRACE,
    'trace:multilayer_mesh_file':    R_MESH,
    'trace:grating_plane':           R_TRACE,
    'trace:grating_sphere':          R_TRACE,
    'trace:grating_ellipsoid':       R_TRACE,
    'trace:grating_hyperboloid':     R_TRACE,
    'trace:grating_paraboloid':      R_PARAB,
    'trace:grating_toroid':          R_TRACE,
    'trace:grating_conic':           R_TRACE,
    'trace:grating_mesh_file':       R_MESH,
    'trace:crystal_plane':           R_TRACE,
    'trace:crystal_sphere':          R_TRACE,
    'trace:crystal_ellipsoid':       R_TRACE,
    'trace:crystal_hyperboloid':     R_TRACE,
    'trace:crystal_paraboloid':      R_PARAB,
    'trace:crystal_toroid':          R_TRACE,
    'trace:crystal_conic':           R_TRACE,
    'trace:crystal_mesh_file':       R_MESH,
    'trace:phase_plate':             R_TRACE,
    'trace:mosaic_plane':            R_TRACE,
    'trace:mosaic_sphere':           R_TRACE,
    'trace:interface':               R_TRACE,
    'trace:lens':                    R_TRACE,
    'trace:crl':                     R_TRACE,
    'trace:transfocator':            R_TRACE,
    'trace:screen_stop':             R_TRACE,
    'trace:beam_movement':           R_TRACE,
    'trace:super_ideal_lens':        R_TRACE,
    'code:geometrical':              'SourceGeometrical: energy distribution, coherent_beam... not restored',
    'code:grid_polar':               R_ARGS,
    'beam:geometrical':              'SourceGeometrical: energy distribution, coherent_beam... not restored',
    'beam:grid_polar':               'SourceGridPolar constructor arguments not saved',
    'code:beamline':                 'beamline elements not rebuilt (see the element tests)',
    'run:beamline':                  'beamline elements not rebuilt (see the element tests)',
}


def cases(names):
    return [pytest.param(n, marks=pytest.mark.xfail(reason=XFAIL[n], strict=True)) if n in XFAIL else n for n in names]


@pytest.fixture(scope="module")
def beam():
    return input_beam()


# ----------------------------------------------------------------------------------------------------------
# optical elements
# ----------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", ELEMENTS.keys())
def test_element_class(name):
    element = quiet(ELEMENTS[name])
    assert type(reload(element)) is type(element)
    assert type(reload(element).get_optical_element()) is type(element.get_optical_element())


@pytest.mark.parametrize("name", cases(["code:" + n for n in ELEMENTS]))
def test_element_python_code(name):
    element = quiet(ELEMENTS[name.split(":")[1]])
    assert quiet(reload(element).to_python_code) == quiet(element.to_python_code)


@pytest.mark.parametrize("name", cases(["trace:" + n for n in ELEMENTS]))
def test_element_trace(name, beam):
    element = quiet(ELEMENTS[name.split(":")[1]])
    rays = trace(element, beam).rays
    reloaded = trace(reload(element), beam).rays
    numpy.testing.assert_allclose(reloaded, rays, rtol=1e-12, atol=1e-15, equal_nan=True)


# ----------------------------------------------------------------------------------------------------------
# sources
# ----------------------------------------------------------------------------------------------------------

def geometrical():
    source = SourceGeometrical(name="geo", nrays=800, seed=11223)
    source.set_spatial_type_ellipse(width=2e-5, height=1e-5)
    source.set_angular_distribution_uniform(hdiv1=-1e-5, hdiv2=2e-5, vdiv1=-5e-6, vdiv2=5e-6)
    source.set_energy_distribution_gaussian(center=9000.0, sigma=5.0, unit="eV")
    source.set_depth_distribution_gaussian(1e-3)
    source.set_polarization(polarization_degree=0.7, phase_diff=0.3, coherent_beam=1)
    return source


def electron_beam():
    from shadow4.sources.s4_electron_beam import S4ElectronBeam
    eb = S4ElectronBeam(energy_in_GeV=6.0, energy_spread=1e-3, current=0.2)
    eb.set_sigmas_all(sigma_x=3e-5, sigma_xp=4e-6, sigma_y=3.6e-6, sigma_yp=1.4e-6)
    return eb


def light_source(module_class, structure_class, **structure):
    module, name = module_class.rsplit(".", 1)
    smodule, sname = structure_class.rsplit(".", 1)
    magnetic_structure = getattr(importlib.import_module("shadow4.sources." + smodule), sname)(**structure)
    return getattr(importlib.import_module("shadow4.sources." + module), name)(
        name="ls", electron_beam=electron_beam(), magnetic_structure=magnetic_structure, nrays=400, seed=4455)


SOURCES = {
    "geometrical":     geometrical,
    "gaussian":        lambda: importlib.import_module("shadow4.sources.source_geometrical.source_gaussian").SourceGaussian(
                           name="g", nrays=600, seed=778, sigmaX=2e-6, sigmaY=1e-6, sigmaZ=3e-6, sigmaXprime=4e-6, sigmaZprime=5e-6,
                           real_space_center=[1e-6, 0.0, 2e-6], direction_space_center=[1e-6, 2e-6]),
    "grid_cartesian":  lambda: importlib.import_module("shadow4.sources.source_geometrical.source_grid_cartesian").SourceGridCartesian(
                           real_space_width=[1e-4, 1e-3, 2e-4], direction_space_width=[1e-5, 2e-5], real_space_points=[5, 3, 4],
                           direction_space_points=[2, 3], name="gc", wavelength=2e-10, polarization_degree=0.8),
    "grid_polar":      lambda: importlib.import_module("shadow4.sources.source_geometrical.source_grid_polar").SourceGridPolar(
                           real_space_width=[1e-4, 0.0, 2e-4], direction_space_width=[1e-5, 2e-5], real_space_points=[5, 8],
                           direction_space_points=[2, 3], name="gp", wavelength=2e-10, polarization_degree=0.8),
    "bending_magnet":  lambda: light_source("bending_magnet.s4_bending_magnet_light_source.S4BendingMagnetLightSource",
                                            "bending_magnet.s4_bending_magnet.S4BendingMagnet",
                                            radius=25.0, magnetic_field=0.8, length=0.05, emin=8000.0, emax=8100.0, ng_e=5, flag_emittance=1),
    "undulator_gaussian": lambda: light_source("undulator.s4_undulator_gaussian_light_source.S4UndulatorGaussianLightSource",
                                               "undulator.s4_undulator_gaussian.S4UndulatorGaussian",
                                               period_length=0.02, number_of_periods=100, photon_energy=10000.0, delta_e=10.0,
                                               ng_e=5, flag_emittance=1, harmonic_number=3),
    "undulator":       lambda: light_source("undulator.s4_undulator_light_source.S4UndulatorLightSource",
                                            "undulator.s4_undulator.S4Undulator",
                                            K_vertical=1.2, period_length=0.02, number_of_periods=50, emin=9000.0, emax=9100.0, ng_e=3,
                                            maxangle=3e-5, ng_t=11, ng_p=7, ng_j=10, flag_emittance=1),
    "wiggler":         lambda: light_source("wiggler.s4_wiggler_light_source.S4WigglerLightSource",
                                            "wiggler.s4_wiggler.S4Wiggler",
                                            magnetic_field_periodic=1, K_vertical=8.0, period_length=0.1, number_of_periods=5,
                                            emin=9000.0, emax=9100.0, ng_e=5, ng_j=11, flag_emittance=1),
}


@pytest.mark.parametrize("name", SOURCES.keys())
def test_source_class(name):
    source = quiet(SOURCES[name])
    assert type(reload(source)) is type(source)


@pytest.mark.parametrize("name", cases(["code:" + n for n in SOURCES]))
def test_source_python_code(name):
    source = quiet(SOURCES[name.split(":")[1]])
    assert quiet(reload(source).to_python_code) == quiet(source.to_python_code)


@pytest.mark.parametrize("name", cases(["beam:" + n for n in SOURCES]))
def test_source_beam(name):
    source = quiet(SOURCES[name.split(":")[1]])
    rays = quiet(source.get_beam).rays
    reloaded = quiet(reload(source).get_beam).rays
    numpy.testing.assert_allclose(reloaded, rays, rtol=1e-12, atol=1e-15, equal_nan=True)


# ----------------------------------------------------------------------------------------------------------
# beamline
# ----------------------------------------------------------------------------------------------------------

def beamline():
    bl = S4Beamline(light_source=geometrical())
    for name in ("screen_slit", "mirror_sphere", "ideal_lens"):
        bl.append_beamline_element(quiet(ELEMENTS[name]))
    return bl


@pytest.mark.parametrize("name", cases(["code:beamline"]))
def test_beamline_python_code(name):
    bl = beamline()
    assert quiet(reload(bl).to_python_code) == quiet(bl.to_python_code)


@pytest.mark.parametrize("name", cases(["run:beamline"]))
def test_beamline_run(name):
    bl = beamline()
    beam1 = quiet(bl.run_beamline)[0]
    beam2 = quiet(reload(bl).run_beamline)[0]
    numpy.testing.assert_allclose(beam2.rays, beam1.rays, rtol=1e-12, atol=1e-15, equal_nan=True)


# ----------------------------------------------------------------------------------------------------------
# not json: shadow4 fixes found by these tests
# ----------------------------------------------------------------------------------------------------------

@pytest.mark.parametrize("name", SOURCES.keys())
def test_source_python_code_runs(name):
    """The generated script runs and gives the same beam (SourceGaussian had none; grid sources had format bugs)."""
    source = quiet(SOURCES[name])
    namespace = {}
    quiet(exec, quiet(source.to_python_code), namespace)
    numpy.testing.assert_allclose(namespace["beam"].rays, quiet(source.get_beam).rays, rtol=1e-12, atol=1e-15, equal_nan=True)


@pytest.mark.parametrize("module_class", ["source_grid_polar.SourceGridPolar", "source_grid_cartesian.SourceGridCartesian"])
def test_grid_source_defaults(module_class):
    """Default grid sources give good rays (polar: direction center was [0,1,0]; cartesian: depth typo)."""
    module, name = module_class.split(".")
    source = getattr(importlib.import_module("shadow4.sources.source_geometrical." + module), name)()
    beam = quiet(source.get_beam)
    assert beam.get_number_of_rays(nolost=1) == beam.get_number_of_rays() > 0
    assert numpy.all(numpy.isfinite(beam.rays[:, 0:6]))
    assert numpy.all(beam.rays[:, 4] > 0.999)  # along the beam (Y)


def test_hyperboloid_mirror_coating(beam):
    """S4HyperboloidMirror passed dabax as coating_material: it could not trace with a coating."""
    element = quiet(ELEMENTS["mirror_hyperboloid"])
    assert element.get_optical_element()._coating == "Rh"
    traced = trace(element, beam)
    assert 0 < traced.get_intensity(nolost=1) < beam.get_intensity(nolost=1)
