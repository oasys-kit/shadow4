"""
Upgrade: convert plain syned objects (e.g. read from a syned json file) into shadow4 objects that can be traced.
The inverse is syned.util.downgrade.

    syned                               shadow4
    LightSource + BendingMagnet         S4BendingMagnetLightSource   (photon energies, rays from arguments)
    LightSource + Undulator             S4UndulatorLightSource       (idem; default energy: resonance)
    LightSource + Wiggler               S4WigglerLightSource         (idem)
    ElectronBeam                        S4ElectronBeam
    Screen                              S4Screen
    Slit, BeamStopper                   S4Screen (aperture, stop)
    Filter, FilterWithDensity           S4Screen (absorption with dabax)
    IdealLens                           S4IdealLens
    IdealFZP                            S4IdealFZP
    Mirror, Crystal (Bragg), Grating,   S4<Shape><Family>: shape from the surface shape (Plane, Sphere, Ellipsoid,
    GratingVLS, Multilayer              Hyperboloid, Paraboloid, Toroid, Conic, NumericalMesh; cylinders included),
                                        defined with its syned parameters (external calculation)
    Lens, CRL (Conic surfaces)          S4Lens, S4CRL
    anything else                       S4Screen placeholder (same name, reported)

The syned description is kept, so upgrade followed by downgrade gives back the original for the supported
classes. Objects that are already shadow4 objects are kept. Parameters that are not in syned are set to
defaults and reported: reflectivities, absorption and refraction indices are calculated with dabax (the default
DabaxXraylib library; densities also from dabax; xraylib is optional in OASYS2): mirror coating, filter and lens
materials, crystals (for the photon energy of the coordinates, f_central=0) and multilayers; gratings use the order
given in the arguments.

Command line:

    python -m shadow4.tools.json_upgrade in.json out.json [--nrays 5000] [--seed 5676561] [--photon-energy 10000]
"""
import argparse
import importlib
import inspect
import sys

from syned.syned_object import SynedObject
from syned.beamline.beamline import Beamline
from syned.beamline.beamline_element import BeamlineElement
from syned.beamline.element_coordinates import ElementCoordinates
from syned.beamline.shape import (Plane, Sphere, SphericalCylinder, Ellipsoid, EllipticalCylinder, Hyperboloid,
                                  HyperbolicCylinder, Paraboloid, ParabolicCylinder, Toroid, Conic, NumericalMesh,
                                  Cylinder)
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
from syned.storage_ring.magnetic_structures.bending_magnet import BendingMagnet
from syned.storage_ring.magnetic_structures.undulator import Undulator
from syned.storage_ring.magnetic_structures.wiggler import Wiggler
from syned.util.json_tools import load_from_json_file

from shadow4.beamline.s4_beamline import S4Beamline
from shadow4.beamline.optical_elements.absorbers.s4_screen import S4Screen, S4ScreenElement

OPTICAL_ELEMENTS = "shadow4.beamline.optical_elements."
DEFAULT_LIGHT_SOURCE_PARAMETERS = {"nrays": 5000, "seed": 5676561, "photon_energy": None, "grating_order": -1}


def _is_shadow4(obj):
    return type(obj).__module__.split(".")[0] == "shadow4"


_DABAX = None


def _dabax():
    global _DABAX
    if _DABAX is None:
        from dabax.dabax_xraylib import DabaxXraylib
        _DABAX = DabaxXraylib()
    return _DABAX


def material_density(material):
    """Density (g/cm3) of an element symbol or a NIST compound name, from dabax; None if unknown."""
    if not material: return None
    try:
        return float(_dabax().ElementDensity(_dabax().SymbolToAtomicNumber(material)))
    except Exception:
        pass
    try:
        return float(_dabax().GetCompoundDataNISTByName(material)["density"])
    except Exception:
        return None


def _element_class(optical_element_class):
    """The beamline element class of a shadow4 optical element class (S4Xxx -> S4XxxElement, same module)."""
    return getattr(importlib.import_module(optical_element_class.__module__), optical_element_class.__name__ + "Element")


def _create(cls, **kwargs):
    """cls(**kwargs) with the arguments accepted by the constructor of cls."""
    parameters = inspect.signature(cls.__init__).parameters
    return cls(**{k: v for k, v in kwargs.items() if k in parameters})


def _placeholder(optical_element, report, why):
    report.append("%s '%s': %s, replaced by an S4Screen" % (type(optical_element).__name__, optical_element.get_name(), why))
    return S4Screen(name=optical_element.get_name())


#
# surfaces: syned shape -> shadow4 class name and its constructor arguments (external calculation)
#
def _shape_arguments(shape):
    """Returns (shadow4 shape name, arguments) for a syned surface shape, or (None, None) if not supported."""
    cylinder = {"is_cylinder": 0}
    if isinstance(shape, Cylinder):
        cylinder = {"is_cylinder": 1, "cylinder_direction": shape.get_cylinder_direction()}

    if shape is None or type(shape) is Plane:
        return "Plane", {}
    if isinstance(shape, Sphere):  # also SphericalCylinder
        return "Sphere", dict(cylinder, radius=shape.get_radius(), convexity=shape.get_convexity(), surface_calculation=1)
    if isinstance(shape, (Ellipsoid, Hyperboloid)):  # also the cylinders
        name = "Ellipsoid" if isinstance(shape, Ellipsoid) else "Hyperboloid"
        return name, dict(cylinder, min_axis=shape._min_axis, maj_axis=shape._maj_axis, pole_to_focus=shape._p_focus,
                          convexity=shape.get_convexity(), surface_calculation=1)
    if isinstance(shape, Paraboloid):
        return "Paraboloid", dict(cylinder, parabola_parameter=shape._parabola_parameter, at_infinity=shape._at_infinity,
                                  pole_to_focus=shape._pole_to_focus, convexity=shape.get_convexity(), surface_calculation=1)
    if isinstance(shape, Toroid):
        return "Toroid", dict(min_radius=shape._min_radius, maj_radius=shape._maj_radius, surface_calculation=1)
    if isinstance(shape, Conic):
        return "Conic", dict(conic_coefficients=list(shape.get_conic_coefficients()))
    if isinstance(shape, NumericalMesh):
        if shape._surface_data_file:
            return "NumericalMesh", dict(surface_data_file=shape._surface_data_file)
        return "NumericalMesh", dict(xx=shape._xx, yy=shape._yy, zz=shape._zz)
    return None, None


def _surface_class(shape_name, family):
    """shadow4 class for a shape and a family: ("Sphere", "Mirror") -> S4SphereMirror."""
    module_shape = {"NumericalMesh": "numerical_mesh"}.get(shape_name, shape_name.lower())
    module = "%s%ss.s4_%s_%s" % (OPTICAL_ELEMENTS, family.lower(), module_shape, family.lower())
    try:
        return getattr(importlib.import_module(module), "S4%s%s" % (shape_name, family))
    except (ImportError, AttributeError):
        return None


def _upgrade_surface_element(optical_element, family, family_arguments, report):
    shape_name, shape_arguments = _shape_arguments(optical_element.get_surface_shape())
    cls = None if shape_name is None else _surface_class(shape_name, family)
    if cls is None:
        return _placeholder(optical_element, report, "surface shape %s not available for a shadow4 %s" %
                            (type(optical_element.get_surface_shape()).__name__, family.lower()))
    return _create(cls, name=optical_element.get_name(), boundary_shape=optical_element.get_boundary_shape(),
                   **shape_arguments, **family_arguments)


def _mirror_arguments(mirror, report):
    coating, density = mirror._coating, material_density(mirror._coating)
    if coating and density is None:
        report.append("Mirror '%s': coating '%s' unknown to dabax, reflectivity not calculated" % (mirror.get_name(), coating))
    if not coating or density is None:
        return dict(f_reflec=0, coating_material=coating if coating else "")
    return dict(f_reflec=1, f_refl=6, coating_material=coating, coating_density=density, dabax=None)  # 6: dabax


def _crystal_arguments(crystal):
    return dict(material=crystal._material, miller_index_h=crystal._miller_index_h, miller_index_k=crystal._miller_index_k,
                miller_index_l=crystal._miller_index_l, asymmetry_angle=crystal._asymmetry_angle or 0.0,
                thickness=crystal._thickness, f_bragg_a=bool(crystal._asymmetry_angle), f_central=0,
                material_constants_library_flag=1, dabax=None)  # 1: dabax


def _grating_arguments(grating, order, report):
    arguments = dict(ruling=grating._ruling, order=order, f_ruling=1)
    if isinstance(grating, GratingVLS):
        arguments.update(ruling_coeff_linear=grating._ruling_coeff_linear, ruling_coeff_quadratic=grating._ruling_coeff_quadratic,
                         ruling_coeff_cubic=grating._ruling_coeff_cubic, ruling_coeff_quartic=grating._ruling_coeff_quartic,
                         coating=grating._coating, coating_thickness=grating._coating_thickness)
    report.append("Grating '%s': diffraction order %d (not in syned)" % (grating.get_name(), order))
    return arguments


def _lens_arguments(lens, report):
    shapes = list(lens._surface_shapes or [])  # the two surfaces
    if len(shapes) != 2 or not all(isinstance(s, Conic) for s in shapes):
        return None
    material, density = lens._material, material_density(lens._material)
    arguments = dict(name=lens.get_name(), boundary_shape=lens.get_boundary_shape(), material=material,
                     thickness=lens._thickness, surface_shape=3, conic_coefficients1=list(shapes[0].get_conic_coefficients()),
                     conic_coefficients2=list(shapes[1].get_conic_coefficients()))
    if density is None:
        report.append("%s '%s': material '%s' unknown to dabax, refraction index 1" % (type(lens).__name__, lens.get_name(), material))
        arguments.update(ri_calculation_mode=0, refraction_index=1.0, attenuation_coefficient=0.0)
    else:
        arguments.update(ri_calculation_mode=3, density=density, dabax=None)  # 3: dabax
    return arguments


def _upgrade_optical_element(optical_element, parameters, report):
    name = optical_element.get_name()
    kind = type(optical_element)

    if kind is Screen:
        if optical_element.get_boundary_shape() is not None:
            report.append("Screen '%s': its boundary shape is not used by an S4Screen" % name)
        return S4Screen(name=name)
    if kind in (Slit, BeamStopper):
        return S4Screen(name=name, boundary_shape=optical_element.get_boundary_shape(), i_abs=0,
                        i_stop=0 if kind is Slit else 1)
    if kind in (Filter, FilterWithDensity):
        material = optical_element.get_material()
        density = optical_element._density if kind is FilterWithDensity else material_density(material)
        if density is None:
            return _placeholder(optical_element, report, "material '%s' unknown to dabax" % material)
        return S4Screen(name=name, boundary_shape=optical_element.get_boundary_shape(), i_abs=3, i_stop=0,  # 3: dabax
                        thick=optical_element.get_thickness(), material=material, density=density, dabax=None)
    if kind is IdealLens:
        from shadow4.beamline.optical_elements.ideal_elements.s4_ideal_lens import S4IdealLens
        return S4IdealLens(name=name, focal_x=optical_element.focal_x(), focal_y=optical_element.focal_y())
    if kind is IdealFZP:
        from shadow4.beamline.optical_elements.ideal_elements.s4_ideal_fzp import S4IdealFZP
        return S4IdealFZP(name=name, focusing_direction=optical_element._focusing_direction, focal=optical_element._focal,
                          nominal_wavelength=optical_element._nominal_wavelength, diameter=optical_element._diameter)
    if kind is Mirror:
        return _upgrade_surface_element(optical_element, "Mirror", _mirror_arguments(optical_element, report), report)
    if kind is Crystal:
        if optical_element._diffraction_geometry != DiffractionGeometry.BRAGG:
            return _placeholder(optical_element, report, "Laue crystal not available")
        report.append("Crystal '%s': reflectivity calculated with dabax for the photon energy (not in syned)" % name)
        return _upgrade_surface_element(optical_element, "Crystal", _crystal_arguments(optical_element), report)
    if kind in (Grating, GratingVLS):
        return _upgrade_surface_element(optical_element, "Grating",
                                        _grating_arguments(optical_element, parameters["grating_order"], report), report)
    if kind is Multilayer:
        report.append("Multilayer '%s': reflectivity calculated with dabax" % name)
        return _upgrade_surface_element(optical_element, "Multilayer",
                                        dict(structure=optical_element._structure, period=optical_element._period,
                                             Gamma=optical_element._Gamma, f_refl=5, dabax=None), report)  # 5: dabax
    if kind in (Lens, CRL):
        arguments = _lens_arguments(optical_element, report)
        if arguments is None:
            return _placeholder(optical_element, report, "lens surfaces are not conic coefficients")
        if kind is CRL:
            from shadow4.beamline.optical_elements.refractors.s4_crl import S4CRL
            return S4CRL(n_lens=optical_element._n_lens, piling_thickness=optical_element._piling_thickness, **arguments)
        from shadow4.beamline.optical_elements.refractors.s4_lens import S4Lens
        return S4Lens(**arguments)
    return _placeholder(optical_element, report, "no shadow4 equivalent")


def _upgrade_element(beamline_element, parameters, report):
    """Returns the upgraded beamline element."""
    optical_element, coordinates = beamline_element.get_optical_element(), beamline_element.get_coordinates()
    if _is_shadow4(beamline_element): return beamline_element
    new = optical_element if _is_shadow4(optical_element) else _upgrade_optical_element(optical_element, parameters, report)
    return _element_class(type(new))(optical_element=new, coordinates=coordinates)


def _electron_beam(electron_beam):
    if electron_beam is None or _is_shadow4(electron_beam): return electron_beam
    from shadow4.sources.s4_electron_beam import S4ElectronBeam
    return _create(S4ElectronBeam, **{key: electron_beam.get_value_from_key_name(key) for key in electron_beam.keys()})


def _upgrade_light_source(light_source, parameters, report):
    if light_source is None or _is_shadow4(light_source): return light_source
    if not isinstance(light_source, LightSource):  # EmptyLightSource
        report.append("%s '%s': no source to trace, add a shadow4 source" % (type(light_source).__name__, light_source.get_name()))
        return light_source
    structure, electron_beam = light_source.get_magnetic_structure(), light_source.get_electron_beam()
    name, energy = light_source.get_name(), parameters["photon_energy"]
    common = dict(name=name, electron_beam=_electron_beam(electron_beam), nrays=parameters["nrays"], seed=parameters["seed"])

    if type(structure) is BendingMagnet:
        from shadow4.sources.bending_magnet.s4_bending_magnet import S4BendingMagnet
        from shadow4.sources.bending_magnet.s4_bending_magnet_light_source import S4BendingMagnetLightSource
        energy = 10000.0 if energy is None else energy
        magnetic_structure = S4BendingMagnet(radius=structure._radius, magnetic_field=structure._magnetic_field,
                                             length=structure._length, emin=energy, emax=energy, ng_e=1)
        cls = S4BendingMagnetLightSource
    elif type(structure) is Undulator:
        from shadow4.sources.undulator.s4_undulator import S4Undulator
        from shadow4.sources.undulator.s4_undulator_light_source import S4UndulatorLightSource
        if energy is None:
            energy = structure.resonance_energy(electron_beam.gamma()) if electron_beam is not None else 10000.0
        magnetic_structure = S4Undulator(K_vertical=structure.K_vertical(), period_length=structure.period_length(),
                                         number_of_periods=structure.number_of_periods(), emin=energy, emax=energy, ng_e=1)
        if structure.K_horizontal():
            report.append("Undulator of '%s': K_horizontal not used by shadow4" % name)
        cls = S4UndulatorLightSource
    elif type(structure) is Wiggler:
        from shadow4.sources.wiggler.s4_wiggler import S4Wiggler
        from shadow4.sources.wiggler.s4_wiggler_light_source import S4WigglerLightSource
        energy = 10000.0 if energy is None else energy
        magnetic_structure = S4Wiggler(magnetic_field_periodic=1, K_vertical=structure.K_vertical(),
                                       period_length=structure.period_length(),
                                       number_of_periods=structure.number_of_periods(), emin=energy, emax=energy, ng_e=1)
        if structure.K_horizontal():
            report.append("Wiggler of '%s': K_horizontal not used by shadow4" % name)
        cls = S4WigglerLightSource
    else:
        report.append("LightSource '%s': magnetic structure %s not available, light source kept as is" %
                      (name, type(structure).__name__))
        return light_source
    report.append("LightSource '%s' -> %s (photon energy %g eV, %d rays, seed %d)" %
                  (name, cls.__name__, energy, parameters["nrays"], parameters["seed"]))
    return cls(magnetic_structure=magnetic_structure, **common)


def upgrade(obj, light_source_parameters=None):
    """
    Convert a syned object into shadow4 objects.

    Parameters
    ----------
    obj : Beamline, BeamlineElement, LightSource or optical element
    light_source_parameters : dict, optional
        nrays, seed, photon_energy (eV; default: resonance for undulators, 10 keV otherwise) and grating_order
        (default -1).

    Returns
    -------
    tuple
        (shadow4 object, report): the report is a list of strings.
    """
    parameters = dict(DEFAULT_LIGHT_SOURCE_PARAMETERS, **(light_source_parameters or {}))
    unknown = set(parameters) - set(DEFAULT_LIGHT_SOURCE_PARAMETERS)
    if unknown: raise ValueError("unknown parameters: %s" % ", ".join(sorted(unknown)))
    report = []
    if isinstance(obj, Beamline):
        new = S4Beamline(light_source=_upgrade_light_source(obj.get_light_source(), parameters, report))
        for element in obj.get_beamline_elements():
            new.append_beamline_element(_upgrade_element(element, parameters, report))
        return new, report
    if isinstance(obj, BeamlineElement): return _upgrade_element(obj, parameters, report), report
    if isinstance(obj, LightSource) or type(obj).__name__ == "EmptyLightSource":
        return _upgrade_light_source(obj, parameters, report), report
    if isinstance(obj, ElectronBeam): return _electron_beam(obj), report
    if isinstance(obj, SynedObject):
        if _is_shadow4(obj): return obj, report
        return _upgrade_optical_element(obj, parameters, report), report
    raise TypeError("cannot upgrade %s" % type(obj).__name__)


def upgrade_file(file_in, file_out, light_source_parameters=None):
    """Load a syned json file, upgrade it and write it. Returns the report."""
    shadow4_obj, report = upgrade(load_from_json_file(file_in), light_source_parameters=light_source_parameters)
    shadow4_obj.to_json(file_out)
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(prog="python -m shadow4.tools.json_upgrade",
                                     description="Convert a syned json file into a shadow4 json file.")
    parser.add_argument("file_in")
    parser.add_argument("file_out")
    parser.add_argument("--nrays", type=int, default=DEFAULT_LIGHT_SOURCE_PARAMETERS["nrays"])
    parser.add_argument("--seed", type=int, default=DEFAULT_LIGHT_SOURCE_PARAMETERS["seed"])
    parser.add_argument("--photon-energy", type=float, default=None, help="eV (default: resonance for undulators, 10 keV)")
    parser.add_argument("--grating-order", type=int, default=DEFAULT_LIGHT_SOURCE_PARAMETERS["grating_order"])
    args = parser.parse_args(argv)
    for line in upgrade_file(args.file_in, args.file_out,
                             light_source_parameters=dict(nrays=args.nrays, seed=args.seed, photon_energy=args.photon_energy,
                                                          grating_order=args.grating_order)):
        print(line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
