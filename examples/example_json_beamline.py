"""
Saving a shadow4 beamline in a json file and loading it again.

The beamline (a geometrical source, a slit and a focusing sphere mirror with movements) is traced, written
in beamline_shadow4.json, loaded and traced again: the final beams are identical. The beamline is also
written in plain syned (beamline_syned.json), readable by any syned-based program (shadow4-specific
parameters are dropped).
"""
import numpy

from syned.beamline.element_coordinates import ElementCoordinates
from syned.beamline.shape import Rectangle
from syned.util.json_tools import load_from_json_file
from syned.util.downgrade import downgrade

from shadow4.beamline.s4_beamline import S4Beamline
from shadow4.beamline.s4_beamline_element_movements import S4BeamlineElementMovements
from shadow4.sources.source_geometrical.source_geometrical import SourceGeometrical
from shadow4.beamline.optical_elements.absorbers.s4_screen import S4Screen, S4ScreenElement
from shadow4.beamline.optical_elements.mirrors.s4_sphere_mirror import S4SphereMirror, S4SphereMirrorElement


def create_beamline():
    source = SourceGeometrical(name="source", nrays=5000, seed=5676561)
    source.set_spatial_type_gaussian(sigma_h=1e-5, sigma_v=5e-6)
    source.set_angular_distribution_gaussian(sigdix=1e-5, sigdiz=5e-6)
    source.set_energy_distribution_singleline(8000.0, unit="eV")

    beamline = S4Beamline(light_source=source)

    slit = S4Screen(name="slit", boundary_shape=Rectangle(-1e-4, 1e-4, -5e-5, 5e-5), i_abs=0, i_stop=0)
    beamline.append_beamline_element(S4ScreenElement(
        optical_element=slit,
        coordinates=ElementCoordinates(p=10.0, q=0.0, angle_radial=0.0, angle_azimuthal=0.0, angle_radial_out=numpy.pi)))

    grazing = 0.003
    mirror = S4SphereMirror(name="M1", boundary_shape=Rectangle(-5e-3, 5e-3, -0.1, 0.1),
                            surface_calculation=0, is_cylinder=1, p_focus=20.0, q_focus=5.0, grazing_angle=grazing,
                            f_reflec=1, f_refl=5, coating_material="Rh", coating_density=12.4)
    beamline.append_beamline_element(S4SphereMirrorElement(
        optical_element=mirror,
        coordinates=ElementCoordinates(p=10.0, q=5.0, angle_radial=numpy.pi / 2 - grazing, angle_azimuthal=0.0,
                                       angle_radial_out=numpy.pi / 2 - grazing),
        movements=S4BeamlineElementMovements(f_move=1, rotation_x=1e-5)))
    return beamline


if __name__ == "__main__":
    beamline = create_beamline()
    beam, _ = beamline.run_beamline()

    beamline.to_json("beamline_shadow4.json")
    loaded = load_from_json_file("beamline_shadow4.json")
    beam2, _ = loaded.run_beamline()
    print("Final beam identical after json:", numpy.allclose(beam.rays, beam2.rays, equal_nan=True))

    syned_beamline, report = downgrade(loaded)
    syned_beamline.to_json("beamline_syned.json")
    print("Plain syned file written. Dropped:\n   " + "\n   ".join(report))
