"""
Defines the S4 beamline.

As a reminder, and following the SYNED philosophy, the S4 beamline is a container of the S4 light source and a
list of S4 beamline elements.

"""
import copy
import re

from syned.beamline.beamline import Beamline
from shadow4.beamline.s4_beamline_element import S4BeamlineElement, unpack_trace_beam_result
import numpy

from shadow4.beamline.optical_elements.ideal_elements.s4_empty import S4Empty
from shadow4.beamline.optical_elements.mirrors.s4_mirror import S4Mirror
from shadow4.beamline.optical_elements.crystals.s4_crystal import S4Crystal
from shadow4.beamline.optical_elements.mosaic_crystals.s4_mosaic_crystal import S4MosaicCrystal
from shadow4.beamline.optical_elements.phase_plate_crystals.s4_phase_plate_crystal import S4PhasePlateCrystal
from shadow4.beamline.optical_elements.gratings.s4_grating import S4Grating
from shadow4.beamline.optical_elements.multilayers.s4_multilayer import S4Multilayer
from shadow4.beamline.optical_elements.refractors.s4_lens import S4Lens
from shadow4.beamline.optical_elements.refractors.s4_transfocator import S4Transfocator
from shadow4.beamline.optical_elements.refractors.s4_crl import S4CRL
from shadow4.beamline.optical_elements.absorbers.s4_screen import S4Screen
from shadow4.beamline.optical_elements.compound.s4_compound import S4Compound


class S4Beamline(Beamline):
    """
    Constructor.

    Parameters
    ----------
    light_source : instance of LightSource
        The light source
    beamline_elements_list : list
        The beamline elements (each one an instance of S4BeamlineElement).
    """
    def __init__(self,
                 light_source=None,
                 beamline_elements_list=None):
        super().__init__(light_source=light_source, beamline_elements_list=beamline_elements_list)

    def duplicate(self):
        """
        Returns a copy of the S4 beamline instance.

        Returns
        -------
        S4BeamlineElement  instance
            A copy of the object instance.

        """
        if self.get_beamline_elements_number() == 0:
            beamline_elements_list = None
        else:
            beamline_elements_list = []
            for beamline_element in self._beamline_elements_list:
                beamline_elements_list.append(beamline_element.duplicate())

        return S4Beamline(light_source=self._light_source,
                          beamline_elements_list = beamline_elements_list)

    def append_beamline_element(self, beamline_element: S4BeamlineElement):
        """
        Appends a S4 beamline element.

        Parameters
        ----------
        beamline_element : instance of S4BeamlineElement.
            The beamline element to append.
        """
        self._beamline_elements_list.append(beamline_element)

    def to_python_code_packed(self,
                              add_head="def run_beamline():",
                              add_in_lightsource=None,
                              add_return="return beam, footprint",
                              add_main="",
                              filename="",
                              dry_run=False):
        """
        Returns the python code of to_python_code() wrapped (packed) inside a function.

        The full beamline script (see to_python_code) is indented and placed inside a function definition,
        so the beamline can be built and run by calling that function. Optional code can be injected right
        after the light source is created and before its beam is generated ("beam = light_source.get_beam()"),
        which is the place to reassign, e.g., the number of rays or the seed before running.

        Parameters
        ----------
        add_head : str, optional
            The function definition line. Default "def run_beamline():". Use it to declare arguments, e.g.
            "def run_beamline(nrays=None, seed=None):".
        add_in_lightsource : None or str, optional
            Code injected after the light source creation and before "beam = light_source.get_beam()", with
            one statement per line. Typically used to reassign nrays/seed, e.g.
            "if nrays is not None: light_source.set_nrays(nrays)". A trailing newline is added if missing.
            If None (default) no text added.
        add_return : str, optional
            The return statement added at the end of the function body. Default "return beam, footprint".
        add_main : str, optional
            Code appended at module level after the function definition (e.g. a __main__ block or a call to
            the function). Default "" (nothing added).
        filename : str, optional
            If not empty, the generated code is also written to this file. Default "" (not written).

        Returns
        -------
        str
            The python code.

        Raises
        ------
        ValueError
            If the beamline code does not contain exactly one "beam = light_source.get_beam()" line to
            inject before.
        """

        script = self.to_python_code()

        if add_in_lightsource is not None:
            if script.count("beam = light_source.get_beam()") != 1:
                raise ValueError("Expected exactly one 'beam = light_source.get_beam()' to inject before, found %d." %
                                 script.count("beam = light_source.get_beam()"))

            # ensure the injected block ends with a newline so it does not merge with the get_beam() line
            if add_in_lightsource != "" and not add_in_lightsource.endswith("\n"):
                add_in_lightsource += "\n"

            script = script.replace(
                "beam = light_source.get_beam()",
                "#new commands inserted here\n" + add_in_lightsource + "\n" + "beam = light_source.get_beam()"
            )


        indented_script = '\n'.join('    ' + line for line in script.splitlines())

        final_script = "import numpy as np\n\n"
        final_script += add_head + "\n"
        final_script += indented_script
        indented_return = '\n'.join('    ' + line for line in add_return.splitlines())
        final_script += "\n" + indented_return
        final_script += "\n\n" + add_main
        final_script += "\n\n"

        if dry_run:
            final_script = final_script.replace(
                "beam = light_source.get_beam()",
                "beam = None # (dry) beam = light_source.get_beam()"
            )

            final_script = final_script.replace(
                "beam, footprint = beamline_element.trace_beam()",
                "beam, footprint = None, None # (dry) beam, footprint = beamline_element.trace_beam()"
            )

        if filename != "":
            with open(filename, "w", encoding="utf-8") as f:
                f.write(final_script)
                print("File %s written to disk." % filename)
        return final_script

    def to_python_code_parallel(self,
                                number_of_repetitions=None,
                                number_of_rays=None,
                                n_jobs=-1,
                                base_seed=None,
                                output_file="s4_beam.h5",
                                filename=""):
        """
        Returns standalone python code to trace repeated beamline realizations in parallel.

        Parameters
        ----------
        number_of_repetitions : int
            Number of repeated beamline traces.
        number_of_rays : int
            Number of rays per repetition.
        n_jobs : int, optional
            Number of joblib workers. Default -1 uses all CPUs reported by joblib.
        base_seed : int, optional
            Base seed used to generate the repeated beamline seeds. If None, use the prototype light source seed.
        output_file : str, optional
            HDF5 output file used by the generated __main__ block.
        filename : str, optional
            If not empty, the generated code is also written to this file. Default "" (not written).

        Returns
        -------
        str
            The python code.
        """

        from shadow4.tools.parallel import get_parallel_runner_prototype

        prototype_beamline = get_parallel_runner_prototype(self)

        light_source = prototype_beamline.get_light_source()
        default_seed = int(base_seed) if base_seed is not None else int(light_source.get_seed())
        default_nrays = int(light_source.get_nrays())

        if number_of_repetitions is None:
            raise ValueError("number_of_repetitions is required.")
        default_number_of_repetitions = int(number_of_repetitions)

        default_number_of_rays = (
            int(number_of_rays)
            if number_of_rays is not None
            else int(default_nrays)
        )

        default_n_jobs = int(n_jobs)

        final_script = "# Auto-generated from Shadow4 S4Beamline.to_python_code_parallel().\n\n"
        final_script += "from shadow4.tools.parallel import run_parallel_from_generated_script\n\n\n"

        script = prototype_beamline.to_python_code()
        script, nrays_replacements = re.subn(
            r"(\bnrays\s*=\s*)[-+]?\d+",
            r"\1nrays",
            script,
            count=1,
        )
        script, seed_replacements = re.subn(
            r"(\bseed\s*=\s*)[-+]?\d+",
            r"\1seed",
            script,
            count=1,
        )

        if seed_replacements != 1:
            raise ValueError("Expected exactly one source seed assignment, found %d." % seed_replacements)

        if nrays_replacements != 1:
            raise ValueError("Expected exactly one source nrays assignment, found %d." % nrays_replacements)

        script = script.replace(
            "beam = light_source.get_beam()",
            "if dry_run:\n"
            "    beam = None\n"
            "else:\n"
            "    beam = light_source.get_beam()",
        )

        script = script.replace(
            "beam, footprint = beamline_element.trace_beam()",
            "if dry_run:\n"
            "    beam, footprint = None, None\n"
            "else:\n"
            "    beam, footprint = beamline_element.trace_beam()",
        )

        indented_script = '\n'.join('    ' + line for line in script.splitlines())

        final_script += "def trace_beamline(seed=%d, nrays=%d, dry_run=False, return_beamline=False):\n" % (default_seed, default_nrays)
        final_script += "\n"
        final_script += "    beam, footprint = None, None\n"
        final_script += "\n"
        final_script += indented_script
        final_script += "\n\n"
        final_script += "    if beam is not None:\n"
        final_script += "        beam.clean_lost_rays()\n"
        final_script += "    if footprint is not None:\n"
        final_script += "        footprint.clean_lost_rays()\n\n"
        final_script += "    if not return_beamline:\n"
        final_script += "        beamline = None\n"
        final_script += "    return seed, beam, footprint, beamline"
        final_script += "\n\n"
        final_script += "\n"
        final_script += "# --------------------------------------------------------------------------------------\n"
        final_script += "# --------------------------------------------------------------------------------------\n"
        final_script += "# --------------------------------------------------------------------------------------\n"

        final_script += "\n\n"
        final_script += "def run_parallel(number_of_repetitions=%d, number_of_rays=%d, n_jobs=%d, base_seed=%d):\n" % (
            default_number_of_repetitions,
            default_number_of_rays,
            default_n_jobs,
            default_seed,
        )
        final_script += "    return run_parallel_from_generated_script(\n"
        final_script += "        trace_beamline=trace_beamline,\n"
        final_script += "        script_file=globals().get(\"__file__\"),\n"
        final_script += "        number_of_repetitions=number_of_repetitions,\n"
        final_script += "        number_of_rays=number_of_rays,\n"
        final_script += "        n_jobs=n_jobs,\n"
        final_script += "        base_seed=base_seed,\n"
        final_script += "    )\n\n\n"

        final_script += "if __name__ == \"__main__\":\n"
        final_script += "    number_of_repetitions = %d\n" % default_number_of_repetitions
        final_script += "    number_of_rays = %d\n" % default_number_of_rays
        final_script += "    n_jobs = %d\n" % default_n_jobs
        final_script += "    base_seed = %d\n" % default_seed
        final_script += "    output_file = %r\n\n" % output_file
        final_script += "    seed_list, beamline_acc, beam_acc, footprint_acc = run_parallel(\n"
        final_script += "        number_of_repetitions=number_of_repetitions,\n"
        final_script += "        number_of_rays=number_of_rays,\n"
        final_script += "        n_jobs=n_jobs,\n"
        final_script += "        base_seed=base_seed,\n"
        final_script += "    )\n\n"
        final_script += "    beam_acc.write_h5(\n"
        final_script += "        output_file,\n"
        final_script += "        overwrite=True,\n"
        final_script += "        simulation_name=\"run001\",\n"
        final_script += "        beam_name=\"begin\",\n"
        final_script += "    )\n\n"
        final_script += "    print(\"\")\n"
        final_script += "    print(\"Output file:\", output_file)\n"

        if filename != "":
            with open(filename, "w", encoding="utf-8") as f:
                f.write(final_script)
                print("File %s written to disk." % filename)
        return final_script

    @staticmethod
    def _get_default_nrays_from_light_source_or_code(light_source, code_text):
        if hasattr(light_source, "get_nrays"):
            return int(light_source.get_nrays())

        nrays_match = re.search(r"\bnrays\s*=\s*([-+]?\d+)", code_text)
        if nrays_match is None:
            raise ValueError("Could not determine the number of rays from the light source.")

        return int(nrays_match.group(1))

    def to_python_code(self, **kwargs):
        """
        Returns the python code to create the beamline.

        Parameters
        ----------
        partial_code: int
            set to 0: returns full beamline (default), 1: returns only source, 2: returns only beamline elements.
        **kwargs
            Passed arguments.

        Returns
        -------
        str
            The python code.
        """
        partial_code = kwargs.get('partial_code', 0)  # default to 0

        script = "import numpy as np"
        script += "\nfrom dabax.dabax_xraylib import DabaxXraylib"
        script += "\nfrom shadow4.beamline.s4_beamline import S4Beamline"

        script += "\n\nbeamline = S4Beamline()\n"

        if partial_code in [0,1]:
            try:
                script += self.get_light_source().to_python_code()
                script += "\n\nbeamline.set_light_source(light_source)"
            except:
                script +=  "\n\n\n# Error getting python code for S4Beamline S4LightSource "

        if partial_code == 1: return script

        for i,element in enumerate(self.get_beamline_elements()):
            try:
                script += element.to_python_code()
                script += "\n\nbeamline.append_beamline_element(beamline_element)"
            except:
                script += "\n\n\n# Error getting python code for S4Beamline S4BeamlineElement # %d  :" % (i+1)
                script += "\n#       %s " % (str(element))

        return script

    def run_beamline(self, **params):
        """
        Runs (performs the ray tracing) of the full beamline.

        Parameters
        ----------
        **params
            Passed params.

        Returns
        -------
        tuple
            (output_beam, output_mirr) the traced beam and footprint (after the last beamline element).
        """
        try:
            output_beam = self.get_light_source().get_beam(**params)
            output_mirr = None
        except:
            raise Exception("Error running beamline light source")

        for i, element in enumerate(self.get_beamline_elements()):
            try:
                element.set_input_beam(output_beam)
                output_beam, output_mirr = unpack_trace_beam_result(element.trace_beam(**params))
            except:
                raise Exception("Error running beamline element # %d" % (i+1) )

        return output_beam, output_mirr

    def _get_info_coordinates(self, oe_index):
        coordinates = self.get_beamline_element_at(oe_index).get_coordinates()
        T_SOURCE, T_IMAGE, T_INCIDENCE, T_REFLECTION, ALPHA = coordinates.get_positions()
        print(coordinates)
        txt_coordinates = ""

        txt_coordinates += "Central Axis parameters :                          \n"
        txt_coordinates += "Source Plane Distance                    %f m\n" % T_SOURCE
        txt_coordinates += "Image  Plane                             %f m\n" % T_IMAGE
        txt_coordinates += "Incidence Angle (to normal)              %f deg\n" % numpy.degrees(T_INCIDENCE)
        txt_coordinates += "Reflection/Diffraction Angle (to normal) %f deg\n" % numpy.degrees(T_REFLECTION)
        txt_coordinates += "Grazing Incidence Angle                  %f mrad\n" % (1e3 * (numpy.pi / 2 - T_INCIDENCE))
        txt_coordinates += "Grazing Reflection/Diffraction Angle     %f mrad\n" % (1e3 * (numpy.pi / 2 - T_REFLECTION))

        return txt_coordinates


    def sourcinfo(self):
        """
        Returns the source information (sourcinfo in shadow3).

        Returns
        -------
        str
        """
        from shadow4.sources.source_geometrical.source_grid_cartesian import SourceGridCartesian
        from shadow4.sources.source_geometrical.source_grid_polar import SourceGridPolar
        from shadow4.sources.s4_light_source_from_file import S4LightSourceFromFile
        from shadow4.sources.s4_light_source_from_beamlines import S4LightSourceFromBeamlines

        light_source = self.get_light_source()



        txt_source = \
"""
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
**************  S O U R C E       D E S C R I P T I O N  **************
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""

        if isinstance(light_source, SourceGridCartesian):
            txt_source += "Grid source (cartesian)\n"
        elif isinstance(light_source, SourceGridPolar):
            txt_source += "Grid source (polar)\n"
        elif isinstance(light_source, S4LightSourceFromFile):
            txt_source += "Source from file\n"
        elif isinstance(light_source, S4LightSourceFromBeamlines):
            txt_source += "Source from merging lightsources/beamlines\n"
        else:
            txt_source += "Random source\n"

        try:
            txt_source += "Generated total %d rays.\n" % light_source.get_nrays()
        except:
            pass

        txt_end = \
"""
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
***************                 E N D                  ***************
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
        return txt_source + "\n" + self.get_light_source().get_info() + txt_end

    def oeinfo(self, oe_index=None):
        """
        Returns the optical element(s) information (oeinfo or mirinfo in shadow3).

        Returns
        -------
        str
        """
        top_txt1 = \
"""
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
********************   OPTICAL ELEMENT  DESCRIPTION   ********************
"""
        top_txt2 = \
"""
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
        bottom_txt = \
"""
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
***************                 E N D                  ***************
+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
"""
        if oe_index is None:
            txt = ""
            for i, element in enumerate(self.get_beamline_elements()):
                txt += top_txt1
                txt += "O.E. %d (%s)" % (i + 1, element.get_optical_element().get_name())
                txt += top_txt2
                txt += self._get_info_coordinates(i)
                txt += element.get_optical_element().get_info()
                txt += self._get_mosaic_crystal_info(element.get_optical_element())
                txt += bottom_txt
        else:
            txt = ""
            txt += top_txt1
            txt += "O.E. %d (%s)" % (oe_index + 1, self.get_beamline_element_at(oe_index).get_optical_element().get_name())
            txt += top_txt2
            txt += self._get_info_coordinates(oe_index)
            txt += self.get_beamline_element_at(oe_index).get_optical_element().get_info()
            txt += self._get_mosaic_crystal_info(self.get_beamline_element_at(oe_index).get_optical_element())
            txt += bottom_txt

        return txt

    @staticmethod
    def _get_mosaic_crystal_info(oe):
        """
        Returns additional information specific to mosaic crystals, to be
        appended to the generic optical element info in oeinfo().

        Parameters
        ----------
        oe : instance of OpticalElement
            The optical element (only S4MosaicCrystal instances produce text).

        Returns
        -------
        str
        """
        if not isinstance(oe, S4MosaicCrystal):
            return ""

        txt = "\nMOSAIC CRYSTAL PARAMETERS\n"
        txt += "    Thickness:              %f m\n" % oe._thickness
        txt += "    Mosaicity FWHM:         %f deg\n" % oe._mosaicity_fwhm_deg
        txt += "    Mosaicity profile flag: %d (0=Gaussian, 1=External)\n" % oe._mosaicity_profile_flag
        return txt


    def syspositions(self):
        """
        Returns a dictionary with the positions of the source, o.e. and images.

        Returns
        -------
        dict
            dict["source"]  numpy  array (icoor) with the three coordinates of source
            dict["source"]  numpy  array (n_oe,icoor) with the three coordinates of optical elements for all elements
            dict["source"]  numpy  array (n_oe,icoor) with the three coordinates of image positions for all elements
            dict["optical_axis_x"] numpy array with the x coordinates of the optical axis
            dict["optical_axis_y"] numpy array with the y coordinates of the optical axis
            dict["optical_axis_z"] numpy array with the z coordinates of the optical axis
        """
        #
        # This is a translation of the OPTAXIS routine in shadow3
        #
        CENTRAL = numpy.zeros( (25) )
        U_VEC =   numpy.zeros( (4) )
        V_VEC =   numpy.zeros( (4) )
        W_VEC =   numpy.zeros( (4) )
        V_REF =   numpy.zeros( (4) )
        V_PERP =  numpy.zeros( (4) )

        n_elements = self.get_beamline_elements_number()

        mirr = numpy.zeros((3, n_elements))
        star = numpy.zeros_like(mirr)


        for i in range(n_elements):

            oe = self.get_beamline_element_at(i)
            coor = oe.get_coordinates()

            T_SOURCE, T_IMAGE, T_INCIDENCE, T_REFLECTION, ALPHA = coor.get_positions()
            T_IMAGE += oe.get_optical_element().interthickness()

            COSAL = numpy.cos(ALPHA)
            SINAL = numpy.sin(ALPHA)
            PIHALF = numpy.pi/2
            PI = numpy.pi
            DEFLECTION	=   T_INCIDENCE + T_REFLECTION
            if i == 0:
                U_VEC [1]	=   COSAL
                U_VEC [2]	=   0.0
                U_VEC [3]   =   SINAL
                V_VEC [1]   = - numpy.sin(PIHALF - T_INCIDENCE)*SINAL
                V_VEC [2]   =   numpy.cos(PIHALF - T_INCIDENCE)
                V_VEC [3]   =   numpy.sin(PIHALF - T_INCIDENCE)*COSAL
                W_VEC [1]   = - numpy.sin(PI - T_INCIDENCE)*SINAL
                W_VEC [2]   =   numpy.cos(PI - T_INCIDENCE)
                W_VEC [3]   =   numpy.sin(PI - T_INCIDENCE)*COSAL
                V_REF [1]   = - numpy.sin(PI - DEFLECTION)*SINAL
                V_REF [2]   =   numpy.cos(PI - DEFLECTION)
                V_REF [3]   =   numpy.sin(PI - DEFLECTION)*COSAL
                V_PERP [1]  = - numpy.sin(3*PIHALF - DEFLECTION)*SINAL
                V_PERP [2]  =   numpy.cos(3*PIHALF - DEFLECTION)
                V_PERP [3]  =   numpy.sin(3*PIHALF - DEFLECTION)*COSAL

                CENTRAL[1]  =   .0
                CENTRAL[2]  =   .0
                CENTRAL[3]  =   .0
                CENTRAL[4]  =   .0
                CENTRAL[5]  =   T_SOURCE
                CENTRAL[6]  =   .0
                CENTRAL[7] 	=   T_IMAGE*V_REF[1]
                CENTRAL[8] 	=   T_IMAGE*V_REF[2] + T_SOURCE
                CENTRAL[9] 	=   T_IMAGE*V_REF[3]
                CENTRAL[10]	=   U_VEC[1]
                CENTRAL[11]	=   U_VEC[2]
                CENTRAL[12]	=   U_VEC[3]
                CENTRAL[13]	=   V_VEC[1]
                CENTRAL[14]	=   V_VEC[2]
                CENTRAL[15]	=   V_VEC[3]
                CENTRAL[16]	=   W_VEC[1]
                CENTRAL[17]	=   W_VEC[2]
                CENTRAL[18]	=   W_VEC[3]
                CENTRAL[19]	=   V_REF[1]
                CENTRAL[20]	=   V_REF[2]
                CENTRAL[21]	=   V_REF[3]
                CENTRAL[22] =   V_PERP[1]
                CENTRAL[23] =   V_PERP[2]
                CENTRAL[24] =   V_PERP[3]

                source = numpy.zeros(3)
                source [0] = CENTRAL[1]
                source [1] = CENTRAL[2]
                source [2] = CENTRAL[3]

            else:
                #    ! ** Computes now the OLD mirror reference frame in the lab. coordinates
                #    ! ** system. The rotation angle ALPHA of the current mirror is defined in
                #    ! ** this reference frame, as ALPHA measure the angle between the two
                #    ! ** incidence planes (not necessarily the same).
                CENTRAL_OLD = CENTRAL.copy()
                U_OLD = numpy.array(  [0.0,CENTRAL[10],CENTRAL[11],CENTRAL[12]])
                R_OLD = numpy.array(  [0.0,CENTRAL[19],CENTRAL[20],CENTRAL[21]])
                RP_OLD = numpy.array( [0.0,CENTRAL[22],CENTRAL[23],CENTRAL[24]])

                #    ! ** This vector is the NORMAL of the new mirror in the OMRF (U,R_OLD,RP_OLD) **
                V_TEMP = numpy.zeros(4)
                V_TEMP [1]	= - numpy.sin(PI - T_INCIDENCE)*SINAL
                V_TEMP [2]	=   numpy.cos(PI - T_INCIDENCE)
                V_TEMP [3]	=   numpy.sin(PI - T_INCIDENCE)*COSAL

                #    ! ** Rotate it finally to (x,y,z) SRF **
                W_VEC [1]	=    V_TEMP[1]*U_OLD[1] + V_TEMP[2]*R_OLD[1] + V_TEMP[3]*RP_OLD[1]
                W_VEC [2]	=    V_TEMP[1]*U_OLD[2] + V_TEMP[2]*R_OLD[2] + V_TEMP[3]*RP_OLD[2]
                W_VEC [3]	=    V_TEMP[1]*U_OLD[3] + V_TEMP[2]*R_OLD[3] + V_TEMP[3]*RP_OLD[3]

                #    ! ** This vector is the reflected beam from the new mirror in the OMRF **
                V_TEMP[1] = -  numpy.sin(PI - DEFLECTION)*SINAL
                V_TEMP[2] =    numpy.cos(PI - DEFLECTION)
                V_TEMP[3] =    numpy.sin(PI - DEFLECTION)*COSAL

                #    ! ** Express it now in the (x,y,z) SRF
                V_REF[1] = V_TEMP[1] * U_OLD[1] + V_TEMP[2] * R_OLD[1] + V_TEMP[3]*RP_OLD[1]
                V_REF[2] = V_TEMP[1] * U_OLD[2] + V_TEMP[2] * R_OLD[2] + V_TEMP[3]*RP_OLD[2]
                V_REF[3] = V_TEMP[1] * U_OLD[3] + V_TEMP[2] * R_OLD[3] + V_TEMP[3]*RP_OLD[3]

                #    ! ** This is now the perp. vector in the OMRF **
                V_TEMP[1] = - numpy.sin(3*PIHALF - DEFLECTION)*SINAL
                V_TEMP[2] =   numpy.cos(3*PIHALF - DEFLECTION)
                V_TEMP[3] =   numpy.sin(3*PIHALF - DEFLECTION)*COSAL

                #    ! ** Rotate it to the SRF\
                V_PERP[1] = V_TEMP[1]*U_OLD[1] + V_TEMP[2]*R_OLD[1] + V_TEMP[3]*RP_OLD[1]
                V_PERP[2] = V_TEMP[1]*U_OLD[2] + V_TEMP[2]*R_OLD[2] + V_TEMP[3]*RP_OLD[2]
                V_PERP[3] = V_TEMP[1]*U_OLD[3] + V_TEMP[2]*R_OLD[3] + V_TEMP[3]*RP_OLD[3]

                #    ! ** This is the tangent vector in the OMRF **
                V_TEMP[1] = - numpy.sin(PIHALF - T_INCIDENCE)*SINAL
                V_TEMP[2] =   numpy.cos(PIHALF - T_INCIDENCE)
                V_TEMP[3] =   numpy.sin(PIHALF - T_INCIDENCE)*COSAL

                #    ! ** Rotate it to the SRF.
                V_VEC[1] = V_TEMP[1] * U_OLD[1] + V_TEMP[2] * R_OLD[1] + V_TEMP[3] * RP_OLD[1]
                V_VEC[2] = V_TEMP[1] * U_OLD[2] + V_TEMP[2] * R_OLD[2] + V_TEMP[3] * RP_OLD[2]
                V_VEC[3] = V_TEMP[1] * U_OLD[3] + V_TEMP[2] * R_OLD[3] + V_TEMP[3] * RP_OLD[3]

                #    ! ** Last, we generate U_VEC in the OMRF **
                V_TEMP[1] =   COSAL
                V_TEMP[2] =   .0
                V_TEMP[3] =   SINAL

                #    ! ** rotate to SRF
                U_VEC[1] = V_TEMP[1] * U_OLD[1] + V_TEMP[2] * R_OLD[1] + V_TEMP[3] * RP_OLD[1]
                U_VEC[2] = V_TEMP[1] * U_OLD[2] + V_TEMP[2] * R_OLD[2] + V_TEMP[3] * RP_OLD[2]
                U_VEC[3] = V_TEMP[1] * U_OLD[3] + V_TEMP[2] * R_OLD[3] + V_TEMP[3] * RP_OLD[3]

                #    ! ** All done. Write to the array and leave.
                CENTRAL[1]  =   CENTRAL_OLD[7]
                CENTRAL[2]  =   CENTRAL_OLD[8]
                CENTRAL[3]  =   CENTRAL_OLD[9]
                CENTRAL[4]  =   T_SOURCE * R_OLD[1] + CENTRAL[1]
                CENTRAL[5]  =   T_SOURCE * R_OLD[2] + CENTRAL[2]
                CENTRAL[6]  =   T_SOURCE * R_OLD[3] + CENTRAL[3]
                CENTRAL[7]  =   T_IMAGE *  V_REF[1] + CENTRAL[4]
                CENTRAL[8]  =   T_IMAGE *  V_REF[2] + CENTRAL[5]
                CENTRAL[9]  =   T_IMAGE *  V_REF[3] + CENTRAL[6]
                CENTRAL[10] =   U_VEC[1]
                CENTRAL[11] =   U_VEC[2]
                CENTRAL[12] =   U_VEC[3]
                CENTRAL[13] =   V_VEC[1]
                CENTRAL[14] =   V_VEC[2]
                CENTRAL[15] =   V_VEC[3]
                CENTRAL[16] =   W_VEC[1]
                CENTRAL[17] =   W_VEC[2]
                CENTRAL[18] =   W_VEC[3]
                CENTRAL[19] =   V_REF[1]
                CENTRAL[20] =   V_REF[2]
                CENTRAL[21] =   V_REF[3]
                CENTRAL[22] =   V_PERP[1]
                CENTRAL[23] =   V_PERP[2]
                CENTRAL[24] =   V_PERP[3]


            mirr[0,i] = CENTRAL[4]
            mirr[1,i] = CENTRAL[5]
            mirr[2,i] = CENTRAL[6]
            star[0,i] = CENTRAL[7]
            star[1,i] = CENTRAL[8]
            star[2,i] = CENTRAL[9]

        if n_elements > 0:
            x = numpy.append(source[0],mirr[0,:])
            x = numpy.append(x,star[0,-1])
            x = numpy.round(x,10)

            y = numpy.append(source[1],mirr[1,:])
            y = numpy.append(y,star[1,-1])
            y = numpy.round(y,10)

            z = numpy.append(source[2],mirr[2,:])
            z = numpy.append(z,star[2,-1])
            z = numpy.round(z,10)

        # print(">>>>>> source: ", source)
        # print(">>>>>> X", x)
            return {"source":source, "mirr":mirr, "star":star, "optical_axis_x":x, "optical_axis_y":y, "optical_axis_z":z}
        else:
            return {"source": numpy.zeros(3)}

    def sysinfo(self, title="", comment=""):
        """
        Returns the system information (sysinfo in shadow3).

        Returns
        -------
        str
        """
        txt = "\n"

        TOPLIN = '+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++\n'
        TSCR = {}
        TYPE1 = {}

        TSCR["1"] = 'AFTER Mirror'
        TSCR["2"] = 'BEFORE  Mirror'

        TYPE1["1"]  = 'SPHERICAL   '
        TYPE1["2"]  = 'ELLIPTICAL  '
        TYPE1["3"]  = 'TOROIDAL    '
        TYPE1["4"]  = 'PARABOLICAL '
        TYPE1["5"]  = 'PLANE       '
        TYPE1["6"]  = 'CODLING SLIT'
        TYPE1["7"]  = 'HYPERBOLICAL'
        TYPE1["8"]  = 'CONICAL     '
        TYPE1["9"]  = '            '
        TYPE1["10"] = '            '
        TYPE1["11"] = '            '
        TYPE1["12"] = '            '
        BREAK	='    ----------------\n'

        txt += TOPLIN
        txt += '**************  S Y S T E M      D E S C R I P T I O N  **************\n'
        txt += TOPLIN
        txt += title + "\n"
        txt += comment + "\n"
        txt += TOPLIN

        n_elements = self.get_beamline_elements_number()



        for i in range(n_elements):
            ble = self.get_beamline_element_at(i)
            coor = ble.get_coordinates()
            oe = ble.get_optical_element()

            txt += ' \n'
            txt += 'Optical Element # %d\n'%(i + 1)
            if isinstance(oe, S4Empty):
                TEXT = "EMPTY ELEMENT"
            elif isinstance(oe, S4Mirror):
                TEXT = "MIRROR"
            elif isinstance(oe, S4Crystal):
                TEXT = "CRYSTAL"
            elif isinstance(oe, S4MosaicCrystal):
                TEXT = "MOSAIC CRYSTAL"
            elif isinstance(oe, S4PhasePlateCrystal):
                TEXT = "PHASE PLATE CRYSTAL"
            elif isinstance(oe, S4Grating):
                TEXT = "GRATING"
            elif isinstance(oe, S4Multilayer):
                TEXT = "MULTILAYER"
            elif isinstance(oe, S4Lens):
                TEXT = "LENS"
            elif isinstance(oe, S4CRL):
                TEXT = "COMPOUND REFRACTIVE LENS"
            elif isinstance(oe, S4Transfocator):
                TEXT = "TRANSFOCATOR"
            elif isinstance(oe, S4Screen):
                TEXT = "SCREEN/SLIT/ABSORBER"
            elif isinstance(oe, S4Compound):
                TEXT = "COMPOUND"
            else:
                TEXT = "*** Error: NOT IDENTIFIED OE %s ***" % repr(oe)

            T_SOURCE, T_IMAGE, T_INCIDENCE, T_REFLECTION, ALPHA = coor.get_positions()


            txt +=  '\n'
            txt +=  TEXT+"\n"
            txt +=  '\n'
            txt +=  '  Orientation        %f deg\n'  %(numpy.degrees(ALPHA))
            txt +=  '  Source Plane       %f m  \n'   %(T_SOURCE)
            txt +=  '  Incidence Ang.     %f deg (grazing: %f mrad)\n'  %( numpy.degrees(T_INCIDENCE), (numpy.pi / 2 - T_INCIDENCE) * 1e3)
            txt +=  '  Reflection Ang.    %f deg (grazing: %f mrad)\n'  %( numpy.degrees(T_REFLECTION),(numpy.pi / 2 - T_REFLECTION) * 1e3)
            txt +=  '  Image Plane        %f m  \n'    %(T_IMAGE)
            txt +=  '  O.E. (inter) thickness        %f m  \n' % (oe.interthickness())
            txt += 	BREAK

        txt += "\n\n                          OPTICAL SYSTEM CONFIGURATION\n"
        txt += "                           Laboratory Reference Frame.\n"

        txt += "OPT. Elem #       X =                 Y =                 Z =\n\n"


        dic = self.syspositions()
        txt += "       0    %18.11f     %18.11f     %18.11f\n"%(dic["source"][0],dic["source"][1],dic["source"][2])
        for i in range(n_elements):
            txt += "       %d    %18.11f     %18.11f     %18.11f\n"%(    i+1,dic["mirr"][0,i],dic["mirr"][1,i],dic["mirr"][2,i])
            txt += "          %d'    %18.11f     %18.11f     %18.11f\n"%(i+1,dic["star"][0,i],dic["star"][1,i],dic["star"][2,i])


        txt += TOPLIN
        txt += '********                 E N D                  ***************\n'
        txt += TOPLIN


        return(txt)

    def distances_summary(self,file=''):
        """
        Returns a summary of the real distances, focal distances and orientation angles.

        Returns
        -------
        str
        """
        txt = '  ********  SUMMARY OF DISTANCES ********\n'
        txt += '   ** DISTANCES FOR ALL O.E. [m] **           \n'
        txt += "%12s %12s %14s %14s %14s %14s \n"%('OE','TYPE','p[m]','q[m]','src-oe','src-screen')

        tot = 0.0
        alphatot=0.0
        deflection_H = 0.0
        deflection_V = 0.0
        pihalf = numpy.pi/2
        txt1 = ''
        txt2 = ''
        oeshape = '?'

        n_elements = self.get_beamline_elements_number()

        for i in range(n_elements):
            ble = self.get_beamline_element_at(i)
            coor = ble.get_coordinates()
            oe = ble.get_optical_element()
            T_SOURCE, T_IMAGE, T_INCIDENCE, T_REFLECTION, ALPHA = coor.get_positions()
            is_focusing = 0

            # txt += ' \n'
            # txt += 'Optical Element # %d\n'%(i + 1)

            if isinstance(oe, S4Empty):
                oetype = "EMPTY ELEMENT"
            elif isinstance(oe, S4Mirror):
                oetype = "MIRROR"
                is_focusing = 1
            elif isinstance(oe, S4Crystal):
                oetype = "CRYSTAL"
            elif isinstance(oe, S4MosaicCrystal):
                oetype = "MOSAIC CRYSTAL"
            elif isinstance(oe, S4PhasePlateCrystal):
                oetype = "PHASE PLATE"
            elif isinstance(oe, S4Grating):
                oetype = "GRATING"
            elif isinstance(oe, S4Multilayer):
                oetype = "MULTILAYER"
            elif isinstance(oe, S4Lens):
                oetype = "LENS"
                is_focusing = 1
            elif isinstance(oe, S4CRL):
                oetype = "COMPOUND REFRACTIVE LENS"
                is_focusing = 1
            elif isinstance(oe, S4Transfocator):
                oetype = "TRANSFOCATOR"
                is_focusing = 1
            elif isinstance(oe, S4Screen):
                oetype = "SCR/SLIT/ABS"
            elif isinstance(oe, S4Compound):
                oetype = "COMPOUND"
            else:
                oetype = "*** Error: NOT IDENTIFIED OE %s ***" % repr(oe)

            #1) Distances summary
            tot = tot + T_SOURCE + oe.interthickness() + T_IMAGE
            totoe = tot - T_IMAGE
            line="%12d %12s %14.4f %14.4f %14.4f %14.4f \n"%(i+1,oetype,T_SOURCE,T_IMAGE,totoe,tot)
            txt1 += line

            # 2) focusing summary
            try:
                sh1 = oe.get_surface_shape_instance()
                oeshape =  sh1.__class__.__name__
            except:
                oeshape = "?????"


            got_focal_distances = 0

            try:
                sc = oe._surface_calculation
                if sc == 0:
                    pp = sh1.get_p_focus()
                    qq = sh1.get_q_focus()
                    got_focal_distances = 1
            except:
                pass

            if is_focusing:
                if got_focal_distances:
                    line = '%10d %20s %10.2f %10.2f %10.2f \n' % (i + 1, oeshape, pp, qq, pp / qq)
                else:
                    line = '%10d %20s %10s %10s %10s \n'%( i+1,oeshape,'?','?','?')

                txt2 += line

            T_INCIDENCE  = T_INCIDENCE
            T_REFLECTION = T_REFLECTION
            ALPHA        = ALPHA

            # 3) total deflection
            alphatot = alphatot + ALPHA
            deflection_H = deflection_H +  numpy.sin(alphatot) *  ( (pihalf-T_INCIDENCE) + (pihalf-T_REFLECTION) )
            deflection_V = deflection_V +  numpy.cos(alphatot) *  ( (pihalf-T_INCIDENCE) + (pihalf-T_REFLECTION) )

        txt += txt1
        txt += '\n'
        txt += '   ** FOCUSING ELEMENTS **           \n'
        # focusing elements
        line = '%10s %20s %10s %10s %10s \n'%('OE','SHAPE','p_foc','q_foc','1/M')
        txt += line
        txt += txt2

        txt += '\n'
        line = 'Sum of Alphas [deg]:         %.3f \n'%(alphatot*180/numpy.pi)
        txt += line
        line = 'Sum of Alphas Mod 180 [deg]: %.3f \n'%( numpy.mod(alphatot*180/numpy.pi,180))
        txt += line
        line = 'Sum of Alphas Mod 360 [deg]: %.3f \n'%( numpy.mod(alphatot*180/numpy.pi,360))
        txt += line
        txt += '\n'

        line = 'Total deflection angle H = %12.6f rad = %9.3f deg\n'%(deflection_H,deflection_H*180/numpy.pi)
        txt += line
        line = 'Total deflection angle V = %12.6f rad = %9.3f deg \n'%(deflection_V,deflection_V*180/numpy.pi)
        txt += line

        return(txt)

if __name__ == "__main__":

    if 1: # check basics - check  to_python_code_packed()
        from shadow4.sources.source_geometrical.source_geometrical import SourceGeometrical
        from shadow4.beamline.optical_elements.mirrors.s4_plane_mirror import S4PlaneMirror, S4PlaneMirrorElement
        from shadow4.beamline.optical_elements.refractors.s4_transfocator import S4Transfocator, S4TransfocatorElement
        from syned.beamline.element_coordinates import ElementCoordinates

        light_source = SourceGeometrical(name='SourceGeometrical', nrays=10000, seed=5676561)

        m1 = S4PlaneMirror()
        m2 = S4Transfocator()


        e1 = S4PlaneMirrorElement(m1, ElementCoordinates())
        e2 = S4TransfocatorElement(m2, ElementCoordinates())

        bl = S4Beamline(light_source=light_source)

        print(bl.distances_summary())

        print(">>>> oe info: ", bl.oeinfo())
        print(">>>> sys info: ", bl.sysinfo())
        print(">>> python code: ", bl.to_python_code())

        print(">>>>python code packed: \n", bl.to_python_code_packed(filename=""))

        print(">>>>python code parallel: \n", bl.to_python_code_parallel(10, 1000,
            filename="tmp.py")
        )

        # duplicate via json
        tmp = bl.to_json()
        from syned.util.json_tools import load_from_json_file, load_from_json_text
        import shadow4
        bl2 = load_from_json_text(tmp, extra_packages=[shadow4])
        print("\n\n>>>>python code packed: \n", bl2.to_python_code_packed(
            filename="", dry_run=1)
        )

        assert (bl.to_python_code() == bl2.to_python_code())

    if False: # check syned json
        from shadow4.sources.source_geometrical.source_geometrical import SourceGeometrical
        from shadow4.beamline.optical_elements.mirrors.s4_plane_mirror import S4PlaneMirror, S4PlaneMirrorElement
        from shadow4.beamline.optical_elements.refractors.s4_transfocator import S4Transfocator, S4TransfocatorElement
        from syned.beamline.element_coordinates import ElementCoordinates

        light_source = SourceGeometrical(name='SourceGeometrical', nrays=10000, seed=5676561)

        m1 = S4PlaneMirror()
        m2 = S4Transfocator()


        e1 = S4PlaneMirrorElement(m1, ElementCoordinates())
        e2 = S4TransfocatorElement(m2, ElementCoordinates())

        bl = S4Beamline(light_source=light_source)

        print(bl.distances_summary())

        tmp = bl.to_json()
        from syned.util.json_tools import load_from_json_text
        import shadow4
        bl2 = load_from_json_text(tmp, extra_packages=[shadow4])

        assert (bl.to_python_code() == bl2.to_python_code())



    if False: # check source from file
        from shadow4.beamline.s4_beamline import S4Beamline
        import numpy as np

        beamline = S4Beamline()

        #
        #
        #
        from shadow4.sources.s4_light_source_from_file import S4LightSourceFromFile

        light_source = S4LightSourceFromFile(name='Shadow4 File Reader', file_name='/home/srio/Oasys/tmp.h5', simulation_name='run001',
                                             beam_name='begin')
        # beam = light_source.get_beam()

        beamline.set_light_source(light_source)

        print(beamline.sourcinfo())


    if False: # check source from merged beamlines
        from shadow4.beamline.s4_beamline import S4Beamline
        import numpy as np

        beamline = S4Beamline()


        def run_beamline_1():
            from shadow4.beamline.s4_beamline import S4Beamline
            import numpy as np

            beamline = S4Beamline()

            #
            #
            #
            from shadow4.sources.s4_light_source_from_file import S4LightSourceFromFile
            light_source = S4LightSourceFromFile(name='Shadow4 File Reader', file_name='/home/srio/Oasys/tmp.h5',
                                                 simulation_name='run001', beam_name='begin')
            beam = light_source.get_beam()

            beamline.set_light_source(light_source)
            return beamline


        def run_beamline_2():
            from shadow4.beamline.s4_beamline import S4Beamline
            import numpy as np

            beamline = S4Beamline()

            #
            #
            #
            from shadow4.sources.s4_light_source_from_file import S4LightSourceFromFile
            light_source = S4LightSourceFromFile(name='Shadow4 File Reader', file_name='/home/srio/Oasys/tmp.h5',
                                                 simulation_name='run001', beam_name='begin')
            beam = light_source.get_beam()

            beamline.set_light_source(light_source)
            return beamline


        #
        #
        #
        from shadow4.sources.s4_light_source_from_beamlines import S4LightSourceFromBeamlines

        light_source = S4LightSourceFromBeamlines(name='Merge Shadow4 Beam')

        light_source.append_beamline(run_beamline_1(), id='beamline channel 1', weight=10.000000)
        light_source.append_beamline(run_beamline_2(), id='beamline channel 2', weight=10.000000)
        # beam = light_source.get_beam()

        beamline.set_light_source(light_source)

        print(beamline.sourcinfo())

    if False: # check compound
        from shadow4.beamline.s4_beamline import S4Beamline
        import numpy as np

        beamline = S4Beamline()

        #
        #
        #
        from shadow4.sources.s4_light_source_from_file import S4LightSourceFromFile

        light_source = S4LightSourceFromFile(name='Shadow4 File Reader', file_name='tmp.h5', simulation_name='run001',
                                             beam_name='begin')
        beam = light_source.get_beam()

        beamline.set_light_source(light_source)


        # optical element number XX

        def get_oe_1():
            boundary_shape = None

            from shadow4.beamline.optical_elements.crystals.s4_conic_crystal import S4ConicCrystal
            optical_element = S4ConicCrystal(name='Crystal 1',
                                             boundary_shape=boundary_shape,
                                             conic_coefficients=[np.float64(0.0), np.float64(0.0), np.float64(0.0),
                                                                 np.float64(0.0), np.float64(0.0), np.float64(0.0),
                                                                 np.float64(0.0), np.float64(0.0), np.float64(-1.0),
                                                                 np.float64(-0.0025)],
                                             material='Si', miller_index_h=1, miller_index_k=1, miller_index_l=1,
                                             f_bragg_a=False, asymmetry_angle=0.0,
                                             is_thick=1, thickness=0.001,
                                             f_central=0, f_phot_cent=0, phot_cent=5000.0,
                                             file_refl='bragg.dat',
                                             f_ext=0,
                                             material_constants_library_flag=1,
                                             # 0=xraylib,1=dabax,2=preprocessor v1,3=preprocessor v2
                                             )
            return optical_element


        def get_oe_2():
            boundary_shape = None

            from shadow4.beamline.optical_elements.crystals.s4_conic_crystal import S4ConicCrystal
            optical_element = S4ConicCrystal(name='Crystal 2',
                                             boundary_shape=boundary_shape,
                                             conic_coefficients=[np.float64(0.0), np.float64(0.0), np.float64(0.0),
                                                                 np.float64(0.0), np.float64(0.0), np.float64(0.0),
                                                                 np.float64(0.0), np.float64(0.0), np.float64(1.0),
                                                                 np.float64(-0.0025)],
                                             material='Si', miller_index_h=1, miller_index_k=1, miller_index_l=1,
                                             f_bragg_a=False, asymmetry_angle=0.0,
                                             is_thick=1, thickness=0.001,
                                             f_central=0, f_phot_cent=0, phot_cent=5000.0,
                                             file_refl='bragg.dat',
                                             f_ext=0,
                                             material_constants_library_flag=1,
                                             # 0=xraylib,1=dabax,2=preprocessor v1,3=preprocessor v2
                                             )
            return optical_element


        oe_list = [get_oe_1(), get_oe_2(), ]

        from shadow4.beamline.optical_elements.compound.s4_compound import S4Compound

        optical_element = S4Compound(name='ChannelCut (2)', oe_list=oe_list)
        from syned.beamline.element_coordinates import ElementCoordinates

        coordinates = ElementCoordinates(p=0, q=0.01, angle_radial=1.45421466, angle_azimuthal=0,
                                         angle_radial_out=1.687377993)
        movements = None
        from shadow4.beamline.optical_elements.compound.s4_compound import S4CompoundElement

        beamline_element = S4CompoundElement(optical_element=optical_element, coordinates=coordinates, input_beam=beam,
                                             movements=movements)

        # beam, footprint = beamline_element.trace_beam()

        beamline.append_beamline_element(beamline_element)
        print(beamline.oeinfo())
