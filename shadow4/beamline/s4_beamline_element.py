"""
Defines the S4 beamline element.

The S4 beamline element is a container with:
- The (SYNED) optical element (OpticalElement)
- The (SYNED) element coordinates (ElementCoordinates)
- The S4 element movements (S4BeamlineElementMovements)
- The S4 beam to be received by te element (S4Beam)

"""
from syned.beamline.beamline_element import BeamlineElement
from syned.beamline.optical_element import OpticalElement
from syned.beamline.element_coordinates import ElementCoordinates
from shadow4.beam.s4_beam import S4Beam
from shadow4.beamline.s4_beamline_element_movements import S4BeamlineElementMovements

def unpack_trace_beam_result(result):
    """
    Normalizes the value returned by a beamline element trace_beam() to (output_beam, footprint).

    Parameters
    ----------
    result : tuple
        The value returned by trace_beam(). Standard elements return (output_beam, footprint); some elements (e.g.
        hybrid screens, FZPs in shadow4_advanced) return (output_beam, footprint, calculation_result), and their
        output_beam can be a list (e.g. [far_field_beam, near_field_beam] for a hybrid screen with propagation type
        BOTH).

    Returns
    -------
    tuple
        (output_beam, footprint), with output_beam a single beam: if trace_beam() returned a list of beams, the first
        one (the far field beam for hybrid screens) is used.
    """
    output_beam, footprint = result[0], result[1]
    if isinstance(output_beam, (list, tuple)): output_beam = output_beam[0]
    return output_beam, footprint

class S4BeamlineElement(BeamlineElement):
    """
    Constructor.

    Parameters
    ----------
    optical_element : instance of OpticalElement, optional
        The syned optical element.
    coordinates : instance of ElementCoordinates, optional
        The syned element coordinates.
    movements : instance of S4BeamlineElementMovements, optional
        The S4 element movements.
    input_beam : instance of S4Beam, optional
        The S4 incident beam.
    """
    def __init__(self,
                 optical_element : OpticalElement = None,
                 coordinates : ElementCoordinates = None,
                 movements: S4BeamlineElementMovements = None,
                 input_beam : S4Beam = None):
        super().__init__(optical_element, coordinates)
        self.__input_beam = input_beam
        self.__movements = movements

    def get_input_beam(self):
        """
        Returns the input beam.

        Returns
        -------
        instance of S4Beam
        """
        return self.__input_beam

    def set_input_beam(self, input_beam):
        """
        Sets the input beam.
        Parameters
        ----------
        input_beam : instance of S4Beam
            The input beam.
        """
        self.__input_beam = input_beam

    def get_movements(self):
        """
        Returns the element movements.

        Returns
        -------
        instance of S4BeamlineElementMovements
        """
        return self.__movements

    def set_movements(self, movements):
        """
        Sets the element movements.

        Parameters
        ----------
        movements : instance of S4BeamlineElementMovements
            The descriptod of the movements.
        """
        self.__movements = movements

    #
    # json: the syned keys (optical element, coordinates) and the movements (the input beam is not saved)
    #
    MOVEMENTS_FIELDS = ("f_move", "offset_x", "offset_y", "offset_z", "rotation_x", "rotation_y", "rotation_z")

    def to_dictionary(self):
        dictionary = super().to_dictionary()
        movements = self.get_movements()
        dictionary["movements"] = None if movements is None else \
            {field: getattr(movements, field) for field in self.MOVEMENTS_FIELDS}
        return dictionary

    @classmethod
    def from_json_dictionary(cls, dictionary, decode):
        movements = dictionary.get("movements", None)
        element = super().from_json_dictionary({k: v for k, v in dictionary.items() if k != "movements"}, decode)
        if movements is not None:
            element.set_movements(S4BeamlineElementMovements(**{k: v for k, v in movements.items()
                                                                if k in cls.MOVEMENTS_FIELDS}))
        return element

    def trace_beam(self, **params):
        """
        Performs the ray tracing (trace). To be implemented in the derived classes.

        Parameters
        ----------
        **params

        Raises
        ------
        NotImplementedError
        """
        raise NotImplementedError()

    def info(self):
        """
        Gets the information text (syned doc).

        Returns
        -------
        str
            A info text for the S4 beamline element.
        """
        return self.get_optical_element().info() + "\n" + self.get_coordinates().info()

    def to_python_code(self, **kwargs):
        """
        Returns the python code to describe and run th eelement. To be implemented in the derived classes.

        Parameters
        ----------
        **kwargs
            The arguments to pass.

        Raises
        ------
        NotImplementedError
        """
        raise NotImplementedError()

    def to_python_code_movements(self):
        """
        Returns a code block to implement the element movements (to be used by the upper classes).

        Returns
        -------
        str
            A code block.
        """
        movements = self.get_movements()
        if isinstance(movements, S4BeamlineElementMovements):
            txt = "\nfrom shadow4.beamline.s4_beamline_element_movements import S4BeamlineElementMovements"
            txt += "\nmovements = S4BeamlineElementMovements(f_move=%d, offset_x=%r, offset_y=%r, offset_z=%r, rotation_x=%r, rotation_y=%r, rotation_z=%r)" % \
                   ((movements.f_move,) + tuple(float(x) for x in (movements.offset_x, movements.offset_y, movements.offset_z,
                                                                   movements.rotation_x, movements.rotation_y, movements.rotation_z)))
        else:
            txt = "\nmovements = None"

        return txt

    def to_python_code_coordinates(self):
        """
        Returns a code block to implement the element coordinates (to be used by the upper classes).

        Returns
        -------
        str
            A code block.
        """
        coordinates = self.get_coordinates()
        txt = "\nfrom syned.beamline.element_coordinates import ElementCoordinates"
        # full round-trip precision (repr): a rounded angle (e.g. %.10g gives pi=3.141592654, error 4e-10 rad) is
        # enough to spoil the extinction of crystal polarizers in the exported scripts
        txt += "\ncoordinates = ElementCoordinates(p=%r, q=%r, angle_radial=%r, angle_azimuthal=%r, angle_radial_out=%r)" % \
               tuple(float(x) for x in (coordinates.p(), coordinates.q(), coordinates.angle_radial(),
                                        coordinates.angle_azimuthal(), coordinates.angle_radial_out()))
        return txt
