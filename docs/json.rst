Saving and loading (json)
=========================

Every shadow4 light source, optical element, beamline element and beamline is a SYNED object: it is saved
with ``to_json()`` and loaded with the SYNED loader, which recreates the shadow4 classes.

.. code-block:: python

    from syned.util.json_tools import load_from_json_file

    beamline.to_json("beamline.json")                  # an S4Beamline, an element, a light source...
    beamline = load_from_json_file("beamline.json")    # same classes, same parameters
    beam, footprint = beamline.run_beamline()          # same beam

Format
------

The file is a SYNED json file (see the SYNED documentation, "json format"). Each object stores
``CLASS_NAME`` and ``CLASS_MODULE`` (e.g. ``S4SphereMirror`` in
``shadow4.beamline.optical_elements.mirrors.s4_sphere_mirror``), so no ``exec_commands`` or
``extra_packages`` argument is needed: the loader uses the module if it is already imported (import
``shadow4`` first) and never imports a package because a file names it.

An optical element saves the keys of its SYNED class (e.g. ``name``, ``boundary_shape`` and the computed
``surface_shape`` of a mirror) and, in the key ``s4_arguments``, the arguments of the constructor that
created it (focal distances, coating, ruling, crystal settings, number of lenses...). When loading, the
element is created calling the constructor with these arguments, so the internal data (curved surfaces,
meshes, reflectivities) is calculated again exactly as in the original. Notes:

* the arguments are the ones of the constructor: an element modified after its construction is saved as
  constructed (a warning is given when loading if the recreated SYNED keys differ from the saved ones);
* a numerical mesh is saved as built: the file name when built from a file (the file must be found when
  loading), the arrays when built from arrays;
* a dabax library is saved by its files (``file_f0``, ``file_f1f2``...);
* files without ``s4_arguments`` (written before) are loaded from the SYNED keys.

A beamline element also saves its movements (``movements``); the input beam is never saved.
Sources (geometrical, grids, Gaussian, bending magnet, undulators, wiggler) save their parameters as SYNED keys.

A reloaded object traces (or generates) the same beam as the original (``tests/test_json_round_trip.py``).

Example
-------

``examples/example_json_beamline.py`` traces a beamline (geometrical source, slit, focusing sphere mirror
with movements), writes it in ``beamline_shadow4.json``, loads it and traces it again (identical beam),
and writes it also in plain syned (``beamline_syned.json``) with ``syned.util.downgrade``.

Converting to plain syned
-------------------------

A shadow4 file is converted into plain syned (readable by any syned-based program) with
``syned.util.downgrade``; the shadow4-only parameters are dropped and listed in the report:

.. code-block:: python

    from syned.util.downgrade import downgrade

    syned_beamline, report = downgrade(shadow4_beamline)

Command line::

    python -m syned.util.downgrade shadow4.json syned.json --import shadow4
