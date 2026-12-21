# Plan: SYNED json in shadow4 and OASYS2-SHADOW4 (same pattern as wofry)

Branches: `syned-ai` from shadow4 `master` and OASYS2-SHADOW4 `main`. The old shadow4 syned-ai (commit 372e7f9,
s4_init_kwargs approach, PLAN_SYNED_AI.md) is kept as `syned-ai-old`, for reference only.
Ask before every commit/push. Loader for OASYS: syned-gui-2 (`syned_gui.json_loading`), as for wofry.

## 0. Status (from a first look; step 1 measures it)
- shadow4 0.2.7 was installed as a copy: now editable (shadow4, OASYS2-SHADOW4).
- ~150 S4 classes; 69 beamline elements (S4*Element: optical element + coordinates + movements + input beam).
- Known (syned plan, section 5): sphere mirror reloads but traces differently (surface not rebuilt);
  SourceGeometrical keys "f_color " / "f_foher " (trailing space) never saved; movements not saved.
- Sources: S4*LightSource (undulator, BM, wiggler, Gaussian undulator) on syned LightSource;
  geometrical / from-file / from-beamlines sources on EmptyLightSource.

## 1. Tests (shadow4, pytest) -- DONE (commits 0451a8a; bug fixes 80e3190)
- tests/test_json_round_trip.py: 49 elements (every concrete optical element, non-default values, movements),
  8 sources, 1 beamline. Checks: same class, same to_python_code(), same traced/generated beam.
- Result: 75 passed, 98 xfailed (strict, one reason each). Class: always right. Python code: differs for
  almost all. Trace: differs for most; meshes and paraboloid grating/crystal cannot trace after reload.
- Cause: each S4 class keeps its constructor arguments in a private `__inputs` dict (used by to_python_code);
  json saves only the syned keys and reload is cls() + keys, so names, coatings, ruling, crystal settings,
  lens counts, movements... are lost and internal surfaces/meshes are not rebuilt.
- Found, not json, FIXED (regression tests in the same file): S4HyperboloidMirror passed dabax as
  coating_material; SourceGaussian.to_python_code() added; grid sources' to_python_code() (any list length,
  full precision); SourceGridPolar default direction center [0,1,0] -> [0,0] (rays went along Z);
  SourceGridCartesian typo _real_space[1] (crash with more than one depth point).

## 2. Fix what is saved (shadow4) -- DONE (commit 9d94331)
- shadow4/tools/s4_json.py: mixin S4JsonArguments (first base of the 18 root optical element classes).
  Records the arguments of the outermost constructor call (automatic, no list to maintain); to_dictionary()
  adds them in the key "s4_arguments" (syned keys unchanged: plain syned and downgrade read the file);
  from_json_dictionary() calls the constructor with them, and warns if the rebuilt syned keys differ from the
  saved ones (object modified after construction). Files without "s4_arguments": syned default (keys).
  Dabax objects saved by their files. Meshes as built (file name or arrays), automatically.
- S4BeamlineElement: key "movements" (the input beam is never saved).
- Sources (built with setters, kept on syned keys): SourceGeometrical keys "f_color "/"f_foher " had a
  trailing space (never saved), f_phot added; SourceGridPolar had no support text.
- Tests: 247 passed, no known failures; no warning at loading; old files (no s4_arguments) load; downgrade
  gives plain syned for all; shadow4 examples run.
- Not covered yet: S4LightSourceFromFile, S4LightSourceFromBeamlines, S4WigglerOptimizedLightSource.

## 3. Clean up (shadow4) -- DONE (commit 20d0142)
- No old json helpers in shadow4. docs/json.rst (format, s4_arguments, meshes, dabax, movements, downgrade),
  in index. examples/example_json_beamline.py (trace, save, load, same beam; plain syned with downgrade).
- examples/sources/examples_sources_file_io.py: exec_commands not needed any more; it was broken
  (S4BendingMagnet ng_j, get_beam(verbose)): fixed.

## 3b. Compatibility syned <-> shadow4 -- DONE (shadow4 32572ea, syned f44e32b)
- syned.util.downgrade (syned, syned-ai): hook to_syned_object() (an object gives its syned equivalent);
  extra json entries of a beamline element (shadow4 movements) reported as not kept.
- S4Screen.to_syned_object(): Screen / Slit / BeamStopper / Filter / FilterWithDensity (was the generic Absorber).
- shadow4/tools/json_upgrade.py (functions + python -m shadow4.tools.json_upgrade): light sources (BM, undulator, wiggler: one photon
  energy, nrays, seed from arguments), electron beam, Screen/Slit/BeamStopper/Filter(WithDensity) -> S4Screen,
  IdealLens, IdealFZP, Mirror/Crystal(Bragg)/Grating(VLS)/Multilayer -> S4<shape><family> for all shapes
  (cylinders, toroid, conic, mesh), Lens/CRL with conic surfaces; else S4Screen placeholder (reported).
  Optical constants and densities from dabax (xraylib is optional in OASYS2); grating order from arguments (default -1).
  Upgrade tests pass with xraylib blocked. S4Multilayer: dabax=None now uses the default library (crashed before).
- tests/test_upgrade_downgrade.py: each supported syned object upgrades to shadow4 (traces) and downgrades back
  to the same json (64 passed); known: plain Grating comes back as GratingVLS. Docs: json.rst.
- Not upgraded: Laue crystals, Interface, lenses with non-conic surfaces, K_horizontal of IDs.

## 4. OASYS2-SHADOW4 -- DONE (OASYS2-SHADOW4 555cb56, shadow4 7952e37, syned-gui-2 4e3a4ec; all pushed)
- config_from_json (sources, optics). Widgets fill themselves from the constructor arguments shadow4 records
  (optical elements) or the getters (sources): gui/syned_json.py (Shadow4JsonElement, Shadow4JsonSource,
  Shadow4JsonSynchrotronSource), shared surface fill in OWOpticalElementWithSurfaceShape, lens fill in OWAbstractLens.
- All source and optics widgets except the transfocator (its tabs are built when the widget is created).
- Menu Shadow4: "Load SHADOW4 beamline from JSON file(s)/URL..." at the end (syned-gui-2 JsonLoadActions);
  plain syned files upgraded (shadow4.tools.json_upgrade). Widget "Shadow4 Beamline File Writer" (shadow4 or plain syned).
- Choices: flag_emittance=0 -> "Zero emittance" (same rays; beam sizes of the file not kept, reported);
  multilayer densities None -> the element density shadow4 uses; file names None -> "".
- Not loadable (reported "no widget" or as a note): S4Transfocator, S4NumericalMesh* alone (only as modified surface),
  interfaces other than conic, conic lenses, user-defined energy spectrum given as arrays, undulator K_horizontal.
- syned-gui-2: loader skips private widget classes (_OWMirror), optional check_data(), hook json_equivalent(),
  arrays compared as lists, EmptyLightSource subclasses (geometrical sources) are light sources; JsonLoadActions.
- shadow4: S4Undulator saves code_undul_phot, S4Wiggler saves magnetic_field_periodic and file_with_magnetic_field.
- Tests: OASYS2-SHADOW4/tests (50): every widget rebuilds the object of the file; a loaded chain traces the same
  beam as shadow4; writer; menu upgrade. Real canvas (offscreen): menu load + run gives the same beam.

## Decisions (2026-12-21)
1. Upgrade of elements without shadow4 counterpart: S4Screen placeholder with the same name, reported.
2. Saved in the json:
   a. Movements (S4BeamlineElementMovements: flag, offsets, rotations); downgrade drops them (reported).
   b. Surface calculation (plane, sphere, ellipsoid, toroid, paraboloid, hyperboloid, conic, mesh; internal or
      external, cylinder, focusing parameters): saved and rebuilt on reload (step 2), so the trace is identical.
   c. Numerical meshes as built: the file name when built from a file (always the case in OASYS), the arrays
      when built from arrays (user scripts).
   The traced beam (input_beam) is never saved.
3. Menu: "Load SHADOW4 beamline from JSON file(s)/URL..." added at the end of the existing Shadow4 menu.
   JsonLoadMenu (syned-gui-2) gets plain loading methods callable from any menu entry; Syned and Wofry menus
   unchanged. Writer widget in Shadow4 Tools.
