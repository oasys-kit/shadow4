# Plan: SYNED json in shadow4 and OASYS2-SHADOW4 (same pattern as wofry)

Branches: `syned-ai` from shadow4 `master` and OASYS2-SHADOW4 `main`. The old shadow4 syned-ai (commit 372e7f9,
s4_init_kwargs approach, PLAN_SYNED_AI.md) is kept as `syned-ai-old`, for reference only.
Ask before every commit/push. Loader for OASYS: syned-gui-2 (`syned_gui.json_loading`), as for wofry.

## 0. Status (from a first look; step 1 measures it)
- shadow4 0.2.7 is installed as a copy, not editable: reinstall `pip install -e` (shadow4, OASYS2-SHADOW4).
- ~150 S4 classes; 69 beamline elements (S4*Element: optical element + coordinates + movements + input beam).
- Known (syned plan, section 5): sphere mirror reloads but traces differently (surface not rebuilt);
  SourceGeometrical keys "f_color " / "f_foher " (trailing space) never saved; movements not saved.
- Sources: S4*LightSource (undulator, BM, wiggler, Gaussian undulator) on syned LightSource;
  geometrical / from-file / from-beamlines sources on EmptyLightSource.

## 1. Tests (shadow4, pytest)
- For each class (sources, optical elements, element wrappers, beamline): non-default values -> json ->
  reload -> same class, every constructor argument equal, same traced beam (fixed seed). Known bugs xfail.

## 2. Fix what is saved (shadow4)
- Support text for every constructor argument; from_json_dictionary() where the constructor builds internals
  (curved surfaces, crystals, gratings, multilayers, lenses...).
- S4BeamlineElement: save movements; never save the input beam.
- S4Beamline: one json for source + all elements reruns the trace.

## 3. Clean up (shadow4): examples and docs (json.rst), remove old json helpers if any.

## 3b. Compatibility syned <-> shadow4
- Downgrade: syned.util.downgrade as is (S4* -> first syned class). To check: geometrical source -> EmptyLightSource
  (nothing kept: report it); S4 element wrappers -> BeamlineElement.
- Upgrade: shadow4/upgrade.py, syned class -> S4 class (Mirror -> S4 conic/sphere/ellipsoid... by surface shape,
  Slit/BeamStopper -> S4Screen, Crystal, Grating, Multilayer, Lens/CRL, IdealLens); source settings
  (number of rays, seed...) from arguments; no counterpart -> S4Empty/S4Screen placeholder, reported.
- Python functions + command line; test: syned -> upgrade -> downgrade gives the original.

## 4. OASYS2-SHADOW4
- config_from_json (sources, optics); per widget syned_classes(), populate_specific_from_syned(),
  accepts_syned() where several widgets share a class (e.g. screen/slits vs empty element, CRL vs lens).
- json_link_channel = "Shadow Data"; shared code in gui/ (like wofry gui/syned_json.py); loader from
  syned-gui-2 only (no dependency on OASYS2-SYNED).
- Menu Shadow4: add "Load SHADOW4 beamline from JSON file(s)/URL..." to the existing Shadow4 menu (JsonLoadMenu);
  plain syned files upgraded. Writer widget "Shadow4 Beamline File Writer" (shadow4 or plain syned json).
- Tests with a fake canvas; real canvas: loaded chain traces the same beam as shadow4 directly.

## Decisions for you
1. Elements without shadow4 counterpart on upgrade: S4Screen placeholder (as wofry) or S4Empty?
2. Movements and the S4 "decorators" (e.g. footprint, mirror errors): save them all (my proposal)?
3. Existing Shadow4 menu: add the load entries there, or a separate menu?
