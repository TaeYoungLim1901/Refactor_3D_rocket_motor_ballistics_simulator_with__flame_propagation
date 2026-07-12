# rocket_sim.gui — editing rules

PySide6 (NOT PyQt5). Single window since Step 5.2: a File menu over a splitter
— MotorPanel (grain list + ignition + propellant + chamber + nozzle + engine
choice) on the left, Results / Statistics / 3D View tabs on the right (Theory
moved to Help > Theory... at 5.5). Worker QThread owns the simulation; GUI
never touches numpy/VTK state directly.

## Engines in the GUI (Step 5.2)
- The engine combo (`MotorPanel.engine()`) selects `3d` / `0d_qs` / `0d_ode`.
  `MainWindow.start` branches: 3d takes the stepping path below; the 0D
  engines run WHOLESALE in `SimWorker.run_0d` (one queued call, one
  `sim0d_done` payload with the channel table). There is no pause for 0D; the
  Start button is disabled until the payload returns.
- 0D plots reconstruct Ab from the `kn` channel against the eroded throat
  (`kn * pi/4*(Dt+dThroat)^2`), exact at zero erosion. `port_area0` is
  computed in the worker (regression_for on the aft grain), None for an end
  burner.
- Engine-inapplicable widgets are grayed per choice (`_on_engine_changed`):
  voxel/dt_macro/max_time/erosive/ignition-mode are 3D-only, `timestep_0d` is
  0D-only, the igniter feeds 3d and 0d_ode but not 0d_qs (no chamber state).
- Which MOTORS an engine can run is `motor.MotorConfig.validate()`'s job,
  surfaced at Start (`_validated_config`): >1 grain on 3d, endburner on 3d.
  The editor never hides shapes to enforce engine limits.

## Multi-grain viz (Step 7.4)
- VizPanel renders SLOTS: `set_grids([(grid, z_offset, outer_radius), ...])`
  forward-to-aft, one FrameCache per slot; `set_grid` wraps a one-slot stack
  (pre-7.4 callers untouched). `cache_frame` takes one phi per slot (a bare
  array = one slot); `_merged_mesh` merges the per-slot meshes (origins shifted
  by z_offset) into one stacked mesh -- the single-grain path yields the
  identical un-merged mesh. Worker payloads carry `phis` (one per grain) beside
  the legacy `phi` key (append-only contract).

## Video time is NOT dt_macro (8.1 gate follow-up)
The exporter wrote one frame per macro step at a fixed 30 fps, so playback speed
was `30 * dt_macro` — **an accident of a physics parameter**. On the defaults
that is 1.45x real time: a 2.5 s burn became a 1.7 s video whose last fifth went
by in 0.2 s, and the gate report was "the mp4 ends before combustion finishes".
It did not — every frame was there, 99.4% consumed in the last one. It was too
fast to see.

- `export_animation` asks for a **video length in seconds** (default = the burn's
  own duration = real time) and renders from SIMULATED time via
  `animation.phi_at`, which linearly interpolates phi between macro steps. That
  is why a longer video is *smoother* rather than *held*: 52 macro steps become
  185 distinct states at 3x slow. Legitimate, not a trick — the front advances by
  `phi -= r*dt`, so phi really is near-linear across one (sub-cell) step.
- `animation.EXPORT_FPS = 25`, not 30. **A GIF stores frame delays in
  centiseconds**, so 1/30 s = 3.33 cs cannot be represented; every writer rounds
  it, and that rounding *is* the "choppy". 1/25 s = 4 cs exactly.
- Playback (the slider, `_meshes`) still uses one mesh per macro step, but the
  Play transport is now WALL-CLOCK too: the 30 Hz timer only polls — each tick
  maps elapsed wall time onto simulated time and shows the covering frame via
  `animation.frame_index_at`. One-frame-per-tick was the same `fps * dt_macro`
  accident, on screen. Only export interpolates phi; playback picks among the
  existing meshes.

## VTK is lazy (Step 5.2) — keep it that way
- `main_window` does NOT import viz_panel at module level. The 3D View tab
  holds a checkbox; its first toggle runs the import (`_enable_viz`) and
  swaps the real VizPanel in. A 0D user never starts VTK, and main_window now
  imports offscreen — which is what makes `test_gui_main_window.py` possible,
  including the end-to-end 0D run across the worker thread.
- Frame caching and playback are guarded by `self.viz_panel is not None`.
  Frames are recorded only for runs STARTED while the view is enabled.
- The one thing offscreen cannot cover — the VTK activation itself — lives in
  `tools/gui_smoke_native.py` (native platform, pumps processEvents, never
  exec()). Run it after touching main_window/viz_panel.

## Grain list & forms (Step 5.2)
- `MotorPanel._grains` is a list of `GrainSpec`; the 0D engines simulate
  stacks, so multi-grain documents display and round-trip (5.1 warned and
  showed only the first). Add/Edit go through `editor_dialogs.GrainDialog`
  wrapping `grain_forms.GrainForm`; validation runs on OK and an invalid
  geometry keeps the dialog open.
- The COMPONENT forms (Nozzle/Propellant/Chamber/Ignition/Simulation) live in
  persistent `ComponentDialog`s, but their widgets ARE the panel's state --
  the same objects `to_motor_config` reads and `_watch` watches (a test pins
  the sharing). Edits apply live; the dialog's only button is Close. Grain
  dialogs are by-value with Cancel; component dialogs are by-reference
  without. Do not "fix" either into the other.
- `grain_forms.draw_grain_cross_section(ax, grain)` sketches the initial
  cross-section from `core_boundary_polylines` -- the same field the
  simulator seeds, so the preview IS what would burn (DXF checks included).
  Used live in GrainForm (invalid mid-edit geometry draws the validator's
  message instead) and for the selected grain under the panel's list.
- `GrainForm.grain()/set_grain()` are hand-written inverses — extend BOTH when
  adding a grain field. Same for `MotorPanel.to_motor_config()/
  apply_motor_config()`. These are the ONLY places the diameter<->radius (x2)
  and igniter g<->kg (x1e3) boundaries are crossed in both directions; the
  m<->mm widget round trip costs an ulp, so tests compare rel=1e-9, not
  bitwise.
- Every shape in `motor.GRAIN_TYPES` is offered, endburner included (its
  inhibited-ends combo is disabled — openMotor's EndBurningGrain has no such
  property and ric.py refuses to write one). A shape offered without a
  validator accepted impossible geometry once; a test pins the sets equal.

## Units & the propellant library (Step 5.4)
- SI everywhere except the glass. `units.preferences` (module singleton,
  persisted to the user config dir — never into the motor document) holds the
  per-quantity selection; `LengthSpin` STORES millimeters always and only
  renders the active unit via textFromValue/valueFromText, so a unit switch
  cannot move a stored value (test-pinned bit-exact round trip). Length
  fields use LengthSpin; angles/efficiencies/seconds/grams keep the plain
  `spin`. The psi factor is openMotor's own 6895.
- Plot channel KEYS are unit-less ("Pressure", not "Pressure [MPa]") — they
  are combo entries and must survive a unit switch; units live in axis
  labels, minted per run. Inputs re-render immediately on a preference
  change; plots/statistics pick units up on the NEXT run (the preferences
  dialog says so).
- The propellant combo merges `BUILTIN_PROPELLANTS` (read-only reference
  data) with the user library (`fileio/propellants.py`, YAML in the config
  dir). `propellant_editor.PropellantEditor` clones/edits/deletes user
  entries and refuses built-in names; Save validates through the same
  Propellant/PropellantTab constructors the engines use. The motor DOCUMENT
  always embeds its propellant in full, so a .rsim opens on a machine
  without the library — a name found in the library but with different data
  loads with a warning that the LIBRARY version wins on the next run/save.
- `document.MotorDocument` is the File menu's controller: it owns the current
  `.rsim` path and an unsaved-changes flag, runs the dialogs, and drives the
  panel through its adapters (duck-typed: 5.2 swapped ParamPanel for
  MotorPanel without touching it). Load actions (New/Open/Import) that
  succeed also `reset()` the run via `MainWindow._load_action`.
- Two dirty flags, do not conflate: `MotorPanel._is_modified` asks whether the
  next Start must reconfigure the 3D solver (Start clears it); the document's
  `dirty` asks whether there are unsaved edits (save/load clears it). Both are
  fed by `config_changed` but cleared at different times.
- An imported `.ric` opens untitled and its engine tag (0d_qs, from
  fileio/ric.py) now really selects the quasi-steady engine in the combo.
- `RsimExtras.chamber_diameter/length` exist ONLY so the bore round-trips (the
  engines read `vc_extra`, which cannot reconstruct it). 0 means unset:
  `_apply_chamber` hugs the grain stack's widest OD and folds any `vc_extra`
  into added length. Optional in `from_dict`, so a pre-5.1 `.rsim` loads.

## Undo/Redo & result exports (Step 5.5)
- `undo.UndoStack` is SNAPSHOT-based: it watches `config_changed`, debounces
  bursts (COALESCE_MS), snapshots via `to_motor_config(quiet=True)` and
  re-applies via `apply_motor_config`. Consequences: invalid mid-edit states
  are silently skipped (history holds only serializable states), applying a
  snapshot fires config_changed but the `_applying` guard keeps the echo out
  of the history, and undo/redo `flush()` first so Ctrl+Z right after typing
  undoes THAT edit. Document loads call `undo_stack.reset()` (a load is a
  baseline, not an edit). Don't switch to per-widget commands — the adapters
  are the only serialization that exists, and snapshots cannot drift from
  them.
- `to_motor_config(quiet=True)` returns None on invalid input WITHOUT the
  dialog; the default (quiet=False) contract is unchanged.
- Ctrl+Z/Ctrl+Y are routed by an APPLICATION event filter
  (`MainWindow.eventFilter`), not by the menu shortcuts alone: motor edits
  happen in MODAL component dialogs, where the menu is unreachable and a
  focused spin box's line edit accepts the Ctrl+Z ShortcutOverride for its
  own one-keystroke TEXT undo (the 5.5 gate finding -- "undo only reverts
  the value I just typed"). Scope: the main window + ITS ComponentDialogs
  (live widgets, undo shows in the open dialog). Deliberately out of scope:
  GrainDialog (edits a copy -- undoing the panel under it would desync the
  form), propellant editor and export dialogs (own state; their text fields
  keep local editing keys). Edit-menu aboutToShow flushes the debounce so
  Undo is never wrongly grayed.
- Result exports (File menu) arm on a FINISHED run and disarm on reset:
  `_last_channels` holds the SI channel table (0D: the sim0d payload; 3D:
  history re-keyed time/pressure/force/ab). `fileio/csv_export.py` writes SI
  on purpose — "SI ends at the glass" and a CSV is a data file, not glass
  (openMotor converts to display units; we deliberately do not).
- `fileio/eng.py` follows openMotor's engExporter conventions (header field
  order, trailing zero-thrust point, +0.01 N bump at t=0, ';' terminators,
  impulse letters that send an exact class boundary UP), with ONE deliberate
  departure: decimation to <= 32 real samples keeping first/peak/last —
  openMotor writes every sample and some RASP readers choke.
- Help > Theory... wraps TheoryPanel in a lazily created dialog; About holds
  the openMotor credit. The Theory TAB is gone — don't re-add it.

## Two-phase & grain temperature (Step 6.2)
- `Propellant` carries psi/cs/sigma_p/t_ref (defaults = exact no-ops);
  `RsimExtras.grain_temp` (K) is the soak temperature. The corrections are a
  PROPELLANT TRANSFORMATION (`ext/twophase.effective_propellant`) applied at
  the two engine intakes only: `sim0d.run_0d` and `worker_config_from_motor`.
  At the defaults it returns the SAME object -- bit-identity is structural,
  which is why the golden suites pin it. Never apply it inside an engine
  loop (the returned propellant has psi/sigma zeroed, so double application
  is the identity, but the intake is the one sanctioned call site).
- The grain-temperature widget shows CELSIUS and the document stores KELVIN;
  the +-273.15 happens exactly once in each panel adapter.
- psi belongs to GAS-phase (k, T0, M) tabs only. The built-ins are already
  equilibrium mixture properties (that is what openMotor simulates) -- psi on
  top of them double-counts the condensed phase. The editor tooltip says so.

## Hardware sizing (Step 6.3)
- A sixth component row, "Hardware", holds the INPUTS (material, chosen
  wall, MEOP margin, SF, liner/casting tube) in RsimExtras -- watched,
  undo-able, document round-tripped. case_wall = 0 means "not sized" and
  hides the statistics rows. The VERDICT lives in the Statistics tab and the
  post-run warning, both through the one `ext/hardware.size_case` call so
  they cannot disagree. Thin-wall hoop stress only; t/D > 0.1 is flagged,
  not silently extrapolated. Case mass is the TUBE only (the label says so).
- "Apply liner/tube to grain OD" is the ONE thing that mutates the motor,
  and it is an explicit button (MASTER_PLAN 6.3: no silent geometry
  changes), atomic: if bore - 2(liner+tube) would invalidate any grain,
  nothing changes.

## Thermochem tab generation (Step 6.4b)
- The editor's "Generate tabs from thermochem..." refills k/T0/M from NASA
  CEA (live rocketcea when importable, the baked
  `data/thermochem/*.json` otherwise) while every band KEEPS the (a, n) of
  whichever current tab covers its midpoint -- thermochemistry never touches
  the ballistic law. Nothing lands in the library until the user saves.
- M is the EFFECTIVE-M convention (`ext/thermochem.effective_molar_mass`):
  CEA's raw chamber MW must NOT go into a tab -- our frozen-flow c* formula
  would overstate CEA's equilibrium c* by several percent. Solve M so our
  formula reproduces CEA's c*; on KNSB this lands at 39.8 g/mol, on top of
  openMotor's effective 39.9 (the external cross-check). Generated tabs mean
  psi = 0 -- the two-phase effect is already inside M_eff; layering Step
  6.2's psi on a generated tab double-counts.

## Test-data overlay & characterization (Step 6.1)
- `ext/characterize.py` + `fileio/testdata.py` are Qt-free; NO engine imports
  them (adding/removing an extension can never move a golden — pinned by the
  full suite staying bit-identical).
- The overlay is stored SI in `MainWindow._test_data` and RE-MINTED into
  display units at every run start (`_push_overlay` after begin_run/
  set_data) — display units are per-run, and the overlay must follow.
  PlotPanel._overlays deliberately SURVIVES reset/begin_run/set_data (the
  point is comparing against the next run); only "Clear overlay" drops it.
- `CharacterizeDialog` reads the motor ONCE through `_validated_config()`
  (same gate as a run). The single-test fit first computes eta_cstar from
  the MEASURED mass, then inverts the same chain the engines run forward
  (`cd*pc*at/(eta*c*_ideal)`); thermochemistry (k/T0/M) for c*_ideal comes
  from `get_tab(p_avg)`. "Write fit to library" creates a NEW user
  propellant (single tab over the measured range, k/t/m copied from the
  source) — it never overwrites the source propellant. "Apply eta" sets the
  panel's cstar_eff spin (watched -> undoable, reconfigures next Start).
- The plumbing test synthesizes a burn from the DIALOG'S OWN constants and
  demands the fit return the constructed (a, n, eta) — if someone rewires
  At/Cd/rho/c*, that test fails before a user mis-fits a propellant.

The stats panel's ISP row is labelled **"Delivered ISP"** and divides total
impulse by the LOADED propellant mass — so it is sensitive to how much of the
grain the model lets burn, not just to c* and Cf.

## Threading & stepping contract (fragile — read before touching)
- Re-arm pattern: exactly ONE step-request chain may exist. Each
  `step_done` → `_on_step_done` schedules at most one next request
  (QTimer.singleShot). `SimWorker.configure` emits the **t=0 initial
  sample**, and THAT arms the chain after a configure — `start()` must NOT
  also call `_request_step()` in the just-configured branch (double-arming
  interleaves two chains → overlapping step requests).
- `step_done` payload keys: t, pc, thrust, ab, phi, active, burned_out,
  m_prop, port_area0, g_max. `sim0d_done` keys: success, alerts, channels,
  burn_time, impulse, propellant_mass, peak_mass_flux, port_area0. Add keys,
  never rename.
- Dirty-flag: every new config widget MUST be registered in `MotorPanel.
  _watch(...)` or Start won't reconfigure after the user edits it. `_watch`
  branches on widget type (QComboBox → currentIndexChanged, QCheckBox →
  toggled, else valueChanged) — add a branch for any new widget class. Grain
  LIST mutations call `_mark_modified()` explicitly.
- `worker_config_from_motor(config)` derives the 3D worker dict from the
  MotorConfig — the single config path since 5.2. It carries `propellant` and
  `erosive_enabled`; StatsPanel takes the propellant through `meta` and reads
  rho_p / gamma from it; it must never fall back to the KNSB constants when a
  propellant is present (volume loading and Cf_ideal depend on them).
- theory_panel text is checked against the code, not decoration: it states the
  volume-derived mass source, sub-cell reinit, and erosive-off default. If the
  physics moves, move it too.
- Ignition combo is never locked by shape anymore (G5 generalized flame
  spread to every shape); do not reintroduce a shape-based full-core lock.
- Grid size is never rejected. `MotorPanel.grid_cost()` (which includes the
  playback frame cache, so it depends on dt_macro/max_time too — both are
  wired to `_update_grid_readout`) feeds `MainWindow._confirm_grid_cost`,
  a Yes/No dialog shown only past the soft limit. `_configure_3d` then calls
  `make_grid_isotropic(..., warn_over_soft_limit=False)`.

## Results area (Step 5.3; revised at its gate)
- PlotPanel is ONE plot with a channel combo over a time slider. It started
  as a 2x2 grid of selectable cells; the user cut it to a single large plot
  ("with a combo, four panes are redundant") — do not bring the grid back.
  It is deliberately physics-dumb: main_window prepares every series
  (`_series_from_channels` — display units, one column per grain, legend
  names) and the panel only stores/selects/draws. Two feeds:
  `set_data(time, series, default)` for 0D wholesale, `begin_run` +
  `append_sample` for the stepped 3D path. Introspect with `sample_count()` /
  `series(name)` — the old `t_data`/`pc_data` lists are gone.
- Live axes must never autoscale per sample: that refit every macro step and
  visibly wobbled the plot (user gate feedback). `_expand_only_limits` grows
  the limits only when data exceeds them, in 25% headroom jumps; the final
  redraw (`live=False`) snaps to a tight fit. A test pins never-shrinks and
  zero rescales on falling samples.
- The slider emits `cursor_moved(index)`; main_window routes it to
  `viz_panel.show_time(t)` for a finished 3D run with the view enabled
  (nearest cached frame; frames only cover the burning phase, so blowdown
  times park on the last frame).
- There is NO grain-regression image beside the plot. It was built (web-map
  imshow + front contour, then an emptying-out rendering) and CUT at the 5.3
  gate: a 0D burn returns instantly, so it never read as animation, and the
  editor column's cross-section preview already answers "what shape is
  this". Don't resurrect it without being asked. If a per-grain web display
  ever returns, remember web maps are indexed [x, y] ("ij") — imshow/contour
  need `.T` + `origin="lower"` or asymmetric ports render mirrored.

## Layout decisions (user-driven; don't regress)
- MotorPanel = ONE narrow fixed-width column (430 px scroll area, vertical
  bar only): grain list + preview, component list + Edit, engine + run
  buttons. NOT a splitter and NOT side-by-side columns — the first 5.2 layout
  did both and the gate rejected it (inputs buried, horizontal scrolling).
  The user explicitly asked for a fixed layout over an adjustable one.
- The document controller must never REFUSE to open a loadable file: an
  unrunnable motor (e.g. two grains on the 3D engine) opens with its
  validation errors as notes. Refusing trapped the user's own save — the
  gate bug. Running is what validation gates, at Start.
- Plots: 2x2 (Pc, F / Ab, Kn), each axes `set_box_aspect(2/3)`. Kn needs
  `plot_panel.set_throat_area(At)` at configure time.
- Nozzle sketch is SCHEMATIC by design: throat pinned center, drawn
  half-gap fixed at 1 unit, radii clamped to 1.2–2.8x, only angles true.
- Diameter convention: all bore/OD widgets are diameters (mm), halved
  exactly once at the GrainSpec/MotorConfig boundary; backend dataclasses
  stay radius-based.
- `to_motor_config()` returns None after its own QMessageBox on invalid
  input; `MainWindow._validated_config` returns None then — preserve that
  contract.

## Testing
- Offscreen (`QT_QPA_PLATFORM=offscreen`) covers everything except VTK
  activation: main_window imports offscreen since 5.2 (viz lazy), so the
  menu, the document, the adapters AND the queued 0D worker round trip are
  offscreen tests (`test_gui_main_window.py` pumps processEvents until
  `sim0d_done` lands). Only `_enable_viz` needs the native platform:
  `tools/gui_smoke_native.py`, never exec().
- StatsPanel: `update_stats(history, m_prop, meta)`;
  `write_csv(path)` is split from the file dialog for headless tests.
- Theory (Help dialog) uses matplotlib mathtext: **no `\begin{cases}`, no `\text{}`**
  (use `\mathrm{}`); a bad string raises only at first draw, so smoke tests
  must force a render (savefig).
- Matplotlib canvases consume wheel events, starving an enclosing
  QScrollArea -- static canvases must override `wheelEvent` with
  `event.ignore()` (see theory_panel._StaticCanvas).
- grain_forms.py uses numpy (`np`) in the DXF callbacks -- keep
  `import numpy as np` at module top. A missing import throws inside a Qt
  slot (prints to terminal, no crash) so it silently half-completes the
  action; test callbacks headlessly, not just by clicking.
