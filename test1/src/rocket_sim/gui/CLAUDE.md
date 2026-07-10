# rocket_sim.gui — editing rules

PySide6 (NOT PyQt5). Five tabs: Parameters / 3D View / Graphs / Motor
Statistics / Theory. Worker QThread owns the simulation; GUI never touches
numpy/VTK state directly.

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
  m_prop, port_area0, g_max. Add keys, never rename.
- Dirty-flag: every new config widget MUST be registered in `ParamPanel.
  _watch(...)` or Start won't reconfigure after the user edits it. `_watch`
  branches on widget type (QComboBox → currentIndexChanged, QCheckBox →
  toggled, else valueChanged) — add a branch for any new widget class.
- `get_config()` carries `propellant` (a `propellant.Propellant`) and
  `erosive_enabled`. StatsPanel takes the propellant through `meta` and reads
  rho_p / gamma from it; it must never fall back to the KNSB constants when a
  propellant is present (volume loading and Cf_ideal depend on them).
- theory_panel text is checked against the code, not decoration: it states the
  volume-derived mass source, sub-cell reinit, and erosive-off default. If the
  physics moves, move it too.
- Ignition combo is never locked by shape anymore (G5 generalized flame
  spread to every shape); do not reintroduce a shape-based full-core lock.
- Grid size is never rejected. `ParamPanel.grid_cost()` (which includes the
  playback frame cache, so it depends on dt_macro/max_time too — both are
  wired to `_update_grid_readout`) feeds `MainWindow._confirm_grid_cost`,
  a Yes/No dialog shown only past the soft limit. `_configure` then calls
  `make_grid_isotropic(..., warn_over_soft_limit=False)`.

## Layout decisions (user-driven; don't regress)
- ParamPanel = three side-by-side columns (Grain | Chamber+Sim+buttons |
  Nozzle+sketch), total height must stay under ~700 px.
- Plots: 2x2 (Pc, F / Ab, Kn), each axes `set_box_aspect(2/3)`. Kn needs
  `plot_panel.set_throat_area(At)` at configure time.
- Nozzle sketch is SCHEMATIC by design: throat pinned center, drawn
  half-gap fixed at 1 unit, radii clamped to 1.2–2.8x, only angles true.
- Diameter convention: all bore/OD widgets are diameters (mm), halved
  exactly once in `get_config()`; backend dataclasses stay radius-based.
- `get_config()` returns None after its own QMessageBox on invalid input;
  `MainWindow._configure` returns False then — preserve that contract.

## Testing
- Offscreen (`QT_QPA_PLATFORM=offscreen`) is fine for ParamPanel/PlotPanel/
  StatsPanel/TheoryPanel, but importing main_window pulls in viz_panel →
  VTK, which CRASHES offscreen. Test MainWindow natively without exec().
- StatsPanel: `update_stats(history, m_prop, meta)`;
  `write_csv(path)` is split from the file dialog for headless tests.
- Theory tab uses matplotlib mathtext: **no `\begin{cases}`, no `\text{}`**
  (use `\mathrm{}`); a bad string raises only at first draw, so smoke tests
  must force a render (savefig).
- Matplotlib canvases consume wheel events, starving an enclosing
  QScrollArea -- static canvases must override `wheelEvent` with
  `event.ignore()` (see theory_panel._StaticCanvas).
- param_panel.py uses numpy (`np`) in the DXF load/export callbacks -- keep
  `import numpy as np` at module top. A missing import throws inside a Qt
  slot (prints to terminal, no crash) so it silently half-completes the
  action; test callbacks headlessly, not just by clicking.
