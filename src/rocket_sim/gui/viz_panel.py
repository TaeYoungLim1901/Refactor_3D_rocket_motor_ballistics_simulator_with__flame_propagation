"""Right panel: embedded pyvista 3D view of the burning grain.

Renders the actual solid unburned-propellant volume (clip_scalar on the
phi field), not a thin isosurface shell -- see viewer.phi_to_solid_volume.
"""

from PySide6.QtWidgets import QVBoxLayout, QWidget
from pyvistaqt import QtInteractor

from rocket_sim.viewer import phi_to_solid_volume


class VizPanel(QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.plotter = QtInteractor(self)
        layout.addWidget(self.plotter.interactor)
        self.plotter.add_axes()
        self.plotter.set_background("white")
        self._grid_meta = None
        self._outer_radius = None

    def set_grid(self, grid, outer_radius=None):
        self._grid_meta = (grid.dx, grid.dy, grid.dz, (grid.x[0], grid.y[0], grid.z[0]))
        self._outer_radius = outer_radius
        self.plotter.clear_actors()
        self.plotter.reset_camera()

    def clear(self):
        self._grid_meta = None
        self._outer_radius = None
        self.plotter.clear_actors()

    def update_solid_volume(self, phi):
        if self._grid_meta is None:
            return
        dx, dy, dz, origin = self._grid_meta
        mesh = phi_to_solid_volume(phi, dx, dy, dz, origin=origin, outer_radius=self._outer_radius)
        if "grain" in self.plotter.renderer.actors:
            self.plotter.remove_actor("grain")
        if mesh is not None:
            self.plotter.add_mesh(mesh, name="grain", color="tan", smooth_shading=True)
        self.plotter.render()
