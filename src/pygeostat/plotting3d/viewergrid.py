#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Several 3D scenes in one picture"""

#-----------------------------------------------------------------------------
# Imports
#-----------------------------------------------------------------------------
from numbers import Integral

from .viewer import Viewer


class ViewerGrid:
	"""
	Several :class:`Viewer <pygeostat.plotting3d.Viewer>` scenes arranged in a grid, like a matrix of
	2D plots, e.g. the blocks coloured by a continuous variable next to the drill holes coloured by
	category. Each scene stays a normal viewer (its own layers, slicer, camera and colour bars);
	make each one with :func:`gs.view3d() <pygeostat.plotting3d.view3d>` without passing ``viewer``.

	Parameters:
		viewers (list): the scenes, :class:`Viewer <pygeostat.plotting3d.Viewer>` objects, in the order
			they fill the grid, along the rows
		shape (tuple): (rows, columns) of the grid. If None, one row. It must have room for all the
			scenes; a spare cell stays empty
		titles (list): the title of each scene, one string per scene. If None, the names of the
			scene's layers (the ``label`` of :func:`gs.view3d() <pygeostat.plotting3d.view3d>`)

	Attributes:
		viewers (list): the scenes
		shape (tuple): (rows, columns)
		titles (list): the title of each scene

	Examples:
		>>> left = gs.view3d(blocks, 'Estimate', griddef=grid, label='Estimate')
		>>> right = gs.view3d(holes, 'Bitumen', trace=True, radius=30, label='Holes')
		>>> views = gs.ViewerGrid([left, right])
		>>> views.save_screenshot('compare.png')
	"""

	def __init__(self, viewers, shape=None, titles=None):
		viewers = list(viewers)
		if not viewers:
			raise ValueError("`viewers` must have at least one scene")
		for viewer in viewers:
			if not isinstance(viewer, Viewer):
				raise ValueError("`viewers` must be Viewer objects, not {}".format(type(viewer).__name__))
		if shape is None:
			shape = (1, len(viewers))
		shape = tuple(shape)
		if len(shape) != 2 or not all(isinstance(n, Integral) and not isinstance(n, bool) and n > 0 for n in shape):
			raise ValueError("`shape` must be (rows, columns), two whole numbers above 0")
		shape = (int(shape[0]), int(shape[1]))
		if shape[0] * shape[1] < len(viewers):
			raise ValueError("`shape` {} has no room for {} scenes".format(shape, len(viewers)))
		if titles is None:
			titles = [', '.join(layer.name for layer in viewer._layers) for viewer in viewers]
		elif len(titles) != len(viewers):
			raise ValueError("`titles` must have one title for each of the {} scenes".format(len(viewers)))
		self.viewers = viewers
		self.shape = shape
		self.titles = list(titles)
		self._linked = False

	def panel(self, views_folder='views'):
		"""
		The scenes next to each other in one page, in the shape of the grid, with the controls of
		:meth:`Viewer.panel() <pygeostat.plotting3d.Viewer.panel>` for one scene at a time: choose the
		scene in **Controls for**. Clicking a drill hole picks it in the chosen scene. Requires
		``pip install pygeostat[view3d-panel]``. In a notebook, make the result the last line of a cell to show it.

		Parameters:
			views_folder (str): folder for the saved views, see :meth:`Viewer.panel() <pygeostat.plotting3d.Viewer.panel>`

		Returns:
			panel (pygeostat.plotting3d.panel.Panel): the panel
		"""
		from .panel import Panel
		panel = Panel(self.viewers[0], views_folder, grid=self)
		for viewer in self.viewers:
			viewer._panel = panel
		return panel

	def link_cameras(self):
		"""
		Make the scenes turn together: when you let go of the mouse after turning or zooming one scene,
		the others take its viewing direction, its up direction and its zoom. Scenes of different
		coordinates and size are compared by their own size: each looks at its own centre, from as many
		of its own widths away as the turned scene is from its centre. Panning is not copied. It lasts as
		long as the scenes do. This works in the page of :meth:`panel` and in a window of :meth:`Viewer.show()
		<pygeostat.plotting3d.Viewer.show>`; a script that moves a camera, such as ``set_camera_view()``,
		does not move the others.
		"""
		if self._linked:
			return
		self._linked = True
		busy = []
		for source in self.viewers:
			def follow(*_, source=source):
				if busy:
					return
				busy.append(True)
				try:
					for other in self.viewers:
						if other is not source:
							_copy_camera(source.plotter, other.plotter)
				finally:
					busy.pop()
			source.plotter.iren.add_observer('EndInteractionEvent', follow)

	def save_screenshot(self, filename, dpi=100):
		"""
		Save the scenes side by side as one picture. Each scene is drawn as it is now, with its title
		above it. Every cell has the size of the largest window, so give the scenes the same window
		size (a smaller one is scaled up to fit).

		Parameters:
			filename (str): file to write, e.g. ``'compare.png'``
			dpi (int): resolution of the picture. At the default of 100 the picture is as wide as the
				windows of the row; the title adds 0.4 inch to the height of each row
		"""
		from matplotlib.figure import Figure
		images = [viewer.plotter.screenshot(return_img=True) for viewer in self.viewers]
		rows, columns = self.shape
		cell_height = max(image.shape[0] for image in images) / dpi
		cell_width = max(image.shape[1] for image in images) / dpi
		title_height = 0.4
		figure = Figure(figsize=(columns * cell_width, rows * (cell_height + title_height)), dpi=dpi)
		axes = figure.subplots(rows, columns, squeeze=False)
		for number, ax in enumerate(axes.ravel()):
			ax.axis('off')
			if number < len(images):
				ax.imshow(images[number])
				ax.set_title(self.titles[number])
		figure.tight_layout()
		figure.savefig(filename, dpi=dpi)


def _copy_camera(source, target):
	"""Point the camera of the ``target`` plotter as the ``source`` camera points at its scene: the same
	direction and up, from the same number of scene widths away, looking at the target's own centre"""
	import numpy as np

	def centre_and_width(plotter):
		bounds = np.array(plotter.bounds, dtype=float).reshape(3, 2)
		return bounds.mean(axis=1), np.linalg.norm(bounds[:, 1] - bounds[:, 0])

	camera = source.camera
	_, source_width = centre_and_width(source)
	centre, width = centre_and_width(target)
	if not source_width or not width:
		return          # a scene with no width (one sample) has no size to compare by
	offset = np.array(camera.position) - np.array(camera.focal_point)
	scale = width / source_width
	target.camera.focal_point = tuple(centre)
	target.camera.position = tuple(centre + offset * scale)
	target.camera.up = camera.up
	target.camera.view_angle = camera.view_angle
	target.camera.parallel_projection = camera.parallel_projection
	target.camera.parallel_scale = camera.parallel_scale * scale
	target.render()
