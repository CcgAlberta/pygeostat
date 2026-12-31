#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Variogram map plotting routines for the output of the CCG program varmap"""

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import MaxNLocator
from scipy.interpolate import RegularGridInterpolator

from .export_image import export_image
from .set_style import set_plot_style
from .utils import _format_axes, format_plot
from ..pygeostat_parameters import Parameters

_MISSING = -998.0  # varmap.exe writes -999 for lags with too few pairs


def read_varmap(varmap_file):
    """Read the file written by ``varmap.exe`` (the ``varmap.out`` of its parameter file).

    The file is a GSLIB grid: a title line, a line ``ncols nx ny nz xmn ymn zmn xsiz ysiz zsiz nsim``,
    the names of the columns, then one row per lag with the variogram, the number of pairs and the
    head and tail means and variances. The lags run fastest in x, then y, then z, then variogram. The
    lag of cell ``i`` is ``i - nxlag`` in units of ``dxlag``; the sizes of the lags are not stored in
    the file, so they must be given to the plot functions.

    Parameters:
        varmap_file (str or gs.DataFile): Path to the file written by ``varmap.exe``, or a
            :class:`gs.DataFile <pygeostat.data.data.DataFile>` of that file

    Returns:
        varmap (dict): ``'variogram'`` and ``'pairs'`` arrays with the shape
        ``(nvariograms, nz, ny, nx)``. Lags that the program marked as missing (too few pairs) are
        ``nan`` in ``'variogram'``.
    """
    varmap_file = getattr(varmap_file, 'flname', varmap_file)
    with open(varmap_file) as fh:
        fh.readline()
        ncols, nx, ny, nz = (int(v) for v in fh.readline().split()[:4])
        for _ in range(ncols):
            fh.readline()
        rows = np.loadtxt(fh, ndmin=2)
    ncell = nx * ny * nz
    if rows.shape[0] % ncell != 0:
        raise ValueError('{} has {} rows, which is not a multiple of nx*ny*nz = {}'.format(
            varmap_file, rows.shape[0], ncell))
    nvar = rows.shape[0] // ncell
    shape = (nvar, nz, ny, nx)
    variogram = rows[:, 0].reshape(shape)
    return {'variogram': np.where(variogram <= _MISSING, np.nan, variogram),
            'pairs': rows[:, 1].reshape(shape)}


def _lag_sizes(varmap_file, dxlag, dylag, dzlag=None, use_z=False):
    """The path of the file and the lag distances. The lag distances are not stored in ``varmap.out``: they
    are the ones given, or the cell sizes of the lag grid (``griddef``) of a ``gs.DataFile``."""
    griddef = getattr(varmap_file, 'griddef', None)
    path = getattr(varmap_file, 'flname', varmap_file)
    if griddef is not None:
        with open(path) as fh:
            fh.readline()
            shape = tuple(int(v) for v in fh.readline().split()[1:4])
        if shape != (griddef.nx, griddef.ny, griddef.nz):
            raise ValueError('The lag grid of the DataFile is {} x {} x {} but {} has {} x {} x {} lags'.format(
                griddef.nx, griddef.ny, griddef.nz, path, *shape))
        sizes = (griddef.xsiz, griddef.ysiz, griddef.zsiz)
        for axis, n, minimum, size, given in zip('xyz', shape, (griddef.xmn, griddef.ymn, griddef.zmn), sizes,
                                                 (dxlag, dylag, dzlag)):
            # only a lag distance that is taken from the grid needs a grid centred on the zero lag, and z only matters
            # when it is used
            if given is None and (use_z or axis != 'z') and not np.isclose(minimum, -(n // 2) * size):
                raise ValueError('The lag grid of the DataFile must be centred on the zero lag: {}mn is {:g} but '
                                 'should be -nlag * lag size = {:g}'.format(axis, minimum, -(n // 2) * size))
        dxlag, dylag, dzlag = (given if given is not None else size for given, size in zip((dxlag, dylag, dzlag), sizes))
    if dxlag is None or dylag is None:
        raise ValueError('The lag distances are not stored in varmap.out: give dxlag and dylag, the lag distances '
                         'of the varmap.exe parameter file, or a gs.DataFile with the lag grid as its griddef, '
                         "for example gs.ExampleData('varmap')")
    return path, dxlag, dylag, dzlag


def _map_slice(varmap_file, dxlag, dylag, variogram, zlag):
    """The 2D map of one variogram and one z lag, with the x and y lag distances of its cells."""
    gam = read_varmap(varmap_file)['variogram']
    nvar, nz, ny, nx = gam.shape
    if not 1 <= variogram <= nvar:
        raise ValueError('variogram must be between 1 and {}, not {}'.format(nvar, variogram))
    nzlag = nz // 2
    if abs(zlag) > nzlag:
        raise ValueError('zlag must be between {} and {}, not {}'.format(-nzlag, nzlag, zlag))
    xs = (np.arange(nx) - nx // 2) * dxlag
    ys = (np.arange(ny) - ny // 2) * dylag
    return gam[variogram - 1, zlag + nzlag], xs, ys


def _direction_profile(interp, angle, hmax, step):
    """The variogram along a line from the centre of the map at ``angle`` degrees from the x axis,
    counter-clockwise."""
    h = np.arange(step, hmax + 1e-9, step)
    t = np.deg2rad(angle)
    return h, interp(np.column_stack([h * np.sin(t), h * np.cos(t)]))


def _map_interpolator(varmap_file, dxlag, dylag, variogram, zlag):
    gam, xs, ys = _map_slice(varmap_file, dxlag, dylag, variogram, zlag)
    return gam, xs, ys, RegularGridInterpolator((ys, xs), gam, bounds_error=False)


def _label_colorbar(colorbar):
    """Give the label of a colour bar the size of the tick labels (the style's label size is smaller than them)"""
    size = FontProperties(size=plt.rcParams['ytick.labelsize']).get_size_in_points()
    colorbar.ax.yaxis.label.set_fontsize(size)


def _polar_axes(ax, figsize):
    if ax is None:
        _, ax = plt.subplots(figsize=figsize, subplot_kw={'projection': 'polar'})
    elif ax.name != 'polar':
        raise ValueError("this kind needs a polar axis: plt.subplots(subplot_kw={'projection': 'polar'})")
    ax.set_theta_zero_location('N')
    ax.set_theta_direction(-1)
    ax.set_thetagrids(range(0, 360, 45), ['N{}\u00b0'.format(d) for d in range(0, 360, 45)])
    return ax


def _kind_polar(ax, figsize, interp, reach, rstep, azstep, cmap, vlim, cbar, cbar_label, found):
    ax = _polar_axes(ax, figsize)
    theta = np.deg2rad(np.arange(0, 360 + 1e-9, azstep))
    radii = np.arange(0, reach + 1e-9, rstep)
    rc = 0.5 * (radii[1:] + radii[:-1])
    tc = 0.5 * (theta[1:] + theta[:-1])
    rr, tt = np.meshgrid(rc, tc, indexing='ij')
    vals = interp(np.column_stack([(rr * np.cos(tt)).ravel(), (rr * np.sin(tt)).ravel()])).reshape(rr.shape)
    vmin, vmax = (None, None) if vlim is None else vlim
    mesh = ax.pcolormesh(theta, radii, np.ma.masked_invalid(vals), cmap=cmap, vmin=vmin, vmax=vmax)
    if cbar:
        _label_colorbar(ax.figure.colorbar(mesh, ax=ax, label=cbar_label, fraction=0.046, pad=0.1))
    if found is not None:
        for angle in (found['major'], found['minor']):
            azimuth = np.deg2rad(90.0 - angle)
            for side in (azimuth, azimuth + np.pi):
                ax.plot([side] * 2, [0, reach], ls='--', color='red', lw=1)
    ax.set_ylim(0, reach)
    # The distance labels are drawn above the map, on a light box so that they can be read on any colour,
    # and the azimuth labels are kept off the circle
    ax.set_axisbelow(False)
    ticks = [r for r in MaxNLocator(4).tick_values(0, reach) if r <= reach]
    ax.set_rticks(ticks)
    ax.set_yticklabels(['{:g}'.format(r) for r in ticks])
    ax.set_rlabel_position(22.5)
    for label in ax.get_yticklabels():
        label.set_bbox({'facecolor': 'white', 'edgecolor': 'none', 'alpha': 0.7, 'pad': 1})
    ax.tick_params(axis='x', pad=8)
    return ax


def _plane_quads(u_edges, v_edges, axes, fixed):
    """The cells of a plane as quadrilaterals ``(ncells, 4, 3)``, ordered along ``u`` then ``v`` (rows are
    ``v``). ``axes`` are the numbers (0, 1 or 2 for x, y or z) of ``u`` and ``v``; ``fixed`` is the
    coordinate of the plane on the third axis."""
    iu, iv = np.meshgrid(np.arange(len(u_edges) - 1), np.arange(len(v_edges) - 1))
    quads = np.full(iu.shape + (4, 3), float(fixed))
    for corner, (du, dv) in enumerate(((0, 0), (1, 0), (1, 1), (0, 1))):
        quads[..., corner, axes[0]] = u_edges[iu + du]
        quads[..., corner, axes[1]] = v_edges[iv + dv]
    return quads.reshape(-1, 4, 3)


def _kind_slices(varmap_file, dxlag, dylag, dzlag, variogram, slice_lags, axes, figsize, cmap, vlim, cbar, label, unit):
    """Three 3D boxes, each with one slice of the variogram volume: xy, xz and yz, through the zero lag or the
    lags ``slice_lags`` = (x lag of the yz slice, y lag of the xz slice, z lag of the xy slice)"""
    from matplotlib.cm import ScalarMappable
    from matplotlib.colors import Normalize
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    if dzlag is None:
        raise ValueError("kind='slices' needs dzlag, the lag distance in z of the varmap parameter file")
    volume = read_varmap(varmap_file)['variogram']
    nvar, nz, ny, nx = volume.shape
    if not 1 <= variogram <= nvar:
        raise ValueError('variogram must be between 1 and {}, not {}'.format(nvar, variogram))
    if nz == 1:
        raise ValueError("kind='slices' needs a volume (nzlag > 0), this file has one lag in z")
    gam = volume[variogram - 1]
    sizes = (nx, ny, nz)
    steps = (dxlag, dylag, dzlag)
    slice_lags = tuple(slice_lags)
    if len(slice_lags) != 3 or any(int(lag) != lag or abs(lag) > n // 2 for lag, n in zip(slice_lags, sizes)):
        raise ValueError('slice_lags must be three whole numbers of lags (x, y, z) between -{} and {}, -{} and {}, '
                         '-{} and {}, not {}'.format(nx // 2, nx // 2, ny // 2, ny // 2, nz // 2, nz // 2, slice_lags))
    lx, ly, lz = (int(lag) for lag in slice_lags)
    edges = [(np.arange(n + 1) - n // 2 - 0.5) * d for n, d in zip(sizes, steps)]
    # the values of each slice have the second axis of the plane as rows; the plane is at the lag of the third axis
    slices = (('xy', (0, 1), gam[nz // 2 + lz, :, :], 2, lz), ('xz', (0, 2), gam[:, ny // 2 + ly, :], 1, ly),
              ('yz', (1, 2), gam[:, :, nx // 2 + lx], 0, lx))
    if axes is None:
        fig = plt.figure(figsize=(15, 5) if figsize is None else figsize)
        axes = [fig.add_subplot(1, 3, i + 1, projection='3d') for i in range(3)]
    elif len(axes) != 3 or any(a.name != '3d' for a in axes):
        raise ValueError("kind='slices' needs a list of three 3D axes: plt.subplots(1, 3, subplot_kw={'projection': '3d'})")
    fig = axes[0].figure
    vmin, vmax = (np.nanmin(gam), np.nanmax(gam)) if vlim is None else vlim
    norm, cmap = Normalize(vmin, vmax), plt.get_cmap(cmap)
    names = ('x', 'y', 'z')
    for ax, (name, plane, values, third, lag) in zip(axes, slices):
        colors = cmap(norm(values)).reshape(-1, 4)         # a missing lag gets the transparent colour for bad values
        quads = _plane_quads(edges[plane[0]], edges[plane[1]], plane, lag * steps[third])
        ax.add_collection3d(Poly3DCollection(quads, facecolors=colors, edgecolors=colors, linewidths=0.3))
        ax.set_xlim(edges[0][0], edges[0][-1])
        ax.set_ylim(edges[1][0], edges[1][-1])
        ax.set_zlim(edges[2][0], edges[2][-1])
        ax.set_box_aspect((1, 1, 1))
        for axis, setter in zip(names, (ax.set_xlabel, ax.set_ylabel, ax.set_zlabel)):
            setter('Distance in {}'.format(axis) + (' ({})'.format(unit) if unit else ''))
        ax.set_title('{} slice'.format(name) if lag == 0 else '{} slice at {} = {:g}{}'.format(
            name, names[third], lag * steps[third], ' ' + unit if unit else ''))
    if cbar:
        _label_colorbar(fig.colorbar(ScalarMappable(norm, cmap), ax=list(axes), label=label, shrink=0.6))
    return axes


def varmap_directions(varmap_file, dxlag=None, dylag=None, variogram=1, zlag=0, window=None, angstep=2.0):
    """Estimate the directions of greatest and least continuity from a variogram map.

    For every direction the variogram is read along a line from the centre of the map (interpolated
    between the cells) and averaged up to the distance ``window``. The direction with the lowest
    average is the direction of greatest continuity and the direction with the highest average is the
    direction of least continuity; each is read from the map, so they are not exactly 90 degrees apart
    when the map is not a clean ellipse. When the map is nearly the same in every direction the
    estimates are weak (the averages in ``'mean'`` show how different the directions are). This is a
    simple estimate for a first look at a map, not a fitted model: the variogram is then calculated in
    these directions with ``gam`` or ``gamv``.

    Parameters:
        varmap_file (str or gs.DataFile): Path to the file written by ``varmap.exe``, or a ``gs.DataFile`` of
            it with the lag grid as its ``griddef``
        dxlag (float): Lag distance in x of the varmap parameter file. From the ``griddef`` if None
        dylag (float): Lag distance in y of the varmap parameter file. From the ``griddef`` if None
        variogram (int): Number of the variogram in the file, counted from 1 as in the parameter file
        zlag (int): Lag in z of the map to use when the file is a volume
        window (float): Distance along each direction that is averaged. Default is half of the
            shortest extent of the map
        angstep (float): Step of the directions that are tried, in degrees

    Returns:
        directions (dict): ``'major'`` and ``'minor'``, the angles in degrees from the x axis,
        counter-clockwise, in [0, 180); ``'angles'`` and ``'mean'``, the angles tried and the average
        variogram along each of them
    """
    varmap_file, dxlag, dylag, _ = _lag_sizes(varmap_file, dxlag, dylag)
    gam, xs, ys = _map_slice(varmap_file, dxlag, dylag, variogram, zlag)
    interp = RegularGridInterpolator((ys, xs), gam, bounds_error=False)
    if window is None:
        window = 0.5 * min(xs[-1], ys[-1])
    angles = np.arange(0, 180, angstep)
    step = 0.5 * min(dxlag, dylag)
    mean = np.array([np.nanmean(_direction_profile(interp, a, window, step)[1]) for a in angles])
    return {'major': float(angles[np.nanargmin(mean)]), 'minor': float(angles[np.nanargmax(mean)]),
            'angles': angles, 'mean': mean}


@set_plot_style
def varmap_plot(varmap_file, dxlag=None, dylag=None, variogram=1, zlag=0, dzlag=None, slice_lags=(0, 0, 0),
                kind='map', ax=None, figsize=None, cmap=None, vlim=None, cbar=True, cbar_label=None, directions=False, window=None, azstep=10.0,
                title=None, xlabel=None, ylabel=None, unit=None, grid=None, axis_xy=None,
                ticks=None, fontsize=None, xlim=None, ylim=None, background=None, plot_style=None,
                custom_style=None, output_file=None, **kwargs):
    """Plot the variogram map written by the CCG program ``varmap.exe``.

    A variogram map is the variogram for every separation vector, with the lag in x and in y as the
    axes and the centre at zero distance. Low values mean that pairs of points are similar, so a
    dark band through the centre shows the direction of greatest continuity.

    Note:
        This function plots the output of ``varmap.exe``, and the lag grid must match the one of its
        parameter file. The file stores the number of lags (``2 * nlag + 1`` in each direction) but not their
        distance, so the lag distances ``dxlag``, ``dylag`` (and ``dzlag`` for ``'slices'``) of the parameter
        file must be given. There is no default: without them the function raises a ``ValueError``, because
        a wrong lag distance would silently change the scale of the axes and the estimated directions.
        They can also be given as the cell sizes of the lag grid of a :class:`gs.DataFile
        <pygeostat.data.data.DataFile>` (its ``griddef``, for example ``81 -400 10`` for 40 lags of 10 m), as in
        ``gs.ExampleData('varmap')``; the grid must be centred on the zero lag and have the number of lags of
        the file.

    The views (``kind``) are ``'map'`` (Cartesian map), ``'polar'`` (the same map in polar
    coordinates, azimuths from north, clockwise) and ``'slices'`` (a 3D variogram map as three
    slices through the zero lag, in the xy, xz and yz planes, each in a 3D box). ``xlabel``, ``ylabel``,
    ``grid``, ``axis_xy``, ``ticks``, ``fontsize``, ``xlim``, ``ylim`` and ``background`` format the
    Cartesian map only; ``'polar'`` and ``'slices'`` do not use them, and ``'polar'`` has no ``unit``.

    Parameters:
        varmap_file (str or gs.DataFile): Path to the file written by ``varmap.exe``, or a ``gs.DataFile``
            of it with the lag grid as its ``griddef``
        dxlag (float): Lag distance in x of the varmap parameter file (the file does not store it). From the
            ``griddef`` of a ``gs.DataFile`` if None; otherwise it must be given
        dylag (float): Lag distance in y of the varmap parameter file. From the ``griddef`` if None
        variogram (int): Number of the variogram in the file, counted from 1 as in the parameter file
        zlag (int): Lag in z of the map to plot when the file is a volume (``nzlag > 0``)
        dzlag (float): Lag distance in z of the varmap parameter file. Only needed for ``'slices'``. From the
            ``griddef`` of a ``gs.DataFile`` if None
        slice_lags (tuple): For ``'slices'``, the lags of the three slices ``(x, y, z)``: the yz slice is at the
            x lag, the xz slice at the y lag and the xy slice at the z lag, counted in lags from the zero
            lag. ``(0, 0, 0)``, through the zero lag, if not given
        kind (str): ``'map'``, ``'polar'`` or ``'slices'``
        ax (mpl.axis): Matplotlib axis to plot the figure. ``'polar'`` needs a polar axis and
            ``'slices'`` a list of three 3D axes; they are created if None
        figsize (tuple): Figure size (width, height)
        cmap (str): Any Matplotlib colormap, or one that another package registers, for example ``'cmo.balance'``
            of cmocean. ``'RdBu_r'``, a diverging map, if None
        vlim (tuple): Limits of the colour scale ``(lower, upper)``. The range of the values if None
        cbar (bool): Draw a colorbar
        cbar_label (str): Label of the colorbar. ``'$\\gamma(h)$'`` if None
        directions (bool): Draw dashed lines through the centre in the directions of greatest and
            least continuity, estimated by :func:`varmap_directions`
        window (float): ``window`` of :func:`varmap_directions`
        azstep (float): Size of the azimuth bins of ``kind='polar'``, in degrees
        title (str): Title for the plot
        xlabel (str): X-axis label. ``'Distance in x (m)'`` if None, with the unit of ``unit``
        ylabel (str): Y-axis label
        unit (str): Unit of the distances. ``gs.Parameters['plotting.unit']`` if None
        grid (bool): Plots the major grid lines if True. Based on Parameters['plotting.grid'] if None
        axis_xy (bool): GSLIB-style axis visibility. Based on Parameters['plotting.axis_xy'] if None
        ticks (bool, float or dict): see :func:`gs.plotting.utils._format_ticks`
        fontsize (float or dict): see :func:`gs.plotting.utils._format_fontsize`
        xlim (tuple): Limits of the x axis. The extent of the map if None
        ylim (tuple): Limits of the y axis. The extent of the map if None
        background (color): Colour of the plotting area, which shows where lags have too few pairs
        output_file (str): Output figure file name and location
        **kwargs: Optional keyword arguments for
            :func:`gs.export_image() <pygeostat.plotting.export_image.export_image>`

    Returns:
        ax (mpl.axis): Matplotlib axis, or the list of the three 3D axes of ``'slices'``

    Examples:
        A simple call, with the lag distances of the parameter file:

        >>> gs.varmap_plot('varmap.out', dxlag=5.0, dylag=5.0)

        The example data has its lag grid (81 lags of 10 m), so the lag distances are not needed:

        >>> varmap = gs.ExampleData('varmap')
        >>> gs.varmap_plot(varmap)

        The same map in polar coordinates, with the directions of greatest and least continuity:

        >>> gs.varmap_plot(varmap, kind='polar', directions=True)

        A 3D variogram map as three slices through the zero lag, or through other lags:

        >>> gs.varmap_plot('varmap.out', dxlag=5.0, dylag=5.0, dzlag=1.0, kind='slices')
        >>> gs.varmap_plot('varmap.out', dxlag=5.0, dylag=5.0, dzlag=1.0, kind='slices', slice_lags=(4, -2, 3))
    """
    kinds = ('map', 'polar', 'slices')
    if kind not in kinds:
        raise ValueError('kind must be one of {}, not {!r}'.format(kinds, kind))
    varmap_file, dxlag, dylag, dzlag = _lag_sizes(varmap_file, dxlag, dylag, dzlag, use_z=kind == 'slices')
    if cmap is None:
        cmap = 'RdBu_r'
    if unit is None:
        unit = Parameters['plotting.unit']
    label = r'$\gamma(h)$' if cbar_label is None else cbar_label
    if kind == 'slices':
        ax = _kind_slices(varmap_file, dxlag, dylag, dzlag, variogram, slice_lags, ax, figsize, cmap, vlim, cbar, label, unit)
        if title is not None:
            ax[0].figure.suptitle(title)
        if output_file or ('pdfpages' in kwargs):
            export_image(output_file, **kwargs)
        return ax
    gam, xs, ys, interp = _map_interpolator(varmap_file, dxlag, dylag, variogram, zlag)
    reach, rstep = min(xs[-1], ys[-1]), min(dxlag, dylag)
    if kind == 'polar':
        found = varmap_directions(varmap_file, dxlag, dylag, variogram, zlag, window) if directions else None
        ax = _kind_polar(ax, figsize, interp, reach, rstep, azstep, cmap, vlim, cbar, label, found)
        if title is not None:
            ax.set_title(title)
    else:
        ax = _plot_cartesian(ax, figsize, xs, ys, gam, cmap, vlim, cbar, label, directions,
                             varmap_file, dxlag, dylag, variogram, zlag, window, unit, xlabel, ylabel, title,
                             grid, axis_xy, ticks, fontsize, xlim, ylim, background)
    if output_file or ('pdfpages' in kwargs):
        export_image(output_file, **kwargs)
    return ax


def _plot_cartesian(ax, figsize, xs, ys, gam, cmap, vlim, cbar, label, directions,
                    varmap_file, dxlag, dylag, variogram, zlag, window, unit, xlabel, ylabel, title, grid, axis_xy,
                    ticks, fontsize, xlim, ylim, background):
    """The map, drawn in x and y lags"""
    if ax is None:
        _, ax = plt.subplots(figsize=figsize)
    fig = ax.figure
    vmin, vmax = (None, None) if vlim is None else vlim
    values = np.ma.masked_invalid(gam)
    mesh = ax.pcolormesh(xs, ys, values, shading='nearest', cmap=cmap, vmin=vmin, vmax=vmax)
    if cbar:
        _label_colorbar(fig.colorbar(mesh, ax=ax, label=label))
    if directions:
        found = varmap_directions(varmap_file, dxlag, dylag, variogram, zlag, window)
        reach = min(xs[-1], ys[-1])
        for angle in (found['major'], found['minor']):
            t = np.deg2rad(angle)
            ax.plot([-reach * np.cos(t), reach * np.cos(t)], [-reach * np.sin(t), reach * np.sin(t)],
                    ls='--', color='red', lw=1)
    if xlabel is None:
        xlabel = 'Distance in x' + (' ({})'.format(unit) if unit else '')
    if ylabel is None:
        ylabel = 'Distance in y' + (' ({})'.format(unit) if unit else '')
    if xlim is None:
        xlim = (xs[0] - dxlag / 2, xs[-1] + dxlag / 2)
    if ylim is None:
        ylim = (ys[0] - dylag / 2, ys[-1] + dylag / 2)
    ax.set_aspect('equal')
    ax = format_plot(ax, xlabel=xlabel, ylabel=ylabel, title=title, grid=grid, axis_xy=axis_xy,
                     xlim=xlim, ylim=ylim)
    _format_axes(ax, ticks=ticks, fontsize=fontsize, background=background)
    return ax
