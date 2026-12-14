#!/usr/bin/env python
# -*- coding: utf-8 -*-

"""Function that alters the matplotlib rc parameters as desired with some predefined styles"""
#-----------------------------------------------------------------------------
# Boilerplate
#-----------------------------------------------------------------------------

#-----------------------------------------------------------------------------
# Imports
#-----------------------------------------------------------------------------
from functools import wraps
import matplotlib as mpl
from matplotlib import pyplot as plt
from ..pygeostat_parameters import PlotStyle

# Number of decorated plots being drawn at the moment: more than 0 while one plot draws another
_nested_calls = 0


def set_plot_style(plot_function):
    """
    Applies pygeostat plotting style before plotting function is called based on the provided style name and custom dictionary then
    retore it back to the original plot style.

    **Example:**

    .. code-block:: Python

        import pygeostat as gs

        @gs.set_plot_style
        def coolnewplot(data, griddef, **otherkwargs, plot_style=None, custom_style=None):
            # plot some things
            # apply cool formatting
            return things
    """
    @wraps(plot_function) # Using the wraps for invoking update_wrapper(). This keeps the name and doc string of the original function
    def wrapper_plot_function(*args, **kwargs):
        global _nested_calls
        plot_style, custom_style = kwargs.get("plot_style", None), kwargs.get("custom_style", None)
        # Each call keeps its own copy of the rc parameters, so a plot drawn inside another plot (scatter_plots
        # draws each panel with scatter_plot) cannot overwrite the copy that the outer plot restores. A plot
        # drawn inside another one keeps the outer style unless it is given a style of its own.
        old_rcparams = mpl.rcParams.copy()
        if _nested_calls == 0 or plot_style not in (None, False) or custom_style not in (None, False):
            PlotStyle.update_mplrcParams(plot_style, custom_style)
        _nested_calls += 1
        try:
            return plot_function(*args, **kwargs)
        finally:
            _nested_calls -= 1
            mpl.rcParams.update(old_rcparams)

    return wrapper_plot_function
