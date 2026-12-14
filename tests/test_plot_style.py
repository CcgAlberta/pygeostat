#!/usr/bin/env python
# -*- coding: utf-8 -*-

from _pytest.capture import capfd
import pytest
import warnings

from pygeostat.plotting.set_style import PlotStyle

# Fixture component used in the tests
@pytest.fixture(scope="module")
def plot_style():
    """
    Fixture providing the PlotStyle object from gs for tests

    Returns the PlotStyle class to test its static methods and properties
    """

    warnings.simplefilter('ignore', category=ImportWarning)
    return PlotStyle

def test_update_key(plot_style):
    """Test to update plot style parameters with valid keys."""

    # Original so it can be restored later
    original_value = plot_style.get('axes.grid', None)

    try:
        # Update with valid key
        plot_style.update({'axes.grid': True})
        assert plot_style['axes.grid'] is True
    finally:
        # Restore orignal value to avoid affect rest of tests
        if original_value is not None:
            plot_style.update({'axes.grid': original_value})

def test_update_invalid_key(plot_style):
    """Test updating plot style parameters with invalid keys raises KeyError."""
    with pytest.raises(KeyError):
        plot_style.update({'FakeParameters': 0})

def test_set_default_plot_style(plot_style):
    """Test setting system default plot styles."""
    try:
        plot_style.set_systemdefault()
    except Exception as e:
        pytest.fail(f"Setting system defaults failed with: {str(e)}")

def test_get_default_plot_style(plot_style, capfd):
    """Test getting the default plot style."""
    result = plot_style.get_systemdefault()
    captured = capfd.readouterr()
    assert "Loading default Pygeostat Parameters from" in captured.out


def test_plot_styles_do_not_ask_matplotlib_for_a_font_that_is_not_installed(caplog):
    """The styles ask for Calibri; matplotlib warns for every text drawn with a font that is not installed, so
    only the installed fonts are used, and sans-serif if none is."""
    import logging
    import matplotlib.pyplot as plt
    import pygeostat as gs
    from pygeostat.pygeostat_parameters import _installed_fonts

    assert _installed_fonts({'font.family': 'NoSuchFont'}) == {'font.family': ['sans-serif']}
    assert _installed_fonts({'font.family': ['NoSuchFont', 'DejaVu Sans']}) == {'font.family': ['DejaVu Sans']}
    assert _installed_fonts({'font.family': 'serif'}) == {'font.family': ['serif']}
    assert _installed_fonts({'font.size': 8}) == {'font.size': 8}

    data = gs.ExampleData('3d_estimate')
    for style in ({'custom_style': {'font.family': 'NoSuchFont'}},
                  {'plot_style': 'ccgpaper', 'custom_style': {'font.family': 'NoSuchFont'}}):
        caplog.clear()
        with caplog.at_level(logging.WARNING, logger='matplotlib.font_manager'):
            ax = gs.validation_plot(data.data['Estimate'], data.data['True'], **style)
            ax.figure.canvas.draw()
        assert 'not found' not in caplog.text
        plt.close('all')


def test_set_plot_style_restores_the_rc_parameters_after_a_plot_drawn_inside_another():
    """A plot drawn inside another one keeps the outer style, and the user's own settings come back afterwards,
    also when the plot fails."""
    import matplotlib as mpl
    from pygeostat.plotting.set_style import set_plot_style

    @set_plot_style
    def inner(plot_style=None, custom_style=None):
        return mpl.rcParams['xtick.labelsize']

    @set_plot_style
    def outer(plot_style=None, custom_style=None):
        return mpl.rcParams['xtick.labelsize'], inner()

    @set_plot_style
    def outer_with_a_styled_inner(plot_style=None, custom_style=None):
        return inner(custom_style={'xtick.labelsize': 9})

    @set_plot_style
    def broken(plot_style=None, custom_style=None):
        raise RuntimeError('drawing failed')

    with mpl.rc_context({'xtick.labelsize': 33}):
        assert outer(custom_style={'xtick.labelsize': 7}) == (7, 7)
        assert mpl.rcParams['xtick.labelsize'] == 33
        assert outer_with_a_styled_inner(custom_style={'xtick.labelsize': 7}) == 9
        assert mpl.rcParams['xtick.labelsize'] == 33
        with pytest.raises(RuntimeError):
            broken(custom_style={'xtick.labelsize': 7})
        assert mpl.rcParams['xtick.labelsize'] == 33
