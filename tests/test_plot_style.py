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


def _font_with_embedded_bitmaps():
    """A (family, file) of an installed font that has embedded bitmaps (the Calibri of Windows 11, Geneva on a Mac), or None"""
    from matplotlib import font_manager, ft2font
    for font in font_manager.fontManager.ttflist:
        if font.name != 'DejaVu Sans' and ft2font.FT2Font(font.fname).num_fixed_sizes > 0:
            return font.name, font.fname
    return None


@pytest.mark.parametrize('version, breaks', [('3.10.9', False), ('3.11.0', True), ('3.11.2', True), ('3.11.3', False),
                                            ('3.11.3.dev5+g1a2b3c', False), ('3.12.0.dev129+ga98ad4ea7', False)])
def test_only_the_matplotlib_versions_that_cannot_draw_bitmap_fonts_skip_them(monkeypatch, version, breaks):
    """matplotlib 3.11.0 to 3.11.2 draw only a small part of the text of a font at the sizes of its embedded bitmaps
    (matplotlib issue 32063); the 3.10 versions and 3.11.3 draw it"""
    import matplotlib
    from pygeostat.pygeostat_parameters import _bitmap_fonts_break_text

    monkeypatch.setattr(matplotlib, '__version__', version)
    assert _bitmap_fonts_break_text() == breaks


def test_a_font_with_embedded_bitmaps_is_not_used_by_the_plot_styles(monkeypatch):
    """With a matplotlib that cannot draw it, a font with embedded bitmaps is left out of font.family with a warning
    (once), and the other fonts are kept; a matplotlib that can draw it keeps the font."""
    import matplotlib
    from matplotlib import font_manager
    from pygeostat import pygeostat_parameters
    from pygeostat.pygeostat_parameters import _has_embedded_bitmaps, _installed_fonts, _warn_font_skipped

    dejavu_sans = font_manager.findfont('DejaVu Sans')
    assert not _has_embedded_bitmaps(dejavu_sans)

    monkeypatch.setattr(pygeostat_parameters, '_has_embedded_bitmaps', lambda path: path == dejavu_sans)
    monkeypatch.setattr(matplotlib, '__version__', '3.10.9')
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        assert _installed_fonts({'font.family': 'DejaVu Sans'}) == {'font.family': ['DejaVu Sans']}

    monkeypatch.setattr(matplotlib, '__version__', '3.11.2')
    _warn_font_skipped.cache_clear()
    with pytest.warns(UserWarning, match='embedded bitmaps'):
        assert _installed_fonts({'font.family': 'DejaVu Sans'}) == {'font.family': ['sans-serif']}
    with warnings.catch_warnings():             # a style is applied for every plot: the warning comes once
        warnings.simplefilter('error')
        assert _installed_fonts({'font.family': ['DejaVu Sans', 'DejaVu Serif']}) == {'font.family': ['DejaVu Serif']}
        assert _installed_fonts({'font.family': 'DejaVu Serif'}) == {'font.family': ['DejaVu Serif']}


def test_a_plot_does_not_use_an_installed_font_with_embedded_bitmaps():
    """With a real font that has embedded bitmaps (not on every computer) and a matplotlib that cannot draw it, the text
    of a plot is drawn in another font"""
    import matplotlib.pyplot as plt
    import pygeostat as gs
    from matplotlib import font_manager
    from pygeostat.pygeostat_parameters import _bitmap_fonts_break_text, _warn_font_skipped

    if not _bitmap_fonts_break_text():
        pytest.skip('this matplotlib draws fonts with embedded bitmaps')
    found = _font_with_embedded_bitmaps()
    if found is None:
        pytest.skip('no installed font with embedded bitmaps')
    family, path = found
    data = gs.ExampleData('3d_estimate')
    _warn_font_skipped.cache_clear()
    with pytest.warns(UserWarning, match='embedded bitmaps'):
        ax = gs.validation_plot(data.data['Estimate'], data.data['True'], custom_style={'font.family': family})
    ax.figure.canvas.draw()
    for text in ax.get_xticklabels() + [ax.xaxis.label]:
        assert font_manager.findfont(text.get_fontproperties()) != path
    plt.close('all')
