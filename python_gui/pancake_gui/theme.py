"""Colours, style and fonts of the GUI (port of src/gui/theme.hpp/.cpp).

Light theme: a single blue accent for primary actions and highlights, neutral
greys elsewhere, colour reserved for meaning (state, warnings, data). The
status colours mean design risk: red = gas release expected or an error,
yellow = borderline, green = safe.

Colours are RGBA tuples in 0..1 like ImGui's ImVec4. Dear PyGui wants 0..255;
use `rgba255` when passing one to a dpg call.
"""

from __future__ import annotations

import sys
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path

import dearpygui.dearpygui as dpg

Color = tuple[float, float, float, float]

# ---------------------------------------------------------------------------
# Palette (same values as theme.hpp)
# ---------------------------------------------------------------------------

ACCENT: Color = (0.15, 0.42, 0.80, 1.0)
ACCENT_DIM: Color = (0.35, 0.57, 0.86, 1.0)
OK: Color = (0.10, 0.52, 0.28, 1.0)
WARN: Color = (0.66, 0.45, 0.03, 1.0)
ERROR: Color = (0.78, 0.16, 0.16, 1.0)
MUTED: Color = (0.44, 0.47, 0.52, 1.0)
INVALID_BG: Color = (0.99, 0.89, 0.89, 1.0)
# Design-risk colours: verdicts and checks only (green = safe for the design).
RISK_LOW: Color = OK
RISK_MEDIUM: Color = WARN
RISK_HIGH: Color = ERROR
# Model colours of the deck, only for curves that compare the two models.
MODEL_VC: Color = (0.89, 0.29, 0.29, 1.0)      # VC only (red)
MODEL_GC_VC: Color = (0.18, 0.72, 0.42, 1.0)   # GC+VC (green)
HIGHLIGHT: Color = (0.58, 0.36, 0.86, 1.0)     # highlights (purple)
# Polar pressure fills relative to ambient (not risk colours).
OVER_PRESSURE: Color = (0.15, 0.42, 0.80, 0.28)
UNDER_PRESSURE: Color = (0.93, 0.55, 0.18, 0.35)

# Surfaces and text of the light theme (apply_style).
BG0: Color = (0.953, 0.961, 0.973, 1.0)   # window background
BG1: Color = (0.910, 0.922, 0.937, 1.0)   # raised surfaces
BG2: Color = (0.855, 0.871, 0.892, 1.0)   # hovered
BG3: Color = (0.792, 0.816, 0.847, 1.0)   # active
FIELD: Color = (1.0, 1.0, 1.0, 1.0)       # input fields
TEXT: Color = (0.118, 0.141, 0.176, 1.0)
BORDER: Color = (0.69, 0.72, 0.76, 0.60)
WHITE: Color = (1.0, 1.0, 1.0, 1.0)

# Backbuffer clear colour of main_gui.cpp (shows only where no window is).
CLEAR: Color = (0.91, 0.92, 0.94, 1.0)

# Base sizes at 100 % scale (theme.cpp build_fonts).
FONT_SIZE_SANS = 16.0
FONT_SIZE_HEADING = 18.0
FONT_SIZE_MONO = 14.5


def rgba255(color: Color, alpha: float = 1.0) -> list[int]:
    """0..1 colour (times `alpha`) as the 0..255 list Dear PyGui expects."""
    r, g, b, a = color
    return [round(r * 255), round(g * 255), round(b * 255), round(a * alpha * 255)]


def u32(r: int, g: int, b: int, a: int = 255) -> list[int]:
    """IM_COL32(r, g, b, a) as a Dear PyGui colour."""
    return [r, g, b, a]


def lerp(a: Color, b: Color, t: float) -> Color:
    """ImLerp of two colours."""
    return tuple(x + (y - x) * t for x, y in zip(a, b))  # type: ignore[return-value]


# ---------------------------------------------------------------------------
# Fonts
# ---------------------------------------------------------------------------

@dataclass
class Fonts:
    """Font set rebuilt whenever the DPI scale changes (dpg font ids)."""

    sans: int | str | None = None      # body text
    heading: int | str | None = None   # section headers (medium weight, slightly larger)
    mono: int | str | None = None      # log viewer / numeric readouts
    size: float = FONT_SIZE_SANS       # body font size in pixels (ImGui::GetFontSize)


_fonts = Fonts()
_dpi_scale = 1.0
_global_theme: int | str | None = None


def fonts() -> Fonts:
    """Current font set (after build_fonts)."""
    return _fonts


def heading_font():
    """Heading font of the current atlas (section titles, key values); None before build_fonts."""
    return _fonts.heading


def font_size() -> float:
    """Body font size in pixels at the current scale (ImGui::GetFontSize)."""
    return _fonts.size


def dpi_scale() -> float:
    """Scale applied by apply_style / build_fonts (1.0 = 96 dpi)."""
    return _dpi_scale


def fonts_dir() -> Path:
    """Folder with Roboto and JetBrains Mono: third_party/fonts of the repository,
    or fonts/ next to a frozen executable."""
    candidates = []
    if getattr(sys, "frozen", False):
        candidates.append(Path(sys.executable).resolve().parent / "fonts")
    here = Path(__file__).resolve().parent
    candidates.append(here.parent.parent / "third_party" / "fonts")   # repository layout
    candidates.append(here.parent / "fonts")                          # python_gui/fonts
    for folder in candidates:
        if (folder / "Roboto-Regular.ttf").is_file():
            return folder
    return candidates[-1]


def build_fonts(scale: float) -> Fonts:
    """Loads the three fonts at the given DPI scale and makes Roboto the default font.

    Sizes as in theme.cpp: Roboto Regular 16 px (body), Roboto Medium 18 px
    (headings), JetBrains Mono 14.5 px (log). Dear PyGui takes integer sizes,
    so the mono font is rounded.
    """
    global _fonts
    folder = fonts_dir()
    if not dpg.does_item_exist("pancake_font_registry"):
        dpg.add_font_registry(tag="pancake_font_registry")
    else:
        dpg.delete_item("pancake_font_registry", children_only=True)
    loaded = Fonts(size=FONT_SIZE_SANS * scale)
    try:
        loaded.sans = dpg.add_font(str(folder / "Roboto-Regular.ttf"), round(FONT_SIZE_SANS * scale),
                                   parent="pancake_font_registry")
        loaded.heading = dpg.add_font(str(folder / "Roboto-Medium.ttf"), round(FONT_SIZE_HEADING * scale),
                                      parent="pancake_font_registry")
        loaded.mono = dpg.add_font(str(folder / "JetBrainsMono-Regular.ttf"), round(FONT_SIZE_MONO * scale),
                                   parent="pancake_font_registry")
        dpg.bind_font(loaded.sans)
    except Exception:  # missing font files: keep Dear PyGui's built-in font
        loaded = Fonts(size=13.0 * scale)
    _fonts = loaded
    return loaded


# ---------------------------------------------------------------------------
# Style
# ---------------------------------------------------------------------------

def _style_colors() -> dict[int, Color]:
    """Every ImGui colour of the theme: StyleColorsLight overridden as in theme.cpp."""
    header_active = (0.26, 0.59, 0.98, 1.00)
    colors: dict[int, Color] = {
        # Values of ImGui::StyleColorsLight that theme.cpp keeps.
        dpg.mvThemeCol_BorderShadow: (0.0, 0.0, 0.0, 0.0),
        dpg.mvThemeCol_PlotLinesHovered: (1.00, 0.43, 0.35, 1.00),
        dpg.mvThemeCol_PlotHistogramHovered: (1.00, 0.45, 0.00, 1.00),
        dpg.mvThemeCol_TableRowBg: (0.0, 0.0, 0.0, 0.0),
        dpg.mvThemeCol_DragDropTarget: (0.26, 0.59, 0.98, 0.95),
        dpg.mvThemeCol_NavWindowingHighlight: (0.70, 0.70, 0.70, 0.70),
        dpg.mvThemeCol_NavWindowingDimBg: (0.20, 0.20, 0.20, 0.20),
        # theme.cpp
        dpg.mvThemeCol_Text: TEXT,
        dpg.mvThemeCol_TextDisabled: MUTED,
        dpg.mvThemeCol_WindowBg: BG0,
        dpg.mvThemeCol_ChildBg: (0.0, 0.0, 0.0, 0.0),
        dpg.mvThemeCol_PopupBg: (1.0, 1.0, 1.0, 0.99),
        dpg.mvThemeCol_Border: BORDER,
        dpg.mvThemeCol_FrameBg: FIELD,
        dpg.mvThemeCol_FrameBgHovered: (0.95, 0.97, 1.0, 1.0),
        dpg.mvThemeCol_FrameBgActive: (0.90, 0.94, 1.0, 1.0),
        dpg.mvThemeCol_TitleBg: BG1,
        dpg.mvThemeCol_TitleBgActive: BG2,
        dpg.mvThemeCol_TitleBgCollapsed: BG1,
        dpg.mvThemeCol_MenuBarBg: BG1,
        dpg.mvThemeCol_ScrollbarBg: BG0,
        dpg.mvThemeCol_ScrollbarGrab: BG2,
        dpg.mvThemeCol_ScrollbarGrabHovered: BG3,
        dpg.mvThemeCol_ScrollbarGrabActive: ACCENT_DIM,
        dpg.mvThemeCol_CheckMark: ACCENT,
        dpg.mvThemeCol_SliderGrab: ACCENT_DIM,
        dpg.mvThemeCol_SliderGrabActive: ACCENT,
        dpg.mvThemeCol_Button: BG2,
        dpg.mvThemeCol_ButtonHovered: BG3,
        dpg.mvThemeCol_ButtonActive: (0.72, 0.75, 0.80, 1.0),
        dpg.mvThemeCol_Header: BG1,
        dpg.mvThemeCol_HeaderHovered: BG2,
        dpg.mvThemeCol_HeaderActive: BG3,
        dpg.mvThemeCol_Separator: BORDER,
        dpg.mvThemeCol_SeparatorHovered: ACCENT_DIM,
        dpg.mvThemeCol_SeparatorActive: ACCENT,
        dpg.mvThemeCol_ResizeGrip: BG2,
        dpg.mvThemeCol_ResizeGripHovered: BG3,
        dpg.mvThemeCol_ResizeGripActive: ACCENT,
        dpg.mvThemeCol_Tab: BG2,
        dpg.mvThemeCol_TabHovered: BG3,
        dpg.mvThemeCol_TabSelected: FIELD,
        dpg.mvThemeCol_TabSelectedOverline: ACCENT,
        dpg.mvThemeCol_TabDimmed: BG2,
        dpg.mvThemeCol_TabDimmedSelected: BG0,
        dpg.mvThemeCol_TabDimmedSelectedOverline: ACCENT_DIM,
        dpg.mvThemeCol_DockingPreview: (ACCENT[0], ACCENT[1], ACCENT[2], 0.4),
        dpg.mvThemeCol_DockingEmptyBg: BG0,
        dpg.mvThemeCol_PlotLines: ACCENT,
        dpg.mvThemeCol_PlotHistogram: ACCENT,
        dpg.mvThemeCol_TableHeaderBg: BG1,
        dpg.mvThemeCol_TableBorderStrong: BORDER,
        dpg.mvThemeCol_TableBorderLight: (0.78, 0.80, 0.83, 0.5),
        dpg.mvThemeCol_TableRowBgAlt: (0.0, 0.0, 0.0, 0.025),
        dpg.mvThemeCol_TextSelectedBg: (ACCENT[0], ACCENT[1], ACCENT[2], 0.30),
        dpg.mvThemeCol_NavCursor: ACCENT,
        # Popups stand out: darker dim behind modal dialogs.
        dpg.mvThemeCol_ModalWindowDimBg: (0.12, 0.13, 0.15, 0.45),
    }
    # Colours added in newer Dear ImGui versions than the C++ GUI's 1.91.
    for name, value in (("mvThemeCol_InputTextCursor", TEXT), ("mvThemeCol_TreeLines", BORDER),
                        ("mvThemeCol_UnsavedMarker", TEXT), ("mvThemeCol_TextLink", header_active)):
        if hasattr(dpg, name):
            colors[getattr(dpg, name)] = value
    return colors


def _style_vars(scale: float) -> list[tuple[int, tuple[float, ...]]]:
    """Style sizes of theme.cpp (on ImGuiStyle defaults), scaled like ScaleAllSizes."""
    s = scale
    return [
        (dpg.mvStyleVar_WindowRounding, (4.0 * s,)),
        (dpg.mvStyleVar_ChildRounding, (4.0 * s,)),
        (dpg.mvStyleVar_FrameRounding, (3.0 * s,)),
        (dpg.mvStyleVar_PopupRounding, (4.0 * s,)),
        (dpg.mvStyleVar_GrabRounding, (3.0 * s,)),
        (dpg.mvStyleVar_TabRounding, (3.0 * s,)),
        (dpg.mvStyleVar_ScrollbarRounding, (6.0 * s,)),
        (dpg.mvStyleVar_WindowPadding, (10.0 * s, 10.0 * s)),
        (dpg.mvStyleVar_FramePadding, (8.0 * s, 4.0 * s)),
        (dpg.mvStyleVar_ItemSpacing, (8.0 * s, 6.0 * s)),
        (dpg.mvStyleVar_ItemInnerSpacing, (6.0 * s, 4.0 * s)),
        (dpg.mvStyleVar_IndentSpacing, (18.0 * s,)),
        (dpg.mvStyleVar_CellPadding, (6.0 * s, 3.0 * s)),
        (dpg.mvStyleVar_WindowBorderSize, (1.0,)),
        (dpg.mvStyleVar_ChildBorderSize, (1.0,)),
        (dpg.mvStyleVar_PopupBorderSize, (1.0,)),
        (dpg.mvStyleVar_FrameBorderSize, (1.0,)),  # inputs need an outline on light backgrounds
        (dpg.mvStyleVar_DockingSeparatorSize, (2.0 * s,)),
        (dpg.mvStyleVar_TabBarBorderSize, (1.0 * s,)),
        (dpg.mvStyleVar_TabBarOverlineSize, (3.0 * s,)),  # the selected tab reads at a glance
        (dpg.mvStyleVar_TabBorderSize, (0.0,)),
        (dpg.mvStyleVar_SeparatorTextBorderSize, (2.0 * s,)),
        (dpg.mvStyleVar_SeparatorTextPadding, (0.0, 4.0 * s)),
        (dpg.mvStyleVar_SeparatorTextAlign, (0.0, 0.5)),
        # ImGuiStyle defaults the C++ GUI relies on.
        (dpg.mvStyleVar_WindowMinSize, (32.0 * s, 32.0 * s)),
        (dpg.mvStyleVar_WindowTitleAlign, (0.0, 0.5)),
        (dpg.mvStyleVar_ScrollbarSize, (14.0 * s,)),
        (dpg.mvStyleVar_GrabMinSize, (12.0 * s,)),
        (dpg.mvStyleVar_ButtonTextAlign, (0.5, 0.5)),
        (dpg.mvStyleVar_SelectableTextAlign, (0.0, 0.0)),
        (dpg.mvStyleVar_DisabledAlpha, (0.60,)),
    ]


def apply_style(scale: float) -> int | str:
    """Applies the neutral-grey light theme, scaled for the DPI factor, as the global theme."""
    global _global_theme, _dpi_scale
    _dpi_scale = scale
    if _global_theme is not None and dpg.does_item_exist(_global_theme):
        dpg.delete_item(_global_theme)
    with dpg.theme() as theme_id:
        with dpg.theme_component(dpg.mvAll):
            for target, color in _style_colors().items():
                dpg.add_theme_color(target, rgba255(color))
            for target, values in _style_vars(scale):
                dpg.add_theme_style(target, *values)
        # Dear PyGui aligns every text item to the frame padding (a line as tall as
        # a button); ImGui::Text in C++ does not. Text gets no vertical frame padding;
        # ui_widgets.aligned_text puts it back where C++ calls AlignTextToFramePadding.
        with dpg.theme_component(dpg.mvText):
            dpg.add_theme_style(dpg.mvStyleVar_FramePadding, 8.0 * scale, 0.0)
        # Disabled widgets (BeginDisabled in C++): same colours, faded by DisabledAlpha.
        for kind in (dpg.mvButton, dpg.mvInputDouble, dpg.mvInputInt, dpg.mvInputText, dpg.mvCheckbox,
                     dpg.mvRadioButton, dpg.mvCombo, dpg.mvSelectable, dpg.mvMenuItem):
            with dpg.theme_component(kind, enabled_state=False):
                dpg.add_theme_style(dpg.mvStyleVar_Alpha, 0.60)
                for target in (dpg.mvThemeCol_Button, dpg.mvThemeCol_ButtonHovered, dpg.mvThemeCol_ButtonActive):
                    dpg.add_theme_color(target, rgba255(_style_colors()[dpg.mvThemeCol_Button]))
                for target in (dpg.mvThemeCol_FrameBg, dpg.mvThemeCol_FrameBgHovered,
                               dpg.mvThemeCol_FrameBgActive):
                    dpg.add_theme_color(target, rgba255(FIELD))
                for target in (dpg.mvThemeCol_Header, dpg.mvThemeCol_HeaderHovered,
                               dpg.mvThemeCol_HeaderActive):
                    dpg.add_theme_color(target, (0, 0, 0, 0))
                dpg.add_theme_color(dpg.mvThemeCol_Text, rgba255(TEXT))
    dpg.bind_theme(theme_id)
    _global_theme = theme_id
    _cached_item_themes.clear()
    return theme_id


# ---------------------------------------------------------------------------
# Small item themes shared by the widgets (created once, bound per item)
# ---------------------------------------------------------------------------

_cached_item_themes: dict[str, int | str] = {}


@contextmanager
def _top_level():
    """Builds a theme outside any open `with dpg.group()` (themes must be top-level items)."""
    stack = []
    while dpg.top_container_stack() is not None:
        stack.append(dpg.pop_container_stack())
    try:
        yield
    finally:
        for item in reversed(stack):
            dpg.push_container_stack(item)


def button_theme(name: str, normal: Color, hovered: Color, active: Color, text: Color = WHITE):
    """Theme for a coloured button (primary button, the green Run button)."""
    key = "button:" + name
    if key not in _cached_item_themes:
        with _top_level(), dpg.theme() as theme_id:
            for enabled in (True, False):
                with dpg.theme_component(dpg.mvButton, enabled_state=enabled):
                    dpg.add_theme_color(dpg.mvThemeCol_Button, rgba255(normal))
                    dpg.add_theme_color(dpg.mvThemeCol_ButtonHovered, rgba255(hovered if enabled else normal))
                    dpg.add_theme_color(dpg.mvThemeCol_ButtonActive, rgba255(active if enabled else normal))
                    dpg.add_theme_color(dpg.mvThemeCol_Text, rgba255(text))
                    if not enabled:
                        dpg.add_theme_style(dpg.mvStyleVar_Alpha, 0.60)
        _cached_item_themes[key] = theme_id
    return _cached_item_themes[key]


def primary_button_theme():
    """Accent fill with white text (ui::primary_button)."""
    return button_theme("primary", ACCENT, (0.22, 0.50, 0.88, 1.0), (0.11, 0.34, 0.68, 1.0))


def run_button_theme():
    """Green fill with white text (the Run button of the workflow window)."""
    return button_theme("run", OK, (0.14, 0.62, 0.34, 1.0), (0.08, 0.44, 0.24, 1.0))


def text_color_theme(color: Color):
    """Theme that colours the text of any item (selectables, menu items, headers)."""
    key = "text:%.3f,%.3f,%.3f,%.3f" % color
    if key not in _cached_item_themes:
        with _top_level(), dpg.theme() as theme_id:
            for enabled in (True, False):
                with dpg.theme_component(dpg.mvAll, enabled_state=enabled):
                    dpg.add_theme_color(dpg.mvThemeCol_Text, rgba255(color))
        _cached_item_themes[key] = theme_id
    return _cached_item_themes[key]


def style_theme(name: str, styles: list[tuple[int, tuple[float, ...]]],
                colors: list[tuple[int, Color]] | None = None):
    """Theme with a few style variables (and colours) for one container, e.g. the status bar."""
    key = "style:" + name
    if key not in _cached_item_themes:
        with _top_level(), dpg.theme() as theme_id:
            with dpg.theme_component(dpg.mvAll):
                for target, values in styles:
                    dpg.add_theme_style(target, *values)
                for target, color in colors or []:
                    dpg.add_theme_color(target, rgba255(color))
        _cached_item_themes[key] = theme_id
    return _cached_item_themes[key]
