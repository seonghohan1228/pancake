"""Shared building blocks for the setup panels and result views (port of src/gui/ui_widgets.hpp/.cpp).

A two-column form (label | widget), unit-aware number inputs, status dots, risk
colours and tooltips. Every panel uses these so labels, units and tooltips look
the same everywhere.

Dear PyGui is retained mode: a widget is built once and `refresh()` pushes the
current value into it. Form rows take a `get` / `set` pair (usually a
`CaseField`) and an `on_change` callback that the panel points at
`app.mark_changed`, exactly where the C++ code sets `changed = true`.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any, Callable, Generic, Iterable, TypeVar

import dearpygui.dearpygui as dpg

from . import theme
from .units import UnitFamily, UnitOption, to_display, to_si, unit_options

try:  # owned by the case-model port; the names follow case_status.hpp / key_results.hpp
    from .case_status import Light
except ImportError:  # pragma: no cover - the module lands in parallel
    Light = None  # type: ignore[assignment]
try:
    from .key_results import Risk
except ImportError:  # pragma: no cover
    Risk = None  # type: ignore[assignment]

UnitChoices = dict[str, int]
"""Display-unit choice per field id (persisted in UserSettings.unit_choices)."""

E = TypeVar("E")
Tag = Any  # a Dear PyGui item id (int or str)

TOOLTIP_DELAY_S = 0.4  # ImGuiHoveredFlags_ForTooltip: shown after the mouse rests a moment


# ---------------------------------------------------------------------------
# Colours of lights and risks
# ---------------------------------------------------------------------------

def light_color(light) -> theme.Color:
    """Colour of a workflow status light (green / yellow / red, muted when idle)."""
    name = getattr(light, "name", str(light))
    return {"Green": theme.RISK_LOW, "Yellow": theme.RISK_MEDIUM, "Red": theme.RISK_HIGH}.get(name, theme.MUTED)


def risk_color(risk) -> theme.Color:
    """Colour of a design-risk level (low green, medium yellow, high red, muted when none)."""
    name = getattr(risk, "name", str(risk))
    return {"Low": theme.RISK_LOW, "Medium": theme.RISK_MEDIUM, "High": theme.RISK_HIGH}.get(name, theme.MUTED)


# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------

def font_size() -> float:
    """Body font size in pixels (ImGui::GetFontSize)."""
    return theme.font_size()


def frame_height() -> float:
    """Height of a framed widget (ImGui::GetFrameHeight)."""
    return font_size() + 2.0 * 4.0 * theme.dpi_scale()


def text_width(text: str, font=None) -> float:
    """Width of `text` in pixels (ImGui::CalcTextSize().x); estimated before the first frame."""
    try:
        size = dpg.get_text_size(text, font=font if font is not None else 0)
        if size and size[0] > 0:
            return float(size[0])
    except Exception:
        pass
    return 0.5 * font_size() * len(text)


def rect_min(item: Tag) -> tuple[float, float]:
    """Screen position of an item's top-left corner (windows report it as "pos")."""
    state = dpg.get_item_state(item)
    if "rect_min" in state:
        return tuple(state["rect_min"])
    return tuple(dpg.get_item_pos(item))


def height_to_bottom(item: Tag) -> float:
    """Height from the top of `item` (the last item of its window) to the bottom of the
    window's content region: GetContentRegionAvail().y before the item in C++."""
    height = dpg.get_item_rect_size(item)[1]
    avail = dpg.get_item_state(item).get("content_region_avail", (0, 0))[1]
    return height + avail + 6.0 * theme.dpi_scale()


def set_value_quiet(item: Tag, value) -> None:
    """Sets a widget value unless the user is editing it right now (never fight the keyboard)."""
    if item is None or not dpg.does_item_exist(item):
        return
    if dpg.get_item_state(item).get("active", False):
        return
    if dpg.get_value(item) != value:
        dpg.set_value(item, value)


def show(item: Tag, visible: bool) -> None:
    """Shows or hides an item (no-op when the visibility already matches)."""
    if item is not None and dpg.does_item_exist(item):
        if bool(dpg.get_item_configuration(item).get("show", True)) != bool(visible):
            dpg.configure_item(item, show=bool(visible))


def enable(item: Tag, enabled: bool) -> None:
    """Enables or disables an item (ImGui::BeginDisabled)."""
    if item is not None and dpg.does_item_exist(item):
        if bool(dpg.get_item_configuration(item).get("enabled", True)) != bool(enabled):
            dpg.configure_item(item, enabled=bool(enabled))


def cformat(fmt: str, value) -> str:
    """printf-style formatting (Python's % operator follows C for %g, %f, %e, %d)."""
    try:
        return fmt % value
    except (TypeError, ValueError):
        return str(value)


class CaseField:
    """Getter/setter of one attribute path of `app.case`, e.g. ``CaseField(app, "feed.angle_deg")``.

    The case object is replaced on New/Open, so the path is resolved on every call.
    """

    def __init__(self, app, path: str):
        self.app = app
        self.parts = path.split(".")

    def _owner(self):
        owner = self.app.case
        for part in self.parts[:-1]:
            owner = getattr(owner, part)
        return owner

    def get(self):
        """Current value of the field."""
        return getattr(self._owner(), self.parts[-1])

    def set(self, value) -> None:
        """Writes the field."""
        setattr(self._owner(), self.parts[-1], value)


# ---------------------------------------------------------------------------
# Tooltips, text, dots, sections, buttons
# ---------------------------------------------------------------------------

class Tooltip:
    """Wrapped tooltip on an item (ui::item_tooltip); `set` changes or hides the text."""

    def __init__(self, item: Tag, text: str = ""):
        self.window = dpg.add_tooltip(parent=item, delay=TOOLTIP_DELAY_S, show=bool(text))
        self.text = dpg.add_text(text or "", parent=self.window, wrap=int(font_size() * 28.0))

    def set(self, text: str) -> None:
        """New tooltip text; an empty text hides the tooltip."""
        if dpg.get_value(self.text) != (text or ""):
            dpg.set_value(self.text, text or "")
        show(self.window, bool(text))


def item_tooltip(item: Tag, text: str | None) -> Tooltip:
    """Tooltip on `item`, wrapped at 28 font sizes; hidden while the text is empty."""
    return Tooltip(item, text or "")


def text(parent: Tag, value: str = "", color: theme.Color | None = None, wrap: bool = False,
         font=None, **kwargs) -> Tag:
    """Text item. `color=theme.MUTED` is ImGui::TextDisabled; `wrap` wraps at the column/window edge."""
    item = dpg.add_text(value, parent=parent, wrap=0 if wrap else -1, **kwargs)
    if color is not None:
        dpg.configure_item(item, color=theme.rgba255(color))
    if font is not None:
        dpg.bind_item_font(item, font)
    return item


def set_text(item: Tag, value: str, color: theme.Color | None = None) -> None:
    """Updates a text item's string (and colour)."""
    if dpg.get_value(item) != value:
        dpg.set_value(item, value)
    if color is not None:
        dpg.configure_item(item, color=theme.rgba255(color))


def aligned_text(parent: Tag, value: str, color: theme.Color | None = None, wrap: bool = True) -> tuple[Tag, Tag]:
    """Text moved down by the frame padding so it lines up with framed widgets on the
    same row (ImGui::AlignTextToFramePadding). Returns (item, item); the pair keeps
    call sites that unpack a (group, text) tuple working."""
    item = text(parent, value, color=color, wrap=wrap)
    dpg.bind_item_theme(item, theme.style_theme(
        "aligned_text", [(dpg.mvStyleVar_FramePadding, (8.0 * theme.dpi_scale(), 4.0 * theme.dpi_scale()))]))
    return item, item


def help_marker(parent: Tag, help_text: str) -> Tag:
    """Small "(?)" marker with a tooltip (put it in a horizontal group after the item)."""
    item = text(parent, "(?)", color=theme.MUTED)
    item_tooltip(item, help_text)
    return item


class StatusDot:
    """Filled circle inline with text (status light); an outlined circle when idle."""

    def __init__(self, parent: Tag, light=None):
        self.size = font_size()
        # A drawlist takes 3 px more height than its size; 3 px less keeps the text line height.
        self.drawlist = dpg.add_drawlist(int(self.size), int(self.size) - 3, parent=parent)
        self.light = None
        self.set(light)

    def set(self, light) -> None:
        """Redraws the dot for `light` (a case_status.Light)."""
        key = getattr(light, "name", light)
        if key == self.light:
            return
        self.light = key
        dpg.delete_item(self.drawlist, children_only=True)
        size = self.size
        centre = (size * 0.5, size * 0.5)
        colour = theme.rgba255(light_color(light))
        if key in (None, "Idle"):
            dpg.draw_circle(centre, size * 0.3, color=colour, thickness=1.5, parent=self.drawlist)
        else:
            dpg.draw_circle(centre, size * 0.32, color=colour, fill=colour, thickness=0, parent=self.drawlist)


def status_dot(parent: Tag, light) -> StatusDot:
    """Status light inline with text (ui::status_dot)."""
    return StatusDot(parent, light)


def section(parent: Tag, title: str) -> Tag:
    """Section title in the heading font with a separator line (ImGui::SeparatorText)."""
    dpg.add_spacer(parent=parent, height=max(1, int(round(font_size() * 0.35))))
    group = dpg.add_group(parent=parent)  # the separator takes the font of its container
    dpg.add_separator(label=title, parent=group)
    if theme.heading_font() is not None:
        dpg.bind_item_font(group, theme.heading_font())
    return group


def primary_button(parent: Tag, label: str, callback: Callable | None = None, width: int = 0,
                   **kwargs) -> Tag:
    """Button for the main action of a panel or dialog (accent fill, white text)."""
    item = dpg.add_button(label=label, parent=parent, width=width, callback=_plain(callback), **kwargs)
    dpg.bind_item_theme(item, theme.primary_button_theme())
    return item


def strong_text(parent: Tag, value: str, **kwargs) -> Tag:
    """Text in the heading font (key values that the eye should find first)."""
    return text(parent, value, font=theme.heading_font(), **kwargs)


def _plain(callback: Callable | None) -> Callable | None:
    """Adapts a no-argument callback to Dear PyGui's (sender, app_data, user_data)."""
    if callback is None:
        return None
    return lambda sender=None, app_data=None, user_data=None: callback()


# ---------------------------------------------------------------------------
# Two-column form
# ---------------------------------------------------------------------------

class FormRow:
    """One row of a Form: label cell plus value cell. Subclasses fill the value cell."""

    def __init__(self, form: "Form", label: str, help_text: str | None = None):
        self.form = form
        self.row = dpg.add_table_row(parent=form.table)
        self.label_group, self.label_item = aligned_text(self.row, label, wrap=True)
        self.label_tooltip = item_tooltip(self.label_item, help_text) if help_text else None
        self.cell = dpg.add_group(parent=self.row)
        form.rows.append(self)

    def show(self, visible: bool) -> None:
        """Shows or hides the whole row."""
        show(self.row, visible)

    def refresh(self) -> None:
        """Pushes the bound value into the widget (subclasses)."""


class Form:
    """Two-column form (ui::begin_form): label column 45 %, widget column 55 %."""

    def __init__(self, parent: Tag, label_weight: float = 0.45, value_weight: float = 0.55, **kwargs):
        self.table = dpg.add_table(parent=parent, header_row=False, policy=dpg.mvTable_SizingStretchProp,
                                   **kwargs)
        dpg.add_table_column(parent=self.table, init_width_or_weight=label_weight, width_stretch=True)
        dpg.add_table_column(parent=self.table, init_width_or_weight=value_weight, width_stretch=True)
        self.rows: list[FormRow] = []

    def refresh(self) -> None:
        """Refreshes every row."""
        for row in self.rows:
            row.refresh()

    # Row builders (ui::form_*) ------------------------------------------

    def label(self, label: str, help_text: str | None = None) -> FormRow:
        """Row with only a label; put any widget into `row.cell` (ui::form_label)."""
        return FormRow(self, label, help_text)

    def number(self, label: str, help_text: str | None, field_id: str, get: Callable[[], float],
               set: Callable[[float], None], family: UnitFamily, choices: UnitChoices,
               on_change: Callable[[], None], fmt: str = "%.6g",
               on_unit_change: Callable[[], None] | None = None) -> "FormNumber":
        """Label + number in display units with a unit selector (ui::form_number)."""
        return FormNumber(self, label, help_text, field_id, get, set, family, choices, on_change, fmt,
                          on_unit_change)

    def integer(self, label: str, help_text: str | None, get: Callable[[], int], set: Callable[[int], None],
                min_value: int, max_value: int, on_change: Callable[[], None]) -> "FormInt":
        """Label + integer input clamped to [min, max] (ui::form_int)."""
        return FormInt(self, label, help_text, get, set, min_value, max_value, on_change)

    def checkbox(self, label: str, help_text: str | None, get: Callable[[], bool], set: Callable[[bool], None],
                 on_change: Callable[[], None]) -> "FormCheckbox":
        """Label + checkbox (ui::form_checkbox)."""
        return FormCheckbox(self, label, help_text, get, set, on_change)

    def value(self, label: str, help_text: str | None, get: Callable[[], str]) -> "FormValue":
        """Read-only value row in the muted colour (ui::form_value)."""
        return FormValue(self, label, help_text, get)

    def combo(self, label: str, help_text: str | None, options: list["Option"], get: Callable[[], Any],
              set: Callable[[Any], None], on_change: Callable[[], None]) -> "FormCombo":
        """Label + combo over a small enum set (ui::form_combo)."""
        return FormCombo(self, label, help_text, options, get, set, on_change)

    def radio(self, label: str, help_text: str | None, options: list["Option"], get: Callable[[], Any],
              set: Callable[[Any], None], on_change: Callable[[], None]) -> "FormRadio":
        """Label + radio buttons on one line (ui::form_radio)."""
        return FormRadio(self, label, help_text, options, get, set, on_change)


def begin_form(parent: Tag, **kwargs) -> Form:
    """Two-column form (label | widget) inside `parent`."""
    return Form(parent, **kwargs)


# ---------------------------------------------------------------------------
# Unit-aware number input
# ---------------------------------------------------------------------------

def choice_for(choices: UnitChoices, field_id: str, family: UnitFamily) -> int:
    """Valid display-unit index of a field (out-of-range choices fall back to the default)."""
    count = len(unit_options(family))
    choice = choices.get(field_id, 0)
    if choice < 0 or choice >= count:
        choice = 0
    choices[field_id] = choice
    return choice


def unit_of(choices: UnitChoices, field_id: str, family: UnitFamily) -> UnitOption:
    """Display unit currently chosen for a field."""
    return unit_options(family)[choice_for(choices, field_id, family)]


# Every unit input, so that a unit change shows at once in all widgets of the same field id.
_unit_inputs: list["UnitInput"] = []


class UnitInput:
    """Number in display units with a unit selector; edits an SI value (ui::unit_input)."""

    def __init__(self, parent: Tag, field_id: str, get: Callable[[], float], set: Callable[[float], None],
                 family: UnitFamily, choices: UnitChoices, on_change: Callable[[], None], fmt: str = "%.6g",
                 on_unit_change: Callable[[], None] | None = None):
        self.field_id = field_id
        self.get = get
        self.set = set
        self.family = family
        self.choices = choices
        self.on_change = on_change
        self.on_unit_change = on_unit_change
        options = unit_options(family)
        unit = unit_of(choices, field_id, family)
        if len(options) > 1:
            unit_width = font_size() * 5.2
        else:
            unit_width = text_width(unit.label) + 8.0
        self.group = dpg.add_group(parent=parent, horizontal=True, horizontal_spacing=int(8 * theme.dpi_scale()))
        self.input = dpg.add_input_double(parent=self.group, width=-int(unit_width), format=fmt, step=0,
                                          step_fast=0, default_value=to_display(unit, get()),
                                          callback=self._edited)
        if len(options) > 1:
            self.unit_item = dpg.add_combo([o.label for o in options], parent=self.group, width=-1,
                                           default_value=unit.label, callback=self._unit_chosen)
        else:
            self.unit_item = text(self.group, unit.label, color=theme.MUTED)
        _unit_inputs.append(self)

    def _edited(self, sender, app_data, user_data=None) -> None:
        unit = unit_of(self.choices, self.field_id, self.family)
        self.set(to_si(unit, float(app_data)))
        self.on_change()

    def _unit_chosen(self, sender, app_data, user_data=None) -> None:
        labels = [o.label for o in unit_options(self.family)]
        if app_data in labels:
            self.choices[self.field_id] = labels.index(app_data)
        for other in list(_unit_inputs):
            if other.field_id == self.field_id and dpg.does_item_exist(other.input):
                other.refresh(force=True)
        if self.on_unit_change:
            self.on_unit_change()

    def refresh(self, force: bool = False) -> None:
        """Shows the bound SI value in the chosen unit."""
        unit = unit_of(self.choices, self.field_id, self.family)
        value = to_display(unit, self.get())
        if force and dpg.does_item_exist(self.input):
            dpg.set_value(self.input, value)
        else:
            set_value_quiet(self.input, value)
        if len(unit_options(self.family)) > 1:
            set_value_quiet(self.unit_item, unit.label)

    def enable(self, enabled: bool) -> None:
        """Enables or disables the input and its unit selector."""
        enable(self.input, enabled)
        if len(unit_options(self.family)) > 1:
            enable(self.unit_item, enabled)


def unit_input(parent: Tag, field_id: str, get, set, family: UnitFamily, choices: UnitChoices, on_change,
               fmt: str = "%.6g") -> UnitInput:
    """Number in display units with a unit selector (ui::unit_input)."""
    return UnitInput(parent, field_id, get, set, family, choices, on_change, fmt)


class FormNumber(FormRow):
    """Form row: label + UnitInput (ui::form_number)."""

    def __init__(self, form: Form, label: str, help_text: str | None, field_id: str, get, set,
                 family: UnitFamily, choices: UnitChoices, on_change, fmt: str = "%.6g", on_unit_change=None):
        super().__init__(form, label, help_text)
        self.input = UnitInput(self.cell, field_id, get, set, family, choices, on_change, fmt, on_unit_change)

    def refresh(self) -> None:
        self.input.refresh()

    def enable(self, enabled: bool) -> None:
        """Enables or disables the value widgets (BeginDisabled)."""
        self.input.enable(enabled)


class FormInt(FormRow):
    """Form row: label + integer input without step buttons, clamped (ui::form_int)."""

    def __init__(self, form: Form, label: str, help_text: str | None, get, set, min_value: int, max_value: int,
                 on_change):
        super().__init__(form, label, help_text)
        self.get, self.set, self.on_change = get, set, on_change
        self.min_value, self.max_value = min_value, max_value
        self.input = dpg.add_input_int(parent=self.cell, width=-1, step=0, step_fast=0, default_value=int(get()),
                                       min_value=min_value, max_value=max_value, callback=self._edited)

    def _edited(self, sender, app_data, user_data=None) -> None:
        self.set(max(self.min_value, min(self.max_value, int(app_data))))
        self.on_change()

    def refresh(self) -> None:
        set_value_quiet(self.input, int(self.get()))

    def enable(self, enabled: bool) -> None:
        """Enables or disables the input (BeginDisabled)."""
        enable(self.input, enabled)


class FormCheckbox(FormRow):
    """Form row: label + checkbox (ui::form_checkbox)."""

    def __init__(self, form: Form, label: str, help_text: str | None, get, set, on_change,
                 checkbox_tooltip: bool = False):
        super().__init__(form, label, help_text)
        self.get, self.set, self.on_change = get, set, on_change
        self.box_group = dpg.add_group(parent=self.cell, horizontal=True)
        self.checkbox = dpg.add_checkbox(parent=self.box_group, default_value=bool(get()), callback=self._edited)
        if checkbox_tooltip and help_text:
            item_tooltip(self.checkbox, help_text)

    def _edited(self, sender, app_data, user_data=None) -> None:
        self.set(bool(app_data))
        self.on_change()

    def refresh(self) -> None:
        set_value_quiet(self.checkbox, bool(self.get()))

    def enable(self, enabled: bool) -> None:
        """Enables or disables the checkbox."""
        enable(self.checkbox, enabled)


class FormValue(FormRow):
    """Read-only value row, muted and wrapped (ui::form_value)."""

    def __init__(self, form: Form, label: str, help_text: str | None, get: Callable[[], str]):
        super().__init__(form, label, help_text)
        self.get = get
        _, self.value_item = aligned_text(self.cell, get(), color=theme.MUTED, wrap=True)

    def refresh(self) -> None:
        set_text(self.value_item, self.get())


# ---------------------------------------------------------------------------
# Enum choices: combo and radio buttons
# ---------------------------------------------------------------------------

@dataclass
class Option(Generic[E]):
    """One choice of a small enum set: value, label and optional tooltip (ui::Option)."""

    value: E
    label: str
    tooltip: str | None = None


class Combo:
    """Combo over a small enum set, full width (ui::combo). Per-option tooltips are
    not available in Dear PyGui's combo; the option labels are kept."""

    def __init__(self, parent: Tag, options: list[Option], get, set, on_change):
        self.options, self.get, self.set, self.on_change = options, get, set, on_change
        self.item = dpg.add_combo([o.label for o in options], parent=parent, width=-1,
                                  default_value=self._label(get()), callback=self._chosen)

    def _label(self, value) -> str:
        for option in self.options:
            if option.value == value:
                return option.label
        return "?"

    def _chosen(self, sender, app_data, user_data=None) -> None:
        for option in self.options:
            if option.label == app_data:
                self.set(option.value)
                self.on_change()
                return

    def refresh(self) -> None:
        set_value_quiet(self.item, self._label(self.get()))


class FormCombo(FormRow):
    """Form row: label + Combo (ui::form_combo)."""

    def __init__(self, form: Form, label: str, help_text: str | None, options, get, set, on_change):
        super().__init__(form, label, help_text)
        self.combo = Combo(self.cell, options, get, set, on_change)

    def refresh(self) -> None:
        self.combo.refresh()


class RadioButton:
    """One radio button drawn like ImGui::RadioButton: circle, dot when active, label.

    Dear PyGui's radio_button is one widget for all options and cannot show "none
    selected" (needed for a custom mesh) or a tooltip per option, so the GUI draws
    its own. `on_click` is called on a click on the circle or the label.
    """

    def __init__(self, parent: Tag, label: str, on_click: Callable[[], None], tooltip: str | None = None,
                 wrap: bool = False):
        scale = theme.dpi_scale()
        self.size = int(round(frame_height()))
        self.on_click = on_click
        self.active = None
        self.enabled = True
        self.group = dpg.add_group(parent=parent, horizontal=True, horizontal_spacing=int(round(6 * scale)))
        self.drawlist = dpg.add_drawlist(self.size, self.size, parent=self.group)
        _, self.label = aligned_text(self.group, label, wrap=wrap)
        with dpg.item_handler_registry() as handlers:
            dpg.add_item_clicked_handler(button=dpg.mvMouseButton_Left, callback=lambda: self._clicked())
        dpg.bind_item_handler_registry(self.drawlist, handlers)
        dpg.bind_item_handler_registry(self.label, handlers)
        self.tooltip = Tooltip(self.group, tooltip or "")
        self.set(False)

    def _clicked(self) -> None:
        if self.enabled:
            self.on_click()

    def set(self, active: bool, enabled: bool = True) -> None:
        """Redraws the circle for the state; a disabled button is faded and ignores clicks."""
        if (active, enabled) == (self.active, self.enabled):
            return
        self.active, self.enabled = active, enabled
        alpha = 1.0 if enabled else 0.6
        dpg.delete_item(self.drawlist, children_only=True)
        radius = (self.size - 1.0) * 0.5
        centre = (round(self.size * 0.5), round(self.size * 0.5))
        dpg.draw_circle(centre, radius, color=theme.rgba255(theme.BORDER, alpha),
                        fill=theme.rgba255(theme.FIELD, alpha), thickness=1.0, segments=24, parent=self.drawlist)
        if active:
            pad = max(1.0, float(int(self.size / 6.0)))
            accent = theme.rgba255(theme.ACCENT, alpha)
            dpg.draw_circle(centre, radius - pad, color=accent, fill=accent, segments=24, parent=self.drawlist)
        dpg.configure_item(self.label, color=theme.rgba255(theme.TEXT if enabled else theme.MUTED))

    def width(self) -> float:
        """Natural width (circle, inner spacing, label)."""
        return self.size + 6.0 * theme.dpi_scale() + text_width(dpg.get_value(self.label))


class RadioRow:
    """Radio buttons over a small enum set (ui::radio_row), each with its own tooltip.

    With `wrap`, buttons that do not fit continue on the next line; call
    `update_layout(width)` with the column width (panels do it every frame).
    `vertical` puts one button per line. With `change_only`, a click on the
    selected button does not count as an edit.
    """

    def __init__(self, parent: Tag, options: list[Option], get, set, on_change, wrap: bool = False,
                 change_only: bool = False, vertical: bool = False):
        self.options, self.get, self.set, self.on_change = options, get, set, on_change
        self.change_only = change_only
        self.wrap = wrap
        self.container = dpg.add_group(parent=parent)
        spacing = int(round(8 * theme.dpi_scale()))
        self.lines: list[Tag] = []
        self.buttons: list[RadioButton] = []
        for index, option in enumerate(options):
            if vertical or not self.lines:
                self.lines.append(dpg.add_group(parent=self.container, horizontal=True, horizontal_spacing=spacing))
            button = RadioButton(self.lines[-1], option.label, lambda o=option: self._clicked(o), option.tooltip)
            self.buttons.append(button)
        self._layout = None
        self.refresh()

    def _clicked(self, option: Option) -> None:
        if self.change_only and self.get() == option.value:
            return
        self.set(option.value)
        self.refresh()
        self.on_change()

    def refresh(self) -> None:
        current = self.get()
        for option, button in zip(self.options, self.buttons):
            button.set(option.value == current, button.enabled)

    def update_layout(self, width: float) -> None:
        """Moves buttons that do not fit into `width` pixels to the next lines."""
        if not self.wrap or width <= 0:
            return
        spacing = 8.0 * theme.dpi_scale()
        used = 0.0
        layout = []
        line = 0
        for index, button in enumerate(self.buttons):
            w = button.width()
            if index > 0 and used + spacing + w > width:
                line += 1
                used = w
            else:
                used = used + (spacing if index > 0 else 0.0) + w
            layout.append(line)
        if layout == self._layout:
            return
        self._layout = layout
        while len(self.lines) <= max(layout):
            self.lines.append(dpg.add_group(parent=self.container, horizontal=True,
                                            horizontal_spacing=int(round(spacing))))
        for button, line_index in zip(self.buttons, layout):
            if dpg.get_item_parent(button.group) != self.lines[line_index]:
                dpg.move_item(button.group, parent=self.lines[line_index])
        for index, line_group in enumerate(self.lines):
            show(line_group, index <= max(layout))

    def enable_option(self, value, enabled: bool) -> None:
        """Enables or disables one option."""
        for option, button in zip(self.options, self.buttons):
            if option.value == value:
                button.set(button.active, enabled)


def radio_row(parent: Tag, options: list[Option], get, set, on_change, **kwargs) -> RadioRow:
    """Radio buttons on one line over a small enum set (ui::radio_row)."""
    return RadioRow(parent, options, get, set, on_change, **kwargs)


class FormRadio(FormRow):
    """Form row: label + RadioRow (ui::form_radio)."""

    def __init__(self, form: Form, label: str, help_text: str | None, options, get, set, on_change,
                 wrap: bool = False, change_only: bool = False):
        super().__init__(form, label, help_text)
        self.radio = RadioRow(self.cell, options, get, set, on_change, wrap=wrap, change_only=change_only)

    def refresh(self) -> None:
        self.radio.refresh()


# ---------------------------------------------------------------------------
# Values as text
# ---------------------------------------------------------------------------

def format_value(si: float, family: UnitFamily, choices: UnitChoices, field_id: str, fmt: str = "%.4g") -> str:
    """Value formatted in the user's display unit, e.g. "24.5 bar"."""
    unit = unit_of(choices, field_id, family)
    value = cformat(fmt, to_display(unit, si))
    return value + (" " + unit.label if unit.label else "")


def speed_all_units(rad_s: float) -> str:
    """Speed in all three units, e.g. "3000 rpm = 50 Hz = 314.2 rad/s"."""
    hz = abs(rad_s) / (2.0 * math.pi)
    return "%.4g rpm = %.4g Hz = %.4g rad/s" % (hz * 60.0, hz, abs(rad_s))


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def has_points(x: Iterable[float], y: Iterable[float]) -> bool:
    """True when at least one (x, y) pair is finite."""
    for a, b in zip(x, y):
        if math.isfinite(a) and math.isfinite(b):
            return True
    return False


def fit_if(axis: Tag, has_data: bool) -> None:
    """Axis that auto-fits only when the plot has data (no tick labels when empty).

    ImPlot's fit on an empty plot changes the limits every frame, so empty plots must not fit.
    """
    dpg.configure_item(axis, auto_fit=has_data, no_tick_labels=not has_data)


def empty_plot(x_axis: Tag, y_axis: Tag, message: str = "No data yet") -> Tag:
    """For an empty plot: fixed 0..1 limits and a centred message. Returns the text item."""
    dpg.set_axis_limits(x_axis, 0.0, 1.0)
    dpg.set_axis_limits(y_axis, 0.0, 1.0)
    return dpg.add_text_point(0.5, 0.5, label=message, parent=y_axis)


# ---------------------------------------------------------------------------
# Floating-window shadow
# ---------------------------------------------------------------------------

class WindowShadows:
    """Soft drop shadow around floating windows and popups (ui::window_shadow).

    Dear ImGui has no window shadows; the C++ GUI draws fading rings just outside
    the window. Here the rings go on a foreground viewport drawlist, redrawn every
    frame for the windows registered with `add` that are visible and not docked.
    """

    RINGS = 14
    OFFSET_Y = 3.0  # light from above: the shadow falls lower

    def __init__(self):
        self.windows: list[Tag] = []
        self.drawlist = dpg.add_viewport_drawlist(front=True)

    def add(self, window: Tag) -> None:
        """Gives `window` a shadow while it floats."""
        self.windows.append(window)

    def update(self) -> None:
        """Redraws the rings for the current window positions (call once per frame)."""
        dpg.delete_item(self.drawlist, children_only=True)
        rounding = 4.0 * theme.dpi_scale()
        for window in self.windows:
            if not dpg.does_item_exist(window) or not dpg.is_item_shown(window):
                continue
            state = dpg.get_item_state(window)
            if not state.get("visible", True) or state.get("docked", False):
                continue
            x, y = dpg.get_item_pos(window)
            w, h = dpg.get_item_rect_size(window)
            if w <= 0 or h <= 0:
                continue
            for i in range(1, self.RINGS + 1):
                t = i / self.RINGS
                alpha = 0.24 * (1.0 - t) * (1.0 - t)
                dpg.draw_rectangle((x - i, y - i + self.OFFSET_Y), (x + w + i, y + h + i + self.OFFSET_Y),
                                   color=[0, 0, 0, round(alpha * 255)], rounding=rounding + i, thickness=1.0,
                                   parent=self.drawlist)
