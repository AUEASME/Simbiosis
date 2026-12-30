"""Terminal rendering of the simulation grid and final summary."""

from __future__ import annotations

import ctypes
import os
import sys

from .constants import DEFAULT_CARRYING_CAPACITY
from .world import MapCell, World


# ---------------------------------------------------------------------------
# Console rendering
# ---------------------------------------------------------------------------

_RESET = "\x1b[0m"
_CLEAR_TO_EOL = "\x1b[K"
_CLEAR_BELOW = "\x1b[J"
_HOME = "\x1b[H"
_CLEAR_SCREEN = "\x1b[2J"
_ENTER_ALT_SCREEN = "\x1b[?1049h"
_EXIT_ALT_SCREEN = "\x1b[?1049l"
_HIDE_CURSOR = "\x1b[?25l"
_SHOW_CURSOR = "\x1b[?25h"

# Terminal colour palette for terrain.  Land is rendered on a continuous
# elevation gradient from ForestGreen lowlands to SaddleBrown highlands;
# legacy "mountain" maps are normalised to maximum elevation by World, so
# they still look brown/highland in the environment map.
_WATER_RGB = (0, 206, 209)  # DarkTurquoise
_LOW_ELEVATION_RGB = (34, 139, 34)  # ForestGreen
_HIGH_ELEVATION_RGB = (139, 69, 19)  # SaddleBrown
_TERRAIN_COLORS = {
    "grass": _LOW_ELEVATION_RGB,
    "water": _WATER_RGB,
    "mountain": _HIGH_ELEVATION_RGB,
}
_TERRAIN_SYMBOLS = {"grass": ".", "water": "~", "mountain": "^"}


def _elevation_rgb(elevation: float | None) -> tuple[int, int, int]:
    """Interpolate the lowland-to-highland colour for a normalized elevation.

    Water cells do not call this helper (they use the fixed cyan palette);
    a ``None`` or out-of-range elevation is treated as lowland for defensive
    rendering of manually constructed cells.
    """
    value = 0.0 if elevation is None else max(0.0, min(1.0, elevation))
    return (
        int(
            _LOW_ELEVATION_RGB[0]
            + (_HIGH_ELEVATION_RGB[0] - _LOW_ELEVATION_RGB[0]) * value
            + 0.5
        ),
        int(
            _LOW_ELEVATION_RGB[1]
            + (_HIGH_ELEVATION_RGB[1] - _LOW_ELEVATION_RGB[1]) * value
            + 0.5
        ),
        int(
            _LOW_ELEVATION_RGB[2]
            + (_HIGH_ELEVATION_RGB[2] - _LOW_ELEVATION_RGB[2]) * value
            + 0.5
        ),
    )


def _elevation_symbol(elevation: float | None) -> str:
    """Return a no-colour terrain symbol for one elevation band.

    Three bands keep the environment map readable without ANSI colours:
    ``.`` lowland, ``:`` mid-elevation and ``^`` highland.  Water is handled
    separately as ``~`` and never calls this helper.
    """
    value = 0.0 if elevation is None else max(0.0, min(1.0, elevation))
    if value < (1.0 / 3.0):
        return "."
    if value < (2.0 / 3.0):
        return ":"
    return "^"


def _enable_ansi_on_windows() -> None:
    if os.name != "nt":
        return
    try:
        kernel32 = ctypes.windll.kernel32
        for std_handle in (-11, -12):  # STD_OUTPUT_HANDLE, STD_ERROR_HANDLE
            handle = kernel32.GetStdHandle(std_handle)
            mode = ctypes.c_uint32()
            if kernel32.GetConsoleMode(handle, ctypes.byref(mode)):
                kernel32.SetConsoleMode(handle, mode.value | 0x0004)
    except Exception:
        pass


class ConsoleDisplay:
    """Draws the simulation grid with coloured ■ characters."""

    def __init__(
        self,
        stream=None,
        color: bool = True,
        live: bool = True,
        carrying_capacity: int = DEFAULT_CARRYING_CAPACITY,
        final_only: bool = False,
    ) -> None:
        self.stream = stream if stream is not None else sys.stdout
        self.color = color
        self.live = live
        self.final_only = final_only
        self.carrying_capacity = carrying_capacity
        self._started = False
        self._cursor_hidden = False
        self._in_alt_screen = False

    def _write(self, text: str) -> None:
        self.stream.write(text)
        self.stream.flush()

    def begin_experiment(self, label: str) -> None:
        self.label = label
        if self.live:
            if not self._started:
                _enable_ansi_on_windows()
                self._started = True
            # An alternate screen buffer keeps redraws out of scrollback, so
            # animating cannot grow the terminal log.
            if not self._in_alt_screen:
                self._write(_ENTER_ALT_SCREEN)
                self._in_alt_screen = True
            if not self._cursor_hidden:
                self._write(_HIDE_CURSOR)
                self._cursor_hidden = True
            self._write(_CLEAR_SCREEN + _HOME)

    def _cell_rgb(self, cell: MapCell) -> tuple[int, int, int]:
        red = 255.0
        green = 255.0
        blue = 255.0
        step = 255.0 / self.carrying_capacity
        for insect in cell.insects:
            if not insect._infections:
                green -= step
                blue -= step
            else:
                green -= step
                red -= step
        return (
            max(0, min(255, int(red + 0.5))),
            max(0, min(255, int(green + 0.5))),
            max(0, min(255, int(blue + 0.5))),
        )

    def _render_terrain_row(
        self,
        terrain_row: list[str],
        elevation_row: list[float | None] | None = None,
    ) -> str:
        """Render one environment-map row with water plus elevated land.

        ``terrain_row`` supplies the water/land classification.  Optional
        ``elevation_row`` supplies each land cell's normalized elevation, so
        generated maps show a green-to-brown gradient rather than the old
        binary grass/mountain split.  Legacy callers without elevation data
        fall back to lowland rendering for land cells.
        """
        if elevation_row is None:
            elevation_row = [None] * len(terrain_row)
        if self.color:
            chunks = []
            for terrain, elevation in zip(terrain_row, elevation_row):
                if terrain == "water":
                    red, green, blue = _WATER_RGB
                else:
                    red, green, blue = _elevation_rgb(elevation)
                chunks.append(f"\x1b[38;2;{red};{green};{blue}m■")
            return "".join(chunks) + _RESET
        chunks = []
        for terrain, elevation in zip(terrain_row, elevation_row):
            if terrain == "water":
                chunks.append("~")
            else:
                chunks.append(_elevation_symbol(elevation))
        return "".join(chunks)

    def _render(self, world: World, day: int, infected: int, total: int) -> str:
        percent = (100.0 * infected / total) if total else 0.0
        lines = [
            f"Simbiosis | {getattr(self, 'label', '')} | Day {day} | "
            f"Infected {infected}/{total} ({percent:.1f}%)"
        ]

        gap = "  "
        lines.append(f"{'Mosquito infection':<{world.width}}{gap}Environment")

        terrain_rows = world.terrain
        elevation_rows = getattr(world, "elevation", None)
        for y, row in enumerate(world.map):
            if self.color:
                chunks = []
                for cell in row:
                    red, green, blue = self._cell_rgb(cell)
                    chunks.append(f"\x1b[38;2;{red};{green};{blue}m■")
                infection_row = "".join(chunks) + _RESET
            else:
                infection_row = "".join("■" for _ in row)
            environment_row = self._render_terrain_row(
                terrain_rows[y],
                elevation_rows[y] if elevation_rows is not None else None,
            )
            lines.append(f"{infection_row}{gap}{environment_row}")

        lines.append("Infection: red=uninfected, blue=infected, white=empty (purple=mixed).")
        lines.append(
            "Environment: cyan=water, green=low elevation, brown=high elevation."
        )
        if not self.color:
            lines.append(
                "No color: ~ = water, . = lowland, : = mid-elevation, ^ = highland."
            )
        return "\n".join(lines)

    def draw(self, world: World, day: int, infected: int, total: int) -> None:
        frame = self._render(world, day, infected, total)
        if self.live:
            lines = [line + _CLEAR_TO_EOL for line in frame.split("\n")]
            self._write(_HOME + "\n".join(lines) + "\n" + _CLEAR_BELOW)
        else:
            self._write(frame + "\n\n")

    def end_experiment(self, reason: str, day: int, infected: int, total: int) -> None:
        percent = (100.0 * infected / total) if total else 0.0
        summary = (
            f"Finished ({reason}) on day {day}: "
            f"{infected}/{total} infected ({percent:.1f}%)."
        )
        if self.live:
            # Leave the alternate screen and print the durable summary in the
            # normal terminal buffer; the animated frames are discarded.
            self._leave_alt_screen()
            self._show_cursor()
            self._write(summary + "\n")
        else:
            self._write(summary + "\n\n")

    def _leave_alt_screen(self) -> None:
        if self._in_alt_screen:
            self._write(_EXIT_ALT_SCREEN)
            self._in_alt_screen = False

    def _show_cursor(self) -> None:
        if self._cursor_hidden:
            self._write(_SHOW_CURSOR)
            self._cursor_hidden = False

    def close(self) -> None:
        if self.live:
            try:
                self._leave_alt_screen()
                self._show_cursor()
            except Exception:
                pass
