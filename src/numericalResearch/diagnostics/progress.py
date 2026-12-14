"""Solver progress events, console output, CSV records and optional live plotting."""
from dataclasses import asdict, dataclass, field
from pathlib import Path
from time import perf_counter
import csv

import numpy as np


@dataclass(frozen=True)
class ProgressEvent:
    """One measured solver diagnostic; metric names distinguish residual types."""
    step: int
    time: float
    dt: float
    stage: str
    metric: str
    value: float
    iteration: int | None = None
    method: str = ""
    elapsed: float = 0.


@dataclass
class SolverProgress:
    """Record diagnostics, optionally print and refresh a Matplotlib window.

    Direct solves report no iteration count. Nonlinear field updates are
    explicitly distinguished from true algebraic linear residuals.
    """
    console: bool = True
    livePlot: bool = False
    every: int = 1
    plotInterval: float = .5
    events: list[ProgressEvent] = field(default_factory=list, init=False)

    def __post_init__(self) -> None:
        if self.every < 1 or self.plotInterval < 0:
            raise ValueError("Invalid reporting interval")
        self.step = 0
        self.time = 0.
        self.dt = 0.
        self._start = perf_counter()
        self._lastPlot = -np.inf
        self._figure = None

    def reset(self) -> None:
        """Clear progress for a new model configuration."""
        self.events.clear()
        self.step = 0
        self.time = 0.
        self.dt = 0.
        self._start = perf_counter()
        self._lastPlot = -np.inf

    def begin(self, time: float, dt: float) -> None:
        """Start a new physical step or steady solve (dt=0)."""
        self.step += 1
        self.time = float(time)
        self.dt = float(dt)
        if self.console:
            print(f"[step {self.step}] t={self.time:.6g} s, dt={self.dt:.6g} s", flush=True)

    def emit(self, stage: str, metric: str, value: float,
             iteration: int | None = None, method: str = "") -> None:
        """Record a measured metric, without changing numerical convergence."""
        event = ProgressEvent(self.step, self.time, self.dt, stage, metric,
                              float(value), iteration, method, perf_counter() - self._start)
        self.events.append(event)
        if self.console and (iteration is None or iteration % self.every == 0):
            label = "" if iteration is None else f" iter={iteration}"
            print(f"  {stage}{label}: {metric}={value:.6e} {method}", flush=True)
        if self.livePlot and perf_counter() - self._lastPlot >= self.plotInterval:
            self._refresh()

    def _draw(self, ax) -> None:
        """Draw separate curves for distinct stages and metrics."""
        groups = {}
        for i, event in enumerate(self.events):
            if event.value >= 0 and np.isfinite(event.value):
                groups.setdefault((event.stage, event.metric), []).append((i + 1, max(event.value, 1e-300)))
        ax.clear()
        for (stage, metric), samples in groups.items():
            x, y = zip(*samples)
            ax.semilogy(x, y, label=f"{stage}: {metric}")
        ax.set(xlabel="Diagnostic event", ylabel="Measured value (log scale)")
        ax.grid(alpha=.25)
        if groups:
            ax.legend(fontsize=7, loc="best")

    def _refresh(self) -> None:
        import matplotlib.pyplot as plt
        if self._figure is None:
            plt.ion()
            self._figure, self._axes = plt.subplots(figsize=(9, 5))
            self._figure.show()
        if not plt.fignum_exists(self._figure.number):
            self.livePlot = False
            return
        self._draw(self._axes)
        self._figure.canvas.draw_idle()
        self._figure.canvas.flush_events()
        self._lastPlot = perf_counter()

    def plot(self):
        """Return a static figure of the entire recorded solution history."""
        import matplotlib.pyplot as plt
        fig, ax = plt.subplots(figsize=(9, 5))
        self._draw(ax)
        fig.tight_layout()
        return fig

    def save(self, path: Path) -> None:
        """Write the complete event history, including physical time and method."""
        path = Path(path)
        path.parent.mkdir(parents=True, exist_ok=True)
        with path.open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(ProgressEvent.__dataclass_fields__))
            writer.writeheader()
            writer.writerows(asdict(event) for event in self.events)
