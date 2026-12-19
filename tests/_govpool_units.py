"""Work units for ``tests/test_govpool.py``; they live in their own module so spawned workers can import them."""

from __future__ import annotations

import os
import time

_COUNTERS = None      # RawArray('q'): progress ticks per slot
_STARTS = None        # RawArray('q'): how many times a unit for this slot started
_PIDS = None          # RawArray('q'): pid of the worker running the slot's unit


def init(counters, starts, pids) -> None:
    global _COUNTERS, _STARTS, _PIDS
    _COUNTERS, _STARTS, _PIDS = counters, starts, pids


def spin(slot: int, cpu_seconds: float) -> dict:
    """Burn ``cpu_seconds`` of this process's CPU time, bumping the slot's counter as it goes.

    Measured in process CPU time, so a frozen spell does not count and the unit resumes where it was.
    """
    _STARTS[slot] += 1
    _PIDS[slot] = os.getpid()
    t0 = time.process_time()
    x = 0.0
    ticks = 0
    while time.process_time() - t0 < cpu_seconds:
        for i in range(2000):
            x += i * 1e-9
        ticks += 1
        _COUNTERS[slot] = ticks
    return {"slot": slot, "ticks": ticks, "pid": os.getpid()}


def nap(key: int, seconds: float) -> int:
    time.sleep(seconds)
    return key * 2


def timed_nap(key: int, seconds: float) -> tuple:
    """Sleep; return when the unit ran (system-wide clock) so the parent can count overlaps."""
    t0 = time.time()
    time.sleep(seconds)
    return key, t0, time.time(), os.getpid()


def fail(msg: str) -> None:
    raise ValueError(msg)


class _Unpicklable(Exception):
    def __init__(self, a, b):
        super().__init__(a)
        self.b = b


def fail_oddly() -> None:
    raise _Unpicklable("odd", 1)


def die(code: int) -> None:
    os._exit(code)
