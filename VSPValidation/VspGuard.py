'''
Keeps the computer usable while OpenVSP runs: every run of VspRun.run goes through this gate.

room(memory)      with room(GB): waits until fewer than SET.WORKERS runs are open and the run leaves
                  SET.FREE_MEMORY of the computer's memory free, then counts it as open until it ends
free_memory()     memory that is free now [GB], or None where it cannot be asked (not Windows)
LOW               start options for a program of low priority: whatever the user does goes first
step_back()       the same for this process

One run of VSPAERO on a rotor with a long wake takes 3 GB. Twelve at the same time once
stopped a computer with 16 GB. The runs are counted within one program: do not start two of
these tools (VSPValidation.py, RotorTrials.py) at the same time.

Overview in VSPValidation.py.
'''
import ctypes
import subprocess
import sys
import threading
import time
from contextlib import contextmanager

import VspSettings as SET

BELOW_NORMAL = 0x4000
LOW = dict(creationflags=BELOW_NORMAL) if sys.platform == 'win32' else {}
assert not LOW or BELOW_NORMAL == subprocess.BELOW_NORMAL_PRIORITY_CLASS

_lock = threading.Condition()
_open = []                                                 # [GB asked for] of the runs that are open


class _Status(ctypes.Structure):
    _fields_ = [('length', ctypes.c_ulong), ('load', ctypes.c_ulong)] + [(n, ctypes.c_ulonglong) for n in (
        'total', 'free', 'total_page', 'free_page', 'total_virtual', 'free_virtual', 'free_extended')]


def free_memory():
    if sys.platform != 'win32':
        return None
    s = _Status()
    s.length = ctypes.sizeof(s)
    return s.free / 2.0 ** 30 if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(s)) else None


def _fits(memory):
    if len(_open) >= SET.WORKERS:
        return False
    free = free_memory()
    # the open runs may not have taken yet what they asked for: they are counted in full
    return free is None or free - memory >= SET.FREE_MEMORY and SET.MEMORY_BUDGET >= memory + sum(_open)


@contextmanager
def room(memory):
    start = time.time()
    with _lock:
        while not _fits(memory):
            _lock.wait(2.0)
            if not _open and time.time() - start > SET.PATIENCE:
                raise RuntimeError('not enough free memory: this run needs %.1f GB and %.1f GB have to stay free, but only %.1f GB are free. Close other '
                                   'programs and start again (with --keep, the finished runs are used again)' % (memory, SET.FREE_MEMORY, free_memory() or 0.0))
        _open.append(memory)
    try:
        yield
    finally:
        with _lock:
            _open.remove(memory)
            _lock.notify_all()


def step_back():
    if sys.platform == 'win32':
        ctypes.windll.kernel32.SetPriorityClass(ctypes.c_void_p(-1), BELOW_NORMAL)
