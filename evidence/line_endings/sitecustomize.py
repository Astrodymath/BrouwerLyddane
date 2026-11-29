"""Simulate Windows text-mode writing on Linux: every text-mode open for writing that does not set newline
translates '\n' to '\r\n' on write, as CPython does on Windows (newline=None -> os.linesep = '\r\n')."""
import builtins, io
_open = io.open
def _winopen(file, mode='r', buffering=-1, encoding=None, errors=None, newline=None, closefd=True, opener=None):
    if 'b' not in mode and any(c in mode for c in 'wax+') and newline is None:
        newline = '\r\n'
    return _open(file, mode, buffering, encoding, errors, newline, closefd, opener)
builtins.open = _winopen
io.open = _winopen
