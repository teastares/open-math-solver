"""Hold Windows read-share-only handles for immutable benchmark inputs."""

from contextlib import ExitStack, contextmanager
import ctypes
from ctypes import wintypes
from pathlib import Path

GENERIC_READ = 0x80000000
FILE_SHARE_READ = 0x00000001
OPEN_EXISTING = 3
FILE_ATTRIBUTE_NORMAL = 0x00000080
INVALID_HANDLE_VALUE = ctypes.c_void_p(-1).value


def kernel_functions():
    kernel = ctypes.WinDLL("kernel32", use_last_error=True)
    open_file = kernel.CreateFileW
    open_file.argtypes = (
        wintypes.LPCWSTR, wintypes.DWORD, wintypes.DWORD, ctypes.c_void_p,
        wintypes.DWORD, wintypes.DWORD, wintypes.HANDLE,
    )
    open_file.restype = wintypes.HANDLE
    close_handle = kernel.CloseHandle
    close_handle.argtypes = (wintypes.HANDLE,)
    close_handle.restype = wintypes.BOOL
    return open_file, close_handle


def close_read_handle(close_handle, handle, path):
    if not close_handle(handle):
        error = ctypes.WinError(ctypes.get_last_error())
        error.add_note(str(path))
        raise error


@contextmanager
def hold_readonly(paths):
    open_file, close_handle = kernel_functions()
    # Resolve and deduplicate so distinct inputs have distinct handles.
    unique = dict.fromkeys(Path(path).resolve(strict=True) for path in paths)
    with ExitStack() as stack:
        for path in unique:
            handle = open_file(str(path), GENERIC_READ, FILE_SHARE_READ, None,
                               OPEN_EXISTING, FILE_ATTRIBUTE_NORMAL, None)
            if handle == INVALID_HANDLE_VALUE:
                error = ctypes.WinError(ctypes.get_last_error())
                error.add_note(str(path))
                raise error
            stack.callback(close_read_handle, close_handle, handle, path)
        yield
