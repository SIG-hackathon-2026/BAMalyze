"""Exception types shared across the package."""


class BamalyzeError(Exception):
    """A user-facing error (bad input, missing file, ...).

    The message is shown to the user as-is by the CLI, which then exits with status 1.
    Library code raises this instead of calling :func:`sys.exit`, so components can be
    used and tested without terminating the interpreter.
    """
