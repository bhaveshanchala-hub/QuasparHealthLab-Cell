"""Dependency-free exception types shared by the HTTP workspace and its experiment-intake layer.

The intake layer (``workspace_intake``) needs DuckDB and RDKit, but the HTTP server's ``except`` clauses
need to name the intake exception type. Keeping that type here — in a module with no heavy imports — lets
``workspace.py`` define those ``except`` clauses, and start the server, with NumPy only. The full intake
dependencies are loaded lazily, the first time an experiment-intake route is actually used.
"""


class IntakeError(ValueError):
    """An uploaded file that cannot be used as the kind of file it was uploaded as."""
