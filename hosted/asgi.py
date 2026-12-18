"""ASGI entry point, started by ``python -m hosted.serve``. Configuration is validated before anything listens."""
from .app import create_app

app = create_app()
