"""ASGI entry point: ``uvicorn hosted.asgi:app``. Configuration is validated before anything listens."""
from .app import create_app

app = create_app()
