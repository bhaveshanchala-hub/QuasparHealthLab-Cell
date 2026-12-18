"""Production launcher: ``python -m hosted.serve``.

The same server as ``uvicorn hosted.asgi:app``, with one difference that matters for latency. When uvicorn
starts more than one worker process it binds the listening socket itself without naming a protocol, and
asyncio then leaves Nagle's algorithm on for every accepted connection. A response is written as two
packets (headers, then body), so each response smaller than one packet waited about 40 ms for the client's
delayed acknowledgement. Measured on the container before this launcher: 44 ms for /healthz and 68 ms for a
draft save whose server time was 24 ms. Binding the socket here as TCP removes the wait.

    HELIOS_WEB_HOST      address to listen on (default 0.0.0.0, the container's own network)
    HELIOS_WEB_PORT      port (default 8080)
    HELIOS_WEB_WORKERS   worker processes (default 2)
"""
import os
import socket
import sys

import uvicorn
from uvicorn.supervisors import Multiprocess


def listening_socket(host, port):
    family = socket.AF_INET6 if ":" in host else socket.AF_INET
    sock = socket.socket(family, socket.SOCK_STREAM, socket.IPPROTO_TCP)
    sock.setsockopt(socket.SOL_SOCKET, socket.SO_REUSEADDR, 1)
    sock.bind((host, port))
    sock.set_inheritable(True)
    return sock


def main():
    host = os.environ.get("HELIOS_WEB_HOST", "0.0.0.0")
    port = int(os.environ.get("HELIOS_WEB_PORT", "8080"))
    workers = max(1, int(os.environ.get("HELIOS_WEB_WORKERS", "2")))
    config = uvicorn.Config(
        "hosted.asgi:app", host=host, port=port, workers=workers, proxy_headers=True,
        forwarded_allow_ips=os.environ.get("HELIOS_FORWARDED_ALLOW_IPS", "*"), server_header=False,
        timeout_keep_alive=5, limit_concurrency=200, access_log=False,
        log_level=os.environ.get("HELIOS_WEB_LOG_LEVEL", "info"))
    server = uvicorn.Server(config)
    sock = listening_socket(host, port)
    if workers > 1:
        Multiprocess(config, target=server.run, sockets=[sock]).run()
    else:
        server.run(sockets=[sock])
    return 0


if __name__ == "__main__":
    sys.exit(main())
