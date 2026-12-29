"""
The `proletract` command.

Run:  pytest -q tests/test_cli.py
"""
import http.client
import socket
import subprocess
import sys
import time


def test_the_server_keeps_answering_after_many_requests():
    # its output once went to a pipe that nobody read: the server froze when the pipe was full
    with socket.socket() as s:
        s.bind(("127.0.0.1", 0))
        port = s.getsockname()[1]
    process = subprocess.Popen(
        [sys.executable, "-m", "proletract.cli.main", "--backend-only", "--no-reload", "--no-browser", "--backend-port", str(port)],
        stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        for _ in range(100):
            try:
                socket.create_connection(("127.0.0.1", port), timeout=1).close()
                break
            except OSError:
                time.sleep(0.2)
        connection = http.client.HTTPConnection("127.0.0.1", port, timeout=5)
        for _ in range(1500):
            connection.request("GET", "/not-a-page/" + "x" * 80)
            response = connection.getresponse()
            response.read()
            assert response.status == 404
    finally:
        process.terminate()
        process.wait(timeout=15)
