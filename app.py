#!/usr/bin/env python3
"""
app.py - interactive UI for min_tile_cover.

Starts a small local web server. Open the printed address in a browser, draw
the shape to cover, and press "Find best tile". The server tries every
selected family of convex tiles that tile the plane monohedrally, and reports
which tile needs the fewest unit disks to cover the shape.

Usage:
    python app.py [--port 8000]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import threading
import time
import traceback
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import numpy as np
from shapely.geometry import Polygon

import tile_families as tf
from best_tile import find_best_tile

STATIC_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static")


# ---------------------------------------------------------------------------
# Background job (one search at a time)
# ---------------------------------------------------------------------------

class Job:
    def __init__(self):
        self.lock = threading.Lock()
        self.thread = None
        self.stop_flag = threading.Event()
        self.reset()

    def reset(self):
        self.state = {
            "running": False, "progress": 0.0, "elapsed": 0.0, "message": "",
            "area": 0.0, "lower_bound": 0, "results": {}, "best_family": None,
            "error": None,
        }
        self.t0 = time.time()

    def snapshot(self):
        with self.lock:
            s = json.loads(json.dumps(self.state))
        if s["running"]:
            s["elapsed"] = time.time() - self.t0
        return s

    def update(self, **kw):
        with self.lock:
            self.state.update(kw)

    def start(self, shape, r, families, time_limit, samples):
        if self.thread and self.thread.is_alive():
            raise RuntimeError("A search is already running")
        self.reset()
        self.stop_flag.clear()
        self.update(running=True, area=shape.area,
                    lower_bound=max(1, math.ceil(shape.area / (math.pi * r * r) - 1e-9)))
        self.thread = threading.Thread(
            target=self._run, args=(shape, r, families, time_limit, samples), daemon=True)
        self.thread.start()

    def _run(self, shape, r, families, time_limit, samples):
        def on_progress(info):
            # info: dict with keys progress, message, results, best_family
            with self.lock:
                self.state["progress"] = info.get("progress", self.state["progress"])
                self.state["message"] = info.get("message", "")
                if "family" in info:
                    self.state["results"][info["family"]] = info["result"]
                if "best_family" in info:
                    self.state["best_family"] = info["best_family"]

        try:
            find_best_tile(shape, r, families, time_limit=time_limit,
                           samples_per_family=samples, on_progress=on_progress,
                           should_stop=self.stop_flag.is_set)
        except Exception as e:  # report to the UI instead of dying silently
            traceback.print_exc()
            self.update(error=f"{type(e).__name__}: {e}")
        finally:
            self.update(running=False, elapsed=time.time() - self.t0, progress=1.0)


JOB = Job()


# ---------------------------------------------------------------------------
# HTTP handler
# ---------------------------------------------------------------------------

class Handler(BaseHTTPRequestHandler):
    def log_message(self, fmt, *args):   # keep the console quiet
        pass

    def _send(self, code, body, ctype="application/json"):
        data = body if isinstance(body, bytes) else json.dumps(body).encode()
        self.send_response(code)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(data)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(data)

    def do_GET(self):
        if self.path in ("/", "/index.html"):
            with open(os.path.join(STATIC_DIR, "index.html"), "rb") as f:
                self._send(200, f.read(), "text/html; charset=utf-8")
        elif self.path == "/api/families":
            self._send(200, [
                {"key": f.key, "name": f.name, "short": f.short, "group": f.group,
                 "conditions": f.conditions}
                for f in tf.FAMILIES.values()
            ])
        elif self.path == "/api/status":
            self._send(200, JOB.snapshot())
        else:
            self._send(404, {"error": "not found"})

    def do_POST(self):
        length = int(self.headers.get("Content-Length", 0))
        try:
            body = json.loads(self.rfile.read(length) or b"{}")
        except json.JSONDecodeError:
            return self._send(400, {"ok": False, "error": "invalid JSON"})

        if self.path == "/api/run":
            try:
                shape = Polygon(body["shape"]).buffer(0)
                if shape.geom_type != "Polygon" or shape.area <= 1e-9:
                    raise ValueError("The shape must be a simple polygon with positive area "
                                     "(edges must not cross).")
                r = float(body.get("radius", 1.0))
                if r <= 0:
                    raise ValueError("The radius must be positive.")
                fams = [k for k in body.get("families", []) if k in tf.FAMILIES]
                if not fams:
                    raise ValueError("Select at least one tile family.")
                JOB.start(shape, r, fams,
                          time_limit=max(1.0, float(body.get("time_limit", 60))),
                          samples=max(1, min(50, int(body.get("samples_per_family", 4)))))
                self._send(200, {"ok": True})
            except (ValueError, KeyError, RuntimeError) as e:
                self._send(200, {"ok": False, "error": str(e)})
        elif self.path == "/api/stop":
            JOB.stop_flag.set()
            self._send(200, {"ok": True})
        else:
            self._send(404, {"error": "not found"})


def main():
    ap = argparse.ArgumentParser(description="Interactive UI for min_tile_cover")
    ap.add_argument("--port", type=int, default=8000)
    ap.add_argument("--no-browser", action="store_true", help="do not open a browser")
    args = ap.parse_args()
    # build the tile library in the background so the first run starts quickly
    threading.Thread(target=tf.warm_up, daemon=True).start()
    server = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    url = f"http://localhost:{args.port}/"
    print(f"Min Tile Cover UI running at {url}  (Ctrl+C to stop)")
    if not args.no_browser:
        try:
            webbrowser.open(url)
        except Exception:
            pass
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("\nStopped.")


if __name__ == "__main__":
    main()
