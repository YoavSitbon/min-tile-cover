#!/usr/bin/env python3
"""
app.py - interactive UI for min_tile_cover.

Starts a small local web server. Open the printed address in a browser, draw
the shape to cover, and press "Find best tile". The server tries every
selected family of convex tiles that tile the plane monohedrally, and reports
which tile needs the fewest unit disks to cover the shape. In "Free disks"
mode it instead places the disks freely, without tiles (free_cover.py).

Usage:
    python app.py [--port 8000]
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import threading
import time
import traceback
import webbrowser
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import tile_families as tf
from best_tile import find_best_tile
from free_cover import free_cover
from min_tile_cover import drawing_regions, shape_from_parts, shape_parts

STATIC_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "static")

# Errors raised when the browser drops a connection (e.g. by refreshing the
# page while a response is being sent). They are harmless and not reported.
DISCONNECTS = (ConnectionAbortedError, ConnectionResetError, BrokenPipeError)


class Server(ThreadingHTTPServer):
    daemon_threads = True

    def handle_error(self, request, client_address):
        if isinstance(sys.exc_info()[1], DISCONNECTS):
            return
        super().handle_error(request, client_address)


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
            "error": None, "mode": "tiles", "force_inside": True, "no_gaps": False,
            "free": None,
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

    def start(self, shape, r, mode, time_limit, **opts):
        """Start a search in the background. mode "tiles": opts are families,
        samples, force_inside, no_gaps. mode "free": no options."""
        if self.thread and self.thread.is_alive():
            raise RuntimeError("A search is already running")
        self.reset()
        self.stop_flag.clear()
        self.update(running=True, area=shape.area, lower_bound=lower_bound(shape, r), mode=mode,
                    force_inside=opts.get("force_inside", False),
                    no_gaps=opts.get("no_gaps", False))
        target = self._run_free if mode == "free" else self._run
        self.thread = threading.Thread(target=target, args=(shape, r, time_limit),
                                       kwargs=opts, daemon=True)
        self.thread.start()

    def _run_free(self, shape, r, time_limit):
        def on_progress(info):
            with self.lock:
                self.state["progress"] = info.get("progress", self.state["progress"])
                self.state["message"] = info.get("message", "")
                if info.get("count") is not None:
                    self.state["free"] = {k: info[k] for k in
                                          ("count", "centers", "lower_bound", "optimal",
                                           "seconds", "history", "r")}
        try:
            free_cover(shape, r, time_limit=time_limit, on_progress=on_progress,
                       should_stop=self.stop_flag.is_set)
        except Exception as e:  # report to the UI instead of dying silently
            traceback.print_exc()
            self.update(error=f"{type(e).__name__}: {e}")
        finally:
            self.update(running=False, elapsed=time.time() - self.t0, progress=1.0)

    def _run(self, shape, r, time_limit, families, samples, force_inside, no_gaps):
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
                           should_stop=self.stop_flag.is_set, force_inside=force_inside,
                           no_gaps=no_gaps)
        except Exception as e:  # report to the UI instead of dying silently
            traceback.print_exc()
            self.update(error=f"{type(e).__name__}: {e}")
        finally:
            self.update(running=False, elapsed=time.time() - self.t0, progress=1.0)


JOB = Job()


def lower_bound(shape, r):
    """Area lower bound on the number of disks."""
    return max(1, math.ceil(shape.area / (math.pi * r * r) - 1e-9))


def parse_shape(body):
    """The shape from a request: "parts" and pencil "strokes" (see
    shape_from_parts), or a plain "shape" point list."""
    if "shape" in body and "parts" not in body:
        parts = [{"op": "add", "rings": [body["shape"]]}]
    else:
        parts = body.get("parts", [])
    strokes = body.get("strokes", [])
    if not isinstance(parts, list) or not isinstance(strokes, list):
        raise ValueError("Invalid shape.")
    if not parts and not strokes:
        raise ValueError("No shape given.")
    try:
        return shape_from_parts(parts, strokes)
    except ValueError:
        if strokes and not any(p.get("op", "add") == "add" for p in parts):
            raise ValueError("No closed loop yet: the pencil lines do not enclose anything.")
        raise


def rings_of(geom):
    """Polygons of a geometry as lists of rings (outline first), for drawing."""
    if geom.is_empty:
        return []
    return [[[[round(x, 6), round(y, 6)] for x, y in ring.coords]
             for ring in (p.exterior, *p.interiors)] for p in shape_parts(geom)]


def parse_radius(body):
    r = float(body.get("radius", 1.0))
    if not math.isfinite(r) or r <= 0:
        raise ValueError("The radius must be positive.")
    return r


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
        try:
            self.wfile.write(data)
        except DISCONNECTS:
            pass                 # the browser closed the connection (e.g. a page refresh)

    def do_GET(self):
        if self.path in ("/", "/index.html"):
            with open(os.path.join(STATIC_DIR, "index.html"), "rb") as f:
                self._send(200, f.read(), "text/html; charset=utf-8")
        elif self.path == "/api/families":
            self._send(200, [
                {"key": f.key, "name": f.name, "short": f.short, "group": f.group,
                 "conditions": f.conditions, "free": not f.rigid, "preview": tf.preview(f.key)}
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

        if self.path == "/api/geometry":
            # Area and lower bound of the shape being drawn (shown before a run),
            # and the regions enclosed by the pencil lines (for drawing them).
            try:
                pen_add, pen_sub = drawing_regions(body.get("strokes", []))
                out = {"pencil_add": rings_of(pen_add), "pencil_sub": rings_of(pen_sub)}
            except Exception as e:
                out = {"pencil_add": [], "pencil_sub": []}
            try:
                shape = parse_shape(body)
                r = parse_radius(body)
                out.update(ok=True, area=shape.area, lower_bound=lower_bound(shape, r),
                           pieces=len(getattr(shape, "geoms", [shape])))
            except Exception as e:  # bad input: report it to the UI
                out.update(ok=False, error=str(e))
            self._send(200, out)
        elif self.path == "/api/run":
            try:
                shape = parse_shape(body)
                r = parse_radius(body)
                mode = body.get("mode", "tiles")
                if mode not in ("tiles", "free"):
                    raise ValueError(f"Unknown mode: {mode}")
                if shape.area / (math.pi * r * r) > 5000:
                    raise ValueError("The shape is too large for this radius (it would need "
                                     "thousands of disks). Use a larger radius.")
                time_limit = max(1.0, float(body.get("time_limit", 60)))
                if mode == "free":
                    JOB.start(shape, r, "free", time_limit)
                else:
                    fams = [k for k in body.get("families", []) if k in tf.FAMILIES]
                    if not fams:
                        raise ValueError("Select at least one tile family.")
                    JOB.start(shape, r, "tiles", time_limit, families=fams,
                              samples=max(1, min(50, int(body.get("samples_per_family", 4)))),
                              force_inside=bool(body.get("force_inside", True)),
                              no_gaps=bool(body.get("no_gaps", False)))
                self._send(200, {"ok": True})
            except Exception as e:  # bad input or a search already running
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
    server = Server(("127.0.0.1", args.port), Handler)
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
