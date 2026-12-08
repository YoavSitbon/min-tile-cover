"""Synchronous worker adapter for the existing local application."""
import json
import time
import math
import app
import tile_families as tf

pending = None

def families():
    return [dict(key=f.key, name=f.name, short=f.short, group=f.group,
                 conditions=f.conditions, free=not f.rigid, preview=tf.preview(f.key))
            for f in tf.FAMILIES.values()]

def dispatch(route, body, emit):
    global pending
    if route == "geometry":
        try:
            a,b = app.drawing_regions(body.get("strokes", []))
            out = dict(pencil_add=app.rings_of(a), pencil_sub=app.rings_of(b))
        except Exception:
            out = dict(pencil_add=[], pencil_sub=[])
        try:
            shape, r = app.parse_shape(body), app.parse_radius(body)
            out.update(ok=True,area=shape.area,lower_bound=app.lower_bound(shape,r),
                       pieces=len(getattr(shape,"geoms",[shape])))
        except Exception as e:
            out.update(ok=False,error=str(e))
        return out
    if route != "run":
        return dict(ok=False,error="Unknown route")
    try:
        shape,r = app.parse_shape(body),app.parse_radius(body)
        if shape.area/(math.pi*r*r)>5000:
            raise ValueError("Use a larger radius.")
        mode=body.get("mode","tiles")
        if mode not in ("tiles","free"):
            raise ValueError("Unknown mode.")
        fams=[k for k in body.get("families",[]) if k in tf.FAMILIES]
        if mode=="tiles" and not fams:
            raise ValueError("Select at least one tile family.")
        opts=dict(families=fams,samples=max(1,min(50,int(body.get("samples_per_family",4)))),
                  force_inside=bool(body.get("force_inside",True)),no_gaps=bool(body.get("no_gaps",False)))
        job=app.Job()
        job.update(running=True,area=shape.area,lower_bound=app.lower_bound(shape,r),mode=mode,
                   force_inside=opts["force_inside"],no_gaps=opts["no_gaps"])
        pending=(job,shape,r,mode,max(1.,float(body.get("time_limit",60))),opts)
        emit(json.dumps(job.snapshot()))
        return dict(ok=True)
    except Exception as e:
        return dict(ok=False,error=str(e))

def run_pending(emit):
    global pending
    job,shape,r,mode,limit,opts=pending
    pending=None
    def notify(info):
        job.state.update(progress=info.get("progress",job.state["progress"]),message=info.get("message",""))
        if mode=="free" and info.get("count") is not None:
            job.state["free"]={k:info[k] for k in ("count","centers","lower_bound","optimal","seconds","history","r")}
        if "family" in info:
            job.state["results"][info["family"]]=info["result"]
        if "best_family" in info:
            job.state["best_family"]=info["best_family"]
        emit(json.dumps(job.snapshot()))
    try:
        if mode=="free":
            app.free_cover(shape,r,time_limit=limit,on_progress=notify)
        else:
            app.find_best_tile(shape,r,opts["families"],time_limit=limit,samples_per_family=opts["samples"],
                               force_inside=opts["force_inside"],no_gaps=opts["no_gaps"],on_progress=notify)
    except Exception as e:
        job.update(error=f"{type(e).__name__}: {e}")
    finally:
        job.update(running=False,elapsed=time.time()-job.t0,progress=1.)
        emit(json.dumps(job.snapshot()))
