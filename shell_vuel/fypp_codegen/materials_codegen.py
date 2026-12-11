"""Reads ``materials.json`` and exposes compile-time material data to fypp.

Imported by fypp itself (``-m materials_codegen``, see ``FYPP_FLAGS`` in the
``justfile`` and ``tools/fypp_preprocess.py``), not run standalone. Every ``.fypp`` template
under ``src/material/`` reaches this module's data through ``${...}$``/
``#:for`` expressions -- it owns no Fortran-shaped logic, only data and tiny
formatting helpers, the same way ``tools/materials_codegen.py``'s prototype
(``tools/preprocessor.py`` in the exploratory ``test-fypp`` project) did.

``materials.json`` stays a manifest, structurally the same as the runtime
``material.mat`` it replaces: ``slot``, ``kind``, and a path to another file
holding that slot's actual parameters (kind-dependent schema). The only
things that move are *when* that file is read (here, at fypp-expansion
time, not by Fortran at Abaqus runtime) and its format (JSON).
"""
import json
import os
from pathlib import Path

import numpy as np

# ROOT = Path(__file__).resolve().parent.parent
# DEFAULT_MATERIALS_JSON = ROOT / "simulations" / "SemiCyl_VUEL" / "materials.json"
# MATERIALS_JSON = Path(os.environ.get("MATERIALS_JSON", DEFAULT_MATERIALS_JSON))

# The `kind` column values of materials.json. registry.fypp writes these into
# its MAT_LINEAR / MAT_PANN_ND_GL_EPS parameters, so they are defined only here.
MAT_LINEAR = 1
MAT_PANN_ND_GL_EPS = 2


def _section(layers):
    """Two-director section of layers listed bottom to top, each with t, emod, nu, rho,
    optional kappas and soft. A hard block is a run of hard layers anchored at its stiffness
    weighted centroid; a soft layer between two blocks carries the slopes a' = d/t, b' = 1 - a',
    several in a row share d in series, an outer one has (1, 0). The reference surface is the
    mid-thickness. Returns c0 (13 x 13), the rotary inertias (soft, hard) and the scalars."""
    n = len(layers)
    z = np.concatenate([[0.0], np.cumsum([l["t"] for l in layers])])
    zn = 0.5 * z[-1]
    soft = [bool(l.get("soft", False)) for l in layers]
    ebar = [l["emod"] / (1.0 - l["nu"] ** 2) for l in layers]
    g = [l["emod"] / (2.0 * (1.0 + l["nu"])) * l.get("kappas", 1.0) for l in layers]
    blocks, k = [], 0
    while k < n:
        if soft[k]:
            k += 1
            continue
        j = k
        while j + 1 < n and not soft[j + 1]:
            j += 1
        ks = range(k, j + 1)
        zm = sum(ebar[i] * layers[i]["t"] * 0.5 * (z[i] + z[i + 1]) for i in ks) / sum(
            ebar[i] * layers[i]["t"] for i in ks)
        blocks.append((k, j, zm))
        k = j + 1
    a0 = np.zeros(n)  # a at the bottom of each layer
    da = np.zeros(n)  # slope a'
    if not blocks:
        da[:] = 1.0
        a0 = z[:-1] - zn
    for m, (k, j, zm) in enumerate(blocks):
        a0[k:j + 1] = zm - zn
        if m == 0:
            for i in range(k):  # outer soft layers below
                da[i] = 1.0
            for i in range(k - 1, -1, -1):
                a0[i] = (a0[i + 1] if i + 1 < n else 0.0) - da[i] * layers[i]["t"]
        if m + 1 < len(blocks):
            nk, nj, nzm = blocks[m + 1]
            run = range(j + 1, nk)
            w = sum(layers[i]["t"] / g[i] for i in run)
            a = zm - zn
            for i in run:
                da[i] = (nzm - zm) / (g[i] * w)
                a0[i] = a
                a += da[i] * layers[i]["t"]
        else:
            for i in range(j + 1, n):  # outer soft layers above
                da[i] = 1.0
                a0[i] = (a0[i - 1] + da[i - 1] * layers[i - 1]["t"]) if i > j + 1 else zm - zn
    gp, gw = np.polynomial.legendre.leggauss(3)
    c = np.zeros((9, 9)); mass = np.zeros(3); s = np.zeros((2, 2)); gt = 0.0
    for i, l in enumerate(layers):
        q = np.array([[1, l["nu"], 0], [l["nu"], 1, 0], [0, 0, 0.5 * (1 - l["nu"])]]) * ebar[i]
        t = l["t"]
        for xi, w in zip(gp, gw):
            zz = z[i] + 0.5 * t * (xi + 1)
            aa = a0[i] + da[i] * (zz - z[i])
            wv = np.array([1.0, aa, zz - zn - aa])
            c += 0.5 * t * w * np.kron(np.outer(wv, wv), q)
            mass += 0.5 * t * w * l["rho"] * wv ** 2
        sl = np.array([da[i], 1.0 - da[i]])
        s += g[i] * t * np.outer(sl, sl)
        gt += g[i] / l.get("kappas", 1.0) * t
    c0 = np.zeros((13, 13))
    c0[:9, :9] = c
    for i in range(2):
        for j in range(2):
            c0[9 + 2 * i:11 + 2 * i, 9 + 2 * j:11 + 2 * j] = s[i, j] * np.eye(2)
    # the soft director of a section without soft layer, and the other way round, still needs a mass
    rin = [mass[1] or mass[2], mass[2] or mass[1]]
    e = max(range(n), key=lambda i: ebar[i])
    return {
        "c0": c0, "rin": rin, "t": float(z[-1]), "rho": float(mass[0] / z[-1]),
        "gref": float(gt / z[-1]), "emod": layers[e]["emod"], "nu": layers[e]["nu"],
        "kappas": layers[e].get("kappas", 1.0),
        "cwave": float(max(np.sqrt(ebar[i] / layers[i]["rho"]) for i in range(n))),
    }


def _load_linear_params(path):
    data = json.loads(path.read_text())
    layers = data.get("layers") or [{k: data[k] for k in ("t", "emod", "nu", "rho", "kappas")}]
    return _section(layers)


PANN_TYPE = "ml_nd_gl_eps_to_nd_pot"
# The branch of the exported tree holding the net: `<PANN_NET_BRANCH>/layers/
# <i>/weight` and `.../bias`. Named outright rather than searched for, so a
# tree that grows a second net cannot quietly change which one is compiled in.
PANN_NET_BRANCH = (
    "model/modules/ml_nd_gl_eps_to_nd_pot_nd_gl_eps_to_nd_pot/wrapped"
)
PANN_N_EPS = 8
# The activation names nn_activation's act_from_name accepts.
PANN_ACTIVATIONS = {"linear", "identity", "none", "softplus", "squareplus"}


class Layer:
    """One affine layer, `w` already in Fortran's (n_out, n_in) layout."""

    def __init__(self, w, b):
        self.w = w
        self.b = b

    @property
    def n_out(self):
        return self.w.shape[0]

    @property
    def n_in(self):
        return self.w.shape[1]


def _load_pann_params(path):
    """Read a PANN tree: `path` is its `model.json`, the `.npy` files sit
    beside it. Everything the Fortran side used to check at load time is
    checked here instead, so a bad model fails the build, not the job.
    """
    data = json.loads(path.read_text())
    config = data["config"]
    arch = config["architecture"]

    def fail(what):
        raise ValueError(f"{path}: {what}")

    if arch["type"] != PANN_TYPE:
        fail(f"architecture type is {arch['type']!r}, expected {PANN_TYPE!r}")
    for key in ("h", "rho"):
        if key not in config:
            fail(f"config has no {key!r}")
        if not config[key] > 0:
            fail(f"config {key!r} must be positive")
    if arch["activation"].lower() not in PANN_ACTIVATIONS:
        fail(f"activation {arch['activation']!r} is not implemented")

    # Leaf path -> .npy file, the path spelled the way PANN_NET_BRANCH is.
    leaves = {
        "/".join(str(p["v"]) for p in leaf["path"]): leaf["value"]
        for leaf in data["arrays"]["leaves"]
    }

    def load(name):
        a = np.load(path.parent / leaves[name], allow_pickle=False)
        a = np.asarray(a, dtype=np.float64)
        if not np.all(np.isfinite(a)):
            fail(f"{name} holds non-finite values")
        return a

    width_sizes = arch["width_sizes"]
    layers = []
    for i in range(len(width_sizes) + 1):
        wname = f"{PANN_NET_BRANCH}/layers/{i}/weight"
        bname = f"{PANN_NET_BRANCH}/layers/{i}/bias"
        if wname not in leaves:
            fail(f"no array {wname}")
        # The export stores kernels as (n_in, n_out); linear_t wants
        # (n_out, n_in). A square layer would not reveal a wrong transpose.
        w = load(wname).T
        b = load(bname) if bname in leaves else None
        if w.ndim != 2:
            fail(f"{wname} is not a matrix")
        if b is not None and b.shape != (w.shape[0],):
            fail(f"{bname} has shape {b.shape}, expected ({w.shape[0]},)")
        layers.append(Layer(w, b))

    n_outs = [layer.n_out for layer in layers]
    if n_outs[:-1] != width_sizes:
        fail(f"layer widths {n_outs[:-1]} disagree with width_sizes {width_sizes}")
    for i in range(1, len(layers)):
        if layers[i].n_in != layers[i - 1].n_out:
            fail(f"layer {i} takes {layers[i].n_in} inputs, "
                 f"layer {i - 1} returns {layers[i - 1].n_out}")
    if layers[0].n_in != PANN_N_EPS:
        fail(f"the net takes {layers[0].n_in} inputs, expected {PANN_N_EPS}")
    if layers[-1].n_out != 1:
        fail(f"the net returns {layers[-1].n_out} values, a potential is a scalar")

    return {
        "t": config["h"],
        "cs": config["cs"],
        "rho": config["rho"],
        "activation": arch["activation"],
        "layers": layers,
    }


# One loader per compiled-in kind.
PARAM_LOADERS = {
    MAT_LINEAR: _load_linear_params,
    MAT_PANN_ND_GL_EPS: _load_pann_params,
}

SUPPORTED_KINDS = set(PARAM_LOADERS)


class Material:
    def __init__(self, slot, kind, params):
        self.slot = slot
        self.kind = kind
        self.params = params


def load_materials(materials_json: str) -> list[Material]:
    materials_json = Path(materials_json).resolve()
    manifest_dir = materials_json.parent
    data = json.loads(materials_json.read_text())

    materials = []
    seen_slots = set()
    for row in data["materials"]:
        slot, kind, fname = row["slot"], row["kind"], row["file"]
        if slot in seen_slots:
            raise ValueError(f"{materials_json}: slot {slot} listed twice")
        seen_slots.add(slot)
        if kind not in SUPPORTED_KINDS:
            raise ValueError(
                f"{materials_json}: slot {slot} requests kind {kind}, which "
                f"is not compiled in (SUPPORTED_KINDS={sorted(SUPPORTED_KINDS)})"
            )
        params = PARAM_LOADERS[kind](manifest_dir / fname)
        materials.append(Material(slot, kind, params))

    materials.sort(key=lambda m: m.slot)
    return materials

def n_slots(materials: list[Material]) -> int:
    return max((m.slot for m in materials),default= 0)


# MATERIALS = _load()
# N_SLOTS = max((m.slot for m in MATERIALS), default=0)


def f90_real(value, kind="wp"):
    """Format a JSON number as a `_wp`-suffixed Fortran real literal.

    Never emit `_real32`/`_real64`: fypp runs before Abaqus's precision
    (kinds.f90 -> vaba_param.inc) is known, so the kind suffix must stay
    `wp` for the same generated source to compile correctly against either
    an explicitU or explicitU-D Abaqus/Explicit build.
    """
    return f"{float(value):.17e}_{kind}"


def f90_reals(values, kind="wp"):
    """Format a 1-D sequence as the body of a Fortran array constructor.

    Joined with ", " so fypp's line folding has a space to break at.
    """
    return ", ".join(f90_real(v, kind) for v in values)
