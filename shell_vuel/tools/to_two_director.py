"""Converts an Abaqus input with 4-node VU1 elements to the two-director element.

    python tools/to_two_director.py model.inp model_2dir.inp

Every node gets a companion node (id + OFFSET, same coordinates) that carries the rotation of
the soft director as its dofs 1:3. Boundary conditions on rotations 4:6 of a set X are repeated
on X-soft, the companions of X, as the dofs 1:3.
"""
import re
import sys

src, dst = sys.argv[1:3]
text = open(src, newline="").read()
eol = "\r\n" if "\r\n" in text else "\n"


def is_kw(ln):
    return ln.startswith("*") and not ln.startswith("**")


def ids(block):
    return [int(v) for b in block if not b.startswith("**") for v in re.findall(r"-?\d+", b)]


# blocks: a keyword line and the lines after it
blocks = []
for ln in text.splitlines():
    if is_kw(ln) or not blocks:
        blocks.append([ln, []])
    else:
        blocks[-1][1].append(ln)
data = lambda b: [x for x in b[1] if x.strip() and not x.startswith("**")]  # noqa: E731

OFF = 10 ** len(str(max(int(x.split(",")[0]) for b in blocks if b[0].split(",")[0].strip().upper() == "*NODE" for x in data(b))))
bound_sets = {x.split(",")[0].strip() for b in blocks if b[0].split(",")[0].strip().upper() == "*BOUNDARY"
              for x in data(b) if not x.split(",")[0].strip().isdigit()}

out = []
for head, body in blocks:
    key = head.split(",")[0].strip().upper()
    if key == "*USER ELEMENT":
        head = re.sub(r"variables=\d+", "variables=202", re.sub(r"nodes=\d+", "nodes=8", head))
        body = body[:1] + ["5, 1, 2, 3"] + body[1:]  # the companion nodes: dofs 1:3
    out += [head] + body
    if key == "*NODE":
        out.append(head)
        for x in data([head, body]):
            f = x.split(",")
            out.append(", ".join([str(int(f[0]) + OFF)] + [v.strip() for v in f[1:]]))
    elif key == "*ELEMENT" and "TYPE=VU1" in head.upper():
        for k, x in enumerate(body):
            if x.strip() and not x.startswith("**"):
                v = [int(t) for t in x.split(",") if t.strip()]
                out[len(out) - len(body) + k] = ", ".join(str(t) for t in v + [n + OFF for n in v[1:]])
    elif key == "*NSET":
        m = re.search(r"nset=([^,\s]+)", head, re.I)
        if m and m.group(1) in bound_sets:
            n = ids(body)
            out.append(re.sub(r"nset=[^,\s]+", "nset=%s-soft" % m.group(1), head, flags=re.I))
            if "generate" in head.lower():
                out.append("%d, %d, %d" % (n[0] + OFF, n[1] + OFF, n[2] if len(n) > 2 else 1))
            else:
                n = [t + OFF for t in n]
                out += [", ".join(str(t) for t in n[k:k + 16]) for k in range(0, len(n), 16)]
    elif key == "*BOUNDARY":
        for x in data([head, body]):
            f = [t.strip() for t in x.split(",")]
            if f[0] not in bound_sets:
                continue
            if len(f) > 1 and f[1].upper() == "ENCASTRE":
                out.append("%s-soft, 1, 3" % f[0])
            elif len(f) > 2 and f[2].lstrip("-").isdigit() and int(f[2]) >= 4:
                out.append("%s-soft, %d, %d%s" % (f[0], max(int(f[1]), 4) - 3, int(f[2]) - 3,
                                                  "".join(", " + t for t in f[3:])))
open(dst, "w", newline="").write(eol.join(out) + eol)
print("companion nodes: id + %d" % OFF)
