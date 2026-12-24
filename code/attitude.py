"""
attitude.py - Reader for the STK attitude file and quaternion utilities.

STK convention (attitude file "Quaternions" keyword):
    q = [q1, q2, q3, q4], q4 = scalar, describing the rotation FROM the
    reference axes (here Target LVLH) TO the body axes, i.e.
        v_body = A(q) v_LVLH ,  A(q) = direction cosine matrix.
    Hence a body-fixed vector is expressed in LVLH with v_LVLH = A(q)^T v_body.
"""
import numpy as np


def read_stk_attitude(path):
    """Return (t_s_from_scenario_epoch [N], quaternions [N,4] scalar-last)."""
    t, q = [], []
    in_block = False
    with open(path, "r") as fh:
        for line in fh:
            s = line.strip()
            if s.startswith("Time[") or s.startswith("AttitudeTimeQuaternions"):
                in_block = True
                continue
            if s.startswith("END"):
                break
            if not in_block or not s:
                continue
            parts = s.split()
            if len(parts) == 5:
                vals = [float(p) for p in parts]
                t.append(vals[0])
                q.append(vals[1:])
    q = np.array(q)
    q /= np.linalg.norm(q, axis=1, keepdims=True)
    return np.array(t), q


def slerp(t_query, t_knots, q_knots):
    """Spherical linear interpolation of scalar-last quaternions."""
    tq = np.asarray(t_query, float)
    idx = np.clip(np.searchsorted(t_knots, tq, side="right") - 1, 0,
                  len(t_knots) - 2)
    q0, q1 = q_knots[idx], q_knots[idx + 1].copy()
    dot = np.sum(q0 * q1, axis=1)
    q1[dot < 0] *= -1                     # shortest path
    dot = np.abs(dot)
    s = ((tq - t_knots[idx]) / (t_knots[idx + 1] - t_knots[idx]))[:, None]
    om = np.arccos(np.clip(dot, -1, 1))[:, None]
    so = np.sin(om)
    small = so[:, 0] < 1e-8
    w0 = np.where(small[:, None], 1 - s, np.sin((1 - s) * om) / np.where(small[:, None], 1, so))
    w1 = np.where(small[:, None], s, np.sin(s * om) / np.where(small[:, None], 1, so))
    q = w0 * q0 + w1 * q1
    return q / np.linalg.norm(q, axis=1, keepdims=True)


def dcm_from_quat(q):
    """A(q) (N,3,3): v_body = A @ v_ref, q scalar-last."""
    x, y, z, w = q[:, 0], q[:, 1], q[:, 2], q[:, 3]
    A = np.empty((len(q), 3, 3))
    A[:, 0, 0] = w * w + x * x - y * y - z * z
    A[:, 0, 1] = 2 * (x * y + w * z)
    A[:, 0, 2] = 2 * (x * z - w * y)
    A[:, 1, 0] = 2 * (x * y - w * z)
    A[:, 1, 1] = w * w - x * x + y * y - z * z
    A[:, 1, 2] = 2 * (y * z + w * x)
    A[:, 2, 0] = 2 * (x * z + w * y)
    A[:, 2, 1] = 2 * (y * z - w * x)
    A[:, 2, 2] = w * w - x * x - y * y + z * z
    return A


def body_vector_in_lvlh(q, v_body):
    """Express a body-fixed vector in LVLH for every quaternion."""
    A = dcm_from_quat(q)
    v = np.asarray(v_body, float)
    v = v / np.linalg.norm(v)
    return np.einsum("nji,j->ni", A, v)          # A^T v


def spin_characteristics(t, q):
    """Rotation angle per sample and mean rotation axis in LVLH (diagnostics)."""
    def mul(p, r):
        pv, ps = p[:, :3], p[:, 3:]
        rv, rs = r[:, :3], r[:, 3:]
        return np.concatenate([ps * rv + rs * pv + np.cross(pv, rv),
                               ps * rs - np.sum(pv * rv, 1, keepdims=True)], 1)
    conj = q.copy()
    conj[:, :3] *= -1
    dq = mul(q[1:], conj[:-1])
    dq *= np.sign(dq[:, 3:4])
    ang = 2 * np.degrees(np.arccos(np.clip(dq[:, 3], -1, 1)))
    rate = ang / np.diff(t)
    axis_ref = dq[:, :3] / np.linalg.norm(dq[:, :3], axis=1, keepdims=True)
    # left-multiplied increment axis -> expressed in LVLH via A^T
    return rate, axis_ref
