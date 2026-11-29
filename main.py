# vibration trend classification and onset estimation — stdlib only
import json, math, os, statistics as s
M = s.median
def P(a, p):
    q = sorted(a)
    return q[min(len(q) - 1, int(p * len(q)))]
def W(ct, cy, lv):
    n = len(ct)
    for i in range(n):
        if i < 6 or ct[i] < ct[0] + 10:
            continue
        if M(cy[max(0, i - 2):i + 3]) > lv:
            la = [cy[j] for j in range(n) if ct[i] + 5 < ct[j] <= ct[i] + 20]
            if len(la) >= 3 and M(la) <= lv:
                continue
            return (ct[i - 1] + ct[i]) / 2
def S(ct, cy):
    if len(ct) > 600:
        d = math.ceil(len(ct) / 600)
        ct = ct[::d]
        cy = cy[::d]
    n = len(ct)
    b = None
    k0 = None
    st = max(1, n // 300)
    cd = list(range(6, n - 6, st))
    if n - 7 not in cd:
        cd.append(n - 7)
    for k in cd:
        if ct[k] - ct[0] < 10 or ct[-1] - ct[k] < 14:
            continue
        sc = abs(M(cy[k:]) - M(cy[:k])) * math.sqrt(k * (n - k) / n)
        if b is None or sc > b:
            b = sc
            k0 = k
    if k0 is None:
        return None
    return (ct[k0 - 1] + ct[k0]) / 2
def K(ct, cy, ba, pk):
    th = ba + 0.5 * (pk - ba)
    j = max(range(len(cy)), key=lambda i: cy[i])
    lo = j
    mi = 0
    while lo > 0:
        if cy[lo - 1] > th:
            lo -= 1
            mi = 0
        elif mi == 0:
            mi = 1
            lo -= 1
        else:
            break
    if lo < 6 or ct[lo] < ct[0] + 10:
        return None
    return (ct[lo - 1] + ct[lo]) / 2
def C(t, v):
    y = [math.log10(x) for x in v]
    n = len(t)
    o = sorted(range(n), key=lambda i: y[i])
    ys = [y[i] for i in o]
    g = 0.0
    th = None
    for j in range(n - 1):
        d = ys[j + 1] - ys[j]
        if ys[j] < math.log10(0.5) and d > g:
            g = d
            th = (ys[j] + ys[j + 1]) / 2
    if g >= 0.15:
        ac = [i for i in range(n) if y[i] > th]
    elif min(v) < 0.12 and M(v) > 0.3:
        ac = [i for i in range(n) if v[i] > 0.15]
    else:
        ac = list(range(n))
    ta = [t[i] for i in ac]
    ya = [y[i] for i in ac]
    m = len(ac)
    if m < 15 or ta[-1] - ta[0] < 14:
        return "insufficient_data", None
    kp = [True] * m
    for i in range(1, m - 1):
        if abs(ya[i] - ya[i - 1]) > 0.30 and abs(ya[i] - ya[i + 1]) > 0.30 and abs(ya[i - 1] - ya[i + 1]) < 0.15:
            kp[i] = False
    ct = [ta[i] for i in range(m) if kp[i]]
    cy = [ya[i] for i in range(m) if kp[i]]
    if len(ct) < 15:
        ct, cy = ta, ya
    t0, t1 = ct[0], ct[-1]
    sp = t1 - t0
    q = sp * 0.25
    ba = P([cy[i] for i in range(len(ct)) if ct[i] <= t0 + q], 0.40)
    en = P([cy[i] for i in range(len(ct)) if ct[i] >= t1 - q], 0.60)
    w = 7 if len(cy) >= 7 else len(cy)
    pk = None
    pt = None
    for i in range(len(cy) - w + 1):
        mm = M(cy[i:i + w])
        if pk is None or mm > pk:
            pk = mm
            pt = M(ct[i:i + w])
    PD = pk - ba
    D = en - ba
    def tc():
        for k in range(2, 6):
            if len(cy) <= k + 5:
                continue
            tm = M(cy[-k:])
            pr = cy[:-k]
            pm = M(pr[-8:]) if len(pr) >= 8 else M(pr)
            if tm - pm >= 0.08:
                om = (ct[-k - 1] + ct[-k]) / 2
                if t1 - om < 7 and cy[-1] - pm >= 0.05 and tm > pk - 0.05:
                    return True
        return False
    def cf(on):
        if on is None:
            return "reject"
        ix = [i for i in range(len(ct)) if ct[i] >= on]
        if not ix:
            return "reject"
        cn = len(ct) - ix[0]
        spn = t1 - ct[ix[0]]
        if cn < 7 or spn < 14:
            if tc():
                return "insufficient"
            if cn < 6:
                return "insufficient"
        return True
    os_ = S(ct, cy)
    def rm():
        if os_ is None:
            return 0.0, D
        a = os_
        ps = t1 - a
        if ps <= 0:
            return 0.0, D
        s_ = M([cy[i] for i in range(len(ct)) if a <= ct[i] <= a + 0.15 * ps]) if any(a <= x <= a + 0.15 * ps for x in ct) else en
        e_ = M([cy[i] for i in range(len(ct)) if ct[i] >= t1 - 0.15 * ps])
        return e_ - s_, D
    bm = []
    for b in range(10):
        lo = t0 + sp * b / 10
        hi = t0 + sp * (b + 1) / 10
        vv = [cy[i] for i in range(len(ct)) if (lo <= ct[i] < hi or (b == 9 and ct[i] == hi))]
        if vv:
            bm.append(M(vv))
    J = max(bm[k + 1] - bm[k] for k in range(len(bm) - 1))
    jr = J / max(D, 0.05)
    if PD < 0.06:
        if tc():
            return "insufficient_data", None
        return "no_change", None
    ae = pt is not None and pt > t1 - 0.18 * sp
    if ae:
        rd, _ = rm()
        if rd >= 0.12 and rd >= 0.25 * D and jr <= 0.65:
            lb = "sustained_rise"
            on = W(ct, cy, ba + max(0.04, 0.15 * D))
        else:
            lb = "step_stable"
            on = W(ct, cy, ba + max(0.04, 0.35 * D))
    else:
        if D < 0.55 * PD:
            lb = "spike_recovery"
            on = K(ct, cy, ba, pk)
        else:
            rd, _ = rm()
            if rd >= 0.12 and rd >= 0.25 * D and jr <= 0.65:
                lb = "sustained_rise"
                on = W(ct, cy, ba + max(0.04, 0.15 * D))
            else:
                lb = "step_stable"
                on = W(ct, cy, ba + max(0.04, 0.35 * D))
    if on is None:
        on = os_
    c = cf(on)
    if c == "insufficient":
        return "insufficient_data", None
    if c == "reject":
        if lb in ("sustained_rise", "step_stable") and os_ is not None and cf(os_) is True:
            return lb, os_
        return "no_change", None
    return lb, on
if __name__ == "__main__":
    G = os.environ.get
    ip = G("MAKEFUN_INPUT_DIR", "/input")
    od = G("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(od, exist_ok=True)
    fs = [os.sys.argv[1]] if len(os.sys.argv) > 1 and os.sys.argv[1].endswith(".in") else sorted(os.path.join(ip, f) for f in os.listdir(ip) if f.endswith(".in"))
    for p in fs:
        with open(p) as f:
            d = json.load(f)
        lb, on = C(d["timestamps"], d["values"])
        with open(os.path.join(od, os.path.basename(p)[:-3] + ".out"), "w") as f:
            f.write(json.dumps({"label": lb, "onset_time": on}))
