import os, json, math
from statistics import median

def med(a):
    return median(a) if a else 0.0

def classify(t, y):
    n = len(t)
    # --- isolated glitches: surroundings agree, point far, and its level
    # does not recur nearby (alternating operating levels do recur) ---
    glitch = [False]*n
    for i in range(n):
        nb = [y[j] for j in (i-2, i-1, i+1, i+2) if 0 <= j < n]
        if len(nb) < 3:
            continue
        nbmed = med(nb)
        recur = sum(1 for j in range(max(0, i-5), min(n, i+6)) if j != i and abs(y[j]-y[i]) <= 0.30)
        if recur == 0 and sum(1 for v in nb if abs(v-nbmed) <= 0.30) >= 3 and abs(y[i]-nbmed) > 0.5:
            glitch[i] = True
    # --- inactive (floor / idle) level: large gap in sorted clean values ---
    clean = [(t[i], y[i]) for i in range(n) if not glitch[i]]
    inactive = [False]*n
    if len(clean) >= 8:
        sy = sorted(v for _, v in clean)
        bg, bi = 0.0, -1
        for j in range(len(sy)-1):
            if sy[j+1]-sy[j] > bg:
                bg, bi = sy[j+1]-sy[j], j
        if bg >= 0.55 and bi+1 >= 4 and len(sy)-bi-1 >= 4:
            thr = (sy[bi]+sy[bi+1])/2.0
            for i in range(n):
                if not glitch[i] and y[i] < thr:
                    inactive[i] = True
        else:
            # interleaved two levels: 2-means + rapid alternation
            a, b = min(sy), max(sy)
            for _ in range(30):
                g1 = [v for v in sy if abs(v-a) <= abs(v-b)]
                g2 = [v for v in sy if abs(v-a) > abs(v-b)]
                if not g1 or not g2:
                    break
                na, nb = med(g1), med(g2)
                if abs(na-a) < 1e-9 and abs(nb-b) < 1e-9:
                    break
                a, b = na, nb
            if b-a >= 0.45 and len(g1) >= 8 and len(g2) >= 8:
                lo, hi = min(a, b), max(a, b)
                lab = [0 if abs(v-lo) <= abs(v-hi) else 1 for _, v in clean]
                sw = sum(1 for j in range(1, len(lab)) if lab[j] != lab[j-1])
                t0, t1 = clean[0][0], clean[-1][0]
                span = t1-t0 or 1.0
                early = [lab[j] for j, (tt, _) in enumerate(clean) if tt < t0+0.4*span]
                late = [lab[j] for j, (tt, _) in enumerate(clean) if tt > t1-0.4*span]
                if sw/max(1, len(lab)-1) >= 0.25 and 0 in early and 1 in early and 0 in late and 1 in late:
                    for i in range(n):
                        if not glitch[i] and abs(y[i]-lo) <= abs(y[i]-hi):
                            inactive[i] = True
    # --- rules A / B on active readings (glitches count, inactive excluded) ---
    act = [i for i in range(n) if not inactive[i]]
    if len(act) < 15:
        return "insufficient_data", None
    if t[act[-1]]-t[act[0]] < 14.0:
        return "insufficient_data", None
    tr = [(t[i], y[i]) for i in act if not glitch[i]]
    if len(tr) < 15 or tr[-1][0]-tr[0][0] < 14.0:
        return "insufficient_data", None
    tt = [p[0] for p in tr]; yy = [p[1] for p in tr]; m = len(tr)
    diffs = sorted(abs(yy[j+1]-yy[j]) for j in range(m-1))
    s = min(0.12, max(0.02, 0.7*med(diffs))) if diffs else 0.05
    dmin = max(0.06, 3.0*s)
    # --- time bins (medians) ---
    span = tt[-1]-tt[0]
    W = min(10.0, max(1.0, span/60.0))
    bins = {}
    for x, v in tr:
        k = int((x-tt[0])/W)
        bins.setdefault(k, []).append(v)
    ks = sorted(bins)
    bt = [tt[0]+(k+0.5)*W for k in ks]
    bm = [med(bins[k]) for k in ks]
    bc = [len(bins[k]) for k in ks]
    B = len(bm)
    if B < 6:
        return "no_change", None

    def onset_from_split(kbin, pre, d, boundary=False):
        # kbin is the actual bin index; tb is its start time
        tb = tt[0]+kbin*W
        if boundary:
            for j in range(1, m):
                if tt[j] >= tb:
                    return (tt[j-1]+tt[j])/2.0
            return tb
        j0 = 0
        while j0 < m and tt[j0] < tb-3*W:
            j0 += 1
        for j in range(max(1, j0), m-1):
            if yy[j] >= pre+0.4*d and yy[j+1] >= pre+0.35*d:
                return (tt[j-1]+tt[j])/2.0
        return tb

    def confirm(onset):
        pre = [(x, v) for x, v in tr if x < onset]
        post = [(x, v) for x, v in tr if x >= onset]
        if len(pre) < 6 or len(post) < 7:
            return False
        if not pre or not post:
            return False
        if pre[-1][0]-pre[0][0] < 10.0:
            return False
        if post[-1][0]-post[0][0] < 14.0:
            return False
        return True

    # --- spike: elevated run of bins, baseline before and after alike ---
    gmed = med(bm)
    thr_e = max(0.08, 3.0*s)
    spike = None
    j = 0
    while j < B:
        if bm[j] >= gmed+thr_e:
            k = j
            while k < B and bm[k] >= gmed+thr_e and ks[k] == ks[j]+(k-j):
                k += 1
            if k-j >= 2:
                run_n = sum(bc[j:k])
                run_span = (ks[k-1]+1-ks[j])*W
                pre_b = bm[:j]; post_b = bm[k:]
                if run_n >= 4 and run_span >= 2.0 and len(pre_b) >= 2 and len(post_b) >= 2:
                    pm, qm = med(pre_b), med(post_b)
                    elev = med(bm[j:k])-min(pm, qm)
                    if elev >= thr_e and abs(pm-qm) <= max(0.06, 0.45*elev):
                        onset = onset_from_split(ks[j], min(pm, qm), elev)
                        if confirm(onset):
                            spike = ("spike_recovery", onset)
            j = k
        else:
            j += 1
    if spike:
        return spike
    # --- step (two constants) and hinge (flat then linear) over bins ---
    cost0 = sum(abs(v-gmed) for v in bm)
    best_step = None
    for k in range(3, B-2):
        pm, qm = med(bm[:k]), med(bm[k:])
        d = qm-pm
        if d < dmin:
            continue
        c = sum(abs(v-pm) for v in bm[:k]) + sum(abs(v-qm) for v in bm[k:])
        if best_step is None or c < best_step[0]:
            best_step = (c, k, pm, qm, d)
    # --- hinge: flat then linear, proper two-piece search over onsets ---
    best_hinge = None
    for k in range(2, B-2):
        pm = med(bm[:k])
        xs, ys = bt[k:], bm[k:]
        if len(xs) < 3:
            continue
        xm, ym = med(xs), med(ys)
        den = sum((x-xm)**2 for x in xs)
        slope = sum((x-xm)*(v-ym) for x, v in zip(xs, ys))/den if den else 0.0
        if slope <= 0:
            continue
        c = sum(abs(v-pm) for v in bm[:k])
        for x, v in zip(xs, ys):
            c += abs(v-(ym+slope*(x-xm)))
        rise = (ym+slope*(bt[-1]-xm))-pm
        onset_x = xm-(ym-pm)/slope if ym > pm else bt[k]
        if best_hinge is None or c < best_hinge[0]:
            best_hinge = (c, k, pm, slope, rise, onset_x)
    if best_hinge and best_hinge[0] < 0.9*(best_step[0] if best_step else cost0) \
            and best_hinge[4] >= max(0.15, 4.0*s):
        pm = best_hinge[2]
        peak = med(bm[-3:])
        onset = None
        if peak-pm >= 0.15:
            sm = [med(bm[max(0, i-1):i+2]) for i in range(B)]
            thr = pm+0.10*(peak-pm)
            for i in range(2, B):
                if sm[i] >= thr:
                    ox = bt[i]
                    for j in range(1, m):
                        if tt[j] >= ox:
                            onset = (tt[j-1]+tt[j])/2.0
                            break
                    break
        if onset is None:
            ox = min(max(best_hinge[5], tt[0]), tt[-1])
            onset = tt[0]
            for j in range(1, m):
                if tt[j] >= ox:
                    onset = (tt[j-1]+tt[j])/2.0
                    break
        if confirm(onset):
            return "sustained_rise", onset
    if best_step:
        c, k, pm, qm, d = best_step
        # end flat? last 3 bins vs previous 3 bins of post segment
        post = bm[k:]
        if len(post) >= 6:
            end_up = med(post[-3:])-med(post[-6:-3])
        else:
            end_up = 0.0
        onset = onset_from_split(ks[k], pm, d)
        if confirm(onset):
            if end_up >= max(0.08, 2.5*s) and qm-pm >= dmin:
                return "sustained_rise", onset
            return "step_stable", onset
    # --- rule C: tail-only departure, 2-5 elevated readings, <7 days ---
    base = med(yy[:-5]) if m > 5 else gmed
    # final run of elevated (glitch-free trace) points touching the end
    run = 0
    for v in reversed(yy):
        if v >= base+thr_e:
            run += 1
        else:
            break
    if 2 <= run <= 5:
        first_tail = m-run
        # earlier high regime? any earlier window median near tail median
        tail_med = med(yy[first_tail:])
        earlier = yy[:first_tail]
        high_earlier = False
        if len(earlier) >= 5:
            for a in range(0, len(earlier)-4, 3):
                if med(earlier[a:a+5]) >= tail_med-0.15:
                    high_earlier = True
        if not high_earlier:
            # times from full active set (incl. glitches) around the tail
            at = [t[i] for i in act]; ay = [y[i] for i in act]
            # first elevated tail point in active order: last run of elevated
            # non-glitch points; approximate with trace times
            t_first = tt[first_tail]
            t_prev = tt[first_tail-1] if first_tail > 0 else tt[0]
            mid = (t_prev+t_first)/2.0
            if at[-1]-mid < 7.0:
                return "insufficient_data", None
    return "no_change", None

def main():
    ind = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    outd = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    os.makedirs(outd, exist_ok=True)
    for name in sorted(os.listdir(ind)):
        if not name.endswith(".in"):
            continue
        with open(os.path.join(ind, name), encoding="utf-8") as f:
            data = json.loads(f.read())
        t = [float(v) for v in data["timestamps"]]
        y = [math.log10(float(v)) for v in data["values"]]
        label, onset = classify(t, y)
        if onset is not None:
            onset = min(max(onset, t[0]), t[-1])
        out = {"label": label, "onset_time": onset}
        op = os.path.join(outd, name[:-3]+".out")
        with open(op, "w", encoding="utf-8") as f:
            f.write(json.dumps(out)+"\n")
        os.chmod(op, 0o644)

if __name__ == "__main__":
    main()
