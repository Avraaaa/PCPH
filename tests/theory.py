# /// script
# requires-python = ">=3.10"
# ///
"""Brute force for docs/math.md, on small random graphs, K = 1 to 6; its section 11 says what is checked and what is not.
usage: uv run tests/theory.py CASES SEED [MUTANT]. A mutant breaks one hypothesis on purpose and must be caught:
acyclic guard connected witness row cover rank install stale part hole missing flags apex project summary passed renumber"""
import itertools, math, random, re, sys, struct
from fractions import Fraction

def bits(m):
    while m:
        low = m & -m; yield low.bit_length() - 1; m ^= low

def order_edges(rng, n):
    e = list(itertools.combinations(range(n), 2)); mode = rng.random()
    if mode < 0.35:                                   # points on a small grid, many ties
        d = rng.randint(1, 4); g = rng.choice([3, 5, 1000])
        p = [[rng.randint(0, g) for _ in range(d)] for _ in range(n)]
        return sorted(e, key=lambda q: (sum((a - b) ** 2 for a, b in zip(p[q[0]], p[q[1]])), q[1], q[0]))
    rng.shuffle(e)
    if mode < 0.8:                                    # opposite pairs last: spheres of every dimension are born and filled
        perm = list(range(n)); rng.shuffle(perm); opp = {frozenset(perm[i:i + 2]) for i in range(0, n - 1, 2)}
        e.sort(key=lambda q: (frozenset(q) in opp) + 0.4 * rng.random() * (rng.random() < 0.3) * 4)
    return e

class State:
    """the exhaustive reduction; simplices and sets are bit masks"""
    def __init__(self, n, K):
        self.n, self.K = n, K; self.adj = [0] * n; self.R = [dict() for _ in range(K + 2)]
        self.live = {}; self.key = 0; self.comp = list(range(n)); self.bars = []
    def copy(self):
        q = State(self.n, self.K); q.adj = self.adj[:]; q.R = [dict(r) for r in self.R]; q.live = dict(self.live)
        q.key = self.key; q.comp = self.comp[:]; q.bars = self.bars[:]; return q
    def bar(self, s, k):
        b = 0; r = self.R[k - 1]
        for a in bits(s): b ^= r.get(s & ~(1 << a), 0)
        return b
    def put(self, s, k, rank):
        """s is a k-simplex, k >= 1; returns the key it kills, or None"""
        if k == 1:
            u, v = bits(s)
            if self.comp[u] != self.comp[v]:
                a, b = self.comp[u], self.comp[v]; self.comp = [a if c == b else c for c in self.comp]
                self.bars.append((0, 0, rank)); return None
            b = 0
        else: b = self.bar(s, k)
        if not b:
            if k <= self.K: self.R[k][s] = 1 << self.key; self.live[self.key] = (k, rank); self.key += 1
            return None
        j = b.bit_length() - 1; r = self.R[k - 1]
        for z in [z for z, q in r.items() if q >> j & 1]:
            r[z] ^= b
            if not r[z]: del r[z]
        d, at = self.live.pop(j)
        if at != rank: self.bars.append((d, at, rank))
        return j
    def join(self, u, v): self.adj[u] |= 1 << v; self.adj[v] |= 1 << u

def walk(adj, s, k, cand, top):
    """the engine's order: a simplex, then its children by ascending smallest vertex"""
    yield s, k
    if k < top:
        for z in bits(cand): yield from walk(adj, s | 1 << z, k + 1, cand & adj[z] & ((1 << z) - 1), top)

def rank2(rows):
    piv = {}
    for r in rows:
        while r:
            h = r.bit_length()
            if h not in piv: piv[h] = r; break
            r ^= piv[h]
    return piv

def reduced_betti(adj, C, top):
    """reduced homology of the flag complex on C, degrees -1..top, by plain ranks (independent of State)"""
    lev = [[0], [1 << a for a in bits(C)]]
    for _ in range(top + 1):
        lev.append([s | 1 << z for s in lev[-1] for z in bits(C & ~((1 << s.bit_length()) - 1)) if all(adj[a] >> z & 1 for a in bits(s))])
    rk = [0]
    for i in range(1, len(lev)):
        pos = {s: j for j, s in enumerate(lev[i - 1])}
        rk.append(len(rank2([sum(1 << pos[s & ~(1 << a)] for a in bits(s)) for s in lev[i]])))
    return [len(lev[i]) - rk[i] - rk[i + 1] for i in range(len(lev) - 1)]      # [i] is degree i - 1

def components(adj, C):
    out = []
    while C:
        c = C & -C; grow = c
        while grow:
            a = grow.bit_length() - 1; grow ^= 1 << a; new = adj[a] & C & ~c; c |= new; grow |= new
        out.append(c); C &= ~c
    return out

MUTANTS = 'acyclic guard connected witness row cover rank install stale part hole missing flags apex project summary passed renumber single zero early active unwitnessed rows oneend half noresidual strict lower centre'.split()
count = {}
def tick(name, ok=True, info=None):
    c = count.setdefault(name, [0, 0]); c[0] += 1
    if not ok:
        c[1] += 1
        if c[1] == 1: print('FAIL', name, info)

def check_classes(S, u, v, C, rng):
    """H1 at one edge: constant on link components, rank of the matrix = old deaths, any triangle order, the delayed update"""
    phi = lambda a, b: S.R[1].get(1 << a | 1 << b, 0)
    d = {w: phi(u, w) ^ phi(v, w) for w in bits(C)}; comps = components(S.adj, C)
    if BAD != 'future': tick('M33 constant on components', all(len({d[w] for w in bits(c)}) == 1 for c in comps))
    reps = [d[next(bits(c))] for c in comps]; piv = rank2([x ^ reps[0] for x in reps[1:]])
    old = set(S.live); results = []; w = list(bits(C))
    orders = list(itertools.permutations(w)) if len(w) < 4 else [rng.sample(w, len(w)) for _ in range(4)]
    for w in orders:
        T = S.copy(); T.K = 1; T.put(1 << u | 1 << v, 1, 10 ** 6)
        killed = [T.put(1 << u | 1 << v | 1 << a, 2, 10 ** 6) for a in w]
        results.append((T.R[1], {j for j in killed if j in old}))
    if BAD == 'rank': piv = rank2(reps)
    tick('M34 rank and pivots', all({h - 1 for h in piv} == r[1] for r in results), (reps, results[0][1]))
    tick('M35 same state in any order', all(r[0] == results[0][0] for r in results))
    if len(piv) >= 1: tick('   (edges with an old death)')
    if len(piv) >= 2: tick('   (edges with two or more)')
    if len(piv) < len(comps) - 1: tick('   (strictly fewer than components - 1)')
    # M36: the bars of all triangles, from two rows a class and the earlier edges
    live1 = sorted(j for j in old if S.live[j][0] == 1); h = d[next(bits(C))]; F = {}; full = (1 << S.n) - 1
    for c in live1:
        row = lambda a: sum(1 << b for b in range(S.n) if b != a and phi(a, b) >> c & 1)
        F[c] = S.adj[u] & S.adj[v] & (row(u) ^ row(v) ^ (full if h >> c & 1 else 0))
    tick('M36 rows give every bar, and nothing outside C', all(F[c] == sum(1 << w for w in bits(C) if (d[w] ^ h) >> c & 1) for c in live1))
    # M37: decide on the local rows, then one transformation of the full planes
    live1 = sorted(j for j in old if S.live[j][0] == 1); F = {c: 0 for c in live1}; T = {c: 1 << c for c in live1}
    w0 = next(bits(C)); h = d[w0]
    for w in bits(C):
        for c in bits(d[w] ^ h): F[c] |= 1 << w
    dead = []
    for w in bits(C):
        B = [c for c in F if F[c] >> w & 1]
        if not B: continue
        j = max(B)
        for c in B:
            if c != j: F[c] ^= F[j]; T[c] ^= T[j]; h ^= (h >> j & 1) << c
        h &= ~(1 << j); del F[j]; dead.append(j)
    A = {c: {s for s, q in S.R[1].items() if q >> c & 1} for c in live1}; new = {}
    for c in F:
        plane = set()
        for a in bits(T[c]): plane ^= A[a]
        tick('M37 survivors only add killed planes', all(a == c or a in dead for a in bits(T[c])))
        for s in plane: new[s] = new.get(s, 0) | 1 << c
    if h: new[1 << u | 1 << v] = h
    tick('M37 delayed update', new == results[0][0] and set(dead) == results[0][1])

def covers(edges, need):
    return all(any(e & f == e for e in edges) for f in need)

def top_masks(S, s, z, sib, u, v):
    """the masks of M22 to M25 for the K-simplex s + z; sib = completed earlier siblings [(y, active then)]"""
    K = S.K; x = s | 1 << z; P = set()
    for f, q in S.R[K].items():
        for a, b in itertools.combinations(bits(f), 2): P.add(1 << a | 1 << b)
    clear = [1 << a | 1 << b for a, b in itertools.combinations(bits(x), 2) if 1 << a | 1 << b not in P]
    W = any(S.adj[y] >> z & 1 for y, _ in sib); B = any(act and S.adj[y] >> z & 1 for y, act in sib)
    if BAD == 'witness': W = bool(sib)
    if BAD == 'row': B = False
    non_parent = [x & ~(1 << a) for a in bits(s)]
    t4 = W and covers(clear, non_parent + [s])
    t6 = W and not B and covers(clear, non_parent)
    if BAD == 'cover': t6 = W and not B and covers(clear, non_parent[1:])
    on = lambda a, b: (1 << a | 1 << b) in P
    T = [a for a in bits(s) if all(on(b, c) for b, c in itertools.combinations([q for q in bits(s) if q != a], 2))]
    facets = not any(all(on(b, z) for b in bits(s & ~(1 << a))) for a in T); t8 = W and not B and facets
    if BAD is None: tick('M24 formula = all covers', facets == covers(clear, non_parent)); tick('   (M24: the facets refuse)') if not facets else None
    def threat(a):
        U = list(bits(s & ~(1 << a)))
        return all(on(b, z) for b in U) and any(S.adj[y] >> z & 1 and on(y, z) and all(on(b, y) for b in U) for y, _ in sib)
    t9 = W and not B and not any(threat(a) for a in T)
    if BAD is None: tick('M25 accepts what M24 accepts', t9 or not t8); tick('   (M25 accepts, M24 refuses)') if t9 and not t8 else None
    return dict(zip(('M22 full cover', 'M23 obstruction row', 'M25 projected clique'), (t4, t6, t9)))

def reduce_star(S, u, v, C, rank, masks):
    """processes the star of uv in the walk order; checks M22 to M25 on every top simplex when masks is set"""
    K = S.K; root = 1 << u | 1 << v
    def go(s, k, cand):
        sib = []
        for z in bits(cand):
            x = s | 1 << z; sub = cand & S.adj[z] & ((1 << z) - 1)
            if k + 1 == K and masks:
                said = top_masks(S, s, z, sib, u, v); before = dict(S.R[K]); lives = set(S.live)
                exact = bool(sub) and S.bar(x, K) == 0
                if exact:
                    for y in bits(sub):
                        t = x | 1 << y; b = 0
                        for a in bits(t):
                            if a != y: b ^= S.R[K].get(t & ~(1 << a), 0)
                        if b: exact = False
                for t, kt in walk(S.adj, x, K, sub, K + 1): S.put(t, kt, rank)
                same = S.R[K] == before and set(S.live) == lives
                tick('M4 exact identity test', same == exact)
                for name, yes in said.items():
                    if yes: tick(name + ' accepted', same, (K, bin(s), z))
                sib.append((z, x in S.R[K]))
            else:
                S.put(x, k + 1, rank)
                if k + 1 <= K: go(x, k + 1, sub)
    S.put(root, 1, rank); go(root, 1, C)

def run(n, K, edges, rng):
    S = State(n, K)
    for rank, (u, v) in enumerate(edges, 1):
        C = S.adj[u] & S.adj[v]; before = S.copy(); betti = reduced_betti(S.adj, C, K)     # [0] is degree -1
        zero = lambda top: all(b == 0 for b in betti[:top + 2])
        if C: check_classes(S, u, v, C, rng)
        link = [[0]] + [[s for s, k in walk(S.adj, 1 << a, 0, S.adj[a] & C & ((1 << a) - 1), K) ] for a in bits(C)]
        flat = [s for l in link[1:] for s in l]
        pair = lambda k: all(S.R[k].get(1 << u | t, 0) == S.R[k].get(1 << v | t, 0) for t in flat if t.bit_count() == k)
        guards = [k for k in range(2, K + 1) if not pair(k)]
        reduce_star(S, u, v, C, rank, K >= 2 )
        S.join(u, v); root = 1 << u | 1 << v
        # M11, the guarded skip
        need = K - 3 if BAD == 'acyclic' else max(K - 2, 0)                 # for K = 1 the link must be connected
        if C and zero(need) and (not guards or BAD == 'guard'):
            a = next(bits(C)); want = [dict(r) for r in before.R]
            q = before.R[1].get(1 << u | 1 << a, 0) ^ before.R[1].get(1 << v | 1 << a, 0)
            if q: want[1][root] = q
            if K > 1 and not zero(K - 1): tick('   (M11 one degree past the link-only bound)')
            tick(f'M11 guarded skip leaves the state, K = {K}', want[1:K + 1] == S.R[1:K + 1] and set(before.live) == set(S.live), (K, n, edges[:rank]))
        elif C and zero(need) and guards: tick('   (M11: acyclic enough, a guard fails)')
        # M6, M7 and M28, the degree ranges, from the live classes before and after
        born = {S.live[j][0] for j in set(S.live) - set(before.live)}; died = {before.live[j][0] for j in set(before.live) - set(S.live)}
        merged = before.comp != S.comp
        if zero(K - 2): tick('M28 certified: no birth to K, no death below K', not merged and not born and not (died - {K}))
        if zero(K - 2) and K in died: tick('   (M28: a certified edge ends a class of degree K)')
        if zero(K - 1): tick('M6 link zero to K-1: nothing changes to K', not merged and not born and not died)
        if not merged and not born and not died: tick('M6 converse: link zero to K-2', zero(K - 2))
        if not any(b for b in before.live.values()):
            ok = not merged and not S.live
            tick('M7 no live class: exact certificate', ok == zero(K - 3 if BAD == 'connected' else K - 2), (K, n, edges[:rank]))
            if C: tick('M7 new Betti numbers', all(sum(1 for d, _ in S.live.values() if d == q) == betti[q - 1] for q in range(2, K + 1)))
    return S

def dismantle(adj, C, rng):
    """(a, [(w, s)...]): w joins the vertices reached so far, dominated there by s; None if the search stops early"""
    anchors = list(bits(C)); rng.shuffle(anchors)
    for a in anchors:
        S = 1 << a; steps = []; more = True
        while more and S != C:
            more = False
            for w in bits(C & ~S):
                m = adj[w] & S; tops = [s for s in bits(m) if not m & ~adj[s] & ~(1 << s)]
                if tops: steps.append((w, rng.choice(tops))); S |= 1 << w; more = True
        if S == C: return a, steps
    return None

def contract(a, steps, t):
    """c(t) as a set of simplices, with d c + c d = id on the link's augmented chains"""
    if not t: return {1 << a}
    out = set()
    for w, s in reversed(steps):
        if t >> w & 1:
            if t >> s & 1: return out
            out ^= {t | 1 << s}; t = t & ~(1 << w) | 1 << s
    return out

def run_installed(n, K, edges, rng):
    """M16: a star whose link dismantles is written down from the old sets, with no guard and no reduction"""
    S = State(n, K)
    for rank, (u, v) in enumerate(edges, 1):
        C = S.adj[u] & S.adj[v]; root = 1 << u | 1 << v; d = dismantle(S.adj, C, rng) if C else None
        if d and rng.random() < 0.9:
            new = []
            for s, k in walk(S.adj, root, 1, C, K):
                q = 0
                for f in contract(*d, s & ~root): q ^= S.R[k].get(f | 1 << u, 0) ^ S.R[k].get(f | 1 << v, 0)
                if q and BAD != 'install': new.append((k, s, q))
            for k, s, q in new: S.R[k][s] = q
            c = lambda t: contract(*d, t); check_growth(S, u, v, C, d, K)
            for s, k in walk(S.adj, root, 1, C, S.n):         # d c + c d = id on every simplex of the whole link
                t = s & ~root; left = set(); valid = True
                for f in c(t):
                    valid &= f.bit_count() == t.bit_count() + 1 and not f & ~C and all(not f & ~S.adj[a] & ~(1 << a) for a in bits(f))
                    for a in bits(f): left ^= {f & ~(1 << a)}
                for a in bits(t): left ^= c(t & ~(1 << a))
                tick('M18 contraction identity', valid and left == {t})
            zero = all(not S.bar(s, k) for s, k in walk(S.adj, root, 1, C, K + 1) if k > 1)
            tick('M16 every new boundary is zero at once', zero)
            if any(k > 1 for k, _, _ in new): tick('   (some set of degree 2 or more not empty)')
        else:
            for s, k in walk(S.adj, root, 1, C, K + 1): S.put(s, k, rank)
        S.join(u, v)
    return S

def check_growth(S, u, v, C, d, K):
    """M46: the sets written while the link grows back, against the contraction read at once"""
    root = 1 << u | 1 << v; a, steps = d; own = {1 << a}; s_of = dict(steps); order = {w: i for i, (w, _) in enumerate(steps, 1)}; psi = {}
    get = lambda t: S.R[t.bit_count()].get(t | 1 << u, 0) ^ S.R[t.bit_count()].get(t | 1 << v, 0)
    cliques = [s & ~root for s, k in walk(S.adj, root, 1, C, K) if k > 1]
    for w in bits(C): tick('M46 any common neighbour gives the edge its set', get(1 << w) == get(1 << a))
    for b in bits(C):
        if C & ~S.adj[b] != 1 << b: continue
        fold = [(w, b) for w in bits(C & ~(1 << b))]
        for t in cliques:
            want = 0
            for f in contract(b, fold, t): want ^= get(f)
            tick('M46 a cone at once = the contraction', (0 if t >> b & 1 else get(t | 1 << b)) == want)
    for t in sorted(cliques, key=lambda t: (max(order.get(b, 0) for b in bits(t)), t.bit_count())):
        w = max(bits(t), key=lambda b: order.get(b, 0))
        if order.get(w, 0) == 0: psi[t] = 0 if t >> a & 1 else get(t | 1 << a)
        elif t >> s_of[w] & 1: psi[t] = 0
        else: psi[t] = get(t | 1 << s_of[w]) ^ psi[t & ~(1 << w) | 1 << s_of[w]]
        want = 0
        for f in contract(a, steps, t): want ^= get(f)
        tick('M46 growing back = the contraction', psi[t] == want)

def run_parts(n, K, edges, rng):
    """M50 and M51: write the part of a star whose link folds up, or all but one edge of the link, and process the rest"""
    S = State(n, K)
    for rank, (u, v) in enumerate(edges, 1):
        C = S.adj[u] & S.adj[v]; root = 1 << u | 1 << v; adj = S.adj; U = 0; d = None
        if C and rng.random() < 0.9:
            holes = [(x, y) for x in bits(C) for y in bits(C & S.adj[x]) if x < y and not C & S.adj[x] & S.adj[y]]
            if holes and K > 1 and rng.random() < 0.6:
                x, y = rng.choice(holes); cut = list(S.adj); cut[x] &= ~(1 << y); cut[y] &= ~(1 << x); d = dismantle(cut, C, rng)
                if d: adj, U = cut, C; tick('   (M51: a link folds up without one edge)')
            if not d:
                a = rng.choice(list(bits(C))); U = 1 << a; steps = []; more = True
                while more:
                    more = False
                    for w in bits(C & ~U):
                        m = S.adj[w] & U; tops = [s for s in bits(m) if not m & ~S.adj[s] & ~(1 << s)]
                        if tops and rng.random() < 0.9: steps.append((w, rng.choice(tops))); U |= 1 << w; more = True
                d = a, steps
                if U != C: tick('   (M50: a link folds up in part)')
        new = []; done = set()
        if d:
            for s, k in walk(adj, root, 1, U, K + 1):
                q = 0; done.add(s)
                for f in contract(*d, s & ~root) if k <= K else (): q ^= S.R[k].get(f | 1 << u, 0) ^ S.R[k].get(f | 1 << v, 0)
                if q: new.append((k, s, q))
        for k, s, q in new: S.R[k][s] = q
        rest = [(s, k) for s, k in walk(S.adj, root, 1, C, K + 1) if s not in done]
        if BAD == 'hole' and adj is not S.adj: rest = []
        if BAD == 'part' and done: rest = [(s, k) for s, k in rest if k != 2]
        for s, k in sorted(rest, key=lambda q: q[1]): S.put(s, k, rank)
        S.join(u, v)
    return S

def oracle(n, K, edges):
    """plain column reduction, for the bars"""
    adj = [0] * n; seq = [1 << a for a in range(n)]; at = [0] * n; pos = {s: i for i, s in enumerate(seq)}
    for r, (u, v) in enumerate(edges, 1):
        for s, _ in walk(adj, 1 << u | 1 << v, 1, adj[u] & adj[v], K + 1): pos[s] = len(seq); seq.append(s); at.append(r)
        adj[u] |= 1 << v; adj[v] |= 1 << u
    low = {}; bars = []; paired = set()
    for i, s in enumerate(seq):
        c = 0
        if s.bit_count() > 1:
            for a in bits(s): c ^= 1 << pos[s & ~(1 << a)]
        while c and c.bit_length() in low: c ^= low[c.bit_length()]
        if c:
            j = c.bit_length() - 1; low[j + 1] = c; paired |= {i, j}
            if at[j] != at[i]: bars.append((seq[j].bit_count() - 1, at[j], at[i]))
    inf = [(s.bit_count() - 1, at[i]) for i, s in enumerate(seq) if i not in paired and 2 <= s.bit_count() <= K + 1]
    return sorted(bars), sorted(inf)

def check_lazy(rng):
    """M52: the mask's tests tried one after another, on random planes, against all of them at once and against T read off its definition; deaths only,
    no listings"""
    K, m = rng.randint(2, 6), rng.randint(1, 8); p = rng.choice([0.5, 0.8, 0.95])
    old = {e for e in itertools.combinations(range(K), 2) if rng.random() < p}; now = {e for e in old if rng.random() < 0.9}
    def exact(P): return {a for a in range(K) if all(e in P for e in itertools.combinations([b for b in range(K) if b != a], 2))}
    T = set(range(K))
    for e in itertools.combinations(range(K), 2):
        if e not in old: T &= set(e[:1] if BAD == 'flags' and K > 2 else e)
    tick('M52(b) the vertices on every missing edge', T == exact(old), (K, old)); tick('M52(b) they stay enough after deaths', exact(now) <= T, (K, old, now))
    N, W, B = ({z for z in range(m) if rng.random() < q} for q in (0.9, 0.8, 0.2)); R = [{z for z in range(m) if rng.random() < p} for _ in range(K)]
    miss = {z: sum(z not in R[b] for b in range(K)) for z in range(m)}
    refused = {z for z in range(m) if z in B or any(all(z in R[b] for b in range(K) if b != a) for a in T)}
    pair = K >= 3 and (0, 1) not in now
    full = (N & W) - ({z for z in refused if z in R[K - 1]} if pair else refused)
    def lazy():
        A = (N & W) - B; sure = {z for z in N & W if z not in R[K - 1]} if pair else set()
        def on(): left = N - sure; return bool(left) and min(left) in A
        if on(): sure |= {z for z in A if miss[z] >= (1 if BAD == 'missing' else 2)}
        if on() and len(T) < K: sure |= A - refused
        return sure
    def prefix(S): left = N - S; return {z for z in S & N if not left or z < min(left)}
    S = lazy(); tick('M52(a), (c) the lazy run = the full run', S <= full and prefix(S) == prefix(full), (K, m, N, W, B, R, T, S, full))

def check_apex(rng):
    """M55: the search for an apex on random graphs; every step drops the candidate it tried"""
    m = rng.randint(1, 9); p = rng.choice([0.5, 0.8, 0.95]); N = [{w} for w in range(m)]
    for a, b in itertools.combinations(range(m), 2):
        if rng.random() < p: N[a].add(b); N[b].add(a)
    true = {a for a in range(m) if len(N[a]) == m}; A = set(range(m)); steps = 0; found = None
    while A and found is None:
        a = min(A); left = [x for x in range(m) if x not in N[a]]; steps += 1
        if not left: found = a
        elif BAD == 'apex': A -= N[left[0]] | {a}
        else: A &= N[left[0]] - {left[0]}                # x misses a, so it is no apex either
    tick('M55 the apexes are the intersection', true == set(range(m)).intersection(*N), (m, N)); tick('M55 the search finds one iff there is one', (found in true) if true else found is None, (m, N, found, true)); tick('M55 steps <= vertices', steps <= m)

def check_rounding(rng):
    """M40 to M42, in doubles; the fused sum is rounded once from exact fractions"""
    fused = lambda q, a: float(Fraction(q) + Fraction(a) ** 2); plain = lambda q, a: q + a * a
    def value():
        return rng.choice([0.0, 1.0, 1 + 2.0 ** -27, 5 * 2.0 ** -29, 2.0 ** -540, 3.0, rng.random(), rng.random() * 2.0 ** rng.randint(-30, 30)])
    x, y = ([value() * rng.choice([1, -1]) for _ in range(rng.randint(1, 6))] for _ in range(2)); results = []
    for add in (fused, plain):
        q = p = 0.0; prefix = [0.0]
        for a, b in zip(x, y): q = add(q, a - b); p = add(p, b - a); prefix.append(q)
        tick('M40 the sign of the difference', q == p); tick('M42 prefixes never fall', prefix == sorted(prefix)); results.append(q)
        h = rng.choice([math.sqrt(q), math.nextafter(math.sqrt(q), 0), rng.random() * 3]); top = h * h      # the largest square whose root is at most h
        while math.sqrt(math.nextafter(top, math.inf)) <= h: top = math.nextafter(top, math.inf)
        while math.sqrt(top) > h: top = math.nextafter(top, 0)
        tick('M42 stopping at the largest square', any(p > top for p in prefix) == (math.sqrt(q) > h))
        if math.sqrt(q) <= h and q > h * h: tick('   (M42: the square of the length would lose the pair)')
    if results[0] != results[1]: tick('   (M40: fused and plain sums differ)')
    if plain(sum(a * a for a in (b - c for b, c in zip(x[1:], y[1:]))), x[0] - y[0]) != results[1]: tick('   (M40: another order of the axes differs)')
    bucket = lambda l, s: int(l * s) if l * s < 2048 else 2047
    scale = lambda l: 2048 / l if l > 0 and 2048 / l < math.inf else 0.0
    limit = rng.choice([1.0, 3.0, rng.random() * 100, 2.0 ** 40, 2.0 ** -1070]); s = scale(limit); old = scale(limit * rng.choice([1, 2, 7, 300, math.inf]))
    f = rng.randrange(2048); last = rng.randint(f + 1, 2048); l = rng.random() * limit * 1.1; top = limit * 1.1
    inside = f <= bucket(l, s) < last; byte = bucket(l, s) >> 3
    if inside: tick('M41 the byte keeps the slab', f >> 3 <= byte <= last - 1 >> 3)
    elif f >> 3 <= byte <= last - 1 >> 3: tick('   (M41: kept, then refused by the exact test)')
    a, b = sorted((l, rng.random() * top)); m = a + (b - a) * rng.random()
    if a <= m <= b: tick('M41 a byte at an older scale', bucket(a, old) >> 3 <= bucket(m, old) >> 3 <= bucket(b, old) >> 3)

def check_single(rng):
    """M63: float32 lengths, finite and at least 0, of any bits and near each other, widened when they are read"""
    single = lambda q: struct.unpack('<f', struct.pack('<f', q))[0]
    for _ in range(2):
        near = struct.unpack('<I', struct.pack('<f', rng.random() * 10))[0]
        a = rng.choice([rng.randrange(0x7f800000), rng.randrange(0x00900000), near])
        b = min(max(a + rng.randint(-2, 2), 0), 0x7f7fffff)
        x, y = (struct.unpack('<f', struct.pack('<I', q))[0] for q in (a, b))
        tick('M63 a float is a double and comes back', struct.pack('<f', x) == struct.pack('<I', a))
        tick('M63 the order is kept', (x < y, x == y) == (a < b, a == b))
        long = x + rng.choice([2.0 ** -30, rng.random()])
        held = single(long) if BAD == 'single' else long
        tick('M63 a weighted length is kept', held == long)
        if single(long) != long: tick('   (M63: a weighted length that is no float)')

def check_packed(rng):
    """M64: an edge of float32 length in one word of 8 bytes"""
    def edge():
        length = rng.choice([0.0, -0.0, 1.0, 1 + 2.0 ** -23, struct.unpack('<f', struct.pack('<I', rng.randrange(0x7f800000)))[0]])
        top = rng.choice([4, 300, 1 << 16])
        u, v = sorted(rng.sample(range(top - 4, top), 2))
        return length, u, v
    def pack(length, u, v):
        bits32 = struct.unpack('<I', struct.pack('<f', length if BAD == 'zero' else length + 0.0))[0]
        return bits32 << 32 | v << 16 | u
    for _ in range(4):
        a, b = edge(), edge()
        if rng.random() < 0.4: b = (a[0] if a[0] else -a[0], b[1], b[2])
        order = lambda e: (e[0], e[2] * (e[2] - 1) // 2 + e[1])
        tick('M64 the words order as the edges', (pack(*a) < pack(*b)) == (order(a) < order(b)), (a, b))
        word = pack(*a)
        tick('M64 and give them back', word < 1 << 64 and (struct.unpack('<f', struct.pack('<I', word >> 32))[0], word & 0xffff, word >> 16 & 0xffff) == a)

class Inverse:
    """the engine's lazy inverse lists (InverseSets): entries stay behind until a list marked stale is cleaned"""
    def __init__(self, holds, key): self.lists = {}; self.holds = holds; self.key = key
    def add(self, b, x): l = self.lists.setdefault(b, [[], 0, False]); l[0].append(x); l[1] += 1; self.compact(b)
    def compact(self, b):
        if len(self.lists[b][0]) > 2 * self.lists[b][1] + 8: self.get(b)
    def drop(self, b):
        l = self.lists[b]; l[1] -= 1; l[2] |= BAD != 'stale'
        if not l[1]: del self.lists[b]
        else: self.compact(b)
    def get(self, b):
        if b not in self.lists: return []
        l = self.lists[b]
        if l[2]:
            kept = [x for x in l[0] if self.holds(x, b)]; l[0] = sorted(set(kept), key=self.key); l[2] = False
            if len(kept) > len(l[0]): tick('   (M44: a cleaning that removed repeats)')
        return list(l[0])

def check_order():
    """M44 by hand: a clean list keeps its order of arrival; a slot freed and reused for the same birth is listed once"""
    owner = [9, 3]; store = [{0}, {0}]; l = Inverse(lambda s, b: b in store[s], lambda s: owner[s]); l.add(0, 0); l.add(0, 1)
    tick('M44 by hand', [owner[s] for s in l.get(0)] == [9, 3])
    store[1] = set(); l.drop(0); owner[1] = 5; store[1] = {0}; l.add(0, 1)
    tick('M44 by hand', [owner[s] for s in l.get(0)] == [5, 9])

def check_slots(rng):
    """M44: the lists holding keys, as now, and holding slots that are reused at once: the same keys in the same order"""
    sets = {}; slot_of = {}; owner = []; store = []; free = []; names = rng.sample(range(99), 40)
    keyed = Inverse(lambda t, b: b in sets.get(t, ()), lambda t: t); slots = Inverse(lambda s, b: b in store[s], lambda s: owner[s])
    for _ in range(40):
        if rng.random() < 0.5 or not sets:
            t = names.pop(); sets[t] = set(rng.sample(range(4), rng.randint(1, 3))); s = free.pop() if free else len(owner)
            if s == len(owner): owner.append(t); store.append(sets[t])
            owner[s] = t; store[s] = sets[t]; slot_of[t] = s
            for b in sorted(sets[t]): keyed.add(b, t); slots.add(b, s)
        else:
            t = rng.choice(sorted(sets)); b = rng.randrange(4); s = slot_of[t]
            if b in sets[t]:
                sets[t].remove(b)
                if not sets[t]: del sets[t], slot_of[t]; free.append(s)
                keyed.drop(b); slots.drop(b)
            else: sets[t].add(b); keyed.add(b, t); slots.add(b, s)
        if rng.random() < 0.5:
            b = rng.randrange(4); got = [owner[s] for s in slots.get(b)]
            tick('M44 slots: the holders, each once', sorted(got) == sorted(t for t in sets if b in sets[t]))
            tick('M44 slots: the order of the lists of keys', got == keyed.get(b) or BAD == 'stale')
            if got != sorted(got): tick('   (M44: a clean list, not in key order)')

def check_search(n, edges):
    """M59 to M61: H1 on a plane a class, one violated relation at a time, against the exhaustive reduction after every edge"""
    adj = [0] * n; comp = list(range(n)); R = {}; bars = []; live = set()             # the reference: sets of births as masks
    A = {}; rows = {}; ended = []                                                     # the planes and their summaries of rows
    def mark(p, u, v): A[p][u] |= 1 << v; A[p][v] |= 1 << u; rows[p] |= 1 << u | 1 << v
    for rank, (u, v) in enumerate(edges, 1):
        C = adj[u] & adj[v]; d = lambda w: R.get((min(u, w), max(u, w)), 0) ^ R.get((min(v, w), max(v, w)), 0)
        one = next(iter(live)) if len(live) == 1 and C else None; flags = {bool(d(w)) for w in bits(C)}; before = len(bars)
        if comp[u] != comp[v]: comp = [comp[u] if c == comp[v] else c for c in comp]
        elif not C: A[rank] = [0] * n; rows[rank] = 0; mark(rank, u, v); R[u, v] = 1 << rank; live.add(rank)
        else:
            R[u, v] = 1 << rank; live.add(rank)
            for w in bits(C):
                b = R.get((u, v), 0) ^ d(w)
                if b:
                    j = b.bit_length() - 1; R = {z: q ^ b if q >> j & 1 else q for z, q in R.items()}; R = {z: q for z, q in R.items() if q}
                    live.remove(j); bars += [(j, rank)] * (j != rank)
            if one is not None:
                tick('M59 one class: it ends exactly when both flags are met', (one not in live) == (len(flags) == 2), (n, edges[:rank]))
                tick('M59 one class: the set of the edge', len(flags) == 2 or R.get((u, v), 0) == (1 << one if True in flags else 0))
            used = sorted(p for p in A if rows[p] >> u & 1 or rows[p] >> v & 1)
            if len(used) < len(A): tick('   (M61: a class with no edge at u or v)')
            side = lambda w: sum(((A[p][u] ^ A[p][v]) >> w & 1) << q for q, p in enumerate(used))
            held = side(next(bits(C))); q = 0; found = 0
            while q < len(used):
                w = next((w for w in bits(C) if (side(w) ^ held) >> q & 1), None)
                if w is None: q += 1; continue
                b = side(w) ^ held; j = b.bit_length() - 1; gone = used[j]; found += 1
                for k in bits(b ^ 1 << j):
                    if BAD != 'project': A[used[k]] = [x ^ y for x, y in zip(A[used[k]], A[gone])]
                    if BAD != 'summary': rows[used[k]] |= rows[gone]
                if held >> j & 1: held ^= b
                held = held & (1 << j) - 1 | held >> j + 1 << j; del used[j], A[gone], rows[gone]; ended.append((gone, rank))
                if BAD == 'passed': q += 1
            if found > 1: tick('   (M60: two classes or more end at one edge)')
            for k in bits(held): mark(used[k], u, v)
        adj[u] |= 1 << v; adj[v] |= 1 << u; got = {}
        for p in A:
            for a in range(n):
                for b in bits(A[p][a] >> a << a): got[a, b] = got.get((a, b), 0) | 1 << p
        same = got == R and sorted(ended) == sorted(bars) and set(A) == live
        tick('M60, M61 the search leaves the sets of the full run after every edge', same, (n, edges[:rank]))
        for p in live: tick('M62 the edge of a live class holds that class only', R.get(edges[p - 1]) == 1 << p)
        if not same: return

def check_renumber(n, edges, rng):
    """M62: the reduction on sets, its numbers given anew between edges, the live classes first in their order; owner is each edge's own number"""
    adj = [0] * n; comp = list(range(n)); R = {}; birth = {}; owner = {}; new = 0; bars = []; plain = H1Plain(n)
    for rank, (u, v) in enumerate(edges, 1):
        if rng.random() < 0.3 and birth:
            name = {p: q for q, p in enumerate(sorted(birth))}; rest = [z for z in R if owner[z] not in birth]; rng.shuffle(rest)
            owner = {z: name[owner[z]] for z in R if owner[z] in birth} | {z: len(name) + i for i, z in enumerate(rest)}
            R = {z: sum(1 << name[p] for p in bits(q)) for z, q in R.items()}; birth = {name[p]: t for p, t in birth.items()}
            new = 0 if BAD == 'renumber' else len(R)
            if rest: tick('   (M62: an edge that holds a class and started none alive)')
            tick('M62 renumbered: no set above its owner, no number twice, none reaching the edges taken', new < rank and sorted(owner.values()) == list(range(len(R))) and all(q.bit_length() - 1 <= owner[z] for z, q in R.items()))
        C = adj[u] & adj[v]; side = lambda a, b: R.get((min(a, b), max(a, b)), 0)
        if comp[u] != comp[v]: comp = [comp[u] if c == comp[v] else c for c in comp]
        else:
            x = new; new += 1; R[u, v] = 1 << x; birth[x] = rank; owner[u, v] = x
            for w in bits(C):
                b = side(u, v) ^ side(u, w) ^ side(v, w)
                if b:
                    j = b.bit_length() - 1; R = {z: q ^ b if q >> j & 1 else q for z, q in R.items()}; R = {z: q for z, q in R.items() if q}
                    if j not in birth: tick('M62 renumbered sets give the bars of the plain run', False, (n, edges)); return
                    t = birth.pop(j); bars += [(t, rank)] * (t != rank)
        adj[u] |= 1 << v; adj[v] |= 1 << u; plain.edge(u, v, rank)
    tick('M62 renumbered sets give the bars of the plain run', (sorted(bars), sorted(birth.values())) == (sorted(plain.bars), sorted(plain.live)), (n, edges))

class H1Plain:
    """the same reduction with every birth called by its rank"""
    def __init__(self, n): self.adj = [0] * n; self.comp = list(range(n)); self.R = {}; self.bars = []; self.live = set()
    def edge(self, u, v, rank):
        C = self.adj[u] & self.adj[v]; side = lambda a, b: self.R.get((min(a, b), max(a, b)), 0)
        if self.comp[u] != self.comp[v]: self.comp = [self.comp[u] if c == self.comp[v] else c for c in self.comp]
        else:
            self.R[u, v] = 1 << rank; self.live.add(rank)
            for w in bits(C):
                b = side(u, v) ^ side(u, w) ^ side(v, w)
                if b:
                    j = b.bit_length() - 1; self.R = {z: q ^ b if q >> j & 1 else q for z, q in self.R.items()}
                    self.live.remove(j); self.bars += [(j, rank)] * (j != rank)
        self.adj[u] |= 1 << v; self.adj[v] |= 1 << u

def check_bands(n, edges, rng):
    """M65 to M68: the safe edges of a band first, in any order and with empty sets, then the others in order"""
    S, T = H1Plain(n), H1Plain(n); i = 0; ranked = list(enumerate(edges))
    while i < len(edges):
        band = ranked[i:i + rng.choice([1, 2, 3, 5, 8, 13, 40])]; i += len(band)
        empty = lambda a, b: not T.R.get((min(a, b), max(a, b)), 0)
        old, active = T.adj[:], {e for e, q in T.R.items() if q}; upper = old[:]
        for _, (u, v) in band: upper[u] |= 1 << v; upper[v] |= 1 << u
        see = upper if BAD == 'early' else old
        Z = {e for _, e in band if any(empty(e[0], w) and empty(e[1], w) for w in bits(see[e[0]] & see[e[1]]))}
        unsafe = (set() if BAD == 'active' else active) | (set() if BAD == 'unwitnessed' else {e for _, e in band} - Z)
        marked = {a for e in unsafe for a in e}; side = lambda a, b: (min(a, b), max(a, b)) in unsafe
        mode = rng.random()
        if mode < 0.35: safe = {e for e in Z if not marked & set(e)}          # M67
        elif mode < 0.7: safe = {e for e in Z if not any(side(e[0], w) or side(e[1], w) for w in bits(upper[e[0]] & upper[e[1]]))}  # M66
        else:                                         # M68: more marks than the ends of the active edges, one scan in any order
            marks = (set() if BAD == 'rows' else {a for e in active for a in e}) | set(rng.sample(range(n), rng.randint(0, 2)))
            for _, (u, v) in rng.sample(band, len(band)):
                if not (u in marks and v in marks) and ((BAD != 'oneend' and (u in marks or v in marks)) or not old[u] & old[v]):
                    marks |= {u, v}
            safe = {e for _, e in band if not marks & set(e)}
            if safe and active: tick('   (M68: safe edges on the marks while a class is alive)')
        if safe and active: tick('   (M66: safe edges while a class is alive)')
        for _, (u, v) in rng.sample(band, len(band)):
            if (u, v) in safe: T.adj[u] |= 1 << v; T.adj[v] |= 1 << u
        for rank, e in band:
            if e not in safe: T.edge(*e, rank)
        for rank, e in band: S.edge(*e, rank)
        live = lambda P: {e: q for e, q in P.R.items() if q}
        ok = live(S) == live(T) and sorted(S.bars) == sorted(T.bars) and S.live == T.live and S.comp == T.comp
        tick('M66 to M68 sets, bars and components after a band', ok, (n, edges, i))
        if not ok: return

def ranges(cloud, scale):
    """M69 to M71: whole numbers over the scale, the slack eta, and the least and greatest length of a square"""
    unit = Fraction(1, 1 << 53); up = lambda q: math.nextafter(float(q), math.inf); d = len(cloud[0])
    whole = [[round(x * scale) for x in p] for p in cloud]
    error = max(abs(Fraction(x) * scale - a) for p, q in zip(cloud, whole) for x, a in zip(p, q))
    root = up(math.sqrt(d)); farthest = up(Fraction(root) * 2 * max(abs(a) for q in whole for a in q) / scale); rounds = (d + 5) // 2
    residual = Fraction(up(error / scale)) if error else 0
    if BAD == 'noresidual': residual = 0
    slack = up((Fraction(root) * (1 if BAD == 'half' else 2) * residual + (rounds + Fraction(17, 8)) * unit * Fraction(farthest)) / (1 - rounds * unit))
    if scale == 1 and not error: slack = 0.0
    centre = lambda square: math.sqrt(square) * (1.0 / scale)
    return whole, lambda square: (max(0.0, centre(square) - slack), centre(square) + slack), centre

def length_of(x, y, fused):
    """the engine's length, its sum fused (one rounding, by exact fractions) or not"""
    total = 0.0
    for a, b in zip(x, y):
        diff = a - b; total = float(Fraction(total) + Fraction(diff) ** 2) if fused else total + diff * diff
    return math.sqrt(total)

def check_ranges(rng):
    """M69 to M73 on small clouds: whole numbers over 1 or 255, as doubles, floats or a few decimals, some moved off"""
    n = rng.randint(2, 7); d = rng.choice([1, 2, 3, 17]); scale = rng.choice([1, 255]); top = rng.choice([1, 3, 255]); kind = rng.randrange(4)
    def coordinate():
        x = rng.randint(0, top) / scale
        if kind == 1: x = struct.unpack('<f', struct.pack('<f', x))[0]
        if kind == 2: x = round(x, 7)
        if kind == 3: x += rng.uniform(-1, 1) * 2.0 ** -12 / scale
        return x
    cloud = [tuple(coordinate() for _ in range(d)) for _ in range(n)]
    whole, span, centre = ranges(cloud, scale); pairs = list(itertools.combinations(range(n), 2)); fused = rng.random() < 0.5
    square = {p: sum((a - b) ** 2 for a, b in zip(whole[p[0]], whole[p[1]])) for p in pairs}; length = {p: length_of(cloud[p[0]], cloud[p[1]], fused) for p in pairs}
    for p in pairs:
        low, high = span(square[p]); tick('M71 the range holds the length', low <= length[p] <= high, (cloud, p))
        if scale == 1 and kind < 3: tick('   (M71: whole numbers, the length is the rounded root)', length[p] == math.sqrt(square[p]))
    s, t = sorted(square.values())[0], sorted(square.values())[-1]; tick('M71 the ends keep the order of the squares', span(s)[0] <= span(t)[0] and span(s)[1] <= span(t)[1])
    of = lambda table, i, j: table[min(i, j), max(i, j)]; rows = [i for i in range(n)]; rng.shuffle(rows); best = math.inf; read = 0
    for i in rows:
        least = span(max(of(square, i, j) for j in range(n) if j != i))[0]
        if least >= best: continue
        near = [j for j in range(n) if j != i and (span(of(square, i, j))[1] > least if BAD == 'strict' else span(of(square, i, j))[1] >= least)]
        read += len(near); best = min(best, max([of(length, i, j) for j in near], default=0.0))
    radius = min(max(of(length, i, j) for j in range(n) if j != i) for i in range(n)); tick('M72 the enclosing radius', best == radius, cloud)
    if read < len(pairs): tick('   (M72: fewer pairs measured than there are)')
    limit = rng.choice([radius, length[rng.choice(pairs)], span(max(square.values()))[1]]); buckets = rng.choice([1, 2, 5, 40]); factor = buckets / limit if limit > 2.0 ** -1000 else 0.0
    bucket = lambda x: min(int(x * factor), buckets - 1); fast = {}; edge = {}
    for p in pairs:
        low, high = span(square[p])
        if low > limit: continue
        if high <= limit and (bucket(low) == bucket(high) or BAD == 'lower'): fast[p] = bucket(low); edge[p] = centre(square[p]) if BAD == 'centre' else length[p]; tick('   (M73: a bucket without the length)')
        elif length[p] <= limit: fast[p] = bucket(length[p]); edge[p] = length[p]
    tick('M73 buckets as from the lengths', fast == {p: bucket(length[p]) for p in pairs if length[p] <= limit}, (cloud, limit))
    key = lambda p: (p[1], p[0]); order = sorted(fast, key=lambda p: (fast[p], edge[p], key(p)))
    tick('M73 the edges in order, with their lengths', [(p, edge[p]) for p in order] == [(p, length[p]) for p in sorted((p for p in pairs if length[p] <= limit), key=lambda p: (length[p], key(p)))], (cloud, limit))

if __name__ == '__main__':
    cases, seed = int(sys.argv[1]), int(sys.argv[2]); BAD = sys.argv[3] if len(sys.argv) > 3 else None
    if cases < 1 or BAD not in [None] + MUTANTS: sys.exit('cases must be positive, and a mutant one of: ' + ' '.join(MUTANTS))
    rng = random.Random(seed); check_order(); planes = random.Random(seed + 1); loops = random.Random(seed + 2); floats = random.Random(seed + 3); packed = random.Random(seed + 4); bands = random.Random(seed + 5); wholes = random.Random(seed + 6)
    for i in range(cases):
        K = rng.randint(1, 6); n = rng.randint(4, 10 if K > 2 else 9); edges = order_edges(rng, n)
        edges = edges[:rng.randint(len(edges) // 2, len(edges))]
        if i % 25 == 0:                               # a cross-polytope: a sphere is born whole, then opposite edges fill it
            K = rng.randint(2, 6); n = 2 * (K + 1); p = list(range(n)); rng.shuffle(p); edges = list(itertools.combinations(range(n), 2)); rng.shuffle(edges)
            edges.sort(key=lambda q: p[q[0]] // 2 == p[q[1]] // 2)
        S = run(n, K, edges, rng)
        if BAD in (None, 'stale'): check_rounding(rng); check_slots(rng)
        if BAD in (None, 'single'): check_single(floats)
        if BAD in (None, 'zero'): check_packed(packed)
        if BAD in (None, 'half', 'noresidual', 'strict', 'lower', 'centre'): check_ranges(wholes)
        if BAD in (None, 'missing', 'flags'): check_lazy(planes)
        if BAD in (None, 'apex'): check_apex(planes)
        if BAD in (None, 'project', 'summary', 'passed', 'renumber'):
            order = edges                             # some cycles first, so that several classes live together
            if i % 2: ring = loops.sample(range(n), n); first = {frozenset((ring[a], ring[a - 1])) for a in range(n)}; order = sorted(edges, key=lambda e: frozenset(e) not in first and loops.random() < 0.9)
            if BAD != 'renumber': check_search(n, order)
            if BAD in (None, 'renumber'): check_renumber(n, order, loops)
        if BAD in (None, 'early', 'active', 'unwitnessed', 'rows', 'oneend'): check_bands(n, edges if i % 2 else [tuple(sorted(e)) for e in itertools.islice(itertools.chain(zip(range(n), range(1, n)), [(0, n - 1)]), n)] + [e for e in edges if abs(e[0] - e[1]) not in (1, n - 1)], bands)
        if BAD is None: tick('M1 bars = boundary oracle', (sorted(S.bars), sorted(S.live.values())) == oracle(n, K, edges), (n, K, edges))
        if BAD in (None, 'install'):
            S = run_installed(n, K, edges, rng); tick('M16 bars after installing = boundary oracle', (sorted(S.bars), sorted(S.live.values())) == oracle(n, K, edges), (n, K, edges))
        if BAD in (None, 'part', 'hole'):
            S = run_parts(n, K, edges, rng); tick('M50, M51 bars after a partial write = boundary oracle', (sorted(S.bars), sorted(S.live.values())) == oracle(n, K, edges), (n, K, edges))
    for name, (t, bad) in sorted(count.items(), key=lambda q: (q[0][0] == ' ', int((re.findall(r'M(\d+)', q[0]) or [99])[0]), q[0])): print(f'{name:52s} {t:9d} checked {bad:6d} wrong')
    sys.exit(any(bad for _, bad in count.values()))
