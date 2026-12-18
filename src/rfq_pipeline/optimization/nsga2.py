"""Constrained NSGA-II operators on a genome normalized to [0, 1].

Follows Deb et al., IEEE Trans. Evol. Comput. 6 (2002) 182. Objectives are
minimized. G holds the total constraint violation: zero is feasible, and a
feasible solution always beats an infeasible one.
"""
import numpy as np


def dominates(fa, ga, fb, gb):
    """Constrained domination of solution a over solution b."""
    if ga == 0 and gb == 0:
        return bool(np.all(fa <= fb) and np.any(fa < fb))
    if ga == 0 or gb == 0:
        return ga == 0
    return ga < gb


def nondominated_sort(F, G):
    """Return fronts as lists of indices, best front first."""
    n = len(F)
    beaten = [[] for _ in range(n)]
    count = np.zeros(n, int)
    for p in range(n):
        for q in range(p+1, n):
            if dominates(F[p], G[p], F[q], G[q]):
                beaten[p].append(q)
                count[q] += 1
            elif dominates(F[q], G[q], F[p], G[p]):
                beaten[q].append(p)
                count[p] += 1
    fronts = [[p for p in range(n) if count[p] == 0]]
    while True:
        following = []
        for p in fronts[-1]:
            for q in beaten[p]:
                count[q] -= 1
                if count[q] == 0:
                    following.append(q)
        if not following:
            return fronts
        fronts.append(following)


def crowding(F):
    """Crowding distance within one front. Boundary points get infinity."""
    F = np.nan_to_num(np.asarray(F, float), nan=1e30, posinf=1e30, neginf=-1e30)
    n, m = F.shape
    distance = np.zeros(n)
    if n <= 2:
        return np.full(n, np.inf)
    for j in range(m):
        order = np.argsort(F[:, j], kind="stable")
        span = F[order[-1], j] - F[order[0], j]
        distance[order[[0, -1]]] = np.inf
        if span > 0:
            distance[order[1:-1]] += (F[order[2:], j] - F[order[:-2], j]) / span
    return distance


def rank_and_crowding(F, G):
    rank = np.zeros(len(F), int)
    crowd = np.zeros(len(F))
    for level, front in enumerate(nondominated_sort(F, G)):
        rank[front] = level
        crowd[front] = crowding(F[front])
    return rank, crowd


def select(F, G, size):
    """Indices of the survivors: whole fronts, then the least crowded remainder."""
    chosen = []
    for front in nondominated_sort(F, G):
        if len(chosen) + len(front) <= size:
            chosen.extend(front)
            continue
        distance = crowding(F[front])
        order = np.argsort(-distance, kind="stable")
        chosen.extend(np.asarray(front)[order[:size-len(chosen)]].tolist())
        break
    return np.array(chosen, int)


def tournament(rank, crowd, rng):
    """Binary tournament: lower rank wins, then larger crowding distance."""
    a, b = rng.choice(len(rank), 2, replace=False)
    if rank[a] != rank[b]:
        return a if rank[a] < rank[b] else b
    if crowd[a] != crowd[b]:
        return a if crowd[a] > crowd[b] else b
    return a if rng.random() < .5 else b


def _spread(u, alpha, eta):
    if u <= 1/alpha:
        return (u*alpha)**(1/(eta+1))
    return (1/(2-u*alpha))**(1/(eta+1))


def sbx(p1, p2, rng, eta=15., probability=.9):
    """Bounded simulated binary crossover on [0, 1]."""
    c1, c2 = p1.copy(), p2.copy()
    if rng.random() > probability:
        return c1, c2
    for i in range(len(p1)):
        if rng.random() > .5 or abs(p1[i]-p2[i]) < 1e-14:
            continue
        y1, y2 = sorted((p1[i], p2[i]))
        gap = y2 - y1
        u = rng.random()
        low = .5*((y1+y2) - _spread(u, 2-(1+2*y1/gap)**-(eta+1), eta)*gap)
        high = .5*((y1+y2) + _spread(u, 2-(1+2*(1-y2)/gap)**-(eta+1), eta)*gap)
        low, high = np.clip([low, high], 0, 1)
        if rng.random() < .5:
            low, high = high, low
        c1[i], c2[i] = low, high
    return c1, c2


def mutate(x, rng, eta=20., probability=None):
    """Bounded polynomial mutation on [0, 1]. Default rate is one gene per genome."""
    y = x.copy()
    rate = 1/len(x) if probability is None else probability
    for i in range(len(y)):
        if rng.random() >= rate:
            continue
        u = rng.random()
        if u < .5:
            shift = (2*u + (1-2*u)*(1-y[i])**(eta+1))**(1/(eta+1)) - 1
        else:
            shift = 1 - (2*(1-u) + 2*(u-.5)*y[i]**(eta+1))**(1/(eta+1))
        y[i] = min(1., max(0., y[i]+shift))
    return y


def latin_hypercube(n, d, rng):
    """n stratified samples in [0, 1)^d, one per stratum in every dimension."""
    strata = np.array([rng.permutation(n) for _ in range(d)]).T
    return (strata + rng.random((n, d))) / n
