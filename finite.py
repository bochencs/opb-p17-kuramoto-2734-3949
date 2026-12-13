import numpy as np
from scipy.optimize import brentq, linprog

from search import solve


def profile(size, width, cap, active, fraction):
    half = size // 2
    count = round(active * half)
    top = int(np.ceil(1.398278 * cap))
    upper = round(fraction * count)
    split = np.repeat([-cap, 0, cap], [count, size - 2 * count, count])
    flow = max(1, round(0.56249 * cap**2 * active))
    split[:flow] += 1
    pairs = np.repeat([top, top - 1, 0], [upper, count - upper, half - count])
    minimum = 2 * width - cap
    left = (minimum + split + 1) // 2
    right = (minimum - pairs + 1) // 2
    deficit = (2 * right + pairs).sum() - left.sum()
    if deficit > 0:
        left[-deficit:] += 1
    elif deficit < 0:
        left[-1] += (-deficit) % 2
        right[:(1 - deficit) // 2] += 1
    if (left - split).max() > width:
        return None
    (kk, left), ma = np.unique([split, left], axis=1, return_counts=True)
    (ll, right), mb = np.unique([pairs, right], axis=1, return_counts=True)
    right = np.r_[right, (right + ll)[::-1]]
    ll = np.r_[ll, -ll[::-1]]
    mb = np.r_[mb, mb[::-1]]
    assert ma @ left == mb @ right
    return ma, mb, kk, ll, left, right, width


def screen(data):
    ma, mb, kk, ll, left, right, width = data
    size = ma.sum()
    matrix = np.vstack((np.repeat(np.eye(len(ma)), len(mb), axis=1),
                        np.tile(np.eye(len(mb)), len(ma))))
    needs = np.r_[ma * (size - left), mb * (size - right)]
    limits = np.outer(ma, mb)
    result = linprog(np.outer(kk, ll).ravel(), A_eq=matrix, b_eq=needs,
                     bounds=np.c_[np.zeros(limits.size), limits.ravel()])
    if not result.success:
        return None
    aligned = result.x.reshape(limits.shape)
    neutral = np.outer(needs[:len(ma)], needs[len(ma):]) / aligned.sum()
    center = -0.798 * (ma @ (kk**2)) / size

    def residual(weight):
        return solve(data, aligned + weight * (neutral - aligned), center)

    if residual(0) * residual(1) > 0:
        return None
    weight = brentq(residual, 0, 1)
    table = aligned + weight * (neutral - aligned)
    reduced = solve(data, table, center, True)[-1]
    return np.linalg.eigvalsh(reduced[:3, :3])[0]


if __name__ == '__main__':
    trials = 0
    hits = []
    for order in range(3980, 4001):
        target = (3463 * (order - 1) + 4999) // 5000
        for size in range(1036, 1048, 2):
            width = order - 3 * size
            cap = size + 2 * width - 1 - target
            if not 1 <= cap <= 7:
                continue
            for active in (0.5, 0.75, 1.):
                for fraction in np.linspace(0, 1, 11):
                    data = profile(size, width, cap, active, fraction)
                    if data is None:
                        continue
                    trials += 1
                    margin = screen(data)
                    if margin is not None:
                        hits.append((float(margin), order, cap, active, float(fraction)))
    print(trials, len(hits), sorted(hits, reverse=True)[:3])
