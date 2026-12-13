import sys
import numpy as np
from scipy.sparse import csr_matrix
from construct import quotas

def solve(data, graph, center=-16.4, details=False):
    ma, mb, kk, ll, left, _right, width = data
    size = ma.sum()
    aw = left - kk
    direct = np.outer(ma, mb) - graph
    forward = direct / ma[:, None]
    back = direct.T / mb[:, None]
    xx = kk / size
    yy = ll / size
    for step in range(7):
        sine = np.sin(xx)
        cosine = np.cos(xx)
        ys = np.sin(yy)
        yc = np.cos(yy)
        real = cosine @ ma - forward @ ys
        imag = sine @ ma + forward @ yc - aw
        force = imag * cosine - real * sine
        xx += force / size
        xx += (center / size - xx @ ma) / size
        yy = np.arctan2((back @ cosine)[::-1] - back @ cosine, mb @ yc + back @ sine + (back @ sine)[::-1])
    residual = ma * aw @ (-2 * np.sin(xx / 2) ** 2) - np.sum(direct * (-2 * np.sin((xx[:, None] - yy) / 2) ** 2)) - ma @ kk
    if not details:
        return residual
    weights = direct * np.sin(xx[:, None] - yy)
    ww = -ma * aw * np.sin(xx)
    mass = np.r_[ma, mb, ma, width]
    count = len(ma)
    middle = len(mb)
    total = len(mass)
    matrix = np.zeros((total, total))
    first = slice(0, count)
    second = slice(count, count + middle)
    third = slice(count + middle, -1)
    matrix[first, second] = weights
    matrix[second, third] = weights[:, ::-1].T
    matrix[first, -1] = ww
    matrix[third, -1] = ww
    matrix += matrix.T.copy()
    base = np.zeros((total, 4))
    for index, (part, angle) in enumerate([(first, xx), (second, yy), (third, -xx), (-1, None)]):
        base[part, index] = 1
        if angle is not None:
            matrix[part, part] = np.outer(mass[part], mass[part]) * np.cos(angle[:, None] - angle)
    lap = np.diag(matrix.sum(1)) - matrix
    proj = mass[:, None] * base
    reduced = np.linalg.inv(proj.T @ np.linalg.solve(lap + proj @ proj.T, proj)) - np.eye(4)
    reduced *= np.outer(base.T @ mass, base.T @ mass)
    return (residual, np.linalg.eigvalsh(reduced)[1:] if np.linalg.eigvalsh(reduced)[0] > -1e-07 else np.linalg.eigvalsh(reduced)[:3], xx, yy, reduced)

def bestgraph(data):
    ma, mb, kk, ll, left, right, width = data
    size = sum(ma)
    row = ma * (size - left)
    col = mb * (size - right)
    graph = np.zeros((len(ma), len(mb)), int)
    for sign in [-1, 1]:
        rows = np.flatnonzero(kk * sign > 0)
        cols = np.flatnonzero(ll * sign < 0)
        for first in rows:
            for second in cols:
                if (abs(kk[first]) - 5) * (abs(ll[second]) - 7) > 0:
                    graph[first, second] = ma[first] * mb[second]
        diff = row[rows].sum() - col[cols].sum()
        if diff > 0:
            for first in rows[np.argsort(abs(kk[rows]))]:
                for second in np.argsort(abs(ll)):
                    if ll[second] * sign <= 0:
                        continue
                    amt = min(diff, ma[first] * mb[second], row[first] - sum(graph[first]), col[second] - sum(graph[:, second]))
                    graph[first, second] += amt
                    diff -= amt
                    if not diff:
                        break
                if not diff:
                    break
    for sign in [-1, 1]:
        rows = np.flatnonzero(kk * sign > 0)
        cols = np.flatnonzero(ll * sign < 0)
        main = rows[0]
        base = cols[np.argmax(abs(ll[cols]) == 7)]
        for first in rows[1:]:
            graph[first, base] += row[first] - sum(graph[first])
        for second in cols:
            graph[main, second] += col[second] - sum(graph[:, second])
    return graph

def make(size, width, minus, dec, plus, inc, down, extra, low, up, boost, high):
    count = 7 + (inc + dec + down) // 2 + extra - 2 * boost
    half = size // 2
    aa = [(-5, 0, half + 3 - minus - dec), (-3, 0, minus), (-4, 1, dec), (5, 0, half - 3 - plus - inc - down - extra), (7, 0, plus), (6, 1, inc), (4, 1, down), (5, 2, extra)]
    bb = [(7, 0, half - low - high - count - boost), (5, 0, low), (9, 0, high), (6, 1, count - up), (8, 1, up), (7, 2, boost)]
    kk, exc, ma = np.array([item for item in aa if item[2]]).T
    ll, more, mb = np.array([item for item in bb if item[2]]).T
    ll = np.r_[ll, -ll[::-1]]
    more = np.r_[more, more[::-1]]
    mb = np.r_[mb, mb[::-1]]
    left = width + (kk + exc - 5) // 2
    right = width + (-ll + more - 5) // 2
    assert left @ ma == right @ mb and kk @ ma == 14
    return (ma, mb, kk, ll, left, right, width)

def assess(data):
    graph = bestgraph(data)
    if graph.min() < 0 or (graph > np.outer(*data[:2])).any():
        return
    res, _, xx, yy, mat = solve(data, graph, -19.85, True)
    if not -0.007 < res < 5e-05:
        return
    odd = mat[0, 0] - mat[0, 2] + 2.31 * res
    even = np.linalg.eigvalsh([[mat[0, 0] + mat[0, 2], 2 ** 0.5 * mat[0, 1]], [2 ** 0.5 * mat[0, 1], mat[1, 1]]])[0] + 0.94 * res
    return tuple(map(float, (min(odd, even), odd, even, res)))

def candidates(size, width):
    hits = []
    for minus in range(10):
        for inc in range(0, 18, 1):
            for plus in range(14):
                for down in range(12):
                    dec = 44 - 2 * (minus + plus) - inc + down
                    loss = 16 * minus + 9 * dec - 24 * plus - 11 * inc + 9 * down
                    if dec < 0 or not 104 <= loss <= 126:
                        continue
                    for extra in range(0, 20):
                        count = 7 + (inc + dec + down) // 2 + extra
                        for boost in range(0, min(4, count // 2) + 1):
                            ex = count - 2 * boost
                            for high in range(2):
                                for low in range(4):
                                    up = round((13 * ex + 24 * low - 32 * high - 176) / 28)
                                    lossb = 2 * (13 * ex + 24 * low - 32 * high - 28 * up)
                                    if up < 0 or up > ex or abs(lossb - 352) > 12:
                                        continue
                                    args = (size, width, minus, dec, plus, inc, down, extra, low, up, boost, high)
                                    val = assess(make(*args))
                                    if val:
                                        hits.append((*val, args, loss, lossb))
    print(len(hits), sorted(hits, reverse=True)[:12], flush=True)
data = make(1032, 854, 0, 30, 0, 14, 0, 2, 1, 9, 0, 0)
ma, mb, kk, ll, left, right, width = data
size = sum(ma)
base = bestgraph(data)
center = -19.86

def build(table):
    rows = list(quotas(ma, table))
    cols = list(quotas(mb, table.T))
    blocks = []
    for first in range(len(ma)):
        line = []
        for second in range(len(mb)):
            row = rows[first * len(mb) + second]
            col = cols[second * len(ma) + first].copy()
            graph = np.zeros((len(row), len(col)), bool)
            for index in np.argsort(-row, kind='stable'):
                if not row[index]:
                    break
                ids = np.argsort(-col, kind='stable')[:row[index]]
                graph[index, ids] = 1
                col[ids] -= 1
            assert not col.any()
            line.append(graph)
        blocks.append(line)
    return csr_matrix(np.block(blocks), dtype=float)

def exact(missing, center):
    xx = np.repeat(kk, ma) / size
    yy = np.repeat(ll, mb) / size
    aw = np.repeat(left - kk, ma)
    for step in range(8):
        sine, cosine = (np.sin(xx), np.cos(xx))
        ys, yc = (np.sin(yy), np.cos(yy))
        real = cosine.sum() - ys.sum() + missing @ ys
        imag = sine.sum() + yc.sum() - missing @ yc - aw
        xx += (imag * cosine - real * sine) / size
        xx += (center / size - xx.sum()) / size
        back = missing.T @ cosine
        load = sine.sum() - missing.T @ sine
        yy = np.arctan2(back - back[::-1], yc.sum() + load + load[::-1])
    squared = -2 * np.sin(yy / 2) ** 2
    change = -2 * np.sin(xx / 2) ** 2
    res = -change @ np.repeat(kk, ma) - np.repeat(right, mb) @ squared - change @ (squared.sum() - missing @ squared) - np.sin(xx) @ (np.sin(yy).sum() - missing @ np.sin(yy)) - 14
    return (res, xx, yy)

def swap(table, first, second, third, fourth, amount):
    table[first, third] -= amount
    table[second, fourth] -= amount
    table[first, fourth] += amount
    table[second, third] += amount

def search():
    rng = np.random.default_rng(514)
    initial = solve(data, base, center) * size ** 2
    moves = [(1, 0, 1, 0), (1, 0, 2, 0), (1, 0, 0, 3), (3, 2, 4, 7), (3, 2, 7, 5), (3, 2, 7, 6), (1, 0, 6, 0), (1, 0, 6, 2), (2, 4, 4, 7), (2, 4, 5, 7), (2, 4, 6, 7), (0, 2, 0, 7)]
    coef = []
    for move in moves:
        table = base.copy()
        swap(table, *move, 1)
        coef.append(solve(data, table, center) * size ** 2 - initial)
    print(initial, coef, flush=True)
    draws = rng.integers(0, [31, 120, 45, 75, 90, 15, 9, 10, 19, 45, 3, 2], size=(2000000, len(moves)))
    diff = initial + draws @ coef
    best = 100
    for index in np.argsort(abs(diff))[:3000]:
        table = base.copy()
        for move, amt in zip(moves, draws[index]):
            swap(table, *move, amt)
        if table.min() < 0 or (table > np.outer(ma, mb)).any():
            continue
        res = solve(data, table, center) * size ** 2
        if abs(res) > 0.04:
            continue
        missing = build(table)
        actual = exact(missing, center)[0] * size ** 2
        if abs(actual) < best:
            best = abs(actual)
            print(index, diff[index], res, actual, table.tolist(), flush=True)
        if best < 0.00027:
            break
if __name__ == '__main__':
    if '--scan' in sys.argv:
        candidates(1032, 854)
    search()
