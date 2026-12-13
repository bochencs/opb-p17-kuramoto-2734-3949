import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, eigsh
from construct import generate, width, size


def spectrum(graph, theta):
    pin = width + size
    order = np.arange(len(graph))
    order[[0, pin]] = order[[pin, 0]]
    adj = graph[np.ix_(order, order)]
    parts = np.split(np.arange(len(graph)), [width, pin, pin + size])
    blocks = [csr_matrix(~adj[np.ix_(part, parts[(index + 1) % 4])], dtype=float)
              for index, part in enumerate(parts)]

    def multiply(values):
        loads = [values[part] for part in parts]
        totals = [load.sum() for load in loads]
        return np.concatenate([totals[index] + totals[index - 1] + totals[(index + 1) % 4]
            - blocks[index - 1].T @ loads[index - 1] - blocks[index] @ loads[(index + 1) % 4]
            for index in range(4)])

    sine, cosine = np.sin(theta[order]), np.cos(theta[order])
    diag = cosine * multiply(cosine) + sine * multiply(sine)

    def action(vector):
        full = np.r_[0., vector][order]
        return (diag * full - cosine * multiply(cosine * full) - sine * multiply(sine * full))[order][1:]

    dim = len(graph) - 1
    operator = LinearOperator((dim, dim), matvec=action, dtype=float)
    values, vectors = eigsh(operator, k=3, which='SA', tol=1e-10, v0=np.random.default_rng(7).normal(size=dim))
    return values, np.vstack((np.zeros(3), vectors))


def switches(graph, theta, vectors):
    outer = np.r_[width + size, np.arange(1, width)]
    side = np.arange(width, width + size)
    rows, cols = np.nonzero(~graph[np.ix_(outer, side)])
    rng = np.random.default_rng(21)
    first, second = rng.integers(len(rows), size=(2, 50000))
    left, right = outer[rows[first]], outer[rows[second]]
    front, back = side[cols[first]], side[cols[second]]

    def impact(source, target):
        change = np.zeros(len(source))
        for neighbor in (target, target + 2*size):
            change += np.cos(theta[source] - theta[neighbor]) * (vectors[source, 0] - vectors[neighbor, 0])**2
        return change

    gain = impact(left, front) + impact(right, back) - impact(left, back) - impact(right, front)
    trial = graph.copy()
    used = set()
    for index in np.argsort(-gain):
        if gain[index] <= 0:
            break
        source, other, dest, alt = left[index], right[index], front[index], back[index]
        if used.intersection((source, other, dest, alt)) or dest == alt or source == other:
            continue
        if not trial[source, alt] or not trial[other, dest]:
            continue
        for offset in [0, 2*size]:
            trial[source, dest+offset] = trial[dest+offset, source] = True
            trial[other, alt+offset] = trial[alt+offset, other] = True
            trial[source, alt+offset] = trial[alt+offset, source] = False
            trial[other, dest+offset] = trial[dest+offset, other] = False
        used.update((source, other, dest, alt))
    assert np.array_equal(graph.sum(1), trial.sum(1))
    print('paired switches, trial eigenvalues', len(used)//4, spectrum(trial, theta)[0])


def moves(graph, theta, vectors):
    low = np.flatnonzero(graph.sum(1) == graph.sum(1).min())
    first, second = np.nonzero(np.triu(~graph[low][:, low], 1))
    first, second = low[first], low[second]
    gain = np.cos(theta[first] - theta[second]) * ((vectors[first, :2] - vectors[second, :2])**2).sum(1)
    print('eligible pairs, best gain', len(gain), gain.max())
    used = set()
    trial = graph.copy()
    for index in np.argsort(-gain):
        left, right = first[index], second[index]
        if left not in used and right not in used:
            trial[left, right] = trial[right, left] = True
            used.update([left, right])
    torque = (trial @ np.sin(theta))*np.cos(theta) - (trial @ np.cos(theta))*np.sin(theta)
    print('greedy covered, max torque', len(used), abs(torque).max())
    print('forced opposite edges', sum(np.cos(theta[first] - theta[second])[trial[first,second]] < -.9))


if __name__ == '__main__':
    graph, theta = generate()
    theta = np.array(theta, float)
    values, vectors = spectrum(graph, theta)
    print('grounded Lanczos', values)
    switches(graph, theta, vectors)
    moves(graph, theta, vectors)
