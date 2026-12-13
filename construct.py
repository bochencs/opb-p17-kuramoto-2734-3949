from decimal import Decimal, getcontext
from itertools import repeat
from operator import getitem
from pathlib import Path

import numpy as np

size = 1032
width = 854
ma = [489, 30, 497, 14, 2]
mb = [484, 1, 22, 9, 9, 22, 1, 484]
table = np.array(
    [
        [84225, 179, 3429, 1649, 0, 0, 5, 0],
        [4831, 4, 597, 7, 0, 0, 21, 0],
        [0, 0, 0, 0, 1514, 3801, 142, 83009],
        [0, 0, 0, 0, 66, 53, 8, 2351],
        [0, 0, 0, 0, 4, 40, 2, 308],
    ]
)
scale = 10**42
getcontext().prec = 43
quarter = Decimal("1.570796326794896619231321691639751442098585")


def quotas(counts, amounts):
    for count, line in zip(counts, amounts):
        offset = 0
        for amount in line:
            yield np.bincount((np.arange(amount) + offset) % count, minlength=count)
            offset += amount
        assert offset % count == 0


def build():
    rows = list(quotas(ma, table))
    cols = list(quotas(mb, table.T))
    blocks = []
    for first in range(len(ma)):
        line = []
        for second in range(len(mb)):
            row = rows[first * len(mb) + second]
            col = cols[second * len(ma) + first].copy()
            graph = np.ones((len(row), len(col)), dtype=bool)
            for index in np.argsort(-row, kind="stable"):
                ids = np.argsort(-col, kind="stable")[: row[index]]
                graph[index, ids] = 0
                col[ids] -= 1
            assert not col.any()
            line.append(graph)
        blocks.append(line)
    return np.block(blocks)


def trig(angle):
    term = cosine = scale
    sine = 0
    for order in range(1, 16):
        term = term * angle // (scale * order)
        if order % 2:
            sine += term
        else:
            term = -term
            cosine += term
    return sine, cosine


def multiply(missing, values):
    total = sum(values)
    return [total - sum(map(getitem, repeat(values), row)) for row in missing]


def angles(direct):
    rows = [np.flatnonzero(~row).tolist() for row in direct]
    cols = [np.flatnonzero(~row).tolist() for row in direct.T]
    outer = np.repeat([854, 854, 849, 849, 850], ma).tolist()
    xx = [
        (size - len(row) - degree) * scale // size for row, degree in zip(rows, outer)
    ]
    yy = [
        (len(col) - len(other)) * scale // size for col, other in zip(cols, cols[::-1])
    ]
    center = -1986 * scale // 100
    previous = None
    for iteration in range(8):
        for step in range(13):
            sine, cosine = zip(*map(trig, xx))
            ys, yc = zip(*map(trig, yy))
            load = multiply(cols, sine)
            flux = multiply(cols, cosine)
            real = multiply(rows, ys)
            imag = multiply(rows, yc)
            horizontal = sum(cosine)
            vertical = sum(sine)
            middle = sum(yc)
            force = [
                (
                    (vertical + incoming - degree * scale) * cs
                    - (horizontal - outgoing) * sn
                )
                // scale
                for incoming, outgoing, degree, cs, sn in zip(
                    imag, real, outer, cosine, sine
                )
            ]
            residual = sum(force)
            if max(map(abs, force)) < 10**12:
                print("max torque", max(map(abs, force)) / scale)
                return [Decimal(value) / scale for value in xx], [
                    Decimal(value) / scale for value in yy
                ]
            xx = [value + torque // size for value, torque in zip(xx, force)]
            shift = (center // size - sum(xx)) // size
            xx = [value + shift for value in xx]
            yy = [
                value
                + ((back - front) * cs - (middle + left + right) * sn) // (size * scale)
                for value, back, front, cs, sn, left, right in zip(
                    yy, flux[::-1], flux, yc, ys, load, load[::-1]
                )
            ]
        new = (
            center + scale // 10
            if previous is None
            else center - residual * (center - previous[0]) // (residual - previous[1])
        )
        previous = center, residual
        center = new
    raise ArithmeticError("phase refinement failed")


def generate():
    direct = build()
    xx, yy = angles(direct)
    outer = np.ones((width, size), bool)
    cursor = 0
    for col, count in enumerate(np.repeat([0, 0, 5, 5, 4], ma)):
        outer[np.arange(cursor, cursor + count) % width, col] = False
        cursor += count
    wide = np.ones((width, width), bool)
    full = np.ones((size, size), bool)
    empty = np.zeros_like(outer)
    none = np.zeros_like(full)
    graph = np.block(
        [
            [wide, outer, empty, outer],
            [outer.T, full, direct, none],
            [empty.T, direct.T, full, direct[:, ::-1].T],
            [outer.T, none, direct[:, ::-1], full],
        ]
    )
    np.fill_diagonal(graph, False)
    theta = (
        [0] * width
        + [quarter + value for value in xx]
        + [2 * quarter + value for value in yy]
        + [3 * quarter - value for value in xx]
    )
    pin = width + size
    graph[[0, pin]] = graph[[pin, 0]]
    graph[:, [0, pin]] = graph[:, [pin, 0]]
    theta[0], theta[pin] = theta[pin], theta[0]
    return graph, theta


if __name__ == "__main__":
    graph, theta = generate()
    assert graph.shape == (3950, 3950) and np.array_equal(graph, graph.T)
    assert graph.sum(1).min() == 2734 and len(theta) == len(graph)
    print(len(graph), graph.sum(1).min(), graph.sum(1).max())
    directory = Path("submission")
    directory.mkdir(exist_ok=True)
    with (directory / "graph.txt").open("w") as output:
        output.write(f"n {len(graph)}\nnonedges\n")
        for vertex, row in enumerate(graph):
            output.writelines(
                f"{vertex} {other}\n"
                for other in np.flatnonzero(~row[vertex + 1 :]) + vertex + 1
            )
    (directory / "theta.txt").write_text("".join(f"{value}\n" for value in theta))
