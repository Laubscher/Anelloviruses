"""Summarize resolved branch and root differences for the SCANellome viewer."""

import base64
import gzip
import io
import json


def _order(tree):
    names, children, parents = [], [], []
    stack = [(tree, None)]
    while stack:
        node, parent = stack.pop()
        i = len(names)
        if parent is not None:
            children[parent].append(i)
        names.append(node["name"])
        children.append([])
        parents.append(parent)
        stack.extend((child, i) for child in reversed(node.get("children", [])))
    if len(set(names)) != len(names):
        raise ValueError("Tree nodes must have unique names")
    return names, children, parents


def _alignment(encoded, tips):
    text = gzip.decompress(base64.b64decode(encoded, validate=True)).decode("ascii")
    rows = {}
    for row in text.strip().split(">")[1:]:
        header, *lines = row.splitlines()
        name = header.split()[0]
        if name in rows:
            raise ValueError("Duplicate alignment entry " + name)
        rows[name] = "".join(lines).upper()
    if set(rows) != set(tips) or len(set(map(len, rows.values()))) != 1:
        raise ValueError("Alignment and tree tips do not match")
    return [rows[name] for name in tips]


def _best(masks):
    """Return all states with maximal support among the incident subtrees."""
    if len(masks) == 1:
        return masks[0]
    if len(masks) == 2:
        a, b = masks
        return (a & b) or (a | b)
    if len(masks) == 3:
        a, b, c = masks
        return (a & b & c) or ((a & b) | (b & c) | (a & c)) or (a | b | c)
    votes = {}
    for mask in masks:
        while mask:
            bit = mask & -mask
            votes[bit] = votes.get(bit, 0) + 1
            mask ^= bit
    peak = max(votes.values())
    return sum(bit for bit, count in votes.items() if count == peak)


def _summarize(names, children, parents, encoded, alphabet):
    tips = [i for i, group in enumerate(children) if not group]
    rows = _alignment(encoded, [names[i] for i in tips])
    bits = {letter: 1 << i for i, letter in enumerate(alphabet)}
    letters = {bit: letter for letter, bit in bits.items()}
    branches = [(i, group) for i, group in enumerate(children) if group]
    down, up, resolved = ([0] * len(names) for _ in range(3))
    results = [None] + [[[0, []], [0, []]] for _ in names[1:]]
    included = invariant = 0
    for position, column in enumerate(zip(*rows), 1):
        states = set(column)
        if not states.issubset(bits):
            continue
        included += 1
        if len(states) == 1:
            invariant += 1
            continue

        # Each edge carries the optimal state set from either side of the edge.
        for i, value in zip(tips, column):
            resolved[i] = down[i] = bits[value]
        for i, group in reversed(branches):
            down[i] = _best([down[j] for j in group])
        for i, group in branches:
            incoming = [down[j] for j in group]
            if i:
                incoming.append(up[i])
            optimum = _best(incoming) if i else down[i]
            resolved[i] = optimum if optimum in letters else 0
            for k, j in enumerate(group):
                rest = incoming[:k] + incoming[k + 1:]
                up[j] = _best(rest) if rest else 0

        for i in range(1, len(names)):
            end = resolved[i]
            if not end:
                continue
            for start, pair in zip((resolved[parents[i]], resolved[0]), results[i]):
                if start:
                    pair[0] += 1
                    if start != end:
                        pair[1].append(f"{letters[start]}{position}{letters[end]}")
    for row in results[1:]:
        for pair in row:
            pair[0] += invariant
    return [included, len(rows[0])], results


def comparisons(record):
    names, children, parents = _order(record["json"]["tree"])
    columns = []
    nodes = {name: [[], []] if i else [None, None] for i, name in enumerate(names)}
    for key, alphabet in (("aa", "ACDEFGHIKLMNPQRSTVWY"), ("codons", "ACGT")):
        sizes, results = _summarize(names, children, parents, record["fasta"][key], alphabet)
        columns.append(sizes)
        for name, pair in zip(names[1:], results[1:]):
            nodes[name][0].append(pair[0])
            nodes[name][1].append(pair[1])
    table = {"columns": columns, "root": names[0], "nodes": nodes}
    buffer = io.BytesIO()
    with gzip.GzipFile(fileobj=buffer, mode="wb", compresslevel=9, mtime=0) as stream:
        stream.write(json.dumps(table, separators=(",", ":")).encode())
    return base64.b64encode(buffer.getvalue()).decode("ascii")
