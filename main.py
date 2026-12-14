#!/usr/bin/env python3
"""Exact minimum vertex cover for batches of graphs up to 40 vertices.

The answer for a graph is ``n - alpha`` where ``alpha`` is the size of a
maximum independent set.  Three exact bitmask searches share that job,
picked per graph by size and average degree, because each wins on a
different shape of input (measured on regular, random, dense, sparse,
bipartite, tree and planted-cover graphs of 40 vertices):

* sparse or small: memoised branch on a highest-degree vertex, taking
  every vertex of degree at most one into the independent set (some
  maximum independent set contains it);
* medium density: branch and bound, pruned by a greedy clique cover of
  the vertices left (an independent set meets each clique at most
  once, so the number of cliques bounds what is still reachable);
* dense: a maximum-clique search with a colouring bound on the
  complement graph, where an independent set is a clique.

Adjacency is one Python int bitmask per vertex throughout, so the
inner loops are mostly C-level bit operations.  Duplicate edges are
absorbed by the masks.  Reads the single ``<id>.in`` file in the input
directory (``MAKEFUN_INPUT_DIR`` or ``/input``; stdin as a fallback for
local testing), writes one answer per graph to ``/output/<id>.out``
and also prints them.
"""

import os
import sys


def alpha_sparse(n, adj):
    """Maximum independent set size by memoised branching."""
    memo = {}

    def search(mask):
        if not mask:
            return 0
        hit = memo.get(mask)
        if hit is not None:
            return hit
        rest = mask
        best_degree = -1
        branch = 0
        leaf = -1
        while rest:
            bit = rest & -rest
            vertex = bit.bit_length() - 1
            rest ^= bit
            degree = (adj[vertex] & mask).bit_count()
            if degree <= 1:
                leaf = vertex
                break
            if degree > best_degree:
                best_degree = degree
                branch = vertex
        if leaf >= 0:
            # A vertex with at most one neighbour left belongs to some
            # maximum independent set: take it and drop its closed
            # neighbourhood.
            result = 1 + search(mask & ~((adj[leaf] & mask) | (1 << leaf)))
        elif best_degree == 0:
            result = mask.bit_count()
        else:
            without = search(mask ^ (1 << branch))
            with_it = 1 + search(mask & ~((adj[branch] & mask) | (1 << branch)))
            result = with_it if with_it > without else without
        memo[mask] = result
        return result

    return search((1 << n) - 1)


def greedy_alpha(n, adj):
    """A greedy independent set: repeatedly take a lowest-degree vertex."""
    mask = (1 << n) - 1
    count = 0
    while mask:
        rest = mask
        chosen = 0
        lowest = n + 1
        while rest:
            bit = rest & -rest
            vertex = bit.bit_length() - 1
            rest ^= bit
            degree = (adj[vertex] & mask).bit_count()
            if degree < lowest:
                lowest = degree
                chosen = vertex
        count += 1
        mask &= ~((adj[chosen] & mask) | (1 << chosen))
    return count


def alpha_medium(n, adj):
    """Branch and bound pruned by a greedy clique-cover bound."""
    best = [greedy_alpha(n, adj)]

    def clique_cover_bound(mask, limit):
        # Partition the vertices left into cliques greedily; an
        # independent set takes at most one vertex from each clique.
        # The caller only needs to know whether the count passes
        # ``limit``, so stop as soon as it does.
        cliques = 0
        while mask:
            cliques += 1
            if cliques > limit:
                return cliques
            bit = mask & -mask
            vertex = bit.bit_length() - 1
            candidates = adj[vertex] & mask
            mask ^= bit
            while candidates:
                bit = candidates & -candidates
                member = bit.bit_length() - 1
                mask &= ~bit
                candidates &= adj[member] & mask
        return cliques

    def search(mask, taken):
        while True:
            if not mask:
                if taken > best[0]:
                    best[0] = taken
                return
            rest = mask
            branch = 0
            best_degree = -1
            leaf = -1
            while rest:
                bit = rest & -rest
                vertex = bit.bit_length() - 1
                rest ^= bit
                degree = (adj[vertex] & mask).bit_count()
                if degree <= 1:
                    leaf = vertex
                    break
                if degree > best_degree:
                    best_degree = degree
                    branch = vertex
            if leaf < 0:
                break
            taken += 1
            mask &= ~((adj[leaf] & mask) | (1 << leaf))
        if taken + clique_cover_bound(mask, best[0] - taken) <= best[0]:
            return
        search(mask & ~((adj[branch] & mask) | (1 << branch)), taken + 1)
        search(mask ^ (1 << branch), taken)

    search((1 << n) - 1, 0)
    return best[0]


def alpha_dense(n, adj):
    """Maximum clique with a colouring bound, on the complement graph."""
    full = (1 << n) - 1
    complement = [full & ~adj[v] & ~(1 << v) for v in range(n)]
    best = [greedy_alpha(n, adj)]

    def expand(candidates, depth):
        # Greedy colouring of the complement: vertices sharing a colour
        # form a clique of the original graph, so a vertex coloured c
        # can extend the current clique by at most c.
        order = []
        colours = []
        uncoloured = candidates
        colour = 0
        while uncoloured:
            colour += 1
            available = uncoloured
            uncoloured = []
            while available:
                vertex = available.pop()
                order.append(vertex)
                colours.append(colour)
                neighbours = complement[vertex]
                rest = []
                for other in available:
                    if (neighbours >> other) & 1:
                        uncoloured.append(other)
                    else:
                        rest.append(other)
                available = rest
        for index in range(len(order) - 1, -1, -1):
            if depth + colours[index] <= best[0]:
                return
            vertex = order[index]
            neighbours = complement[vertex]
            narrowed = [u for u in order[:index] if (neighbours >> u) & 1]
            if narrowed:
                expand(narrowed, depth + 1)
            elif depth + 1 > best[0]:
                best[0] = depth + 1

    expand(list(range(n)), 0)
    return best[0]


def cover_size(n, adj):
    if n == 0:
        return 0
    average_degree = sum(row.bit_count() for row in adj) / n
    if n <= 24 or average_degree < 4:
        alpha = alpha_sparse(n, adj)
    elif average_degree < 9:
        alpha = alpha_medium(n, adj)
    else:
        alpha = alpha_dense(n, adj)
    return n - alpha


def solve(data):
    numbers = list(map(int, data.split()))
    if not numbers:
        return []
    pos = 1
    answers = []
    for _ in range(numbers[0]):
        n = numbers[pos]
        m = numbers[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = numbers[pos]
            v = numbers[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(cover_size(n, adj)))
    return answers


def main():
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    data = b""
    try:
        for entry in sorted(os.listdir(input_dir)):
            if entry.endswith(".in"):
                name = entry[:-3]
                with open(os.path.join(input_dir, entry), "rb") as handle:
                    data = handle.read()
                break
    except OSError:
        name = None
    if name is None:
        try:
            data = sys.stdin.buffer.read()
        except OSError:
            data = b""
    text = "\n".join(solve(data))
    if text:
        text += "\n"
    if name is not None:
        try:
            os.makedirs(output_dir, exist_ok=True)
            with open(os.path.join(output_dir, name + ".out"), "w") as handle:
                handle.write(text)
        except OSError:
            pass
    try:
        sys.stdout.write(text)
    except OSError:
        pass
    return 0


if __name__ == "__main__":
    sys.exit(main())
