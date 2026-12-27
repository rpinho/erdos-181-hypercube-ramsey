#!/usr/bin/env python3
"""
Independent zero-shared-code verifier for Erdős Problem #181: R(Q_4, Q_4) >= 26.

Verifies (with zero `assert` statements, safe under `python3 -O`):
  1. Positive sanity check: Q_4 itself contains Q_4 (all 32 edges checked).
  2. Primary witness G_25 = Cay(Z_25, {+-1, +-4, +-6, +-9, +-10, +-11}) = C_5[C_5]:
     - 25 vertices, 12-regular (150 Red edges, 150 Blue edges).
     - Self-complementary via phi(x) = 2x mod 25 (maps Red <-> Blue bijectively).
     - Exhaustive subgraph search proves ZERO copies of Q_4 in Red (and hence Blue).
  3. Maximal blow-up witness C_5[K_5] (25 vertices, 14-regular, 175 Red edges) vs
     C_5[empty_5] (25 vertices, 10-regular, 125 Blue edges):
     - Exhaustive subgraph search proves ZERO copies of Q_4 in C_5[K_5].
     - Since C_5[empty_5] is a spanning subgraph of C_5[K_5], Blue is also Q_4-free,
       and every 2-coloring of K_25 with arbitrary internal blob colorings is Q_4-free.
  4. Sharpness & contrast witnesses (explicit 16-vertex Q_4 embeddings verified):
     - Paley graph P_25 on F_25 (12-regular, self-complementary) CONTAINS Q_4.
     - Unbalanced blow-up C_5[empty_(6,5,5,5,5)] on 26 vertices CONTAINS Q_4
       via the Hamming-weight-mod-5 homomorphism (layer sizes 1, 4, 6, 4, 1).
"""

import json
import os
import sys
import time


def fail(msg: str) -> None:
    print(f"VERIFICATION FAILED: {msg}", file=sys.stderr)
    sys.exit(1)


def q4_edges() -> list[tuple[int, int]]:
    edges = []
    for x in range(16):
        for b in range(4):
            y = x ^ (1 << b)
            if x < y:
                edges.append((x, y))
    return edges


def verify_q4_embedding(adj: list[set[int]], mapping: list[int], label: str) -> None:
    if len(mapping) != 16 or len(set(mapping)) != 16:
        fail(f"{label}: mapping does not have 16 distinct vertices")
    for u, v in q4_edges():
        if mapping[v] not in adj[mapping[u]]:
            fail(f"{label}: missing Q_4 edge ({u},{v}) -> ({mapping[u]},{mapping[v]})")


def find_q4_through_vertex(adj: list[set[int]], v0: int) -> list[int] | None:
    """
    Exhaustive pure-Python backtracking search for ANY (not necessarily induced)
    subgraph isomorphic to Q_4 containing vertex v0 mapped to 0000.
    Uses canonical symmetry breaking on the 4 neighbors of 0000:
      mapping[1] < mapping[2] < mapping[4] < mapping[8],
    which is valid because Aut(Q_4) acts transitively on vertices and the stabilizer
    of 0000 permutes the 4 incident coordinates arbitrarily (S_4).
    """
    n = len(adj)
    if len(adj[v0]) < 4:
        return None

    req = [[x ^ (1 << b) for b in range(4) if (x ^ (1 << b)) < x] for x in range(16)]
    placed = [-1] * 16
    used = [False] * n
    placed[0] = v0
    used[v0] = True
    result: list[int] | None = None

    def dfs(step: int) -> bool:
        nonlocal result
        if step == 16:
            result = list(placed)
            return True
        r = req[step]
        cands = adj[placed[r[0]]]
        for p in r[1:]:
            cands = cands & adj[placed[p]]
            if not cands:
                return False
        for v in cands:
            if used[v]:
                continue
            if step == 2 and v < placed[1]:
                continue
            if step == 4 and v < placed[2]:
                continue
            if step == 8 and v < placed[4]:
                continue
            placed[step] = v
            used[v] = True
            if dfs(step + 1):
                return True
            used[v] = False
            placed[step] = -1
        return False

    dfs(1)
    return result


def build_c5_c5_circulant() -> list[set[int]]:
    n = 25
    diffs = {1, 4, 6, 9, 10, 11, 14, 15, 16, 19, 21, 24}
    return [{(i + d) % n for d in diffs} for i in range(n)]


def build_c5_k5() -> list[set[int]]:
    n = 25
    adj: list[set[int]] = [set() for _ in range(n)]
    for b in range(5):
        nb = (b + 1) % 5
        for x in range(5):
            u = b * 5 + x
            for y in range(5):
                if x != y:
                    adj[u].add(b * 5 + y)
                v = nb * 5 + y
                adj[u].add(v)
                adj[v].add(u)
    return adj


def build_paley_25() -> list[set[int]]:
    # F_25 = F_5[x] / (x^2 - 2), since 2 is a quadratic non-residue mod 5
    def mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
        return ((a[0] * b[0] + 2 * a[1] * b[1]) % 5, (a[0] * b[1] + a[1] * b[0]) % 5)

    elems = [(a, b) for a in range(5) for b in range(5)]
    squares = {mul(e, e) for e in elems if e != (0, 0)}
    adj: list[set[int]] = [set() for _ in range(25)]
    for i, e1 in enumerate(elems):
        for j, e2 in enumerate(elems):
            if i != j and ((e1[0] - e2[0]) % 5, (e1[1] - e2[1]) % 5) in squares:
                adj[i].add(j)
    return adj


def build_c5_empty_26() -> list[set[int]]:
    # Blob sizes (6, 5, 5, 5, 5) = 26 vertices, empty inside blobs
    sizes = [6, 5, 5, 5, 5]
    offs = [0]
    for s in sizes:
        offs.append(offs[-1] + s)
    n = offs[-1]
    adj: list[set[int]] = [set() for _ in range(n)]
    for b in range(5):
        nb = (b + 1) % 5
        for u in range(offs[b], offs[b + 1]):
            for v in range(offs[nb], offs[nb + 1]):
                adj[u].add(v)
                adj[v].add(u)
    return adj


def check_simple_undirected(adj: list[set[int]], name: str) -> int:
    n = len(adj)
    edge_sum = 0
    for i in range(n):
        if i in adj[i]:
            fail(f"{name}: self-loop at vertex {i}")
        for j in adj[i]:
            if j < 0 or j >= n:
                fail(f"{name}: invalid neighbor {j}")
            if i not in adj[j]:
                fail(f"{name}: asymmetric edge ({i},{j})")
        edge_sum += len(adj[i])
    return edge_sum // 2


def main() -> None:
    t_start = time.time()
    print("=== Independent Zero-Shared-Code Verifier for Erdos Problem #181 ===")

    # 1. Positive sanity check on Q_4 itself
    q4_adj: list[set[int]] = [set() for _ in range(16)]
    for u, v in q4_edges():
        q4_adj[u].add(v)
        q4_adj[v].add(u)
    emb_q4 = find_q4_through_vertex(q4_adj, 0)
    if emb_q4 is None:
        fail("Sanity check failed: Q_4 not detected in Q_4")
    verify_q4_embedding(q4_adj, emb_q4, "Q_4 self-check")
    print("[PASS] Sanity 1: Q_4 detected in Q_4 (32/32 edges verified).")

    # 2. Primary witness: C_5[C_5] = Cay(Z_25, {+-1, +-4, +-6, +-9, +-10, +-11})
    g25 = build_c5_c5_circulant()
    e25 = check_simple_undirected(g25, "G_25")
    degs25 = {len(row) for row in g25}
    if len(g25) != 25 or e25 != 150 or degs25 != {12}:
        fail(f"G_25 unexpected parameters: N={len(g25)}, E={e25}, degs={degs25}")

    # Verify vertex-transitivity (x -> x + 1 mod 25) and self-complementarity (x -> 2x mod 25)
    for i in range(25):
        for j in range(25):
            if i == j:
                continue
            if (((i + 1) % 25) in g25[(j + 1) % 25]) != (i in g25[j]):
                fail("G_25 failed translation automorphism check")
            if (((2 * i) % 25) in g25[(2 * j) % 25]) != (i not in g25[j]):
                fail("G_25 failed self-complementarity isomorphism x -> 2x mod 25")

    t0 = time.time()
    emb_g25 = find_q4_through_vertex(g25, 0)
    if emb_g25 is not None:
        fail(f"G_25 unexpectedly contains Q_4: {emb_g25}")
    print(f"[PASS] Primary witness G_25 = C_5[C_5]: N=25, 12-regular, self-complementary (x->2x mod 25), "
          f"0 copies of Q_4 in Red & Blue ({time.time() - t0:.2f}s).")

    # 3. Strictly verify JSON witness file matches G_25 bit-for-bit
    wit_path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "data", "witness_c5_c5_n25.json")
    if not os.path.exists(wit_path):
        fail(f"Required JSON witness file missing: {wit_path}")
    data = json.load(open(wit_path))
    mat = data.get("adjacency_matrix")
    if not isinstance(mat, list) or len(mat) != 25:
        fail("JSON witness does not have 25 rows")
    for i in range(25):
        if not isinstance(mat[i], list) or len(mat[i]) != 25:
            fail(f"JSON witness row {i} does not have 25 entries")
        for j in range(25):
            val = mat[i][j]
            if type(val) is not int or val not in (0, 1):
                fail(f"JSON witness non-binary entry at ({i},{j}): {val!r}")
            if (val == 1) != (j in g25[i]):
                fail(f"JSON witness mismatch at ({i},{j})")
    if data.get("vertices") != 25 or data.get("red_edges") != 150 or data.get("blue_edges") != 150:
        fail("JSON witness metadata mismatch")
    print("[PASS] Strictly verified data/witness_c5_c5_n25.json matches G_25 bit-for-bit.")

    # 4. Maximal blow-up witness: C_5[K_5] (25 vertices, 14-regular, 175 edges)
    c5k5 = build_c5_k5()
    ek5 = check_simple_undirected(c5k5, "C_5[K_5]")
    degsk5 = {len(row) for row in c5k5}
    if len(c5k5) != 25 or ek5 != 175 or degsk5 != {14}:
        fail(f"C_5[K_5] unexpected parameters: N={len(c5k5)}, E={ek5}, degs={degsk5}")
    # Verify vertex-transitivity of C_5[K_5]: (b, x) -> ((b+1)%5, x) and (b, (x+1)%5)
    for b in range(5):
        for x in range(5):
            u = b * 5 + x
            u_shift_b = ((b + 1) % 5) * 5 + x
            u_shift_x = b * 5 + ((x + 1) % 5)
            for b2 in range(5):
                for x2 in range(5):
                    v = b2 * 5 + x2
                    if u == v:
                        continue
                    v_shift_b = ((b2 + 1) % 5) * 5 + x2
                    v_shift_x = b2 * 5 + ((x2 + 1) % 5)
                    if (v in c5k5[u]) != (v_shift_b in c5k5[u_shift_b]):
                        fail("C_5[K_5] failed blob-shift automorphism")
                    if (v in c5k5[u]) != (v_shift_x in c5k5[u_shift_x]):
                        fail("C_5[K_5] failed intra-blob automorphism")

    t1 = time.time()
    emb_k5 = find_q4_through_vertex(c5k5, 0)
    if emb_k5 is not None:
        fail(f"C_5[K_5] unexpectedly contains Q_4: {emb_k5}")
    print(f"[PASS] Maximal blow-up C_5[K_5]: N=25, 14-regular, 175 edges, 0 copies of Q_4 ({time.time() - t1:.2f}s).")
    print("       Corollary: Complement C_5[empty_5] (125 edges) is isomorphic to a subgraph of C_5[K_5] via b -> 2b mod 5, so also Q_4-free.")

    # 5. Contrast 1: Paley graph P_25 CONTAINS Q_4
    p25 = build_paley_25()
    ep25 = check_simple_undirected(p25, "Paley P_25")
    if ep25 != 150:
        fail(f"Paley P_25 unexpected edge count {ep25}")
    emb_p25 = find_q4_through_vertex(p25, 0)
    if emb_p25 is None:
        fail("Expected Paley P_25 to contain Q_4")
    verify_q4_embedding(p25, emb_p25, "Paley P_25 Q_4 witness")
    print(f"[PASS] Contrast 1: Paley P_25 (12-regular, self-complementary) CONTAINS Q_4: {emb_p25}")

    # 6. Contrast 2: C_5[empty_(6,5,5,5,5)] on 26 vertices CONTAINS Q_4 via Hamming-weight-mod-5
    g26 = build_c5_empty_26()
    check_simple_undirected(g26, "C_5[empty_(6,5,5,5,5)]")
    # Explicit Hamming-weight-mod-5 mapping:
    # weight 2 (6 vertices) -> blob 0 (0..5)
    # weight 3 (4 vertices) -> blob 1 (6..10)
    # weight 4 (1 vertex)   -> blob 2 (11..15)
    # weight 0 (1 vertex)   -> blob 3 (16..20)
    # weight 1 (4 vertices) -> blob 4 (21..25)
    blob_for_weight = {2: 0, 3: 1, 4: 2, 0: 3, 1: 4}
    offs = [0, 6, 11, 16, 21]
    next_v = list(offs)
    ham_map = [-1] * 16
    for x in range(16):
        w = bin(x).count("1")
        b = blob_for_weight[w]
        ham_map[x] = next_v[b]
        next_v[b] += 1
    verify_q4_embedding(g26, ham_map, "C_5[empty_(6,5,5,5,5)] Hamming-weight-mod-5 Q_4")
    print(f"[PASS] Contrast 2: C_5[empty_(6,5,5,5,5)] (N=26) CONTAINS Q_4 via Hamming weight mod 5: {ham_map}")

    print(f"\nALL CHECKS PASSED in {time.time() - t_start:.2f}s. Theorem R(Q_4, Q_4) >= 26 VERIFIED.")


if __name__ == "__main__":
    main()
