"""
MIM-Width 1 Decision Algorithm

Determines whether a given graph has mim-width <= 1.
If yes, outputs a witness rooted binary decomposition tree.

Usage: python mim_width.py <input_file>

Input format:
  Line 1: n m
  Following m lines: u v (1-indexed)
"""

import sys


def read_graph(filename):
    """Read a graph from edge-list file format.

    Returns (n, adj) where adj[v] is a bitmask of neighbors of v.
    """
    with open(filename) as f:
        lines = f.read().split('\n')
    tokens = lines[0].split()
    n, m = int(tokens[0]), int(tokens[1])
    adj = [0] * n
    for i in range(1, m + 1):
        parts = lines[i].split()
        u, v = int(parts[0]) - 1, int(parts[1]) - 1
        adj[u] |= 1 << v
        adj[v] |= 1 << u
    return n, adj


def find_induced_2k2_pairs(n, adj):
    """Find all induced 2K2 pairs (pairs of edges forming an induced matching of size 2).

    Returns list of (mask_e1, mask_e2) where each mask has exactly 2 bits set,
    representing the endpoints of each edge. The 4 vertices induce exactly 2 edges.
    """
    # Collect all edges
    edges = []
    for u in range(n):
        for v in range(u + 1, n):
            if adj[u] & (1 << v):
                edges.append((u, v))

    pairs = []
    for i in range(len(edges)):
        a, b = edges[i]
        for j in range(i + 1, len(edges)):
            c, d = edges[j]
            # Check 4 vertices are distinct
            if a == c or a == d or b == c or b == d:
                continue
            # Check no additional edges among {a, b, c, d}
            # edges[i] = (a,b), edges[j] = (c,d) are present
            # Need: no edge (a,c), (a,d), (b,c), (b,d)
            if adj[a] & (1 << c):
                continue
            if adj[a] & (1 << d):
                continue
            if adj[b] & (1 << c):
                continue
            if adj[b] & (1 << d):
                continue
            # This is an induced 2K2
            pairs.append((a, b, c, d))
    return pairs


def compute_valid(n, adj, pairs_2k2):
    """Compute valid[S] for all subsets S.

    valid[S] = True iff mim(S, V\\S) <= 1, i.e., no induced 2K2 has both edges
    crossing the cut (S, V\\S).
    """
    size = 1 << n
    valid = [True] * size

    for a, b, c, d in pairs_2k2:
        # Edge (a,b) crosses cut (S, V\S) iff exactly one of a,b is in S
        # Edge (c,d) crosses cut (S, V\S) iff exactly one of c,d is in S
        # We need to mark all S where BOTH edges cross as invalid.
        #
        # For edge (a,b) to cross: (a in S) xor (b in S)
        # For edge (c,d) to cross: (c in S) xor (d in S)
        #
        # Enumerate via bitmask: for each assignment of {a,b,c,d} to S/V\S
        # that makes both edges cross, mark all extensions as invalid.
        #
        # Both edges cross when:
        #   a in S, b not in S, c in S, d not in S  => mask has a,c set; b,d not set
        #   a in S, b not in S, c not in S, d in S  => mask has a,d set; b,c not set
        #   a not in S, b in S, c in S, d not in S  => mask has b,c set; a,d not set
        #   a not in S, b in S, c not in S, d in S  => mask has b,d set; a,c not set
        #
        # For each case, iterate over supersets of the "in" bits that don't include "out" bits.
        ma, mb, mc, md = 1 << a, 1 << b, 1 << c, 1 << d
        four_mask = ma | mb | mc | md
        # The "free" bits are all bits except {a,b,c,d}
        free_mask = (size - 1) ^ four_mask

        cases = [
            (ma | mc, mb | md),  # a,c in S; b,d out
            (ma | md, mb | mc),  # a,d in S; b,c out
            (mb | mc, ma | md),  # b,c in S; a,d out
            (mb | md, ma | mc),  # b,d in S; a,c out
        ]

        for fixed_in, fixed_out in cases:
            # Enumerate all subsets of free_mask, combine with fixed_in
            sub = free_mask
            while True:
                valid[fixed_in | sub] = False
                if sub == 0:
                    break
                sub = (sub - 1) & free_mask

    return valid


def solve(n, valid):
    """Subset DP to determine if a mim-width <= 1 decomposition tree exists.

    Returns (can_decompose_V, witness) where witness[S] = (S1, S2) for reconstruction.
    """
    size = 1 << n
    full = size - 1

    can_decompose = [False] * size
    good_child = [False] * size
    witness = [None] * size

    # Base case: singletons
    for v in range(n):
        mask = 1 << v
        can_decompose[mask] = True
        good_child[mask] = valid[mask]

    # Process subsets in order of increasing size
    # We need to enumerate subsets by size
    for s in range(size):
        if bin(s).count('1') < 2:
            continue

        # Try to split S into S1, S2 where both are good_child
        # Fix the lowest set bit in S1 to break symmetry
        lowest = s & (-s)
        # Enumerate proper non-empty subsets of S that contain lowest
        rest = s ^ lowest  # S without the lowest bit
        if rest == 0:
            continue

        # Enumerate subsets of rest (including empty set)
        sub = rest
        while True:
            s1 = sub | lowest
            s2 = s ^ s1
            if s2 > 0 and good_child[s1] and good_child[s2]:
                can_decompose[s] = True
                witness[s] = (s1, s2)
                break
            if sub == 0:
                break
            sub = (sub - 1) & rest

        good_child[s] = valid[s] and can_decompose[s]

    return can_decompose[full], witness


def reconstruct_tree(S, witness, n):
    """Reconstruct the decomposition tree from witness data.

    Returns a nested structure: either a leaf (vertex number, 1-indexed)
    or a tuple (vertex_set, left_subtree, right_subtree).
    """
    if bin(S).count('1') == 1:
        # Leaf: find the vertex
        v = S.bit_length() - 1
        return v + 1  # 1-indexed

    s1, s2 = witness[S]
    left = reconstruct_tree(s1, witness, n)
    right = reconstruct_tree(s2, witness, n)
    return (bitmask_to_set(S, n), left, right)


def bitmask_to_set(mask, n):
    """Convert a bitmask to a sorted list of 1-indexed vertices."""
    return [v + 1 for v in range(n) if mask & (1 << v)]


def print_tree(tree, indent=0):
    """Print the decomposition tree in a readable text format."""
    prefix = "  " * indent
    if isinstance(tree, int):
        print(f"{prefix}Leaf({tree})")
    else:
        vset, left, right = tree
        print(f"{prefix}Node({{{', '.join(map(str, vset))}}})")
        print_tree(left, indent + 1)
        print_tree(right, indent + 1)


def verify_tree(tree, n, adj):
    """Verify that every cut in the decomposition tree has mim <= 1.

    Returns (is_valid, leaf_set_bitmask).
    """
    full = (1 << n) - 1
    if isinstance(tree, int):
        return True, 1 << (tree - 1)

    _, left, right = tree
    valid_l, mask_l = verify_tree(left, n, adj)
    valid_r, mask_r = verify_tree(right, n, adj)

    if not valid_l or not valid_r:
        return False, mask_l | mask_r

    S = mask_l | mask_r
    # Check mim(S, V\S) <= 1 by looking for induced 2-matching
    comp = full ^ S
    # Collect cross edges
    cross_edges = []
    for u in range(n):
        if not (S & (1 << u)):
            continue
        neighbors_in_comp = adj[u] & comp
        v = 0
        tmp = neighbors_in_comp
        while tmp:
            v = (tmp & (-tmp)).bit_length() - 1
            cross_edges.append((u, v))
            tmp &= tmp - 1

    # Check all pairs of cross edges for induced 2K2
    for i in range(len(cross_edges)):
        a, b = cross_edges[i]
        for j in range(i + 1, len(cross_edges)):
            c, d = cross_edges[j]
            if a == c or a == d or b == c or b == d:
                continue
            if not (adj[a] & (1 << c)) and not (adj[a] & (1 << d)) and \
               not (adj[b] & (1 << c)) and not (adj[b] & (1 << d)):
                print(f"  Verification FAILED: induced 2K2 found at cut {bitmask_to_set(S, n)}")
                print(f"    edges ({a+1},{b+1}) and ({c+1},{d+1})")
                return False, S

    # Also verify cuts from subtrees
    return True, S


def main():
    if len(sys.argv) < 2:
        print("Usage: python mim_width.py <input_file>")
        sys.exit(1)

    filename = sys.argv[1]
    n, adj = read_graph(filename)
    print(f"Graph: n={n}, edges={sum(bin(a).count('1') for a in adj) // 2}")

    pairs_2k2 = find_induced_2k2_pairs(n, adj)
    print(f"Induced 2K2 pairs: {len(pairs_2k2)}")

    valid = compute_valid(n, adj, pairs_2k2)
    result, witness = solve(n, valid)

    if result:
        print("Yes: mim-width <= 1")
        full = (1 << n) - 1
        tree = reconstruct_tree(full, witness, n)
        print("\nDecomposition tree:")
        print_tree(tree)

        # Verify
        print("\nVerifying decomposition tree...")
        ok, _ = verify_tree(tree, n, adj)
        if ok:
            print("Verification passed: all cuts have mim <= 1")
        else:
            print("Verification FAILED!")
    else:
        print("No: mim-width > 1")


if __name__ == "__main__":
    main()
