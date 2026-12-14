import os

BIT = [1 << i for i in range(40)]


def alpha(adj, mask):
    # Maximum independent set size; the answer is N - alpha.
    # First reduce: a vertex of degree <= 1, and a degree-2 vertex whose
    # neighbours are adjacent, each belong to some maximum independent
    # set, so take them and delete their closed neighbourhoods.
    taken = 0
    while True:
        low = 0
        m = mask
        while m:
            b = m & -m
            m ^= b
            nb = adj[b.bit_length() - 1] & mask
            d = nb.bit_count()
            if d <= 1:
                low |= b
            elif d == 2:
                a = nb & -nb
                if adj[a.bit_length() - 1] & (nb ^ a):
                    low |= b
        if not low:
            break
        m = low & mask
        while m:
            b = m & -m
            m ^= b
            if b & mask:
                taken += 1
                mask &= ~(b | adj[b.bit_length() - 1])
        if not mask:
            return taken
    # On the kernel, a maximum independent set is a maximum clique of
    # the complement graph: branch and bound with a greedy colouring
    # bound (Tomita-style MCQ over bitmasks).
    hadj = [mask & ~adj[v] & ~BIT[v] for v in range(len(adj))]
    best = 0

    def expand(cand, depth):
        nonlocal best
        verts = []
        bounds = []
        p = cand
        color = 0
        while p:
            color += 1
            avail = p
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                verts.append(v)
                bounds.append(color)
                p &= ~b
                avail &= ~(b | hadj[v])
        for i in range(len(verts) - 1, -1, -1):
            if depth + bounds[i] <= best:
                return
            v = verts[i]
            new = cand & hadj[v]
            if new:
                expand(new, depth + 1)
            elif depth + 1 > best:
                best = depth + 1
            cand &= ~BIT[v]

    expand(mask, 0)
    return taken + best


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = os.listdir(in_dir)[0]
    with open(os.path.join(in_dir, name), "rb") as f:
        nums = list(map(int, f.read().split()))
    out = []
    i = 1
    bit = BIT
    for _ in range(nums[0]):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        out.append(str(n - alpha(adj, (1 << n) - 1)))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(out) + "\n")


main()
