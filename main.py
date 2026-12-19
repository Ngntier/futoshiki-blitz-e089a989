import os
import sys

sys.setrecursionlimit(10000)


def solve_one(n, givens, cons):
    m = n * n
    full = (1 << n) - 1
    peers = []
    for i in range(m):
        r, c = divmod(i, n)
        ps = [r * n + k for k in range(n) if k != c]
        ps += [k * n + c for k in range(n) if k != r]
        peers.append(ps)
    # less[i]: cells that must be greater than i ; greater[i]: cells that must be smaller than i
    less = [[] for _ in range(m)]
    greater = [[] for _ in range(m)]
    for a, b in cons:
        less[a].append(b)
        greater[b].append(a)
    degree = [len(less[i]) + len(greater[i]) for i in range(m)]
    units = [[r * n + c for c in range(n)] for r in range(n)]
    units += [[r * n + c for r in range(n)] for c in range(n)]

    def propagate(dom, stack):
        # stack holds cells whose domain just shrank (or all cells initially)
        inq = bytearray(m)
        for i in stack:
            inq[i] = 1
        while True:
          while stack:
            i = stack.pop()
            inq[i] = 0
            d = dom[i]
            if d == 0:
                return False
            if d & (d - 1) == 0:
                # singleton: eliminate from row/col peers
                nd_bit = ~d
                for p in peers[i]:
                    pd = dom[p]
                    if pd & d:
                        nd = pd & nd_bit
                        if nd == 0:
                            return False
                        dom[p] = nd
                        if not inq[p]:
                            inq[p] = 1
                            stack.append(p)
            # inequality bounds: i < b  =>  b >= min(i)+1 ; a < i => a <= max(i)-1
            if less[i]:
                lo = (d & -d).bit_length()  # min value in domain
                keep = full ^ ((1 << lo) - 1)  # values > lo
                for b in less[i]:
                    bd = dom[b]
                    nd = bd & keep
                    if nd != bd:
                        if nd == 0:
                            return False
                        dom[b] = nd
                        if not inq[b]:
                            inq[b] = 1
                            stack.append(b)
            if greater[i]:
                hi = d.bit_length()  # max value in domain
                keep = (1 << (hi - 1)) - 1  # values < hi
                for a in greater[i]:
                    ad = dom[a]
                    nd = ad & keep
                    if nd != ad:
                        if nd == 0:
                            return False
                        dom[a] = nd
                        if not inq[a]:
                            inq[a] = 1
                            stack.append(a)
          # hidden singles: a value fitting in exactly one cell of a row/col goes there
          changed = False
          for unit in units:
              once = 0
              twice = 0
              for i in unit:
                  d = dom[i]
                  twice |= once & d
                  once |= d
              if once != full:
                  return False
              hidden = once & ~twice
              while hidden:
                  bit = hidden & -hidden
                  hidden ^= bit
                  for i in unit:
                      if dom[i] & bit:
                          if dom[i] != bit:
                              if dom[i] & (dom[i] - 1) == 0:
                                  return False
                              dom[i] = bit
                              changed = True
                              if not inq[i]:
                                  inq[i] = 1
                                  stack.append(i)
                          break
          if not changed:
              return True

    def search(dom):
        # pick MRV cell, tie-break by inequality degree
        best = -1
        best_cnt = n + 1
        best_deg = -1
        for i in range(m):
            d = dom[i]
            cnt = d.bit_count()
            if cnt > 1 and (cnt < best_cnt or (cnt == best_cnt and degree[i] > best_deg)):
                best = i
                best_cnt = cnt
                best_deg = degree[i]
        if best < 0:
            return dom
        d = dom[best]
        while d:
            bit = d & -d
            d ^= bit
            nd = dom[:]
            nd[best] = bit
            if propagate(nd, [best]):
                r = search(nd)
                if r is not None:
                    return r
        return None

    dom = [full] * m
    for i, v in enumerate(givens):
        if v:
            dom[i] = 1 << (v - 1)
    if not propagate(dom, list(range(m))):
        return None
    sol = search(dom)
    return [d.bit_length() for d in sol]


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = None
    for fn in sorted(os.listdir(in_dir)):
        if fn.endswith(".in"):
            name = fn
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as f:
        data = list(map(int, f.read().split()))
    pos = 0
    t = data[pos]
    pos += 1
    out_lines = []
    for _ in range(t):
        n = data[pos]
        k = data[pos + 1]
        pos += 2
        m = n * n
        givens = data[pos:pos + m]
        pos += m
        cons = []
        for _ in range(k):
            r1, c1, r2, c2 = data[pos], data[pos + 1], data[pos + 2], data[pos + 3]
            pos += 4
            cons.append((r1 * n + c1, r2 * n + c2))
        sol = solve_one(n, givens, cons)
        for r in range(n):
            out_lines.append(" ".join(map(str, sol[r * n:(r + 1) * n])))
    os.makedirs(out_dir, exist_ok=True)
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as f:
        f.write("\n".join(out_lines) + "\n")


if __name__ == "__main__":
    main()
