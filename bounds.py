"""Independent decimal evaluation of (1), (10) and the earlier cap.

Numbers are rounded illustrations. The inequalities in proof.md are analytic.
"""
from decimal import Decimal as D, localcontext


def caps(d):
    """Return three upper bounds on d**(3/2) times the potential QFI excess."""
    if type(d) is not int or d < 2:
        raise ValueError("the common dimension must be an integer >= 2")
    s = D(d).sqrt()
    h = 1 + s
    T = (1 + s + s*s).sqrt()
    w0 = 1/(h+T)**2
    b = D(1)/12
    zero = D(0)

    def difference(w):
        return 2*(b+h*h*w).sqrt() - (1+b*(1+1/h)+s*w)

    low, high = zero, w0
    assert difference(low) < 0 < difference(high)
    for _ in range(220):
        mid = (low+high)/2
        if difference(mid) < 0:
            low = mid
        else:
            high = mid
    w = (low+high)/2
    assert 0 < w < w0 and abs(difference(w)) < D('1e-60')
    direct = ((T-1)/s)**2 - s/h
    assert abs(direct/(w0/h)-1) < D('1e-44')
    A, B = 1+8/s, D(5)/(2*h)
    k = 16*s**3
    return k*w0/h, k*w/h, k*(A+B)**2/(4*A*(1+A)*h*h*s)


if __name__ == "__main__":
    with localcontext() as ctx:
        ctx.prec = 100
        print("d                  Yu        root    filtered       best")
        for d in (2, 3, 4, 9, 16, 25, 100, 1000, 10000, 10**12, 10**20):
            old, root, filtered = caps(d)
            print(f"{d:>10} {old:11.7f} {root:11.7f} {filtered:11.7f}"
                  f" {min(root, filtered):11.7f}")
        assert abs(old-4) < D('1e-7')
        assert abs(root-D(121)/36) < D('1e-7')
        assert abs(filtered-2) < D('1e-7')
        print("Checks passed.")
