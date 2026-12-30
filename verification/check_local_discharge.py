"""Exact one-spin back action with ideal pointer arithmetic. NumPy required."""
import numpy as np
from math import comb


def binomial(m, p):
    return np.array([comb(m, j)*p**j*(1-p)**(m-j) for j in range(m+1)])


def one_spin(m, length, u, r, axis):
    # Cyclically permute coordinates to analyze a Z-counted target.
    x, y, z = np.roll(u, 2-axis)
    f = np.sqrt(2/length)*np.sin(2*np.pi*np.arange(length)/length)
    a, b = np.r_[f, 0], np.r_[0, f]
    assert np.isclose(a @ b, np.cos(2*np.pi/length))
    px = np.convolve(binomial(m, (1-r*x)/2), f**2)
    py = np.convolve(binomial(m, (1-r*y)/2), f**2)
    background = binomial(m-1, (1-r*z)/2)
    upper = (1+r*z)/2 * np.convolve(background, a*a)
    lower = (1-r*z)/2 * np.convolve(background, b*b)
    coherence = np.convolve(background, a*b)
    assert np.isclose((upper + lower).sum(), 1.)
    grid = (1-2*np.arange(len(px))/m)/r
    vx, vy, vz = np.meshgrid(grid, grid, grid, indexing="ij", sparse=True)
    norm = np.sqrt(vx*vx + vy*vy + vz*vz)
    dot = r * (vx*x + vy*y) * coherence + vz * (upper - lower)
    aligned = np.divide(dot, norm, out=np.zeros_like(dot), where=norm > 0)
    aligned[norm == 0] = np.broadcast_to(upper-lower, norm.shape)[norm == 0]
    return (1 - np.einsum("i,j,ijk->", px, py, aligned))/2


if __name__ == "__main__":
    u = np.array([2., -3., 5.]) / np.sqrt(38.)
    r = .7
    q = (1-r)/2
    assert (1-q)**2 + q*q > .5
    for m, length in [(8, 8), (32, 16), (128, 32)]:
        gap = m * sum(one_spin(m, length, u, r, axis)-q for axis in range(3))
        assert 0 <= gap <= 3*m*(1-q)
        print("data spins, total excess ignoring the charged header", 3*m, gap)
