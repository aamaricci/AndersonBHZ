#!/usr/bin/env python3
"""Compute the connected radial marker correlation on a periodic cell grid."""

import argparse
from pathlib import Path

import numpy as np


def read_map(path):
    """Read the three-column SciFortran splot3d format, in any row order."""
    data = np.loadtxt(path, ndmin=2)
    if data.shape[1] != 3 or not np.isfinite(data).all():
        raise ValueError(f"{path}: expected finite x, y, marker columns")
    x, ix = np.unique(data[:, 0], return_inverse=True)
    y, iy = np.unique(data[:, 1], return_inverse=True)
    axes = (x, y)
    if any(not np.all(np.diff(axis) == 1) for axis in axes):
        raise ValueError(f"{path}: expected a unit-spaced BHZ grid")
    if data.shape[0] != x.size * y.size:
        raise ValueError(f"{path}: expected one value for every grid site")
    if np.unique(ix * y.size + iy).size != data.shape[0]:
        raise ValueError(f"{path}: duplicate grid sites")
    marker = np.empty((x.size, y.size))
    marker[ix, iy] = data[:, 2]
    return marker, axes


def radial_shells(shape, max_radius=None, lattice="square"):
    """Group minimum-image displacements by exact squared distance."""
    if max_radius is None:
        max_radius = min(shape) / 2
    if not np.isfinite(max_radius) or max_radius < 0:
        raise ValueError("maximum radius must be finite and nonnegative")
    nx, ny = shape
    dx, dy = np.arange(nx), np.arange(ny)
    if lattice == "square":
        dx, dy = np.minimum(dx, nx - dx), np.minimum(dy, ny - dy)
        squared = dx[:, None] ** 2 + dy[None, :] ** 2
    elif lattice == "km":
        if nx != ny:
            raise ValueError("KM requires equal primitive periods")
        # Primitive vectors enclose 60 degrees. The nearest image
        # can differ from independent wrapping along each axis.
        squared = np.minimum.reduce([
            x*x + x*y + y*y
            for x in (dx[:, None], dx[:, None] - nx)
            for y in (dy[None, :], dy[None, :] - ny)
        ])
    else:
        raise ValueError("unknown lattice")
    keep = np.sqrt(squared) <= max_radius
    distances, shell, counts = np.unique(
        squared[keep], return_inverse=True, return_counts=True)
    return np.sqrt(distances), keep, shell, counts


def radial_correlation(paths, max_radius=None, centering="sample", lattice="square"):
    """Return radii, ensemble-connected G(R), and shell multiplicities.

    All input maps must describe independent seeds of one physical point
    on the same periodic grid. Each map is scaled by its spatial standard
    deviation. With centering="sample" its spatial mean is subtracted
    before the ensemble average (G(0)=1, as in the published disorder
    curves). With centering="ensemble", only the ensemble mean of the
    scaled marker is subtracted, retaining the seed-to-seed uniform mode.
    """
    paths = [Path(path).resolve() for path in paths]
    if not paths or len(paths) != len(set(paths)):
        raise ValueError("supply one or more distinct seed maps")
    if centering not in ("sample", "ensemble"):
        raise ValueError("centering must be 'sample' or 'ensemble'")
    ensemble_mean = ensemble_m2 = 0.0
    for nseed, path in enumerate(paths, start=1):
        marker, axes = read_map(path)
        if nseed == 1:
            grid = axes
            radius, keep, shell, counts = radial_shells(
                marker.shape, max_radius, lattice)
            correlation = np.zeros_like(radius)
        elif any(not np.array_equal(a, b) for a, b in zip(axes, grid)):
            raise ValueError(f"{path}: grid differs from the first map")

        # Separate the spatial mean before the FFT. Restore its
        # connected contribution as a variance across seeds.
        origin = marker.flat[0]
        centered = marker - origin
        relative_mean = centered.mean()
        centered -= relative_mean
        sigma = np.sqrt(np.mean(centered**2))
        if not np.isfinite(sigma) or sigma == 0:
            raise ValueError(f"{path}: spatial variance is zero or invalid")
        if centering == "ensemble":
            scaled_mean = (origin + relative_mean) / sigma
            delta = scaled_mean - ensemble_mean
            ensemble_mean += delta / nseed
            ensemble_m2 += delta * (scaled_mean - ensemble_mean)

        modes = np.fft.rfft2(centered / sigma)
        covariance = np.fft.irfft2(
            abs(modes)**2, s=marker.shape, axes=(0, 1)) / marker.size
        radial = np.bincount(shell, weights=covariance[keep]) / counts
        correlation += (radial - correlation) / nseed

    return radius, correlation + ensemble_m2 / nseed, counts


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("maps", nargs="+", type=Path,
                        help="one x y marker file per seed at fixed M,W,L")
    parser.add_argument("--lattice", choices=("square", "km"), default="square",
                        help="cell metric in primitive lattice units")
    parser.add_argument("--max-radius", type=float,
                        help="maximum R in lattice spacings (default Lmin/2)")
    parser.add_argument("--centering", choices=("sample", "ensemble"),
                        default="sample",
                        help="mean subtraction convention (default sample)")
    parser.add_argument("-o", "--output", required=True, type=Path,
                        help="path to a new output file")
    args = parser.parse_args()
    try:
        radius, values, counts = radial_correlation(
            args.maps, args.max_radius, args.centering, args.lattice)
        with args.output.open("x") as stream:
            stream.write(f"# PBC, seedwise sigma; centering {args.centering}\n")
            if args.lattice == "km":
                stream.write("# KM cell distances in primitive lattice units\n")
            stream.write(f"# seeds {len(args.maps)}\n")
            stream.write("# 1.R 2.G 3.shell_multiplicity\n")
            for r, value, count in zip(radius, values, counts):
                stream.write(f"{r:.16e} {value:.16e} {count:d}\n")
    except (OSError, ValueError) as error:
        parser.exit(1, f"{parser.prog}: {error}\n")


if __name__ == "__main__":
    main()
