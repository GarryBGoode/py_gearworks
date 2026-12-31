"""Output of engine gears: spline fit and CAD solids.

Modules:

- spline: kernel-neutral rational Bezier data of a Gear (WidthSampling, fit_gear).
- bezier_surface: the loft through the fitted slices.
- cad: build123d / OCP solids from that data.
- shapes: fast builders for wires, faces and solids.
- animation: moves the gears of a pair or planetary set in ocp_vscode.
"""
