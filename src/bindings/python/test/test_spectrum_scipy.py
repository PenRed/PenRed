#!/usr/bin/env python3
"""Randomized spectrum tests against SciPy's multilinear interpolation."""

import unittest

import numpy as np
from scipy.interpolate import RegularGridInterpolator

from pyPenred import data


REPETITIONS = 30


def _make_case(dimension, variable, rng):
    shape = tuple(rng.integers(3, 5, size=dimension))
    coordinates = []
    info = []
    for axis, bins in enumerate(shape):
        if variable:
            edges = np.concatenate(
                ([0.0], np.cumsum(rng.uniform(0.5, 2.0, size=bins)))
            )
            coordinates.append(edges[:-1])
            info.append((edges.tolist(), "axis{}".format(axis)))
        else:
            lower = rng.uniform(-3.0, 3.0)
            width = rng.uniform(0.5, 2.0)
            coordinates.append(lower + width * np.arange(bins))
            info.append(
                (float(lower), float(lower + width * bins), "axis{}".format(axis))
            )
    values = rng.normal(size=shape)
    sigma = rng.uniform(0.05, 0.8, size=shape)
    class_name = (
        "variableResults{}D".format(dimension)
        if variable
        else "results{}D".format(dimension)
    )
    result = getattr(data, class_name)()
    result.fill(values, sigma, info, "value")
    return result, values, coordinates


def _scipy_reference(values, coordinates, extracted_axes, positions):
    dimension = values.ndim
    extracted_axes = tuple(extracted_axes)
    fixed_axes = tuple(axis for axis in range(dimension) if axis not in extracted_axes)
    internal_to_numpy = lambda axis: dimension - 1 - axis
    numpy_extracted_axes = tuple(
        internal_to_numpy(axis) for axis in reversed(extracted_axes)
    )
    fixed_positions = {
        internal_to_numpy(axis): position
        for axis, position in zip(fixed_axes, positions)
    }
    interpolator = RegularGridInterpolator(
        coordinates,
        values,
        bounds_error=False,
        fill_value=None,
    )
    output_shape = tuple(values.shape[axis] for axis in numpy_extracted_axes)
    output_indices = np.indices(output_shape)
    points = np.empty((int(np.prod(output_shape)), dimension))
    for numpy_axis in range(dimension):
        if numpy_axis in numpy_extracted_axes:
            output_axis = numpy_extracted_axes.index(numpy_axis)
            points[:, numpy_axis] = coordinates[numpy_axis][
                output_indices[output_axis].ravel()
            ]
        else:
            position = fixed_positions[numpy_axis]
            points[:, numpy_axis] = np.clip(
                position, coordinates[numpy_axis][0], coordinates[numpy_axis][-1]
            )
    return interpolator(points).reshape(output_shape)


def _print_sample_table(
    title, values, coordinates, extracted_axes, positions, actual, expected
):
    dimension = values.ndim
    extracted_axes = tuple(extracted_axes)
    fixed_axes = tuple(axis for axis in range(dimension) if axis not in extracted_axes)
    numpy_extracted_axes = tuple(
        dimension - 1 - axis for axis in reversed(extracted_axes)
    )
    sample_count = min(10, actual.size)
    sample_indices = np.linspace(
        0, actual.size - 1, sample_count, dtype=int
    )

    print("\n{}".format(title))
    print("C++ point                 NumPy point               pyPenred       SciPy       difference")
    print("-" * 95)
    for flat_index in sample_indices:
        output_index = np.unravel_index(flat_index, actual.shape)
        cpp_point = [None] * dimension
        for output_axis, numpy_axis in enumerate(numpy_extracted_axes):
            internal_axis = dimension - 1 - numpy_axis
            cpp_point[internal_axis] = coordinates[numpy_axis][
                output_index[output_axis]
            ]
        for axis, position in zip(fixed_axes, positions):
            cpp_point[axis] = position
        numpy_point = list(reversed(cpp_point))
        py_value = actual.flat[flat_index]
        scipy_value = expected.flat[flat_index]
        print(
            "{!s:25} {!s:25} {:12.6g} {:12.6g} {:12.6g}".format(
                np.array2string(np.asarray(cpp_point), precision=4),
                np.array2string(np.asarray(numpy_point), precision=4),
                py_value,
                scipy_value,
                py_value - scipy_value,
            )
        )


class SpectrumSciPyTests(unittest.TestCase):
    def test_2d_to_1d_matches_scipy(self):
        rng = np.random.default_rng(7002)
        values = rng.normal(size=(3, 4))
        coordinates = [
            np.array([0.0, 1.0, 2.0]),
            np.array([10.0, 11.0, 12.0, 13.0]),
        ]
        result = data.results2D()
        result.fill(
            values,
            np.ones_like(values),
            [(0.0, 3.0, "y"), (10.0, 14.0, "x")],
        )

        extracted_axes = [0]
        positions_to_test = [
            [float(rng.uniform(-1.0, 3.0))] for _ in range(3)
        ]
        for case_index, positions in enumerate(positions_to_test):
            with self.subTest(positions=positions):
                expected = _scipy_reference(
                    values, coordinates, extracted_axes, positions
                )
                actual = result.extractSpectrum1D(0, positions).data()[0]
                np.testing.assert_allclose(actual, expected)
                if case_index == 1:
                    _print_sample_table(
                        "2D -> 1D (interior position)",
                        values,
                        coordinates,
                        extracted_axes,
                        positions,
                        actual,
                        expected,
                    )

    def test_3d_to_2d_matches_scipy(self):
        rng = np.random.default_rng(7003)
        values = rng.normal(size=(3, 4, 5))
        coordinates = [
            np.array([0.0, 1.0, 2.0]),
            np.array([10.0, 11.0, 12.0, 13.0]),
            np.array([20.0, 21.0, 22.0, 23.0, 24.0]),
        ]
        result = data.results3D()
        result.fill(
            values,
            np.ones_like(values),
            [
                (0.0, 3.0, "z"),
                (10.0, 14.0, "y"),
                (20.0, 25.0, "x"),
            ],
        )

        extracted_axes = [2, 0]
        positions_to_test = [
            [float(rng.uniform(9.0, 15.0))] for _ in range(3)
        ]
        for case_index, positions in enumerate(positions_to_test):
            with self.subTest(positions=positions):
                expected = _scipy_reference(
                    values, coordinates, extracted_axes, positions
                )
                actual = result.extractSpectrum2D(
                    extracted_axes, positions
                ).data()[0]
                np.testing.assert_allclose(actual, expected)
                if case_index == 1:
                    _print_sample_table(
                        "3D -> 2D (interior position)",
                        values,
                        coordinates,
                        extracted_axes,
                        positions,
                        actual,
                        expected,
                    )

    def test_4d_to_2d_matches_scipy(self):
        rng = np.random.default_rng(7004)
        values = rng.normal(size=(3, 4, 3, 4))
        coordinates = [
            np.array([0.0, 1.0, 2.0]),
            np.array([10.0, 11.0, 12.0, 13.0]),
            np.array([20.0, 21.0, 22.0]),
            np.array([30.0, 31.0, 32.0, 33.0]),
        ]
        result = data.results4D()
        result.fill(
            values,
            np.ones_like(values),
            [
                (0.0, 3.0, "a"),
                (10.0, 14.0, "b"),
                (20.0, 23.0, "c"),
                (30.0, 34.0, "d"),
            ],
        )

        extracted_axes = [3, 1]
        positions_to_test = [
            [float(rng.uniform(29.0, 35.0)), float(rng.uniform(9.0, 15.0))]
            for _ in range(3)
        ]
        for case_index, positions in enumerate(positions_to_test):
            with self.subTest(positions=positions):
                expected = _scipy_reference(
                    values, coordinates, extracted_axes, positions
                )
                actual = result.extractSpectrum2D(
                    extracted_axes, positions
                ).data()[0]
                np.testing.assert_allclose(actual, expected)
                if case_index == 1:
                    _print_sample_table(
                        "4D -> 2D (interior positions)",
                        values,
                        coordinates,
                        extracted_axes,
                        positions,
                        actual,
                        expected,
                    )

    def test_4d_to_3d_matches_scipy(self):
        rng = np.random.default_rng(7005)
        values = rng.normal(size=(3, 4, 3, 4))
        coordinates = [
            np.array([0.5, 1.5, 2.5]),
            np.array([10.1, 11.1, 12.1, 13.1]),
            np.array([20.0, 21.0, 22.0]),
            np.array([30.0, 31.0, 32.0, 33.0]),
        ]
        result = data.results4D()
        result.fill(
            values,
            np.ones_like(values),
            [
                (0.5, 3.5, "a"),
                (10.1, 14.1, "b"),
                (20.0, 23.0, "c"),
                (30.0, 34.0, "d"),
            ],
        )

        extracted_axes = [2, 0, 3]
        positions_to_test = [
            [float(rng.uniform(19.0, 24.0))] for _ in range(3)
        ]
        for case_index, positions in enumerate(positions_to_test):
            with self.subTest(positions=positions):
                expected = _scipy_reference(
                    values, coordinates, extracted_axes, positions
                )
                actual = result.extractSpectrum3D(
                    extracted_axes, positions
                ).data()[0]
                np.testing.assert_allclose(actual, expected)
                if case_index == 1:
                    _print_sample_table(
                        "4D -> 3D (interior position)",
                        values,
                        coordinates,
                        extracted_axes,
                        positions,
                        actual,
                        expected,
                    )

    def test_5d_to_3d_matches_scipy(self):
        rng = np.random.default_rng(7006)
        values = rng.normal(size=(3, 3, 4, 3, 4))
        coordinates = [
            np.array([0.0, 1.0, 2.0]),
            np.array([10.0, 11.0, 12.0]),
            np.array([20.0, 21.0, 22.0, 23.0]),
            np.array([30.0, 31.0, 32.0]),
            np.array([40.0, 41.0, 42.0, 43.0]),
        ]
        result = data.results5D()
        result.fill(
            values,
            np.ones_like(values),
            [
                (0.0, 3.0, "a"),
                (10.0, 13.0, "b"),
                (20.0, 24.0, "c"),
                (30.0, 33.0, "d"),
                (40.0, 44.0, "e"),
            ],
        )

        extracted_axes = [4, 1, 3]
        positions_to_test = [
            [float(rng.uniform(39.0, 45.0)), float(rng.uniform(19.0, 25.0))]
            for _ in range(3)
        ]
        for case_index, positions in enumerate(positions_to_test):
            with self.subTest(positions=positions):
                expected = _scipy_reference(
                    values, coordinates, extracted_axes, positions
                )
                actual = result.extractSpectrum3D(
                    extracted_axes, positions
                ).data()[0]
                np.testing.assert_allclose(actual, expected)
                if case_index == 1:
                    _print_sample_table(
                        "5D -> 3D (interior positions)",
                        values,
                        coordinates,
                        extracted_axes,
                        positions,
                        actual,
                        expected,
                    )

    def test_5d_to_4d_matches_scipy(self):
        rng = np.random.default_rng(7007)
        values = rng.normal(size=(3, 3, 4, 3, 4))
        coordinates = [
            np.array([0.0, 1.0, 2.0]),
            np.array([10.0, 11.0, 12.0]),
            np.array([20.0, 21.0, 22.0, 23.0]),
            np.array([30.0, 31.0, 32.0]),
            np.array([40.0, 41.0, 42.0, 43.0]),
        ]
        result = data.results5D()
        result.fill(
            values,
            np.ones_like(values),
            [
                (0.0, 3.0, "a"),
                (10.0, 13.0, "b"),
                (20.0, 24.0, "c"),
                (30.0, 33.0, "d"),
                (40.0, 44.0, "e"),
            ],
        )

        extracted_axes = [3, 0, 4, 1]
        positions_to_test = [
            [float(rng.uniform(19.0, 25.0))] for _ in range(3)
        ]
        for case_index, positions in enumerate(positions_to_test):
            with self.subTest(positions=positions):
                expected = _scipy_reference(
                    values, coordinates, extracted_axes, positions
                )
                actual = result.extractSpectrum4D(
                    extracted_axes, positions
                ).data()[0]
                np.testing.assert_allclose(actual, expected)
                if case_index == 1:
                    _print_sample_table(
                        "5D -> 4D (interior position)",
                        values,
                        coordinates,
                        extracted_axes,
                        positions,
                        actual,
                        expected,
                    )

    def test_4d_variable_grid_to_2d_matches_scipy(self):
        rng = np.random.default_rng(7008)
        values = rng.normal(size=(3, 4, 3, 4))
        edges = [
            np.array([-1.3, 1.2, 3.0, 6.42]),
            np.array([-5.23, 11.19, 13.32, 16.543, 20.5]),
            np.array([20.0, 21.2, 24.5, 28.1]),
            np.array([30.1, 31.0, 33.0, 36.0, 40.0]),
        ]
        coordinates = [axis_edges[:-1] for axis_edges in edges]
        result = data.variableResults4D()
        result.fill(
            values,
            np.ones_like(values),
            [
                (edges[0].tolist(), "a"),
                (edges[1].tolist(), "b"),
                (edges[2].tolist(), "c"),
                (edges[3].tolist(), "d"),
            ],
        )

        extracted_axes = [3, 1]
        positions_to_test = [
            [float(rng.uniform(29.0, 41.0)), float(rng.uniform(9.0, 21.0))]
            for _ in range(3)
        ]
        for case_index, positions in enumerate(positions_to_test):
            with self.subTest(positions=positions):
                expected = _scipy_reference(
                    values, coordinates, extracted_axes, positions
                )
                actual = result.extractSpectrum2D(
                    extracted_axes, positions
                ).data()[0]
                np.testing.assert_allclose(actual, expected)
                if case_index == 1:
                    _print_sample_table(
                        "4D variable grid -> 2D (interior positions)",
                        values,
                        coordinates,
                        extracted_axes,
                        positions,
                        actual,
                        expected,
                    )

    def test_random_spectrum_values_match_scipy(self):
        for variable in (False, True):
            for dimension in range(2, 8):
                rng = np.random.default_rng(4000 + 100 * dimension + variable)
                for _ in range(REPETITIONS):
                    result, values, coordinates = _make_case(
                        dimension, variable, rng
                    )
                    extracted_dimension = int(rng.integers(1, dimension + 1))
                    extracted_axes = sorted(
                        rng.choice(
                            dimension, size=extracted_dimension, replace=False
                        ).tolist()
                    )
                    rng.shuffle(extracted_axes)
                    fixed_axes = [
                        axis for axis in range(dimension) if axis not in extracted_axes
                    ]
                    positions = [
                        float(
                            rng.uniform(
                                coordinates[axis][0] - 1.0,
                                coordinates[axis][-1] + 1.0,
                            )
                        )
                        for axis in fixed_axes
                    ]

                    extracted = result.extractSpectrumND(extracted_axes, positions)
                    actual = extracted.data()[0]
                    expected = _scipy_reference(
                        values, coordinates, extracted_axes, positions
                    )
                    np.testing.assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)


if __name__ == "__main__":
    unittest.main()
