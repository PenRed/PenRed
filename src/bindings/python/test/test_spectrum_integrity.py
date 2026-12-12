#!/usr/bin/env python3
"""Self-contained randomized tests for N-dimensional spectrum extraction."""

import unittest

import numpy as np

from pyPenred import data


REPETITIONS = 30


def _grid_description(dimension, variable, rng):
    shape = tuple(rng.integers(3, 5, size=dimension))
    coordinates = []
    upper_bounds = []
    info = []
    for axis, bins in enumerate(shape):
        if variable:
            edges = np.concatenate(
                ([0.0], np.cumsum(rng.uniform(0.5, 2.0, size=bins)))
            )
            coordinates.append(edges[:-1])
            upper_bounds.append(float(edges[-1]))
            info.append((edges.tolist(), "axis{}".format(axis)))
        else:
            lower = rng.uniform(-3.0, 3.0)
            width = rng.uniform(0.5, 2.0)
            coordinates.append(lower + width * np.arange(bins))
            upper_bounds.append(float(lower + width * bins))
            info.append(
                (float(lower), float(lower + width * bins), "axis{}".format(axis))
            )
    return shape, coordinates, upper_bounds, info


def _make_result(dimension, variable, rng):
    shape, coordinates, upper_bounds, info = _grid_description(
        dimension, variable, rng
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
    return result, values, sigma, coordinates, upper_bounds


def _bracket(coordinate, upper_bound, position):
    if position < coordinate[0]:
        return 0, 0, 0.0
    if position >= upper_bound:
        last = len(coordinate) - 1
        return last, last, 1.0
    lower = int(np.searchsorted(coordinate, position, side="right") - 1)
    upper = min(lower + 1, len(coordinate) - 1)
    denominator = (
        coordinate[upper] - coordinate[lower]
        if upper != lower
        else upper_bound - coordinate[lower]
    )
    fraction = (position - coordinate[lower]) / denominator
    return lower, upper, float(fraction)


def _reference_slice(values, sigma, coordinates, upper_bounds, extracted_axes, positions):
    dimension = values.ndim
    extracted_axes = tuple(extracted_axes)
    fixed_axes = tuple(axis for axis in range(dimension) if axis not in extracted_axes)
    numpy_extracted_axes = tuple(
        dimension - 1 - axis for axis in reversed(extracted_axes)
    )
    numpy_fixed_axes = tuple(dimension - 1 - axis for axis in fixed_axes)
    brackets = {
        axis: _bracket(
            coordinates[numpy_axis], upper_bounds[numpy_axis], position
        )
        for axis, numpy_axis, position in zip(fixed_axes, numpy_fixed_axes, positions)
    }
    output_shape = tuple(values.shape[axis] for axis in numpy_extracted_axes)
    expected_values = np.empty(output_shape)
    expected_sigma = np.empty(output_shape)

    for output_index in np.ndindex(output_shape):
        base_index = [0] * dimension
        for numpy_axis, index in zip(numpy_extracted_axes, output_index):
            base_index[numpy_axis] = index

        value = 0.0
        variance = 0.0
        for corner in np.ndindex(*(2 for _ in fixed_axes)):
            weight = 1.0
            index = list(base_index)
            for corner_bit, axis, numpy_axis in zip(
                corner, fixed_axes, numpy_fixed_axes
            ):
                lower, upper, fraction = brackets[axis]
                index[numpy_axis] = upper if corner_bit else lower
                weight *= fraction if corner_bit else 1.0 - fraction
            value += weight * values[tuple(index)]
            variance += (weight * sigma[tuple(index)]) ** 2
        expected_values[output_index] = value
        expected_sigma[output_index] = np.sqrt(variance)
    return expected_values, expected_sigma


class SpectrumIntegrityTests(unittest.TestCase):
    def test_random_extracts_match_independent_reference(self):
        for variable in (False, True):
            for dimension in range(2, 8):
                rng = np.random.default_rng(1000 + 100 * dimension + variable)
                for _ in range(REPETITIONS):
                    result, values, sigma, coordinates, upper_bounds = _make_result(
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
                    actual_values, actual_sigma = extracted.data()[:2]
                    expected_values, expected_sigma = _reference_slice(
                        values,
                        sigma,
                        coordinates,
                        upper_bounds,
                        extracted_axes,
                        positions,
                    )
                    np.testing.assert_allclose(actual_values, expected_values)
                    np.testing.assert_allclose(actual_sigma, expected_sigma)

    def test_1d_and_fixed_dimension_wrappers_match_nd(self):
        for variable in (False, True):
            for dimension in range(2, 8):
                rng = np.random.default_rng(2000 + 100 * dimension + variable)
                for _ in range(REPETITIONS):
                    result, _, _, coordinates, _ = _make_result(
                        dimension, variable, rng
                    )
                    axis = int(rng.integers(0, dimension))
                    fixed_axes = [item for item in range(dimension) if item != axis]
                    positions = [
                        float(rng.uniform(coordinates[item][0], coordinates[item][-1]))
                        for item in fixed_axes
                    ]
                    one_dimensional = result.extractSpectrum1D(axis, positions)
                    generic = result.extractSpectrumND([axis], positions)
                    np.testing.assert_allclose(
                        one_dimensional.data()[0], generic.data()[0]
                    )
                    np.testing.assert_allclose(
                        one_dimensional.data()[1], generic.data()[1]
                    )

                    if dimension > 2:
                        axes = [axis, fixed_axes[0]]
                        remaining = [
                            item for item in range(dimension) if item not in axes
                        ]
                        plane_positions = [
                            float(
                                rng.uniform(
                                    coordinates[item][0], coordinates[item][-1]
                                )
                            )
                            for item in remaining
                        ]
                        convenience = getattr(
                            result, "extractSpectrum{}D".format(len(axes))
                        )(axes, plane_positions)
                        generic_plane = result.extractSpectrumND(
                            axes, plane_positions
                        )
                        np.testing.assert_allclose(
                            convenience.data()[0], generic_plane.data()[0]
                        )
                        np.testing.assert_allclose(
                            convenience.data()[1], generic_plane.data()[1]
                        )

    def test_random_permutations_preserve_values_and_metadata(self):
        for variable in (False, True):
            for dimension in range(2, 8):
                rng = np.random.default_rng(3000 + 100 * dimension + variable)
                for _ in range(REPETITIONS):
                    result, values, sigma, _, _ = _make_result(
                        dimension, variable, rng
                    )
                    permutation = rng.permutation(dimension).tolist()
                    permuted = result.permute(permutation)
                    actual_values, actual_sigma = permuted.data()[:2]
                    inverse_permutation = [
                        dimension - 1 - axis
                        for axis in reversed(permutation)
                    ]
                    np.testing.assert_array_equal(
                        actual_values, np.transpose(values, inverse_permutation)
                    )
                    np.testing.assert_array_equal(
                        actual_sigma, np.transpose(sigma, inverse_permutation)
                    )


if __name__ == "__main__":
    unittest.main()
