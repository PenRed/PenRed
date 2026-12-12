//
//
//    Copyright (C) 2025-2026 Vicent Giménez Alventosa
//
//    This file is part of PenRed: Parallel Engine for Radiation Energy Deposition.
//
//    PenRed is free software: you can redistribute it and/or modify
//    it under the terms of the GNU Affero General Public License as published by
//    the Free Software Foundation, either version 3 of the License, or
//    (at your option) any later version.
//
//    PenRed is distributed in the hope that it will be useful,
//    but WITHOUT ANY WARRANTY; without even the implied warranty of
//    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
//    GNU Affero General Public License for more details.
//
//    You should have received a copy of the GNU Affero General Public License
//    along with PenRed.  If not, see <https://www.gnu.org/licenses/>. 
//
//    contact emails:
//
//        vicent.gimenez.alventosa@gmail.com (Vicent Giménez Alventosa)
//        sanolgi@upvnet.upv.es (Sandra Oliver Gil)
//    
//

#include "functions.hh"

namespace py = pybind11;

// ** Template helpers to register results-based classes for different dimensions

// * Dimension-specific methods adders

// No special methods
template <typename T, std::size_t D, typename PyClass, typename Grid>
struct specialMethods{
  static void add(PyClass& cls) {

    cls.def("to2D",
            [](const penred::measurements::results<T, D, Grid>& obj) -> penred::measurements::results<T, 2, penred::grids::rebind_t<2, Grid>>{

              penred::measurements::results<T, 2, penred::grids::rebind_t<2, Grid>> r;
              int err = obj.to2D(r);
              if(err != penred::measurements::errors::SUCCESS) {
                std::string errorMsg("Error extracting 2D results. ");
                errorMsg += penred::measurements::errorToString(err);
                throw pybind11::value_error(errorMsg.c_str());
              }
              return r;
            },
            R"(
Create a result object with 2 dimensions with the data contained in the current object. The latter must contain 2 effective dimensions (dimensions with a number of bins greater than 1).

Args:
    None

Returns:
    A 2D results object.

Raises:
    ValueError: If the effective dimensions are not 2.
)")
      .def("to1D",
           [](const penred::measurements::results<T, D, Grid>& obj) -> penred::measurements::results<T, 1, penred::grids::rebind_t<1, Grid>>{

             penred::measurements::results<T, 1, penred::grids::rebind_t<1, Grid>> r;
             int err = obj.to1D(r);
             if(err != penred::measurements::errors::SUCCESS) {
               std::string errorMsg("Error extracting 1D results. ");
               errorMsg += penred::measurements::errorToString(err);
               throw pybind11::value_error(errorMsg.c_str());
             }
             return r;
           },
           R"(
Create a result object with 1 dimension with the data contained in the current object. The latter must contain 1 effective dimension (dimensions with a number of bins greater than 1).

Args:
    None

Returns:
    A 1D results object.

Raises:
    ValueError: If the effective dimensions are not 1.
)");

  }
};


// 1D case
template <typename T, typename PyClass, typename Grid>
struct specialMethods<T, 1, PyClass, Grid>{
  static void add(PyClass& cls){
    cls.def("extractValue1D",
            [](const penred::measurements::results<T, 1, Grid>& obj,
               const double x) -> py::tuple{
              
              T value;
              double uncertainty;

              int err = obj.extractValue(x, value, uncertainty);
              if(err != penred::measurements::errors::SUCCESS) {
                std::string errorMsg("Error extracting interpolated value from results. ");
                errorMsg += penred::measurements::errorToString(err);
                throw pybind11::value_error(errorMsg.c_str());
              }

              pybind11::tuple ret(2);
              ret[0] = value;
              ret[1] = uncertainty;
              return ret;              
            },
            py::arg("x"),
            R"(
Interpolate the value within the 1D grid at the specified position

Args:
    x (float) : Positions within the grid.

Returns:
    A tuple containing the interpolated value and uncertainty.

Raises:
    ValueError: If the interpolation fails.
)");
  }
};

// Partial specialization for 2D.
template <typename T, typename PyClass, typename Grid>
struct specialMethods<T, 2, PyClass, Grid>{
  static void add(PyClass& cls){
    cls.def("extractValue2D",
            [](const penred::measurements::results<T, 2, Grid>& obj,
               const double x,
               const double y) -> py::tuple{
              
              T value;
              double uncertainty;

              int err = obj.extractValue(x, y, value, uncertainty);
              if(err != penred::measurements::errors::SUCCESS) {
                std::string errorMsg("Error extracting interpolated value from results. ");
                errorMsg += penred::measurements::errorToString(err);
                throw pybind11::value_error(errorMsg.c_str());
              }

              pybind11::tuple ret(2);
              ret[0] = value;
              ret[1] = uncertainty;
              return ret;              
            },
            py::arg("x"),
            py::arg("y"),
            R"(
Interpolate the value within the 2D grid at the specified position

Args:
    x (float) : Positions within the grid for the first dimension.
    y (float) : Positions within the grid for the second dimension.

Returns:
    A tuple containing the interpolated value and uncertainty.

Raises:
    ValueError: If the interpolation fails.
)");
  }
};

// Partial specialization for 3D.
template <typename T, typename PyClass, typename Grid>
struct specialMethods<T, 3, PyClass, Grid>{
  static void add(PyClass& cls){
    cls.def("extractValue3D",
            [](const penred::measurements::results<T, 3, Grid>& obj,
               const double x,
               const double y,
               const double z) -> py::tuple{
              
              T value;
              double uncertainty;

              int err = obj.extractValue(x, y, z, value, uncertainty);
              if(err != penred::measurements::errors::SUCCESS) {
                std::string errorMsg("Error extracting interpolated value from results. ");
                errorMsg += penred::measurements::errorToString(err);
                throw pybind11::value_error(errorMsg.c_str());
              }

              pybind11::tuple ret(2);
              ret[0] = value;
              ret[1] = uncertainty;
              return ret;              
            },
            py::arg("x"),
            py::arg("y"),
            py::arg("z"),
            R"(
Interpolate the value within the 3D grid at the specified position

Args:
    x (float) : Positions within the grid for the first dimension.
    y (float) : Positions within the grid for the second dimension.
    z (float) : Positions within the grid for the third dimension.

Returns:
    A tuple containing the interpolated value and uncertainty.

Raises:
    ValueError: If the interpolation fails.
)")
      
      .def("to2D",
           [](const penred::measurements::results<T, 3, Grid>& obj) -> penred::measurements::results<T, 2, penred::grids::rebind_t<2, Grid>>{

             penred::measurements::results<T, 2, penred::grids::rebind_t<2, Grid>> r;
             int err = obj.to2D(r);
             if(err != penred::measurements::errors::SUCCESS) {
               std::string errorMsg("Error extracting 2D results. ");
               errorMsg += penred::measurements::errorToString(err);
               throw pybind11::value_error(errorMsg.c_str());
             }
             return r;
           },
           R"(
Create a result object with 2 dimensions with the data contained in the current object. The latter must contain 2 effective dimensions (dimensions with a number of bins greater than 1).

Args:
    None

Returns:
    A 2D results object.

Raises:
    ValueError: If the effective dimensions are not 2.
)")
      .def("to1D",
           [](const penred::measurements::results<T, 3, Grid>& obj) -> penred::measurements::results<T, 1, penred::grids::rebind_t<1, Grid>>{

             penred::measurements::results<T, 1, penred::grids::rebind_t<1, Grid>> r;
             int err = obj.to1D(r);
             if(err != penred::measurements::errors::SUCCESS) {
               std::string errorMsg("Error extracting 1D results. ");
               errorMsg += penred::measurements::errorToString(err);
               throw pybind11::value_error(errorMsg.c_str());
             }
             return r;
           },
           R"(
Create a result object with 1 dimension with the data contained in the current object. The latter must contain 1 effective dimension (dimensions with a number of bins greater than 1).

Args:
    None

Returns:
    A 1D results object.

Raises:
    ValueError: If the effective dimensions are not 1.
)");
  }
};

// Spectrum extraction methods registration

template<size_t ExtractedDim, size_t Dim, typename T, typename PyClass,
         typename Grid, bool Enabled = (ExtractedDim < Dim)>
struct spectrumConvenienceMethods;

template<size_t ExtractedDim, size_t Dim, typename T, typename PyClass,
         typename Grid>
struct spectrumConvenienceMethods<ExtractedDim, Dim, T, PyClass, Grid, true>{
  static void add(PyClass& cls){
    const std::string name =
        "extractSpectrum" + std::to_string(ExtractedDim) + "D";
    cls.def(
        name.c_str(),
        &extractSpectrumFixed<ExtractedDim, T, Dim, Grid>,
        py::arg("extract_dims"),
        py::arg("positions"),
        "Extract an N-dimensional spectrum. Output axes follow extract_dims.");
    spectrumConvenienceMethods<ExtractedDim + 1, Dim, T, PyClass, Grid>::add(cls);
  }
};

template<size_t ExtractedDim, size_t Dim, typename T, typename PyClass,
         typename Grid>
struct spectrumConvenienceMethods<ExtractedDim, Dim, T, PyClass, Grid, false>{
  static void add(PyClass&) {}
};

// * Register templates

template <typename T, std::size_t D, template<std::size_t> class GridTemplate>
void registerResults(py::module_& m, const std::string& name){

  using Grid = GridTemplate<D>;
  using R = penred::measurements::results<T, D, Grid>;

  const std::string classDoc =
    "Results container for a maximum of " + std::to_string(D) + "D data.\n"
    "\n"
    "Stores values and their uncertainties on a " +
    std::to_string(D) + "-dimensional grid.\n";
  
  py::class_<R> cls(m, name.c_str(), classDoc.c_str());

  cls.def(py::init<>())
    .def("title", [](const R& obj) -> std::string{
      return obj.title;
    },
         R"(
Reads the results' title

Args:
    None

Returns:
    A string containing the results title

Raises:
    None
)")
    .def("description", [](const R& obj) -> std::string{
      return obj.description;
    },
         R"(
Reads the results' description

Args:
    None

Returns:
    A string containing the results' description

Raises:
    None
)")
    .def("maxDim", [](const R& /*obj*/) -> int{
      return D;
    },
         R"(

Args:
    None

Returns:
    The maximum number of dimensions

Raises:
    None
)")
    .def("load", &resultsLoad<T, D, Grid>,
         py::arg("filename"),
         R"(
Load results from a text file

Args:
    filename (str) : Data file.

Returns:
    None

Raises:
    ValueError: If file parsing fails or the fail is unrecheable.
)")
    .def("save", [](const R& obj,
                    const std::string& filename,
                    const unsigned nSigma,
                    const bool printCoordinates,
                    const bool printBinNumber,
                    const bool onlyEffective) -> void{
      //Open output file
      FILE* fout = fopen(filename.c_str(),"w");
      if(fout == nullptr){
        std::string errorMsg("Unable to open file ");
        errorMsg += filename;
        throw std::runtime_error(errorMsg.c_str());
      }

      //Print data
      obj.print(fout, nSigma, printCoordinates, printBinNumber, onlyEffective);
      fclose(fout);
    },
         py::arg("filename"),
         py::arg("print_sigmas") = 2,
         py::arg("print_coordinates") = true,
         py::arg("print_bins") = true,
         py::arg("only_effective") = true,
         R"(
Writes the stored data as standard penRed's results file.

Args:
    filename (str) : Results filename.
    print_sigmas (int): Specify the number of printed sigmas, i.e. the uncertainties column will be transformed as print_sigmas*sigma
    print_coordinates (bool): If enabled, the coordinates of each dimension will be printed
    print_bins (bool): If enabled, the bin number of each dimension will be printed
    only_effective (bool): If enabled, only effective dimensions (those with more than a single bin), will be printed
Returns:
    None

Raises:
    ValueError: If file parsing fails or the fail is unrecheable.
)")
    
    .def("bins",
         [](const R& obj, const unsigned dim) -> int {
           if(dim >= D)
             return obj.getNBins();
           else
             return obj.getNBins(dim);
         },
         py::arg("dimension") = D+1,
         R"(

Args:
    dimension (int): The dimension for which the number of bins is requested. If this value exceeds the maximum number of dimensions, or it is not provided, the total number of bins across all dimensions is returned instead.

Returns:
    int: The number of bins in the specified dimension, or the total number of bins if the dimension is out of bounds.

Raises:
    None
)")
    
    .def("data",
         [](const R& obj) -> py::tuple {
           return result2numpy(obj, true, false);
         },
         R"(
Extract result's data as numpy arrays

Args:
    None

Returns:
    A tuple containing three elements. First, two numpy arrays with the values and uncertainties respectivelly, and then a list with the dimension's information.

Raises:
    ValueError: If transformation fails. If that happens, please, report the error.
)")
    .def("fill", &numpy2result<T, D, Grid>,
         py::arg("values"),
         py::arg("sigma"),
         py::arg("info"),
         py::arg("value_header") = "Value",
         R"(
Fills the results object with the provided data.

Args:
    values (vector) : Numpy vector with the values to be saved
    sigma (vector) : Numpy vector with the uncertainty of each value corresponding to one standard deviation
    info (list): List of tuples in NumPy dimension order. For regular-grid classes, each element is (min, max, header). For variable-grid classes, each element is (edges, header), where *edges* contains the bin edges for that dimension.
    value_header (str): Header assigned to *values*. An example for a energetic spectrum could be 'E (eV)'.

Returns:
    None

Raises:
    TypeError: Incompatible types have been provided.
    ValueError: Dimensions mismatch or incompatible values have been provided.
)")
    .def("extractValue", &extractValue<T,D,Grid>,
         py::arg("position"),
         R"(
Interpolate linearly the value within the grid at the specified position in each dimension

Args:
    position (list) : List of positions for each dimension within the grid.

Returns:
    A tuple containing the interpolated value and uncertainty.

Raises:
    ValueError: If the interpolation fails.
)")

    .def("extractSpectrum1D", &extractSpectrum1D<T,D,Grid>,
         py::arg("spectrum_dim"),
         py::arg("positions"),
         R"(
Creates a 1D spectrum for the specified dimension and position within the grid interpolation values and uncertainties in each dimension

Args:
    spectrum_dim (int) : Dimension to extract the spectrum from.
    positions (list): Positions for the remaining dimensions. The spectrum dimension is not included. Therefore, the position list must have nDim-1 elements, where nDim is the maximum dimensions for the current results object.

Returns:
    A 1D results object containing the interpolated spectrum values,
    uncertainties, and metadata.

Raises:
    ValueError: If the interpolation fails.
)")
.def("extractSpectrumND", &extractSpectrumND<T,D,Grid>,
     py::arg("extract_dims"),
     py::arg("positions"),
     R"(
Extract an N-dimensional spectrum from the result.

Args:
    extract_dims (list): Source dimensions to retain, in output-axis order.
    positions (list): Coordinates for the non-extracted source dimensions,
        ordered by source dimension and excluding extract_dims.

Returns:
    A results object with the requested dimensionality.

Raises:
    ValueError: If dimensions, positions, or interpolation are invalid.
)")
.def("permute", &permuteResults<T,D,Grid>,
     py::arg("permutation"),
     R"(
Return a copy with its axes permuted.

Args:
    permutation (list): Source dimension for each output axis.

Returns:
    A results object with permuted axes.

Raises:
    ValueError: If permutation is invalid.
)")
.def("interpolateND",
     [](const R& obj) {
       penred::interpolation::TensorProductSpline<T> spline;
       const int err = obj.interpolateND(spline);
       if(err != penred::measurements::errors::SUCCESS) {
         std::string errorMsg("Error creating N-dimensional spline. ");
         errorMsg += penred::measurements::errorToString(err);
         throw py::value_error(errorMsg.c_str());
       }
       return spline;
     },
     R"(
Create an N-dimensional tensor-product cubic spline from the full result grid.

Returns:
A TensorProductSpline object.

Raises:
ValueError: If the spline cannot be created.
)")
.def("interpolateND",
     [](const R& obj,
        const std::vector<std::array<unsigned long, 3>>& binLimits) {
       penred::interpolation::TensorProductSpline<T> spline;
       const int err = obj.interpolateND(binLimits, spline);
       if(err != penred::measurements::errors::SUCCESS) {
         std::string errorMsg("Error creating N-dimensional spline. ");
         errorMsg += penred::measurements::errorToString(err);
         throw py::value_error(errorMsg.c_str());
       }
       return spline;
     },
     py::arg("bin_limits"),
     R"(
Create an N-dimensional tensor-product cubic spline from a limited profile.

Args:
bin_limits (list): Limits as (dimension, first_bin, last_bin) entries.
    The upper bin limit is exclusive.

Returns:
A TensorProductSpline object.

Raises:
ValueError: If the spline cannot be created.
)")
.def("interpolate1D",
     [](const R& obj, const unsigned long profileDim) {
       penred::interpolation::CubicSpline<T> spline;
       const int err = obj.interpolate1D(profileDim, spline);
       if(err != penred::measurements::errors::SUCCESS) {
         std::string errorMsg("Error creating 1D spline. ");
         errorMsg += penred::measurements::errorToString(err);
         throw py::value_error(errorMsg.c_str());
       }
       return spline;
     },
     py::arg("profile_dim"),
     R"(
Create a cubic spline from the full-range profile along one dimension.

Args:
profile_dim (int): Dimension along which the profile is created.

Returns:
A CubicSpline object.

Raises:
ValueError: If the profile cannot be created.
)")
.def("interpolate1D",
     [](const R& obj,
        const unsigned long profileDim,
        const std::vector<std::array<unsigned long, 3>>& binLimits) {
       penred::interpolation::CubicSpline<T> spline;
       const int err = obj.interpolate1D(profileDim, binLimits, spline);
       if(err != penred::measurements::errors::SUCCESS) {
         std::string errorMsg("Error creating 1D spline. ");
         errorMsg += penred::measurements::errorToString(err);
         throw py::value_error(errorMsg.c_str());
       }
       return spline;
     },
     py::arg("profile_dim"),
     py::arg("bin_limits"),
     R"(
Create a cubic spline from a profile along one dimension.

Args:
profile_dim (int): Dimension along which the profile is created.
bin_limits (list): Optional limits as (dimension, first_bin, last_bin)
    entries. The upper bin limit is exclusive.

Returns:
A CubicSpline object.

Raises:
ValueError: If the profile cannot be created.
)")
.def("interpolate2D",
     [](const R& obj,
        const unsigned long profileDim1,
        const unsigned long profileDim2) {
       penred::interpolation::BicubicSpline<T> spline;
       const int err = obj.interpolate2D(profileDim1, profileDim2, spline);
       if(err != penred::measurements::errors::SUCCESS) {
         std::string errorMsg("Error creating 2D spline. ");
         errorMsg += penred::measurements::errorToString(err);
         throw py::value_error(errorMsg.c_str());
       }
       return spline;
     },
     py::arg("profile_dim1"),
     py::arg("profile_dim2"),
     R"(
Create a bicubic spline from the full-range profile along two dimensions.

Args:
profile_dim1 (int): First profile dimension.
profile_dim2 (int): Second profile dimension.

Returns:
A BicubicSpline object.

Raises:
ValueError: If the profile cannot be created.
)")
.def("interpolate2D",
     [](const R& obj,
        const unsigned long profileDim1,
        const unsigned long profileDim2,
        const std::vector<std::array<unsigned long, 3>>& binLimits) {
       penred::interpolation::BicubicSpline<T> spline;
       const int err = obj.interpolate2D(profileDim1, profileDim2, binLimits, spline);
       if(err != penred::measurements::errors::SUCCESS) {
         std::string errorMsg("Error creating 2D spline. ");
         errorMsg += penred::measurements::errorToString(err);
         throw py::value_error(errorMsg.c_str());
       }
       return spline;
     },
     py::arg("profile_dim1"),
     py::arg("profile_dim2"),
     py::arg("bin_limits"),
     R"(
Create a bicubic spline from a profile along two dimensions.

Args:
profile_dim1 (int): First profile dimension.
profile_dim2 (int): Second profile dimension.
bin_limits (list): Optional limits as (dimension, first_bin, last_bin)
    entries. The upper bin limit is exclusive.

Returns:
A BicubicSpline object.

Raises:
ValueError: If the profile cannot be created.
)")
    .def("subtract",
         [](const R& obj, const R& obj2) -> R {
           R res;
           int err = obj.subtract(res, obj2);
           if(err != penred::measurements::errors::SUCCESS) {
             std::string errorMsg("Error calculating results' differences. ");
             errorMsg += penred::measurements::errorToString(err);
             throw pybind11::value_error(errorMsg.c_str());
           }
           return res;
         },
         py::arg("y"),
         R"(
Compute the bin-by-bin difference  res_i = x_i - y_i, where x is the current histogram and y the provided parameter.

Args:
    y (obj) : Results object to subtract.

Returns:
    A results object with the subtraction values and uncertainties. Binning, headers, description, and other metadata of the output are copied from x

Raises:
    ValueError: If objects' grid dimensions mismatch.
)")
    .def("relative",
         [](const R& obj, const R& ref,
            const double subValue,
            const T div0To,
            const double threshold) -> R {
           R res;
           int err = obj.relative(res, ref, subValue, div0To, threshold);
           if(err != penred::measurements::errors::SUCCESS) {
             std::string errorMsg("Error calculating results' relative. ");
             errorMsg += penred::measurements::errorToString(err);
             throw pybind11::value_error(errorMsg.c_str());
           }
           return res;
         },
         py::arg("y"),
         py::arg("sub") = static_cast<T>(0),
         py::arg("zero") = 0.0,
         py::arg("threshold") = 1.0e-20,
         R"(
Compute the bin-by-bin relative comparison between this histogram (x) and a reference histogram (y):

    res_i = x_i / y_x - sub

with the first-order (delta-method) uncertainty, valid for statistically independent x and y:

    σ(dres_i)² = (σ_x_i / y_i)²  +  (x_i σ_y_i / y_i²)²

Args:
    y (obj) : Results object dividing this histogram (x).
    sub (float) : Value to subtract. Defaults to 0, reproducing a plain ratio (x/y).
    zero (float) : Value assigned when the denominator bin is approximately 0.
    threshold (float) : Absolute threshold below which |y_i| is treated as 0.

Returns:
    A results object with the division values and uncertainties. The binning and metadata is copied form x.

Raises:
    ValueError: If objects' grid dimensions mismatch.
)")
    .def("normalize",
         [](R& obj) -> void {
           int err = obj.normalize();
           if(err != penred::measurements::errors::SUCCESS) {
             std::string errorMsg("Error normalizing data. ");
             errorMsg += penred::measurements::errorToString(err);
             throw pybind11::value_error(errorMsg.c_str());
           }
         },
         R"(
Normalize the data in place, so that Σ y_i = 1. Requires all bin values to be non-negative. If any bin has a negative value the object is left untouched.

Uncertainties are propagated assuming independent bins. Because the normalization sum S = Σ x_i is itself estimated from the data, the normalized bins become negatively correlated:

       σ²(y_i) = [ σ_i² − 2 y_i σ_i² + y_i² σ_S² ] / S²

with σ_S² = Σ_j σ_j² and y_i = x_i / S.

Args:
    None

Returns:
    None

Raises:
    ValueError: If a negative value is found or the data is empty (Σ y_i = 0).
)");

  // Add the dimension-specific methods.
  specialMethods<T, D, py::class_<R>, Grid>::add(cls);
  spectrumConvenienceMethods<2, D, T, py::class_<R>, Grid>::add(cls);
}

// Forward declaration of the recursion.
template <typename T, std::size_t D, std::size_t MaxD,
          template<std::size_t> class GridTemplate>
struct registerResultsRange;

// Base case: D == MaxD (nothing left to register).
template <typename T, std::size_t MaxD,
          template<std::size_t> class GridTemplate>
struct registerResultsRange<T, MaxD, MaxD, GridTemplate>{
  static void apply(py::module_&, const std::string&) {}
};

// Recursive case: register D, then recurse on D+1.
template <typename T, std::size_t D, std::size_t MaxD,
          template<std::size_t> class GridTemplate>
struct registerResultsRange{
  static void apply(py::module_& m, const std::string& base){
    registerResults<T, D, GridTemplate>(m, base + std::to_string(D) + "D");
    registerResultsRange<T, D + 1, MaxD, GridTemplate>::apply(m, base);
  }
};

// Convenience entry point.
template <typename T, std::size_t MinD, std::size_t MaxD,
          template<std::size_t> class GridTemplate>
void registerResultsRangeAll(py::module_& m, const std::string& base)
{
    registerResultsRange<T, MinD, MaxD, GridTemplate>::apply(m, base);
}

PYBIND11_MODULE(data,m){

  m.doc() = "penred data module";

  using CubicSpline = penred::interpolation::CubicSpline<double>;
  using BicubicSpline = penred::interpolation::BicubicSpline<double>;
  using TensorProductSpline = penred::interpolation::TensorProductSpline<double>;

  py::class_<CubicSpline>(m, "CubicSpline",
                          "One-dimensional cubic spline interpolator.")
    .def(py::init<>())
    .def("initialized", &CubicSpline::initialized)
    .def("clear", &CubicSpline::clear)
    .def("init",
         [](CubicSpline& spline,
            const std::vector<double>& x,
            const std::vector<double>& y,
            const double s1,
            const double sn) {
           const int err = spline.init(x, y, s1, sn);
           if(err != penred::interpolation::SUCCESS) {
             std::string errorMsg("Error initializing cubic spline. ");
             errorMsg += penred::interpolation::errorToString(err);
             throw py::value_error(errorMsg.c_str());
           }
         },
         py::arg("x"),
         py::arg("y"),
         py::arg("s1") = 0.0,
         py::arg("sn") = 0.0,
         "Initialize the spline from strictly increasing coordinates and values.")
    .def("evaluate",
         py::overload_cast<const double>(&CubicSpline::evaluate, py::const_),
         py::arg("x"),
         "Evaluate the spline at one coordinate.")
    .def("evaluate",
         [](const CubicSpline& spline,
            const std::vector<double>& x) {
           const std::vector<double> values = spline.evaluate(x);
           py::array_t<double> result(values.size());
           auto resultView = result.mutable_unchecked<1>();
           for(size_t i = 0; i < values.size(); ++i)
             resultView(i) = values[i];
           return result;
         },
         py::arg("x"),
         "Evaluate the spline at multiple coordinates.")
    .def("readX", &CubicSpline::readX,
         "Return the coordinates used to initialize the spline.");

  py::class_<BicubicSpline>(m, "BicubicSpline",
                            "Two-dimensional tensor-product cubic spline interpolator.")
    .def(py::init<>())
    .def("clear", &BicubicSpline::clear)
    .def("init",
         [](BicubicSpline& spline,
            const std::vector<double>& x,
            const std::vector<double>& y,
            const std::vector<double>& values) {
           const int err = spline.init(x, y, values);
           if(err != penred::interpolation::SUCCESS) {
             std::string errorMsg("Error initializing bicubic spline. ");
             errorMsg += penred::interpolation::errorToString(err);
             throw py::value_error(errorMsg.c_str());
           }
         },
         py::arg("x"),
         py::arg("y"),
         py::arg("values"),
         "Initialize the spline from strictly increasing coordinates and row-major values.")
    .def("evaluate",
         &BicubicSpline::evaluate,
         py::arg("x"),
         py::arg("y"),
         "Evaluate the spline at one coordinate pair.")
    .def("evaluateGrid",
         [](const BicubicSpline& spline,
            const std::vector<double>& x,
            const std::vector<double>& y) {
           const std::vector<double> values = spline.evaluateGrid(x, y);
           py::array_t<double> result({y.size(), x.size()});
           auto resultView = result.mutable_unchecked<2>();
           for(size_t j = 0; j < y.size(); ++j)
             for(size_t i = 0; i < x.size(); ++i)
               resultView(j, i) = values[j * x.size() + i];
           return result;
         },
         py::arg("x"),
         py::arg("y"),
         "Evaluate the spline on a Cartesian product of coordinates.");

  py::class_<TensorProductSpline>(
    m, "TensorProductSpline",
    "N-dimensional tensor-product cubic spline interpolator. "
    "Axes and positions use results dimension order; axis 0 is fastest in values.")
    .def(py::init<>())
    .def("initialized", &TensorProductSpline::initialized)
    .def("clear", &TensorProductSpline::clear)
    .def("init",
         [](TensorProductSpline& spline,
            const std::vector<std::vector<double>>& axes,
            const std::vector<double>& values) {
           const int err = spline.init(axes, values);
           if(err != penred::interpolation::SUCCESS) {
             std::string errorMsg("Error initializing N-dimensional spline. ");
             errorMsg += penred::interpolation::errorToString(err);
             throw py::value_error(errorMsg.c_str());
           }
         },
         py::arg("axes"),
         py::arg("values"),
         "Initialize the spline from coordinate axes and flattened values. "
         "Values use axis 0 as the fastest-changing dimension.")
    .def("evaluate",
         &TensorProductSpline::evaluate,
         py::arg("position"),
         "Evaluate the spline at one N-dimensional position.")
    .def("evaluateGrid",
         [](const TensorProductSpline& spline,
            const std::vector<std::vector<double>>& queryAxes) {
           const std::vector<double> values = spline.evaluateGrid(queryAxes);
           std::vector<py::ssize_t> shape;
           shape.reserve(queryAxes.size());
           for(auto axis = queryAxes.rbegin(); axis != queryAxes.rend(); ++axis)
             shape.push_back(static_cast<py::ssize_t>(axis->size()));
           py::array_t<double> result(shape);
           std::copy(values.begin(), values.end(), result.mutable_data());
           return result;
         },
         py::arg("axes"),
         "Evaluate the spline on a Cartesian product of query axes. "
         "The NumPy shape is reversed so axis 0 remains fastest in the buffer.")
    .def("readAxes", &TensorProductSpline::readAxes,
         "Return the coordinate axes used to initialize the spline.");

  m.def("dict2SectionString", &dict2SectionString,
	py::arg("conf"),	
	R"(

Converts a dictionary to a compatible penRed configuration section string.

Args:
    conf (dict) : configuration dictionary to be converted.
    
Returns:
    String containing the converted dictionary

    )");

  m.def("configFile2YAML",
	[](const std::string& filename) -> py::str{
	  if(filename.empty())
	    return std::string("");
	  else{

	    //Parse configuration file
	    pen_parserSection config;
	    std::string errorLine;
	    unsigned long errorLineNum;
	    int err = parseFile(filename.c_str(),config,errorLine,errorLineNum);
	    
	    if(err != INTDATA_SUCCESS){
	      printf("Error parsing configuration.\n");
	      printf("Error code: %d\n",err);
	      printf("Error message: %s\n",pen_parserError(err));
	      printf("Error located at line %lu, at text: %s\n",
		     errorLineNum,errorLine.c_str());
	      return std::string("");
	    }

	    //Create YAML string
	    return config.stringifyYAML();
	  }
	},
	R"(

Reads a configuration file and returns a YAML string with the read information.

Args:
    filename (str) : File to be read.
    
Returns:
    String containing the information in YAML format

    )");

  m.def("readResults", [](const std::string& filename, const bool extractInfo) -> py::tuple{

  //Create a results structure with maximum dimensions
  penred::measurements::results<double, penred::measurements::maxDims> reader;
  
  //Read data
  std::ifstream fin(filename, std::ifstream::in);
  if(!fin){
    std::string errorMsg("Unable to open file ");
    errorMsg += filename;
    throw py::value_error(errorMsg.c_str());
  }
  
  int err = reader.read(fin);
  fin.close();
  if(err != 0){
    std::string errorMsg("Error reading data file. ");
    errorMsg += penred::measurements::errorToString(err);
    throw py::value_error(errorMsg.c_str());
  }

  //Convert results to numpy arrays and return them
  return result2numpy(reader, extractInfo, true);

  },
    py::arg("filename"),
    py::arg("extract_info") = false,
	R"(

Reads a penRed standard results file and convert it to numpy arrays.

Args:
    filename (str) : Results filename.
    extract_info (bool) : If enabled, the information of each dimension will be read as well. Defaults to false.
    
Returns:
    A tuple containing the data, uncertainties and, if enabled, information of each dimension (lower grid limit, upper grid limits, dimension header), value header, file description

    )");

  m.def("printResults", [](const std::string& filename,
			   const py::array_t<double>& values,
			   const py::array_t<double>& sigma,
			   const py::list& info,
			   const std::string& valueHeader,
			   const unsigned nSigma,
			   const bool printCoordinates,
			   const bool printBinNumber) -> void{
    
    penred::measurements::results<double, penred::measurements::maxDims> results;
    numpy2result(results, values,sigma, info, valueHeader);

    //Open output file
    FILE* fout = fopen(filename.c_str(),"w");
    if(fout == nullptr){
      std::string errorMsg("Unable to open file ");
      errorMsg += filename;
      throw std::runtime_error(errorMsg.c_str());
    }

    //Print data
    results.print(fout, nSigma, printCoordinates, printBinNumber, true);
    fclose(fout);
  },
	py::arg("filename"),
	py::arg("values"),
	py::arg("sigma"),
	py::arg("info"),
	py::arg("value_header") = "Value",
	py::arg("print_sigmas") = 2,
	py::arg("print_coordinates") = true,
	py::arg("print_bins") = true,
	R"(

Print the provided data as standard penRed's results file.

Args:
    filename (str) : Results filename.
    values (vector) : Numpy vector with the values to be saved
    sigma (vector) : Numpy vector with the uncertainty of each value corresponding to one sigma
    info (list): List of tuples where each element contains the information of the corresponding dimension. Each element must use the following format: (min, max, header), where *min* and *max* are the minimum and maximum grid value for this dimension, respectively, and *header* the text header for dimension's column.
    value_header (str): Header assigned to *values*. An example for a energetic spectrum could be 'E (eV)'.
    print_sigmas (int): Specify the number of printed sigmas, i.e. the uncertainties column will be transformed as print_sigmas*sigma
    print_coordinates (bool): If enabled, the coordinates of each dimension will be printed
    print_bins (bool): If enabled, the bin number of each dimension will be printed

Returns:
    None

Raises:
    TypeError: Incompatible types have been provided.
    ValueError: Dimensions mismatch or incompatible values have been provided.
    RuntimeError: Unable to open output file
    )");

  // Registers results1D, results2D, ..., results{maxDims}D
  registerResultsRangeAll<double, /*Min=*/1, /*Max=*/11,
                          penred::grids::RegularGrid>(m, "results");
  registerResults<double, penred::measurements::maxDims,
                  penred::grids::RegularGrid>(m, "results");
  registerResultsRangeAll<double, /*Min=*/1, /*Max=*/11,
                          penred::grids::VariableGrid>(m, "variableResults");
  registerResults<double, penred::measurements::maxDims,
                  penred::grids::VariableGrid>(m, "variableResults");

  py::class_<vector3D<double>>(m, "Vector3D")
    .def(py::init<>())
    .def_readwrite("x", &vector3D<double>::x)
    .def_readwrite("y", &vector3D<double>::y)
    .def_readwrite("z", &vector3D<double>::z)
    .def("stringify", &vector3D<double>::stringify);
  
}
