// This file serves as the "prerequisites" header, bringing together key includes
// and common constants used throughout the codebase. It provides standard C++
// headers for functionality such as input/output, mathematical operations, random
// number generation, and data structures like vectors and maps. It also includes
// Rcpp and the Random interface of this package.
// Additionally, some important mathematical constants, such as Pi, are defined here.

#ifndef GUARD_Prerequisites_h
#define GUARD_Prerequisites_h

#include <vector>      // Vector data structure from the STL
#include <cmath>       // Common math functions (e.g., sqrt, pow)
#include <random>      // C++ random number generation library
#include <cstddef>     // Definitions for size_t
#include <algorithm>   // Algorithms like std::min, std::max, std::sort, std::find
#include <iomanip>     // Input/output manipulators (e.g., for formatting output)
#include <map>         // Associative containers (e.g., map)
#include <ctime>       // Time functions (e.g., clock, time)
#include <stdexcept>
#include <memory>      // For dynamic memory management (e.g., std::shared_ptr)
#include <limits>      // for std::numeric_limits<size_t>::max()
#include <cstdint>     // for uint8_t (integers 0 to 255)

#include "Rcpp.h"

double LogSumExp(std::vector<double>& v);

// Random number generation library
#include "Random.h"

// Namespace declarations for commonly used entities.
// Note: `using namespace Rcpp;` is kept here for historical reasons; the
// `#define cout Rcpp::Rcout` / `#define printf Rprintf` macros have been
// removed and call sites now use `Rcpp::Rcout` / `Rprintf` explicitly.
using namespace Rcpp;
using std::endl;
using std::string;

// Define commonly used mathematical constants for convenience
#define PI 3.141592653589793238462643383280
#define log2pi 1.837877066409345483560659472811
#define sqrt2pi 2.506628274631000502415765284811


#endif

