#include "rankwidth_tripartite.h"
#include "trace.h"

#include "dlx4sop/simd.h"

#include <float.h>
#include <math.h>
#include <string.h>

/* The gate and product loops use the caller's precision throughout. */
#define REAL double
#define TYPED(name) name##_f64
#define TRIPARTITE_SIMD
#include "rankwidth_tripartite_contract.inc"
#undef TRIPARTITE_SIMD
#undef TYPED
#undef REAL

#define REAL long double
#define TYPED(name) name##_l
#include "../core/simd_tripartite.inc"
#include "rankwidth_tripartite_contract.inc"
#undef TYPED
#undef REAL
