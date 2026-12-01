#ifndef DLX4SOP_FUZZ_QSOP_H
#define DLX4SOP_FUZZ_QSOP_H

#include "dlx4sop/qsop.h"

/* Returns true when the target checked the input. */
bool fuzz_qsop_file(FILE *file);

#endif
