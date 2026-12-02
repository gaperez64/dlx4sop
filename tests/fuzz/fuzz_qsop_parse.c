#define _GNU_SOURCE

#include "../../src/core/qsop_internal.h"
#include "fuzz_qsop.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static bool parse(FILE *file, qsop_instance_t **out) {
#ifdef DLX4SOP_LIBFUZZER
  return qsop_parse_file_bounded(file, "<fuzz>", 4096, out, NULL);
#else
  return qsop_parse_file(file, "<fuzz>", out, NULL);
#endif
}

static char *write_canonical(const qsop_instance_t *qsop, size_t *out_len) {
  char *text = NULL;
  size_t len = 0;
  FILE *file = open_memstream(&text, &len);
  if (file == NULL || !qsop_write_file(file, qsop, NULL) || fclose(file) != 0) {
    abort();
  }
  *out_len = len;
  return text;
}

bool fuzz_qsop_file(FILE *file) {
  qsop_instance_t *first = NULL;
  if (!parse(file, &first)) {
    return false;
  }

  size_t canonical_len = 0;
  char *canonical = write_canonical(first, &canonical_len);
  qsop_free(first);

  qsop_instance_t *second = NULL;
  FILE *written = fmemopen(canonical, canonical_len, "rb");
  if (written == NULL || !parse(written, &second)) {
    abort();
  }
  fclose(written);

  size_t canonical_again_len = 0;
  char *canonical_again = write_canonical(second, &canonical_again_len);
  qsop_free(second);

  if (canonical_len != canonical_again_len ||
      memcmp(canonical, canonical_again, canonical_len) != 0) {
    abort();
  }

  free(canonical);
  free(canonical_again);
  return true;
}
