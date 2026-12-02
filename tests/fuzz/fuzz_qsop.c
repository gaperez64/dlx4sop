#define _GNU_SOURCE

#include "fuzz_qsop.h"

#include <string.h>

#ifdef DLX4SOP_LIBFUZZER
int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size);

int LLVMFuzzerTestOneInput(const uint8_t *data, size_t size) {
  if (size > 0) {
    FILE *file = fmemopen((void *)data, size, "rb");
    if (file != NULL) {
      fuzz_qsop_file(file);
      fclose(file);
    }
  }
  return 0;
}
#else
static int run_path(const char *path) {
  FILE *file = strcmp(path, "-") == 0 ? stdin : fopen(path, "rb");
  if (file == NULL) {
    perror(path);
    return 1;
  }

  fuzz_qsop_file(file);
  /* Consume the rest of a rejected input, including a pipe supplied as stdin. */
  char rest[4096];
  while (fread(rest, 1, sizeof(rest), file) > 0) {
  }
  const int failed = ferror(file);
  if (failed) {
    perror(path);
  }
  if (file != stdin) {
    fclose(file);
  }
  return failed != 0;
}

int main(int argc, char **argv) {
  if (argc == 1) {
    return run_path("-");
  }

  for (int i = 1; i < argc; i++) {
    if (run_path(argv[i]) != 0) {
      return 1;
    }
  }
  return 0;
}
#endif
