#define _GNU_SOURCE

#include "fuzz_qsop.h"

#include <stdlib.h>
#include <string.h>

static int check(char *input, bool expected) {
  FILE *file = fmemopen(input, strlen(input), "r");
  if (file == NULL) {
    perror("fmemopen");
    return 1;
  }
  const bool checked = fuzz_qsop_file(file);
  fclose(file);
  if (checked != expected) {
    fprintf(stderr, "%s: unexpectedly %s\n", input, checked ? "checked" : "skipped");
    return 1;
  }
  return 0;
}

int main(int argc, char **argv) {
  if (argc == 2 && strcmp(argv[1], "parse") == 0) {
    return check("p qsop-sign 8 4097 0", true);
  }
  if (argc == 2 && strcmp(argv[1], "solve") == 0) {
    return check("p qsop-sign 8 6 0", true) || check("p qsop-sign 8 7 0\nf 6 0", false);
  }
  return EXIT_FAILURE;
}
