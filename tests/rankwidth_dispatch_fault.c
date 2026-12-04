#define _GNU_SOURCE
#include <errno.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <unistd.h>

#include "rankwidth_internal.h"

extern void *__libc_calloc(size_t count, size_t size);
extern void *__libc_malloc(size_t size);

void *malloc(size_t size) {
  const char *scratch = (size == 4128768 || size == 3145728)
                            ? getenv("DLX_TEST_FAIL_RW_STRASSEN_SCRATCH")
                            : NULL;
  if (scratch != NULL && size == strtoul(scratch, NULL, 10)) {
    static const char message[] = "injected Strassen scratch allocation failure\n";
    (void)write(STDERR_FILENO, message, sizeof(message) - 1U);
    errno = ENOMEM;
    return NULL;
  }
  return __libc_malloc(size);
}

void *calloc(size_t count, size_t size) {
  const char *count_tree =
      size == sizeof(rw_count_tree_table_t) ? getenv("DLX_TEST_TRACE_RW_COUNT_TREE_TABLES") : NULL;
  if (count_tree != NULL && count == strtoul(count_tree, NULL, 10)) {
    static const char message[] = "allocated dense count-tree descriptors\n";
    (void)write(STDERR_FILENO, message, sizeof(message) - 1U);
  }
  static int dense_failed;
  if (!dense_failed && count == 4096 && size == sizeof(uint64_t) &&
      getenv("DLX_TEST_FAIL_RW_DENSE_COUNTS") != NULL) {
    static const char message[] = "injected dense count-buffer allocation failure\n";
    dense_failed = 1;
    (void)write(STDERR_FILENO, message, sizeof(message) - 1U);
    errno = ENOMEM;
    return NULL;
  }
  const char *forecast =
      size == sizeof(uint64_t) ? getenv("DLX_TEST_FAIL_RW_FORECAST_NODES") : NULL;
  if (forecast != NULL && count == strtoul(forecast, NULL, 10)) {
    static int forecast_calls;
    if (getenv("DLX_TEST_KEEP_FIRST_RW_FORECAST_ALLOCATION") == NULL || forecast_calls++ != 0) {
      errno = ENOMEM;
      return NULL;
    }
  }
  const char *nodes =
      size == sizeof(rw_complex64_table_t) ? getenv("DLX_TEST_FAIL_RW_NODES") : NULL;
  if (nodes != NULL && count == strtoul(nodes, NULL, 10)) {
    static const char message[] = "injected rankwidth table allocation failure\n";
    (void)write(STDERR_FILENO, message, sizeof(message) - 1U);
    errno = ENOMEM;
    return NULL;
  }
  if (count == (1U << 16U) && size == sizeof(uint32_t) &&
      getenv("DLX_TEST_FAIL_RW_EXACT_SPLITS") != NULL) {
    errno = ENOMEM;
    return NULL;
  }
  return __libc_calloc(count, size);
}
