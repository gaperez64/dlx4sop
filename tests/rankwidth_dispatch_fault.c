#define _GNU_SOURCE
#include <errno.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <sys/syscall.h>
#include <time.h>
#include <unistd.h>

#include "rankwidth_internal.h"

extern void *__libc_calloc(size_t count, size_t size);

void *calloc(size_t count, size_t size) {
  const char *forecast =
      size == sizeof(uint64_t) ? getenv("DLX_TEST_FAIL_RW_FORECAST_NODES") : NULL;
  if (forecast != NULL && count == strtoul(forecast, NULL, 10)) {
    errno = ENOMEM;
    return NULL;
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

int clock_gettime(clockid_t clock_id, struct timespec *time) {
  const char *tick = clock_id == CLOCK_MONOTONIC ? getenv("DLX_TEST_RW_CLOCK_NS") : NULL;
  if (tick != NULL) {
    static uint64_t ns = 1U;
    ns += strtoul(tick, NULL, 10);
    time->tv_sec = (time_t)(ns / UINT64_C(1000000000));
    time->tv_nsec = (long)(ns % UINT64_C(1000000000));
    return 0;
  }
  return (int)syscall(SYS_clock_gettime, clock_id, time);
}
