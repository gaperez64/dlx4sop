int benchmark_main(int argc, char **argv);
#define main benchmark_main
#include "bench_tripartite.c"
#undef main

static size_t fail_size, fail_after, outstanding;

void *__real_malloc(size_t size);
void *__wrap_malloc(size_t size);
void *__wrap_malloc(size_t size) {
  if (size == fail_size && --fail_after == 0) {
    return NULL;
  }
  void *p = __real_malloc(size);
  outstanding += p != NULL;
  return p;
}

void __real_free(void *p);
void __wrap_free(void *p);
void __wrap_free(void *p) {
  outstanding -= p != NULL;
  __real_free(p);
}

int main(void) {
  char *args[] = {"bench-tripartite", "double", "5", "32", "1", NULL};
  fail_size = 8192;
  fail_after = 2;
  if (benchmark_main(5, args) != EXIT_FAILURE || fail_after || outstanding) {
    fputs("benchmark leaked planes after a plane allocation failed\n", stderr);
    return EXIT_FAILURE;
  }
  fail_size = 12288;
  fail_after = 1;
  if (benchmark_main(5, args) != EXIT_FAILURE || fail_after || outstanding) {
    fputs("benchmark leaked planes after scratch allocation failed\n", stderr);
    return EXIT_FAILURE;
  }
  return EXIT_SUCCESS;
}
