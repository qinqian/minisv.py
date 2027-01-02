# cython: language_level=3
# This probe is always compiled for baseline x86-64.
cdef extern from *:
    """
    static int cpu_level(void) {
        __builtin_cpu_init();
        if (__builtin_cpu_supports("avx2")) return 2;
        if (__builtin_cpu_supports("sse4.1")) return 1;
        return 0;
    }
    """
    int cpu_level()

def level():
    return cpu_level()
