# cython: language_level=3
from libc.limits cimport INT_MAX
from libc.stdlib cimport free, malloc


cdef extern from "coils.h" nogil:
    int coils_predict(const char *seq, int len, int win, int weighted,
                      float *score, float *prob, char *heptad)


def predict(bytes sequence, int window, bint weighted):
    """Return (scores, probabilities, heptads) for an upper-case sequence."""
    cdef const char *seq = sequence
    cdef Py_ssize_t i, n = len(sequence)
    cdef float *score
    cdef float *prob
    cdef char *heptad
    cdef int status

    if n > INT_MAX:
        raise ValueError("sequence is too long")

    # + 1 so that an empty sequence does not give malloc(0)
    score = <float *> malloc((n + 1) * sizeof(float))
    prob = <float *> malloc((n + 1) * sizeof(float))
    heptad = <char *> malloc(n + 1)
    try:
        if score is NULL or prob is NULL or heptad is NULL:
            raise MemoryError()
        with nogil:
            status = coils_predict(seq, <int> n, window, weighted,
                                   score, prob, heptad)
        if status != 0:
            raise ValueError(f"window must be 14, 21 or 28, not {window}")
        return (
            tuple([score[i] for i in range(n)]),
            tuple([prob[i] for i in range(n)]),
            heptad[:n].decode("ascii"),
        )
    finally:
        free(score)
        free(prob)
        free(heptad)
