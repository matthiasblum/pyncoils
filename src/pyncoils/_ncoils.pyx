# cython: language_level=3
from libc.limits cimport INT_MAX
from libc.stdlib cimport free, malloc


cdef extern from "coils.h" nogil:
    int coils_predict(const char *seq, int len, int win, int weighted,
                      float *score, float *prob, char *heptad)


def predict(list sequences, int window, bint weighted):
    """Return a list of (scores, probabilities, heptads), one per sequence.

    Sequences must be upper-case bytes. The GIL is released only once, while all
    of them are scored: doing it for each sequence makes threads wait for it.
    """
    cdef bytes joined = b"".join(sequences)
    cdef const char *seq = joined
    cdef Py_ssize_t i, k, start, end
    cdef Py_ssize_t count = len(sequences), total = len(joined)
    cdef Py_ssize_t *ends
    cdef float *score
    cdef float *prob
    cdef char *heptad
    cdef int status = 0

    # + 1 so that empty input does not give malloc(0)
    ends = <Py_ssize_t *> malloc((count + 1) * sizeof(Py_ssize_t))
    score = <float *> malloc((total + 1) * sizeof(float))
    prob = <float *> malloc((total + 1) * sizeof(float))
    heptad = <char *> malloc(total + 1)
    try:
        if ends is NULL or score is NULL or prob is NULL or heptad is NULL:
            raise MemoryError()

        end = 0
        for k in range(count):
            if len(sequences[k]) > INT_MAX:
                raise ValueError("sequence is too long")
            end += len(sequences[k])
            ends[k] = end

        with nogil:
            start = 0
            for k in range(count):
                status = coils_predict(seq + start, <int> (ends[k] - start),
                                       window, weighted, score + start,
                                       prob + start, heptad + start)
                if status != 0:
                    break
                start = ends[k]
        if status != 0:
            raise ValueError(f"window must be 14, 21 or 28, not {window}")

        results = []
        start = 0
        for k in range(count):
            end = ends[k]
            results.append((
                tuple([score[i] for i in range(start, end)]),
                tuple([prob[i] for i in range(start, end)]),
                heptad[start:end].decode("ascii"),
            ))
            start = end
        return results
    finally:
        free(ends)
        free(score)
        free(prob)
        free(heptad)
