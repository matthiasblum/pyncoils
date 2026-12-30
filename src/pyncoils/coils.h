#ifndef PYNCOILS_COILS_H
#define PYNCOILS_COILS_H

/*
 * Score a sequence of `len` upper-case residues.
 *
 * `score`, `prob` and `heptad` are caller-allocated arrays of `len` elements.
 * Returns 0 on success, -1 if there are no fitting data for `win`/`weighted`.
 */
int coils_predict(const char *seq, int len, int win, int weighted,
                  float *score, float *prob, char *heptad);

#endif
