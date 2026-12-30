/* Copyright (c) 2002 Robert B. Russell
 *  EMBL, Meyerhofstrasse 1, 69917 Heidelberg, Germany
 *    Email: russell@embl.de
 *
 *  This program is free software; you can redistribute it and/or modify
 *  it under the terms of the GNU General Public License as published by
 *  the Free Software Foundation; either version 2 of the License, or
 *  (at your option) any later version.
 *
 *  This program is distributed in the hope that it will be useful,
 *  but WITHOUT ANY WARRANTY; without even the implied warranty of
 *  MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 *  GNU General Public License for more details.
 *
 *  You should have received a copy of the GNU General Public License
 *  along with this program; if not, write to the Free Software
 *  Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA  02111-1307  USA.
 */

/*
 * Modified 2026-12-30 for pyncoils. This is pred_coils() from ncoils.c (2002):
 *  - new.mat is compiled in as constants
 *  - results go to caller-provided arrays instead of stdout, and there is no
 *    global state or allocation, so it is thread-safe
 *  - P is computed in double precision where single precision gives 0/0
 *
 * The mixed float/double arithmetic is deliberately unchanged, so that results
 * are identical to those of the original program.
 */

#include <math.h>

#include "coils.h"

struct fit_dat {
	int win;			// Window length
	int w;				// 1 = weighted, 0 = un-weighted
	float m_cc, sd_cc;	// mean/sd for coiled-coils
	float m_g, sd_g;	// mean/sd for globular
	float sc;			// scaling factor
};

static const struct fit_dat FITS[] = {
	{14, 1, 1.89f, 0.30f, 1.04f, 0.27f, 20},
	{21, 1, 1.79f, 0.24f, 0.92f, 0.22f, 25},
	{28, 1, 1.74f, 0.20f, 0.86f, 0.18f, 30},
	{14, 0, 1.82f, 0.28f, 0.95f, 0.26f, 20},
	{21, 0, 1.74f, 0.23f, 0.86f, 0.21f, 25},
	{28, 0, 1.69f, 0.18f, 0.80f, 0.18f, 30},
};

/* Heptad weights (positions a-g), indexed by residue - 'A'.
 * Rows left at zero (B, J, O, U, X, Z) are not standard amino acids. */
static const float MATRIX[26][7] = {
	['L' - 'A'] = {2.998f, 0.269f, 0.367f, 3.852f, 0.510f, 0.514f, 0.562f},
	['I' - 'A'] = {2.408f, 0.261f, 0.345f, 0.931f, 0.402f, 0.440f, 0.289f},
	['V' - 'A'] = {1.525f, 0.479f, 0.350f, 0.887f, 0.286f, 0.350f, 0.362f},
	['M' - 'A'] = {2.161f, 0.605f, 0.442f, 1.441f, 0.607f, 0.457f, 0.570f},
	['F' - 'A'] = {0.490f, 0.075f, 0.391f, 0.639f, 0.125f, 0.081f, 0.038f},
	['Y' - 'A'] = {1.319f, 0.064f, 0.081f, 1.526f, 0.204f, 0.118f, 0.096f},
	['G' - 'A'] = {0.084f, 0.215f, 0.432f, 0.111f, 0.153f, 0.367f, 0.125f},
	['A' - 'A'] = {1.283f, 1.364f, 1.077f, 2.219f, 0.490f, 1.265f, 0.903f},
	['K' - 'A'] = {1.233f, 2.194f, 1.817f, 0.611f, 2.095f, 1.686f, 2.027f},
	['R' - 'A'] = {1.014f, 1.476f, 1.771f, 0.114f, 1.667f, 2.006f, 1.844f},
	['H' - 'A'] = {0.590f, 0.646f, 0.584f, 0.842f, 0.307f, 0.611f, 0.396f},
	['E' - 'A'] = {0.281f, 3.351f, 2.998f, 0.789f, 4.868f, 2.735f, 3.812f},
	['D' - 'A'] = {0.068f, 2.103f, 1.646f, 0.182f, 0.664f, 1.581f, 1.401f},
	['Q' - 'A'] = {0.311f, 2.290f, 2.330f, 0.811f, 2.596f, 2.155f, 2.585f},
	['N' - 'A'] = {1.231f, 1.683f, 2.157f, 0.197f, 1.653f, 2.430f, 2.065f},
	['S' - 'A'] = {0.332f, 0.753f, 0.930f, 0.424f, 0.734f, 0.801f, 0.518f},
	['T' - 'A'] = {0.197f, 0.543f, 0.647f, 0.680f, 0.905f, 0.643f, 0.808f},
	['C' - 'A'] = {0.918f, 0.002f, 0.385f, 0.440f, 0.138f, 0.432f, 0.079f},
	['W' - 'A'] = {0.066f, 0.064f, 0.065f, 0.747f, 0.006f, 0.115f, 0.014f},
	['P' - 'A'] = {0.004f, 0.108f, 0.018f, 0.006f, 0.010f, 0.004f, 0.007f},
};

/* Weights of a residue, or NULL if it is not a standard amino acid */
static const float *weights(char aa) {
	if (aa < 'A' || aa > 'Z' || MATRIX[aa - 'A'][0] == 0) {
		return 0;
	}
	return MATRIX[aa - 'A'];
}

static float probability(float score, const struct fit_dat *f) {
	float t1, t2, t3, t4, Gcc, Gg;
	double zcc, zg;

	t1 = 1 / f->sd_cc;
	t2 = (score - f->m_cc) / f->sd_cc;
	t3 = fabs(t2);
	t4 = t3 * t3;
	Gcc = t1 * exp(-0.5 * t4);

	t1 = 1 / f->sd_g;
	t2 = (score - f->m_g) / f->sd_g;
	t3 = fabs(t2);
	t4 = t3 * t3;
	Gg = t1 * exp(-0.5 * t4);

	if (Gcc == 0 && Gg == 0) {
		/* Both underflowed (the original returns NaN) */
		zcc = ((double)score - f->m_cc) / f->sd_cc;
		zg = ((double)score - f->m_g) / f->sd_g;
		return 1 / (1 + f->sc * (f->sd_cc / f->sd_g)
		                * exp(0.5 * (zcc * zcc - zg * zg)));
	}
	return Gcc / (f->sc * Gg + Gcc);
}

int coils_predict(const char *seq, int len, int win, int weighted,
                  float *score, float *prob, char *heptad) {
	const struct fit_dat *fit = 0;
	const float *m;
	float actual_win, this_score, power;
	int i, j, pos;

	for (i = 0; i < (int)(sizeof(FITS) / sizeof(FITS[0])); ++i) {
		if (FITS[i].win == win && FITS[i].w == !!weighted) {
			fit = &FITS[i];
		}
	}
	
	if (!fit) {
		return -1;
	}

	for (i = 0; i < len; ++i) { 
		score[i] = 0; heptad[i] = 'x'; 
	}

	for (i = 0; i <= len - win; ++i) {
		/* Geometric mean of the weights over the window */
		this_score = 1;
		actual_win = 0;
		for (j = 0; j < win; ++j) {
			if (!(m = weights(seq[i + j]))) {
				continue;
			}
			pos = j % 7; /* where are we in the heptad? */
			power = (weighted && (pos == 0 || pos == 3)) ? 2.5f : 1.0f;
			actual_win += power;
			this_score *= pow(m[pos], power);
		}
		if (actual_win > 0) {
			this_score = pow(this_score, 1 / actual_win);
		} else {
			this_score = 0;
		}

		/* Each residue keeps its best-scoring window */
		for (j = 0; j < win; ++j) {
			if (weights(seq[i + j]) && this_score > score[i + j]) {
				score[i + j] = this_score;
				heptad[i + j] = 'a' + j % 7;
			}
		}
	}

	for (i = 0; i < len; ++i) {
		prob[i] = probability(score[i], fit);
	}
	return 0;
}
