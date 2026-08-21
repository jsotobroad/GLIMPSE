/*******************************************************************************
 * Copyright (C) 2022-2023 Simone Rubinacci
 * Copyright (C) 2022-2023 Olivier Delaneau
 *
 * MIT Licence
 *
 * Permission is hereby granted, free of charge, to any person obtaining a copy
 * of this software and associated documentation files (the "Software"), to deal
 * in the Software without restriction, including without limitation the rights
 * to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
 * copies of the Software, and to permit persons to whom the Software is
 * furnished to do so, subject to the following conditions:
 *
 * The above copyright notice and this permission notice shall be included in
 * all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
 * IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
 * FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
 * AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
 * LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
 * OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
 * SOFTWARE.
 ******************************************************************************/

#include <containers/adaptive_hap_matrix.h>

adaptive_hap_matrix::adaptive_hap_matrix() : n_cols(0), n_rows(0), n_bytes_per_row(0) {
}

adaptive_hap_matrix::~adaptive_hap_matrix() {
	for (unsigned char * buf : dense_rows) if (buf) std::free(buf);
}

void adaptive_hap_matrix::allocate(unsigned int nrow, unsigned int ncol) {
	n_rows = nrow;
	n_cols = ncol;
	n_bytes_per_row = (n_cols+7)/8;

	dense_rows = std::vector < unsigned char * > (n_rows, nullptr);
	sparse_idx = std::vector < std::vector < uint32_t > > (n_rows);
	sparse_default = std::vector < unsigned char > (n_rows, 0);

	for (unsigned long int row = 0 ; row < n_rows ; row++) {
		dense_rows[row] = (unsigned char*)std::malloc(n_bytes_per_row*sizeof(unsigned char));
		std::memset(dense_rows[row], 0, n_bytes_per_row);
	}
}

// Converts every row that is still dense to the sparse form whenever that is smaller
// (minor allele count < n_cols/32, ~3.1% MAF break-even). Called once, after all
// set() calls for the matrix have completed and before any random-access get() calls
// used for PBWT construction, so the panel spends the rest of its lifetime in
// whichever representation is smallest per row.
void adaptive_hap_matrix::compact() {
	for (unsigned long int row = 0 ; row < n_rows ; row++) {
		unsigned char * buf = dense_rows[row];
		if (!buf) continue;

		unsigned long int ones = 0;
		for (unsigned long int b = 0 ; b < n_bytes_per_row ; b++) ones += __builtin_popcount(buf[b]);
		const unsigned long int minor_count = std::min(ones, n_cols - ones);
		if (minor_count >= n_cols/32) continue;

		const unsigned char default_bit = (ones*2 > n_cols) ? 1 : 0;
		std::vector < uint32_t > exceptions;
		exceptions.reserve(minor_count);
		for (unsigned long int col = 0 ; col < n_cols ; col++) {
			const unsigned char bit = (buf[col/8] >> (7 - (col%8))) & 1;
			if (bit != default_bit) exceptions.push_back((uint32_t)col);
		}

		sparse_idx[row] = std::move(exceptions);
		sparse_default[row] = default_bit;
		std::free(buf);
		dense_rows[row] = nullptr;
	}
}

// Called once right after deserializing via the bitmatrix-compatible serialize(), which
// leaves this object addressed by padded row/column counts (mirroring what bitmatrix
// produced on disk). Frees any phantom padding rows, fixes the dims to the true,
// unpadded counts, then runs the normal per-row sparse/dense compaction.
void adaptive_hap_matrix::compact(unsigned int true_n_rows, unsigned int true_n_cols) {
	for (unsigned long int row = true_n_rows ; row < n_rows ; row++)
		if (dense_rows[row]) std::free(dense_rows[row]);
	dense_rows.resize(true_n_rows);
	sparse_idx.resize(true_n_rows);
	sparse_default.resize(true_n_rows);

	n_rows = true_n_rows;
	n_cols = true_n_cols;
	n_bytes_per_row = (n_cols+7)/8;

	compact();
}

unsigned long int adaptive_hap_matrix::bytes_used() const {
	unsigned long int total = 0;
	for (unsigned long int row = 0 ; row < n_rows ; row++) {
		total += dense_rows[row] ? n_bytes_per_row : sparse_idx[row].size()*sizeof(uint32_t);
	}
	return total;
}
