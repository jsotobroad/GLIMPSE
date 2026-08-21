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

#ifndef _ADAPTIVE_HAP_MATRIX_H
#define _ADAPTIVE_HAP_MATRIX_H

#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <vector>
#include <utils/otools.h>
#include <utils/checksum_utils.h>
#include "boost/serialization/serialization.hpp"
#include "boost/serialization/array.hpp"

// Per-row adaptive storage for a haplotype x variant bitmatrix. Each row is kept
// either as a dense packed bitrow (same byte layout as bitmatrix) or, once compact()
// has run, as a sparse list of "exception" haplotype indices relative to that row's
// majority bit -- whichever representation is smaller. The break-even point is at
// minor_count == n_cols/32 (~3.1% MAF): below it, a 32-bit index per exception beats
// 1 bit per haplotype in the dense row.
class adaptive_hap_matrix
{
public:
	unsigned long int n_cols, n_rows;		// exact column count (unlike bitmatrix, not padded: dense rows are addressed independently, so no byte-alignment is needed)
	unsigned long int n_bytes_per_row;		// ceil(n_cols / 8)

	// Row storage: dense_rows[row] is non-null while the row is dense; once a row has
	// been compacted to sparse form, dense_rows[row] is null and its data lives in
	// sparse_idx[row]/sparse_default[row] instead.
	std::vector < unsigned char * > dense_rows;
	std::vector < std::vector < uint32_t > > sparse_idx;
	std::vector < unsigned char > sparse_default;

	adaptive_hap_matrix();
	~adaptive_hap_matrix();

	void allocate(unsigned int nrow, unsigned int ncol);
	void compact();
	void compact(unsigned int true_n_rows, unsigned int true_n_cols);

	void set(unsigned int row, unsigned int col, unsigned char bit);
	unsigned char get(unsigned int row, unsigned int col) const;

	bool is_sparse(unsigned int row) const { return dense_rows[row] == nullptr; }
	const std::vector < uint32_t > & get_minor_haps(unsigned int row) const {
		static const std::vector < uint32_t > empty;
		return is_sparse(row) ? sparse_idx[row] : empty;
	}

	unsigned long int bytes_used() const;

	// On-disk format is intentionally identical to bitmatrix's: same field names/order
	// (n_bytes, n_cols, n_rows, then one flat dense byte array), same row/column padding
	// to a multiple of 8. This is invoked the normal boost way (`ar & HvarRef`), not via
	// a hand-rolled envelope, so boost's own per-class bookkeeping bytes come out
	// identical to what a plain bitmatrix member would have produced -- existing .bin
	// files stay readable and this change doesn't force reference panels to be
	// regenerated. On load the object is left in an all-dense state addressed by the
	// *padded* dims read from the stream (exactly mirroring what bitmatrix did); the
	// caller must follow up with compact(true_n_rows, true_n_cols) once it knows the
	// true, unpadded dims (ref_haplotype_set gets those from its own n_com_sites/
	// n_ref_haps fields, serialized just before this one) to fix up the dims and get
	// the sparse/dense per-row split. On save, dims are already the true ones (compact()
	// always runs before save via build_sparsePBWT), so padding is simply derived here.
	friend class boost::serialization::access;
	template<class Archive>
	void serialize(Archive & ar, const unsigned int version)
	{
		if constexpr (Archive::is_saving::value)
		{
			const unsigned long int padded_rows = n_rows + ((n_rows%8)?(8-(n_rows%8)):0);
			const unsigned long int padded_cols = n_cols + ((n_cols%8)?(8-(n_cols%8)):0);
			const unsigned long int bytes_per_row = padded_cols/8;
			unsigned long int n_bytes = bytes_per_row*padded_rows;

			ar & n_bytes;
			ar & padded_cols;
			ar & padded_rows;

			std::vector < unsigned char > row_buf(bytes_per_row);
			for (unsigned long int row = 0 ; row < padded_rows ; row++)
			{
				std::fill(row_buf.begin(), row_buf.end(), (unsigned char)0);
				if (row < n_rows) for (unsigned long int col = 0 ; col < n_cols ; col++)
					if (get((unsigned int)row, (unsigned int)col)) row_buf[col/8] |= (1 << (7-(col%8)));
				ar & boost::serialization::make_array<unsigned char>(row_buf.data(), bytes_per_row);
			}
		}
		else
		{
			unsigned long int n_bytes, padded_cols, padded_rows;
			ar & n_bytes;
			ar & padded_cols;
			ar & padded_rows;

			n_rows = padded_rows;
			n_cols = padded_cols;
			n_bytes_per_row = padded_cols/8;
			dense_rows = std::vector < unsigned char * > (n_rows, nullptr);
			sparse_idx = std::vector < std::vector < uint32_t > > (n_rows);
			sparse_default = std::vector < unsigned char > (n_rows, 0);
			for (unsigned long int row = 0 ; row < n_rows ; row++)
			{
				dense_rows[row] = (unsigned char*)std::malloc(n_bytes_per_row);
				ar & boost::serialization::make_array<unsigned char>(dense_rows[row], n_bytes_per_row);
			}
		}
	}

	void update_checksum(checksum &crc) const
	{
		crc.process_data(n_cols);
		crc.process_data(n_rows);
		crc.process_data(n_bytes_per_row);
		for (unsigned long int row = 0 ; row < n_rows ; row++)
		{
			const unsigned char flag = dense_rows[row] ? 0 : 1;
			crc.process_data(flag);
			if (dense_rows[row]) crc.process_data(dense_rows[row], (unsigned int)n_bytes_per_row);
			else
			{
				crc.process_data(sparse_default[row]);
				crc.process_data(sparse_idx[row]);
			}
		}
	}
};

inline
void adaptive_hap_matrix::set(unsigned int row, unsigned int col, unsigned char bit) {
	unsigned char * buf = dense_rows[row];
	assert(buf != nullptr);
	unsigned int bitcol = col % 8;
	unsigned long int addr = col / 8;
	unsigned char mask = ~(1 << (7 - bitcol));
	buf[addr] &= mask;
	buf[addr] |= (bit << (7 - bitcol));
}

inline
unsigned char adaptive_hap_matrix::get(unsigned int row, unsigned int col) const {
	const unsigned char * buf = dense_rows[row];
	if (buf) return (buf[col/8] >> (7 - (col % 8))) & 1;
	const std::vector < uint32_t > & exceptions = sparse_idx[row];
	const bool is_exception = std::binary_search(exceptions.begin(), exceptions.end(), (uint32_t)col);
	return is_exception ? (unsigned char)(1 - sparse_default[row]) : sparse_default[row];
}

#endif
