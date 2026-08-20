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
#include "boost/serialization/vector.hpp"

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

	void set(unsigned int row, unsigned int col, unsigned char bit);
	unsigned char get(unsigned int row, unsigned int col) const;

	bool is_sparse(unsigned int row) const { return dense_rows[row] == nullptr; }
	const std::vector < uint32_t > & get_minor_haps(unsigned int row) const {
		static const std::vector < uint32_t > empty;
		return is_sparse(row) ? sparse_idx[row] : empty;
	}

	unsigned long int bytes_used() const;

	friend class boost::serialization::access;
	template<class Archive>
	void serialize(Archive & ar, const unsigned int version)
	{
		ar & n_cols;
		ar & n_rows;
		ar & n_bytes_per_row;

		if (Archive::is_loading::value)
		{
			dense_rows = std::vector < unsigned char * > (n_rows, nullptr);
			sparse_idx = std::vector < std::vector < uint32_t > > (n_rows);
			sparse_default = std::vector < unsigned char > (n_rows, 0);
		}

		for (unsigned long int row = 0 ; row < n_rows ; row++)
		{
			unsigned char flag = Archive::is_loading::value ? 0 : (dense_rows[row] ? 0 : 1);
			ar & flag;
			if (flag == 0)
			{
				if (Archive::is_loading::value) dense_rows[row] = (unsigned char*)std::malloc(n_bytes_per_row);
				ar & boost::serialization::make_array<unsigned char>(dense_rows[row], n_bytes_per_row);
			}
			else
			{
				ar & sparse_default[row];
				ar & sparse_idx[row];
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
