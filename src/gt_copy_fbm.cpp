/******************************************************************************/

#include <bigstatsr/BMCodeAcc.h>
#include <cstring>
#include "fbm_geno_codes.h"

/******************************************************************************/

/**
 * @brief Copy a subset of the raw bytes of a FBM.code256 into another
 *   FBM.code256 (for rbind() and gt_update_backingfile()).
 *
 * @details Column j of `BM_to` is filled with column colInd[j] of `BM_from`,
 *   restricted (and ordered) to the rows rowInd, and written from row
 *   `row_offset` onwards (so that two FBMs can be stacked by rows, e.g. by
 *   rbind()). The raw bytes are recoded with `copy_lut` (a lookup table of
 *   256 values; usually 0:255, so that bytes are copied as they are, and the
 *   copy works for any code256), except for the loci flagged in `swap`,
 *   whose bytes are recoded with `swap_lut` to swap the reference and
 *   alternate alleles. The tables also translate the bytes when the two
 *   FBMs have different code256 (see code256_translation_lut() in R); a
 *   value of -1 marks a raw value that the code256 of `BM_to` can not
 *   store: the copy then stops at the first such raw value met, and returns
 *   it, so that the caller can stop with an informative error. Tables
 *   without -1 are applied without any check (as for a plain copy).
 *
 * @param BM_from the FBM.code256 to copy from
 * @param BM_to the FBM.code256 to copy to (with length(colInd) columns, and
 *   at least row_offset + length(rowInd) rows)
 * @param rowInd the (1-based) rows of BM_from to copy
 * @param colInd the (1-based) columns of BM_from to copy
 * @param col_offset the (0-based) column of BM_to where the copy starts
 * @param row_offset the (0-based) row of BM_to where the copy starts
 * @param swap a logical vector (one value per element of colInd) flagging
 *   the loci where alleles are swapped, or an empty vector (no swapping);
 *   NA is an error (it is neither a swap nor a copy)
 * @param swap_lut a vector of 256 values giving the new raw value of each
 *   raw value at swapped loci
 * @param copy_lut a vector of 256 values giving the new raw value of each
 *   raw value at the other loci (0:255 to copy the bytes as they are)
 * @return -1 if all the bytes were copied, otherwise the first raw value of
 *   `BM_from` met whose new value is -1 in its table (the copy stops there)
 */
// [[Rcpp::export]]
int gt_copy_fbm(Environment BM_from,
                 Environment BM_to,
                 const IntegerVector& rowInd,
                 const IntegerVector& colInd,
                 const int col_offset,
                 const int row_offset,
                 const LogicalVector& swap,
                 const IntegerVector& swap_lut,
                 const IntegerVector& copy_lut) {
  XPtr<FBM> xp_from = BM_from["address"];
  XPtr<FBM_RW> xp_to = BM_to["address_rw"];
  const unsigned char* from_ptr =
    static_cast<const unsigned char*>(xp_from->matrix());
  unsigned char* to_ptr = static_cast<unsigned char*>(xp_to->matrix());
  size_t n_from = xp_from->nrow(); // number of rows of the source FBM
  size_t m_from = xp_from->ncol(); // number of columns of the source FBM
  size_t n_to = xp_to->nrow(); // number of rows of the destination FBM
  size_t m_to = xp_to->ncol(); // number of columns of the destination FBM

  size_t n = rowInd.size(); // number of rows to copy
  size_t m = colInd.size(); // number of columns to copy
  bool any_swap = swap.size() > 0;

  // check that all indices are within the FBMs
  if ((row_offset < 0) || ((size_t) row_offset + n > n_to) ||
      (col_offset < 0) || ((size_t) col_offset + m > m_to)) {
    stop("the destination FBM is too small for the copy");
  }
  // checked 0-based rows, and checked columns (used as colInd[j] - 1 below)
  const std::vector<size_t> rows =
    fbm_offsets(rowInd, n_from,
                "'rowInd' is out of the bounds of the source FBM");
  fbm_check_indices(colInd, m_from,
                    "'colInd' is out of the bounds of the source FBM");
  if (any_swap && ((size_t) swap.size() != m)) {
    stop("'swap' should have one value per column");
  }
  // (NA would otherwise be taken as FALSE below, i.e. the bytes copied
  // without swapping; the callers in R never give NA)
  for (R_xlen_t j = 0; j < swap.size(); j++) {
    if (swap[j] == NA_LOGICAL) {
      stop("'swap' should not contain NA");
    }
  }
  if ((swap_lut.size() != 256) || (copy_lut.size() != 256)) {
    stop("'swap_lut' and 'copy_lut' should have 256 elements");
  }
  // (-1 marks the raw values that can not be translated)
  bool any_untranslatable = false;
  for (int b = 0; b < 256; b++) {
    if ((swap_lut[b] < -1) || (swap_lut[b] > 255) ||
        (copy_lut[b] < -1) || (copy_lut[b] > 255)) {
      stop("'swap_lut' and 'copy_lut' should only contain values from -1 to 255");
    }
    if ((swap_lut[b] == -1) || (copy_lut[b] == -1)) {
      any_untranslatable = true;
    }
  }

  if (!any_untranslatable) {
    // lookup tables of raw values: at loci that are not swapped (usually
    // unchanged), and with swapped alleles
    unsigned char same[256], swapped[256];
    bool same_is_identity = true;
    for (int b = 0; b < 256; b++) {
      same[b] = (unsigned char) copy_lut[b];
      swapped[b] = (unsigned char) swap_lut[b];
      if (copy_lut[b] != b) {
        same_is_identity = false;
      }
    }

    bool contig_rows = true;
    for (size_t i = 1; i < n; i++) {
      if (rows[i] != rows[0] + i) {
        contig_rows = false;
        break;
      }
    }
    const size_t row_base = (n > 0) ? rows[0] : 0;

    if (contig_rows) {
      for (size_t j = 0; j < m; j++) {
        const unsigned char* col_from =
          from_ptr + n_from * (colInd[j] - 1) + row_base;
        unsigned char* col_to = to_ptr + n_to * (col_offset + j) + row_offset;
        const bool do_swap = any_swap && (swap[j] == TRUE);
        if (!do_swap && same_is_identity) {
          if (n > 0) {
            std::memcpy(col_to, col_from, n);
          }
        } else {
          const unsigned char* lut = do_swap ? swapped : same;
          for (size_t i = 0; i < n; i++) {
            col_to[i] = lut[col_from[i]];
          }
        }
      }
    } else {
      for (size_t j = 0; j < m; j++) {
        const unsigned char* col_from = from_ptr + n_from * (colInd[j] - 1);
        unsigned char* col_to = to_ptr + n_to * (col_offset + j) + row_offset;
        const bool do_swap = any_swap && (swap[j] == TRUE);
        if (!do_swap && same_is_identity) {
          for (size_t i = 0; i < n; i++) {
            col_to[i] = col_from[rows[i]];
          }
        } else {
          const unsigned char* lut = do_swap ? swapped : same;
          for (size_t i = 0; i < n; i++) {
            col_to[i] = lut[col_from[rows[i]]];
          }
        }
      }
    }
    return -1;
  }

  // the same copy, checking each new value: the tables are kept as int, so
  // that -1 (a raw value that can not be translated) can be recognised
  int same_int[256], swapped_int[256];
  for (int b = 0; b < 256; b++) {
    same_int[b] = copy_lut[b];
    swapped_int[b] = swap_lut[b];
  }
  for (size_t j = 0; j < m; j++) {
    const unsigned char* col_from = from_ptr + n_from * (colInd[j] - 1);
    unsigned char* col_to = to_ptr + n_to * (col_offset + j) + row_offset;
    const int* lut =
      (any_swap && (swap[j] == TRUE)) ? swapped_int : same_int;
    for (size_t i = 0; i < n; i++) {
      unsigned char raw = col_from[rows[i]];
      int new_raw = lut[raw];
      if (new_raw < 0) {
        // stop at the first raw value that can not be translated
        return raw;
      }
      col_to[i] = (unsigned char) new_raw;
    }
  }
  return -1;
}

/******************************************************************************/
