#ifndef POPCOUNT_H
#define POPCOUNT_H

/******************************************************************************/

/**
 * @file popcount.h
 * @brief Popcount for the bit-packed kernels (pairwise_bitpacked.h for IBS,
 *   KING, allele sharing and the GRM; ld_bitpacked.cpp for r^2), with the
 *   POPCNT instruction chosen at run time on x86.
 *
 * @details The default x86-64 target used to compile R packages does not
 *   include the POPCNT instruction, so __builtin_popcountll would call a slow
 *   software routine. On x86 (PW_X86_POPCNT), the kernels are therefore
 *   compiled a second time, in functions with
 *   __attribute__((target("popcnt"))) into which the body of the kernel
 *   (always inlined, PW_ALWAYS_INLINE) and pw_popcount() are inlined, and
 *   the version for the CPU is chosen at run time with pw_cpu_has_popcnt()
 *   (virtually all x86 CPUs have POPCNT). On other architectures (e.g.
 *   arm64), the builtin already maps to a fast instruction, and only the
 *   generic version is compiled. No compiler flags are needed either way.
 */

/******************************************************************************/

#include <cstdint>

#if defined(__GNUC__) && (defined(__x86_64__) || defined(__i386__))
#define PW_X86_POPCNT 1
#endif

#if defined(__GNUC__)
#define PW_ALWAYS_INLINE inline __attribute__((always_inline))
#else
#define PW_ALWAYS_INLINE inline
#endif

/**
 * @brief The number of bits set in a 64-bit word (the POPCNT instruction in
 *   functions compiled for it, see above).
 */
PW_ALWAYS_INLINE uint32_t pw_popcount(uint64_t x) {
  return static_cast<uint32_t>(__builtin_popcountll(x));
}

#ifdef PW_X86_POPCNT
/**
 * @brief Whether this x86 CPU has the POPCNT instruction.
 */
inline bool pw_cpu_has_popcnt() {
  return __builtin_cpu_supports("popcnt");
}
#endif

/******************************************************************************/

#endif // POPCOUNT_H
