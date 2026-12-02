/*****************************************************************************

AUTHORS

  Jeffrey E. Barrick <jeffrey.e.barrick@gmail.com>
  David B. Knoester

LICENSE AND COPYRIGHT

  Copyright (c) 2008-2010 Michigan State University
  Copyright (c) 2011-2025 The University of Texas at Austin
  Copyright (c) 2025-     Michigan State University

  breseq is free software; you can redistribute it and/or modify it under the
  terms of the GNU General Public License as published by the Free Software
  Foundation; either version 2, or (at your option) any later version.

*****************************************************************************/

#ifndef _BRESEQ_KMER_INDEX_H_
#define _BRESEQ_KMER_INDEX_H_

#include "common.h"

namespace breseq {

  // Every position of every reference sequence, keyed by the 2-bit packed k-mer that starts
  // there (forward strand only; a reverse-strand seed is looked up as its reverse complement).
  // Entries pack the k-mer into the high 32 bits and a global position into the low 32, so the
  // key length is capped at 16 bases; a longer seed is verified against the sequence after the
  // lookup. Sorting once costs well under a second for a bacterial genome, after which every
  // seed is a binary search instead of a scan of the whole genome.
  //
  // Circular sequences are NOT wrapped: a k-mer across an origin is never indexed. That is what
  // the users want -- bowtie2 aligns to a linear index, so no read is ever placed contiguously
  // across an origin either.
  struct cKmerIndex {
    int32_t          key_length = 0;
    vector<uint64_t> entries;
    vector<uint32_t> seq_offset;   // global position where each sequence starts; last = total

    static bool pack(const string& s, size_t start, int32_t len, uint64_t& key)
    {
      key = 0;
      for (int32_t i = 0; i < len; i++) {
        uint64_t code;
        switch (s[start + i]) {
          case 'A': code = 0; break;
          case 'C': code = 1; break;
          case 'G': code = 2; break;
          case 'T': code = 3; break;
          default: return false;
        }
        key = (key << 2) | code;
      }
      return true;
    }

    void build(const vector<string>& fwd, int32_t seed_length)
    {
      key_length = min(seed_length, 16);
      entries.clear();
      seq_offset.assign(1, 0);
      size_t total = 0;
      for (size_t tid = 0; tid < fwd.size(); tid++) {
        total += fwd[tid].size();
        seq_offset.push_back(total);
      }
      ASSERT(total < 0xFFFFFFFFull, "Reference sequences are too long to build a k-mer index of.");
      entries.reserve(total);

      const uint64_t mask = (1ull << (2 * key_length)) - 1;
      for (size_t tid = 0; tid < fwd.size(); tid++) {
        const string& s = fwd[tid];
        uint64_t key = 0;
        int32_t valid = 0;   // how many consecutive ACGT bases end at the current position
        for (size_t i = 0; i < s.size(); i++) {
          uint64_t code;
          switch (s[i]) {
            case 'A': code = 0; break;
            case 'C': code = 1; break;
            case 'G': code = 2; break;
            case 'T': code = 3; break;
            default: code = 4; break;
          }
          if (code == 4) { valid = 0; key = 0; continue; }
          key = ((key << 2) | code) & mask;
          valid++;
          if (valid >= key_length) {
            uint64_t pos = seq_offset[tid] + i + 1 - key_length;
            entries.push_back((key << 32) | pos);
          }
        }
      }
      sort(entries.begin(), entries.end());
    }

    // The range of index entries carrying the first key_length bases of s starting at offset.
    // False if those bases are not all ACGT.
    bool range(const string& s, size_t offset,
               vector<uint64_t>::const_iterator& lo, vector<uint64_t>::const_iterator& hi) const
    {
      uint64_t key;
      if (!pack(s, offset, key_length, key)) return false;
      lo = lower_bound(entries.begin(), entries.end(), key << 32);
      // The range ends after the last entry carrying this key. Not lower_bound of (key + 1) << 32:
      // a 16-base key fills all 32 bits, so for sixteen T's that wraps to 0, hi lands on
      // begin(), and a loop over the range walks off the end of the index.
      hi = upper_bound(lo, entries.end(), (key << 32) | 0xFFFFFFFFull);
      return true;
    }

    // Global positions of every exact occurrence of the first key_length bases of seed.
    void find(const string& seed, vector<uint32_t>& positions) const
    {
      positions.clear();
      vector<uint64_t>::const_iterator lo, hi;
      if (!range(seed, 0, lo, hi)) return;
      for (; lo != hi; lo++) positions.push_back(static_cast<uint32_t>(*lo & 0xFFFFFFFFull));
    }

    void locate(uint32_t global, uint32_t& tid, uint32_t& pos) const
    {
      vector<uint32_t>::const_iterator it = upper_bound(seq_offset.begin(), seq_offset.end(), global);
      tid = (it - seq_offset.begin()) - 1;
      pos = global - seq_offset[tid];
    }
  };

  // Does a string occur exactly, on either strand, anywhere in a set of reference sequences?
  //
  // Built for testing many read-length windows: a query seeds on whichever of a few key-length
  // offsets has the fewest index hits, so a window that starts inside a low-complexity tract or a
  // high-copy repeat does not verify hundreds of candidate placements, then compares each
  // candidate in full. A window shorter than the key, or with no seed offset free of non-ACGT
  // bases, never occurs.
  class cReferenceExactMatcher {
  public:
    void build(const vector<string>& sequences, int32_t key_length = 16)
    {
      m_fwd = sequences;
      m_index.build(m_fwd, key_length);
    }

    bool occurs(const string& window) const
    {
      if (static_cast<int32_t>(window.size()) < m_index.key_length) return false;
      if (occurs_forward(window)) return true;
      return occurs_forward(reverse_complement(window));
    }

  private:
    bool occurs_forward(const string& w) const
    {
      const int32_t len = static_cast<int32_t>(w.size());
      const int32_t k = m_index.key_length;

      // Candidate seed offsets: the start, the middle and the end of the window.
      const int32_t offsets[3] = { 0, (len - k) / 2, len - k };
      bool have_best = false;
      int32_t best_offset = 0;
      vector<uint64_t>::const_iterator best_lo, best_hi;
      for (int32_t i = 0; i < 3; i++) {
        vector<uint64_t>::const_iterator lo, hi;
        if (!m_index.range(w, offsets[i], lo, hi)) continue;
        if (!have_best || ((hi - lo) < (best_hi - best_lo))) {
          have_best = true;
          best_offset = offsets[i];
          best_lo = lo;
          best_hi = hi;
        }
      }
      if (!have_best) return false;

      for (vector<uint64_t>::const_iterator it = best_lo; it != best_hi; it++) {
        uint32_t tid, pos;
        m_index.locate(static_cast<uint32_t>(*it & 0xFFFFFFFFull), tid, pos);
        const int64_t start = static_cast<int64_t>(pos) - best_offset;
        if (start < 0) continue;
        if (start + len > static_cast<int64_t>(m_fwd[tid].size())) continue;
        if (m_fwd[tid].compare(static_cast<size_t>(start), static_cast<size_t>(len), w) == 0) return true;
      }
      return false;
    }

    vector<string> m_fwd;
    cKmerIndex     m_index;
  };

} // namespace breseq

#endif
