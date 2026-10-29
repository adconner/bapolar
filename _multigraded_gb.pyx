# distutils: language = c++
"""Native Singular pair pruning; use multigraded_gb.py for validation/options.

Every generator passed here is homogeneous and inside the requested downset.
Parameters have group -1 and contribute zero to the physical multidegree.
"""
from sage.libs.singular.decl cimport ideal, ring, currRing, id_Delete, idSkipZeroes
from sage.rings.polynomial.multi_polynomial_ideal_libsingular cimport (
    sage_ideal_to_singular_ideal, singular_ideal_to_sage_sequence)
from cysignals.signals cimport sig_on, sig_off
from libcpp.vector cimport vector

cdef extern from *:
    """
    #include "kernel/GBEngine/kstd1.h"
    #include "kernel/GBEngine/kutil.h"
    #include <algorithm>
    #include <vector>

    struct BapolarDegreeContext {
      std::vector<int> groups;
      std::vector<std::vector<int>> caps;
      std::vector<long> degree;
      BapolarDegreeContext *previous;
      long callbacks, skipped, bad;
      int error;
      BapolarDegreeContext(const std::vector<int> &g,
                           const std::vector<std::vector<int>> &c)
        : groups(g), caps(c), degree(c[0].size(), 0), previous(NULL),
          callbacks(0), skipped(0), bad(0), error(0) {}
    };

    // Singular itself uses a global current ring. The GIL remains held during
    // this call. A context stack also restores our state after an exception.
    static BapolarDegreeContext *bapolar_context = NULL;

    static BapolarDegreeContext *bapolar_begin(
        const std::vector<int> &groups,
        const std::vector<std::vector<int>> &caps) {
      BapolarDegreeContext *c = new BapolarDegreeContext(groups, caps);
      c->previous = bapolar_context;
      bapolar_context = c;
      return c;
    }

    static void bapolar_end(BapolarDegreeContext *c) {
      bapolar_context = c->previous;
      delete c;
    }

    static bool bapolar_fits(poly p, ring owner, BapolarDegreeContext *c) {
      std::fill(c->degree.begin(), c->degree.end(), 0);
      for (unsigned j = 0; j < c->groups.size(); j++) {
        const int axis = c->groups[j];
        if (axis >= 0) c->degree[axis] += p_GetExp(p, j+1, owner);
      }
      for (const auto &cap : c->caps) {
        bool fits = true;
        for (unsigned axis = 0; axis < c->degree.size(); axis++) {
          if (c->degree[axis] > cap[axis]) { fits = false; break; }
        }
        if (fits) return true;
      }
      return false;
    }

    static void bapolar_abort(kStrategy strat) {
      // Finish the native computation normally before reporting an invariant
      // failure in Python, so Singular can release its strategy structures.
      while (strat->Ll >= 0)
        deleteInL(strat->L, &strat->Ll, strat->Ll, strat);
    }

    static BOOLEAN bapolar_prune(kStrategy strat) {
      BapolarDegreeContext *c = bapolar_context;
      c->callbacks++;

      // The callback runs after enterS/enterpairs. For Q=NULL, initSL places
      // every input generator into L and leaves S empty, so the first item
      // processed is a relevant input generator. After each insertion this
      // callback removes all irrelevant pending pairs before the next item is
      // selected. A zero reduction creates no pairs. Thus no irrelevant pair
      // reaches reduction, provided the input generators were prefiltered.
      // This is the queue-deletion API also used by Singular customstd.cc.
      poly inserted;
      ring inserted_ring;
      strat->P.GetLm(inserted, inserted_ring);
      if (inserted == NULL) {
        c->error = 1;
        bapolar_abort(strat);
        return FALSE;
      }
      if (!bapolar_fits(inserted, inserted_ring, c)) {
        c->bad++;
        bapolar_abort(strat);
        return FALSE;
      }

      for (int j = strat->Ll; j >= 0; j--) {
        // Pair LCMs belong to currRing. An input/lazily deferred polynomial
        // may lack an LCM; GetLm returns its actual ring without allocation,
        // including the smaller tail-ring representation used by Singular.
        poly p = strat->L[j].lcm;
        ring owner = currRing;
        if (p == NULL) strat->L[j].GetLm(p, owner);
        if (p == NULL) {
          c->error = 1;
          bapolar_abort(strat);
          return FALSE;
        }
        if (!bapolar_fits(p, owner, c)) {
          // deleteInL cleans short/shared tails and shifts higher entries
          // down, so deleting while scanning backwards preserves the scan.
          deleteInL(strat->L, &strat->Ll, j, strat);
          c->skipped++;
        }
      }
      return FALSE;  // P itself was not changed.
    }

    static ideal bapolar_std(ideal I) {
      // Bypass optional kStd2 Hilbert heuristics: the callback must run.
      return kStd_internal(I, NULL, testHomog, NULL, NULL, 0, 0, NULL,
                           bapolar_prune);
    }
    """
    cppclass BapolarDegreeContext:
        long callbacks
        long skipped
        long bad
        int error
    BapolarDegreeContext *bapolar_begin(
        const vector[int] &, const vector[vector[int]] &) except +
    void bapolar_end(BapolarDegreeContext *)
    ideal *bapolar_std(ideal *) except +


def truncated_std(I, groups, caps):
    """Return (basis, callbacks, skipped_pairs, bad_insertions).

    The Python entry point validates multihomogeneity, prefilters generators,
    and selects standard Singular options with scalar bounds disabled.
    """
    cdef vector[int] gs = groups
    cdef vector[vector[int]] cs = caps
    cdef BapolarDegreeContext *context = NULL
    cdef ideal *i = NULL
    cdef ideal *out = NULL
    cdef ring *r = NULL
    if not caps or I.is_zero():
        return [I.ring().zero()], 0, 0, 0
    if len(groups) != I.ring().ngens():
        raise ValueError('one group index is required per variable')
    if any(len(cap) != len(caps[0]) for cap in caps):
        raise ValueError('all multidegree bounds must have the same length')
    if any(g < -1 or g >= len(caps[0]) for g in groups):
        raise ValueError('invalid variable group index')
    try:
        context = bapolar_begin(gs, cs)
        i = sage_ideal_to_singular_ideal(I)
        r = currRing
        sig_on()
        try:
            out = bapolar_std(i)
        finally:
            sig_off()
        if context.error:
            raise RuntimeError('Singular queued a polynomial without a leading monomial')
        idSkipZeroes(out)
        result = singular_ideal_to_sage_sequence(out, r, I.ring())
        return result, context.callbacks, context.skipped, context.bad
    finally:
        if out != NULL:
            id_Delete(&out, r)
        if i != NULL:
            id_Delete(&i, r)
        if context != NULL:
            bapolar_end(context)
