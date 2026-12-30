// Copyright 2024-2026 keplertech.io
// SPDX-License-Identifier: Apache-2.0

#include "BoolExprCache.h"
#include <tbb/concurrent_unordered_map.h>
#include <tbb/tbb_allocator.h>
#include <atomic>
#include <cassert>
#include <cstdint>
#include <memory>
#include <tuple>
#include "BoolExpr.h"

namespace KEPLER_FORMAL {

// atomic id counter
std::atomic<size_t> BoolExprCache::lastID_{1};
std::atomic<size_t> BoolExprCache::generation_{0};
size_t BoolExprCache::numMiss_ = 0;
size_t BoolExprCache::numQuaries_ = 0;
size_t BoolExprCache::numHit_ = 0;

// Tuple key: (op,varId,lid,rid) using pointer identity for children
using TupleKey = std::tuple<uint32_t, uint64_t, uint64_t, uint64_t>;

// hasher for TupleKey
struct TupleKeyHasher {
  size_t operator()(TupleKey const& t) const noexcept {
    uint64_t a = static_cast<uint64_t>(std::get<0>(t));
    uint64_t b = std::get<1>(t);
    uint64_t c = std::get<2>(t);
    uint64_t d = std::get<3>(t);
    uint64_t x = a;
    x = (x * 11400714819323198485ull) ^
        (b + 0x9e3779b97f4a7c15ull + (x << 6) + (x >> 2));
    x ^= (c + 0x9e3779b97f4a7c15ull + (x << 6) + (x >> 2));
    x ^= (d + 0x9e3779b97f4a7c15ull + (x << 6) + (x >> 2));
    return static_cast<size_t>(x ^ (x >> 32));
  }
};

struct TupleKeyEq {
  bool operator()(TupleKey const& a, TupleKey const& b) const noexcept {
    return a == b;
  }
};

using ValueT = std::shared_ptr<BoolExpr>;
using PairT = std::pair<const TupleKey, ValueT>;
using TbbAlloc = tbb::tbb_allocator<PairT>;

// concurrent map using tbb allocator
using SingleMap = tbb::concurrent_unordered_map<TupleKey,
                                                ValueT,
                                                TupleKeyHasher,
                                                TupleKeyEq,
                                                TbbAlloc>;

struct BoolExprCache::Impl {
  SingleMap table;
};

BoolExprCache::Impl& BoolExprCache::impl() {
  // Large SEC regressions can create millions of hash-consed BoolExpr nodes.
  // Releasing that cache through a function-local static destructor made the
  // proof finish quickly but then spend minutes in process shutdown.  Keep the
  // production cache alive until process exit and let the OS reclaim it; tests
  // and long-lived embedding flows still use destroy() for explicit cleanup.
  static Impl* instance = new Impl();
  return *instance;
}

struct BoolExprCache::ScopedContext::State {
  SingleMap table;
  size_t lastID;
  size_t numQuaries;
  size_t numMiss;
  size_t numHit;
};

BoolExprCache::ScopedContext::ScopedContext() : state_(new State()) {
  // Complete allocation before taking ownership of any pre-existing cache.
  auto& table = BoolExprCache::impl().table;
  table.swap(state_->table);
  state_->lastID = lastID_.exchange(1, std::memory_order_relaxed);
  state_->numQuaries = numQuaries_;
  state_->numMiss = numMiss_;
  state_->numHit = numHit_;
  numQuaries_ = numMiss_ = numHit_ = 0;
}

BoolExprCache::ScopedContext::~ScopedContext() {
  auto& table = BoolExprCache::impl().table;
  table.clear();
  generation_.fetch_add(1, std::memory_order_relaxed);
  table.swap(state_->table);
  lastID_.store(state_->lastID, std::memory_order_relaxed);
  numQuaries_ = state_->numQuaries;
  numMiss_ = state_->numMiss;
  numHit_ = state_->numHit;
}

static inline TupleKey make_tuple_key(Op op,
                                      size_t varId,
                                      BoolExpr* lptr,
                                      BoolExpr* rptr) noexcept {
  // use pointer identity as integer; nullptr -> 0
  auto lid = reinterpret_cast<uint64_t>(lptr);
  auto rid = reinterpret_cast<uint64_t>(rptr);
  return TupleKey{static_cast<uint32_t>(op), static_cast<uint64_t>(varId), lid,
                  rid};
}

BoolExpr* BoolExprCache::getExpression(Key const& k) {
  BoolExpr* lptr = k.l;
  BoolExpr* rptr = k.r;
  TupleKey tk = make_tuple_key(k.op, k.varId, lptr, rptr);
  if (k.l == nullptr || k.r == nullptr) {
    if (k.l == nullptr) {
      tk = make_tuple_key(k.op, k.varId, rptr, nullptr);
    } else if (k.r == nullptr) {
      tk = make_tuple_key(k.op, k.varId, lptr, nullptr);
    } else {
      // both null
      tk = make_tuple_key(k.op, k.varId, nullptr, nullptr);
    }
  } else if (*k.l <= *k.r) {
    // enforce canonical order for commutative ops
    tk = make_tuple_key(k.op, k.varId, rptr, lptr);
  } else {
    tk = make_tuple_key(k.op, k.varId, lptr, rptr);
  }

  auto& tbl = impl().table;

  numQuaries_ += 1;
  // quick lookup
  auto it = tbl.find(tk);
  if (it != tbl.end()) {
    size_t id = lastID_.fetch_add(1, std::memory_order_relaxed) + 1;
    // it->second->setIndex(id);
    assert(it->second != nullptr);
    numHit_ += 1;
    // printf("######### numHit: %lu\n", numHit_);
    return it->second.get();
  }

  // construct new BoolExpr. We need shared_ptr owners for children if they
  // exist.

  // use new because constructor may be non-public
  std::shared_ptr<BoolExpr> newptr(new BoolExpr(k.op, k.varId, lptr ? lptr : nullptr, rptr ? rptr : nullptr));

  // assign id atomically
  size_t id = lastID_.fetch_add(1, std::memory_order_relaxed) + 1;
  // newptr->setIndex(id);

  // insert; if another thread inserted concurrently, use that one
  auto pr = tbl.insert({tk, newptr});
  // print size of cache

  if (!pr.second) {
    // delete newptr;
    //  destroy newptr

    return pr.first->second.get();
  }
  numMiss_ += 1;
  // printf("miss rate: %lf\n", (double) numHit_ / (double) numMiss_);
  // printf("size of cache: %lu\n", tbl.size());
  
  return newptr.get();
}

void BoolExprCache::destroy() {
  // delete all stored std::shared_ptr<BoolExpr>
  // for (auto& kv : impl().table) {
  //   delete kv.second;
  // }
  impl().table.clear();
  generation_.fetch_add(1, std::memory_order_relaxed);
}

size_t BoolExprCache::generation() {
  return generation_.load(std::memory_order_relaxed);
}

}  // namespace KEPLER_FORMAL
