// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Oliver Kohlbacher $
// $Authors: Oliver Kohlbacher $
// --------------------------------------------------------------------------
//
// Minimal stand-in for tbb::concurrent_queue (only what ips4o uses: push, try_pop, empty); see ../../README.OpenMS.md
#pragma once
#include <atomic>
#include <deque>
#include <mutex>
namespace tbb {
template <class T> class concurrent_queue {
 public:
  void push(const T& v) { std::lock_guard<std::mutex> g(m_); q_.push_back(v); n_.fetch_add(1, std::memory_order_release); }
  bool try_pop(T& v) {
    if (n_.load(std::memory_order_acquire) == 0) return false;
    std::lock_guard<std::mutex> g(m_);
    if (q_.empty()) return false;
    v = q_.front(); q_.pop_front(); n_.fetch_sub(1, std::memory_order_release); return true;
  }
  bool empty() const { return n_.load(std::memory_order_acquire) == 0; }
 private:
  std::mutex m_; std::deque<T> q_; std::atomic<long> n_{0};
};
}
