// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
// 
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Marc Sturm $
// --------------------------------------------------------------------------

#include <OpenMS/CONCEPT/ClassTest.h>
#include <OpenMS/test_config.h>

///////////////////////////

#ifdef _OPENMP
#include <omp.h>
#endif

#include <OpenMS/METADATA/MetaInfoRegistry.h>

#include <atomic>
#include <cstdlib>
#include <new>
#include <string>
#include <thread>
#include <vector>

// The fault-injection section below replaces the global operator new of this test program; the replacement must also
// receive the allocations of libOpenMS. That is the case on Linux (and checked at run time); elsewhere, or if
// OPENMS_TEST_NO_FAULT_INJECTION is defined, the section is skipped with a message.
#if defined(__linux__) && !defined(OPENMS_TEST_NO_FAULT_INJECTION)
#define FAULT_INJECTION_TESTS 1
#else
#define FAULT_INJECTION_TESTS 0
#endif

#if FAULT_INJECTION_TESTS
// Armed on one thread, the n-th allocation of that thread after arming throws std::bad_alloc. Over-aligned allocations
// (operator new with std::align_val_t) are not replaced and not counted.
namespace AllocFault
{
  thread_local long countdown = 0;
  thread_local bool fired = false;
  void arm(long n) { fired = false; countdown = n; }
  void disarm() { countdown = 0; }
}
void* operator new(std::size_t size)
{
  if (AllocFault::countdown > 0 && --AllocFault::countdown == 0)
  {
    AllocFault::fired = true;
    throw std::bad_alloc();
  }
  if (void* p = std::malloc(size == 0 ? 1 : size)) return p;
  throw std::bad_alloc();
}
void* operator new[](std::size_t size) { return ::operator new(size); }
void* operator new(std::size_t size, const std::nothrow_t&) noexcept
{
  try { return ::operator new(size); } catch (...) { return nullptr; }
}
void* operator new[](std::size_t size, const std::nothrow_t&) noexcept
{
  try { return ::operator new(size); } catch (...) { return nullptr; }
}
void operator delete(void* p) noexcept { std::free(p); }
void operator delete[](void* p) noexcept { std::free(p); }
void operator delete(void* p, std::size_t) noexcept { std::free(p); }
void operator delete[](void* p, std::size_t) noexcept { std::free(p); }
void operator delete(void* p, const std::nothrow_t&) noexcept { std::free(p); }
void operator delete[](void* p, const std::nothrow_t&) noexcept { std::free(p); }

namespace
{
  // whether the replacement of operator new above receives an allocation made inside libOpenMS (it does not, e.g., with
  // a statically linked C++ runtime); the name is built before arming and short enough to need no allocation
  bool allocFaultReachesLibOpenMS()
  {
    OpenMS::MetaInfoRegistry probe;
    const std::string name = "probe";
    AllocFault::arm(1);
    try
    {
      probe.registerName(name);
    }
    catch (const std::bad_alloc&)
    {
    }
    const bool fired = AllocFault::fired;
    AllocFault::disarm();
    return fired;
  }

  // the index of @p name in @p registry as a thread sees it whose cache is empty
  OpenMS::UInt freshIndex(const OpenMS::MetaInfoRegistry& registry, const std::string& name)
  {
    OpenMS::UInt index = 0;
    std::thread fresh([&registry, &name, &index] { index = registry.getIndex(name); });
    fresh.join();
    return index;
  }
}
#endif

///////////////////////////

START_TEST(MetaInfoRegistry, "$Id$")

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////

using namespace OpenMS;
using namespace std;

MetaInfoRegistry* test = nullptr;
MetaInfoRegistry* nullPointer = nullptr;
START_SECTION((MetaInfoRegistry()))
	test = new MetaInfoRegistry;
  TEST_NOT_EQUAL(test, nullPointer)
END_SECTION


START_SECTION((~MetaInfoRegistry()))
	delete test;
END_SECTION

MetaInfoRegistry mir;

START_SECTION((UInt registerName(const std::string& name, const std::string& description = "", const std::string& unit = "")))
{
	UInt testname = mir.registerName("testname", "this is just a test");
  TEST_EQUAL(testname, 1024);
	UInt retention_time = mir.registerName("retention time", "this is just another test", "sec");
  TEST_EQUAL(retention_time, 1025);
	UInt another_testname = mir.registerName("another testname", "i will be set later", "me too");
  TEST_EQUAL(another_testname, 1026);

  // names have to be ASCII; this is checked when a name is registered for the first time
  MetaInfoRegistry ascii_only;
  const std::string non_ascii = "gr\xC3\xB6\xC3\x9F" "e"; // UTF-8
  TEST_EXCEPTION(Exception::InvalidValue, ascii_only.registerName(non_ascii))
  // ... with a type of its own, which the file readers turn into a ParseError that names the file
  TEST_EXCEPTION_WITH_MESSAGE(Exception::InvalidMetaValueName, ascii_only.registerName(non_ascii),
                              "the value 'gr\xC3\xB6\xC3\x9F" "e' was used but is not valid; Meta value names must not contain non-ASCII characters!")
  TEST_EXCEPTION(Exception::InvalidValue, ascii_only.registerName("latin1 \xF6")) // any other 8-bit encoding
  TEST_EQUAL(ascii_only.getIndex(non_ascii), UInt(-1)) // nothing was registered
  const std::string printable_ascii = " !\"#$%&'()*+,-./0189:;<=>?@AZ[\\]^_`az{|}~";
  const UInt printable_index = ascii_only.registerName(printable_ascii);
  TEST_EQUAL(ascii_only.getIndex(printable_ascii), printable_index)
  TEST_STRING_EQUAL(ascii_only.getName(printable_index), printable_ascii)
}
END_SECTION

START_SECTION((void setDescription(UInt index, const std::string& description)))
	mir.setDescription(1026, "foo");
	TEST_STRING_EQUAL(mir.getDescription(1026), "foo")
END_SECTION

START_SECTION((void setDescription(const std::string& name, const std::string& description)))
	mir.setDescription("another testname", "bar");
	TEST_STRING_EQUAL(mir.getDescription(1026), "bar")
END_SECTION

START_SECTION((void setUnit(UInt index, const std::string& unit)))
	mir.setUnit(1026, "foo");
	TEST_STRING_EQUAL(mir.getUnit(1026), "foo")
END_SECTION

START_SECTION((void setUnit(const std::string& name, const std::string& unit)))
	mir.setUnit("another testname", "bar");
	TEST_STRING_EQUAL(mir.getUnit(1026), "bar")
END_SECTION

START_SECTION((UInt getIndex(const std::string& name) const))
	TEST_EQUAL(mir.getIndex("testname"), 1024)
	TEST_EQUAL(mir.getIndex("retention time"), 1025)
	TEST_EQUAL(mir.getIndex("isotopic_range"), 1)
	TEST_EQUAL(mir.getIndex("cluster_id"), 2)
  TEST_EQUAL(mir.getIndex("unregistered name"), UInt(-1))
END_SECTION

START_SECTION((std::string getName(UInt index) const))
	TEST_STRING_EQUAL(mir.getName(1), "isotopic_range")
	TEST_STRING_EQUAL(mir.getName(2), "cluster_id")
	TEST_STRING_EQUAL(mir.getName(3), "label")
	TEST_STRING_EQUAL(mir.getName(4), "icon")
	TEST_STRING_EQUAL(mir.getName(1024), "testname")
	TEST_STRING_EQUAL(mir.getName(1025), "retention time")
END_SECTION

START_SECTION((std::string getDescription(UInt index) const))
	TEST_STRING_EQUAL(mir.getDescription(1024), "this is just a test")
	TEST_STRING_EQUAL(mir.getDescription(1025), "this is just another test")
	TEST_STRING_EQUAL(mir.getDescription(1), "consecutive numbering of the peaks in an isotope pattern. 0 is the monoisotopic peak")
	TEST_STRING_EQUAL(mir.getDescription(2), "consecutive numbering of isotope clusters in a spectrum")
END_SECTION

START_SECTION((std::string getDescription(const std::string& name) const))
	TEST_STRING_EQUAL(mir.getDescription("testname"), "this is just a test")
	TEST_STRING_EQUAL(mir.getDescription("retention time"), "this is just another test")
	TEST_STRING_EQUAL(mir.getDescription("isotopic_range"), "consecutive numbering of the peaks in an isotope pattern. 0 is the monoisotopic peak")
	TEST_STRING_EQUAL(mir.getDescription("cluster_id"), "consecutive numbering of isotope clusters in a spectrum")
END_SECTION

START_SECTION((std::string getUnit(UInt index) const))
	TEST_STRING_EQUAL(mir.getUnit(1024), "")
	TEST_STRING_EQUAL(mir.getUnit(1025), "sec")
	TEST_STRING_EQUAL(mir.getUnit(1), "")
	TEST_STRING_EQUAL(mir.getUnit(2), "")
END_SECTION

START_SECTION((std::string getUnit(const std::string& name) const))
	TEST_STRING_EQUAL(mir.getUnit("testname"), "")
  TEST_STRING_EQUAL(mir.getUnit("retention time"), "sec")
	TEST_STRING_EQUAL(mir.getUnit("isotopic_range"), "")
	TEST_STRING_EQUAL(mir.getUnit("cluster_id"), "")
END_SECTION

START_SECTION((MetaInfoRegistry(const MetaInfoRegistry& rhs)))
	MetaInfoRegistry mir2(mir);
  TEST_EQUAL(mir2.getIndex("testname"), 1024)
  TEST_EQUAL(mir2.getIndex("retention time"), 1025)
	TEST_STRING_EQUAL(mir2.getName(1), "isotopic_range")
	TEST_STRING_EQUAL(mir2.getName(1024), "testname")
	TEST_STRING_EQUAL(mir2.getName(1025), "retention time")
	TEST_STRING_EQUAL(mir2.getDescription(1024), "this is just a test")
	TEST_STRING_EQUAL(mir2.getDescription(1025), "this is just another test")
	TEST_STRING_EQUAL(mir2.getDescription("testname"), "this is just a test")
	TEST_STRING_EQUAL(mir2.getDescription("retention time"), "this is just another test")
	TEST_STRING_EQUAL(mir2.getUnit(1024), "")
	TEST_STRING_EQUAL(mir2.getUnit(1025), "sec")
	TEST_STRING_EQUAL(mir2.getUnit("testname"), "")
	TEST_STRING_EQUAL(mir2.getUnit("retention time"), "sec")
END_SECTION

START_SECTION((MetaInfoRegistry& operator=(const MetaInfoRegistry& rhs)))
	MetaInfoRegistry mir2;
	mir2 = mir;
  TEST_EQUAL(mir2.getIndex("testname"), 1024)
  TEST_EQUAL(mir2.getIndex("retention time"), 1025)
	TEST_STRING_EQUAL(mir2.getName(1), "isotopic_range")
	TEST_STRING_EQUAL(mir2.getName(1024), "testname")
	TEST_STRING_EQUAL(mir2.getName(1025), "retention time")
	TEST_STRING_EQUAL(mir2.getDescription(1024), "this is just a test")
	TEST_STRING_EQUAL(mir2.getDescription(1025), "this is just another test")
	TEST_STRING_EQUAL(mir2.getDescription("testname"), "this is just a test")
	TEST_STRING_EQUAL(mir2.getDescription("retention time"), "this is just another test")
	TEST_STRING_EQUAL(mir2.getUnit(1024), "")
	TEST_STRING_EQUAL(mir2.getUnit(1025), "sec")
	TEST_STRING_EQUAL(mir2.getUnit("testname"), "")
	TEST_STRING_EQUAL(mir2.getUnit("retention time"), "sec")
END_SECTION

START_SECTION([EXTRA] multithreaded example)
{
  // All measurements are best of three (wall time, Linux, 8 threads)
  //
  // Serial execution of code:
  // 1e7 iterations -> 1.10 seconds
  // 1e6 iterations -> 0.31 seconds
  //
  // Parallel execution of code:
  // 1e7 iterations -> 3.41 seconds with omp critical
  // 1e7 iterations -> 4.30 seconds with std::mutex
  // 1e7 iterations -> ???  seconds with boost::shared_mutex
  //
  // 1e6 iterations -> 0.36 seconds with omp critical
  // 1e6 iterations -> 0.43 seconds with std::mutex
  // 1e6 iterations -> 5.96 seconds with boost::shared_mutex


   // 1e7 iterations with 1000 different values
  // Serial execution of code:
  // 1e7 iterations -> 6.84 seconds
  // 1e6 iterations -> 0.91 seconds
  //
  // Parallel execution of code:
  // 1e7 iterations -> 5.20 seconds with omp critical
  // 1e7 iterations -> 7.44 seconds with std::mutex
  // 1e7 iterations -> ???  seconds with boost::shared_mutex
  //
  // 1e6 iterations -> 0.55 seconds with omp critical
  // 1e6 iterations -> 0.78 seconds with std::mutex
  // 1e6 iterations -> 7.63 seconds with boost::shared_mutex

   // Note how the omp critical is 3x slower for the "same value" code than
  // serial code whereas it is slightly faster for the "1000 different values"
  // code.
  // The shared_mutex code is an order of magnitude slower (10-20x) for both
  // cases. It seems for this case, most case is spent in locking / unlocking
  // the mutex.
  int nr_iterations (1e6);
  int test = 0;
#pragma omp parallel for reduction(+: test)
  for (int k = 1; k < nr_iterations + 1; k++)
  {
#if 0
    std::string val = "newValue" + StringUtils::toStr(k%1000);
#else
    std::string val = "newValue";
#endif
    UInt index = mir.registerName(val);
    mir.setDescription(index, val);
    test += index;
  }
  TEST_EQUAL(test, 1027 * nr_iterations)
}
END_SECTION

START_SECTION([EXTRA] lookups served from the per-thread cache stay correct)
{
  // a name looked up before it is registered
  MetaInfoRegistry r;
  TEST_EQUAL(r.getIndex("later"), UInt(-1))
  TEST_EQUAL(r.getIndex("later"), UInt(-1)) // (cached as unregistered)
  const UInt later = r.registerName("later");
  TEST_EQUAL(r.getIndex("later"), later)
  TEST_EQUAL(r.registerName("later"), later)
  // ... and registered by another thread
  TEST_EQUAL(r.getIndex("elsewhere"), UInt(-1))
  UInt elsewhere = 0;
  std::thread other([&r, &elsewhere] { elsewhere = r.registerName("elsewhere"); });
  other.join();
  TEST_EQUAL(r.getIndex("elsewhere"), elsewhere)
  TEST_STRING_EQUAL(r.getName(elsewhere), "elsewhere")

  // operator= numbers the names anew
  MetaInfoRegistry a, b;
  const UInt a1 = a.registerName("first");
  const UInt a2 = a.registerName("second");
  b.registerName("second");
  b.registerName("third");
  const UInt b1 = b.registerName("first");
  TEST_EQUAL(a.getIndex("first"), a1)
  TEST_EQUAL(a.getIndex("second"), a2)
  TEST_EQUAL(a.getIndex("third"), UInt(-1))
  a = b;
  TEST_EQUAL(a.getIndex("first"), b1)
  TEST_EQUAL(a.registerName("first"), b1)
  TEST_EQUAL(a.getIndex("third"), b.getIndex("third"))
  TEST_NOT_EQUAL(a.getIndex("third"), UInt(-1))

  // two registries in turn
  MetaInfoRegistry c;
  c.registerName("only in c");
  for (int k = 0; k < 3; ++k)
  {
    TEST_EQUAL(c.getIndex("only in c"), 1024)
    TEST_EQUAL(r.getIndex("only in c"), UInt(-1))
    TEST_EQUAL(r.getIndex("later"), later)
    TEST_EQUAL(c.getIndex("later"), UInt(-1))
  }

  // a registry made where a destroyed one was
  alignas(MetaInfoRegistry) unsigned char storage[sizeof(MetaInfoRegistry)];
  MetaInfoRegistry* first = new (storage) MetaInfoRegistry();
  TEST_EQUAL(first->registerName("gone"), 1024)
  TEST_EQUAL(first->getIndex("gone"), 1024)
  first->~MetaInfoRegistry();
  MetaInfoRegistry* second = new (storage) MetaInfoRegistry();
  TEST_EQUAL(second->getIndex("gone"), UInt(-1))
  TEST_EQUAL(second->registerName("new"), 1024)
  TEST_EQUAL(second->getIndex("gone"), UInt(-1))
  second->~MetaInfoRegistry();
}
END_SECTION

START_SECTION([EXTRA] concurrent registration and lookup)
{
  // Threads register and look up overlapping names (some shared by all threads, some their own), while names are
  // added all the time: every index maps back to its name, and every thread sees the same index for a name.
  MetaInfoRegistry r;
  const int threads = 8, names = 300, rounds = 20;
  std::vector<std::vector<UInt>> seen(threads, std::vector<UInt>(names, UInt(-1)));
  std::atomic<int> bad{0};
  std::vector<std::thread> pool;
  for (int t = 0; t < threads; ++t)
  {
    pool.emplace_back([&r, &seen, &bad, t]
    {
      try
      {
        for (int round = 0; round < rounds; ++round)
        {
          for (int k = 0; k < names; ++k)
          {
            const std::string shared = "shared " + std::to_string((k * 7 + t) % names);
            const std::string own = "own " + std::to_string(t) + " " + std::to_string(k);
            const UInt i = r.registerName(shared);
            if (r.getIndex(shared) != i || r.getName(i) != shared) { ++bad; }
            const int slot = (k * 7 + t) % names;
            if (seen[t][slot] != UInt(-1) && seen[t][slot] != i) { ++bad; }
            seen[t][slot] = i;
            if (round == 0)
            {
              if (r.getIndex(own) != UInt(-1)) { ++bad; }
              const UInt j = r.registerName(own);
              if (r.getIndex(own) != j || r.getName(j) != own) { ++bad; }
            }
            else if (r.getName(r.getIndex(own)) != own) { ++bad; }
          }
        }
      }
      catch (...) // (e.g. getName() of an index not registered; an exception would end the test program)
      {
        ++bad;
      }
    });
  }
  for (std::thread& t : pool) { t.join(); }
  TEST_EQUAL(bad.load(), 0)
  for (int t = 1; t < threads; ++t)
  {
    TEST_EQUAL(seen[t] == seen[0], true)
  }
  TEST_EQUAL(r.getIndex("shared 0"), seen[0][0])
}
END_SECTION

START_SECTION([EXTRA] an allocation failure in operator= or registerName() leaves the lookups of every thread right)
{
#if FAULT_INJECTION_TESTS
  if (!allocFaultReachesLibOpenMS())
  {
    STATUS("SKIPPED: the replacement of operator new in this test program does not receive the allocations of "
           "libOpenMS (e.g. a statically linked C++ runtime)")
  }
  else
  {
    // operator=: every allocation fails once, one after the other. A name this thread looked up before must then be
    // looked up anew: its lookup gives what a thread with an empty cache gets.
    int assign_injected = 0, assign_mismatches = 0;
    for (long n = 1; ; ++n)
    {
      MetaInfoRegistry rhs;
      MetaInfoRegistry a;
      a.registerName("only in a");
      a.getIndex("only in a"); // (cached as 1024)
      AllocFault::arm(n);
      try
      {
        a = rhs;
      }
      catch (const std::bad_alloc&)
      {
      }
      const bool fired = AllocFault::fired;
      AllocFault::disarm();
      if (!fired) { break; }
      ++assign_injected;
      if (a.getIndex("only in a") != freshIndex(a, "only in a")) { ++assign_mismatches; }
    }
    STATUS(assign_injected << " allocations of operator= failed one at a time")
    TEST_NOT_EQUAL(assign_injected, 0)
    TEST_EQUAL(assign_mismatches, 0)

    // registerName() of a new name on another thread: every allocation fails once, then the name is registered. This
    // thread's cached miss must be void, the next new name must get an index of its own, and the index must name it.
    int register_injected = 0, register_mismatches = 0;
    for (long n = 1; ; ++n)
    {
      MetaInfoRegistry r;
      const std::string name = "registered after a failure";
      if (r.getIndex(name) != UInt(-1)) { ++register_mismatches; } // (cached as not registered)
      bool fired = false;
      UInt index = UInt(-1);
      std::thread other([&r, &name, &fired, &index, n]
      {
        AllocFault::arm(n);
        try
        {
          r.registerName(name);
        }
        catch (const std::bad_alloc&)
        {
        }
        fired = AllocFault::fired;
        AllocFault::disarm();
        index = r.registerName(name);
      });
      other.join();
      if (!fired) { break; }
      ++register_injected;
      // (in this order: registering the next name voids every cached miss)
      if (r.getIndex(name) != index) { ++register_mismatches; }
      if (r.registerName(name + " next") == index) { ++register_mismatches; }
      if (r.getName(index) != name) { ++register_mismatches; }
    }
    STATUS(register_injected << " allocations of registerName() failed one at a time")
    TEST_NOT_EQUAL(register_injected, 0)
    TEST_EQUAL(register_mismatches, 0)
  }
#else
  STATUS("SKIPPED: fault injection (a replacement of the global operator new that also receives the allocations of "
         "libOpenMS) is available on Linux only, and not if OPENMS_TEST_NO_FAULT_INJECTION is defined")
#endif
}
END_SECTION

/////////////////////////////////////////////////////////////
/////////////////////////////////////////////////////////////
END_TEST
