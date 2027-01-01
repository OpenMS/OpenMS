// Copyright (c) 2002-present, The OpenMS Team -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Timo Sachsenberg $
// $Authors: Timo Sachsenberg $
// --------------------------------------------------------------------------

#include <OpenMS/ANALYSIS/ID/PROSE/ProSEAlgorithm.h>
#include <OpenMS/APPLICATIONS/TOPPBase.h>
#include <OpenMS/CHEMISTRY/EnzymaticDigestion.h>
#include <OpenMS/FORMAT/DATAACCESS/MSDataTransformingConsumer.h>
#include <OpenMS/KERNEL/MSExperiment.h>
#include <OpenMS/PROCESSING/DEISOTOPING/Deisotoper.h>
#include <OpenMS/openms_data_path.h>
#ifdef WITH_ONNX
#include <OpenMS/ANALYSIS/ID/PeptDeepRescoring.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepMS2Inference.h>
#include <OpenMS/ML/PEPTDEEP/PeptDeepUtils.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>
#include <OpenMS/FORMAT/ControlledVocabulary.h>
#include <OpenMS/FORMAT/FASTAFile.h>
#include <OpenMS/FORMAT/FileHandler.h>
#include <OpenMS/FORMAT/FileNameUtils.h>
#include <OpenMS/FORMAT/FileTypes.h>
#include <OpenMS/FORMAT/ModificationDefinitionIO.h>
#include <OpenMS/FORMAT/QPXDatasetExport.h>
#include <OpenMS/FORMAT/QPXFile.h>
#include <OpenMS/FORMAT/ProteinGroupArrowExport.h>
#include <OpenMS/FORMAT/ProteinIdentificationArrowIO.h>
#include <OpenMS/FORMAT/ArrowIOHelpers.h>
#include <OpenMS/METADATA/ProteinIdentification.h>
#include <OpenMS/KERNEL/StandardTypes.h>
#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/SYSTEM/SysInfo.h>
#include <OpenMS/SYSTEM/StopWatch.h>
#include <OpenMS/METADATA/PeptideIdentificationList.h>
#include <OpenMS/FORMAT/PercolatorInfile.h>

#include <exception>
#include <algorithm>
#include <fstream>
#include <future>
#include <cmath>
#include <exception>
#include <iomanip>
#include <limits>
#include <new>
#include <sstream>

#include <map>
#include <memory>
#include <set>
#include <iterator>
#include <thread>

#ifdef _OPENMP
#include <omp.h>
#endif

#if defined(__linux__) && defined(__GLIBC__)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <malloc.h>
#include <string>
#include <strings.h>
#define PROSE_GLIBC_MALLOC
#endif

#if defined(__has_feature)
#if __has_feature(address_sanitizer) || __has_feature(thread_sanitizer) || __has_feature(memory_sanitizer)
#define PROSE_SANITIZED
#endif
#endif
#if defined(__linux__) && (defined(__x86_64__) || defined(__aarch64__)) && !defined(__ILP32__) && \
    !defined(__SANITIZE_ADDRESS__) && !defined(__SANITIZE_THREAD__) && !defined(PROSE_SANITIZED)
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <fstream>
#include <poll.h>
#include <pthread.h>
#include <sched.h>
#include <signal.h>
#include <strings.h>
#include <sys/syscall.h>
#include <unistd.h>
#define PROSE_HAND_OVER_MEMORY
#ifndef SYS_close_range
#define SYS_close_range 436 // Linux 5.9; the same number on all architectures
#endif
#endif
#include <tuple>
#include <unordered_set>
#include <utility>

using namespace OpenMS;
using namespace std;

#if defined(PROSE_HAND_OVER_MEMORY) || defined(PROSE_GLIBC_MALLOC)
namespace
{
  /// Is a debugger or tracer attached (it would not follow the fast exit's helper, see CLONE_UNTRACED), or does a
  /// seccomp filter run (it might kill the process for the helper's clone(), review int14 r2)? True if
  /// /proc/self/status cannot tell.
  [[maybe_unused]] bool tracedOrFiltered()
  {
    std::ifstream status("/proc/self/status");
    std::string line;
    bool tracer_known = false, seccomp_known = false;
    while (std::getline(status, line))
    {
      if (line.rfind("TracerPid:", 0) == 0)
      {
        if (std::atol(line.c_str() + 10) != 0) return true;
        tracer_known = true;
      }
      else if (line.rfind("Seccomp:", 0) == 0)
      {
        if (std::atol(line.c_str() + 8) != 0) return true;
        seccomp_known = true;
      }
    }
    return !(tracer_known && seccomp_known);
  }


  /// Valgrind (its preload library): it runs no process that shares memory without being a thread, and a program that
  /// a process under Valgrind starts again would run without it
  [[maybe_unused]] bool underValgrind()
  {
    const char* preload = getenv("LD_PRELOAD");
    return preload != nullptr && strstr(preload, "vgpreload") != nullptr;
  }
}
#endif

#ifdef PROSE_HAND_OVER_MEMORY
namespace
{
  /**
    On by default (environment variable OPENMS_FAST_EXIT=0, false, no or off turns it off): when a process ends, the
    kernel releases its memory before the
    waiting parent learns of the end: 40-80 ms for the 0.5-1 GB that a search leaves behind, after all outputs are
    written. A helper process that shares the address space (CLONE_VM) takes over that work: it waits until this
    process has ended (end of file on a pipe whose write end only this process holds; a process drops its address
    space before it closes its files) and ends itself, so the memory goes back to the system with the helper, a
    moment after this process ended. This process ends exactly as before (destructors, flushed streams, exit code);
    the helper writes nothing and holds no file of this process once this process continues.

    The helper is a process of its own for that moment: a parent that does not reap the children it adopts (an init
    process or subreaper that only waits for its own child) keeps one zombie per run; a job system that waits for all
    processes of a job waits for it (a moment); if the helper cannot be created, or a sandbox stops it (e.g. a
    seccomp filter on close_range), the tool ends as without it. Tested: bash, systemd, Slurm and Apptainer (exec,
    --pid, --containall) reap it; identical outputs. Not used under a debugger or tracer, nor under a seccomp filter
    (a filter may kill the whole process for a clone() that is not a thread, after all outputs are written).
  */
  struct HelperFiles
  {
    long end_pipe; ///< read end: end of file when this process has ended
    long end_pipe_write; ///< this process's write end (closed in the helper)
    long ready_pipe_write; ///< the helper closes it (with all other files) when it holds no file but end_pipe
  };
  HelperFiles memory_helper_files{-1, -1, -1};
  alignas(64) char memory_helper_stack[16384];

  /// a system call without the C library: the helper shares the memory of this process, but not its thread state
  /// (errno)
  long rawSyscall(long n, long a = 0, long b = 0, long c = 0)
  {
#if defined(__x86_64__)
    long ret;
    asm volatile("syscall" : "=a"(ret) : "a"(n), "D"(a), "S"(b), "d"(c) : "rcx", "r11", "memory");
    return ret;
#else
    register long x8 asm("x8") = n;
    register long x0 asm("x0") = a;
    register long x1 asm("x1") = b;
    register long x2 asm("x2") = c;
    asm volatile("svc 0" : "+r"(x0) : "r"(x8), "r"(x1), "r"(x2) : "memory");
    return x0;
#endif
  }

  int memoryHelper(void*)
  {
    // signals are blocked (by this process before clone()); keep no file of this process open (e.g. the pipe of a
    // caller that reads its output until the end), else end now and leave the memory to this process
    const long fd = memory_helper_files.end_pipe;
    if (rawSyscall(SYS_close, memory_helper_files.end_pipe_write) != 0 ||
        (fd > 0 && rawSyscall(SYS_close_range, 0, fd - 1, 0) != 0) ||
        rawSyscall(SYS_close_range, fd + 1, ~0U, 0) != 0) // also closes ready_pipe_write: this process continues
    {
      rawSyscall(SYS_exit, 0);
    }
    char c;
    long r;
    do { r = rawSyscall(SYS_read, fd, long(&c), 1); } while (r > 0 || r == -EINTR); // 0 when this process has ended
    rawSyscall(SYS_exit, 0);
    return 0;
  }

  /// OPENMS_FAST_EXIT turns the hand-over off with 0, false, no or off (any case)
  bool fastExitDisabled()
  {
    const char* v = getenv("OPENMS_FAST_EXIT");
    if (v == nullptr) return false;
    for (const char* off : {"0", "false", "no", "off"})
    {
      if (strcasecmp(v, off) == 0) return true;
    }
    return false;
  }

  /// Unless OPENMS_FAST_EXIT turns it off, hands the release of the memory at exit to a helper process (see above);
  /// does nothing if that fails
  void handOverMemoryAtExit()
  {
    if (fastExitDisabled()) { return; }
    // Valgrind does not run processes that share memory without being threads
    if (underValgrind()) { return; }
    if (tracedOrFiltered()) { return; }
    int end_pipe[2], ready_pipe[2];
    if (pipe2(end_pipe, O_CLOEXEC) != 0) { return; } // close-on-exec: no program started later holds the write end
    if (pipe2(ready_pipe, O_CLOEXEC) != 0) { close(end_pipe[0]); close(end_pipe[1]); return; }
    memory_helper_files = {end_pipe[0], end_pipe[1], ready_pipe[1]};
    // the helper starts with all signals blocked: no handler of this process runs in it
    sigset_t all, previous;
    sigfillset(&all);
    pthread_sigmask(SIG_SETMASK, &all, &previous);
    const bool started = clone(memoryHelper, memory_helper_stack + sizeof(memory_helper_stack), CLONE_VM | CLONE_UNTRACED, nullptr) != -1;
    pthread_sigmask(SIG_SETMASK, &previous, nullptr);
    close(end_pipe[0]);
    close(ready_pipe[1]);
    if (!started) { close(end_pipe[1]); }
    else
    {
      // wait (at most 0.1 s) until the helper holds no file of this process but the pipe (end of file on ready_pipe)
      pollfd ready{ready_pipe[0], POLLIN, 0};
      while (poll(&ready, 1, 100) < 0 && errno == EINTR) {}
    }
    close(ready_pipe[0]);
    // end_pipe[1] stays open until this process ends
  }
}
#endif

#ifdef PROSE_GLIBC_MALLOC
namespace
{
  /// whether the colon-separated list @p tunables (GLIBC_TUNABLES) has an entry that starts with @p name_eq ("name=";
  /// not a longer name that contains it)
  bool hasTunable(const char* tunables, const char* name_eq)
  {
    const size_t n = strlen(name_eq);
    for (const char* p = tunables; p != nullptr && *p != '\0';)
    {
      if (strncmp(p, name_eq, n) == 0) { return true; }
      p = strchr(p, ':');
      if (p != nullptr) { ++p; }
    }
    return false;
  }

  bool mallocDefaultsKept()
  {
    const char* defaults = getenv("OPENMS_MALLOC_DEFAULTS");
    return defaults != nullptr && strcmp(defaults, "0") == 0;
  }

  /**
    glibc's malloc: the arena of a thread other than the main thread grows its heap (a 64 MiB reservation) by just
    the pages that an allocation lacks, with one mprotect() each, and mprotect() blocks the page faults of all other
    threads while it runs. A search keeps several GB of peak lists that its threads allocate in small blocks, so at
    64 threads the preprocessing of the spectra spent most of its time in the kernel (HeLa 25pc_50_25: 1.2 million
    mprotect() calls, 76 % system time). With a top pad of 64 MiB a new heap is made writable in one call when it is
    created. The pad also applies to the main arena (64 MiB more address space per sbrk(), touched only when used)
    and it freezes the threshold above which a block is mapped on its own at its value when main() starts (glibc
    otherwise raises it with the mapped blocks that are freed; normally still the default 128 KiB here).

    Not when the user set glibc's top pad (GLIBC_TUNABLES=glibc.malloc.top_pad=...), nor with
    OPENMS_MALLOC_DEFAULTS=0; other malloc tunables keep it. No change of results.
  */
  void configureMalloc()
  {
    if (hasTunable(getenv("GLIBC_TUNABLES"), "glibc.malloc.top_pad=") || mallocDefaultsKept()) { return; }
    mallopt(M_TOP_PAD, 64 << 20);
  }
}
#endif

//-------------------------------------------------------------
// Doxygen docu
//-------------------------------------------------------------

/**
@page TOPP_ProSE ProSE

@brief Identifies peptides in MS/MS spectra.

<CENTER>
    <table>
        <tr>
            <th ALIGN = "center"> pot. predecessor tools </td>
            <td VALIGN="middle" ROWSPAN=2> &rarr; ProSE &rarr;</td>
            <th ALIGN = "center"> pot. successor tools </td>
        </tr>
        <tr>
            <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> any signal-/preprocessing tool @n (in mzML, mzPeak or Bruker .d format)</td>
            <td VALIGN="middle" ALIGN = "center" ROWSPAN=1> @ref TOPP_IDFilter or @n any protein/peptide processing tool</td>
        </tr>
    </table>
</CENTER>

@note Currently mzIdentML (mzid) is not directly supported as an input/output format of this tool. Convert mzid files to/from idXML using @ref TOPP_IDFileConverter if necessary.
@note Open-search mode is automatically determined by the precursor mass tolerance: enabled when tolerance exceeds 1 Da or 1000 ppm. No explicit open-search parameter is needed. This is logged at runtime and recorded in the output search parameters as UserParam 'open_search'.
@note Mass tolerances are measured by default ('-Search:calibration:enabled', on in this tool; the library's ProSEAlgorithm default is off). A calibration pass over the 10 % most intense spectra, searched with at least 20 ppm precursor and fragment windows (in Da twice the configured window, up to 0.5 Da; the configured ones if wider), takes the offset (median) and the spread (robust standard deviation, 1.4826 * MAD) of the signed mass errors of its confident PSMs. The main search then uses the fragment tolerance |median| + 4 sigma ('-Search:calibration:sigma_factor'), never wider than '-Search:fragment:mass_tolerance' and never below 10 ppm (0.02 Da; 5 ppm or 0.01 Da with the m/z correction below); the precursor window stays as configured by default ('-Search:calibration:precursor_sigma_factor' 0: the precursor errors are measured and reported; a value such as 4 tightens the window to median +/- 4 sigma, asymmetric about zero when the run has an offset, within 2.5 ppm per side and the configured window). The configured tolerances are therefore the widest windows searched, and a stated window stays an upper bound. The pass takes its spectra per tenth of the run, and a fragment tolerance that covers less than 95 % of the matched peaks of the calibration PSMs (or a precursor window less than 98 % of the PSMs) is not trusted: the configured tolerance is kept, with a warning. On the 20-run benchmark at equal entrapment-estimated FDP the fragment window gains on Astral (+6 %) and ion-trap CID data (+1 %) and is neutral elsewhere, while a tightened precursor window cost 2-3 % on every Orbitrap HCD set, which is why it is off. The measured errors are also corrected: '-Search:calibration:recalibrate offset' with '-Search:calibration:recalibrate_rt_chunks 10' (the tool's defaults; the library's: none) subtracts the median error of each tenth of the run (interpolated between them; a tenth whose calibration PSMs are mostly false matches, more than a quarter of them decoy hits, takes the precursor offset of its neighbours) from the precursor and fragment m/z the search uses, before the windows are set around zero; 'linear' subtracts a line in m/z per chunk instead, 'curve' one cubic polynomial per run in the square root of the fragment m/z, measured in calibration passes until it is stable (for a fragment error that varies with m/z by more than the tolerance, e.g. timsTOF data converted with a two-point time-of-flight calibration; with a ppm fragment tolerance and the peaks as measured only, '-Search:fragment:query_spectrum' raw or, for high-resolution fragments, auto, otherwise the line), and 'none' only measures. The windows then follow the residual errors, with the fragment floor of 5 ppm (0.01 Da). The PSMs report the observed precursor m/z and the residual precursor error, their fragment annotations the observed peak m/z (with 'curve' the corrected one), and the models and the errors before and after the correction are recorded in the search parameters and the run summary. At equal entrapment FDP the correction adds +0.6 % on the 20 DDA runs, +6.5 % on HeLa diaPASEF (the fragment window can tighten once the offset is gone) and +1.6 % on the Astral runs; 'linear' adds nothing over 'offset'. Set '-Search:calibration:enabled false' to search with the configured tolerances as given. The measured errors (offset, sigma and |offset| + 4 sigma, before and after the correction) are logged and recorded in the search parameters ('calibration:*') and the run summary, with a warning when a configured window is tighter than them ('calibration:precursor_measurement_trusted' / 'calibration:fragment_measurement_trusted' are false when the measured error covers less than 98 % of the calibration PSMs or 95 % of their fragment peaks, e.g. two error modes or too few peaks, or reaches the window of the calibration pass, where the errors beyond it were cut off and the value is a lower bound: such a value should not be taken as a tolerance); the errors of the final PSMs, of the m/z as observed, are reported in the run summary and the QPX provenance ('precursor_error_*', 'fragment_error_*'); with 'curve' the fragment errors there are those of the corrected peaks, labelled "after the curve" in the run summary and without a recommended fragment tolerance (the errors as measured are 'calibration:fragment_error_offset' / 'calibration:fragment_error_sigma' and the model 'calibration:fragment_model'). '-Search:precursor:isotope_error_min' is -2 in this tool (the library: -1): a precursor may have been picked on the first or second 13C peak of its peptide, which holds for 2-4 % of the identifications of DIA pseudo-spectra and for some of DDA.
@note Tolerances in '-out_merged': the run of each input reports the tolerances it was searched with, which the calibration may have narrowed differently for each input. The pooled run then reports the configured tolerances, and its search parameters list those of each input as 'input_precursor_mass_tolerances' and 'input_fragment_mass_tolerances' (one entry per input, in the order of the inputs; -1 for an input that was not pooled).
@note Remote input: an mzML file (also .mzML.gz or .mzML.bz2) can be read from Amazon S3 or an S3-compatible server ('-in s3://bucket/run.mzML') or from an HTTP(S) or FTP server ('-in https://host/run.mzML'). It is read as one stream, without a copy on disk, so more slowly than a local file (whose parts are parsed in parallel); '-qpx_extended' reads it again. S3 needs OpenMS built with an Arrow library that has S3 support (as in the vcpkg build); the credentials and the region are those of the AWS default credential chain (e.g. the environment variables AWS_ACCESS_KEY_ID, AWS_SECRET_ACCESS_KEY and AWS_DEFAULT_REGION, or ~/.aws), and the query of the URI can set the region or the endpoint, e.g. 's3://bucket/run.mzML?region=eu-central-1' or 's3://bucket/run.mzML?endpoint_override=localhost:9000&scheme=http'. The outputs and the log name such an input without its user info and query (e.g. 's3://bucket/run.mzML'), as these can hold credentials; prefer the environment to credentials in the URI all the same, as the command line and an INI file hold the URI as given. The database ('-database'), Bruker .d, Thermo .raw and mzPeak inputs and all outputs are local files.
@note Search settings from a run: prose-auto (https://github.com/okohlbacher/prose-auto) proposes ProSE settings from an mzML file (label, protease, modifications, organism and mass tolerances measured from the spectra, optionally with the dataset's records and methods text), each with its source and evidence.
@note Decoy handling is controlled by '-Search:decoys'. The default 'generate' always builds the decoys from the targets (prefixing accessions with '-Search:decoy_prefix', default "DECOY_"; decoys in the FASTA are removed first), with '-Search:decoy_method' keep_termini (default; for a fully specific digestion with a cleaving enzyme: in every segment the first and last residue, the residues that the enzyme's cleavage rule names and P stay in place, e.g. K, R and P for Trypsin/P and F, Y, W, L and P for Chymotrypsin; semi- or non-specific digestion as 'reverse'): every target peptide, also every protein N-terminal and Met-clipped one, has a decoy of the same start, length, mass and cleavage sites, so the protein N-terminal classes are controlled by target-decoy competition like the others (with 'Acetyl (Protein N-term)' among the default variable modifications, '-Search:rescoring:terminal_features' and '-Search:rescoring:stratum_q_values', also defaults). 'auto' reuses decoys already present in the FASTA (the marker is auto-detected, prefix or suffix, e.g. from DecoyDatabase) or generates them if none are found; it reuses supplied decoys only at 0.5 to 2 decoys per target protein (target-decoy FDR needs about one decoy per target: a database with far fewer, e.g. a few 'DECOY_' entries, or far more decoys is refused with an error before the search); with reversed-protein decoys the protein N-terminal classes have almost no decoys (set '-Search:rescoring:terminal_features false' and '-Search:rescoring:stratum_q_values false' then). 'ignore' searches the targets only. With 'generate' and 'auto', ProSE recognises existing decoys by their accessions. If no marker is found but at least half of the entries are the exact reverse of another entry (palindromes and very short entries do not count), the database is refused, because these decoys would be searched as targets; set '-Search:decoy_prefix' to their prefix or suffix. Fewer such entries only give a warning.
@note Repeated database entries: an entry whose accession and sequence an entry before it has (e.g. a FASTA file or the contaminants added twice) is searched once, with a warning; two entries of one accession with different sequences are refused with an error naming the accession and the file, before the search.
@section ProSE_modes Final results vs. intermediates
'-Search:FDR:protein' decides what a run of ProSE is:
<ul>
<li>@b Above @b 0 (e.g. 0.01): the run is the @em whole experiment. Its proteins are inferred on the pooled PSMs of all its
inputs (also without '-out_merged'), the picked-protein FDR filters them, and the PSMs are filtered finally; every output
is the final result: '-out_merged' (if set) the pooled result, each per-input output ('-out_idxml', '-out_qpx' with its
runs/ files and quantms.*, '-out_parquet') that input's part of it, with the same PSMs and the proteins (with their pooled
protein q-values, score type 'q-value', and protein groups) that they reference. Only the best hit of each spectrum is
kept. (The modification analysis of an open search, '-out_mod_analysis_dir' and the report, covers the PSMs at
'-Search:FDR:PSM', before the protein FDR.) The order of the filters:
<ol>
<li>per input: the search, Percolator on the input (or, if it cannot rescore the input alone, the model trained on a sample
of the other inputs, see the note on rescoring below), PSM q-values and PEPs per run by default (across all inputs with '-Search:FDR:PSM_scope pooled', or if 'auto' pools sparse inputs, see the note on '-Search:FDR:PSM_scope');</li>
<li>per input: the reported PSMs (q-value &le; '-Search:FDR:PSM', the final PSM FDR, e.g. 0.01) and, kept aside for the
protein inference only, those up to '-Search:FDR:protein_inference_PSM' (default 0.1);</li>
<li>all inputs pooled: protein inference on both sets (the loose set gives the picked-protein FDR its decoy proteins);</li>
<li>the picked-protein FDR ('-Search:FDR:protein') on the complete protein set;</li>
<li>final: the reported PSMs without those all of whose proteins fail the protein FDR (as in ProteomicsLFQ), decoys removed
unless '-keep_decoys', the inference-only PSMs dropped; each input gets its part back.</li>
</ol></li>
<li>@b 0 (the default): the run is @em one @em part of a larger experiment, e.g. a shard of the files searched on one compute
node. Only steps 1 and 2 above happen, with '-Search:FDR:PSM' as the loose threshold (e.g. 0.1, not the final FDR) and no
inference-only set; steps 3 to 5 happen downstream (e.g. in ProteomicsLFQ, which applies its final PSM FDR on the PEPs of
all runs pooled). Every output is a per-input intermediate: the PSM q-values and PEPs of each run (Percolator's), the decoy
PSMs and the proteins the search indexed for the run's PSMs kept, no protein inference and no protein filter. Finish the experiment downstream on the intermediates of all parts together:
@ref TOPP_ProteomicsLFQ (its PSM and protein FDR, e.g. 0.01, and quantification), or @ref TOPP_IDMerger &rarr;
@ref TOPP_ProteinInference &rarr; @ref TOPP_FalseDiscoveryRate &rarr; @ref TOPP_IDFilter. Search every part
with the same parameters and the same FASTA, with its decoys in it (e.g. from @ref TOPP_DecoyDatabase), which the downstream
tools get as well, so that every part and the downstream FDR see the same decoys. With several inputs, '-out_merged' then
writes the pooled PSMs with a protein inference across the inputs but without protein FDR (an intermediate too).</li>
</ul>
The per-input PSM q-values and PEPs come from Percolator's rescoring of each input ('-Search:rescore', see below); ProSE's
intermediates carry the q-value as main score and the PEP as meta value MS:1001493, which ProteomicsLFQ takes as its main
score itself. So keep the rescoring on for intermediates that ProteomicsLFQ finishes: it needs a PEP for every PSM and
stops with "expects a Posterior Error Probability score" for an input without (with '-Search:rescore' false, or a file
that Percolator could not rescore at all, not even with the model of the other inputs). '-out_pin' always holds the PSMs before the rescoring and before any FDR filter.
Outputs by mode:
<table>
<tr><th>output</th><th>FDR:protein > 0 (final result)</th><th>FDR:protein 0 (intermediate)</th></tr>
<tr><td>-out_idxml, -out_parquet, -out_qpx (per input)</td><td>the input's part of the pooled result: PSMs at FDR:PSM whose proteins pass the protein FDR, the proteins (with q-values and groups) they reference, without decoys unless -keep_decoys</td><td>the input's PSMs at FDR:PSM with run-level q-values and PEPs, target and decoy, the proteins the search indexed for its PSMs, no protein q-values</td></tr>
<tr><td>quantms.* of -out_qpx</td><td>the PSMs of all inputs as above, quantms.pg.parquet: the pooled protein groups with their q-values</td><td>the PSMs of all inputs as above; with several inputs and -out_merged the pooled groups (no FDR), else one group per protein of each input</td></tr>
<tr><td>-out_merged (several inputs)</td><td>the pooled final result</td><td>the pooled PSMs, target and decoy, with a protein inference across inputs ('target+decoy' PSMs are evidence for their target proteins only; the proteins without evidence and the references to them are removed), no protein FDR</td></tr>
<tr><td>'peptide q-value' of the PSMs</td><td colspan="2">per-input outputs: the q-value among the input's peptides; -out_merged: among the peptides of all inputs (the same computation across them, see the note on peptide-level q-values); with a pooled PSM FDR scope, every output: among the peptides of the pool</td></tr>
<tr><td>-out_pin</td><td colspan="2">the PSMs before rescoring and FDR, with ProSE's own scores (input for an external Percolator)</td></tr>
</table>
@note Peptide-level q-values: each rescored PSM carries the q-value of its peptide as meta value 'peptide q-value' (the name @ref TOPP_FalseDiscoveryRate writes and @ref TOPP_EntrapmentEvaluator reads). A list of peptides at an FDR is the target peptides with 'peptide q-value' at most that FDR; the distinct peptides of the PSMs at an FDR are not FDR-controlled at the peptide level. ProSE computes it with the peptide-level target-decoy FDR of OpenMS (FalseDiscoveryRate::applyBasicPeptideLevel()): a peptide is an unmodified sequence, its best PSM competes with its label, and q = (decoy peptides + 1) / target peptides at the thresholds that accept it, with the PSMs ranked by their Percolator PEP (the PEP only ranks; the q-values come from target-decoy competition). With per-file FDR, in a per-input output it is computed on the input's PSMs (before '-Search:FDR:PSM'), an FDR of that input's peptides. Such per-input lists do not pool: true peptides recur across inputs, false ones rarely do, so the union of the inputs' lists at 1 % has a higher FDR. '-out_merged' therefore carries the same computation on the pooled PSMs of all inputs (those at '-Search:FDR:PSM', all with 0; before decoys are removed), with the same peptide definition; the PEPs of the inputs are on one scale, the scores of their separate models are not. None is written without rescoring, with '-Search:rescore_method reset' (its 'RESET:peptide_q_value' stays per input), or in '-out_merged' if Percolator could not rescore every input (a warning says so). Percolator's own peptide level ('-Search:rescoring:peptide_level') writes 'percolator_peptide_q_value' and 'percolator_peptide_pep' besides, on modified sequences.
@note Protein-level FDR scope: picked-protein FDR does not compose across runs, so it is applied to a @em complete protein set only: a single input, or the pooled inputs of a run (see above). ProSE never filters the proteins of one input of several on their own.
@note Protein inference of the protein FDR: as in ProteomicsLFQ, the inference and the picked-protein FDR use the PSMs up to a looser q-value than '-Search:FDR:PSM', '-Search:FDR:protein_inference_PSM' (default 0.1), which leaves more decoy proteins for the picked-protein FDR, and a protein scores with the best posterior error probability of its PSMs (Percolator's PEP; without rescoring the best HyperScore). The proteins and the protein groups are filtered at '-Search:FDR:protein', each by its own q-value (the picked FDR of the groups counts a group once, however many targets it holds, so a group can be above the threshold while its proteins are not), and only the proteins of the groups that pass are kept. The reported PSMs are those that pass '-Search:FDR:PSM', but for the PSMs all of whose proteins fail the protein FDR, which are removed (as in ProteomicsLFQ), so that every reported PSM maps to a reported protein; proteins and protein groups without a reported PSM are removed after the protein FDR.
@note Few proteins: the protein FDR is estimated as (decoys + 1) / targets, also if no decoy protein was found, so T target protein groups have no q-value below 1/T. '-Search:FDR:protein' 0.01 therefore needs at least 100 target protein groups and 0.05 at least 20. With fewer, no protein passes and the result is empty (without PSMs too), which a warning tells: use a higher threshold, or 0 for a result without protein FDR.
@note The default '-Search:FDR:PSM_scope auto' keeps per-file FDR unless all inputs require the shared
Percolator fallback in a closed search and at least ten inputs, also a strict majority, each have 1 to 99
target winners and a minimum attainable per-file q-value above the requested cutoff. ProSE then warns and
uses pooled PSM and peptide FDR. Set the scope to 'per_file' for independent experiments or to prevent pooling.
For comparable fractions, explicitly request pooling with the advanced option
'-Search:FDR:PSM_scope pooled' with a closed search, Percolator and decoys. Keep '-Search:rescore_reuse:mode per_file'.
The pool is a single Percolator training set. Other reuse modes are rejected. ProSE rescores all inputs together
before filtering, retaining the original file and spectrum references. PSM and peptide q-values apply to the entire pool before filtering and stay unchanged in per-input and merged outputs.
An individual file may have a higher error rate. If Percolator cannot rescore the nonempty pool, the search fails. Candidate lists for all files must fit in memory.
The 'joint' mode shares training but still estimates PSM q-values per file. '-out_merged' alone only combines
results after the PSM filter.

@note PSM FDR: '-Search:FDR:PSM' filters the PSMs of each input on their q-values (Percolator's, or target-decoy competition of ProSE's score). The q-values are (decoys + 1) / targets, whether Percolator scored the PSMs or not (except with '-Search:rescoring:use_pi0 true', '-Search:rescore_method reset' and a pooled '-Search:FDR:PSM_scope'), so the T target PSMs of an input have none below 1/T. The filter is never lifted: if the lowest q-value of an input is above the threshold (e.g. fewer than 100 target PSMs at 1 %), it reports no PSM, with a warning that names this q-value, as an unattainable protein FDR reports no protein. Only a search without decoys ('-Search:decoys ignore') skips the filter, with a warning. The proteins of a per-file intermediate ('-Search:FDR:protein' 0) are those the search indexed for its PSMs (also for the PSMs that the PSM FDR removed); a final result holds the proteins its reported PSMs reference (see "Final results vs. intermediates").
@note Percolator rescoring: by default ('-Search:rescore true'), the PSMs of each input file are rescored separately with OpenMS' built-in (in-process) Percolator implementation, the same backend PercolatorAdapter uses by default. No percolator executable is needed (the former '-percolator_executable' parameter and '-rescore' flag were removed).
Training uses the standard Percolator feature set plus ProSE's search engine features, '-train_best_positive' and target-decoy competition ('-post_processing_tdc'), so q-values and PEPs come from target-decoy competition without a pi0 estimate, as with the percolator executable's -Y (only the merge of the cross-validation folds uses pi0, which helps files with few PSMs: '-Search:rescoring:train_use_pi0'); Percolator q-values become the main score (the SVM score and PEP are kept as meta values MS:1001492/MS:1001493, the HyperScore as meta value 'ln(hyperscore)'), only the best hit per spectrum is kept, and the runs report 'Percolator' as search engine. The PSM and protein FDR thresholds are then applied on the rescored PSMs. A file with fewer than 100 PSMs or without decoys, or for which Percolator fails, is @em not rescored on its own: ProSE prints a warning and continues. Searched alone, such a file keeps its HyperScores (FDR is then computed from them); in a multi-file search, it gets the scores of a model trained on other inputs (see below) and keeps its HyperScores only if that fails too. The end-of-search report states how many files were rescored, and with '-qpx_extended' the run view has 'rescoring_applied' and 'rescoring_skipped_reason' per input.
In the default per_file mode, the inputs that Percolator rescores on their own with a model that passes its sanity check keep exactly these results, whatever other inputs are searched with them. An input that it cannot rescore on its own (e.g. a small file next to large ones), or whose own model fails the sanity check (Percolator would then score its PSMs with a single feature, which can rank a decoy second hit above a target first hit), gets the scores of a Percolator model trained on the PSMs of the inputs it rescored on their own, applied on the scale of that model's training PSMs: a PSM gets the score it would get among them and their PEP at that score (the score-to-PEP function is not estimated again on the few PSMs of the input); its q-values are those of target-decoy competition of the input's PSMs on that score (FDR per run, as for every input), on which '-Search:FDR:PSM' filters, and the run view's 'rescoring_warning' says that the scores come from a model trained on the other inputs. So every PSM has a Percolator PEP, and '-out_merged' ranks the proteins of all inputs by PEP. If Percolator can rescore no input on its own, the PSMs of all inputs are rescored together, with one model. Only if that fails too (e.g. fewer than 100 PSMs in all), such inputs keep their search engine scores (an input whose own model was rejected keeps Percolator's single-feature scores), and the pooled evaluation ('-Search:FDR:protein' > 0 or '-out_merged') then scores the proteins of all inputs by ProSE's score 'ln(hyperscore)' (as without rescoring) instead of Percolator's PEP, which only the rescored PSMs have (every pooled PSM has a q-value as main score).
'-Search:percolator:max_train_psms' (default 500000) caps the PSMs a model is trained on, and so the PSMs a multi-file search keeps for the model of the inputs too small for their own (see there). Set '-Search:rescore false' to report ProSE's own scores. '-out_pin' always holds ProSE's own scores (see there).
@note `Search:peptide:clip_nterm_methionine=true` also searches the mature N-terminal
peptide after loss of exactly the initial methionine of an M-leading protein.
Both forms are searched with the configured length, mass and missed-cleavage limits.
Protein N-terminal variable modifications also apply after clipping. Set false to
restore the previous search space; internal methionines are not clipped. Generated
decoys retain the initial M when enabled; supplied decoys are searched as provided.
@note Local peak filtering: `Search:peaks:window_type=auto` retains up to `Search:peaks:window_top`
peaks in every 100 Da window, including the short final window, for high-resolution fragments
(tolerance <= 0.1 Da or <= 100 ppm). Low-resolution auto retains the legacy width-scaled final
quota. Use `jump` for legacy filtering at every resolution, or `jump_full` to always retain
the full quota. This changes high-resolution preprocessing, not the scoring formula.
@note Self-trained fragment ion priors: with `Search:annotate:self_trained_ion_priors` (on by default) each file learns
how its fragment ions appear: presence, intensity rank among all peaks after deisotoping (before the
`Search:peaks:window_top` and `Search:peaks:keep_n` filters) and mass error, per ion series (a/b, x/y, c and z apart:
the c and z+1 ions of electron-activated spectra, see `Search:ions:by_activation`, have statistics of their own), precursor and fragment
charge, relative cleavage position, residues at the cleavage site (before P, after D or E) and presence of the
complementary ion (`Search:annotate:ion_prior_model` 'rich'; 'basic' keeps series, charges and position, and the rank
only). The model learns from the confident target PSMs (target-decoy competition q <= `Search:annotate:ion_prior_train_fdr`
of the native score) against their reversed sequences on the same spectra. The spectra are split into two halves by scan
parity, and every PSM is scored by the model of the other half (cross-fitting), so a PSM's own spectrum and label never
enter the model that scores it. Every PSM gets the Percolator features of `Search:annotate:ion_prior_features` (ion_prior_llr and
ion_prior_explained); native scores and the reported candidates are unchanged. Nothing is pre-trained: a file with fewer
than `Search:annotate:ion_prior_min_psms` confident PSMs in either half gets zeros (and a warning); at that boundary a
single label decides between the features and zeros for the whole file. Target-only searches
(`Search:decoys` ignore) learn and write nothing. The peak lists are kept in a compact form (m/z and rank, 5 bytes per
peak) until the PSMs are annotated.

@note Ion mobility: the drift time of an MS2 spectrum is written to its identification. An ion mobility (e.g. 1/K0 of
Bruker timsTOF DDA-PASEF data) is written as meta value 'IM', with its unit as 'IM' on the run; a FAIMS compensation voltage
(Thermo FAIMS data, from .raw or mzML) is written as 'FAIMS_CV', which the FAIMS-aware tools (e.g. @ref TOPP_ProteomicsLFQ,
@ref TOPP_MS1LabeledWorkflow, @ref TOPP_FeatureFinderIdentification) read.
@note Extended QPX output: '-qpx_extended' (with '-out_qpx') adds optional columns to the QPX psm view and writes the
QPX mz, run, sample and provenance views, so that a viewer can show a search from the QPX files alone. QPX readers ignore
columns and keys they do not know; the names are those proposed in bigbio/qpx#355 and #259. Each row of the per-input
psm.parquet files and of quantms.psm.parquet gets: 'additional_scores' with every numeric score and meta value of the
PSM in snake_case instead of the known scores only ('global_qvalue': the PSM-level q-value, from target-decoy
competition or Percolator, computed over the PSMs of the input file; 'ln_hyperscore'; Percolator's 'percolator_score',
'percolator_qvalue', 'percolator_pep'; 'precursor_mz_error_ppm' (corrected for the isotope error), 'isotope_error' (as
the column), 'delta_mass' (open search) and the Percolator features), with 'higher_better' where it is known;
'spectrum_reference' (string, the native ID of the spectrum; null if the mz view has no row of it, see below); 'isotope_error'
(int16: the 13C peaks from the monoisotopic to the selected precursor peak, i.e. observed minus theoretical, whatever
'Search:report:isotope_error_convention' says); 'protein_mappings' (list of struct accession, start, end, aa_before,
aa_after: each protein of the peptide with the peptide's 1-based first and last position and the residues before and
after it, '-' at a protein terminus). The per-input psm files also get 'predicted_ion_type_array', 'predicted_mz_array',
'predicted_intensity_array': the b and y ions of charge 1 and (for precursors of charge 2 or more) 2, named as in
'ion_type_array' ("b3+", "y5++"), with their theoretical m/z and the intensity PeptDeep predicts, relative to the most
intense of them; ions of 0.01 or less are left out. The predictions use the settings of 'Search:peptdeep:*' (models,
instrument) at the normalised collision energy of the file: the one PeptDeep rescoring used ('Search:peptdeep:enable';
predicted again at that NCE), else 'Search:peptdeep:nce' if set, else the one PeptDeep rescoring would select for the
written PSMs (its selection alone, without its features); PSMs of precursor charge 1 to 6 are predicted, others get
null. Each input is read once more after its search for the spectra of its PSMs (as the search reads it: in one pass,
parsed in parallel); a failed re-read is a warning and leaves out its mz view (and the 'spectrum_reference' of its PSMs
null), a failed prediction a warning and null prediction columns; without ONNX Runtime the prediction columns are
null. The work of each input is logged in phase lines, each written at once when its phase starts, for a progress
display: "-qpx_extended: INPUT: reading spectra", "-qpx_extended: INPUT: selecting NCE" (only if the NCE is selected),
"-qpx_extended: INPUT: predicting N peptides at NCE X (SOURCE)" (N the distinct peptide and charge pairs, SOURCE
'from PeptDeep rescoring', 'set' or 'selected'; not without ONNX Runtime or without PSMs) and
"-qpx_extended: INPUT: writing" (the outputs of the input), INPUT the path of the input as given; other lines of that
prefix are summaries or warnings. The NCE selection logs no "[PeptDeepRescoring]" lines of its own (except warnings
about its input), so they stand for PeptDeep rescoring only. Each input gets the QPX mz view (runs/BASENAME.mz.parquet, BASENAME the input's basename) of the MS2 spectra of
its written PSMs only (one row per spectrum, in the order of its first PSM; of several spectra of one native ID only
the first, as 'id' is the view's key, so the PSMs of the others have no spectrum there and a null 'spectrum_reference':
they are unresolved, as a join on their native ID would give the first spectrum, and a reader must not look them up by
'scan' either; 'id' the native ID, 'run_file_name',
'scan', 'ms_level', 'centroid', 'scan_start_time' (minutes), 'inverse_ion_mobility', 'ion_injection_time' (null if
unknown), 'total_ion_current' (of all its peaks), 'precursors', 'cv_params' (null)), whose 'mz' and 'intensity' are
filtered: the '-qpx_peak_top' most intense peaks of each '-qpx_peak_window' Th window (jumping windows: each starts at
its first peak; the last one too keeps '-qpx_peak_top' peaks) and the peaks of the fragment annotations 'mz_array' of
its PSMs ('-qpx_peak_top 0' keeps all); of deisotoped spectra, whose annotation has every fragment at its 1+ m/z, also
the peak of the fragment at its own charge 2 or 3, so that every annotated fragment keeps its peak (the charges the
search's deisotoping tried: up to 3, and with 'Search:fragment:deisotope_charge_cap precursor' at most the spectrum's
recorded precursor charge, whatever the charge of the PSM; up to 3 if that is unknown). Its footer records the filter:
'prose_peak_window', 'prose_peak_top', 'prose_peak_annotated' (kept). A PSM's spectrum is the mz row whose 'id' is its
'spectrum_reference'; a null one means no stored spectrum (the re-read failed, the spectrum was not found again, or
another spectrum of its native ID has the row). A per-input mz view is written while the PSMs of the input are
predicted, its psm and pg files right after the input's other outputs, each file on a thread of its own while the run
goes on (an mz view whose psm file cannot be written is removed again); psm and mz files are in row groups of 256 rows,
so that a viewer can read the spectrum and the prediction of one PSM alone; the psm file's footer has the keys of its prediction columns:
'prose_prediction_ms2_model', 'prose_prediction_instrument'. quantms.psm.parquet has the rows of the inputs whose
psm file was written, in input order, without the prediction columns (and no rows if there are none). The output
directory is one QPX dataset (prefix 'quantms'): the quantms.* files of the whole run on top, the per-input files
(BASENAME.psm/mz/pg.parquet) in its subfolder runs/, so an input may be named 'quantms' too; two inputs of one
basename are still refused, as they would share runs/BASENAME.*.
At the end of the run three QPX metadata views describe it:
quantms.run.parquet (one row per input, in input order): 'run_accession' and 'run_file_name' (the input's stem),
'file_name', 'samples' (one sample per run: the stem, label 'LFQ'; ProSE knows no design), 'fraction', 'instrument',
'dissociation_method', 'acquisition_method', 'additional_terms' (null: unknown to ProSE), 'enzymes',
'modification_parameters' (the search's fixed and variable modifications: UNIMOD accession, name, fixed, position,
target residue); and the optional columns 'search_status' (EXECUTION_OK, INPUT_FILE_EMPTY, UNEXPECTED_RESULT,
UNKNOWN_ERROR, ILLEGAL_PARAMETERS), 'ms2_spectra_count' (0 for an input without MS2 spectra, e.g. MS1 only),
'profile_spectra_count' (of these, the spectra recorded as profile spectra, which ProSE searches as they are; it warns,
as they should be centroided first), 'charge_out_of_range_spectra_count' (of these, the spectra not searched because
their recorded precursor charge is outside '-Search:precursor:min_charge' to '-Search:precursor:max_charge'),
'identified_spectra_count' (target PSMs after the FDR filters), 'decoy_psm_count', 'psm_rows' (its rows in quantms.psm.parquet), int64; 'psm_fdr_applied' (bool: whether
'-Search:FDR:PSM' filtered its PSMs, false if the filter was skipped for lack of decoys; null without '-Search:FDR:PSM'
or for a failed search); 'rescoring_applied' (bool; null:
the search did not rescore), 'rescoring_skipped_reason', 'rescoring_warning' (string); 'prediction_nce' (double; null:
no prediction); 'precursor_error_median_ppm', 'precursor_error_mad_ppm', 'precursor_tolerance_recommended_ppm',
'fragment_error_median_ppm', 'fragment_error_mad_ppm', 'fragment_tolerance_recommended_ppm' (double; null: no estimate,
fewer than 10 PSMs): the mass errors of the best hits of the run's target PSMs after the FDR filters (decoys, and hits
without a target/decoy annotation, left out), signed, observed minus theoretical m/z in ppm: of the precursor, its m/z
corrected by the hit's isotope error (the 13C peak the search matched), in an open search of the PSMs without a delta
mass (within 0.05 Da of zero) only; of the fragments, every annotated b and y peak (without neutral losses) of these
PSMs (with '-Search:calibration:recalibrate curve' of the corrected peaks, and 'fragment_tolerance_recommended_ppm'
null: such errors hold only for a search that subtracts the same curve). The median is that of the signed errors (the bias of the run), the MAD their median absolute deviation from the
median (unscaled), and the recommended tolerance the symmetric one that covers the bias and three standard deviations of
a normal distribution estimated robustly: ceil(|median| + 3 * 1.4826 * MAD). The fragment errors are those of the
matched peaks, so within the searched fragment tolerance: a recommended fragment tolerance near it says that the
searched one may be too narrow rather than right (the report's "Tolerance estimate" is the same); 'search_seconds'
(double).
quantms.sample.parquet: the sample of each run ('sample_accession' the stem; 'organism' and 'organism_part' "not
available", as SDRF has an unknown value).
quantms.provenance.parquet: one row per step, in order: 'database_search' 'peptide_search' (tool ProSE; parameters
database_file, enzyme, enzyme_specificity, missed_cleavages, peptide_min_length, peptide_max_length,
precursor_mass_tolerance_lower, precursor_mass_tolerance_upper, precursor_mass_tolerance_unit,
fragment_mass_tolerance, fragment_mass_tolerance_unit, min_charge, max_charge, fixed_modifications,
variable_modifications, clip_nterm_methionine, decoy_mode, decoy_string, decoy_position, open_search, calibration,
chunked, isotope_error_convention (the sign of ProSE's own isotope_error meta value, which Percolator saw:
observed_minus_theoretical or theoretical_minus_observed), extra_features (the Percolator features beyond the standard
ones, by their names in 'additional_scores'), db_target_proteins, db_decoy_proteins, indexed_peptides,
indexed_fragments, seconds_index_build, seconds_total, and in open search with -out_mod_analysis_dir
mod_analysis_delta_masses and mod_analysis_ptms, the file names of the run's tables in that directory; 'config': every
parameter of this tool as one JSON object); 'rescoring' 'spectrum_prediction' (tool OpenMS, PeptDeep's models; only if
some input was predicted; parameters method, ms2_model, instrument, rescoring_features); 'rescoring' 'psm_rescoring'
(tool OpenMS, its Percolator; with 'Search:rescore'; parameter method); 'fdr_filtering' 'target_decoy_fdr' (tool
ProSE; psm_fdr, protein_fdr, psm_fdr_method, protein_fdr_method, psm_fdr_applied: the PSM FDR filtered the PSMs of every
input that was searched (see the run view's psm_fdr_applied), protein_fdr_applied: the protein FDR was applied to a
complete protein set, one input or the pooled set of -out_merged); 'protein_inference' 'protein_grouping' (tool
ProSE; algorithm, pooled). 'tool_version' is the version of OpenMS.
Protein groups: with '-qpx_extended' a run without protein inference gets one group per protein in its pg.parquet
(without a global_qvalue). With several inputs and the pooled evaluation ('-Search:FDR:protein' > 0 or '-out_merged'),
quantms.pg.parquet holds the groups of the pooled inference (with its protein FDR; a row per group and run, the view's
key), also without '-qpx_extended'.
@note Decoys: '-keep_decoys' keeps the decoy PSMs and decoy proteins that pass the FDR thresholds in a final result, e.g.
for showing target and decoy score distributions (see "Final results vs. intermediates").
@note Several input files: give all files that share the database and the search parameters to one call ('-in a.mzML b.mzML ...'). The fragment index is then built once instead of once per file, and with more than one thread the next mzML file is read while the current one is searched. Each file's outputs depend on '-Search:FDR:protein' (see "Final results vs. intermediates"), and the whole run usually takes less time than one call per file. Compare search engines in the same mode.
@note Threads: '-threads' sets the threads of the search ('-threads 0': the physical cores the process may use, without their hardware threads); an mzML file read while the search runs takes its threads from these if they are fewer than the physical cores the process may use (otherwise it reads with threads of its own). For many files on a machine with many cores, several processes at 16-32 threads, each searching a share of the files, finish sooner than one process at 64 threads. With many threads on a shared machine, set the environment variable OMP_WAIT_POLICY=passive: idle OpenMP threads then sleep instead of spinning, which saves CPU time at about the same wall time. Do not bind threads (OMP_PROC_BIND, OMP_PLACES, GOMP_CPU_AFFINITY), which made ProSE slower. With several input files and at least 12 threads, the post-processing of a file (protein mapping, Percolator, FDR) runs on max(9, threads/4) additional threads next to the search of the next file, which is then in memory as well; not with bound threads, 'low_memory', on Windows, or with LLVM's OpenMP runtime (libomp: on macOS, in builds with Clang, and in conda environments that use it in place of libgomp).
@note Memory in chunked multi-file runs: '-Search:database:chunk_size' bounds the fragment-index memory only. With multiple '-in' files and chunking active, the chunk-major schedule keeps every input file's preprocessed MS2 spectra in memory for the whole search. In fragment-index mode the search merges preliminary matches from all partitions. It retains up to '-Search:scoring:max_candidates_per_spectrum' compact matches per spectrum and scores them once after querying the last partition. Charge and isotope hypotheses remain distinct. Earlier versions applied the limit separately to each partition. The global limit can reduce accepted PSM counts. To score more candidates, increase '-Search:scoring:max_candidates_per_spectrum' and allow for additional memory and scoring time. The nonspecific peptide-mass mode still scores each partition separately. Allow about 24 bytes per retained candidate (about 1.2 GB for one million spectra at a cap of 50), plus container overhead. Budget for all loaded spectra and shortlists on top of one partition's index, or split very large cohorts across separate invocations (see the sharded-FDR workflow below).
@note Memory: on Linux with glibc, ProSE sets glibc's malloc top pad to 64 MiB (mallopt M_TOP_PAD), so that the heap of a thread's arena is made writable at once instead of page by page (with many threads the latter kept the kernel busy; no change of results). Not if the environment sets the top pad itself (GLIBC_TUNABLES=glibc.malloc.top_pad=...), nor with OPENMS_MALLOC_DEFAULTS=0. Huge pages for glibc's malloc, which cut the page faults of a large search (a 64-thread HeLa search was 8 % faster), can be requested with GLIBC_TUNABLES=glibc.malloc.hugetlb=1 (glibc 2.35 or later, transparent huge pages 'madvise' or 'always').
@note Exit: on Linux, ProSE hands the release of its memory at the end to a short-lived helper process, so that its caller sees the end earlier (40-80 ms for a small search, about 0.8 s for a 250,000-spectrum run; exit code and outputs unchanged). OPENMS_FAST_EXIT=0 (or false, no, off) turns this off. Caveat: the helper is a process of its own for that moment, so a parent that does not reap the children it adopts (an init process or subreaper that waits only for its own child) keeps one zombie process per run; shells, systemd, Slurm and Apptainer reap it. Not used under a debugger or tracer, nor under a seccomp filter (as in some container runtimes and systemd services).
@note Distributed (sharded) searches: '-Search:FDR:protein' 0 on each node, then @ref TOPP_ProteomicsLFQ ('-psmFDR' and '-proteinFDR' 0.01, '-picked_proteinFDR' true, the same FASTA) on the intermediates of all shards (see "Final results vs. intermediates").

<B>The command line parameters of this tool are:</B>
@verbinclude TOPP_ProSE.cli
<B>INI file documentation of this tool:</B>
@htmlinclude TOPP_ProSE.html
*/

// We do not want this class to show up in the docu:
/// @cond TOPPCLASSES

class ProSE :
    public TOPPBase
{
  /// Removes the Parquet files of an earlier run from the output directory @p dir (none if empty): runs/*.parquet and
  /// STEM.*.parquet of the @p stems. False (logged) if one cannot be removed.
  static bool removeEarlierParquetFiles_(const std::string& dir, const StringList& stems)
  {
    if (dir.empty()) return true;
    StringList stale, files;
    File::fileList(dir + "/runs", "*.parquet", stale, true);
    for (const std::string& stem : stems)
    {
      File::fileList(dir, stem + ".*.parquet", files, true);
      stale.insert(stale.end(), files.begin(), files.end());
    }
    for (const std::string& file : stale)
    {
      if (!File::remove(file))
      {
        OPENMS_LOG_ERROR << "Cannot remove '" << file << "', a file of an earlier run in the output directory." << endl;
        return false;
      }
    }
    if (!stale.empty())
    {
      OPENMS_LOG_INFO << "Removed " << stale.size() << " Parquet files of an earlier run from '" << dir << "'." << endl;
    }
    return true;
  }

  public:
    ProSE() :
      TOPPBase("ProSE",
        "Annotates bottom-up MS/MS spectra using ProSE.")
    {
    }

  protected:
    /// Identification output format: idparquet for a .idparquet name, otherwise idXML. Names without a known
    /// extension (e.g. TOPPAS '.unknown' outputs) are written as idXML.
    static FileTypes::Type identificationOutputType_(const std::string& path)
    {
      return FileHandler::getTypeByFileName(path) == FileTypes::IDPARQUET ? FileTypes::IDPARQUET : FileTypes::IDXML;
    }

    void registerOptionsAndFlags_() override
    {
      registerInputFileList_("in", "<files>", StringList(), "Input spectrum file(s). Multiple files are searched against the same database; the fragment index is built once and reused. "
                             "An mzML file may also be given as a remote location (s3://bucket/run.mzML, http://, https:// or ftp://): it is streamed, not downloaded to disk.",
                             true, false, {"remote"});
      setValidFormats_("in", { "mzML",
#ifdef WITH_MZPEAK
        "mzpeak",
#endif
#ifdef WITH_OPENTIMS
        "d",
#endif
#ifdef WITH_THERMO_RAW
        "raw",
#endif
      });

      registerInputFile_("database", "<file>", "", "Input protein sequence database in FASTA format.");
      setValidFormats_("database", ListUtils::create<std::string>("fasta"));

      registerOutputFileList_("out", "<files>", StringList(), "Output identification file(s), one per -in: idXML or an idparquet directory bundle (format by extension). Must have the same number of entries as -in.", false);
      setValidFormats_("out", ListUtils::create<std::string>("idXML,idparquet"));

      registerOutputFileList_("out_idxml", "<files>", StringList(), "Deprecated alias of -out (same behaviour, idXML or idparquet by extension). Cannot be combined with -out.", false, true);
      setValidFormats_("out_idxml", ListUtils::create<std::string>("idXML,idparquet"));

      registerOutputDir_("out_qpx", "<dir>", "", "Output directory for QPX exchange format Parquet files. Writes per-input runs/<basename>.psm.parquet and runs/<basename>.pg.parquet, and quantms.psm.parquet and quantms.pg.parquet of the whole run (see also -qpx_extended): the folder is one QPX dataset (prefix quantms). The pg files are written only when protein groups were actually inferred, which needs 'FDR:protein' > 0 (with decoys), or '-out_merged' with more than one input; an identification-only run produces no pg file rather than an empty one. The Parquet files of an earlier run in the folder (quantms.*.parquet, runs/*.parquet) are removed.", false, true);

      registerOutputDir_("out_parquet", "<dir>", "", "Output directory for OpenMS internal format Parquet files. Writes per-input runs/<basename>.psm/proteins/pg/search_params.parquet, and openms.psm/proteins/pg/search_params.parquet of the whole run: the folder is one dataset (prefix openms). With several inputs and 'FDR:protein' > 0 or -out_merged also merged.proteins.parquet and merged.pg.parquet (the pooled proteins). The Parquet files of an earlier run in the folder (openms.*.parquet, merged.*.parquet, runs/*.parquet) are removed.", false, true);

      registerOutputFile_("out_merged", "<file>", "", "Optional output of all PSMs pooled across the input files, with a protein inference across them (BasicProteinInferenceAlgorithm) and, with 'Search:FDR:protein' > 0, the picked-protein FDR (see the tool documentation, 'Final results vs. intermediates'). Only useful with multiple -in files. idXML or an idparquet directory bundle (format by extension).", false);
      setValidFormats_("out_merged", ListUtils::create<std::string>("idXML,idparquet"));

      registerOutputFileList_("out_pin", "<files>", StringList(), "Output Percolator input (.pin/.tsv) file(s) for external rescoring. Must have the same number of entries as -in. It holds the PSMs before the rescoring and before any FDR filter, with ProSE's own scores and all reported hits: 'Search:rescore' and 'Search:FDR:*' apply to the other outputs only.", false, true);
      setValidFormats_("out_pin", ListUtils::create<std::string>("tsv"));

      registerOutputDir_("out_mod_analysis_dir", "<dir>", "", "Optional directory to write modification-analysis tables (delta-mass, PTM stats) when running in open-search mode. When set, per-file tables are written using each input file's basename and an additional aggregate table is written across all input files. The analysis covers the PSMs of each input that pass 'Search:FDR:PSM', before the protein FDR (the evidence for the mass shifts, also of PSMs whose proteins the protein FDR removes). Has no effect in closed-search mode.", false, true);

      registerOutputFile_("summary_out", "<file>", "", "Optional YAML file capturing the end-of-search report (per-file identification statistics, shared configuration/database/index facts, timing and output manifest) for pipeline ingestion. The same information is printed to the command line unless -no_summary is set.", false, true);
      setValidFormats_("summary_out", ListUtils::create<std::string>("yaml"));

      registerFlag_("no_summary", "Suppress the end-of-search report printed to the command line. The -summary_out YAML file (if requested) is still written.", true);

      registerFlag_("qpx_extended", "With -out_qpx: add optional columns to the QPX psm view (all scores in 'additional_scores', 'spectrum_reference', 'isotope_error', 'protein_mappings'; in the per-input files also PeptDeep's predicted b/y intensities) and write the QPX mz view of the spectra of each input's PSMs (filtered peaks, see -qpx_peak_top) and the QPX run, sample and provenance views (quantms.run/sample/provenance.parquet: the inputs with their statistics, the steps of the search with their parameters); a run without protein inference gets one protein group per protein. See the tool documentation.", true);
      registerDoubleOption_("qpx_peak_window", "<Th>", 100.0, "-qpx_extended: the m/z window of the peak filter of the mz view.", false, true);
      setMinFloat_("qpx_peak_window", 1.0);
      registerIntOption_("qpx_peak_top", "<n>", 100, "-qpx_extended: the most intense peaks kept per -qpx_peak_window (with every annotated peak); 0 keeps all peaks.", false, true);
      setMinInt_("qpx_peak_top", 0);
      registerFlag_("keep_decoys", "Keep the decoy PSMs and proteins that pass the FDR thresholds in the outputs of a final result (Search:FDR:protein > 0; see the tool documentation, 'Final results vs. intermediates').", true);


      // put search algorithm parameters at Search: subtree of parameters
      Param search_algo_params_with_subsection;
      search_algo_params_with_subsection.insert("Search:", toolSearchDefaults_());
      registerFullParam_(search_algo_params_with_subsection);
    }

    /// ProSEAlgorithm's defaults with the tool's own configuration (int16, quality gate v2 of 26 Oct 2026): symmetric
    /// protein N-terminal decoys (decoys generate, decoy_method keep_termini), 'Acetyl (Protein N-term)' among the variable
    /// modifications, the terminal rescoring features and stratum q-values; since 2 Nov 2026 also the automatic mass
    /// tolerances (calibration:enabled) with the m/z recalibration (calibration:recalibrate offset, 10 RT chunks) and the
    /// second 13C peak as a precursor isotope error (isotope_error_min -2). The library keeps its defaults for these nine
    /// (decoys auto, decoy_method reverse, Oxidation (M) only, no terminal features or stratum q-values, calibration off,
    /// no recalibration, isotope_error_min -1); its
    /// CalcMass handling (not a training feature, #10717) and charge range (recorded charges outside of it are not
    /// searched, #10713) are those of OpenMS develop.
    static Param toolSearchDefaults_()
    {
      Param p = ProSEAlgorithm().getDefaults();
      const auto set = [&p](const std::string& key, const ParamValue& value)
      {
        const std::string description = p.getDescription(key);
        const auto tags = p.getTags(key);
        const auto restrictions = p.getEntry(key).valid_strings;
        p.setValue(key, value, description, std::vector<std::string>(tags.begin(), tags.end()));
        if (!restrictions.empty()) { p.setValidStrings(key, restrictions); }
      };
      set("decoys", "generate");
      set("decoy_method", "keep_termini");
      set("modifications:variable", std::vector<std::string>{"Oxidation (M)", "Acetyl (Protein N-term)"});
      set("rescoring:terminal_features", "true");
      set("rescoring:stratum_q_values", "true");
      // automatic mass tolerances and the second 13C peak (2 Nov 2026; the library keeps calibration off and -1)
      set("calibration:enabled", "true");
      set("precursor:isotope_error_min", -2);
      // m/z recalibration from the calibration pass (2 Nov 2026): the median error of each tenth of the run is taken off
      // the precursor and fragment m/z the search uses, then the windows are set around zero (library default: none)
      set("calibration:recalibrate", "offset");
      set("calibration:recalibrate_rt_chunks", 10);
      return p;
    }

    /// The PeptDeep prediction of one PSM row of -qpx_extended: its 'predicted_*' columns (null when @p has_prediction
    /// is false)
    struct PSMPrediction_
    {
      bool has_prediction = false;
      std::vector<std::string> ion_type;
      std::vector<float> mz, intensity;
    };

    /// The rows per row group of the per-input psm and mz files of -qpx_extended: a viewer reads the peaks and the
    /// prediction of one PSM by decoding its row group (with ~600 peaks per spectrum about 1.2 MB of peaks)
    static constexpr Int64 QPX_SPECTRA_ROW_GROUP = 256;

    /// The deisotoping of ProSE's search for the peak filter of the mz view (as ProSEAlgorithm decides it, from its
    /// parameters @p search_params)
    static void setDeisotoping_(const Param& search_params, QPXDatasetExport::PeakFilter& filter)
    {
      const auto value = [&](const std::string& key, const std::string& fallback)
      {
        return search_params.exists(key) ? search_params.getValue(key).toString() : fallback;
      };
      const double tolerance = search_params.exists("fragment:mass_tolerance")
                                 ? static_cast<double>(search_params.getValue("fragment:mass_tolerance")) : 20.0;
      filter.deisotoped = value("fragment:deisotope", "auto") != "false"
                          && Deisotoper::isToleranceSupported(tolerance, value("fragment:mass_tolerance_unit", "ppm") == "ppm");
      filter.cap_at_precursor = value("fragment:deisotope_charge_cap", "precursor") == "precursor";
    }

    /// A phase line of the -qpx_extended work on the input @p in_file, "-qpx_extended: <in_file>: <what>", written at once
    /// (std::endl flushes the log): a progress parser follows the work by these lines (see the tool documentation)
    static void logPhase_(const std::string& in_file, const std::string& what)
    {
      OPENMS_LOG_INFO << "-qpx_extended: " << in_file << ": " << what << endl;
    }

    /// Where collectPSMSpectra_() writes the mz view of an input: the folder and prefix of its QPX dataset
    /// (runs/<basename>.mz.parquet), the writer configuration and the footer keys
    struct MzTarget_
    {
      std::string directory, prefix;
      ParquetWriteConfig config;
      std::map<std::string, std::string> keys;
      std::string file() const { return directory + "/" + prefix + ".mz.parquet"; }
    };

    /// The native IDs of @p peptide_ids that have one (for ArrowIOHelpers::qpxScanFormat())
    static std::vector<std::string> spectrumReferences_(const PeptideIdentificationList& peptide_ids)
    {
      std::vector<std::string> references;
      references.reserve(peptide_ids.size());
      for (const PeptideIdentification& id : peptide_ids)
      {
        std::string reference = id.getSpectrumReference();
        if (!reference.empty()) { references.push_back(std::move(reference)); }
      }
      return references;
    }

    /// The QPX files of one input without -qpx_extended (runs/<basename>.psm.parquet, and runs/<basename>.pg.parquet
    /// where protein groups were inferred): the tables, built by buildQPXRunFiles_(), written by writeQPXRunFiles_()
    /// on any thread; psm and scan_format are kept for quantms.psm.parquet, pg for quantms.pg.parquet
    struct QPXRunFiles_
    {
      std::shared_ptr<arrow::Table> psm, pg; // (null: the build returned none, warned by the output)
      std::string scan_format;
      std::string psm_file, pg_file;
      // the footers, minted here in file order (psm, then pg): UniqueIdGenerator's sequence is fixed in test mode
      std::shared_ptr<const arrow::KeyValueMetadata> psm_meta, pg_meta;
      bool has_groups = false; // pg has rows (else no pg file: see the output)
      std::string pg_error;    // the protein groups could not be built (the input fails; the psm file is still written)
      // psm passed ArrowIOHelpers::validateQPXTable() already (a single input: the table is written twice, as the run's
      // file and as quantms.psm.parquet, checked once by the output): the writes skip the check
      bool psm_validated = false;
    };

    /// Builds the tables of the QPX files of one input into @p files (see QPXRunFiles_) from @p runs and @p ids, with
    /// @p threads (the scan format; the psm table takes the team of this thread); @p pg_async: the protein groups on a
    /// thread of their own meanwhile (not where the team is small). Throws as the exporters do (e.g. std::bad_alloc);
    /// what was built before stays in @p files (the psm table, if the groups failed).
    static void buildQPXRunFiles_(QPXRunFiles_& files, const std::vector<ProteinIdentification>& runs, const PeptideIdentificationList& ids,
                                  const std::string& runs_dir, const std::string& basename, int threads, bool pg_async)
    {
      files = QPXRunFiles_();
      files.psm_file = runs_dir + "/" + basename + ".psm.parquet";
      files.pg_file = runs_dir + "/" + basename + ".pg.parquet";
      std::future<std::shared_ptr<arrow::Table>> pg_build;
      if (pg_async)
      {
        pg_build = std::async(std::launch::async, [&runs, &ids]() { return ProteinGroupArrowExport::exportToArrow(runs, ids); });
      }
      files.psm = QPXFile::exportPSMsToQPXArrow(runs, ids, /*export_all_psms=*/false);
      files.scan_format = ArrowIOHelpers::qpxScanFormat(spectrumReferences_(ids), threads);
      if (files.psm)
      {
        std::map<std::string, std::string> keys;
        if (!files.scan_format.empty()) { keys["scan_format"] = files.scan_format; }
        files.psm_meta = ArrowIOHelpers::qpxFileMetadata("psm_file", ParquetWriteConfig{}, keys);
      }
      try
      {
        files.pg = pg_async ? pg_build.get() : ProteinGroupArrowExport::exportToArrow(runs, ids);
        // Row count via the library helper, not arrow::Table::num_rows(): Arrow is confined to libOpenMS' implementation,
        // and on Windows its symbols are dllimport, so calling the member here links on Linux but not on MSVC.
        files.has_groups = files.pg && ArrowIOHelpers::tableRowCount(files.pg) > 0;
        if (files.has_groups) { files.pg_meta = ArrowIOHelpers::qpxFileMetadata("pg_file"); }
      }
      catch (const std::exception& e) // (as before, the psm file is written and the input fails: reported by the caller)
      {
        files.pg_error = e.what();
        files.has_groups = false;
      }
    }

    /// Writes the files of buildQPXRunFiles_() of @p in_file, each with @p threads (the psm file, then the pg file if
    /// there are groups; the footer stamped by concatenateAndWriteToParquet(), as Arrow is confined to libOpenMS), logging a failure: {psm written, pg written} (true where there is nothing to write). The
    /// tables are only read: the caller may keep using them meanwhile.
    /// @p staged: written as <file>.part, published by publishQPXRunFiles_() (the files of a run written during the
    /// search: the output directory keeps the earlier run's files until the search succeeded, see the output)
    static std::pair<bool, bool> writeQPXRunFiles_(const QPXRunFiles_& files, const std::string& in_file, int threads, bool staged)
    {
      std::pair<bool, bool> written{true, true};
      ParquetWriteConfig config;
      config.threads = threads;
      const std::string part = staged ? ".part" : "";
      if (files.psm)
      {
        ParquetWriteConfig psm_config = config;
        psm_config.validated = files.psm_validated;
        written.first = files.psm_meta && ArrowIOHelpers::concatenateAndWriteToParquet({files.psm}, files.psm_file + part, psm_config, files.psm_meta);
        if (!written.first)
        {
          OPENMS_LOG_ERROR << "Failed to write QPX PSM parquet for " << in_file << " -> " << files.psm_file << endl;
        }
      }
      if (files.has_groups)
      {
        written.second = files.pg_meta && ArrowIOHelpers::concatenateAndWriteToParquet({files.pg}, files.pg_file + part, config, files.pg_meta);
        if (!written.second)
        {
          OPENMS_LOG_ERROR << "Failed to write QPX PG parquet for " << in_file << " -> " << files.pg_file << endl;
        }
      }
      return written;
    }

    /// Renames the staged files of writeQPXRunFiles_() that it wrote (@p written, its result: {psm, pg}) to their
    /// names, and removes a staged file it did not complete (left by an exception, or by an earlier invocation);
    /// false (logged) if one cannot be renamed
    static bool publishQPXRunFiles_(const QPXRunFiles_& files, const std::string& in_file, const std::pair<bool, bool>& written)
    {
      bool ok = true;
      for (const auto& [file, done] : {std::make_pair(files.psm_file, written.first && files.psm),
                                       std::make_pair(files.pg_file, written.second && files.has_groups)})
      {
        if (!File::exists(file + ".part")) { continue; }
        if (!done)
        {
          if (!File::remove(file + ".part")) { OPENMS_LOG_WARN << "Cannot remove the staged file '" << file << ".part'." << endl; }
        }
        else if (!File::rename(file + ".part", file, true, false))
        {
          OPENMS_LOG_ERROR << "Failed to write QPX parquet for " << in_file << " -> " << file << " (cannot rename " << file << ".part)" << endl;
          ok = false;
          if (!File::remove(file + ".part")) { OPENMS_LOG_WARN << "Cannot remove the staged file '" << file << ".part'." << endl; }
        }
      }
      return ok;
    }

    /// The spectra and predictions of the PSMs of one searched file (collectPSMSpectra_())
    struct SpectraOfFile_
    {
      /// the QPX mz view of the file's MS2 spectra of its PSMs, without its table (written already; see @c mz_rows), and
      /// per element of the file's peptide identifications whether it has the row of its spectrum (for its
      /// 'spectrum_reference')
      QPXDatasetExport::MzView mz;
      /// the rows of the mz view; 0 if it could not be built (or the spectra could not be read)
      Size mz_rows = 0;
      /// the mz view was built, but could not be written (logged)
      bool mz_write_failed = false;
      /// the predictions: one entry per row of the file's psm view (per element of its peptide identifications with hits)
      std::vector<PSMPrediction_> predictions;
    };

    /**
      @brief The QPX mz view of the MS2 spectra of the PSMs of one searched file, with filtered peaks, and the PeptDeep
      predictions of its PSMs (-qpx_extended)

      Never throws because of the spectra or the predictions: a failed re-read of @p in_file or a failed prediction is
      logged as a warning and leaves no mz view or null prediction columns; the search result of the file is not
      affected. Only std::bad_alloc propagates: out of memory is not taken for an unreadable file.

      The spectra are read again from @p in_location (the input as given; @p in_file is its name, which differs for a
      remote location with credentials or a query, see FileHandler::displayName()), as the search reads them (ProSEAlgorithm::loadSpectra(): one pass,
      parsed in parallel), keeping only the MS2 spectra of the PSMs' native IDs; the mz view is QPXDatasetExport::mzView()
      of them, with @p filter, built and written to @p mz_target while the predictions are made (on a thread of its
      own): the caller removes its file if the psm file of the input cannot be written. After a failed re-read no PSM
      has its spectrum (a null spectrum_reference). The predictions
      are PeptDeep's at the NCE of the file: the one PeptDeep rescoring stored on the run ('peptdeep_nce'), else
      'peptdeep:nce' if set, else the one PeptDeepRescoring::selectNCE() selects for @p peptide_ids (as
      PeptDeepRescoring::annotate() would); the NCE is then stored on the run.
    */
    SpectraOfFile_ collectPSMSpectra_(const std::string& in_file, const std::string& in_location, const Param& search_params,
                                      std::vector<ProteinIdentification>& protein_ids,
                                      const PeptideIdentificationList& peptide_ids, const QPXDatasetExport::PeakFilter& filter,
                                      const MzTarget_& mz_target)
    {
      SpectraOfFile_ result;
      std::vector<PSMPrediction_> out(peptide_ids.size()); // per element of peptide_ids

      // -- peaks: the MS2 spectra of the PSMs, as the file has them --
      std::unordered_set<std::string> native_ids; // of the PSMs
      for (const PeptideIdentification& id : peptide_ids)
      {
        if (!id.getHits().empty()) { native_ids.insert(id.getSpectrumReference()); }
      }
      PeakMap spectra; // the spectra of the PSMs (several, if a native ID is not unique in the file)
      bool read = true;
      logPhase_(in_file, "reading spectra");
      try
      {
        spectra = ProSEAlgorithm::loadSpectra(in_location, [&native_ids](const MSSpectrum& spectrum)
        {
          return spectrum.getMSLevel() == 2 && native_ids.count(spectrum.getNativeID()) > 0;
        });
      }
      catch (const std::bad_alloc&)
      {
        throw; // out of memory is no unreadable file: the caller fails the input
      }
      catch (const std::exception& e)
      {
        OPENMS_LOG_WARN << "-qpx_extended: cannot read the spectra of " << in_file << " again (" << e.what()
                        << "); no mz view is written for it, and the spectrum_reference of its PSMs is null." << endl;
        spectra.clear(true);
        read = false;
      }

      // -- the mz view: a row per spectrum, in the order of its first PSM; built and written on a thread of its own,
      //    while the predictions are made below --
      struct MzOfFile
      {
        QPXDatasetExport::MzView mz;
        Size rows = 0;
        bool table = false; // (built)
        bool write_failed = false;
      };
      std::future<MzOfFile> mz_of_file;
      if (read)
      {
#ifdef _OPENMP
        // the OpenMP threads of this thread (a new thread starts with the default of the process), by value: the thread
        // may start after this block has ended
        mz_of_file = std::async(std::launch::async, [&, threads = omp_get_max_threads()]()
#else
        mz_of_file = std::async(std::launch::async, [&]()
#endif
        {
#ifdef _OPENMP
          if (!SysInfo::ompThreadCountIsGlobal()) { omp_set_num_threads(threads); } // (global: the process's number, this one)
#endif
          MzOfFile built;
          built.mz = QPXDatasetExport::mzView(spectra, peptide_ids, ArrowIOHelpers::qpxRunFileName(in_file), filter);
          built.rows = ArrowIOHelpers::tableRowCount(built.mz.table);
          built.table = built.mz.table != nullptr;
          if (built.mz.table)
          {
            // (writeDataset() logs a failure)
            built.write_failed = !QPXDatasetExport::writeDataset(mz_target.directory, mz_target.prefix,
                                                                 {{"mz", {{built.mz.table}, mz_target.config, mz_target.keys}}});
            built.mz.table.reset();
          }
          return built;
        });
      }

      // -- predictions --
#ifdef WITH_ONNX
      try
      {
        predictPSMSpectra_(in_file, search_params, protein_ids, peptide_ids, spectra, out);
      }
      catch (const std::bad_alloc&)
      {
        throw; // out of memory is no failed prediction: the caller fails the input
      }
      catch (const std::exception& e)
      {
        OPENMS_LOG_WARN << "-qpx_extended: PeptDeep could not predict the spectra of " << in_file << " (" << e.what()
                        << "); the predicted_* columns of its PSMs are null." << endl;
        out.assign(peptide_ids.size(), PSMPrediction_());
      }
#else
      (void)search_params;
      (void)protein_ids;
      static bool told = false;
      if (!told)
      {
        OPENMS_LOG_INFO << "-qpx_extended: this OpenMS was built without ONNX Runtime, so PeptDeep cannot predict; "
                        << "the spectra are written and the predicted_* columns are null." << endl;
        told = true;
      }
#endif
      // -- the mz view, once built and written --
      QPXDatasetExport::MzView& mz = result.mz;
      bool table = false;
      if (mz_of_file.valid())
      {
        MzOfFile built = mz_of_file.get();
        table = built.table;
        mz = std::move(built.mz);
        result.mz_rows = built.rows;
        result.mz_write_failed = built.write_failed;
      }
      else
      {
        mz.has_spectrum.assign(peptide_ids.size(), false);
      }
      if (mz.without_spectrum > 0)
      {
        OPENMS_LOG_WARN << "-qpx_extended: " << mz.without_spectrum << " PSM(s) of " << in_file
                        << " have no MS2 spectrum of their native ID (and RT) in the file; the mz view has none for them,"
                        << " and their spectrum_reference is null." << endl;
      }
      if (mz.unresolved > 0)
      {
        OPENMS_LOG_WARN << "-qpx_extended: " << mz.unresolved << " PSM(s) of " << in_file << " are of a spectrum that shares its"
                        << " native ID with another spectrum (at another RT), which has the mz row of that native ID: the mz"
                        << " view has none for them, and their spectrum_reference is null (unresolved)." << endl;
      }
      if (read && !table)
      {
        OPENMS_LOG_WARN << "-qpx_extended: the mz view of " << in_file << " could not be built (see the error above); no mz"
                        << " view is written for it, and the spectrum_reference of its PSMs is null." << endl;
      }
      OPENMS_LOG_INFO << "-qpx_extended: " << in_file << ": " << result.mz_rows
                      << " spectra of its PSMs, " << mz.peaks_kept << " of " << mz.peaks_read << " peaks kept";
      if (filter.top > 0)
      {
        OPENMS_LOG_INFO << " (the " << filter.top << " most intense per " << filter.window << " Th and the annotated ones)";
      }
      OPENMS_LOG_INFO << endl;
      for (Size i = 0; i < peptide_ids.size(); ++i)
      {
        if (!peptide_ids[i].getHits().empty()) { result.predictions.push_back(std::move(out[i])); } // (a row)
      }
      return result;
    }
#ifdef WITH_ONNX
    /// The predicted ions of the PeptDeep prediction @p flat of @p peptide at precursor charge @p z, as
    /// PeptDeepMS2Inference::toSpectrum() decodes it (with its defaults): its b and y ions of charge 1 (and 2 for
    /// precursors of charge 2 or more), relative to the most intense of them, without those of 0.01 or less, with
    /// TheoreticalSpectrumGenerator's m/z, by m/z. None (no prediction) if @p flat is empty (not predicted) or has no
    /// intensity.
    static PSMPrediction_ predictedIons_(const std::string& peptide, int z, const std::vector<float>& flat)
    {
      PSMPrediction_ ions;
      if (flat.empty()) { return ions; } // not predicted (counted by the caller)
      const MSSpectrum spectrum = PeptDeepMS2Inference::toSpectrum(AASequence::fromString(peptide), z, flat);
      ions.has_prediction = !spectrum.empty();
      const auto& names = spectrum.getStringDataArrays().at(0);
      ions.ion_type.assign(names.begin(), names.end());
      ions.mz.reserve(spectrum.size());
      ions.intensity.reserve(spectrum.size());
      for (const Peak1D& peak : spectrum)
      {
        ions.mz.push_back(static_cast<float>(peak.getMZ()));
        ions.intensity.push_back(peak.getIntensity());
      }
      return ions;
    }

    /// The session of PeptDeep's MS2 model for the predictions of -qpx_extended: loaded once per run, at its first use
    /// (the model, threads and batch size are those of the search parameters, the same for every input)
    std::unique_ptr<PeptDeepMS2Inference> ms2_session_;

    PeptDeepMS2Inference& ms2Session_(const std::string& ms2_model, int threads, int batch_size)
    {
      if (!ms2_session_) { ms2_session_ = std::make_unique<PeptDeepMS2Inference>(ms2_model, threads, static_cast<size_t>(batch_size)); }
      return *ms2_session_;
    }

    /// The predictions of collectPSMSpectra_(), into @p out. Throws on failure (the caller logs it).
    void predictPSMSpectra_(const std::string& in_file, const Param& search_params,
                            std::vector<ProteinIdentification>& protein_ids,
                            const PeptideIdentificationList& peptide_ids, const PeakMap& spectra,
                            std::vector<PSMPrediction_>& out)
    {
      if (protein_ids.empty()) { return; }
      // As ProSEAlgorithm resolves the models of 'peptdeep:enable' (relative to share/OpenMS of the build or install).
      const StringList model_dirs = {std::string(OPENMS_BINARY_PATH) + "/share/OpenMS"};
      const std::string ms2_model = File::find(search_params.getValue("peptdeep:ms2_model").toString(), model_dirs);
#ifdef _OPENMP
      const int threads = std::max(1, omp_get_max_threads());
#else
      const int threads = 1;
#endif
      const int batch_size = search_params.getValue("peptdeep:batch_size");
      const std::string instrument = search_params.getValue("peptdeep:instrument").toString();

      // The NCE: the one PeptDeep rescoring used, else 'peptdeep:nce' if set, else the one PeptDeepRescoring::selectNCE()
      // selects (as annotate() would).
      ProteinIdentification& run = protein_ids[0];
      std::string nce_source = "from PeptDeep rescoring";
      const double fixed_nce = search_params.getValue("peptdeep:nce");
      if (!run.metaValueExists(PeptDeepRescoring::NCE_META_VALUE) && fixed_nce > 0.0)
      {
        run.setMetaValue(PeptDeepRescoring::NCE_META_VALUE, fixed_nce);
        nce_source = "set";
      }
      else if (!run.metaValueExists(PeptDeepRescoring::NCE_META_VALUE))
      {
        // The NCE PeptDeep rescoring would have selected (its selection, without predicting all PSMs and computing its
        // features); it logs no "[PeptDeepRescoring]" lines of its own, so that a progress parser does not take this
        // for the rescoring
        logPhase_(in_file, "selecting NCE");
        PeptDeepRescoring rescoring;
        Param p = rescoring.getParameters();
        p.setValue("ms2_model", ms2_model);
        p.setValue("instrument", instrument);
        rescoring.setParameters(p);
        rescoring.setLogType(log_type_);
        rescoring.selectNCE(spectra, protein_ids, peptide_ids, ms2Session_(ms2_model, threads, batch_size));
        if (!run.metaValueExists(PeptDeepRescoring::NCE_META_VALUE))
        {
          OPENMS_LOG_WARN << "-qpx_extended: no NCE selected for " << in_file << "; the predicted_* columns are null." << endl;
          return;
        }
        nce_source = "selected";
      }
      const double nce = run.getMetaValue(PeptDeepRescoring::NCE_META_VALUE);

      // The distinct (peptide, charge) pairs of the rows, of the charges the model predicts (1 to 6).
      std::map<std::pair<std::string, int>, Size> key_of;
      std::vector<std::string> peptides;
      std::vector<float> charges;
      std::vector<Size> row_key(peptide_ids.size(), std::numeric_limits<Size>::max());
      Size outside_charges = 0;
      for (Size i = 0; i < peptide_ids.size(); ++i)
      {
        if (peptide_ids[i].getHits().empty()) { continue; }
        const PeptideHit& hit = peptide_ids[i].getHits()[0];
        const int z = hit.getCharge();
        if (z < 1 || z > 6) { ++outside_charges; continue; }
        if (hit.getSequence().size() < 2) { continue; }
        const auto [it, inserted] = key_of.emplace(std::make_pair(hit.getSequence().toString(), z), peptides.size());
        if (inserted)
        {
          peptides.push_back(it->first.first);
          charges.push_back(static_cast<float>(z));
        }
        row_key[i] = it->second;
      }
      if (outside_charges > 0)
      {
        OPENMS_LOG_INFO << "-qpx_extended: " << outside_charges << " PSM(s) of " << in_file
                        << " have a precursor charge outside 1 to 6, which PeptDeep does not predict; their predicted_* columns are null." << endl;
      }
      if (peptides.empty()) { return; }

      std::ostringstream predicting;
      predicting << "predicting " << peptides.size() << " peptides at NCE " << nce << " (" << nce_source << ")";
      logPhase_(in_file, predicting.str());
      PeptDeepMS2Inference& ms2 = ms2Session_(ms2_model, threads, batch_size);
      const int64_t instrument_index = ML::instrumentIndex(instrument);
      std::vector<std::vector<float>> predicted;
      try
      {
        predicted = ms2.predictMS2(peptides, charges, std::vector<float>(peptides.size(), static_cast<float>(nce)),
                                   std::vector<int64_t>(peptides.size(), instrument_index));
      }
      catch (const Exception::InvalidValue& e)
      {
        // The model's output cannot be decoded (its channels, rank or element type): the same for every peptide, so
        // no peptide is predicted again one by one. Reported once, with the reason. (A peptide the model predicts
        // too few cleavage positions for is an IllegalArgument, handled below.)
        predicted.assign(peptides.size(), {});
        OPENMS_LOG_WARN << "-qpx_extended: the PeptDeep MS2 model's output cannot be used (" << e.getMessage()
                        << "); the predicted_* columns of " << in_file << " are null." << endl;
      }
      catch (const Exception::BaseException&)
      {
        // A peptide the model cannot take fails the whole call: predict one by one, and leave out those that fail.
        predicted.assign(peptides.size(), {});
        Size failed = 0;
        for (Size k = 0; k < peptides.size(); ++k)
        {
          try
          {
            predicted[k] = ms2.predictMS2({peptides[k]}, {charges[k]}, {static_cast<float>(nce)}, {instrument_index}).at(0);
          }
          catch (const Exception::BaseException&) { ++failed; }
        }
        OPENMS_LOG_WARN << "-qpx_extended: PeptDeep could not predict " << failed << " of " << peptides.size()
                        << " peptides of " << in_file << "; their predicted_* columns are null." << endl;
      }

      // The b and y ions of each pair, independently of each other: in parallel (exceptions must not leave the
      // parallel region). predictMS2() refuses a model with another output layout, so every prediction is decodable.
      std::vector<PSMPrediction_> ions_of_key(peptides.size());
      std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 64)
      for (SignedSize k = 0; k < static_cast<SignedSize>(peptides.size()); ++k)
      {
        try
        {
          const Size key = static_cast<Size>(k);
          ions_of_key[key] = predictedIons_(peptides[key], static_cast<int>(charges[key]), predicted[key]);
        }
        catch (...)
        {
#pragma omp critical (ProSE_predictPSMSpectra)
          if (!failure) { failure = std::current_exception(); }
        }
      }
      if (failure) { std::rethrow_exception(failure); }
      for (Size i = 0; i < peptide_ids.size(); ++i)
      {
        if (row_key[i] == std::numeric_limits<Size>::max()) { continue; }
        const PSMPrediction_& ions = ions_of_key[row_key[i]];
        out[i].has_prediction = ions.has_prediction;
        out[i].ion_type = ions.ion_type;
        out[i].mz = ions.mz;
        out[i].intensity = ions.intensity;
      }
    }
#endif

    /// Whether ProSE's 'isotope_error' meta values of the run @p protein_ids are observed minus theoretical (the record
    /// 'isotope_error_convention' of its search parameters; without it they are theoretical minus observed)
    static bool isotopeObservedMinusTheoretical_(const std::vector<ProteinIdentification>& protein_ids)
    {
      if (protein_ids.empty()) { return true; } // no PSMs: no isotope errors
      const ProteinIdentification::SearchParameters& sp = protein_ids[0].getSearchParameters();
      return sp.metaValueExists("isotope_error_convention")
             && sp.getMetaValue("isotope_error_convention").toString() == "observed_minus_theoretical";
    }

    /// The prediction columns of the per-input psm files of -qpx_extended ('predicted_ion_type_array',
    /// 'predicted_mz_array', 'predicted_intensity_array'), one entry per row of @p predictions, which are moved out
    static std::vector<ArrowIOHelpers::ParquetColumn> predictionColumns_(std::vector<PSMPrediction_>& predictions)
    {
      using Column = ArrowIOHelpers::ParquetColumn;
      auto column = [](const std::string& name, Column::Type type) { Column c; c.name = name; c.type = type; return c; };
      Column ion_type = column("predicted_ion_type_array", Column::Type::UTF8_LIST);
      Column mz = column("predicted_mz_array", Column::Type::FLOAT_LIST);
      Column intensity = column("predicted_intensity_array", Column::Type::FLOAT_LIST);
      for (PSMPrediction_& p : predictions)
      {
        ion_type.utf8_lists.push_back(std::move(p.ion_type));
        ion_type.null_rows.push_back(!p.has_prediction);
        mz.float_lists.push_back(std::move(p.mz));
        mz.null_rows.push_back(!p.has_prediction);
        intensity.float_lists.push_back(std::move(p.intensity));
        intensity.null_rows.push_back(!p.has_prediction);
      }
      predictions.clear();
      predictions.shrink_to_fit();
      // (moved into the result: returning an initializer list would copy every column)
      std::vector<Column> columns;
      for (Column* c : {&ion_type, &mz, &intensity}) { columns.push_back(std::move(*c)); }
      return columns;
    }

    /// The footer keys of the mz.parquet files of -qpx_extended: the peak filter of their peaks
    static std::map<std::string, std::string> peakMetadata_(const QPXDatasetExport::PeakFilter& filter)
    {
      return {{"prose_peak_window", QPXDatasetExport::formatNumber(filter.window, "0")}, {"prose_peak_top", std::to_string(filter.top)},
              {"prose_peak_annotated", "kept"}};
    }

    /// The footer keys of the per-input psm.parquet files of -qpx_extended: the model of their 'predicted_*_array'
    /// columns; the rest is in the run and provenance views
    static std::map<std::string, std::string> predictionMetadata_(const Param& search_params)
    {
      std::map<std::string, std::string> meta;
      if (search_params.exists("peptdeep:ms2_model"))
      {
        meta["prose_prediction_ms2_model"] = File::basename(search_params.getValue("peptdeep:ms2_model").toString());
      }
      if (search_params.exists("peptdeep:instrument"))
      {
        meta["prose_prediction_instrument"] = search_params.getValue("peptdeep:instrument").toString();
      }
      return meta;
    }

    /// The names of ProSE's exit codes (ProSEAlgorithm::ExitCodes), the run view's 'search_status'
    static std::string searchStatus_(ProSEAlgorithm::ExitCodes code)
    {
      switch (code)
      {
        case ProSEAlgorithm::ExitCodes::EXECUTION_OK: return "EXECUTION_OK";
        case ProSEAlgorithm::ExitCodes::INPUT_FILE_EMPTY: return "INPUT_FILE_EMPTY";
        case ProSEAlgorithm::ExitCodes::UNEXPECTED_RESULT: return "UNEXPECTED_RESULT";
        case ProSEAlgorithm::ExitCodes::ILLEGAL_PARAMETERS: return "ILLEGAL_PARAMETERS";
        default: return "UNKNOWN_ERROR";
      }
    }

    /// The runs of the QPX run view of -qpx_extended (quantms.run.parquet): one per input, in input order
    /// (run_accession = run_file_name: the input's stem; one sample of the stem with label LFQ; the search's enzyme and
    /// modifications)
    static std::vector<QPXDatasetExport::Run> runs_(const ProSEAlgorithm::SharedSearchStats& sh, const StringList& in_list)
    {
      std::vector<QPXDatasetExport::Run> runs;
      for (const std::string& in : in_list)
      {
        QPXDatasetExport::Run run;
        run.accession = File::stemName(in);
        run.run_file_name = run.accession;
        run.file_name = File::basename(in);
        QPXDatasetExport::RunSample sample;
        sample.accession = run.accession;
        run.samples.push_back(sample);
        if (!sh.enzyme.empty()) { run.enzymes.push_back(sh.enzyme); }
        run.fixed_modifications = sh.fixed_mods;
        run.variable_modifications = sh.variable_mods;
        runs.push_back(std::move(run));
      }
      return runs;
    }

    /// ProSE's optional columns of the QPX run view (runs_(); see the tool documentation): the search status, counts,
    /// rescoring, prediction NCE, error estimates and seconds of each input (with @p test_mode 0 seconds, so the view
    /// can be compared with a reference, as TOPPBase fixes the time of the data processing in test mode)
    static std::vector<ArrowIOHelpers::ParquetColumn> runExtraColumns_(const ProSEAlgorithm::MultiFileSearchResult& mfres,
                                                                       const StringList& in_list, const std::vector<Int64>& psm_rows,
                                                                       bool rescore, bool test_mode)
    {
      using Column = ArrowIOHelpers::ParquetColumn;
      auto column = [](const std::string& name, Column::Type type) { Column c; c.name = name; c.type = type; return c; };
      Column status = column("search_status", Column::Type::UTF8);
      Column ms2 = column("ms2_spectra_count", Column::Type::INT64);
      Column profile = column("profile_spectra_count", Column::Type::INT64);
      Column charge_out_of_range = column("charge_out_of_range_spectra_count", Column::Type::INT64);
      Column identified = column("identified_spectra_count", Column::Type::INT64);
      Column decoys = column("decoy_psm_count", Column::Type::INT64);
      Column rows = column("psm_rows", Column::Type::INT64);
      Column psm_fdr_applied = column("psm_fdr_applied", Column::Type::BOOL);
      Column applied = column("rescoring_applied", Column::Type::BOOL);
      Column skipped = column("rescoring_skipped_reason", Column::Type::UTF8);
      Column warning = column("rescoring_warning", Column::Type::UTF8);
      Column nce = column("prediction_nce", Column::Type::DOUBLE);
      Column seconds = column("search_seconds", Column::Type::DOUBLE);
      std::vector<Column> errors;
      for (const char* name : {"precursor_error_median_ppm", "precursor_error_mad_ppm", "precursor_tolerance_recommended_ppm",
                                      "fragment_error_median_ppm", "fragment_error_mad_ppm", "fragment_tolerance_recommended_ppm"})
      {
        errors.push_back(column(name, Column::Type::DOUBLE));
      }
      auto optional_text = [](Column& c, const std::string& s) { c.utf8_values.push_back(s); c.null_rows.push_back(s.empty()); };
      auto optional_number = [](Column& c, bool valid, double v)
      {
        c.double_values.push_back(valid && std::isfinite(v) ? v : 0.0);
        c.null_rows.push_back(!(valid && std::isfinite(v)));
      };
      for (Size i = 0; i < in_list.size(); ++i)
      {
        const bool searched = i < mfres.per_file.size();
        const ProSEAlgorithm::SearchResult* pf = searched ? &mfres.per_file[i] : nullptr;
        status.utf8_values.push_back(pf ? searchStatus_(pf->exit_code) : "UNKNOWN_ERROR");
        ms2.int64_values.push_back(pf ? static_cast<Int64>(pf->stats.ms2_spectra) : 0);
        profile.int64_values.push_back(pf ? static_cast<Int64>(pf->stats.profile_spectra) : 0);
        charge_out_of_range.int64_values.push_back(pf ? static_cast<Int64>(pf->stats.charge_out_of_range_spectra) : 0);
        identified.int64_values.push_back(pf ? static_cast<Int64>(pf->stats.target_psms) : 0);
        decoys.int64_values.push_back(pf ? static_cast<Int64>(pf->stats.decoy_psms) : 0);
        rows.int64_values.push_back(i < psm_rows.size() ? psm_rows[i] : 0);
        // whether FDR:PSM filtered the PSMs: null without FDR:PSM (or a failed search); false if it was skipped (a
        // search without decoys), so that a viewer does not take the PSMs for filtered ones
        psm_fdr_applied.int64_values.push_back(pf && pf->stats.fdr_applied ? 1 : 0);
        psm_fdr_applied.null_rows.push_back(!(mfres.shared.psm_fdr_threshold > 0.0) || !searched || pf->exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK);
        // the rescoring outcome: null without rescoring ('Search:rescore' off)
        applied.int64_values.push_back(pf && pf->percolator.applied ? 1 : 0);
        applied.null_rows.push_back(!rescore);
        optional_text(skipped, pf ? pf->percolator.skipped_reason : std::string());
        optional_text(warning, pf ? pf->percolator.warning : std::string());
        double run_nce = std::numeric_limits<double>::quiet_NaN();
        if (pf && !pf->protein_ids.empty() && pf->protein_ids[0].metaValueExists("peptdeep_nce"))
        {
          run_nce = static_cast<double>(pf->protein_ids[0].getMetaValue("peptdeep_nce"));
        }
        optional_number(nce, true, run_nce);
        seconds.double_values.push_back(pf && !test_mode ? pf->stats.seconds_search : 0.0);
        const ProSEAlgorithm::RunStatistics empty_stats;
        const ProSEAlgorithm::RunStatistics& st = pf ? pf->stats : empty_stats;
        optional_number(errors[0], st.prec_tol_valid, st.prec_err_median);
        optional_number(errors[1], st.prec_tol_valid, st.prec_err_mad);
        optional_number(errors[2], st.prec_tol_valid, st.prec_err_recommended);
        optional_number(errors[3], st.frag_tol_valid, st.frag_err_median);
        optional_number(errors[4], st.frag_tol_valid, st.frag_err_mad);
        optional_number(errors[5], st.frag_tol_valid && !st.frag_err_after_curve, st.frag_err_recommended);
      }
      std::vector<Column> columns = {status, ms2, profile, charge_out_of_range, identified, decoys, rows, psm_fdr_applied, applied, skipped, warning, nce};
      columns.insert(columns.end(), errors.begin(), errors.end());
      columns.push_back(seconds);
      return columns;
    }

    /// The steps of the run for the QPX provenance view of -qpx_extended (quantms.provenance.parquet), with the
    /// parameters a viewer shows (see the tool documentation)
    std::vector<QPXDatasetExport::ProvenanceStep> provenanceSteps_(const ProSEAlgorithm::MultiFileSearchResult& mfres,
                                                                   const Param& search_params, bool rescore,
                                                                   bool protein_fdr_applied, bool pooled,
                                                                   const std::string& mod_delta_masses,
                                                                   const std::string& mod_ptms) const
    {
      const ProSEAlgorithm::SharedSearchStats& sh = mfres.shared;
      auto flag = [](bool b) -> std::string { return b ? "true" : "false"; };
      auto value = [&](const std::string& key) -> std::string
      {
        return search_params.exists(key) ? search_params.getValue(key).toString() : std::string();
      };
      std::vector<QPXDatasetExport::ProvenanceStep> steps;

      // The parameters of the tool, with remote inputs by their names: a location may hold credentials (see main_())
      Param tool_params = getParam_();
      if (tool_params.exists("in"))
      {
        std::vector<std::string> inputs = tool_params.getValue("in").toStringVector();
        if (std::any_of(inputs.begin(), inputs.end(), [](const std::string& in) { return FileHandler::isRemote(in); }))
        {
          for (std::string& in : inputs) { in = FileHandler::displayName(in); }
          tool_params.setValue("in", inputs);
        }
      }
      QPXDatasetExport::ProvenanceStep search{"database_search", "peptide_search", "ProSE", {},
                                              QPXDatasetExport::paramToJSON(tool_params), {"psm"}};
      auto& p = search.parameters;
      p.emplace_back("database_file", sh.database_file);
      p.emplace_back("enzyme", sh.enzyme);
      std::string specificity = value("peptide:enzyme_specificity");
      bool clip = false;
      std::vector<std::string> features;
      bool observed_minus_theoretical = true;
      for (const auto& pf : mfres.per_file)
      {
        if (pf.protein_ids.empty()) { continue; }
        const ProteinIdentification::SearchParameters& sp = pf.protein_ids[0].getSearchParameters();
        specificity = EnzymaticDigestion::NamesOfSpecificity[sp.enzyme_term_specificity];
        clip = sp.metaValueExists("peptide:clip_nterm_methionine") && sp.getMetaValue("peptide:clip_nterm_methionine").toString() == "true";
        observed_minus_theoretical = isotopeObservedMinusTheoretical_(pf.protein_ids);
        if (sp.metaValueExists("extra_features"))
        {
          for (const std::string& feature : ListUtils::create<std::string>(sp.getMetaValue("extra_features").toString()))
          {
            const std::string name = QPXDatasetExport::scoreName(feature);
            if (!name.empty() && feature != "score") { features.push_back(name); }
          }
        }
        break;
      }
      p.emplace_back("enzyme_specificity", specificity);
      p.emplace_back("missed_cleavages", std::to_string(sh.missed_cleavages));
      p.emplace_back("peptide_min_length", value("peptide:min_size"));
      p.emplace_back("peptide_max_length", value("peptide:max_size"));
      p.emplace_back("precursor_mass_tolerance_lower", QPXDatasetExport::formatNumber(sh.precursor_tol_lower, "0"));
      p.emplace_back("precursor_mass_tolerance_upper", QPXDatasetExport::formatNumber(sh.precursor_tol_upper, "0"));
      p.emplace_back("precursor_mass_tolerance_unit", sh.precursor_tol_unit);
      p.emplace_back("fragment_mass_tolerance", QPXDatasetExport::formatNumber(sh.fragment_tol, "0"));
      p.emplace_back("fragment_mass_tolerance_unit", sh.fragment_tol_unit);
      p.emplace_back("min_charge", std::to_string(sh.min_charge));
      p.emplace_back("max_charge", std::to_string(sh.max_charge));
      p.emplace_back("fixed_modifications", ListUtils::concatenate(sh.fixed_mods, ","));
      p.emplace_back("variable_modifications", ListUtils::concatenate(sh.variable_mods, ","));
      p.emplace_back("clip_nterm_methionine", flag(clip));
      p.emplace_back("decoy_mode", sh.decoy_mode);
      p.emplace_back("decoy_string", mfres.decoy_string);
      p.emplace_back("decoy_position", mfres.decoy_is_prefix ? "prefix" : "suffix");
      p.emplace_back("open_search", flag(sh.open_search));
      p.emplace_back("calibration", flag(sh.calibration_enabled));
      if (!sh.recalibrate.empty() && sh.recalibrate != "none") { p.emplace_back("recalibrate", sh.recalibrate); }
      p.emplace_back("chunked", flag(sh.chunked));
      p.emplace_back("isotope_error_convention", observed_minus_theoretical ? "observed_minus_theoretical" : "theoretical_minus_observed");
      p.emplace_back("extra_features", ListUtils::concatenate(features, ","));
      p.emplace_back("db_target_proteins", std::to_string(sh.db_target_proteins));
      p.emplace_back("db_decoy_proteins", std::to_string(sh.db_decoy_proteins));
      p.emplace_back("indexed_peptides", std::to_string(sh.indexed_peptides));
      p.emplace_back("indexed_fragments", std::to_string(sh.indexed_fragments));
      p.emplace_back("seconds_index_build", QPXDatasetExport::formatNumber(sh.seconds_index_build, "0"));
      p.emplace_back("seconds_total", QPXDatasetExport::formatNumber(sh.seconds_total, "0"));
      if (!mod_delta_masses.empty()) { p.emplace_back("mod_analysis_delta_masses", mod_delta_masses); }
      if (!mod_ptms.empty()) { p.emplace_back("mod_analysis_ptms", mod_ptms); }
      steps.push_back(std::move(search));

      // PeptDeep: its features for the rescoring ('Search:peptdeep:enable') and the predicted spectra of the psm files
      // (-qpx_extended), at the NCE of each run (run view: prediction_nce); category 'rescoring', as the closest one
      bool predicted = false;
      for (const auto& pf : mfres.per_file)
      {
        if (!pf.protein_ids.empty() && pf.protein_ids[0].metaValueExists("peptdeep_nce")) { predicted = true; }
      }
      if (predicted)
      {
        // (tool OpenMS: PeptDeep's models run in OpenMS' ONNX implementation, of OpenMS' version)
        QPXDatasetExport::ProvenanceStep prediction{"rescoring", "spectrum_prediction", "OpenMS", {}, "", {"psm"}};
        prediction.parameters = {{"method", "peptdeep_ms2"},
                                 {"ms2_model", File::basename(value("peptdeep:ms2_model"))},
                                 {"instrument", value("peptdeep:instrument")},
                                 {"rescoring_features", value("peptdeep:enable")}};
        steps.push_back(std::move(prediction));
      }
      if (rescore)
      {
        // (tool OpenMS: its own Percolator implementation, of OpenMS' version)
        steps.push_back({"rescoring", "psm_rescoring", "OpenMS", {{"method", "percolator"}}, "", {"psm"}});
      }
      // FDR:PSM filtered the PSMs of every input that was searched (run view: psm_fdr_applied of each)
      bool psm_fdr_applied = sh.psm_fdr_threshold > 0.0;
      Size searched = 0;
      for (const auto& pf : mfres.per_file)
      {
        if (pf.exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK) { continue; }
        ++searched;
        psm_fdr_applied = psm_fdr_applied && pf.stats.fdr_applied;
      }
      steps.push_back({"fdr_filtering", "target_decoy_fdr", "ProSE",
                       {{"psm_fdr", QPXDatasetExport::formatNumber(sh.psm_fdr_threshold, "0")}, {"protein_fdr", QPXDatasetExport::formatNumber(sh.protein_fdr_threshold, "0")},
                        {"psm_fdr_method", "target_decoy_competition"}, {"protein_fdr_method", "picked_protein"},
                        {"psm_fdr_applied", flag(psm_fdr_applied && searched > 0)}, {"protein_fdr_applied", flag(protein_fdr_applied)}},
                       "", {"psm", "pg"}});
      steps.push_back({"protein_inference", "protein_grouping", "ProSE",
                       {{"algorithm", "basic_protein_inference"}, {"pooled", flag(pooled)}}, "", {"pg"}});
      return steps;
    }

    ExitCodes main_(int, const char**) override
    {
      // The inputs as given (what is read), and their names (what is logged, stored and used to name the outputs): a
      // remote location (e.g. s3://bucket/run.mzML?region=...) is named without its credentials and query.
      const StringList in_locations = getStringList_("in");
      StringList in_list;
      in_list.reserve(in_locations.size());
      for (const std::string& location : in_locations)
      {
        in_list.push_back(FileHandler::displayName(location));
        // Only the mzML reader streams remote data (a file whose name does not end in .mzML, .mzML.gz or .mzML.bz2
        // cannot be recognized as mzML: the type of a remote location is that of its name). A remote stream is
        // decompressed from gzip and bzip2 only (S3InputSource, HTTPInputSource), not from a ZIP archive (.mzML.zip,
        // which a local file may be).
        if (FileHandler::isRemote(location)
            && (FileHandler::getTypeByFileName(in_list.back()) != FileTypes::MZML || FileNameUtils::compressionType(in_list.back()) == FileTypes::ZIP))
        {
          OPENMS_LOG_ERROR << "Remote input '" << in_list.back() << "' (-in) is not named as an mzML file (.mzML, .mzML.gz or .mzML.bz2). "
                           << "Only mzML files, plain or compressed with gzip or bzip2, can be read from a remote location "
                           << "(s3://, http://, https://, ftp://); download other files first." << endl;
          return ILLEGAL_PARAMETERS;
        }
      }
      const std::string database = getStringOption_("database");
      // -out_idxml is the deprecated alias of -out
      const StringList out_new_list = getStringList_("out");
      const StringList out_alias_list = getStringList_("out_idxml");
      if (!out_new_list.empty() && !out_alias_list.empty())
      {
        OPENMS_LOG_ERROR << "-out_idxml is a deprecated alias of -out; give only one of them." << endl;
        return ILLEGAL_PARAMETERS;
      }
      if (!out_alias_list.empty())
      {
        OPENMS_LOG_WARN << "-out_idxml is deprecated; use -out (idXML or idparquet)." << endl;
      }
      const StringList& out_id_list = out_new_list.empty() ? out_alias_list : out_new_list;
      const StringList out_pin_list = getStringList_("out_pin");
      const std::string out_merged = getStringOption_("out_merged");
      const std::string out_qpx_dir = getOutputDirOption("out_qpx");
      const std::string out_parquet_dir = getOutputDirOption("out_parquet");
      // getOutputDirOption auto-creates the directory if it doesn't exist (and returns "" if unset).
      const std::string out_mod_analysis_dir = getOutputDirOption("out_mod_analysis_dir");
      const bool keep_decoys = getFlag_("keep_decoys");
      const bool qpx_extended = getFlag_("qpx_extended");
      QPXDatasetExport::PeakFilter peak_filter;
      peak_filter.window = getDoubleOption_("qpx_peak_window");
      peak_filter.top = static_cast<Size>(getIntOption_("qpx_peak_top"));

      // The per-input Parquet files go to runs/ below the output directory, the files of the whole run stay on top:
      // an input may be named like them (quantms, openms, merged) without overwriting them.
      const std::string qpx_runs_dir = out_qpx_dir + "/runs";
      const std::string parquet_runs_dir = out_parquet_dir + "/runs";

      if (in_list.empty())
      {
        OPENMS_LOG_ERROR << "No input files provided (-in)." << endl;
        return ILLEGAL_PARAMETERS;
      }

      // At least one output must be specified
      if (out_id_list.empty() && out_pin_list.empty() && out_qpx_dir.empty() && out_parquet_dir.empty() && out_merged.empty())
      {
        OPENMS_LOG_ERROR << "No output specified. Provide at least one of -out, -out_pin, -out_qpx, -out_parquet, or -out_merged." << endl;
        return ILLEGAL_PARAMETERS;
      }
      if (qpx_extended && out_qpx_dir.empty())
      {
        OPENMS_LOG_ERROR << "-qpx_extended extends the QPX output: it needs -out_qpx." << endl;
        return ILLEGAL_PARAMETERS;
      }

      // -out count must match -in count
      if (!out_id_list.empty() && in_list.size() != out_id_list.size())
      {
        OPENMS_LOG_ERROR << "Number of output files (-out, " << out_id_list.size()
                         << ") must match number of input files (-in, " << in_list.size() << ")." << endl;
        return ILLEGAL_PARAMETERS;
      }

      // -out_pin count must match -in count
      if (!out_pin_list.empty() && in_list.size() != out_pin_list.size())
      {
        OPENMS_LOG_ERROR << "Number of output files (-out_pin, " << out_pin_list.size()
                         << ") must match number of input files (-in, " << in_list.size() << ")." << endl;
        return ILLEGAL_PARAMETERS;
      }

      // The stem of the files of the whole run in the -out_qpx directory (quantms.psm.parquet, ...), and in the
      // -out_parquet directory (openms.psm.parquet, ...; with -out_merged and several inputs also the pooled proteins,
      // merged.proteins.parquet and merged.pg.parquet), next to the subfolder runs/ of the per-input files
      static const std::string QPX_AGGREGATE_STEM = "quantms";
      static const std::string PARQUET_AGGREGATE_STEM = "openms";
      static const std::string PARQUET_POOLED_STEM = "merged";
      // Validate basenames are unique (for parquet directory output)
      if (!out_qpx_dir.empty() || !out_parquet_dir.empty())
      {
        std::set<std::string> basenames;
        for (const auto& in_file : in_list)
        {
          std::string bn = File::stemName(in_file);
          if (!basenames.insert(bn).second)
          {
            OPENMS_LOG_ERROR << "Duplicate input basename '" << bn
                             << "'. Parquet directory output requires unique basenames." << endl;
            return ILLEGAL_PARAMETERS;
          }
        }
      }

      // Create runs/ (the output directories themselves exist already, see getOutputDirOption).
      for (const auto& [option, dir] : {std::pair<std::string, std::string>{"-out_qpx", out_qpx_dir},
                                        std::pair<std::string, std::string>{"-out_parquet", out_parquet_dir}})
      {
        if (!dir.empty() && !File::makeDir(dir + "/runs"))
        {
          OPENMS_LOG_ERROR << "Cannot create the output directory '" << dir << "/runs' (" << option << ")." << endl;
          return CANNOT_WRITE_OUTPUT_FILE;
        }
      }

      ProgressLogger progresslogger;
      progresslogger.setLogType(log_type_);

      Param search_params = getParam_().copy("Search:", true);
      setDeisotoping_(search_params, peak_filter);
      // Percolator rescoring (Search:rescore) runs inside the search, per input file, before its
      // PSM-level FDR; the protein FDR below then works on the rescored PSMs as well.
      const bool rescore = search_params.getValue("rescore").toString() == "true";
      const double user_protein_fdr = static_cast<double>(search_params.getValue("FDR:protein"));

      ProSEAlgorithm sse;
      sse.setParameterNamePrefix("Search:"); // a parameter the search refuses is named as it is set here
      sse.setParameters(search_params);

      // -out_pin is the input of a later rescoring: the PSMs before the rescoring and before any FDR filter. Both
      // Search:rescore (Percolator q-values as scores, only the best hit per spectrum) and FDR:PSM (removes PSMs,
      // q-values as scores) change the PSMs in the search, so the search also hands back each file's PSMs before them.
      const double user_psm_fdr = static_cast<double>(search_params.getValue("FDR:PSM"));
      const bool pin_from_pre_fdr = !out_pin_list.empty() && (user_psm_fdr > 0.0 || rescore);
      sse.setKeepPreFdrPsms(pin_from_pre_fdr);

      // Determine open-search mode the same way the algorithm does, so we can give
      // the user actionable feedback if -out_mod_analysis_dir is set in closed-search.
      const double precursor_tol_lower = static_cast<double>(search_params.getValue("precursor:mass_tolerance_lower"));
      const double precursor_tol_upper = static_cast<double>(search_params.getValue("precursor:mass_tolerance_upper"));
      const std::string precursor_tol_unit = search_params.getValue("precursor:mass_tolerance_unit").toString();
      const bool open_search_mode = FragmentIndex::isOpenSearchMode(precursor_tol_lower,
                                                                    precursor_tol_upper,
                                                                    precursor_tol_unit == "ppm");

      if (!out_mod_analysis_dir.empty() && !open_search_mode)
      {
        OPENMS_LOG_WARN << "-out_mod_analysis_dir was set but the search is in CLOSED-search mode "
                        << "(precursor tolerance [-" << precursor_tol_lower
                        << ", +" << precursor_tol_upper << "] " << precursor_tol_unit
                        << "). Modification-analysis tables will NOT be written." << endl;
      }

      // Build per-file modification-analysis base names if -out_mod_analysis_dir is set.
      // Each per-file base name is "<dir>/<input_basename_without_ext>" so the algorithm
      // appends suffixes like _ModificationAnalysis_DeltaMassStats.tsv.
      // Use a long, unlikely-to-collide aggregate stem so an input named "aggregate.mzML" (or "aggregate.d")
      // doesn't silently overwrite the aggregate output (or vice versa).
      static const std::string AGGREGATE_STEM = "_aggregate_across_files";
      std::vector<std::string> mod_analysis_base_names;
      std::string aggregate_base_name;
      if (!out_mod_analysis_dir.empty() && open_search_mode)
      {
        // Detect collisions: two inputs with the same File::stemName, OR an input whose
        // stem matches the aggregate stem. We refuse to run rather than silently overwrite.
        std::map<std::string, Size> stem_to_first_index;
        for (Size i = 0; i < in_list.size(); ++i)
        {
          const std::string stem = File::stemName(in_list[i]);
          if (stem == AGGREGATE_STEM)
          {
            OPENMS_LOG_ERROR << "Input file '" << in_list[i] << "' has basename '" << stem
                             << "' which would collide with the reserved aggregate output name. "
                             << "Rename the file or omit -out_mod_analysis_dir." << endl;
            return ILLEGAL_PARAMETERS;
          }
          auto [it, inserted] = stem_to_first_index.emplace(stem, i);
          if (!inserted)
          {
            OPENMS_LOG_ERROR << "Two -in files share basename '" << stem
                             << "': '" << in_list[it->second] << "' and '" << in_list[i]
                             << "'. Per-file modification-analysis TSVs would overwrite each other. "
                             << "Rename one of them or omit -out_mod_analysis_dir." << endl;
            return ILLEGAL_PARAMETERS;
          }
        }

        mod_analysis_base_names.reserve(in_list.size());
        for (const std::string& in_file : in_list)
        {
          mod_analysis_base_names.push_back(out_mod_analysis_dir + "/" + File::stemName(in_file));
        }
        aggregate_base_name = out_mod_analysis_dir + "/" + AGGREGATE_STEM;
      }

      // The mzML reader needs the PSI-MS controlled vocabulary (ControlledVocabulary::getPSIMSCV(), read once per process
      // from five OBO files, 60-170 ms) when it parses the header of the first file, in the background next to the FASTA
      // read and the index build, which then wait for it. One more thread loads it during the start of the search, so
      // that the reader finds it (partly) loaded: only with more than one thread, an mzML input and the five files
      // readable (a load that fails anyway is ignored here, and the reader's own call then loads it again and throws as
      // before). The load prints nothing for the files shipped with OpenMS (it warns about malformed OBO files only).
      // The thread ends with the start-up: joined after the search, or on an exception.
      struct JoinOnReturn
      {
        std::thread thread;
        ~JoinOnReturn() { if (thread.joinable()) { thread.join(); } }
      } cv_load;
#ifdef _OPENMP
      try // any failure here only means no preload
      {
        // the files of getPSIMSCV(), which File::find() takes from /CV/ if they exist there, else from the shared data
        static constexpr const char* cv_files[] = {"psi-ms.obo", "quality.obo", "unit.obo", "brenda.obo", "goslim_goa.obo"};
        const std::string cv_dir = File::getOpenMSDataPath() + "/CV/";
#if _OPENMP >= 200805 // OpenMP 3.0: OMP_THREAD_LIMIT
        const int threads = std::min(omp_get_max_threads(), omp_get_thread_limit()); // as set by TOPPBase from -threads
#else
        const int threads = omp_get_max_threads();
#endif
        const bool cv_needed = threads > 1
          && std::any_of(in_list.begin(), in_list.end(), [](const std::string& in) { return FileHandler::getTypeByFileName(in) == FileTypes::MZML; })
          && std::all_of(std::begin(cv_files), std::end(cv_files), [&cv_dir](const char* obo)
             {
               return !File::exists(std::string("/CV/") + obo) && File::readable(cv_dir + obo);
             });
        if (cv_needed)
        {
          cv_load.thread = std::thread([]()
          {
            try { ControlledVocabulary::getPSIMSCV(); }
            catch (...) {}
          });
        }
      }
      catch (...) {} // no thread: the reader loads it
#endif

      // Single-shot multi-file search: builds the fragment index once and iterates over -in.
      // Timer spans search (incl. Percolator and PSM FDR) + protein FDR + output writing (stopped at report time).
      StopWatch sw_total; sw_total.start();
      // Several inputs: the pooled evaluation (below) with FDR:protein > 0 (the run is the whole experiment, and every
      // output is its final result) or for -out_merged. With FDR:protein > 0 it pools the PSMs of the files by moving
      // them (each file gets its part back), which needs no copy; -out_merged without the protein FDR leaves the files
      // their PSMs, so it pools the search's copy (its pooled aggregate).
      const bool pooled_evaluation = in_list.size() > 1 && (user_protein_fdr > 0.0 || !out_merged.empty());
      const bool build_pooled_aggregate = pooled_evaluation && user_protein_fdr <= 0.0;
      // The identification output (idXML or idparquet) of each file of several is written as soon as its result is final,
      // while the next file is searched (setFileResultConsumer()), unless the pooled evaluation of several inputs may
      // change the files' results (pooled_evaluation). Nothing changes the identifications of a
      // file of several after its search but the database path the search records after the last file (set here on a
      // copy of the runs, as the search does), the proteins of the PSMs that only the protein inference uses (removed
      // here as below) and the run path of the test mode (below): the same file as written below.
      // early_idxml[i]: 1 written, 2 failed (early_idxml_error[i]), 3 see below; 0: written below.
      std::vector<char> early_idxml(in_list.size(), 0);
      std::vector<std::string> early_idxml_error(in_list.size());
      std::vector<std::exception_ptr> early_idxml_exception(in_list.size()); // early_idxml[i] 3: another exception
      // The QPX files of each file of several likewise (buildQPXRunFiles_() and writeQPXRunFiles_() on the consumer's
      // thread, with its share of the threads; staged as .part files and published by the output loop once the search
      // succeeded, where the files of an earlier run are removed): early_qpx[i] keeps its tables for quantms.*;
      // early_qpx_state[i]: 1 written, 2 a write failed (logged there), 3 the build failed (early_qpx_error[i]; the
      // tables built before stay); 0: built and written below.
      std::vector<QPXRunFiles_> early_qpx(in_list.size());
      std::vector<char> early_qpx_state(in_list.size(), 0);
      std::vector<std::string> early_qpx_error(in_list.size());
      std::vector<std::pair<bool, bool>> early_qpx_written(in_list.size(), {false, false}); // (the files written: published)
      // (not with -qpx_extended: it stores the NCE of its predictions on the runs before their idXML is written)
      const bool early_idxml_files = in_list.size() > 1 && !out_id_list.empty() && !pooled_evaluation && !qpx_extended;
      const bool early_qpx_files = in_list.size() > 1 && !out_qpx_dir.empty() && !pooled_evaluation && !qpx_extended;
      // Group mode (early_qpx_files): quantms.psm.parquet is written run by run (ArrowIOHelpers::ParquetTableStream;
      // staged as quantms.psm.parquet.part and published with the merged files below, after the files of an earlier
      // run are removed): the rows of each run appended in input order, on the consumer thread right after the run's
      // own files, or in the output loop for a run the consumer did not get (the last one). A run the consumer skipped
      // (its search failed, or its rescoring was deferred: the consumer cannot tell them apart) stops the stream
      // (qpx_stream_gap): the merged file is then written from all tables after the loop, as before. One thread uses
      // the stream at a time (the search waits for the consumer before it returns). Its footer has the scan_format
      // added at the close, once every run is seen.
      std::unique_ptr<ArrowIOHelpers::ParquetTableStream> qpx_stream;
      const std::string qpx_stream_file = out_qpx_dir.empty() ? std::string() : out_qpx_dir + "/" + QPX_AGGREGATE_STEM + ".psm.parquet";
      Size qpx_stream_next = 0;    // the input whose rows come next
      Size qpx_stream_tables = 0;  // the tables appended
      bool qpx_stream_gap = false; // the stream stopped: see above
      bool qpx_stream_error = false; // a write of the stream failed (logged): the merged output fails, whatever is written after
      // Appends the psm table of input @p i (built: @p files; none: nothing) with @p threads if it is the next; a failure
      // is logged (the stream has failed then: merged_ok below)
      auto qpx_stream_append = [&](Size i, const QPXRunFiles_& files, int threads)
      {
        if (qpx_stream_gap || (qpx_stream && qpx_stream->failed())) { return; }
        if (i != qpx_stream_next) { qpx_stream_gap = true; return; }
        qpx_stream_next = i + 1;
        if (!files.psm) { return; }
        try
        {
          if (!qpx_stream)
          {
            // (its footer; a concatenation would inherit the first run's uuid and creation_date)
            auto psm_meta = ArrowIOHelpers::qpxFileMetadata("psm_file");
            if (!psm_meta) { qpx_stream_gap = true; return; } // (logged; written after the loop, failing the same way)
            qpx_stream = std::make_unique<ArrowIOHelpers::ParquetTableStream>(qpx_stream_file + ".part", ParquetWriteConfig{}, psm_meta);
          }
          if (qpx_stream->append(files.psm, threads)) { ++qpx_stream_tables; } else { qpx_stream_error = true; }
        }
        catch (const std::exception& e)
        {
          OPENMS_LOG_ERROR << "Failed to write " << qpx_stream_file << " (Arrow/Parquet): " << e.what() << endl;
          qpx_stream_error = true;
          if (qpx_stream) { qpx_stream->abandon(); }
        }
      };
      if (early_qpx_files)
      {
        // the staged files of an aborted earlier run (see writeQPXRunFiles_() and qpx_stream): never part of a result
        StringList staged, staged_aggregate;
        File::fileList(qpx_runs_dir, "*.parquet.part", staged, true);
        File::fileList(out_qpx_dir, QPX_AGGREGATE_STEM + ".*.parquet.part", staged_aggregate, true);
        staged.insert(staged.end(), staged_aggregate.begin(), staged_aggregate.end());
        for (const std::string& file : staged)
        {
          if (!File::remove(file)) { OPENMS_LOG_WARN << "Cannot remove the staged file '" << file << "' of an earlier run." << endl; }
        }
      }
      if (early_idxml_files || early_qpx_files)
      {
        const bool test_mode = getFlag_("test");
        sse.setFileResultConsumer([&, test_mode, early_idxml_files, early_qpx_files](Size i, const ProSEAlgorithm::SearchResult& result)
        {
          std::vector<ProteinIdentification> protein_ids;
          bool runs_copied = false;
          std::string copy_error; // (the QPX error, where no idXML is written)
          try
          {
            protein_ids = result.protein_ids;
            if (!protein_ids.empty())
            {
              protein_ids[0].getSearchParameters().db = database;
              if (test_mode) { protein_ids[0].setPrimaryMSRunPath({"file://" + File::basename(in_list[i])}); }
            }
            runs_copied = true;
            if (early_idxml_files)
            {
              FileHandler().storeIdentifications(out_id_list[i], protein_ids, result.peptide_ids, {identificationOutputType_(out_id_list[i])});
              early_idxml[i] = 1;
            }
          }
          catch (const Exception::BaseException& e) // reported below, as by the write there
          {
            early_idxml_error[i] = e.what();
            early_idxml[i] = 2;
            copy_error = e.what();
          }
          catch (const std::exception& e) // rethrown below, as from the write there
          {
            early_idxml_exception[i] = std::current_exception();
            early_idxml[i] = 3;
            copy_error = e.what();
          }
          catch (...)
          {
            early_idxml_exception[i] = std::current_exception();
            early_idxml[i] = 3;
            copy_error = "unknown exception";
          }
          if (early_qpx_files && runs_copied)
          {
            const int threads = SysInfo::ompThreadsOfThisThread(); // the consumer's share (see setFileResultConsumer())
            bool built = false;
            try
            {
              buildQPXRunFiles_(early_qpx[i], protein_ids, result.peptide_ids, qpx_runs_dir, File::stemName(in_list[i]), threads,
                                /*pg_async=*/false);
              built = true;
            }
            catch (const std::exception& e) // reported below, as by the build there
            {
              early_qpx_error[i] = e.what();
              early_qpx_state[i] = 3;
            }
            catch (...)
            {
              early_qpx_error[i] = "unknown exception";
              early_qpx_state[i] = 3;
            }
            if (built)
            {
              bool written = false;
              try
              {
                const auto outcome = writeQPXRunFiles_(early_qpx[i], in_list[i], threads, /*staged=*/true);
                early_qpx_written[i] = outcome;
                written = outcome.first && outcome.second;
              }
              catch (const std::exception& e) // (the tables stay for quantms.*)
              {
                OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_list[i] << " -> " << out_qpx_dir
                                 << " (Arrow/Parquet): " << e.what() << endl;
              }
              catch (...)
              {
                OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_list[i] << " -> " << out_qpx_dir
                                 << " (unknown exception)" << endl;
              }
              early_qpx_state[i] = written && early_qpx[i].pg_error.empty() ? 1 : 2;
              if (!early_qpx[i].pg_error.empty())
              {
                OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_list[i] << " -> " << out_qpx_dir
                                 << " (Arrow/Parquet): " << early_qpx[i].pg_error << endl;
              }
            }
            // its rows of quantms.psm.parquet (those the build gave, whatever the outcome of the writes, as below)
            qpx_stream_append(i, early_qpx[i], threads);
          }
          else if (early_qpx_files)
          {
            early_qpx_error[i] = "the runs could not be copied: " + copy_error;
            early_qpx_state[i] = 3;
            qpx_stream_append(i, early_qpx[i], 1); // (no table: the input is not in the merged file)
          }
        });
      }
      ProSEAlgorithm::MultiFileSearchResult mfres =
        sse.searchWithModificationAnalysis(in_locations, database, mod_analysis_base_names, aggregate_base_name,
                                           build_pooled_aggregate);
      sse.setFileResultConsumer({});
      if (cv_load.thread.joinable()) { cv_load.thread.join(); }
      // the outputs from here on, with the -qpx_extended work (the report's timing)
      const double seconds_searching = sw_total.getClockTime();
      StopWatch sw_qpx_extended;

      if (mfres.per_file.size() != in_list.size())
      {
        OPENMS_LOG_ERROR << "Internal error: per-file result count (" << mfres.per_file.size()
                         << ") does not match input file count (" << in_list.size() << ")." << endl;
        return INTERNAL_ERROR;
      }

      // The output directories hold the files of this run only: the Parquet files of an earlier run into the same
      // directory (of other inputs, or views this run does not write, e.g. a pg file without protein inference) would
      // otherwise be read as part of this dataset. Removed once the search succeeded, right before the new files are
      // written: a run refused for its parameters or failing earlier leaves the earlier result as it is (the QPX files
      // the consumer above wrote during the search are staged as .part files, published below).
      if (!removeEarlierParquetFiles_(out_qpx_dir, {QPX_AGGREGATE_STEM})
          || !removeEarlierParquetFiles_(out_parquet_dir, {PARQUET_AGGREGATE_STEM, PARQUET_POOLED_STEM}))
      {
        return CANNOT_WRITE_OUTPUT_FILE;
      }

      // .pin output feeds an EXTERNAL Percolator, which also needs decoys for target/decoy
      // competition. Warn once if the run is target-only (decoys=ignore, or no decoys in the
      // database) so the user knows the .pin will not be usable for FDR. (decoys=auto/generate
      // ensure decoys are present, so this only fires for an explicit target-only search.)
      if (!out_pin_list.empty() && !mfres.have_decoys)
      {
        OPENMS_LOG_WARN << "-out_pin was requested but the search ran target-only (decoys=ignore, "
                        << "or no decoys in the database); the .pin file will contain no decoys and "
                        << "external Percolator cannot estimate FDR from it. Use '-Search:decoys auto' "
                        << "/ 'generate' or supply a decoy FASTA." << endl;
      }

      // Percolator rescoring outcome per file (Search:rescore): the search rescored the PSMs of each
      // file before its PSM-level FDR; a file it could not rescore keeps its search engine scores
      // (and if only some were rescored, -out_merged cannot pool their runs, see below).
      if (rescore)
      {
        Size n_searched = 0, n_rescored = 0;
        for (Size i = 0; i < in_list.size(); ++i)
        {
          const auto& result = mfres.per_file[i];
          if (result.exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK) continue;
          ++n_searched;
          if (result.percolator.applied)
          {
            ++n_rescored;
            if (!result.percolator.model.empty())
            {
              OPENMS_LOG_INFO << "Percolator model of " << in_list[i] << ": " << result.percolator.model << endl;
            }
            if (!mfres.pooled_psm_fdr && !result.percolator.warning.empty())
            {
              OPENMS_LOG_WARN << "Percolator rescoring of " << in_list[i] << ": " << result.percolator.warning << endl;
            }
          }
          else
          {
            OPENMS_LOG_WARN << "Skipping Percolator rescoring for " << in_list[i] << ": " << result.percolator.skipped_reason
                            << " Keeping the search engine scores." << endl;
          }
        }
        if (n_searched > 0 && n_rescored == 0)
        {
          OPENMS_LOG_WARN << "Percolator rescoring is on (Search:rescore) but no input file could be rescored; "
                          << "all outputs carry the search engine scores." << endl;
        }
      }

      // -out_pin, before the protein FDR below, which removes the decoys of a single input: the PSMs before the
      // rescoring and FDR:PSM, from the copy the search keeps with setKeepPreFdrPsms().
      std::vector<bool> pin_failed(in_list.size(), false);
      std::vector<std::string> written_pin; // paths actually written, for the output manifest in the report
      for (Size i = 0; i < out_pin_list.size(); ++i)
      {
        const std::string& in_file = in_list[i];
        ProSEAlgorithm::SearchResult& result = mfres.per_file[i];
        if (result.exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK) continue; // reported with the other outputs
        try
        {
          if (result.protein_ids.empty())
          {
            OPENMS_LOG_ERROR << "Cannot write .pin for " << in_file
                             << ": no ProteinIdentification/search parameters available." << endl;
            pin_failed[i] = true;
          }
          else
          {
            const auto& sp = result.protein_ids.front().getSearchParameters();
            // (with 'rescoring:fixed_enzyme_termini', as the rescoring computes enzN/enzC)
            const std::string enz_str = ProSEAlgorithm::pinFeatureEnzyme(sp.digestion_enzyme.getName(),
              search_params.getValue("rescoring:fixed_enzyme_termini").toString() == "true");
            const auto colon = sp.charges.find(':');
            const int min_charge = (colon != std::string::npos)
                                     ? StringUtils::toInt32(sp.charges.substr(0, colon))
                                     : StringUtils::toInt32(sp.charges);
            const int max_charge = (colon != std::string::npos)
                                     ? StringUtils::toInt32(sp.charges.substr(colon + 1))
                                     : min_charge;

            // Standard columns (SpecId/Label/ScanNr + mass/charge/enzyme features)
            // come from the centralized helper so .pin output matches PercolatorAdapter
            // and is directly consumable by the percolator CLI.
            StringList feature_set = PercolatorInfile::getStandardFeatureSet(min_charge, max_charge);
            if (sp.metaValueExists("extra_features"))
            {
              StringList extra = ListUtils::create<std::string>(sp.getMetaValue("extra_features").toString());
              feature_set.insert(feature_set.end(), extra.begin(), extra.end());
            }
            if (std::find(feature_set.begin(), feature_set.end(), "score") == feature_set.end())
            {
              feature_set.push_back("score");
            }
            feature_set.push_back("Peptide");
            feature_set.push_back("Proteins");
            PercolatorInfile::store(out_pin_list[i], pin_from_pre_fdr ? result.pre_fdr_peptide_ids : result.peptide_ids,
                                   feature_set, enz_str, min_charge, max_charge);
            written_pin.push_back(out_pin_list[i]);
          }
        }
        catch (const Exception::BaseException& e)
        {
          OPENMS_LOG_ERROR << "Failed to write .pin output for " << in_file
                           << " -> " << out_pin_list[i] << ": " << e.what() << endl;
          pin_failed[i] = true;
        }
        result.pre_fdr_peptide_ids = PeptideIdentificationList(); // release the copy
      }

      // Protein-level FDR. FDR does not compose across runs, so picked-protein FDR is
      // statistically valid only on a COMPLETE protein set: a single input file (handled
      // here) or the pooled set of several inputs (handled below). Filtering each file of a
      // multi-file run separately would not control the FDR of the combined protein list
      // (false positives accumulate across files), so that is deliberately never done.
      // the files whose identifications the protein FDR changed (only these need their statistics recomputed below)
      std::vector<char> protein_fdr_changed(in_list.size(), 0);
      // Whether the protein FDR was applied to a complete protein set (one input here, the pooled set below).
      bool protein_fdr_applied = false;
      if (user_protein_fdr > 0.0 && !mfres.have_decoys)
      {
        OPENMS_LOG_WARN << "FDR:protein is set but the search ran target-only (decoys=ignore, or no decoys in the "
                        << "database); " << (in_list.size() == 1 ? "skipping protein FDR" : "the pooled protein inference "
                           "of the " + StringUtils::toStr(in_list.size()) + " inputs applies no protein FDR")
                        << ". Use '-Search:decoys auto' / 'generate' or supply a decoy FASTA." << endl;
      }
      else if (user_protein_fdr > 0.0 && in_list.size() == 1)
      {
        ProSEAlgorithm::SearchResult& result = mfres.per_file[0];
        if (result.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK
            && !result.protein_ids.empty() && !result.peptide_ids.empty())
        {
          // The single file is the complete experiment, so picked-protein FDR is valid. Shared
          // finalization (inference + picked FDR + decoy removal + ref cleanup) lives in
          // ProSEAlgorithm so this and the library search() path can't drift; it uses the
          // resolved decoy marker (prefix or suffix).
          protein_fdr_applied = ProSEAlgorithm::applyCompleteSetProteinFDR(result.protein_ids, result.peptide_ids,
            mfres.decoy_string, mfres.decoy_is_prefix, user_protein_fdr, /*remove_decoys=*/ !keep_decoys,
            result.inference_only_peptide_ids);
          result.inference_only_peptide_ids = PeptideIdentificationList(); // release the copy
          protein_fdr_changed[0] = 1;
        }
      }

      // The pooled evaluation of several inputs (pooled_evaluation): ProSEAlgorithm::mergeFileResults() pools the PSMs of
      // the files (possibly Percolator-rescored) and runs the protein inference across files and, with FDR:protein > 0,
      // the picked-protein FDR, before the per-file outputs. With FDR:protein > 0 the run is the whole experiment: each
      // file's outputs are its part of the pooled result (splitMergedPsms() below), so that every output has the same PSMs
      // and proteins; -out_merged also writes the pooled result. A failure here fails the run after the report (the
      // per-file outputs are written as searched: mergeFileResults() gives the files their PSMs back).
      bool merged_ok = true;
      // Several inputs, pooled: quantms.pg.parquet holds the protein groups of the pooled inference (a row per group and
      // run; with FDR:protein > 0 the inputs' pg files have the same rows, as they have the pooled groups their PSMs
      // reference, but with FDR:protein 0 they have no groups)
      std::shared_ptr<arrow::Table> pooled_pg_table;
      ExitCodes pooled_error = EXECUTION_OK;
      if (pooled_evaluation)
      {
        ProSEAlgorithm::MergedResult merged;
        bool merged_done = false;
        try
        {
          // (If Percolator rescored only some inputs, mergeFileResults() pools them on ProSE's score and warns.)
          merged = sse.mergeFileResults(mfres, in_list, /*remove_decoys=*/ !keep_decoys);
          merged_done = true;
          protein_fdr_applied = merged.protein_fdr_applied;
          if (getFlag_("test") && !merged.protein_ids.empty())
          {
            StringList basenames;
            for (const auto& f : in_list) basenames.push_back("file://" + File::basename(f));
            merged.protein_ids[0].setPrimaryMSRunPath(basenames);
          }
          if (!out_merged.empty())
          {
            FileHandler().storeIdentifications(out_merged, merged.protein_ids, merged.peptide_ids, {identificationOutputType_(out_merged)});
          }
          if (!out_qpx_dir.empty())
          {
            pooled_pg_table = ProteinGroupArrowExport::exportToArrow(merged.protein_ids, merged.peptide_ids);
          }

          // The pooled proteins and protein groups next to the per-file ones (the per-file runs have no protein
          // inference across files of their own)
          if (!out_parquet_dir.empty())
          {
            merged_ok = ProteinIdentificationArrowIO::exportProteinsToParquet(
                          merged.protein_ids, out_parquet_dir + "/" + PARQUET_POOLED_STEM + ".proteins.parquet") && merged_ok;
            merged_ok = ProteinIdentificationArrowIO::exportProteinGroupsToParquet(
                          merged.protein_ids, out_parquet_dir + "/" + PARQUET_POOLED_STEM + ".pg.parquet") && merged_ok;
          }
        }
        catch (const Exception::BaseException& e)
        {
          OPENMS_LOG_ERROR << "The pooled evaluation of the " << in_list.size() << " inputs failed"
                           << (out_merged.empty() ? std::string() : " (-out_merged " + out_merged + ")") << ": " << e.what()
                           << (merged_done || user_protein_fdr <= 0.0 // the per-file outputs are complete
                               ? ". The run fails, but its per-file outputs, written below, are not affected; only the "
                                 "pooled outputs are missing or incomplete."
                               : ". The run fails; its per-file outputs are written below with the PSMs of each input at "
                                 "FDR:PSM, before the protein FDR: they are not its final result.") << endl;
          // Do NOT propagate yet; the per-file outputs and the report follow.
          pooled_error = CANNOT_WRITE_OUTPUT_FILE;
        }
        // FDR:protein > 0: every output is the final result. The pooled finalization removed PSMs that the files still
        // have (those all of whose proteins failed the protein FDR, without -keep_decoys the decoys) and scored the
        // proteins: each file gets its part of the pooled PSMs and the pooled proteins (with their q-values) and groups
        // they reference.
        if (merged_done && user_protein_fdr > 0.0)
        {
          ProSEAlgorithm::splitMergedPsms(merged, mfres);
          std::fill(protein_fdr_changed.begin(), protein_fdr_changed.end(), 1); // (the statistics are recounted below)
        }
      }
      else if (!out_merged.empty() && in_list.size() == 1)
      {
        OPENMS_LOG_WARN << "-out_merged is only useful with multiple -in files. Skipping merged output." << endl;
      }

      // Protein-FDR finalization mutates the per-file identifications after the search produced
      // RunStatistics. Recompute the
      // result-level stats so the report reflects the final identifications the user
      // receives; the HyperScore distribution and per-phase timing captured during the
      // search are preserved by updateFinalStats().
      // A closed search of a file without protein FDR left the identifications as the search counted them (with the
      // same enzyme): the recount would give the same statistics. An open search's modification analysis runs after
      // the count, so those files are recounted.
      for (Size i = 0; i < in_list.size(); ++i)
      {
        auto& result = mfres.per_file[i];
        if (result.exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK) { continue; }
        if (!protein_fdr_changed[i] && !result.is_open_search) { continue; }
        ProSEAlgorithm::updateFinalStats(result.stats, result.peptide_ids, mfres.shared.enzyme,
                                         /*fdr_applied=*/ result.stats.fdr_applied);
      }

      // Write per-file outputs and track failures.
      // Accumulate Arrow tables for merged parquet output.
      std::vector<std::shared_ptr<arrow::Table>> qpx_psm_tables, qpx_pg_tables;
      // Per-run QPX scan_format tokens, reconciled for the merged file below. A built table
      // no longer carries the native IDs, so this has to be collected as we go.
      std::vector<std::string> qpx_psm_scan_formats;
      // (reserved, and a table whose scan_format cannot be recorded is taken out again: the two stay in step)
      qpx_psm_tables.reserve(in_list.size());
      qpx_psm_scan_formats.reserve(in_list.size());
      qpx_pg_tables.reserve(in_list.size());
      std::vector<std::shared_ptr<arrow::Table>> oms_psm_tables, oms_prot_tables, oms_pg_tables, oms_sp_tables;

      Size failed_count = 0;
      std::vector<bool> input_failed_of(in_list.size(), false); // (counted in failed_count)
      // -qpx_extended: the writes of the inputs' psm and pg files, each on a thread of its own while the run goes on
      // (finished below, after quantms.*: the rows of an input are in quantms.psm.parquet unless its psm file fails)
      struct InputWrite
      {
        Size input = 0;
        std::string in_file, mz_file;          // (mz_file: its mz view, written already)
        std::shared_ptr<arrow::Table> rows;    // its rows of quantms.psm.parquet
        std::future<std::pair<bool, std::set<std::string>>> result; // written, and the views that failed
      };
      std::vector<InputWrite> input_writes;
      // Without -qpx_extended: the writes of the inputs' psm and pg files (writeQPXRunFiles_() of early_qpx[i]), each on a
      // thread of its own while the input's other outputs and quantms.* are written; joined below, before the report
      // (the input fails if a file could not be written). The team of this thread, and the threads of each file written
      // next to another: the encoding runs over the columns, so 8 to 16 threads saturate it.
      std::vector<std::pair<Size, std::future<std::pair<bool, bool>>>> qpx_writes;
#ifdef _OPENMP
      const int qpx_threads = std::max(1, omp_get_max_threads());
#else
      const int qpx_threads = 1;
#endif
      const int qpx_write_threads = std::max(1, std::min(16, qpx_threads / 2));
      // joins one of them: an input whose psm or pg file could not be written fails (once)
      auto finish_qpx_write = [&](std::pair<Size, std::future<std::pair<bool, bool>>>& write)
      {
        std::pair<bool, bool> written{false, false};
        try
        {
          written = write.second.get();
        }
        catch (const std::exception& e)
        {
          OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_list[write.first] << " -> " << out_qpx_dir
                           << " (Arrow/Parquet): " << e.what() << endl;
        }
        if (!(written.first && written.second) && !input_failed_of[write.first])
        {
          input_failed_of[write.first] = true;
          ++failed_count;
        }
      };
      // Paths actually written, for an accurate output manifest in the report.
      std::vector<std::string> written_idxml, written_idparquet;
      // -qpx_extended: the rows of each input in quantms.psm.parquet (its footer says), the footer keys of the per-input
      // psm files, and how they are written: optional columns allowed, and small row groups, so that a viewer can read
      // the peaks of one PSM without decoding those of the whole file
      std::vector<Int64> qpx_psm_rows(in_list.size(), 0);
      const std::map<std::string, std::string> qpx_prediction_keys =
        qpx_extended ? predictionMetadata_(search_params) : std::map<std::string, std::string>{};
      ParquetWriteConfig qpx_extended_config;
      qpx_extended_config.qpx_extra_columns = true;
      qpx_extended_config.threads = qpx_write_threads; // (quantms.psm.parquet: validated and encoded in parallel)
      ParquetWriteConfig qpx_spectra_config = qpx_extended_config;
      qpx_spectra_config.row_group_size = QPX_SPECTRA_ROW_GROUP;
      // the per-input files are written serially: the parallel encoding is over the columns of a row group, and with
      // 256-row groups its tasks cost more than they gain (the largest HeLa run: +4 s with 16 threads)
      qpx_spectra_config.threads = 1;
      // m/z and intensities are mostly distinct: a dictionary per row group would make the files 40 % larger
      qpx_spectra_config.plain_columns = {"predicted_mz_array", "predicted_intensity_array"};
      ParquetWriteConfig qpx_mz_config;
      qpx_mz_config.row_group_size = QPX_SPECTRA_ROW_GROUP;
      qpx_mz_config.plain_columns = {"mz", "intensity"};
      for (Size i = 0; i < in_list.size(); ++i)
      {
        const std::string& in_file = in_list[i];
        ProSEAlgorithm::SearchResult& result = mfres.per_file[i];

        if (result.exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK)
        {
          OPENMS_LOG_ERROR << "Search failed for " << in_file
                           << " (algorithm exit code " << static_cast<int>(result.exit_code) << "). Skipping output." << endl;
          ++failed_count;
          if (qpx_stream_next == i) { ++qpx_stream_next; } // (not in the merged file: the stream goes on with the next)
          continue;
        }

        const std::string basename = File::stemName(in_file);

        // In test mode, replace the absolute MS run path with file://<basename> for reproducible diffs.
        if (getFlag_("test") && !result.protein_ids.empty())
        {
          result.protein_ids[0].setPrimaryMSRunPath({"file://" + File::basename(in_file)});
        }

        // Output modes are independent: a failure in one mode must not skip the
        // sibling modes for the same input. Each mode contributes at most one
        // failure to input_failed; the input counts as failed if any mode failed.
        bool input_failed = pin_failed[i];

        // -- the peaks and predictions of -qpx_extended --
        // Collected before the other outputs: selecting the NCE stores it on the run, which they write. A failed re-read
        // or prediction leaves columns null (collectPSMSpectra_ logs it); running out of memory fails the input.
        // The protein groups of the QPX output, built on a thread of their own while the input's other outputs are (from
        // a copy of its runs, on which -qpx_extended stores the NCE of its predictions; its PSMs are only read)
        std::future<std::shared_ptr<arrow::Table>> pg_build;
        if (!out_qpx_dir.empty() && qpx_extended)
        {
          // (-qpx_extended: a copy of the runs, as the NCE is stored on them meanwhile)
          std::vector<ProteinIdentification> runs_copy = result.protein_ids;
          pg_build = std::async(std::launch::async, [&result, runs = std::move(runs_copy)]() mutable
          {
            if (!runs.empty() && runs[0].getIndistinguishableProteins().empty())
            {
              // -qpx_extended: without protein inference, one group per protein (without a q-value)
              for (const ProteinHit& protein : runs[0].getHits())
              {
                ProteinIdentification::ProteinGroup group;
                group.probability = std::numeric_limits<double>::quiet_NaN();
                group.accessions = {protein.getAccession()};
                runs[0].getIndistinguishableProteins().push_back(group);
              }
            }
            return ProteinGroupArrowExport::exportToArrow(runs, result.peptide_ids);
          });
        }

        SpectraOfFile_ spectra_of_file;
        std::string mz_file;     // -qpx_extended: the mz view of the input,
        bool mz_written = false; // written already (removed below if its psm file cannot be written)
        if (qpx_extended)
        {
          sw_qpx_extended.resume();
          try
          {
            MzTarget_ mz_target{qpx_runs_dir, basename, qpx_mz_config, peakMetadata_(peak_filter)};
            const std::string scan_format = ArrowIOHelpers::qpxScanFormat(spectrumReferences_(result.peptide_ids));
            if (!scan_format.empty()) { mz_target.keys["scan_format"] = scan_format; }
            mz_file = mz_target.file();
            spectra_of_file = collectPSMSpectra_(in_file, in_locations[i], search_params, result.protein_ids, result.peptide_ids, peak_filter,
                                                 mz_target);
            mz_written = spectra_of_file.mz_rows > 0 && !spectra_of_file.mz_write_failed;
            if (spectra_of_file.mz_write_failed) { input_failed = true; } // (logged)
          }
          catch (const std::exception& e)
          {
            OPENMS_LOG_ERROR << "Failed to collect the spectra of the PSMs of " << in_file << ": " << e.what() << endl;
            // (its thread may have written the mz view before the failure, e.g. out of memory in the predictions; no PSM
            // has its spectrum now)
            if (!mz_file.empty()) { File::remove(mz_file); }
            spectra_of_file = SpectraOfFile_();
            spectra_of_file.mz.has_spectrum.assign(result.peptide_ids.size(), false);
            spectra_of_file.predictions.assign(std::count_if(result.peptide_ids.begin(), result.peptide_ids.end(),
                                                             [](const PeptideIdentification& id) { return !id.getHits().empty(); }),
                                               PSMPrediction_());
            input_failed = true;
          }
          sw_qpx_extended.stop();
          logPhase_(in_file, "writing");
        }

        // -- QPX directory output without -qpx_extended -- (before the idXML: the files are written on a thread of
        // their own while the idXML is written, unless they were written after the search of the file, see
        // setFileResultConsumer() above; the tables are kept for quantms.*)
        if (!out_qpx_dir.empty() && !qpx_extended)
        {
          // Wrapped like the sibling modes: the QPX exporters refuse input they cannot key (a merged run whose PSMs
          // lack 'id_merge_index', ambiguous feature identities), and an escaping exception would abort the whole
          // per-file loop rather than failing this mode.
          try
          {
            QPXRunFiles_& files = early_qpx[i];
            if (early_qpx_state[i] == 3)
            {
              OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file << " -> " << out_qpx_dir
                               << " (Arrow/Parquet): " << early_qpx_error[i] << endl;
              input_failed = true;
            }
            else if (early_qpx_state[i] == 2) { input_failed = true; } // (logged there)
            bool built = early_qpx_state[i] == 1 || early_qpx_state[i] == 2;
            if (early_qpx_state[i] == 0)
            {
              try
              {
                buildQPXRunFiles_(files, result.protein_ids, result.peptide_ids, qpx_runs_dir, basename, qpx_threads, /*pg_async=*/qpx_threads > 1);
                built = true;
              }
              catch (const Exception::BaseException& e) // (the tables built before stay, as below)
              {
                OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file << " -> " << out_qpx_dir << ": " << e.what() << endl;
                input_failed = true;
              }
              catch (const std::exception& e)
              {
                OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file << " -> " << out_qpx_dir
                                 << " (Arrow/Parquet): " << e.what() << endl;
                input_failed = true;
              }
              if (built && !files.pg_error.empty())
              {
                OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file << " -> " << out_qpx_dir
                                 << " (Arrow/Parquet): " << files.pg_error << endl;
                input_failed = true;
              }
              if (in_list.size() == 1 && files.psm && qpx_threads > 1)
              {
                // quantms.psm.parquet is this table again: checked once here, with the team, for both writes (a
                // refused table is refused by the writes again, which log it as before)
                ParquetWriteConfig check;
                check.threads = qpx_threads;
                try
                {
                  // (with its footer: the exporter's table has no QPX metadata, so without a footer nothing is checked)
                  files.psm_validated = files.psm_meta && ArrowIOHelpers::validateQPXTable(files.psm, files.psm_file, check, files.psm_meta);
                }
                catch (const std::exception&) { files.psm_validated = false; } // (the writes check it, and fail as before)
              }
            }
            { // the tables, for quantms.* (whatever the outcome of the writes, as before): before the writes start
              if (files.psm)
              {
                qpx_psm_tables.push_back(files.psm);
                // (the two stay in step: a throw of the second takes the table out again)
                try { qpx_psm_scan_formats.push_back(files.scan_format); } catch (...) { qpx_psm_tables.pop_back(); throw; }
              }
              else if (built && !input_failed)
              {
                OPENMS_LOG_WARN << "QPX PSM table build returned null for " << in_file << " — skipping " << files.psm_file << endl;
              }
              if (files.has_groups)
              {
                qpx_pg_tables.push_back(files.pg);
              }
              else if (files.pg)
              {
                // No protein groups, so no pg file. Rows come only from getIndistinguishableProteins(),
                // and ProSE infers proteins in just two places: single-file finalization, which needs
                // 'FDR:protein' > 0 AND decoys, and the merged path, which needs '-out_merged' with several
                // inputs. Identification-only runs open neither, so an empty table is the normal
                // outcome rather than a failure. Writing it anyway produced a schema-valid file saying
                // "no protein groups", which a consumer cannot tell apart from "inference ran and found
                // none" - so the file is omitted and the reason logged instead.
                OPENMS_LOG_INFO << "No protein groups inferred for " << in_file << " — not writing "
                                << files.pg_file << ". Protein inference requires 'FDR:protein' > 0 with "
                                << "decoys, or '-out_merged' with several inputs." << endl;
              }
              else if (built && files.pg_error.empty())
              {
                OPENMS_LOG_WARN << "QPX PG table build returned null for " << in_file << " — skipping " << files.pg_file << endl;
              }
            }
            if (early_qpx_state[i] == 0 && built && qpx_threads > 1)
            {
              // at most two writes pending (next to this thread's work): the oldest is joined first
              while (qpx_writes.size() >= 2) { finish_qpx_write(qpx_writes.front()); qpx_writes.erase(qpx_writes.begin()); }
              // (files: early_qpx[i], in_file: in_list[i]; both outlive the write, which is joined below)
              qpx_writes.emplace_back(i, std::async(std::launch::async, [&files, &in_file, qpx_write_threads]()
              {
                return writeQPXRunFiles_(files, in_file, qpx_write_threads, /*staged=*/false);
              }));
            }
            else if (early_qpx_state[i] == 0 && built) // (one thread: here, as before)
            {
              try
              {
                const auto written = writeQPXRunFiles_(files, in_file, 1, /*staged=*/false);
                if (!(written.first && written.second)) { input_failed = true; }
              }
              catch (const std::exception& e)
              {
                OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file << " -> " << out_qpx_dir
                                 << " (Arrow/Parquet): " << e.what() << endl;
                input_failed = true;
              }
            }
            else if (early_qpx_state[i] != 0 && !publishQPXRunFiles_(files, in_file, early_qpx_written[i])) // (written during the search)
            {
              input_failed = true;
            }
            if (early_qpx_state[i] == 0 && early_qpx_files)
            {
              // the rows of a run the consumer did not get (the last one), while its own files are written
              qpx_stream_append(i, files, qpx_write_threads);
            }
          }
          catch (const Exception::BaseException& e)
          {
            OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file
                             << " -> " << out_qpx_dir << ": " << e.what() << endl;
            input_failed = true;
          }
          catch (const std::exception& e)
          {
            // Unlike the sibling modes, this one calls into Arrow/Parquet, whose exceptions do
            // not derive from Exception::BaseException. The write helpers check Status rather
            // than throwing, but allocation and internal parquet failures still surface here,
            // and letting one escape would skip the remaining outputs for this input.
            OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file
                             << " -> " << out_qpx_dir << " (Arrow/Parquet): " << e.what() << endl;
            input_failed = true;
          }
        }

        // -- identification output (idXML or idparquet) -- (unless written after the search of the file, see
        // setFileResultConsumer() above)
        if (!out_id_list.empty() && early_idxml[i] == 1)
        {
          (identificationOutputType_(out_id_list[i]) == FileTypes::IDPARQUET ? written_idparquet : written_idxml).push_back(out_id_list[i]);
        }
        else if (!out_id_list.empty() && early_idxml[i] == 3)
        {
          std::rethrow_exception(early_idxml_exception[i]);
        }
        else if (!out_id_list.empty() && early_idxml[i] == 2)
        {
          OPENMS_LOG_ERROR << "Failed to write identification output for " << in_file
                           << " -> " << out_id_list[i] << ": " << early_idxml_error[i] << endl;
          input_failed = true;
        }
        else if (!out_id_list.empty())
        {
          try
          {
            const FileTypes::Type id_type = identificationOutputType_(out_id_list[i]);
            FileHandler().storeIdentifications(out_id_list[i], result.protein_ids, result.peptide_ids, {id_type});
            (id_type == FileTypes::IDPARQUET ? written_idparquet : written_idxml).push_back(out_id_list[i]);
          }
          catch (const Exception::BaseException& e)
          {
            OPENMS_LOG_ERROR << "Failed to write identification output for " << in_file
                             << " -> " << out_id_list[i] << ": " << e.what() << endl;
            input_failed = true;
          }
        }

        // -- QPX directory output with -qpx_extended --
        bool psm_file_written = false; // -qpx_extended: the input's psm file
        if (!out_qpx_dir.empty() && qpx_extended)
        {
          // Wrapped like the sibling modes above: the QPX exporters refuse input they cannot key
          // (a merged run whose PSMs lack 'id_merge_index', ambiguous feature identities), and an
          // escaping exception would abort the whole per-file loop rather than failing this mode.
          try
          {
          // PSM — build table once, write to file, accumulate same table for merge.
          const std::string qpx_psm_file = qpx_runs_dir + "/" + basename + ".psm.parquet";
          // -qpx_extended: the optional columns of the psm view, built on a thread of their own while the view is
          std::future<std::vector<ArrowIOHelpers::ParquetColumn>> extra_columns;
          if (qpx_extended)
          {
            extra_columns = std::async(std::launch::async, [&]()
            {
              return QPXDatasetExport::psmColumns(result.peptide_ids, spectra_of_file.mz.has_spectrum,
                                                  isotopeObservedMinusTheoretical_(result.protein_ids));
            });
          }
          auto qpx_psm_table = QPXFile::exportPSMsToQPXArrow(result.protein_ids, result.peptide_ids, /*export_all_psms=*/false);
          const std::string psm_scan_format = ArrowIOHelpers::qpxScanFormat(spectrumReferences_(result.peptide_ids));
          // -qpx_extended: the views of the input's own QPX dataset (runs/<basename>.psm/mz/pg.parquet), written below
          std::map<std::string, QPXDatasetExport::View> run_views;
          std::shared_ptr<arrow::Table> psm_rows_table; // (its rows in quantms.psm.parquet, once its psm file is written)
          if (qpx_psm_table && qpx_extended)
          {
            // The per-input file gets the prediction columns and is written below with its mz and pg views (it is not
            // kept for the rest of the run); quantms.psm.parquet gets the rows without the predictions, and only of the
            // inputs whose psm file was written.
            auto rows_table = ArrowIOHelpers::withColumns(qpx_psm_table, extra_columns.get());
            auto file_table = rows_table ? ArrowIOHelpers::withColumns(rows_table, predictionColumns_(spectra_of_file.predictions)) : nullptr;
            std::map<std::string, std::string> keys = qpx_prediction_keys;
            if (!psm_scan_format.empty()) { keys["scan_format"] = psm_scan_format; }
            if (!file_table)
            {
              OPENMS_LOG_ERROR << "Failed to add the -qpx_extended columns for " << in_file << endl;
              input_failed = true;
            }
            else
            {
              // written below with its pg view, at the same time (its mz view is written already)
              run_views["psm"] = {{file_table}, qpx_spectra_config, keys};
              psm_rows_table = rows_table;
            }
          }
          else if (!input_failed)
          {
            OPENMS_LOG_WARN << "QPX PSM table build returned null for " << in_file << " — skipping " << qpx_psm_file << endl;
          }

          // Protein groups — independent of PSM result (built above).
          const std::string qpx_pg_file = qpx_runs_dir + "/" + basename + ".pg.parquet";
          std::shared_ptr<arrow::Table> qpx_pg_table = pg_build.get();
          // Row count via the library helper, not arrow::Table::num_rows(): Arrow is confined to
          // libOpenMS' implementation, and on Windows its symbols are dllimport, so calling the
          // member here links on Linux but not on MSVC.
          if (qpx_pg_table && ArrowIOHelpers::tableRowCount(qpx_pg_table) > 0)
          {
            qpx_pg_tables.push_back(qpx_pg_table);
            run_views["pg"] = {{qpx_pg_table}, ParquetWriteConfig{}, {}};
          }
          else if (qpx_pg_table)
          {
            // No protein groups, so no pg file. Rows come only from getIndistinguishableProteins(),
            // and ProSE infers proteins in just two places: single-file finalization, which needs
            // 'FDR:protein' > 0 AND decoys, and the merged path, which needs '-out_merged' with more
            // than one input. Identification-only runs open neither, so an empty table is the normal
            // outcome rather than a failure. Writing it anyway produced a schema-valid file saying
            // "no protein groups", which a consumer cannot tell apart from "inference ran and found
            // none" - so the file is omitted and the reason logged instead.
            OPENMS_LOG_INFO << "No protein groups inferred for " << in_file << " — not writing "
                            << qpx_pg_file << ". Protein inference requires 'FDR:protein' > 0 with "
                            << "decoys, or '-out_merged' with several inputs." << endl;
          }
          else
          {
            OPENMS_LOG_WARN << "QPX PG table build returned null for " << in_file << " — skipping " << qpx_pg_file << endl;
          }

          // (writeDataset() logs the view that failed)
          if (!run_views.empty())
          {
            // (writeDataset() logs the view that failed)
            auto views = std::make_shared<std::map<std::string, QPXDatasetExport::View>>(std::move(run_views));
            InputWrite input_write;
            input_write.input = i;
            input_write.in_file = in_file;
            input_write.mz_file = mz_written ? mz_file : std::string();
            input_write.rows = psm_rows_table;
            input_write.result = std::async(std::launch::async, [views, directory = qpx_runs_dir, basename]() mutable
            {
              std::pair<bool, std::set<std::string>> written;
              written.first = QPXDatasetExport::writeDataset(directory, basename, *views, &written.second);
              views.reset(); // (the tables, once written)
              return written;
            });
            input_writes.push_back(std::move(input_write));
          }
          if (psm_rows_table)
          {
            // (unless its psm file fails, see input_writes)
            qpx_psm_tables.push_back(psm_rows_table);
            try { qpx_psm_scan_formats.push_back(psm_scan_format); } catch (...) { qpx_psm_tables.pop_back(); throw; }
            qpx_psm_rows[i] = ArrowIOHelpers::tableRowCount(psm_rows_table);
            psm_file_written = true;
          }
          }
          catch (const Exception::BaseException& e)
          {
            OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file
                             << " -> " << out_qpx_dir << ": " << e.what() << endl;
            input_failed = true;
          }
          catch (const std::exception& e)
          {
            // Unlike the sibling modes, this one calls into Arrow/Parquet, whose exceptions do
            // not derive from Exception::BaseException. The write helpers check Status rather
            // than throwing, but allocation and internal parquet failures still surface here,
            // and letting one escape would skip the remaining outputs for this input.
            OPENMS_LOG_ERROR << "Failed to write QPX output for " << in_file
                             << " -> " << out_qpx_dir << " (Arrow/Parquet): " << e.what() << endl;
            input_failed = true;
          }
        }
        if (mz_written && !psm_file_written)
        {
          // (its rows are keyed by the spectra of the PSMs)
          OPENMS_LOG_ERROR << "Not keeping the QPX mz view, as the psm view of " << in_file << " was not written -> "
                           << mz_file << endl;
          File::remove(mz_file);
        }

        // -- OpenMS internal directory output --
        if (!out_parquet_dir.empty())
        {
          // PSM (internal PSMSchema) — build once, write, accumulate for merge.
          const std::string oms_psm_file = parquet_runs_dir + "/" + basename + ".psm.parquet";
          auto oms_psm_table = QPXFile::exportToArrow(result.protein_ids, result.peptide_ids, /*export_all_psms=*/false);
          if (oms_psm_table)
          {
            oms_psm_tables.push_back(oms_psm_table);
            if (!ArrowIOHelpers::writeTableToParquet(oms_psm_table, oms_psm_file))
            {
              OPENMS_LOG_ERROR << "Failed to write internal PSM parquet for " << in_file << " -> " << oms_psm_file << endl;
              input_failed = true;
            }
          }
          else
          {
            OPENMS_LOG_WARN << "Internal PSM table build returned null for " << in_file << " — skipping " << oms_psm_file << endl;
          }

          // Proteins
          const std::string oms_prot_file = parquet_runs_dir + "/" + basename + ".proteins.parquet";
          auto prot_table = ProteinIdentificationArrowIO::exportProteinsToArrow(result.protein_ids);
          if (prot_table)
          {
            oms_prot_tables.push_back(prot_table);
            if (!ProteinIdentificationArrowIO::exportProteinsToParquet(result.protein_ids, oms_prot_file))
            {
              OPENMS_LOG_ERROR << "Failed to write proteins parquet for " << in_file << " -> " << oms_prot_file << endl;
              input_failed = true;
            }
          }
          else
          {
            OPENMS_LOG_WARN << "Proteins table build returned null for " << in_file << " — skipping " << oms_prot_file << endl;
          }

          // Protein groups
          const std::string oms_pg_file = parquet_runs_dir + "/" + basename + ".pg.parquet";
          auto pg_table = ProteinIdentificationArrowIO::exportProteinGroupsToArrow(result.protein_ids);
          if (pg_table)
          {
            oms_pg_tables.push_back(pg_table);
            if (!ProteinIdentificationArrowIO::exportProteinGroupsToParquet(result.protein_ids, oms_pg_file))
            {
              OPENMS_LOG_ERROR << "Failed to write protein groups parquet for " << in_file << " -> " << oms_pg_file << endl;
              input_failed = true;
            }
          }
          else
          {
            OPENMS_LOG_WARN << "Protein groups table build returned null for " << in_file << " — skipping " << oms_pg_file << endl;
          }

          // Search params
          const std::string oms_sp_file = parquet_runs_dir + "/" + basename + ".search_params.parquet";
          const auto sp_definitions = ModificationDefinitionIO::encodeByRun(
            result.protein_ids, ModificationDefinitionIO::collect(result.protein_ids, result.peptide_ids));
          auto sp_table = ProteinIdentificationArrowIO::exportSearchParamsToArrow(result.protein_ids, sp_definitions);
          if (sp_table)
          {
            oms_sp_tables.push_back(sp_table);
            if (!ProteinIdentificationArrowIO::exportSearchParamsToParquet(result.protein_ids, oms_sp_file, ParquetWriteConfig{}, sp_definitions))
            {
              OPENMS_LOG_ERROR << "Failed to write search params parquet for " << in_file << " -> " << oms_sp_file << endl;
              input_failed = true;
            }
          }
          else
          {
            OPENMS_LOG_WARN << "Search params table build returned null for " << in_file << " — skipping " << oms_sp_file << endl;
          }
        }

        if (input_failed) { ++failed_count; }
        input_failed_of[i] = input_failed;
      }

      // -- Write merged Parquet files --
      // Always write merged files (even for single input — provides a canonical name). With -qpx_extended the QPX ones
      // are written below: they need the protein inference of the merge and the statistics of the whole run.
      // scan_format only describes the merged psm file if every contributing run agreed on a
      // convention; otherwise it is omitted rather than taken from an arbitrary run.
      std::map<std::string, std::string> qpx_psm_keys;
      if (!out_qpx_dir.empty())
      {
        std::set<std::string> distinct_formats(qpx_psm_scan_formats.begin(), qpx_psm_scan_formats.end());
        if (distinct_formats.size() == 1 && !distinct_formats.begin()->empty())
        {
          qpx_psm_keys["scan_format"] = *distinct_formats.begin();
        }
      }
      // The protein groups of quantms.pg.parquet: of the pooled inference (if it found any), else those of the inputs
      std::vector<std::shared_ptr<arrow::Table>> quantms_pg_tables = qpx_pg_tables;
      if (pooled_evaluation)
      {
        quantms_pg_tables.clear();
        if (pooled_pg_table && ArrowIOHelpers::tableRowCount(pooled_pg_table) > 0) { quantms_pg_tables.push_back(pooled_pg_table); }
      }
      if (!out_qpx_dir.empty() && !qpx_extended)
      {
        // (in parallel; next to the per-input writes still running, the last input's at least)
        ParquetWriteConfig merged_config;
        merged_config.threads = qpx_write_threads;
        // the stream has the rows of every run: every input seen, as many tables appended as the loop collected (a
        // table of the stream missing from the loop's bookkeeping, e.g. by an exception after the append, would give
        // the footer a scan_format of the other runs: then written again from the tables, as without the stream)
        const bool qpx_streamed = early_qpx_files && !qpx_stream_gap && !qpx_stream_error && qpx_stream_next == in_list.size()
                                  && qpx_stream_tables == qpx_psm_tables.size() && (qpx_stream || qpx_psm_tables.empty());
        if (qpx_stream_error) { merged_ok = false; } // (logged there; the file written below does not undo the failure)
        if (qpx_streamed)
        {
          // (none: no file, as the concatenation of no table): its footer completed, the staged file published (the
          // earlier run's files are removed above)
          if (qpx_stream)
          {
            merged_ok = qpx_stream->close(qpx_psm_keys) && merged_ok;
            if (qpx_stream->closed() && !File::rename(qpx_stream_file + ".part", qpx_stream_file, true, false))
            {
              OPENMS_LOG_ERROR << "Failed to write " << qpx_stream_file << " (cannot rename " << qpx_stream_file << ".part)" << endl;
              merged_ok = false;
              if (!File::remove(qpx_stream_file + ".part"))
              {
                OPENMS_LOG_ERROR << "Cannot remove the staged file " << qpx_stream_file << ".part" << endl;
              }
            }
          }
        }
        else
        {
          if (qpx_stream) { qpx_stream->abandon(); } // (a run is missing from it: see qpx_stream_gap)
          // Concatenation inherits the first input's schema metadata, i.e. that per-run file's
          // uuid/creation_date. Stamp a fresh identity so the merged file is its own QPX file.
          auto psm_meta = ArrowIOHelpers::qpxFileMetadata("psm_file", ParquetWriteConfig{}, qpx_psm_keys);
          merged_ok = psm_meta && merged_ok;
          if (psm_meta)
          {
            merged_config.validated = in_list.size() == 1 && qpx_psm_tables.size() == 1 && early_qpx[0].psm_validated; // (the same table)
            merged_ok = ArrowIOHelpers::concatenateAndWriteToParquet(
              qpx_psm_tables, qpx_stream_file, merged_config, psm_meta) && merged_ok;
            merged_config.validated = false;
          }
        }
        auto pg_meta = ArrowIOHelpers::qpxFileMetadata("pg_file");
        merged_ok = pg_meta && merged_ok;
        // Same rule as the per-file pg above: with no group anywhere there is nothing to merge, and
        // an empty merged table would be indistinguishable from an inference that found nothing.
        if (pg_meta && !quantms_pg_tables.empty())
        {
          merged_ok = ArrowIOHelpers::concatenateAndWriteToParquet(
            quantms_pg_tables, out_qpx_dir + "/" + QPX_AGGREGATE_STEM + ".pg.parquet", merged_config, pg_meta) && merged_ok;
        }
      }
      // the per-input QPX writes (without -qpx_extended) still pending
      for (auto& write : qpx_writes) { finish_qpx_write(write); }
      qpx_writes.clear();

      if (!out_parquet_dir.empty())
      {
        merged_ok = ArrowIOHelpers::concatenateAndWriteToParquet(oms_psm_tables,  out_parquet_dir + "/" + PARQUET_AGGREGATE_STEM + ".psm.parquet") && merged_ok;
        merged_ok = ArrowIOHelpers::concatenateAndWriteToParquet(oms_prot_tables, out_parquet_dir + "/" + PARQUET_AGGREGATE_STEM + ".proteins.parquet") && merged_ok;
        merged_ok = ArrowIOHelpers::concatenateAndWriteToParquet(oms_pg_tables,   out_parquet_dir + "/" + PARQUET_AGGREGATE_STEM + ".pg.parquet") && merged_ok;
        merged_ok = ArrowIOHelpers::concatenateAndWriteToParquet(oms_sp_tables,   out_parquet_dir + "/" + PARQUET_AGGREGATE_STEM + ".search_params.parquet") && merged_ok;
      }


      // -- -qpx_extended: the QPX dataset of the whole run, quantms.psm/pg/run/sample/provenance.parquet --
      auto write_aggregate = [&]() -> bool
      {
        mfres.shared.seconds_total = sw_total.getClockTime(); // (for the provenance view; the report's below)
        std::string mod_delta_masses, mod_ptms;
        if (!out_mod_analysis_dir.empty() && open_search_mode)
        {
          const std::string stem = in_list.size() > 1 ? AGGREGATE_STEM : File::stemName(in_list[0]);
          mod_delta_masses = stem + "_ModificationAnalysis_DeltaMassStats.tsv";
          mod_ptms = stem + "_ModificationAnalysis_PTMStats.tsv";
        }
        // (the footer keys of the spectrum columns go to the per-input files, which have the columns)
        if (qpx_psm_tables.empty())
        {
          // no input has rows: quantms.psm.parquet is written anyway, without rows
          auto empty = QPXFile::exportPSMsToQPXArrow({}, {}, /*export_all_psms=*/false);
          if (empty) { empty = ArrowIOHelpers::withColumns(empty, QPXDatasetExport::psmColumns({}, {}, true)); }
          if (empty) { qpx_psm_tables.push_back(empty); }
        }
        // the run, sample and provenance views: the inputs and the steps of the run
        auto run_view = QPXDatasetExport::runView(runs_(mfres.shared, in_list));
        if (run_view) { run_view = ArrowIOHelpers::withColumns(run_view, runExtraColumns_(mfres, in_list, qpx_psm_rows, rescore, test_mode_)); }
        std::vector<QPXDatasetExport::Sample> samples(in_list.size());
        for (Size i = 0; i < in_list.size(); ++i) { samples[i].accession = File::stemName(in_list[i]); }
        const std::map<std::string, QPXDatasetExport::View> views = {
          {"psm", {qpx_psm_tables, qpx_extended_config, qpx_psm_keys}},
          {"pg", {quantms_pg_tables, ParquetWriteConfig{}, {}}},
          {"run", {{run_view}, ParquetWriteConfig{}, {}}},
          {"sample", {{QPXDatasetExport::sampleView(samples)}, ParquetWriteConfig{}, {}}},
          {"provenance", {{QPXDatasetExport::provenanceView(provenanceSteps_(mfres, search_params, rescore, protein_fdr_applied,
                                                                              pooled_evaluation, mod_delta_masses, mod_ptms))},
                          ParquetWriteConfig{}, {}}}};
        return QPXDatasetExport::writeDataset(out_qpx_dir, QPX_AGGREGATE_STEM, views);
      };
      // The writes of the inputs' files, once done: an input whose psm file failed fails, its mz view is not kept and its
      // rows are taken out of quantms.psm.parquet (which is then written again)
      auto finish_input_writes = [&]() -> bool
      {
        bool rows_removed = false;
        for (InputWrite& input_write : input_writes)
        {
          std::pair<bool, std::set<std::string>> written;
          try
          {
            written = input_write.result.get();
          }
          catch (const std::exception& e)
          {
            OPENMS_LOG_ERROR << "Failed to write QPX output for " << input_write.in_file << " -> " << out_qpx_dir
                             << " (Arrow/Parquet): " << e.what() << endl;
            written = {false, {"psm"}};
          }
          if (!written.first)
          {
            OPENMS_LOG_ERROR << "Failed to write the QPX files of " << input_write.in_file << " -> " << qpx_runs_dir << endl;
            if (!input_failed_of[input_write.input]) { input_failed_of[input_write.input] = true; ++failed_count; }
          }
          if (written.second.count("psm") == 0 || !input_write.rows) { continue; }
          const auto rows = std::find(qpx_psm_tables.begin(), qpx_psm_tables.end(), input_write.rows);
          if (rows != qpx_psm_tables.end())
          {
            qpx_psm_scan_formats.erase(qpx_psm_scan_formats.begin() + (rows - qpx_psm_tables.begin()));
            qpx_psm_tables.erase(rows);
          }
          qpx_psm_rows[input_write.input] = 0;
          if (!input_write.mz_file.empty())
          {
            // (its rows are keyed by the spectra of the PSMs)
            OPENMS_LOG_ERROR << "Not keeping the QPX mz view, as the psm view of " << input_write.in_file
                             << " could not be written -> " << input_write.mz_file << endl;
            File::remove(input_write.mz_file);
          }
          rows_removed = true;
        }
        input_writes.clear();
        return rows_removed;
      };
      if (qpx_extended)
      {
        // (written while the inputs' files are still written)
        const bool aggregate_written = write_aggregate();
        if (finish_input_writes())
        {
          qpx_psm_keys.clear();
          std::set<std::string> distinct_formats(qpx_psm_scan_formats.begin(), qpx_psm_scan_formats.end());
          if (distinct_formats.size() == 1 && !distinct_formats.begin()->empty()) { qpx_psm_keys["scan_format"] = *distinct_formats.begin(); }
          merged_ok = write_aggregate() && merged_ok;
        }
        else
        {
          merged_ok = aggregate_written && merged_ok;
        }
      }

      // =====================================================================
      // End-of-search report (command line + optional YAML).
      // =====================================================================
      {
        sw_total.stop();
        mfres.shared.seconds_total = sw_total.getClockTime();
        mfres.shared.seconds_output = mfres.shared.seconds_total - seconds_searching;
        mfres.shared.seconds_qpx_extended = sw_qpx_extended.getClockTime();
        const std::string summary_out = getStringOption_("summary_out");
        const bool no_summary = getFlag_("no_summary");
        const ProSEAlgorithm::SharedSearchStats& sh = mfres.shared;

        // -- Build the output manifest: every file actually written. --
        std::vector<std::pair<std::string, std::vector<std::string>>> manifest;
        auto add_manifest = [&manifest](const std::string& label, const std::vector<std::string>& paths) {
          std::vector<std::string> nonempty;
          for (const auto& p : paths) { if (!p.empty()) { nonempty.push_back(p); } }
          if (!nonempty.empty()) { manifest.emplace_back(label, std::move(nonempty)); }
        };
        add_manifest("idXML", written_idxml);
        add_manifest("idparquet", written_idparquet);
        add_manifest("pin", written_pin);
        if (!out_merged.empty() && in_list.size() > 1 && pooled_error == EXECUTION_OK)
        {
          add_manifest(identificationOutputType_(out_merged) == FileTypes::IDPARQUET ? "merged idparquet" : "merged idXML", {out_merged});
        }
        if (!out_qpx_dir.empty()) { add_manifest("QPX parquet", {out_qpx_dir}); }
        if (!out_parquet_dir.empty()) { add_manifest("OpenMS parquet", {out_parquet_dir}); }
        if (!out_mod_analysis_dir.empty() && open_search_mode) { add_manifest("mod-analysis tables", {out_mod_analysis_dir}); }

        // -- Command-line report. --
        if (!no_summary)
        {
          std::ostringstream r;
          r << "\n[ProSE] ===================== Search Report =====================\n";

          if (in_list.size() == 1)
          {
            // Single file: full block.
            const auto& pf = mfres.per_file[0];
            if (pf.exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK)
            {
              r << "[ProSE] " << pf.stats.input_file << ": FAILED (exit code "
                << static_cast<int>(pf.exit_code) << ")\n";
            }
            else
            {
              ProSEAlgorithm::renderRunSummary(pf.stats, sh, pf.modification_analysis, pf.is_open_search, r);
            }
          }
          else
          {
            // Multi-file: shared config/db/index once, then a per-file table + totals.
            r << "[ProSE] Database     : " << (sh.database_file.empty() ? std::string("(in-memory)") : sh.database_file)
              << "  (" << sh.db_target_proteins << " target";
            if (sh.db_decoy_proteins > 0) { r << " + " << sh.db_decoy_proteins << " decoy"; }
            r << " proteins, decoys: " << (sh.decoy_mode.empty() ? std::string("n/a") : sh.decoy_mode) << ")\n";
            r << "[ProSE] Config       : " << sh.enzyme << ", " << sh.missed_cleavages << " MC | prec [-"
              << sh.precursor_tol_lower << ", +" << sh.precursor_tol_upper << "] " << sh.precursor_tol_unit
              << " | frag " << sh.fragment_tol << " " << sh.fragment_tol_unit
              << " | z " << sh.min_charge << "-" << sh.max_charge
              << " | mode: " << (sh.open_search ? "open" : "closed")
              << (sh.chunked ? " | chunked" : "") << "\n";
            r << "[ProSE] Fragment idx : " << sh.indexed_peptides << " peptides / " << sh.indexed_fragments
              << " fragments (build " << std::fixed << std::setprecision(1) << sh.seconds_index_build << " s)\n";
            r << "[ProSE] -------------------------------------------------------------\n";
            r << "[ProSE] " << std::left << std::setw(24) << "File" << std::right
              << std::setw(8) << "MS2" << std::setw(9) << "Matched" << std::setw(8) << "ID%"
              << std::setw(9) << "Peptide" << std::setw(8) << "Prot" << std::setw(8) << "Decoy" << "\n";

            Size tot_ms2 = 0, tot_matched = 0, tot_decoy = 0;
            for (const auto& pf : mfres.per_file)
            {
              std::string name = pf.stats.input_file;
              if (name.size() > 23) { name = "..." + name.substr(name.size() - 20); }
              if (pf.exit_code != ProSEAlgorithm::ExitCodes::EXECUTION_OK)
              {
                r << "[ProSE] " << std::left << std::setw(24) << name << std::right
                  << std::setw(8) << "FAILED" << "\n";
                continue;
              }
              const auto& st = pf.stats;
              const double idr = st.ms2_spectra > 0 ? (100.0 * st.matched_spectra / st.ms2_spectra) : 0.0;
              r << "[ProSE] " << std::left << std::setw(24) << name << std::right
                << std::setw(8) << st.ms2_spectra << std::setw(9) << st.matched_spectra
                << std::setw(7) << std::fixed << std::setprecision(1) << idr << "%"
                << std::setw(9) << st.unique_peptides << std::setw(8) << st.unique_proteins
                << std::setw(8) << st.decoy_psms << "\n";
              tot_ms2 += st.ms2_spectra; tot_matched += st.matched_spectra;
              tot_decoy += st.decoy_psms;
            }
            const double tot_idr = tot_ms2 > 0 ? (100.0 * tot_matched / tot_ms2) : 0.0;
            r << "[ProSE] " << std::left << std::setw(24) << "TOTAL" << std::right
              << std::setw(8) << tot_ms2 << std::setw(9) << tot_matched
              << std::setw(7) << std::fixed << std::setprecision(1) << tot_idr << "%"
              << std::setw(9) << "-" << std::setw(8) << "-" << std::setw(8) << tot_decoy << "\n";
            if (sh.decoy_mode == "none (target-only)")
            {
              r << "[ProSE] FDR          : n/a (target-only database)\n";
            }
            // Aggregate modification discovery (pooled PSMs) for open search.
            if (sh.open_search)
            {
              ProSEAlgorithm::renderModificationSummary(mfres.aggregate.modification_analysis, r);
            }
            r << "[ProSE] Total time   : " << ProSEAlgorithm::renderTotalTime(sh) << "\n";
          }

          // -- Percolator rescoring status. --
          if (rescore)
          {
            Size n_ok = 0;
            for (const auto& pf : mfres.per_file) { if (pf.exit_code == ProSEAlgorithm::ExitCodes::EXECUTION_OK && pf.percolator.applied) { ++n_ok; } }
            r << "[ProSE] Percolator   : rescored " << n_ok << " / " << in_list.size() << " file(s)\n";
          }

          // -- Output manifest. --
          r << "[ProSE] ------------------------- Outputs ----------------------------\n";
          if (manifest.empty())
          {
            r << "[ProSE]   (no output files written)\n";
          }
          else
          {
            for (const auto& [label, paths] : manifest)
            {
              r << "[ProSE]   " << std::left << std::setw(16) << label << std::right << "-> ";
              for (size_t i = 0; i < paths.size(); ++i) { r << (i ? ", " : "") << paths[i]; }
              r << "\n";
            }
          }
          if (failed_count > 0)
          {
            r << "[ProSE] WARNING: " << failed_count << " of " << in_list.size() << " file(s) failed.\n";
          }
          r << "[ProSE] ==============================================================\n";
          OPENMS_LOG_INFO << r.str() << endl;
        }

        // -- Optional machine-readable YAML. Serialization lives in the OpenMS library
        //    (ProSEAlgorithm::renderRunSummaryYaml, hand-rolled, no YAML dependency); the
        //    tool just writes the returned string. --
        if (!summary_out.empty())
        {
          try
          {
            std::ofstream ofs(to_path(summary_out));
            ofs << ProSEAlgorithm::renderRunSummaryYaml(mfres, manifest, failed_count, in_list.size()) << std::endl;
            if (!ofs.good())
            {
              OPENMS_LOG_ERROR << "[ProSE] Failed to write summary YAML -> " << summary_out
                               << " (stream error)." << endl;
              return CANNOT_WRITE_OUTPUT_FILE;
            }
            OPENMS_LOG_INFO << "[ProSE] Wrote summary YAML -> " << summary_out << endl;
          }
          catch (const std::exception& e)
          {
            OPENMS_LOG_ERROR << "[ProSE] Failed to write summary YAML -> " << summary_out << ": " << e.what() << endl;
            return CANNOT_WRITE_OUTPUT_FILE;
          }
        }
      }

      // All outputs are written: free the identifications with the threads, not one by one when mfres goes out of scope
      for (auto& result : mfres.per_file) { ProSEAlgorithm::releaseInParallel(result); }
      ProSEAlgorithm::releaseInParallel(mfres.aggregate);

      if (failed_count > 0)
      {
        OPENMS_LOG_ERROR << "ProSE finished with " << failed_count
                         << " file(s) failing out of " << in_list.size() << "." << endl;
        return INTERNAL_ERROR;
      }
      if (!merged_ok)
      {
        OPENMS_LOG_ERROR << "ProSE failed to write one or more merged Parquet files." << endl;
        return INTERNAL_ERROR;
      }
      if (pooled_error != EXECUTION_OK)
      {
        OPENMS_LOG_ERROR << "ProSE failed in the pooled evaluation of its inputs"
                         << (out_merged.empty() ? std::string() : " (-out_merged " + out_merged + ")") << "." << endl;
        return pooled_error;
      }
      return EXECUTION_OK;
    }
};

int main(int argc, const char** argv)
{
#ifdef PROSE_GLIBC_MALLOC
  configureMalloc();
#endif
  ProSE tool;
  const int exit_code = tool.main(argc, argv);
#ifdef PROSE_HAND_OVER_MEMORY
  handOverMemoryAtExit();
#endif
  return exit_code;
}

///@endcond
