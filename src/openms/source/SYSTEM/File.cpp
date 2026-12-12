// Copyright (c) 2002-present, OpenMS Inc. -- EKU Tuebingen, ETH Zurich, and FU Berlin
// SPDX-License-Identifier: BSD-3-Clause
//
// --------------------------------------------------------------------------
// $Maintainer: Chris Bielow $
// $Authors: Andreas Bertsch, Chris Bielow, Marc Sturm $
// --------------------------------------------------------------------------

// This file holds the basic filesystem and shared-data operations of File.
// The OpenMS.ini settings and path policy live in SystemSettings, and
// temporary directories and files in TempFiles (both in OpenMS/SYSTEM/),
// which keeps Param and ParamXMLFile out of this translation unit.

#include <OpenMS/SYSTEM/File.h>
#include <OpenMS/SYSTEM/PathUtils.h>
#include <OpenMS/openms_data_path.h>

#include <OpenMS/CONCEPT/LogStream.h>
#include <OpenMS/CONCEPT/Exception.h>

#include <OpenMS/DATASTRUCTURES/DateTime.h>
#include <OpenMS/DATASTRUCTURES/ListUtils.h>

#include <OpenMS/FORMAT/FileNameUtils.h>
#include <algorithm>
#include <atomic>
#include <cctype>
#include <cerrno>
#include <filesystem>
#include <fstream>
#include <set>
#include <vector>

#include <sys/stat.h>  // for stat()/_wstat64() in getModificationTime()
#include <sys/types.h>

#ifdef OPENMS_WINDOWSPLATFORM
#include <Windows.h> // for GetCurrentProcessId() && GetModuleFileNameW() && GetComputerNameW()
#include <Shlwapi.h> // for PathMatchSpecW
#include <io.h>      // for _waccess_s(), _wsopen_s() and _close()
#include <share.h>   // for _SH_DENYNO
#pragma comment(lib, "Shlwapi.lib")
#else
#include <fnmatch.h>
#include <unistd.h> // for gethostname() and close()
#include <cstdlib>  // for getenv
#endif

#include <fcntl.h>    // for O_CREAT/O_EXCL (spelled _O_CREAT/_O_EXCL on Windows) and open()
#include <sys/stat.h> // for the permission bits handed to the exclusive create

#ifdef OPENMS_HAS_UNISTD_H
#include <unistd.h> // for readLink() and getpid()
#endif

#ifdef __APPLE__
#include <mach-o/dyld.h>
#endif

namespace fs = std::filesystem;

using namespace std;

namespace OpenMS{
  std::string File::getExecutablePath()
  {
    // see http://stackoverflow.com/questions/1023306/finding-current-executables-path-without-proc-self-exe/1024937#1024937 for more OS' (if needed)
    // Use immediately evaluated lambda to protect static variable from concurrent access.
    static const std::string spath = [&]() -> std::string {
        std::string rpath;

#ifdef OPENMS_WINDOWSPLATFORM
        // wide API + UTF-8 conversion: GetModuleFileNameA would return the ANSI code page
        wchar_t wpath[1024]; // maximum path length
        const DWORD wlen = GetModuleFileNameW(NULL, wpath, sizeof(wpath) / sizeof(wpath[0]));
        const std::string utf8_path = wlen ? from_path(fs::path(std::wstring(wpath, wlen))) : std::string();
        const char* path = utf8_path.c_str();
        if (wlen)
#elif  defined(__APPLE__)
        char path[1024]; // maximum path length
        uint size = sizeof(path);
        if (_NSGetExecutablePath(path, &size) == 0)
#else // LINUX
        char path[1024]; // maximum path length
        // note: implementation as suggested by readlink man page
        ssize_t len = ::readlink("/proc/self/exe", path, sizeof(path)-1);
        if (len != -1) //add 0 terminator at end
        {
          path[len] = '\0';
        }

        if (len != -1)
#endif
        {
          rpath = File::path(std::string(path));
          if (File::exists(rpath)) // check if directory exists
          {
            // ensure path ends with a "/", such that we can just write path + "ToolX", and to not worry about if its empty or a path.
            StringUtils::ensureLastChar(rpath, '/');
          }
          else
          {
            std::cerr << "Path '" << rpath << "' extracted from Executable Path '" << path << "' does not exist! Returning empty string!\n";
            rpath = "";
          }
        } else {
          std::cerr << "Cannot get Executable Path! Not using a path prefix!\n";
        }

        return rpath;
    }();
    return spath;
  }

  bool File::exists(const std::string& file)
  {
    std::error_code ec;
    return fs::exists(to_path(file), ec); // false (not an exception) on any error, e.g. an unsearchable parent dir
  }

  bool File::empty(const std::string& file)
  {
    std::error_code ec;
    auto p = to_path(file);
    if (!fs::exists(p, ec)) return true;
    auto sz = fs::file_size(p, ec);
    if (ec) return true; // e.g. if it is a directory
    return sz == 0;
  }

  bool File::executable(const std::string& file)
  {
    auto p = to_path(file);
    std::error_code ec;
    auto st = fs::status(p, ec);
    if (ec || !fs::exists(st)) return false;
#ifdef OPENMS_WINDOWSPLATFORM
    // On Windows, all files are considered executable
    return true;
#else
    auto perms = st.permissions();
    return (perms & (fs::perms::owner_exec | fs::perms::group_exec | fs::perms::others_exec)) != fs::perms::none;
#endif
  }

  Int64 File::getModificationTime(const std::string& file)
  {
    if (!File::exists(file)) return -1;

    // stat() rather than std::filesystem::last_write_time(): file_time_type's epoch is
    // implementation-defined (2174 on libstdc++, 1601 on MSVC), and std::chrono::clock_cast -- the
    // standard way to anchor it to the Unix epoch -- is not available across the toolchains this
    // builds on: absent from Apple's libc++, and libstdc++ still reports __cpp_lib_chrono == 201611
    // as of GCC 13, below the 201907L that clock_cast requires. st_mtime is seconds since the Unix
    // epoch on POSIX and on MSVC alike, so it needs neither a conversion nor a per-platform offset.
    // to_path() first, so a UTF-8 path still resolves on Windows.
    const auto p = to_path(file);
#ifdef OPENMS_WINDOWSPLATFORM
    struct _stat64 st;
    if (_wstat64(p.c_str(), &st) != 0) return -1;
#else
    struct stat st;
    if (::stat(p.c_str(), &st) != 0) return -1;
#endif
    return static_cast<Int64>(st.st_mtime);
  }

  UInt64 File::fileSize(const std::string& file)
  {
    if (!File::exists(file)) return -1;

    std::error_code ec;
    auto sz = fs::file_size(to_path(file), ec);
    if (ec) return -1;
    return sz;
  }

  bool File::rename(const std::string& from, const std::string& to, bool overwrite_existing, bool verbose)
  {
    // check for equality
    std::error_code ec;
    auto canon_from = fs::canonical(to_path(from), ec);
    if (!ec)
    {
      auto canon_to = fs::canonical(to_path(to), ec);
      if (!ec && canon_from == canon_to)
      { // same file; no need to do anything
        return true;
      }
    }

    // existing file? std::filesystem::rename overwrites on POSIX but not always on Windows.
    // To be consistent, handle overwrite explicitly:
    if (overwrite_existing && exists(to) && !remove(to))
    {
      if (verbose)
      {
        OPENMS_LOG_ERROR << "Error: Could not overwrite existing file '" << to << "'\n";
      }
      return false;
    }
    // move the file to the actual destination:
    std::error_code rename_ec;
    fs::rename(to_path(from), to_path(to), rename_ec);

    // Cross-device rename fails with EXDEV on POSIX. Qt's QFile::rename silently
    // copied and removed in that case; preserve that so TOPP tools can move files
    // out of a tmp dir into a bind-mounted output (common in containers).
    if (rename_ec == std::errc::cross_device_link)
    {
      std::error_code copy_ec;
      fs::copy_file(to_path(from), to_path(to),
                    fs::copy_options::overwrite_existing, copy_ec);
      if (!copy_ec)
      {
        std::error_code remove_ec;
        fs::remove(to_path(from), remove_ec); // best-effort source cleanup
        rename_ec.clear();
      }
      else
      {
        rename_ec = copy_ec;
      }
    }

    if (rename_ec)
    {
      if (verbose)
      {
        OPENMS_LOG_ERROR << "Error: Could not move '" << from << "' to '" << to << "'\n";
      }
      return false;
    }
    return true;
  }

  bool File::copyDirRecursively(const std::string& from_dir, const std::string& to_dir, File::CopyOptions option)
  {
    auto source_path = to_path(from_dir);
    auto target_path = to_path(to_dir);

    std::error_code ec;
    auto canonical_source = fs::canonical(source_path, ec);
    // if source doesn't exist, canonical will fail
    if (ec)
    {
      OPENMS_LOG_ERROR << "Error: Source directory '" << from_dir << "' does not exist.\n";
      return false;
    }

    // If target exists, check canonical to avoid copy onto self
    if (fs::exists(target_path, ec))
    {
      auto canonical_target = fs::canonical(target_path, ec);
      if (!ec && canonical_source == canonical_target)
      {
        OPENMS_LOG_ERROR << "Error: Could not copy '" << from_dir << "' to '" << to_dir << "'. Same path given.\n";
        return false;
      }
    }

    // make directory if not present
    fs::create_directories(target_path, ec);

    // copy folder recursively
    for (const auto& entry : fs::directory_iterator(source_path))
    {
      auto target_file = target_path / entry.path().filename();

      if (entry.is_directory())
      {
        if (!copyDirRecursively(from_path_generic(entry.path()), from_path_generic(target_file), option))
        {
          return false;
        }
      }
      else
      {
        if (fs::exists(target_file))
        {
          switch (option)
          {
            case CopyOptions::CANCEL:
              return false;
            case CopyOptions::SKIP:
              OPENMS_LOG_WARN << "The file " << from_path(entry.path().filename()) << " was skipped.\n";
              continue;
            case CopyOptions::OVERWRITE:
              fs::remove(target_file, ec);
              break;
          }
        }
        std::error_code copy_ec;
        fs::copy_file(entry.path(), target_file, copy_ec);
        if (copy_ec)
        {
          return false;
        }
      }
    }
    return true;
  }

  bool File::copy(const std::string& from, const std::string& to)
  {
    std::error_code ec;
    return fs::copy_file(to_path(from), to_path(to), ec);
  }

  bool File::remove(const std::string& file)
  {
    std::error_code ec;
    if (!fs::exists(to_path(file), ec))
    {
      return !ec; // absent file succeeds; a failed existence check (e.g. an
                  // unsearchable parent dir) does not
    }
    std::error_code ec;
    return fs::remove(to_path(file), ec); // false on error (ec set) or if the file vanished meanwhile
  }

  bool File::removeDir(const std::string& dir_name)
  {
    std::error_code ec;
    fs::remove_all(to_path(dir_name), ec); // recursive, matching original Qt behavior
    if (ec)
    {
      std::cerr << "Could not remove directory " << dir_name << ": " << ec.message() << std::endl;
      return false;
    }
    return true;
  }

  bool File::makeDir(const std::string& dir_name)
  {
    std::error_code ec;
    fs::create_directories(to_path(dir_name), ec);
    // create_directories returns false if the directory already existed, but that is not an error for us
    return !ec;
  }

  bool File::removeDirRecursively(const std::string& dir_name)
  {
    std::error_code ec;
    fs::remove_all(to_path(dir_name), ec);
    if (ec)
    {
      std::cerr << "Could not remove directory " << dir_name << ": " << ec.message() << std::endl;
      return false;
    }
    return true;
  }

  std::string File::absolutePath(const std::string& file)
  {
    if (file.empty()) return from_path_generic(fs::current_path());
#ifdef OPENMS_WINDOWSPLATFORM
    // On Windows, paths starting with '/' are treated as absolute by Qt
    // but fs::absolute() prepends the current drive letter. Preserve Qt behavior.
    if (file[0] == '/') return file;
#endif
    return from_path_generic(fs::absolute(to_path(file)));
  }

  std::string File::toFileURI(const std::string& file)
  {
    std::string path = absolutePath(file);
#ifdef OPENMS_WINDOWSPLATFORM
    std::replace(path.begin(), path.end(), '\\', '/');
    // A UNC path has an authority (server name), so keep only two slashes after
    // the scheme instead of treating it like a local path.
    if (StringUtils::hasPrefix(path, "//") && path.size() > 2 && path[2] != '/')
    {
      return "file:" + path;
    }
#endif
    return StringUtils::hasPrefix(path, "/") ? "file://" + path : "file:///" + path;
  }

  std::string File::localPath(const std::string& file)
  {
    if (!StringUtils::hasPrefix(file, "file://")) return file; // not a file:// URI, leave untouched

    std::string path = StringUtils::substr(file, 7); // strip the "file://" scheme
    // Windows drive paths are encoded with one extra slash before the drive letter
    // (toFileURI() builds them as "file:///" + "C:/..."), so undo that here.
    if (path.size() >= 3 && path[0] == '/' && std::isalpha(static_cast<unsigned char>(path[1])) && path[2] == ':')
    {
      path = StringUtils::substr(path, 1);
    }
    else if (!path.empty() && path[0] != '/')
    {
      // No leading slash left: the authority stripped off with "file://" was a
      // UNC server name (toFileURI() encodes "\\server\share\..." as exactly
      // two slashes before it), not a scheme separator. Put the UNC form back
      // so this isn't mistaken for a path relative to the current directory.
      path = "//" + path;
    }
    return path;
  }

  bool File::isRemoteAuthorityPath(const std::string& path)
  {
    // Only a UNC form (as produced above) starts with exactly two slashes;
    // a local absolute path has either one (POSIX) or none (a Windows drive
    // path, which localPath() returns as "C:/...").
    if (path.size() < 2)
      return false;
#ifdef OPENMS_WINDOWSPLATFORM
    // A path taken unchanged from mzML metadata (rather than through
    // localPath()) can still carry its original "\\server\share" form, so
    // recognize either separator here; POSIX has no such form to worry about.
    auto is_sep = [](char c) { return c == '/' || c == '\\'; };
    return is_sep(path[0]) && is_sep(path[1]);
#else
    return path[0] == '/' && path[1] == '/';
#endif
  }

  std::string File::basename(const std::string& file)
  {
    return PathUtils::basename(file);
  }

  std::string File::stemName(const std::string& file)
  {
    return FileNameUtils::stripExtension(basename(file));
  }

  std::string File::extension(const std::string& file)
  {
    std::string base = basename(file);
    std::string stem = FileNameUtils::stripExtension(base);
    if (stem.size() >= base.size())
    {
      return ""; // no extension (stripExtension returned the same or longer string)
    }
    return StringUtils::substr(base, stem.size()); // everything after the stem, including leading '.'
  }

  StringList File::listDirectories(const std::string& dir)
  {
    StringList result;
    auto dir_path = to_path(dir);
    std::error_code ec;
    if (!fs::is_directory(dir_path, ec)) return result;

    for (fs::directory_iterator it(dir_path, ec), end; !ec && it != end; it.increment(ec))
    {
      if (it->is_directory(ec))
      {
        result.push_back(from_path_generic(fs::absolute(it->path(), ec)));
      }
    }
    if (ec) return {};
    std::sort(result.begin(), result.end());
    return result;
  }

  std::string File::path(const std::string& file)
  {
    size_t pos = file.find_last_of("\\/");
    // do NOT return an empty string, because this leads to issues when in generic code you do:
    // std::string new_path = path("a.txt") + '/' + basename("a.txt");
    // , as this would lead to "/a.txt", i.e. create a wrong absolute path from a relative name
    std::string no_path = ".";
    return pos == string::npos ? no_path : StringUtils::substr(file, 0, pos);
  }

  namespace
  {
    /**
      @brief Ask the OS whether @p file can be accessed with @p mode, creating nothing.

      Returns 0 on success, otherwise an errno-style code -- in particular ENOENT when the
      path is not there at all. Callers must branch on that return value rather than calling
      exists() first: two separate queries can disagree, because another process is free to
      create or delete the path in between, and the caller would then act on an answer that
      was never true at any single point in time.
    */
    int fileAccess_(const std::string& file, int mode)
    {
      errno = 0;
#ifdef OPENMS_WINDOWSPLATFORM
      if (_waccess_s(to_path(file).c_str(), mode) == 0) return 0;
#else
      if (access(file.c_str(), mode) == 0) return 0;
#endif
      return errno != 0 ? errno : EACCES;
    }

    /**
      @brief Create @p file, failing with EEXIST if it is already there.

      Returns 0 if *this* call created the file, otherwise an errno-style code.
      The exclusivity is the point: only the call that actually created a file may delete it
      again. A plain truncating open would clobber -- and then unlink -- whatever another
      process had put at that path in the meantime.
    */
    int createExclusive_(const std::string& file)
    {
      errno = 0;
#ifdef OPENMS_WINDOWSPLATFORM
      int fd = -1;
      const int err = _wsopen_s(&fd, to_path(file).c_str(), _O_CREAT | _O_EXCL | _O_WRONLY, _SH_DENYNO, _S_IREAD | _S_IWRITE);
      if (err != 0) return errno != 0 ? errno : err;
      _close(fd);
#else
      const int fd = ::open(file.c_str(), O_CREAT | O_EXCL | O_WRONLY, 0666);
      if (fd < 0) return errno != 0 ? errno : EACCES;
      ::close(fd);
#endif
      return 0;
    }

    /**
      @brief The compiled-in install path @p path, with its length taken at run time.

      Relocatable packages (conda) rewrite the install prefix inside such strings in the
      binary when they are installed, and pad the shorter result with NUL bytes. A
      std::string made directly from the literal gets the literal's original length, which
      the compiler folds into the code, so it would keep the padding NULs, and every file
      name built from it would name the directory instead. Reading the pointer through a
      volatile variable makes the length a run-time strlen().
    */
    std::string installPath_(const char* path)
    {
      const char* volatile p = path;
      return std::string(p);
    }
  } // namespace

  bool File::readable(const std::string& file)
  {
    // A single query -- see fileAccess_() for why this must not be preceded by an exists() check.
#ifdef OPENMS_WINDOWSPLATFORM
    return fileAccess_(file, 4) == 0; // 4 = read permission
#else
    return fileAccess_(file, R_OK) == 0;
#endif
  }

  bool File::writable(const std::string& file)
  {
    if (file.empty()) return false;

#ifdef OPENMS_WINDOWSPLATFORM
    const int write_mode = 2; // 2 = write permission
#else
    const int write_mode = W_OK;
#endif

    // A single query -- see fileAccess_() for why this must not be preceded by an exists() check.
    const int err = fileAccess_(file, write_mode);
    if (err == 0) return true;       // it is there and we may write it
    if (err != ENOENT) return false; // it is there and we may not

    // The path does not exist, so whether we could create it comes down to whether its
    // directory accepts new files. Ask that with a probe file of our own instead of creating
    // and deleting @p file itself: probing under the caller's name is what used to make this
    // query destructive. Two callers probing the same new path would delete each other's
    // file and report it unwritable, and a probe could unlink output that a concurrent writer
    // had just produced under that name.
    const std::string dir = File::path(file);
    for (int attempt = 0; attempt < 3; ++attempt)
    {
      // Keep the probe name short. It stands in for the caller's own basename, so every extra
      // character it carries is a character of path budget the caller loses -- and on Windows
      // that budget is MAX_PATH, small enough that a needlessly long probe can overflow it for
      // a directory the caller's own (shorter) name would have fit into. getUniqueName(false)
      // drops the hostname, roughly halving the name; pid and its atomic counter still make a
      // collision take a second machine picking the same pid in the same second on a shared
      // filesystem, and the retry covers even that.
      const std::string probe = dir + "/." + File::getUniqueName(false) + ".omswt";
      const int create_err = createExclusive_(probe);
      if (create_err == 0)
      {
        std::error_code ec;
        fs::remove(to_path(probe), ec);
        return true;
      }
      if (create_err == EEXIST) continue; // somebody holds that name -- retry with a fresh one

      // The create can also fail for a reason that is about the probe *name* rather than about
      // the directory: an over-long probe path reports ENAMETOOLONG on POSIX, and the Windows
      // CRT folds ERROR_FILENAME_EXCED_RANGE onto ENOENT/EINVAL. Answering "not writable" on
      // those would be exactly the false negative this function exists to avoid, so fall back
      // to asking the directory itself. That still answers false when the directory is simply
      // not there, because access() reports ENOENT for it too.
      if (create_err == ENAMETOOLONG || create_err == ENOENT || create_err == EINVAL)
      {
        return fileAccess_(dir, write_mode) == 0;
      }
      return false; // read-only medium, no permission on the directory, ...
    }
    return false;
  }

  std::string File::find(const std::string& filename, StringList directories)
  {
    // maybe we do not need to do anything?!
    // This check is required since calling File::find(File::find("CHEMISTRY/unimod.xml")) will otherwise fail
    // because the outer call receives an absolute path already
    if (exists(filename))
    {
      return filename;
    }
    std::string filename_new = filename;

    // empty string cannot be found, so throw Exception.
    // The code below would return success on empty string, since a path is prepended and thus the location exists
    if (StringUtils::trim(filename_new).empty())
    {
      throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename);
    }
    //add data dir in OpenMS data path
    directories.push_back(getOpenMSDataPath());

    //add path suffix to all specified directories
    std::string path = File::path(filename);
    if (!path.empty())
    {
      for (std::string& str : directories)
      {
        StringUtils::ensureLastChar(str, '/');
        str += path;
      }
      filename_new = File::basename(filename);
    }

    //look up file
    for (const std::string& str : directories)
    {
      std::string loc = str;
      StringUtils::ensureLastChar(loc, '/');
      loc = loc + filename_new;

      // A candidate directory that cannot be checked does not hold the file (callers pass paths compiled in on the
      // build machine first, e.g. OPENMS_BINARY_PATH for the PeptDeep models; see isOpenMSDataPath_()).
      std::error_code ec;
      if (fs::exists(to_path(loc), ec) && !ec)
      {
        return from_path_generic(to_path(loc).lexically_normal());
      }
    }

    //if the file was not found, throw an exception that also points at the resolved data path
    //(this is the usual culprit for missing standard share/OpenMS files, e.g. a stale OPENMS_DATA_PATH)
    const std::string hint = "OpenMS searched its shared-data directory '" + getOpenMSDataPath()
      + "' (via " + getOpenMSDataPathSource() + "). "
      + "If this is a wrong or outdated OpenMS installation, reinstall OpenMS (or ensure the executable sits "
      + "next to its '.../share/OpenMS' directory); OPENMS_DATA_PATH is only used as a last-resort fallback, "
      + "so unset it if it points to a stale location";
    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, filename, hint);
  }

  bool File::fileList(const std::string& dir, const std::string& file_pattern, StringList& output, bool full_path)
  {
    output.clear();
    auto dir_path = to_path(dir);
    std::error_code ec;
    if (!fs::is_directory(dir_path, ec)) return false;

    for (const auto& entry : fs::directory_iterator(dir_path, ec))
    {
      if (!entry.is_regular_file()) continue;
      std::string fname = from_path(entry.path().filename());
#ifdef OPENMS_WINDOWSPLATFORM
      if (!PathMatchSpecW(entry.path().filename().c_str(), to_path(file_pattern).c_str())) continue;
#else
      if (fnmatch(file_pattern.c_str(), fname.c_str(), 0) != 0) continue;
#endif
      output.push_back(full_path ? from_path_generic(entry.path()) : fname);
    }
    std::sort(output.begin(), output.end());
    return !output.empty();
  }

  std::string File::findDoc(const std::string& filename)
  {
    StringList search_dirs;
    search_dirs.push_back(std::string(OPENMS_BINARY_PATH) + "/../../doc/");
    // source path is host/openms so doc is ../doc
    search_dirs.push_back(std::string(OPENMS_SOURCE_PATH) + "/../../doc/");
    search_dirs.push_back(getOpenMSDataPath() + "/../../doc/");
    // <prefix>/share/doc of an installation (next to its share/OpenMS)
    search_dirs.push_back(getOpenMSDataPath() + "/../doc/");
    search_dirs.push_back(OPENMS_DOC_PATH);
    search_dirs.push_back(installPath_(OPENMS_INSTALL_DOC_PATH));

    // needed for OpenMS Mac OS X packages where documentation is stored in <package-root>/Documentation
#if defined(__APPLE__)
    search_dirs.push_back(StringUtils::toStr(OPENMS_BINARY_PATH) + "/Documentation/");
    search_dirs.push_back(StringUtils::toStr(OPENMS_SOURCE_PATH) + "/Documentation/");
    search_dirs.push_back(getOpenMSDataPath() + "/../../Documentation/");
#endif

    return File::find(filename, search_dirs);
  }

  std::string File::getUniqueName(bool include_hostname)
  {
    DateTime now = DateTime::now();
    std::string pid;
#ifdef OPENMS_WINDOWSPLATFORM
    pid = StringUtils::toStr(static_cast<long long>(GetCurrentProcessId()));
#else
    pid = StringUtils::toStr(static_cast<long long>(getpid()));
#endif
    static std::atomic_int number = 0;
    std::string hostname_str;
    if (include_hostname)
    {
#ifdef OPENMS_WINDOWSPLATFORM
      // wide API: GetComputerNameA would give '?' (invalid in file names) for characters outside the ANSI code page
      wchar_t whbuf[256] = {};
      DWORD sz = sizeof(whbuf) / sizeof(whbuf[0]);
      std::string hbuf;
      if (GetComputerNameW(whbuf, &sz))
      {
        hbuf = from_path(fs::path(std::wstring(whbuf, sz)));
      }
      else
      {
        OPENMS_LOG_WARN << "Warning: GetComputerNameW failed (error " << GetLastError() << ")" << std::endl;
      }
#else
      char hbuf[256] = {};
      if (gethostname(hbuf, sizeof(hbuf)) != 0)
      {
        OPENMS_LOG_WARN << "Warning: gethostname failed (errno " << errno << ")" << std::endl;
        hbuf[0] = '\0';
      }
#endif
      if (hbuf[0] != '\0')
      {
        hostname_str =std::string(hbuf) + "_";
      }
    }
    auto d = now.getDate(); StringUtils::remove(d, '-');
    auto t = now.getTime(); StringUtils::remove(t, ':');
    return d + "_" + t + "_" + hostname_str + pid + "_" + (++number);
  }

  const File::OpenMSDataPath_& File::resolveOpenMSDataPath_()
  {
    // Use immediately evaluated lambda to protect the static from concurrent access (thread-safe static init).
    static const OpenMSDataPath_ info = []() -> OpenMSDataPath_ {
      std::string path;
      bool path_checked = false;

      std::string found_path_from;
      bool from_env(false);

  #if !defined(OPENMS_WINDOWSPLATFORM)
      // Probe the compiled-in install path (baked to CMAKE_INSTALL_PREFIX at build time).
      // Skipped on Windows: CMake's default prefix bakes to the wrong "(x86)/OpenMS_host"
      // tree, which never matches the real 64-bit install dir and could pick up an
      // unrelated OpenMS installation. On Linux/macOS the baked prefix is genuinely correct.
      if (!path_checked)
      {
        path = installPath_(OPENMS_INSTALL_DATA_PATH);
        path_checked = isOpenMSDataPath_(path);
        if (path_checked)
        {
          found_path_from = "OPENMS_INSTALL_DATA_PATH (compiled-in install)";
        }
      }
  #endif

      // probe the OPENMS_DATA_PATH macro (compiled-in build path; used by devs/CI in the build tree)
      if (!path_checked)
      {
        path = OPENMS_DATA_PATH;
        path_checked = isOpenMSDataPath_(path);
        if (path_checked) found_path_from = "OPENMS_DATA_PATH (compiled-in build)";
      }

  #if defined(__APPLE__)
      // try to find it relative to the executable in the bundle (e.g. TOPPView)
      if (!path_checked)
      {
        path = getExecutablePath() + "../../../share/OpenMS";
        path_checked = isOpenMSDataPath_(path);
        if (path_checked) found_path_from = "app bundle (exe-relative)";
      }
  #endif

      // Probe relative to the executable (../share/OpenMS).
      // For installed builds this is the deterministic source of truth: it resolves from the
      // binary's own location, so a stale OPENMS_DATA_PATH from an old or side-by-side install
      // cannot hijack data resolution.
      if (!path_checked)
      {
        path = getExecutablePath() + "../share/OpenMS";
        path_checked = isOpenMSDataPath_(path);
        if (path_checked)
        {
          found_path_from = "exe-relative (../share/OpenMS)";
        }
      }

      // Finally, fall back to the OPENMS_DATA_PATH environment variable.
      // Probed LAST so installed tools resolve deterministically from the binary location and a
      // stale/leftover OPENMS_DATA_PATH cannot override it. pyOpenMS still relies on this: there
      // the executable is python.exe, the exe-relative probe fails, and resolution falls through
      // to the env var pyOpenMS sets itself in __init__.py.
      const std::optional<std::string> env_data_path = PathUtils::getEnv("OPENMS_DATA_PATH");
      if (!path_checked && env_data_path)
      {
        path = *env_data_path;
        from_env = true;
        path_checked = isOpenMSDataPath_(path);
        if (path_checked)
        {
          found_path_from = "OPENMS_DATA_PATH env";
        }
      }

      // make its a proper path:
      StringUtils::substitute(path, "\\", "/"); StringUtils::ensureLastChar(path, '/'); path = StringUtils::chop(path, 1);

      if (!path_checked) // - now we're in big trouble as './share' is not were its supposed to be...
      { // - do NOT use OPENMS_LOG_ERROR or similar for the messages below! (it might not even usable at this point)
        std::string message = "Cannot find the OpenMS shared data directory. OpenMS cannot function without it!";
        if (from_env)
        {
          std::string p = env_data_path.value_or("");
          message += " The environment variable 'OPENMS_DATA_PATH' currently points to '" + p + "', which is incorrect!";
        }
  #ifdef OPENMS_WINDOWSPLATFORM
        std::string share_dir = R"(c:\Program Files\OpenMS\share\OpenMS)";
  #else
        std::string share_dir = "/usr/share/OpenMS";
  #endif
        message += " To resolve this, set the environment variable 'OPENMS_DATA_PATH' to the OpenMS share directory (e.g., '" + share_dir + "').";
        // Also print it (once): callers that take a FileNotFound from File::find() for a missing optional
        // file (e.g. the enzyme database) would otherwise swallow it without a trace.
        static std::atomic<bool> reported{false};
        if (!reported.exchange(true))
        {
          std::cerr << "OpenMS FATAL ERROR! " << message << '\n';
        }
        // A library must not end the host process (a Python interpreter, a GUI, ...): report it to the caller.
        // A throwing initializer leaves the static uninitialized, so the next call probes again.
        throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, "share/OpenMS", message);
      }
      return OpenMSDataPath_{path, found_path_from};
    }();

    return info;
  }

  std::string File::getOpenMSDataPath()
  {
    return resolveOpenMSDataPath_().path;
  }

  const std::string& File::getOpenMSDataPathSource()
  {
    return resolveOpenMSDataPath_().source;
  }

  bool File::isOpenMSDataPath_(const std::string& path)
  {
    // Not File::exists(), which throws for any error but "not found". The candidates include paths compiled in on the
    // build machine (OPENMS_DATA_PATH, the source tree: D:/a/... on a GitHub Windows runner). On a user's machine that
    // path's drive may be one Windows cannot read (an empty DVD drive: ERROR_NOT_READY, "The device is not ready"), or
    // a folder on the way one the user may not enter (EACCES); the exception would end every tool in TOPPBase's
    // constructor, before the next candidate (the tool's own ../share/OpenMS) is tried. Such a candidate is not it.
    std::error_code ec;
    return fs::exists(to_path(path + "/CHEMISTRY/unimod.xml"), ec) && !ec;
  }

  bool File::isDirectory(const std::string& path)
  {
    return fs::is_directory(to_path(path));
  }

#ifdef OPENMS_WINDOWSPLATFORM
  StringList File::executableExtensions_()
  {
    const char* pathext = std::getenv("PATHEXT");
    return executableExtensions_(pathext == nullptr ? "" : std::string(pathext));
  }

  StringList File::executableExtensions_(const std::string& ext)
  {
    // check if content of env-var %PATHEXT% makes sense
    StringList exts;
    StringUtils::split(ext, ';', exts);
    // sanity check
    if (ListUtils::contains(exts, ".exe", ListUtils::CASE::INSENSITIVE)) return exts;
    // .. use fallback otherwise
    else return {".exe", ".bat" };
  }
#endif

  StringList File::getPathLocations()
  {
    return getPathLocations(PathUtils::getEnv("PATH").value_or(""));
  }

  StringList File::getPathLocations(const std::string& path)
  {
    // split by ":" or ";", depending on platform
    StringList paths;
#ifdef OPENMS_WINDOWSPLATFORM
    StringUtils::split(path, ';', paths);
#else
    StringUtils::split(path, ':', paths);
#endif
    // skip empty entries (they do not name a directory), ensure the others end with '/'
    paths.erase(std::remove(paths.begin(), paths.end(), std::string()), paths.end());
    for (std::string& p : paths) { StringUtils::substitute(p, '\\', '/'); StringUtils::ensureLastChar(p, '/'); }
    return paths;
  }

  bool File::findExecutable(std::string& exe_filename)
  {
    if (exists(exe_filename) && !isDirectory(exe_filename))
    {
      return true;
    }
    StringList paths = getPathLocations();
    StringList exe_filenames = { exe_filename };
#ifdef OPENMS_WINDOWSPLATFORM
    // try extensions like .exe on Windows
    if (!StringUtils::has(exe_filename, '.'))
    {
      StringList exts = executableExtensions_();
      for (std::string& ext : exts) ext = exe_filename + ext;
      exe_filenames = exts;
    }
#endif
    // try all filenames (on Windows its potentially more than one) in each path...
    for (const std::string& p : paths)
    {
      for (const std::string& fn : exe_filenames)
      {
        if (exists(p + fn) && !isDirectory(p + fn))
        {
          exe_filename = p + fn;
          return true;
        }
      }
    }
    return false;
  }

  std::string File::findSiblingTOPPExecutable(const std::string& toolName)
  {
    // we first try the executablePath
    std::string exec = File::getExecutablePath() + toolName;

#if OPENMS_WINDOWSPLATFORM
    if (!StringUtils::hasSuffix(exec, ".exe")) exec += ".exe";
#endif

    if (File::exists(exec))
    {
      return exec;
    }
#if defined(__APPLE__)
    // check if we are in one of the bundles (only built, not installed)
    exec = File::getExecutablePath() + "../../../" + toolName;
    if (File::exists(exec)) return exec;

    // check if we are in one of the bundles in an installed bundle (old bundles)
    exec = File::getExecutablePath() + "../../../TOPP/" + toolName;
    if (File::exists(exec)) return exec;

    // check if we are in one of the bundles in an installed bundle (new bundles)
    exec = File::getExecutablePath() + "../../../bin/" + toolName;
    if (File::exists(exec)) return exec;
#endif
#ifndef OPENMS_WINDOWSPLATFORM
    // layered installs (e.g. Homebrew kegs for library, TOPP tools and GUI) merge their files into a common
    // prefix, whose share/OpenMS is compiled in as OPENMS_INSTALL_DATA_PATH: probe the bin/ of that prefix
    const std::string install_data_path = installPath_(OPENMS_INSTALL_DATA_PATH);
    if (!install_data_path.empty())
    {
      exec = install_data_path + "/../../bin/" + toolName;
      // (a compiled-in path: one that cannot be checked does not hold it, see isOpenMSDataPath_())
      std::error_code ec;
      const fs::file_status st = fs::status(to_path(exec), ec);
      if (!ec && fs::exists(st) && !fs::is_directory(st)) return exec;
    }
#endif
    // finally the PATH, e.g. for an executable of another layer of a split installation
    // that lives in a prefix of its own. Only absolute entries: a relative one would
    // resolve against the current working directory.
    StringList names = {toolName};
#if OPENMS_WINDOWSPLATFORM
    if (!StringUtils::hasSuffix(toolName, ".exe")) names.insert(names.begin(), toolName + ".exe");
#endif
    for (const std::string& dir : getPathLocations())
    {
      if (!to_path(dir).is_absolute()) continue;
      for (const std::string& name : names)
      {
        exec = dir + name;
        if (File::executable(exec) && !File::isDirectory(exec)) return exec;
      }
    }

    throw Exception::FileNotFound(__FILE__, __LINE__, OPENMS_PRETTY_FUNCTION, toolName);
  }

  File::MatchingFileListsStatus File::validateMatchingFileNames(const StringList& sl1,
                                                        const StringList& sl2,
                                                        bool basename,
                                                        bool ignore_extension)
  {
      // Different counts means different sets
      if (sl1.size() != sl2.size())
      {
          return MatchingFileListsStatus::SET_MISMATCH;
      }

      set<std::string> sl1_set;
      set<std::string> sl2_set;
      bool different_name_at_index = false;

      // Process and compare each filename
      for (size_t i = 0; i != sl1.size(); ++i)
      {
          std::string sl1_name = sl1[i];
          std::string sl2_name = sl2[i];

          if (basename)
          {
              sl1_name = File::basename(sl1_name);
              sl2_name = File::basename(sl2_name);
          }

          if (ignore_extension)
          {
              sl1_name = FileNameUtils::stripExtension(sl1_name);
              sl2_name = FileNameUtils::stripExtension(sl2_name);
          }

          sl1_set.insert(sl1_name);
          sl2_set.insert(sl2_name);

          if (sl1_name != sl2_name)
          {
              different_name_at_index = true;
          }
      }

      bool same_set = (sl1_set == sl2_set);

      // Check if it's an order mismatch or complete mismatch
      if (same_set)
      {
          return different_name_at_index ?
                MatchingFileListsStatus::ORDER_MISMATCH :
                MatchingFileListsStatus::MATCH;
      }

      return MatchingFileListsStatus::SET_MISMATCH;
  }


} // namespace OpenMS
