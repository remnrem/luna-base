#!/usr/bin/env python3
"""Build a pinned, PIC-enabled DuckDB SDK; CMake is needed only here, not by Luna.

Toolchains:
  gnu   GCC/Clang (Linux, macOS, MSYS2 UCRT64): lib/libduckdb_static.a
  msvc  MSVC cl/lib with the dynamic CRT (/MD), for MSVC consumers such as the
        lunapi Python wheel: lib/duckdb_static.lib. MinGW archives are not
        usable by MSVC, and vice versa.
"""
import argparse
import json
import os
from pathlib import Path
import platform
import shlex
import shutil
import re
import subprocess
import tempfile

VERSION = "2.0.1"
COMMIT = "8d78114e90a53823803660bf821f6073ac87da8c"
EXTENSIONS = ("core_functions", "parquet", "json")
HEADERS = ("duckdb.h", "duckdb_v2.h", "duckdb_extension.h",
           "duckdb_extension_v2.h", "duckdb_static_extension.h")


def run(*args, **kwargs):
    subprocess.run(list(map(str, args)), check=True, **kwargs)


def is_msvc(args):
    return args.toolchain == "msvc" or (
        args.toolchain == "auto" and os.name == "nt" and not os.environ.get("MSYSTEM"))


def system_libs():
    """Libraries a consumer links after the archive (pinned DuckDB CMake target)."""
    if os.name == "nt":
        return ["ws2_32", "rstrtmgr", "bcrypt"]
    if platform.system() == "Linux":
        return ["dl", "pthread"]
    return ["pthread"]


def first_existing(*candidates):
    for c in candidates:
        if c.exists():
            return c
    raise SystemExit("missing build output: " + " | ".join(map(str, candidates)))


def gnu_bundle(args, build_dir, output, work, loader, cpu_flags, deployment_target):
    cflags = ["-O2", "-fPIC", *cpu_flags]
    if args.osx_arch:
        cflags += ["-arch", args.osx_arch]
    if deployment_target:
        cflags += ["-mmacosx-version-min=" + deployment_target]
    run(*shlex.split(os.environ.get("CC", "cc")), *cflags, "-DDUCKDB_STATIC_BUILD",
        "-I" + str(output / "include"), "-c", loader, "-o", work / "loader.o")
    archives = [build_dir / "src/libduckdb_static.a"]
    archives += [build_dir / "extension" / e / ("lib" + e + "_extension.a") for e in EXTENSIONS]
    names = []
    for i, archive in enumerate(archives):
        name = f"input{i}.a"
        shutil.copy2(archive, work / name)
        names.append(name)
    if platform.system() == "Darwin":
        run("libtool", "-static", "-o", work / "bundle.a",
            work / "loader.o", *[work / n for n in names])
    else:
        script = "CREATE bundle.a\nADDMOD loader.o\n"
        script += "".join("ADDLIB " + n + "\n" for n in names)
        script += "SAVE\nEND\n"
        run(os.environ.get("AR", "ar"), "-M", input=script, text=True, cwd=work)
        run(os.environ.get("RANLIB", "ranlib"), work / "bundle.a")
    shutil.copy2(work / "bundle.a", output / "lib/libduckdb_static.a")


def msvc_bundle(args, build_dir, output, work, loader, cpu_flags):
    # cl/lib replace cc/ar/libtool; multi-config generators put outputs in Release/.
    run("cl", "/nologo", "/c", "/O2", "/MD", *cpu_flags, "/DDUCKDB_STATIC_BUILD",
        "/I" + str(output / "include"), loader, "/Fo" + str(work / "loader.obj"))
    archives = [first_existing(build_dir / "src/Release/duckdb_static.lib",
                               build_dir / "src/duckdb_static.lib")]
    for e in EXTENSIONS:
        archives.append(first_existing(build_dir / "extension" / e / "Release" / (e + "_extension.lib"),
                                       build_dir / "extension" / e / (e + "_extension.lib")))
    run("lib", "/nologo", "/OUT:" + str(work / "bundle.lib"), work / "loader.obj", *archives)
    shutil.copy2(work / "bundle.lib", output / "lib/duckdb_static.lib")


# DuckDB's CMakeLists.txt forces the static CRT with a plain
#   set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
# which hides -DCMAKE_MSVC_RUNTIME_LIBRARY from the command line. Python
# extensions use the DLL CRT (/MD), and MSVC cannot link the two, so MSVC
# builds switch that line to the DLL runtime (MultiThreadedDLL / /MD).
STATIC_CRT_LINE = 'set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")'
DLL_CRT_LINE = 'set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>DLL")'


def use_dll_crt(source):
    cmake = source / "CMakeLists.txt"
    text = cmake.read_text(encoding="utf-8")
    if STATIC_CRT_LINE in text:
        cmake.write_text(text.replace(STATIC_CRT_LINE, DLL_CRT_LINE), encoding="utf-8")
        print("DuckDB CMakeLists.txt: static CRT setting switched to the DLL CRT (/MD)")
    elif "CMAKE_MSVC_RUNTIME_LIBRARY" in text and DLL_CRT_LINE not in text:
        raise SystemExit("DuckDB CMakeLists.txt sets CMAKE_MSVC_RUNTIME_LIBRARY in an unexpected way; "
                         "update use_dll_crt() in build_duckdb.py")


def check_dll_crt(library):
    # /MT objects ask for LIBCMT/libcpmt; /MD objects ask for MSVCRT/msvcprt.
    directives = subprocess.run(["dumpbin", "/nologo", "/directives", str(library)],
                                capture_output=True, encoding="utf-8", errors="replace", check=True).stdout
    static = sorted({d for d in re.findall(r"/DEFAULTLIB:\"?([^\s\"]+)", directives, re.I)
                     if d.lower().removesuffix(".lib") in ("libcmt", "libcmtd", "libcpmt", "libcpmtd")})
    if static:
        raise SystemExit(f"{library} uses the static CRT ({', '.join(static)}); expected /MD only")
    print(f"{library.name}: DLL CRT (/MD) only")


def compiler_identity(msvc):
    if msvc:
        return subprocess.run(["cl"], capture_output=True, encoding="utf-8", errors="replace").stderr
    return subprocess.check_output([*shlex.split(os.environ.get("CXX", "c++")), "--version"],
                                   encoding="utf-8", errors="replace")


def build(args):
    source, output = args.source.resolve(), args.prefix.resolve()
    build_dir = args.build_dir.resolve()
    msvc = is_msvc(args)
    if msvc:
        machine = os.environ.get("VSCMD_ARG_TGT_ARCH", platform.machine())
    elif args.osx_arch:
        machine = args.osx_arch
    else:
        cxx = shlex.split(os.environ.get("CXX", "c++"))
        machine = subprocess.check_output([*cxx, "-dumpmachine"], text=True).strip().split("-")[0]
    x86_64 = machine.lower() in ("x86_64", "amd64", "x64")
    cpu_flags = ()
    if x86_64:
        cpu_flags = ("/arch:SSE2",) if msvc else ("-march=x86-64", "-mtune=generic")
    deployment_target = os.environ.get("MACOSX_DEPLOYMENT_TARGET")
    if platform.system() == "Darwin" and x86_64 and not deployment_target:
        deployment_target = "10.15"
    if not source.exists():
        source.parent.mkdir(parents=True, exist_ok=True)
        run("git", "clone", "--depth", "1", "--branch", "v" + VERSION,
            "https://github.com/duckdb/duckdb.git", source)
    commit = subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], encoding="utf-8").strip()
    if commit != COMMIT:
        raise SystemExit(f"Expected DuckDB {VERSION} at {COMMIT}, found {commit}")
    if msvc:
        use_dll_crt(source)
    configure = [args.cmake, "-S", source, "-B", build_dir,
                 "-DDUCKDB_EXPLICIT_VERSION=v" + VERSION,
                 "-DCMAKE_BUILD_TYPE=Release", "-DCMAKE_POSITION_INDEPENDENT_CODE=ON",
                 "-DBUILD_UNITTESTS=OFF", "-DBUILD_SHELL=OFF", "-DENABLE_JEMALLOC=OFF",
                 "-DSKIP_EXTENSIONS=icu", "-DSTATICALLY_LINK_EXTENSIONS=" + ";".join(EXTENSIONS),
                 "-DDUCKDB_CAPABILITIES=none", "-DENABLE_EXTENSION_LOAD=OFF",
                 "-DENABLE_BUILTIN_HTTPLIB=OFF", "-DCMAKE_INTERPROCEDURAL_OPTIMIZATION=OFF"]
    if x86_64:
        # The upstream CLI profile selects v3 on Linux and Haswell on MinGW.
        configure += ["-DDUCKDB_OPTIMIZATION_PROFILE=NONE", "-DNATIVE_ARCH=OFF"]
        for language, env_var in (("C", "CFLAGS"), ("CXX", "CXXFLAGS")):
            flags = " ".join((os.environ.get(env_var, ""), *cpu_flags)).strip()
            configure += [f"-DCMAKE_{language}_FLAGS={flags}"]
    if args.generator:
        configure += ["-G", args.generator]
    if msvc:
        configure += ["-DCMAKE_MSVC_RUNTIME_LIBRARY=MultiThreadedDLL"]   # /MD, as Python extensions
    if args.osx_arch:
        configure += ["-DCMAKE_OSX_ARCHITECTURES=" + args.osx_arch]
    if deployment_target:
        configure += ["-DCMAKE_OSX_DEPLOYMENT_TARGET=" + deployment_target]
    run(*configure)
    # Static library and extensions only: tests query DuckDB through destrat --sql.
    targets = ["duckdb_static", *[e + "_extension" for e in EXTENSIONS]]
    run(args.cmake, "--build", build_dir, "--config", "Release", "--parallel", args.jobs,
        "--target", *targets)
    (output / "include").mkdir(parents=True, exist_ok=True)
    (output / "lib").mkdir(exist_ok=True)
    for header in HEADERS:
        shutil.copy2(source / "src/include" / header, output / "include" / header)
    shutil.copy2(source / "LICENSE", output / "DUCKDB-LICENSE")
    notices = []
    for path in sorted((source / "third_party").rglob("*")):
        if path.is_file() and path.name.upper().startswith(("LICENSE", "COPYING", "NOTICE")):
            notices.append(str(path.relative_to(source)) + "\n" + path.read_text(encoding="utf-8", errors="replace"))
    (output / "DUCKDB-THIRD-PARTY-NOTICES.txt").write_text("\n\n".join(notices), encoding="utf-8")
    # Explicit registration roots all extension archives, without relying on
    # platform-specific whole-archive flags or global constructors.
    with tempfile.TemporaryDirectory(prefix="duckdb-bundle-", dir=build_dir) as temp:
        work = Path(temp)
        loader = work / "static_extension_loader.c"
        run(os.sys.executable, source / "scripts/generate_static_extension_loader.py",
            "--output", loader, *EXTENSIONS)
        if msvc:
            msvc_bundle(args, build_dir, output, work, loader, cpu_flags)
        else:
            gnu_bundle(args, build_dir, output, work, loader, cpu_flags, deployment_target)
    if msvc:
        check_dll_crt(output / "lib/duckdb_static.lib")
    (output / "include/luna_duckdb_static.h").write_text(
        "// This SDK includes an explicit static extension registry.\n", encoding="utf-8")
    (output / "lunapi-link.txt").write_text("\n".join(system_libs()) + "\n", encoding="utf-8")
    manifest = {"version": VERSION, "commit": COMMIT, "extensions": EXTENSIONS,
                "cpu_target": "x86-64" if x86_64 else "upstream",
                "pic": True, "platform": platform.platform(),
                "toolchain": "msvc" if msvc else "gnu",
                "crt": "/MD" if msvc else None,
                "osx_arch": args.osx_arch,
                "macosx_deployment_target": deployment_target,
                "system_libs": system_libs(),
                "compiler": compiler_identity(msvc)}
    if os.name == "nt" and not msvc:
        manifest.update(msystem=os.environ.get("MSYSTEM"), mingw_prefix=os.environ.get("MINGW_PREFIX"))
    (output / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"Staged static DuckDB {VERSION} ({manifest['toolchain']}): {output}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--prefix", type=Path, required=True)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--build-dir", type=Path, required=True)
    parser.add_argument("--cmake", default="cmake")
    parser.add_argument("--generator")
    parser.add_argument("--jobs", type=int, default=2)
    parser.add_argument("--toolchain", choices=("auto", "gnu", "msvc"), default="auto",
                        help="auto: msvc on native Windows outside MSYS2, otherwise gnu")
    parser.add_argument("--osx-arch", help="single macOS architecture (arm64 or x86_64)")
    # The shared library is no longer built; the flag is accepted for existing callers.
    parser.add_argument("--no-shared", action="store_true",
                        help="no effect (only the static library is built); kept for compatibility")
    build(parser.parse_args())
