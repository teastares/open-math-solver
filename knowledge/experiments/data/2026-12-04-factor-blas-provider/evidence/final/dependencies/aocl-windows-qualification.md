# R233 Windows AMD dense-kernel dependency qualification

The test uses AMD AOCL 5.3.2 BLIS and libFLAME with the matching AOCL-Utils 5.3.2. All three came from pinned official source archives. Runtime DLLs are colocated under runtime. The complete CMake-generated native source graph was compiled using the workspace LLVM-MinGW Clang 23.1.3 and CMake 4.4.4. The runtime payload is specific to the tested Windows Zen 5 setup.

- BLIS uses the Zen 5 build family, 32-bit BLAS dimensions and single-thread operation. The loaded library reported zen5, 32 bits and one thread. The CBLAS numerical fixtures are covered by blis-qualification-proof.json.
- libFLAME uses Release, LF_ISA_CONFIG=avx512, ENABLE_AMD_OPT=ON, ENABLE_MULTITHREADING=OFF, ENABLE_ILP64=OFF, BUILD_INDEX64=OFF, ENABLE_BUILTIN_LAPACK2FLAME=ON, ENABLE_EXT_LAPACK_INTERFACE=ON, INCLUDE_LAPACKE=ON and all four LAPACKE precisions. The test links the generated import library for the verified AOCL BLIS and matching AOCL-Utils. The local build disabled the optional AMD BLAS extension GEMMT while keeping these external BLAS dependencies.
- The link inputs were the original CMake response files and the bundled static winpthread. The pthread symbols implement the utility's initialization and locking. The native numerical thread count remains one. The PE import table shows BLIS and AOCL-Utils. The private libc++ and libunwind DLLs come from the same pinned LLVM-MinGW toolchain.
- Code fixes are in the three named compatibility patch files. BLIS and libFLAME use MinGW-compatible pid_t and TLS declarations. libFLAME uses native compiler-driver flags for the existing ISA configuration. Seven complex helpers select the project's existing C branch on MinGW. AOCL-Utils adds the missing algorithm standard header.

The loaded LAPACKE_dpotrf_work uses the 32-bit integer, column-major C ABI. Its n=129, lda=137 test produced INFO 0 on the positive-definite panel and INFO 65 on the panel with a failing pivot at index 65. Full and leading-prefix reconstruction errors were zero on the chosen dyadic fixtures. Unused upper triangle and stride padding remained intact. The corresponding subprocess proof records the exact executable and absolute DLL path. The first forward-slash path attempt failed with Windows module-not-found error 126 when searching for a transitive DLL. The successful reproduction uses a fully qualified native Windows path and all five colocated DLLs.

Native smoke qualification covers ABI and arithmetic. Whole solver replay and measured performance are separate evidence.

- [Official AMD AOCL BLIS 5.3.2](https://github.com/amd/blis/releases/tag/5.3.2)
- [Official AMD AOCL libFLAME 5.3.2](https://github.com/amd/libflame/releases/tag/5.3.2)
- [Official AMD AOCL-Utils 5.3.2 source](https://github.com/amd/aocl-utils/tree/5.3.2)

