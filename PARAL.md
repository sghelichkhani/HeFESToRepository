# MPI Parallelization of HeFESTo

HeFESTo can be run in parallel using MPI to distribute temperature rows across multiple ranks. Each rank computes a contiguous block of T values, performing the full pressure sweep for each. This preserves the P-to-P warm-start that the serial code relies on for efficient convergence.

## Building

The Makefile uses `mpif90` (which wraps gfortran). Make sure you have an MPI implementation installed (e.g. Open MPI or MPICH via Homebrew on macOS).

```
make clean && make
```

## Running

```
cd RUN
mpirun -np 4 ../main
```

Each rank writes its output to rank-specific files: `fort.56.0000`, `fort.56.0001`, etc., and `qout.0000`, `log.0000`, etc. The number of ranks should not exceed `nT + 1` (the number of temperature points). Excess ranks will simply have no work to do.

Running with a single rank (`mpirun -np 1`) produces identical results to a serial run, just with rank-suffixed filenames.

## Merging Output

After the run completes, merge the per-rank files into the standard output format:

```
../merge_mpi.sh <nranks> [directory]
```

For example, from the RUN directory:

```
../merge_mpi.sh 4 .
```

This produces `fort.56`, `fort.99`, etc. by concatenating rank files in order (header from rank 0, data appended from subsequent ranks). The diagnostic files `qout` and `log` are concatenated with rank labels.

## How It Works

The temperature grid (nT + 1 points) is divided into contiguous blocks. With 4 ranks and 9 temperature points:

- Rank 0: T rows 1–3
- Rank 1: T rows 4–5
- Rank 2: T rows 6–7
- Rank 3: T rows 8–9

If the number of T points doesn't divide evenly, the first few ranks get one extra row each.

Within each rank, the pressure loop runs exactly as in the serial code. The warm-start state (`absentso`, `nnewold`, `absento`) is saved at P=P1 of each T row and restored at the start of the next T row, providing a good initial guess from the adjacent temperature.

At rank boundaries (the first T row on ranks 1, 2, ...), there is no warm-start from the previous T value since that was computed by a different rank. The code handles this with a cold start (`nnew = 0`, full phase set), which is the same as what happens at the very first T row in the serial code.

## Numerical Differences

The parallel run produces results that are not bit-for-bit identical to the serial run for T rows beyond rank 0's block. This is because the cold start at each rank boundary leads the optimizer down a slightly different convergence path. The equilibrium assemblage found is the same (same stable phases), but floating-point differences arise from the different iteration history.

In testing with a 15×9 grid (P = 0–140 GPa, T = 300–3000 K) on 4 ranks:

- Rank 0's block is bit-for-bit identical to the serial run.
- Other ranks show relative differences typically at the 1e-7 to 1e-5 level.
- Derivative properties (thermal expansivity, heat capacity) at a few points can differ by up to a few percent, where the energy landscape is flat and multiple solutions are nearly degenerate.
- Primary properties (density, wave velocities) agree to better than 0.05%.

## Files Modified for MPI

- `main.f` — MPI initialization, contiguous T block distribution, rank-specific file output, MPI_Reduce for global statistics, MPI finalization.
- `mpi_io.f` — Two subroutines: `open_rank_files` (opens fort.* units with rank suffix before setup) and `redirect_named_files` (redirects log/qout/landau to rank-specific files after setup).
- `setup.f` — Replaced `stop` statements with `MPI_Abort` so that errors terminate all ranks cleanly.
- `Makefile` — Compiler changed from `gfortran` to `mpif90`.
- `merge_mpi.sh` — Post-processing script to merge rank-specific output files.
