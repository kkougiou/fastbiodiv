# fastbiodiv 2.3.1 Benchmarks

`fastbiodiv` compiles spatial macroecology, phylogenetic diversity, community assembly, functional diversity, bioregionalisation, hotspot testing, and landscape fragmentation routines in C++17 with OpenMP, operating natively on 64-bit bit-packed range cubes (`esm_cube`), `terra::SpatRaster` objects, `sf` geometries, and binary or continuous community matrices. Every estimator follows the primary ecological literature and community reference packages (`canaper`, `phyloregion`, `phyloraster`, `phylospatial`, `nullcat`, `divraster`, `picante`, `FD`, `fundiversity`, `epm`, `ecospat`, `sfdep`, `spdep`, `SESraster`, `landscapemetrics`, `zetadiv`, and `exactextractr`).

**Benchmark data and scripts**

The directory `inst/benchmarks/` contains `benchmark_fastbiodiv.R` for local comparisons and `test-epm-parity.R` for parity checks. The underlying multi-package measurements and peak memory logs are not bundled with this package.

These tables summarise single-thread timings and isolated full-process peak RSS in the **ESM-verse v2.4.0 benchmark suite** (Windows x86-64, C++17, OpenMP, GCC 14.3.0). Equal work requires matching inputs, definitions and permutation budgets. Task comparisons may differ in output sets or definitions. Separate archived studies cover synthetic, scaling and national grid comparisons.

## 1. Single-thread benchmarks and peak RSS

Both implementations ran on one thread. The final column identifies the outputs checked for numerical agreement. Checks on observed values do not extend to standardised effects, randomisation tails or classifications. Both `phyloraster` rows are task comparisons.

| Workload (1T vs 1T) | Upstream Peer | Reps (Native / Peer) | Native Median | Peer Median | 1T Speedup | Peak RSS (Native / Peer) | Outputs checked and differences |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| Phylogenetic SES: PD + MPD + MNTD (57 matched tip shuffles) | `picante` (3 separate calls) | 25 / 5 | 22.12 ms | 11,868.98 ms | **536.63x** | 234.07 / 389.13 MB (`1.66x`) | Observed PD, MPD and MNTD, `max abs diff = 2.27e-13` |
| Binary CANAPE (999 draws, 999k matched trades, PE/RPE) | `canaper` | standalone median | 0.33 s | 88.05 s | **265.43x** | - | Observed PE and RPE, `max abs diff = 2.22e-15` |
| Temporal taxonomic & phylogenetic beta diversity (Peloponnese window) | `divraster` | 25 / 3 | 0.26 s | 53.14 s | **205.59x** | 279.64 / 819.78 MB (`2.93x`) | `Btotal_TD` only, `max abs diff = 0.00e+00` |
| Binary CANAPE (19 draws, 19k matched trades, PE/RPE) | `canaper` (standalone) | standalone median | 20.72 ms | 4,110.00 ms | **198.36x** | - | Observed PE and RPE, `max abs diff = 2.22e-15` |
| Binary CANAPE (19 draws, 19k matched trades, PE/RPE) | `canaper` (isolated microbenchmark) | 25 / 5 | 23.13 ms | 4,088.41 ms | **176.76x** | 242.01 / 722.06 MB (`2.98x`) | Observed PE and RPE, `max abs diff = 2.22e-15` |
| Functional dispersion: FDis (`2,000` cells) | `FD::fdisp` | 25 / 25 | 5.40 ms | 379.78 ms | **70.29x** | 226.36 / 368.44 MB (`1.63x`) | FDis, `max abs diff = 1.78e-15` |
| Functional dispersion: FDis (`2,000` cells) | `fundiversity::fd_fdis` 1.1.1 | 25 / 25 | 5.64 ms | 157.02 ms | **27.84x** | 226.31 / 397.64 MB (`1.76x`) | FDis, `max abs diff = 8.88e-16` |
| Rao's quadratic entropy: RaoQ (`2,000` cells) | `fundiversity::fd_raoq` 1.1.1 | 25 / 25 | 5.65 ms | 100.10 ms | **17.73x** | 226.56 / 394.63 MB (`1.74x`) | RaoQ, `max abs diff = 1.11e-15` |
| Getis-Ord Gi* (`199` Queen permutations, Peloponnese CWE) | `sfdep` | 15 / 5 | 0.70 s | 10.64 s | **15.25x** | 233.47 / 323.23 MB (`1.38x`) | Observed `Gi*` z, `max abs diff = 1.10e-12` |
| Task comparison, seven vs five outputs, different PE definitions | `phyloraster::geo.phylo` | standalone median | 2.41 s | 28.25 s | **11.72x** | - | Absolute differences SR 0, PD 6.82e-13, WE 2.06e-03, PE 2.09 |
| Exact protected-area coverage (raw polygons + 1-km priority raster) | `sf` + `exactextractr` (standalone) | standalone median | 2.36 s | 17.01 s | **7.21x** | - | PA coverage, `max abs diff = 3.18e-07` |
| Spatial alpha `SpatRaster` end-to-end (B3a, setup + compute) | `phylospatial` | standalone median | 2.41 s | 14.33 s | **5.95x** | - | SR, WE, PD and PE (4/4) (`max abs diff = 2.78e-16`) |
| Spatial alpha, matrix inputs (`SR`, `WE`, `PD`, `PE`) | `phyloregion` | 25 / 25 | 53.82 ms | 284.91 ms | **5.29x** | 233.78 / 509.33 MB (`2.18x`) | Rescaled PD and PE on occupied rows, `max abs diff = 9.09e-13` |
| Task comparison, seven metrics vs PD alone | `phyloraster::rast.pd` | standalone median | 2.41 s | 9.73 s | **4.04x** | - | `abs diff PD = 6.82e-13` |
| Fragmentation, class 1 (5 species rasters) | `landscapemetrics` | 25 / 15 | 0.29 s | 1.05 s | **3.58x** | 348.34 / 330.29 MB (`0.95x`) | `diff NP = 0` |
| Spatial alpha, compute-only (prebuilt -> `SpatRaster`) | `phylospatial` (compute-only) | 25 / 25 | 0.17 s | 0.46 s | **2.64x** | 1,655.26 / 2,368.22 MB (`1.43x`) | PD check only (`max abs diff = 2.78e-16`) |

*Important scope, comparator, and precision disclosures:*
- **Phylogenetic SES (timed with `picante`):** The headline equal-work comparison above matches `3 x 19 = 57` tip shuffles across `PD`, `MPD`, and `MNTD` (`536.63x` in the 25-rep isolated microbenchmark; `480.29x` [`22.74 ms` vs `10,922.94 ms`] in the standalone run, with an additional `2.37x` internal shared-permutation reuse factor when computing all three metrics in one pass: `9.58 ms` vs `22.74 ms` with shared permutations). Because `picante` executes pure-R loops, large speedups reflect compiled C++ vs R interpretation. The compiled C++ phylogenetic-SES package `PhyloMeasures` ([Tsirogiannis & Sandel, 2016](https://doi.org/10.1111/ecog.01814)) was archived on CRAN in 2022 and is therefore not an active CRAN baseline. Single-metric `PD`-only `picante::ses.pd` timings belong to the separate memory study and are not used as an unqualified headline.
- **Standalone CANAPE with 999 draws.** The full-precision medians give `88.0490277 s / 0.331724401 s = 265.43x` to two decimals. The archived CSV ratio of `266.82x` uses the rounded times `88.05 s / 0.33 s`.
- **Spatial alpha diversity.** The `phylospatial` comparisons B3a (5.95x including setup) and B3b (2.21x on prebuilt inputs, 0.17 s vs 0.39 s) checked SR, WE, PD and PE (4/4, maximum absolute difference 2.78e-16). The separate 25-replicate run (2.64x) checked PD on jointly finite cells, allowing for tree-length scaling. Timing used prebuilt inputs and peak RSS included construction. `phyloraster::geo.phylo()` uses a different PE definition from the branch-range union used here. The WE difference alone gives no criterion for interchangeability.
- **Functional diversity (`fundiversity` & `FD`) and GEOS-bound PA coverage:** Use `fundiversity` directly when convex-hull `FRic`, `FDiv`, or `FEve` are needed (`FD::dbFD()` computes FEve MST and PCoA unconditionally, so `FD::fdisp` and `fundiversity` 1.1.1 provide the strict equal-work baselines). On `Exact PA coverage`, wall time is heavily GEOS-dominated whenever raw polygon validity repair and union dominate (`7.21x` on the priority raster benchmark vs `1.07x` / `1.09x` on the full 446-polygon Greece 1-km EPSG:3035 run).

## 2. Locked v2.4.0 Posterior `multiPhylo` CANAPE Scaling

The v2.4.0 suite covers the posterior CANAPE comparison (Restionaceae 20-tree posterior, `n_rand = 999`, `1,000` trades/draw, 1T vs 1T) and the clade reuse study (`M = 10` to `100` posterior trees, internal clade-DAG tree-by-tree vs joint reuse).

Each separate loop used 20 × 999,000 trades (38.24x to 53.91x). Joint reuse used 999,000 trades in total (609.10x to 627.28x), changing both the budget and the dependence among trees. Only the two loops were checked for observed PE and RPE on tree 1 (maximum absolute difference 3.33e-15).

### 2a. 20-Tree Posterior CANAPE vs `canaper` (`M = 20`, `n_rand = 999`, 1T vs 1T)

| Grid Size | `canaper` Median (1T) | `fastbiodiv` Equal-Trades (1T) | Equal-Trades Speedup (1T) | `fastbiodiv` Joint Shared-Permutations (1T) | Joint Speedup vs `canaper` (1T) | Internal Shared-Permutation Gain | Tree-1 observed PE/RPE, loops only |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| `8 x 8` | 123.93 s | 3.24 s | **38.24x** | 0.20 s | **609.10x** | 15.93x | `8.88e-16` |
| `12 x 12` | 155.49 s | 3.36 s | **46.23x** | 0.25 s | **627.28x** | 13.57x | `8.88e-16` |
| `16 x 16` | 193.29 s | 3.59 s | **53.91x** | 0.31 s | **622.12x** | 11.54x | `3.33e-15` |

### 2b. Internal Clade-DAG Reuse Across Posterior Trees (Restionaceae Posterior, 1T)

Because posterior phylogenies share most clades, `biodiv_canape()` deduplicates shared descendant bitsets across trees and reuses each Curveball draw across the full posterior:

| Posterior Trees (`M`) | Binary Tree-by-Tree (1T) | Binary Joint (1T) | Binary Joint Gain | Probabilistic Tree-by-Tree (1T) | Probabilistic Joint (1T) | Probabilistic Joint Gain |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10 | 271.88 ms | 61.63 ms | **4.41x** | 1,995.79 ms | 261.73 ms | **7.63x** |
| 20 | 540.75 ms | 95.23 ms | **5.68x** | 3,928.19 ms | 324.51 ms | **12.10x** |
| 50 | 1,354.40 ms | 215.43 ms | **6.29x** | 9,861.27 ms | 706.48 ms | **13.96x** |
| 100 | 2,676.57 ms | 420.50 ms | **6.37x** | 19,711.64 ms | 1,412.62 ms | **13.95x** |

On a separate memory-profiled scale check (`1,200` cells x `50` taxa x `100` posterior trees x `199` draws, 2 threads; the scaling study), `fastbiodiv` completed in **0.60 s** with `101 MB` peak working set (`130 MB` peak private commit).

## 3. Archived Multi-Replicate Synthetic Suite (`inst/benchmarks/benchmark_fastbiodiv.R`)

Primary source: archived multi-replicate synthetic suite (`n = 5` timed replicates after 1 warmup; `n = 3` when peer warmup exceeds 60 s), preserved for additional macroecological peers (`epm`, `ecospat.SESAM.prr`, `spdep`, `phyloregion::phylobeta` / `PD_ses`, `phylospatial::ps_rand`):

| Task | Upstream Peer | Scope | Peer 1T Median | `fastbiodiv` 1T | `fastbiodiv` 8T | Speedup (1T / 8T) | Verified Agreement |
| :--- | :--- | :--- | ---: | ---: | ---: | ---: | :--- |
| Spatial phylo beta (`10k`, Queen) | `epm::betadiv_phylogenetic` | Equal work | 116.5 s | 0.192 s | 0.099 s | 606x / 1,182x | `max abs diff = 3.89e-16; 1T == 8T` |
| Spatial tax. beta (`10k`, Queen) | `epm::betadiv_taxonomic` | Equal work | 38.58 s | 85 ms | 74 ms | 453x / 519x | `max abs diff = 0.00e+00; 1T == 8T` |
| Phylo SES: PD (`250 x 80`, 99 tip-shuffles) | `phyloregion::PD_ses` | Equal work | 0.276 s | 2.3 ms | 1.9 ms | 119x / 142x | `max abs observed PD diff = 7.11e-15; 1T == 8T` |
| Grid alpha/endemic PD+WE+PE (`10k x 80`) | `epm::gridMetrics` | Equal work | 9.08 s | 82 ms | 77 ms | 110x / 118x | `PD = 3.55e-15; PE = 6.51e-19` |
| Full-tree DR + patristic (`500` tips, `10k`) | `epm::DRstat` + `gridMetrics` | Equal work | 6.36 s | 98 ms | 96 ms | 66.3x / 66.6x | `DR = 6.82e-13; min = 0.00` |
| Phylo SES: PD+PE (`250 x 80`, 99 tip-shuffles) | `phylospatial::ps_rand` | Equal work | 0.312 s | 4.8 ms | 2.6 ms | 64.7x / 121x | `PD = 3.33e-16; PE = 3.47e-18` |
| SESAM PRR assembly (`25k x 80`) | `ecospat.SESAM.prr` | Equal work | 2.07 s | 33 ms | 20 ms | 61.8x / 103x | `0 / 2.0M exact; 1T == 8T` |
| Getis-Ord Gi* (`10k`, Queen+self, 199 perms) | `spdep::localG_perm` | Equal work | 4.04 s | 0.217 s | 81 ms | 18.7x / 51.3x | `max abs Gi* diff = 1.51e-14; 1T == 8T` |
| Morphological disparity (`10k x 80 x 5` traits) | `epm::gridMetrics` | Equal work | 1.49 s | 95 ms | 94 ms | 15.6x / 15.8x | `max abs sum var diff = 1.78e-15; 1T == 8T` |
| Moving-window disparity turnover (`10k`) | `epm::betadiv_disparity` | Equal work | 10.52 s | 1.02 s | 1.13 s | 10.3x / 9.15x | `max abs diff = 8.33e-17; 1T == 8T` |
| Pairwise phylo beta Sorensen (`500 x 80`) | `phyloregion::phylobeta` | Task output | 48 ms | 6.5 ms | 2.2 ms | 7.51x / 22.1x | `max abs diff = 6.66e-16; 1T == 8T` |
| Probabilistic phylo alpha (`10k x 80`) | `phylospatial` 1.7.0 | Equal work | 0.385 s | 0.152 s | 67 ms | 2.51x / 5.83x | `pPD = 3.33e-16; pPE = 8.13e-20` |
| Bioregionalisation (`500` sites, `k = 4`) | `phyloregion` + `phylospatial` | Task output | 0.344 s | 0.157 s | 0.145 s | 2.19x / 2.33x | Co-membership = `1.000000` |

## Reproducing the Local Benchmark Suite

```r
script <- system.file(
  "benchmarks/benchmark_fastbiodiv.R", package = "fastbiodiv"
)
source(script)
bench_results <- run_fastbiodiv_benchmark()
```

All biodiversity indices, null-model algorithms, and reference conventions belong to their upstream authors and packages (`canaper`, `phyloregion`, `phyloraster`, `phylospatial`, `nullcat`, `divraster`, `picante`, `FD`, `fundiversity`, `epm`, `ecospat`, `sfdep`, `spdep`, `SESraster`, `landscapemetrics`, `zetadiv`, and `exactextractr`). `esmverse::esmverse_cite()` selects method references from supported result objects and supplies software entries for ESM-verse packages. Cite the external comparators you use separately, following the [software and methods index](REFERENCES.md).
