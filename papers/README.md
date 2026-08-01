# Curated Robert M. Ziff paper archive

This directory contains unmodified PDF preprints downloaded from the public
arXiv records on 2026-07-31. The selection is intentionally focused on the
algorithms, neighborhoods, thresholds, cluster observables, and finite-size
questions represented by this repository. It is not intended to be a complete
bibliography of Robert Ziff's work.

The Google Scholar profile supplied for this project was directly checked, but
Google Scholar served this browser an automated-query access block. The recent
paper selection was therefore cross-checked against the authors' public arXiv
records and the linked publisher records. The arXiv record is the authoritative
source link for each archived PDF.

## Archive index

| Local PDF | Paper | Why it is here | Public source |
| --- | --- | --- | --- |
| [ziff_1997_four_tap_rng.pdf](ziff_1997_four_tap_rng.pdf) | Robert M. Ziff, “Four-tap shift-register-sequence random-number generators” (1997) | Documents the exact four-tap generator and the `R(471,1586,6988,9689)` / `M=16383` stream used by `FourTapGen.h`. | [arXiv:cond-mat/9710104](https://arxiv.org/abs/cond-mat/9710104) |
| [newman_ziff_2000_efficient_mc.pdf](newman_ziff_2000_efficient_mc.pdf) | M. E. J. Newman and Robert M. Ziff, “Efficient Monte Carlo algorithm and high-precision results for percolation” (2000) | Union-find, weighted path compression, all-`p` sampling, and periodic wrapping. | [arXiv:cond-mat/0005264](https://arxiv.org/abs/cond-mat/0005264) |
| [newman_ziff_2001_fast_mc.pdf](newman_ziff_2001_fast_mc.pdf) | M. E. J. Newman and Robert M. Ziff, “A fast Monte Carlo algorithm for site or bond percolation” (2001) | The detailed canonical/microcanonical formulation and error treatment behind a high-throughput reference implementation. | [arXiv:cond-mat/0101295](https://arxiv.org/abs/cond-mat/0101295) |
| [lorenz_ziff_1997_extended_range_growth.pdf](lorenz_ziff_1997_extended_range_growth.pdf) | C. D. Lorenz and Robert M. Ziff, “Precise determination of the bond percolation thresholds and finite-size scaling corrections for the sc, fcc and bcc lattices” (1997) | Leath single-cluster growth, cutoff sampling, block memory, and threshold estimation. | [arXiv:cond-mat/9710044](https://arxiv.org/abs/cond-mat/9710044) |
| [ziff_finch_adamchik_1997_cluster_corrections.pdf](ziff_finch_adamchik_1997_cluster_corrections.pdf) | Robert M. Ziff, R. M. Finch, and V. S. Adamchik, “Universality of finite-size corrections to the number of critical percolation clusters” (1997) | Critical cluster-density corrections and wrapping relations relevant to `multidperc.cpp`. | [arXiv:cond-mat/9707168](https://arxiv.org/abs/cond-mat/9707168) |
| [ziff_2011_correction_scaling.pdf](ziff_2011_correction_scaling.pdf) | Robert M. Ziff, “Correction-to-scaling exponent for two-dimensional percolation” (2011) | Directly motivates the `Omega=72/91` correction term missing from the original notebook's short tail fit. | [arXiv:1101.0807](https://arxiv.org/abs/1101.0807) |
| [lorenz_ziff_1998_excess_clusters.pdf](lorenz_ziff_1998_excess_clusters.pdf) | C. D. Lorenz and Robert M. Ziff, “Universality of the excess number of clusters and the crossing probability function in three-dimensional percolation” (1998) | Finite-size geometry, excess clusters, and crossing observables. | [arXiv:cond-mat/9806224](https://arxiv.org/abs/cond-mat/9806224) |
| [mertens_ziff_2016_finite_matching_lattices.pdf](mertens_ziff_2016_finite_matching_lattices.pdf) | S. Mertens and Robert M. Ziff, “Percolation in finite matching lattices” (2016) | Exact finite-size cluster/wrapping identities for periodic matching lattices, including the Union Jack/triangular setting. | [arXiv:1603.07289](https://arxiv.org/abs/1603.07289) |
| [mertens_jensen_ziff_2016_cluster_numbers.pdf](mertens_jensen_ziff_2016_cluster_numbers.pdf) | S. Mertens, I. Jensen, and Robert M. Ziff, “Universal features of cluster numbers in percolation” (2016) | Universality and non-universality of cluster density, scaling, and finite-size amplitudes. | [arXiv:1602.00644](https://arxiv.org/abs/1602.00644) |
| [ziff_2021_percolation_pandemic.pdf](ziff_2021_percolation_pandemic.pdf) | Robert M. Ziff, “Percolation and the pandemic” (2021) | Direct match for the `r^2=18`, `z=60`, `p_c≈0.023011935` extended-neighborhood growth case and its cluster-tail analysis. | [arXiv:2101.00550](https://arxiv.org/abs/2101.00550) |
| [xun_ziff_2020_extended_neighborhoods_3d.pdf](xun_ziff_2020_extended_neighborhoods_3d.pdf) | Zhipeng Xun and Robert M. Ziff, “Bond percolation on simple cubic lattices with extended neighborhoods” (2020) | Three-dimensional extended-range bond thresholds and single-cluster growth. | [arXiv:2001.00349](https://arxiv.org/abs/2001.00349) |
| [xun_hao_ziff_2021_compact_extended_range.pdf](xun_hao_ziff_2021_compact_extended_range.pdf) | Zhipeng Xun, DaPeng Hao, and Robert M. Ziff, “Universal behavior of site and bond percolation thresholds on regular lattices with compact extended-range neighborhoods in 2 and 3 dimensions” (2021/2022) | Cross-lattice threshold scaling and the site/bond distinction needed for new neighborhood experiments. | [arXiv:2111.10975](https://arxiv.org/abs/2111.10975) |
| [xun_hao_ziff_2023_extended_range_5d.pdf](xun_hao_ziff_2023_extended_range_5d.pdf) | Zhipeng Xun, DaPeng Hao, and Robert M. Ziff, “Extended-range percolation in five dimensions” (2023) | A possible high-dimensional validation track after the 2D/3D implementation is trusted. | [arXiv:2308.15719](https://arxiv.org/abs/2308.15719) |
| [do_amaral_soares_ziff_2025_random_diamond.pdf](do_amaral_soares_ziff_2025_random_diamond.pdf) | Charles S. do Amaral, Mateus G. Soares, and Robert M. Ziff, “Percolation of random compact diamond-shaped systems on the square lattice” (2025) | A recent, reproducible random-neighborhood family that can exercise dynamic neighbor generation and finite-size scaling. | [arXiv:2508.01320](https://arxiv.org/abs/2508.01320) |
| [bhowmik_mitra_ziff_2025_distorted_square_triangular.pdf](bhowmik_mitra_ziff_2025_distorted_square_triangular.pdf) | Bishnu Bhowmik, Sayantan Mitra, Robert M. Ziff, and Ankur Sensharma, “Bond percolation in distorted square and triangular lattices” (2025/2026 revision) | Disorder, connection thresholds, coordination changes, and the square/triangular contrast. | [arXiv:2509.09999](https://arxiv.org/abs/2509.09999) |
| [bhowmik_mitra_ziff_2026_linear_distortion.pdf](bhowmik_mitra_ziff_2026_linear_distortion.pdf) | Bishnu Bhowmik, Sayantan Mitra, Robert M. Ziff, and Ankur Sensharma, “Site and bond percolation in linearly distorted triangular and square lattices” (2026) | Anisotropy and direction-dependent thresholds; useful for a GPU-friendly batch of disorder realizations. | [arXiv:2602.04818](https://arxiv.org/abs/2602.04818) |
| [bhowmik_mitra_ziff_2026_distorted_sc_bcc.pdf](bhowmik_mitra_ziff_2026_distorted_sc_bcc.pdf) | Bishnu Bhowmik, Sayantan Mitra, Robert M. Ziff, and Ankur Sensharma, “Bond percolation in distorted simple cubic and body-centered cubic lattices” (2026) | The 3D analogue of the distortion/connection-threshold program. | [arXiv:2602.15163](https://arxiv.org/abs/2602.15163) |

## Integrity and redistribution notes

The files are preserved as downloaded from arXiv; they are not extracted text or
reformatted copies. `SHA256SUMS` records the byte hashes at download time.
Before pushing a public mirror, confirm that the intended repository license and
the arXiv/publisher terms permit hosting these PDFs. If that is not appropriate,
keep the Markdown index and hashes, and replace the PDFs with the public source
links.
