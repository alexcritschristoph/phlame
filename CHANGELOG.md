
## [1.2.0] - 2026-12-28
- Added `--rna` mode to `phlame classify` to ignore clade-specific SNPs with zero coverage instead of treating them as absent alleles
- Added ambiguity filtering to `phlame tree` and `phlame makedb` with `--max_frac_ambiguous_position` (default 0.25) and `--max_frac_ambiguous_sample` (default 0.30), filtering positions before samples and reporting removed positions and samples
- Removed the per-clade sample ambiguity filter from `phlame makedb` and restricted the database sample set to the tree leaves
- Fixed the sample-label offset bug when samples are filtered before writing the phylip alignment
- Fixed `--min_hpd` to accept floating-point values
- Fixed NumPy scalar conversion and NumPy 2 compatibility issues
- Removed the Python `<3.13` restriction and added `six` and `legacy-cgi` dependencies for newer Python and ete3 compatibility
- Switched `classify -m` to be optional with default `mle`, added `--no-verbose` and `--no-rescale` paired flags, made `--verbose` control classify progress output, and documented existing CLI defaults in help
- Moved the example `samples.csv` to `example/` and removed hardcoded paths
- Removed the unfinished `transcript.py` module
- Defaulted older `.data` files without a `mode` field to `mle` when plotting

## [1.1.0] - 2024-07-16
- Some big bugfixes
- phlame classify now errors out properly if it can't find the bam file
- Fixed issue with fromstring() deprecation throwing an error in newer versions of numpy
- Removed -t SP flag from bcftools mpileup, which creates an empty file in newer versions of bcftools


## [1.0.8] - 2024-04-16
- Moved samtools and bcftools commands into phlame counts, changed input of phlame counts to .bam file

## [1.0.7] - 2024-04-10
- Added mean coverage information into classify output

## [1.0.6] - 2024-03-28
- Fixed bug with specifying outgroups in makedb

## [1.0.5] - 2024-02-11
- Bugfix chain in mle version now gives None

## [1.0.4] - 2024-02-07
- Updated snakemakes and README

## [1.0.3] - 2024-02-07
- plot will still make a less informative plot when looking at a mle data file

## [1.0.2] - 2024-02-05
- Fixed .bam file input in classify
- Updated README

## [1.0.1] - 2024-02-03
- Updated README with installation instructions
- Added dependencies requirements to README
- Added a check for RaXML dependency

## [1.0.0] - 2024-02-03
- Basic tests passed
