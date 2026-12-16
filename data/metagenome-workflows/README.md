# Shotgun metagenomics tutorial inputs

The MetaPhlAn, HUMAnN, antiSMASH, GECCO and interval tables here contain synthetic records. The values illustrate input formats and analysis behavior. They were composed for the tutorials and were not produced by running the named tools. The MAG quality and CoverM tables are the synthetic fixtures shipped under tests/data/mag_io in the ThetaVerse source checkout. The paired FASTQ notebook constructs its own small fixture with placeholder bases.

In the `profile-handoff/` fixture, the MetaPhlAn columns are out of manifest order. The blank path for S02 indicates that no pathway report was supplied. S04 has a report with PATHWAY-B only. The zero for PATHWAY-A in the S05 file is explicit. Pathway abundance values in this fixture use RPK.
