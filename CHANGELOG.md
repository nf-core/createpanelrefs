# nf-core/createpanelrefs: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased](https://github.com/nf-core/createpanelrefs/tree/dev) - dev

### `Added`

- [#114](https://github.com/nf-core/createpanelrefs/pull/114) - Add `--references` datasheet input
- [#114](https://github.com/nf-core/createpanelrefs/pull/114) - Add `--assay` to read target files from an assay datasheet YAML

### `Changed`

- [#108](https://github.com/nf-core/createpanelrefs/pull/108) - Back to dev
- [#113](https://github.com/nf-core/createpanelrefs/pull/113) - Update nf-schema to 3.0.0
- [#114](https://github.com/nf-core/createpanelrefs/pull/114) - Update nf-schema to 3.1.0
- [#115](https://github.com/nf-core/createpanelrefs/pull/115) - Update all nf-core modules
- [#116](https://github.com/nf-core/createpanelrefs/pull/116) - Template update for nf-core/tools v4.2.2
- [#117](https://github.com/nf-core/createpanelrefs/pull/117) - `--tools` is now case-insensitive
- [#117](https://github.com/nf-core/createpanelrefs/pull/117) - Bump nft-utils to 2.0.1
- [#118](https://github.com/nf-core/createpanelrefs/pull/118) - Declare pipeline params in a typed params block

### `Fixed`

### `Parameters`

- [#118](https://github.com/nf-core/createpanelrefs/pull/118) - Reference parameters accept `false` to skip the `--genome` file

| Params                         | Status |
| ------------------------------ | ------ |
| `--assay`                      | Added  |
| `--references`                 | Added  |
| `--references_base_path`       | Added  |
| `--references_datasheets_path` | Added  |

### `Dependencies` - modules

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| samtools   | 1.24        | 1.25        |
| - htslib   | 1.24        | 1.25        |

### `Dependencies` - Nextflow plugins

| Dependency    | Old version | New version |
| ------------- | ----------- | ----------- |
| nf-core-utils | 0.7.0       | 0.8.0       |
| nf-schema     | 2.7.2       | 3.1.0       |

### `Deprecated`

## [1.1.0](https://github.com/nf-core/createpanelrefs/releases/tag/1.1.0) - Abisko

Abisko National Park is a national park in Swedish Lapland, near the Norwegian border.

### `Added`

- [#91](https://github.com/nf-core/createpanelrefs/pull/91) - Add AGENTS.md file with nf-core agent instructions
- [#102](https://github.com/nf-core/createpanelrefs/pull/102) - Add metro map made with nf-metro
- [#103](https://github.com/nf-core/createpanelrefs/pull/103) - Add `--cnvkit_method` to set the CNVkit batch sequencing method
- [#104](https://github.com/nf-core/createpanelrefs/pull/104) - Add `--cnvkit_annotate` to label CNVkit target regions with gene names
- [#105](https://github.com/nf-core/createpanelrefs/pull/105) - Add `--gens_mosdepth_fast_mode` to toggle mosdepth `--fast-mode` for long-read GENS panels of normals

### `Changed`

- [#90](https://github.com/nf-core/createpanelrefs/pull/90) - Back to dev
- [#92](https://github.com/nf-core/createpanelrefs/pull/92) - Template update for nf-core/tools v4.0.3
- [#95](https://github.com/nf-core/createpanelrefs/pull/95) - Template update for nf-core/tools v4.1.0
- [#95](https://github.com/nf-core/createpanelrefs/pull/95) - Update all modules
- [#96](https://github.com/nf-core/createpanelrefs/pull/96) - Template update for nf-core/tools v4.1.0 (re-sync)
- [#99](https://github.com/nf-core/createpanelrefs/pull/99) - Template update for nf-core/tools v4.2.1
- [#99](https://github.com/nf-core/createpanelrefs/pull/99) - Update nft-utils to 1.2.1
- [#100](https://github.com/nf-core/createpanelrefs/pull/100) - Update all modules
- [#101](https://github.com/nf-core/createpanelrefs/pull/101) - Prepare release 1.1.0
- [#106](https://github.com/nf-core/createpanelrefs/pull/106) - Format pipeline Nextflow code and configs with `nextflow lint -format -harshil-alignment`
- [#107](https://github.com/nf-core/createpanelrefs/pull/107) - Update nf-core-utils to 0.7.0, use `paramsSummaryMultiqc`, `methodsDescriptionText` and `citationsOnTheFly` from the plugin, build tool citations from module `meta.yml`, patch module `meta.yml` files with `publication` blocks (`cnvkit`, `gatk4`, `mosdepth`, `multiqc`, `samtools`) and missing tool entries (`gzip` entry, `pigz` homepage)

### `Fixed`

- [#107](https://github.com/nf-core/createpanelrefs/pull/107) - Pin nf-schema in the AWS full test Platform config, so the injected `plugins` block does not load nf-schema 3.x
- [#109](https://github.com/nf-core/createpanelrefs/pull/109) - Remove the nallo mention from the `--gens_mosdepth_fast_mode` docs
- [#110](https://github.com/nf-core/createpanelrefs/pull/110) - List the gatk4 package split (`gatk4-lite`, `gatk4-main`) and the `gcnvkernel` removal in the modules dependency table
- [#111](https://github.com/nf-core/createpanelrefs/pull/111) - Run the GENS tests as the calling user instead of root
- [#112](https://github.com/nf-core/createpanelrefs/pull/112) - Mount `/etc/passwd` and `/etc/group` for `GATK4_CREATEREADCOUNTPANELOFNORMALS` in the GENS tests, so the user exists in the container

### `Parameters`

| Params                    | Status |
| ------------------------- | ------ |
| `cnvkit_annotate`         | New    |
| `cnvkit_method`           | New    |
| `gens_mosdepth_fast_mode` | New    |

### `Dependencies` - modules

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| cnvkit     | 0.9.12      | 0.9.14      |
| - htslib   | 1.21        | 1.24        |
| - samtools | 1.21        | 1.24        |
| gatk4      | 4.6.2.0     |             |
| gatk4-lite |             | 4.7.0.0     |
| - python   |             | 3.12.11     |
| gatk4-main |             | 4.7.0.0     |
| gcnvkernel | 0.9         |             |
| samtools   | 1.23.1      | 1.24        |
| - htslib   | 1.23.1      | 1.24        |

### `Dependencies` - Nextflow plugins

| Dependency    | Old version | New version |
| ------------- | ----------- | ----------- |
| nf-core-utils | 0.5.0       | 0.7.0       |

## [1.0.0](https://github.com/nf-core/createpanelrefs/releases/tag/1.0.0) - Hell's Gate

Hell's Gate National Park is a national park situated near Lake Naivasha in Kenya.
Initial release of nf-core/createpanelrefs, created with the [nf-core](https://nf-co.re/) template.

### `Added`

- [#5](https://github.com/nf-core/createpanelrefs/pull/5) - `CNVKIT` can be used to create a PON
- [#5](https://github.com/nf-core/createpanelrefs/pull/5) - Usage of nf-validation
- [#5](https://github.com/nf-core/createpanelrefs/pull/5) - Usage of nf-test
- [#8](https://github.com/nf-core/createpanelrefs/pull/8) - `Mutect2` can be used to create a PON
- [#10](https://github.com/nf-core/createpanelrefs/pull/10) - `GATK germlinecnvcaller` can be used to create a PON
- [#17](https://github.com/nf-core/createpanelrefs/pull/17) - `GENS` can be used to create a PON
- [#50](https://github.com/nf-core/createpanelrefs/pull/50) - Add auto creation of interval_list file from gens, and bed file for mutect2
- [#62](https://github.com/nf-core/createpanelrefs/pull/62) - Add megatests
- [#78](https://github.com/nf-core/createpanelrefs/pull/78) - Add `mutect2_intervals_num` params
- [#83](https://github.com/nf-core/createpanelrefs/pull/83) - Created a local `cnvkit_pon` subworkflow encapsulating CRAM-to-BAM conversion + PON generation

### `Changed`

- [#19](https://github.com/nf-core/createpanelrefs/pull/19) - Updates germlinecnvcaller subworkflow to handle exome samples
- [#24](https://github.com/nf-core/createpanelrefs/pull/24) - Updates germlinecnvcaller and gens subworkflows to use custom names for panel of normals.
- [#24](https://github.com/nf-core/createpanelrefs/pull/24) - Updates germlinecnvcaller subworkflow to use mappability and segmental duplications track
- [#28](https://github.com/nf-core/createpanelrefs/pull/28) - Updates default args for gens subworkflow and made the parameters available from the command line.
- [#31](https://github.com/nf-core/createpanelrefs/pull/31) - Publish interval_list file from gens subworkflow by default.
- [#35](https://github.com/nf-core/createpanelrefs/pull/35) - Improve pipeline level tests
- [#35](https://github.com/nf-core/createpanelrefs/pull/35) - Template update for nf-core/tools v3.0.2
- [#48](https://github.com/nf-core/createpanelrefs/pull/48) - Improve CI (early failure + automatic nf-test shards + [RunsOn](https://runs-on.com/))
- [#49](https://github.com/nf-core/createpanelrefs/pull/49) - Improve CI (Test Mutect2 with CRAM + better usage of test references)
- [#49](https://github.com/nf-core/createpanelrefs/pull/49) - Move all parameters in the schema that are references in the references section
- [#50](https://github.com/nf-core/createpanelrefs/pull/50) - Heavy refactoring of the pipeline
- [#50](https://github.com/nf-core/createpanelrefs/pull/50) - Improve references related files handling
- [#52](https://github.com/nf-core/createpanelrefs/pull/52) - Template update for nf-core/tools v3.2.1
- [#54](https://github.com/nf-core/createpanelrefs/pull/54) - Template update for nf-core/tools v3.3.1
- [#54](https://github.com/nf-core/createpanelrefs/pull/54) - Update nft-utils to 0.0.4
- [#55](https://github.com/nf-core/createpanelrefs/pull/55) - Prepare relase 1.0.0
- [#63](https://github.com/nf-core/createpanelrefs/pull/63) - Template update for nf-core/tools v3.5.0dev
- [#66](https://github.com/nf-core/createpanelrefs/pull/66) - Update `GENS` to allow for creating a long-read PON
- [#69](https://github.com/nf-core/createpanelrefs/pull/69) - Replace `CAT_CAT` by `FIND_CONCATENATE`
- [#69](https://github.com/nf-core/createpanelrefs/pull/69) - Update all dependencies (modules, subworfklows and plugins)
- [#74](https://github.com/nf-core/createpanelrefs/pull/74) - Update all modules to work with singularity and apptainer
- [#76](https://github.com/nf-core/createpanelrefs/pull/76) - Template update for nf-core/tools v4.0.1
- [#78](https://github.com/nf-core/createpanelrefs/pull/78) - Add intervals for Mutect2 in PON creation
- [#78](https://github.com/nf-core/createpanelrefs/pull/78) - Update MultiQC
- [#79](https://github.com/nf-core/createpanelrefs/pull/79) - Extract alignment indexing into a dedicated `prepare_alignment` subworkflow used across all tools
- [#80](https://github.com/nf-core/createpanelrefs/pull/80) - Update all modules/subworkflows to latest
- [#81](https://github.com/nf-core/createpanelrefs/pull/81) - Refactored tools handling to use a centralized `defineToolsList()` function, aligned with the pattern used in nf-core/rnavar and nf-core/seqinspector
- [#83](https://github.com/nf-core/createpanelrefs/pull/83) - Fixed `gens_pon` bug where `ch_readcounts_out` was initialized but never assigned
- [#83](https://github.com/nf-core/createpanelrefs/pull/83) - Normalized `take:` parameter names to `ch_` prefix and emit names to snake_case across all local subworkflows
- [#83](https://github.com/nf-core/createpanelrefs/pull/83) - Removed all `.set` operators
- [#83](https://github.com/nf-core/createpanelrefs/pull/83) - Removed time requirements for Mutect2 as intervals usage is now possible via [#78](https://github.com/nf-core/createpanelrefs/pull/78)
- [#83](https://github.com/nf-core/createpanelrefs/pull/83) - Simplified `prepare_alignment` subworkflow usage
- [#84](https://github.com/nf-core/createpanelrefs/pull/84) - Removed `ext.when` from `germlinecnvcaller_cohort` config and moved conditional logic into the subworkflow via channel filtering
- [#85](https://github.com/nf-core/createpanelrefs/pull/85) - Refactored `prepare_genome` subworkflow to consolidate reference file channel creation
- [#85](https://github.com/nf-core/createpanelrefs/pull/85) - Update documentation
- [#85](https://github.com/nf-core/createpanelrefs/pull/85) - Update minimum Nextflow version from 25.10.4 to 26.04.0
- [#85](https://github.com/nf-core/createpanelrefs/pull/85) - Workflow outputs for all files
- [#88](https://github.com/nf-core/createpanelrefs/pull/88) - Added default values for `cnvkit_pon_name`, `gens_pon_name`, `gcnv_model_name` and `mutect2_pon_name`, warn when they are unchanged, err when null.
- [#88](https://github.com/nf-core/createpanelrefs/pull/88) - Remove all nf-core utils subworkflows in favor of the nf-core-utils plugin
- [#88](https://github.com/nf-core/createpanelrefs/pull/88) - Update nf-core-utils to 0.5.0 and nf-schema to 2.7.2

### `Fixed`

- [#50](https://github.com/nf-core/createpanelrefs/pull/50) - Fix mutect2 that wasn't working without a bed file
- [#53](https://github.com/nf-core/createpanelrefs/pull/53) - Minor syntax fixes due to [#50](https://github.com/nf-core/createpanelrefs/pull/50)
- [#54](https://github.com/nf-core/createpanelrefs/pull/54) - Fix name for `_mqc_versions.yml` file
- [#56](https://github.com/nf-core/createpanelrefs/pull/56) - Fix gcnv interval list
- [#57](https://github.com/nf-core/createpanelrefs/pull/57) - Fix missing documentation for GATK Mutect2 and GENS
- [#57](https://github.com/nf-core/createpanelrefs/pull/57) - Improve syntax in `assets/schema_input.json` file, from @nvnieuwk in [#46](https://github.com/nf-core/createpanelrefs/pull/46)
- [#70](https://github.com/nf-core/createpanelrefs/pull/70) - Fix CI issues with conda
- [#71](https://github.com/nf-core/createpanelrefs/pull/71) - Fix time resource requirement
- [#72](https://github.com/nf-core/createpanelrefs/pull/72) - Adjust time resource requirement for MUTECT2
- [#73](https://github.com/nf-core/createpanelrefs/pull/73) - More time for Mutect2
- [#82](https://github.com/nf-core/createpanelrefs/pull/82) - Fix schema requiring `mutect2_pon_name` even when not running mutect2; replaced with runtime validation
- [#83](https://github.com/nf-core/createpanelrefs/pull/83) - Fixed `gens_pon` bug where `ch_readcounts_out` was initialized but never assigned

### `Dependencies` - modules

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| cnvkit     |             | 0.9.12      |
| - htslib   |             | 1.21        |
| - samtools |             | 1.21        |
| gatk4      |             | 4.6.2.0     |
| gawk       |             | 5.3.1       |
| mosdepth   |             | 0.3.14      |
| - htslib   |             | 1.23.1      |
| multiqc    |             | 1.35        |
| samtools   |             | 1.23.1      |
| - htslib   |             | 1.23.1      |

### `Dependencies` - Nextflow plugins

| Dependency    | Old version | New version |
| ------------- | ----------- | ----------- |
| nf-core-utils |             | 0.5.0       |
| nf-schema     |             | 2.7.2       |

### `Deprecated`
