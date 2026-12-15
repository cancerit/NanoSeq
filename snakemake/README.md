## Pipeline structure

The pipeline uses a directory structure similar to the [one recommended by the Snakemake project](https://snakemake.readthedocs.io/en/stable/snakefiles/deployment.html#distribution-and-reproducibility).

```
├── README.md
├── workflow
│   ├── rules (Snakemake rule files)
│   │   ├── nanoseq.smk
│   │   └── ...
│   ├── helpers (Python scripts used for Snakemake orchestration)
│   │   ├── helpers.py
│   │   └── ...
│   └── Snakefile
├── config
│   ├── config.yaml (pipeline configuration and parameters)
│   ├── samplesheet.tsv
│   └── sample_normals.tsv
└── results
```

## Input

### `config/samplesheet.tsv`

This file contains a list of all BAMs/CRAMs used by the project.

* `id` - The file ID
* `lane` - If a lane file, the index of the lane. If a sample file - i.e., you don't want the workflow to do lane-level preprocessing - a dash character (`-`)
* `path` - Path to the file

For example:

```
id   lane    path
PD1111x     -       /path/to/PD1111x.cram
PD1111y     1       /path/to/PD1111y#1.cram
PD1111y     2       /path/to/PD1111y#2.cram
[...]
```

In the example above, PD1111x is provided as a sample CRAM. PD1111y is provided as two lane CRAMs, which the workflow preprocesses and merges first.

### `config/sample_normals.tsv`

This file contains a mapping between samples and their corresponding normals.

* `sample_id` - The sample ID. Has to match an ID from the samplesheet
* `normal_id` - The normal ID. Has to match an ID from the samplesheet. Can be the same as the `sample_id`
* `neat` - `1` to process the normal into a neat CRAM, `0` otherwise.

For example:

```
sample_id   normal_id   neat
PD1111x     PD1111x     1
PD1111y     PD9999b     0
PD1111z     PD1111x     1
```

In the example above, 

1. PD1111x is paired with a neat CRAM created from its own sample file
2. PD1111y is paired with PD9999b. The file provided in the samplesheet is used
3. PD1111z is paired with a neat CRAM created from PD1111x's sample file

### `config/config.yaml`

This file is used to provide input files and parameters to the pipeline.

#### Workflow input files

* `samplesheet` - Path to `samplesheet.tsv` 
* `sample_normals` - Path to `sample_normals.tsv`

#### Resources

* `sif` - The main Nanoseq image. Designed to use 4.0.0 (beta1, at the time of writing)
* `dsa_sif` - Nanoseq DSA image
* `cgpcavemanwrapper_sif` - cgpCaVEManWrapper image. Used for BED file processing

#### Reference files

* `reference` - The FASTA reference file for the species and build
* `snp_bed`
* `noise_bed`
* `trinuc_freqs` - The trinucleotide frequency Targeted Nanoseq file
* `baitset` - BED baitset file
* `exclude_genome` - The Targeted Nanoseq `bedtools slop` genome file. Used for generating the `--excludeBED` parameter
* `exclude_genome_bed` - The Targeted Nanoseq genome BED file. Used for generating the `--excludeBED` parameter

### Nanoseq parameters and pipeline resources

The config file includes a granular breakdown of the various parameters for each `runNanoSeq.py` step. The template config includes brief explanations of each parameter.

At the end of the config is a list of the thread and memory resources requested by some of the jobs. `mem_mb` is given in *megabytes* - this can be tweaked depending on the requirements of your project.

## Setting up Snakemake

> If you are using the Sanger farm, you can load Snakemake with `module load snakemake` and skip to the **Running the workflow** section.

If you are not using the Sanger farm and have **Python 3.11 or newer**, install Snakemake into a Python virtual environment like this:

```
python -m venv venv
source venv/bin/activate
pip install snakemake
```

To run the pipeline using a job execution system like Slurm or LSF, find the appropriate executor plugin in the [Snakemake plugin catalogue](https://snakemake.github.io/snakemake-plugin-catalog/index.html) (in the left hand side bar) and install it. The plugin page for your executor will provide additional instructions.

If you have **Python 3.10 or older**, you can install the older Snakemake 7 version like this:

```
pip install pulp==2.7.0 snakemake
```

Old versions of Snakemake use executor *profiles* instead of plugins. Find the appropriate profile for your system [here](https://github.com/snakemake-profiles/doc). The page for your profile will provide additional instructions.

## Running the workflow

> **Note:** You can add the `--dry-run` argument to any of the Snakemake commands below to simulate a run without actually executing any jobs. This will show you which rules the pipeline will run, the files each step will create, and flag up some input errors.

> **Note:** The pipeline may run for a long period of time. To prevent the Snakemake process from being killed accidentally, you may want to run Snakemake in one of several ways:
>
> 1. Use a terminal multiplexer such as [tmux](https://github.com/tmux/tmux/wiki) or [GNU screen](https://www.gnu.org/software/screen/). You will be able to *detach* from the session, allowing the pipeline to keep running in the background.
> 2. If you have access to a job execution system like Slurm or LSF, you can submit the Snakemake command itself as a job to a queue with an appropriate run time limit.

For users of the **Sanger farm**, a Sanger profile is provided with appropriate default arguments. You can run the entire workflow as follows, replacing the `jobs` argument with whatever number of jobs you're happy for Snakemake to submit at the same time.

```
module load snakemake

snakemake --workflow-profile profiles/sanger --jobs 500
```

If you are not using the Sanger farm, you'll need to set options appropriate to your compute environment. You will need to ensure `singularity` is available in the terminal session where you run Snakemake, bind any necessary filesystems to the Singularity containers, and enable the executor you installed earlier.

If you're using **Snakemake 8 or 9** you may run the workflow like this:

```
snakemake --executor [executor name] --use-singularity --singularity-args "--bind /mnt/scratch:/mnt/scratch" --retries 2 --latency-wait 120 --jobs 500
```
