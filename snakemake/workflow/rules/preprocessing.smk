from helpers import helpers

samplesheet = helpers.parse_samplesheet(config["samplesheet"])

wildcard_constraints:
    # stops the wildcards crossing directory levels
    sample = "[^/.]+",
    lane = "[^/.]+"

def get_lane_path(wildcards):
    return samplesheet[wildcards.sample][wildcards.lane]

rule add_read_bundles:
    input:
        get_lane_path
    output:
        temp("results/{sample}/files/lanes/{lane}.rb.bam"),
    resources:
        mem_mb = config["mem_mb"]["add_read_bundles"],
    singularity:
        config["sif"]
    shell:
        """
        bamaddreadbundles --no-filter -I {input} -O {output}
        """


# QUESTION: should the temp() intermediates (lane_dupmark, merged_dupmark
# outputs) be CRAM or BAM? Space vs Time.
rule lane_dupmark:
    input:
        "results/{sample}/files/lanes/{lane}.rb.bam",
    output:
        temp("results/{sample}/files/lanes/{lane}.rb.dupmark.cram"),
    threads: config["threads"]["lane_dupmark"]
    resources:
        mem_mb = config["mem_mb"]["lane_dupmark"],
    singularity:
        config["sif"]
    shell:
        # output will have both samtools and biobambam optical duplicate tags
        # dt and od respectively...
        # -d is a guess for the optical duplicate distance.
        """
        samtools collate -@ {threads} -Ou {input} |
        samtools fixmate -um - - |
        samtools sort -@ {threads} -u - |
        samtools markdup -@ {threads} -d 100 -c --output-fmt CRAM,no_ref --barcode-tag RB - {output}
        """

def get_lanes_for_sample(wildcards):
    return expand("results/{sample}/files/lanes/{lane}.rb.dupmark.cram",
        sample = wildcards.sample,
        lane = samplesheet[wildcards.sample].keys())

rule merge_lanes:
    input:
        lanes = get_lanes_for_sample
    output:
        cram = "results/{sample}/files/{sample}.merged.cram",
        crai = "results/{sample}/files/{sample}.merged.cram.crai",
    params:
        # sort input paths before merging, as PCAP
        lanes = lambda wildcards, input: " ".join(sorted(input.lanes))
    threads: config["threads"]["merge_lanes"]
    resources:
        mem_mb = config["mem_mb"]["merge_lanes"],
    singularity:
        config["sif"]
    shell:
        # equivalent of PCAP merge in canpipe
        """
        samtools merge -f -@ {threads} --output-fmt CRAM,no_ref -o {output.cram} {params.lanes}
        samtools index -@ {threads} {output.cram} {output.crai}
        """

def check_if_sample_pre_merged(wildcards):
    if list(samplesheet[wildcards.sample].keys()) == ["-"]:
        return samplesheet[wildcards.sample]["-"]
    else:
        return f"results/{wildcards.sample}/files/{wildcards.sample}.merged.cram"

rule merged_dupmark:
    input:
        check_if_sample_pre_merged
    output:
        cram = "results/{sample}/files/{sample}.dupmark.cram",
        crai = "results/{sample}/files/{sample}.dupmark.cram.crai",
    threads: config["threads"]["merged_dupmark"]
    resources:
        mem_mb = config["mem_mb"]["merged_dupmark"],
    singularity:
        config["sif"]
    shell:
        # additive dupmarking to pick up any cross lane RB duplicates.
        # NOTE: collate/fixmate/sort may not be necessary.
        """
        samtools collate -@ {threads} -Ou {input} |
        samtools fixmate -um - - |
        samtools sort -@ {threads} -u - |
        samtools markdup -@ {threads} --output-fmt CRAM,no_ref --barcode-tag RB - {output.cram}
        samtools index -@ {threads} {output.cram} {output.crai}
        """

rule make_neat_cram:
    input:
        "results/{sample}/files/{sample}.dupmark.cram",
    output:
        cram = "results/{sample}/files/{sample}.neat.cram",
        crai = "results/{sample}/files/{sample}.neat.cram.crai",
    threads: config["threads"]["make_neat_cram"]
    resources:
        mem_mb = config["mem_mb"]["make_neat_cram"],
    singularity:
        config["sif"]
    shell:
        # require/exclude flags filter to single read in bundle,
        # and drops reads not necessary for neat cram output, reducing size
        """
        samtools view -@ {threads} --require-flags 2 --exclude-flags 3852 --with-header --cram --output-fmt-option no_ref -o {output.cram} {input}
        samtools index -@ {threads} {output.cram} {output.crai}
        """

