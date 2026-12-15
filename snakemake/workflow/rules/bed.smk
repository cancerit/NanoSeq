rule bed_prep:
    input:
        baitset = config["baitset"],
        exclude_genome = config["exclude_genome"],
        exclude_genome_bed = config["exclude_genome_bed"]
    output:
        temp(multiext("results/{sample_id}/regions2exclude.bed",
            ".500.tmp", ".500.sorted.tmp", ".500.merge.tmp")),
        bed = temp("results/{sample_id}/regions2exclude.bed"),
        gz_bed = "results/{sample_id}/regions2exclude.bed.gz"
    singularity:
        config["cgpcavemanwrapper_sif"]
    resources:
        walltime = 60,
        mem_mb = 5000
    shell:
        r"""
        slopBed -i {input.baitset} -g {input.exclude_genome} -b 500 > {output.bed}.500.tmp

        sortBed -i {output.bed}.500.tmp > {output.bed}.500.sorted.tmp

        mergeBed -i {output.bed}.500.sorted.tmp > {output.bed}.500.merge.tmp

        subtractBed -a {input.exclude_genome_bed} -b {output.bed}.500.merge.tmp > {output.bed}

        bgzip --stdout {output.bed} > {output.gz_bed}
        """


