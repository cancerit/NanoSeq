from helpers import helpers

samplesheet = helpers.parse_samplesheet(config["samplesheet"])

def get_sample_path(wildcards):
    return f"results/{wildcards.sample}/files/{wildcards.sample}.dupmark.cram"

def get_normal_path(wildcards):
    sn = helpers.get_sample_normals(config["sample_normals"])
    normal_id, neat = sn[wildcards.sample]
    if neat:
        return f"results/{normal_id}/files/{normal_id}.neat.cram"
    else:
        try:
            return samplesheet[normal_id]["-"]
        except KeyError:
            return f"results/{normal_id}/files/{normal_id}.dupmark.cram"

rule nanoseq_efficiency:
    input:
        ref = config["reference"],
        baitset = config["baitset"],
        neat = "results/{sample}/files/{sample}.neat.cram",
        duplex = "results/{sample}/files/{sample}.merged.cram"
    output:
        "results/{sample}/nanoseq_efficiency.tsv"
    singularity:
        config['sif']
    resources:
        walltime = 60,
        mem_mb = 8000
    threads: 2
    shell:
        r"""
        # -out argument is a prefix rather than a filename
        OUT="{output}"
        OUT=${{OUT%.tsv}}

        efficiency_nanoseq.pl \
            -threads {threads} \
            -dedup {input.neat} \
            -duplex {input.duplex} \
            -ref {input.ref} \
            -panel {input.baitset} \
            -out "${{OUT}}"
        """

rule targeted_nanoseq_cov:
    input:
        ref = config["reference"],
        normal = get_normal_path,
        sample = get_sample_path
    output:
        "results/{sample}/tmpNanoSeq/cov/nfiles",
        out_dir = directory("results/{sample}/tmpNanoSeq/cov")
    params:
        min_mapq = config["min_mapq"],
        cov_larger = config["cov_larger"]
    singularity:
        config['sif']
    resources:
        walltime = 1000,
        mem_mb = 10000
    threads: config["nanoseq_threads"]
    shell:
        r"""
        mkdir -p {output.out_dir}

        runNanoSeq.py \
            -t {threads} \
            -A {input.normal} \
            -B {input.sample} \
            -R {input.ref} \
            --out "results/{wildcards.sample}" \
            cov \
            -Q {params.min_mapq} \
            --larger {params.cov_larger}

        runNanoSeq.py --version > {output.out_dir}/../nanoseq.version
        """

rule targeted_nanoseq_part:
    input:
        ref = config["reference"],
        normal = get_normal_path,
        sample = get_sample_path,
        working_dir = "results/{sample}/tmpNanoSeq/cov",
        exclude_regions = "results/{sample}/regions2exclude.bed.gz"
    output:
        "results/{sample}/tmpNanoSeq/part/1.done",
        out_dir = directory("results/{sample}/tmpNanoSeq/part"),
    params:
        threads = config["nanoseq_threads"]
    singularity:
        config["sif"]
    resources:
        walltime = 60,
        mem_mb = 10000
    shell:
        r"""
        mkdir -p {output.out_dir}

        runNanoSeq.py \
            -A {input.normal} \
            -B {input.sample} \
            -R {input.ref} \
            --out results/{wildcards.sample} \
            part \
            -n {params.threads} \
            --excludeBED {input.exclude_regions}
        """

rule targeted_nanoseq_dsa:
    input:
        ref = config["reference"],
        snp_bed = config["snp_bed"],
        noise_bed = config["noise_bed"],
        normal = get_normal_path,
        sample = get_sample_path,
        part = "results/{sample}/tmpNanoSeq/part/1.done"
    output:
        "results/{sample}/tmpNanoSeq/dsa/nfiles",
        out_dir = directory("results/{sample}/tmpNanoSeq/dsa")
    params:
        threads = config["nanoseq_threads"],
        min_duplex_depth = config["min_duplex_depth"],
        min_base_qual = config["min_base_qual"]
    singularity:
        config["dsa_sif"]
    resources:
        walltime = 300,
        mem_mb = 50000
    threads: config["nanoseq_threads"]
    shell:
        r"""
        mkdir -p {output.out_dir}

        run_dsa.py \
            -A {input.normal} \
            -B {input.sample} \
            -R {input.ref} \
            --out results/{wildcards.sample} \
            -t {params.threads} \
            -d {params.min_duplex_depth} \
            -q {params.min_base_qual} \
            -C {input.snp_bed} \
            -D {input.noise_bed}
        """

rule targeted_nanoseq_var:
    input:
        ref = config["reference"],
        normal = get_normal_path,
        sample = get_sample_path,
        dsa = "results/{sample}/tmpNanoSeq/dsa/nfiles"
    output:
        "results/{sample}/tmpNanoSeq/var/nfiles",
        out_dir = directory("results/{sample}/tmpNanoSeq/var"),
    params:
        min_as_xs = config["min_as_xs"],
        min_match_reads_per_strand = config["min_match_reads_per_strand"],
        frac_clips = config["frac_clips"],
        min_duplex_depth = config["min_duplex_depth"],
        frac_consensus = config["frac_consensus"],
        frac_indel = config["frac_indel"],
        min_cycle = config["min_cycle"],
        max_mismatch = config["max_mismatch"],
        min_proper_pair = config["min_proper_pair"],
        con_base_qual = config["con_base_qual"],
        read_length = config["read_length"],
        max_vaf = config["max_vaf"],
        max_cycle = config["max_cycle"],
        min_cov = config["min_cov"],
    singularity:
        config["sif"]
    resources:
        walltime = 120,
        mem_mb = 32000
    threads: config["nanoseq_threads"]
    shell:
        r"""
        mkdir -p {output.out_dir}

        runNanoSeq.py \
            -A {input.normal} \
            -B {input.sample} \
            -R {input.ref} \
            -t {threads} \
            --out results/{wildcards.sample} \
            var \
                -a {params.min_as_xs} \
                -b {params.min_match_reads_per_strand} \
                -c {params.frac_clips} \
                -d {params.min_duplex_depth} \
                -f {params.frac_consensus} \
                -i {params.frac_indel} \
                -m {params.min_cycle} \
                -n {params.max_mismatch} \
                -p {params.min_proper_pair} \
                -q {params.con_base_qual} \
                -r {params.read_length} \
                -v {params.max_vaf} \
                -x {params.max_cycle} \
                -z {params.min_cov}
        """

# NOTE: Potentially redundant, at least for newer versions of NanoSeq
rule cram_to_bam:
    input:
        ref = config["reference"],
        normal = get_normal_path
    output:
        "results/{sample}/tmpNanoSeq/tmp.bam"
    resources:
        walltime = 30,
        mem_mb = 8000
    threads: 1
    shell:
        r"""
        if [[ {input.normal} =~ .bam$ ]]; then
            ln -s {input.normal} {output}
            ln -s {input.normal}.bai {output}.bai
        else
            samtools view --threads {threads} -b -T {input.ref} -o {output} {input.normal}
            samtools index {output}
        fi
        """

rule targeted_nanoseq_indel:
    input:
        ref = config["reference"],
        normal = get_normal_path,
        sample = get_sample_path,
        dsa = "results/{sample}/tmpNanoSeq/dsa/nfiles",
    output:
        "results/{sample}/tmpNanoSeq/indel/nfiles",
        out_dir = directory("results/{sample}/tmpNanoSeq/indel/")
    params:
        min_duplex_length = config["min_duplex_length"],
        id_excess_3_trim = config["id_excess_3_trim"],
        id_excess_5_trim = config["id_excess_5_trim"],
        min_cov = config["min_cov"],
        max_vaf = config["max_vaf"],
        min_as_xs = config["min_as_xs"],
        frac_clips = config["frac_clips"],
    singularity:
        config["sif"]
    resources:
        walltime = 120,
        mem_mb = 32000
    threads: config["nanoseq_threads"]
    shell:
        r"""
        mkdir -p {output.out_dir}

        runNanoSeq.py \
            -A {input.normal} \
            -B {input.sample} \
            -R {input.ref} \
            -t {threads} \
            --out results/{wildcards.sample} \
            indel \
                --rb {params.min_duplex_length} \
                --t3 {params.id_excess_3_trim} \
                --t5 {params.id_excess_5_trim} \
                -z {params.min_cov} \
                -v {params.max_vaf} \
                -a {params.min_as_xs} \
                -c {params.frac_clips} \
                -s {wildcards.sample}
        """

rule targeted_nanoseq_post:
    input:
        ref = config["reference"],
        trinuc = config["trinuc_freqs"],
        normal = get_normal_path,
        sample = get_sample_path,
        indel = "results/{sample}/tmpNanoSeq/indel/nfiles",
        var = "results/{sample}/tmpNanoSeq/var/nfiles"
    output:
        "results/{sample}/tmpNanoSeq/post/1.done",
        "results/{sample}/tmpNanoSeq/post/discardedvariants.csv",
        norm_id = "results/{sample}/tmpNanoSeq/post/normal_id.txt",
        out_dir = directory("results/{sample}/tmpNanoSeq/post")
    singularity:
        config["sif"]
    resources:
        walltime = 60,
        mem_mb = 16000
    threads: 4 # follows the number of threads in canPipe
    shell:
        r"""
        mkdir -p {output.out_dir}

        NORMAL="{input.normal}"
        NORMAL=$(basename --suffix=.bam ${{NORMAL%.*}})

        echo $NORMAL > {output.norm_id}

        runNanoSeq.py \
            -A {input.normal} \
            -B {input.sample} \
            -R {input.ref} \
            -t {threads} \
            --out results/{wildcards.sample} \
            post \
                --name {wildcards.sample}_vs_$NORMAL \
                --triNuc {input.trinuc}
        """

rule targeted_nanoseq_disvar:
    input:
        ref = config["reference"],
        norm_id = "results/{sample}/tmpNanoSeq/post/normal_id.txt",
        csv = "results/{sample}/tmpNanoSeq/post/discardedvariants.csv"
    output:
        vcf = "results/{sample}/tmpNanoSeq/post/discardedvariants.vcf",
        vcf_gz = "results/{sample}/tmpNanoSeq/post/discardedvariants.vcf.gz"
    singularity:
        config["sif"]
    resources:
        walltime = 60,
        mem_mb = 8000
    threads: 1
    shell:
        r"""
        post_process_discarded_variants.pl {input.csv} {input.ref} > {output.vcf}

        bcftools sort -Oz {output.vcf} -o {output.vcf_gz}

        bcftools index -t {output.vcf_gz}
        """
