// DSL2 lets us define reusable processes and call them from a workflow block
nextflow.enable.dsl = 2

// these are pipeline-level parameters the user can override from the command line
// e.g. --reads 'mydata/*_R{1,2}.fastq.gz' or --assembler spades
params.reads        = 'data/test/*_R{1,2}.fastq.gz'
params.outdir       = 'results'
params.assembler    = 'skesa'   // skesa or spades
params.trim_minlen  = 50
params.trim_q       = 20

process TRIM_BBDUK {
    // tag shows the sample name next to each task line in the log, easier to follow
    tag "${sample_id}"
    // label maps to the conda/container spec in nextflow.config so the right tool gets loaded
    label 'bbduk'

    // publishDir makes nextflow copies the output files into the defined path after each task finishes
    publishDir "${params.outdir}/trimmed", mode: 'copy'

    // tuple bundles sample_id with its reads so they travel together through the pipeline
    // val holds a plain value, path tells nextflow to stage the actual file into the work dir
    input:
    tuple val(sample_id), path(reads)

    // emit gives this output a name so downstream processes can reference it by name(e.g. TRIM_BBDUK.out.trimmed_reads)
    // the tuple val bundles the sample identifier(sample_id) and the paths as a single channel item. 
    output:
    tuple val(sample_id), path("${sample_id}.trimmed_R1.fastq.gz"), path("${sample_id}.trimmed_R2.fastq.gz"), emit: trimmed_reads

    script:
    """
    bbduk.sh \\
      in1=${reads[0]} in2=${reads[1]} \\
      out1=${sample_id}.trimmed_R1.fastq.gz \\
      out2=${sample_id}.trimmed_R2.fastq.gz \\
      qtrim=rl trimq=${params.trim_q} minlength=${params.trim_minlen}
    """
}

process ASSEMBLE_SKESA {
    tag "${sample_id}"
    label 'skesa'

    publishDir "${params.outdir}/assembly", mode: 'copy'

    // r1 and r2 are named separately here because skesa takes them as individual args
    // the r1 and r2 are the two file paths un[acked from the tuple from channel ported into this process.
    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.contigs.fasta"), emit: contigs

    script:
    """
    skesa \\
      --fastq ${r1},${r2} \\
      --contigs_out ${sample_id}.contigs.fasta
    """
}

process ASSEMBLE_SPADES {
    tag "${sample_id}"
    label 'spades'

    publishDir "${params.outdir}/assembly", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    output:
    tuple val(sample_id), path("${sample_id}.contigs.fasta"), emit: contigs

    script:
    """
    spades.py \\
      -1 ${r1} -2 ${r2} \\
      -o spades_${sample_id}

    cp spades_${sample_id}/contigs.fasta ${sample_id}.contigs.fasta
    """
}

process READ_STATS {
    tag "${sample_id}"
    label 'seqkit'

    publishDir "${params.outdir}/read_stats", mode: 'copy'

    input:
    tuple val(sample_id), path(r1), path(r2)

    // no sample_id needed in the output since it's baked into the filename
    output:
    path("${sample_id}.seqkit_stats.txt"), emit: stats

    script:
    """
    seqkit stats ${r1} ${r2} > ${sample_id}.seqkit_stats.txt
    """
}

// reuses the seqkit env already in the pipeline — runs stats on the assembled contigs
process ASSEMBLY_STATS {
    tag "${sample_id}"
    label 'seqkit'

    publishDir "${params.outdir}/assembly_stats", mode: 'copy'

    input:
    tuple val(sample_id), path(contigs)

    output:
    path("${sample_id}.assembly_stats.txt"), emit: report

    script:
    """
    seqkit stats -a ${contigs} > ${sample_id}.assembly_stats.txt
    """
}

workflow {
    // .fromFilePairs is a common factories(or built in methods)
    // fromFilePairs groups R1/R2 by the shared prefix (the sample ID) automatically
    // .map normalizes the sample_id to a plain string in case it picks up extra metadata
    ch_reads = Channel
        .fromFilePairs(params.reads, checkIfExists: true)
        .map { sample_id, reads -> tuple(sample_id.toString(), reads) }

    // sequential step 1: trim all reads first
    TRIM_BBDUK(ch_reads)

    // declaring variable that will be defined by the conditionals below: 
    def ch_contigs

    // same output channel can feed multiple processes; nextflow handles
    // the fan-out(or spreading apart from a central point) so our processes
    // ASSEMBLE and READ_STATS both receive a full copy of the data
    if (params.assembler == 'skesa') {
        ASSEMBLE_SKESA(TRIM_BBDUK.out.trimmed_reads)
        ch_contigs = ASSEMBLE_SKESA.out.contigs
    } else if (params.assembler == 'spades') {
        ASSEMBLE_SPADES(TRIM_BBDUK.out.trimmed_reads)
        ch_contigs = ASSEMBLE_SPADES.out.contigs
    } else {
        error "Unsupported --assembler '${params.assembler}'. Use 'skesa' or 'spades'."
    }

    // READ_STATS and ASSEMBLE_* both start as soon as TRIM_BBDUK finishes — this is
    // the parallel step; nextflow schedules them at the same time since they're independent
    READ_STATS(TRIM_BBDUK.out.trimmed_reads)

    // last sequential step - step 3: assembly stats only runs after assembly produces contigs
    ASSEMBLY_STATS(ch_contigs)
}
