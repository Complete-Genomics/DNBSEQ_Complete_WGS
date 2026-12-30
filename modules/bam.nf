process mapq {
  
  cpus 5
  memory params.MEM1 + "g"
  clusterOptions = params.clusterOptions.replace('CPUS', cpus.toString()).replace('MEMORY', memory.toString()).replace('QUEUE', params.queue)
  
  input:
  tuple val(id), path(bam)

  output:
  tuple val(id), path("${id}.pf.mapqlt${params.pfmapq}.bam*")

  tag "$id"  
  publishDir "${params.outdir}/$id/align"

  script:
  def bam = bam.first()
  if (params.pfmapq != 0) {
  	"""
  	${params.BIN}samtools view -@ ${task.cpus} -b -q ${params.pfmapq} $bam -o ${id}.pf.mapqlt${params.pfmapq}.bam
  	${params.BIN}samtools index -@ ${task.cpus} ${id}.pf.mapqlt${params.pfmapq}.bam
  	"""
  } else {
	"""
	cp $bam ${id}.pf.mapqlt${params.pfmapq}.bam
	cp ${bam}.bai ${id}.pf.mapqlt${params.pfmapq}.bam.bai
	"""
  }
  stub:
  "touch ${id}.pf.mapqlt${params.pfmapq}.bam "
}


// samplesheet bams skip the aligner's markdup; --markdup_bam marks them here (see nextflow.config)
workflow WF_markdup_inputbam {
  take:
  ch_bam      // [id, lib, [bam, bai]]

  main:
  def mode = params.markdup_bam.toString()
  if (mode == 'auto') {
    ch_bam.join(dupMarked(ch_bam), by: [0, 1]).branch { id, lib, bam, marked ->
      done: marked == 'true'
        [id, lib, bam]
      todo: true
        [id, lib, bam]
    }.set { ch_md }
    ch_md.done.mix(markdup_inputbam(ch_md.todo)).set { ch_out }
  } else if (mode == 'true') {
    markdup_inputbam(ch_bam).set { ch_out }
  } else if (mode == 'false') {
    ch_out = ch_bam
  } else {
    exit 1, "Invalid --markdup_bam: ${mode} (expected false, auto or true)"
  }

  emit:
  ch_out
}

process dupMarked {
  cpus params.CPU0
  memory params.MEM0 + "g"
  clusterOptions = params.clusterOptions.replace('CPUS', cpus.toString()).replace('MEMORY', memory.toString()).replace('QUEUE', params.queue)

  input:
  tuple val(id), val(lib), path(bam)

  output:
  tuple val(id), val(lib), env(marked)

  tag "$id, $lib"

  script:
  def bam = bam.first()
  """
  # header only: a markdup tool leaves its @PG line (picard, gatk, biobambam2, sambamba, samtools, samblaster)
  if ${params.BIN}samtools view -H $bam | grep -qiE '^@PG.*(MarkDuplicates|markdup|bammarkduplicates|samblaster)'; then
      marked=true
  else
      marked=false
  fi
  echo "$bam duplicate-marked: \$marked" >&2
  """
  stub:
  "marked=false"
}

process markdup_inputbam {
  cpus params.cpu2
  memory params.markdup_memory
  clusterOptions = params.clusterOptions.replace('CPUS', cpus.toString()).replace('MEMORY', memory.toString()).replace('QUEUE', params.queue)

  input:
  tuple val(id), val(lib), path(bam)

  output:
  tuple val(id), val(lib), path("${id}.${lib}.input.${params.markdup}.bam*")

  tag "$id, $lib"
  publishDir "${params.outdir}/$id/align/", mode: 'link'

  // unlike markdup in align.nf, never removes the input: it is the user's own bam
  script:
  def bam = bam.first()
  def prefix = "${id}.${lib}.input.${params.markdup}"
  def cmd = ""
  if (params.markdup == "sambamba") {
    cmd = "${params.BIN}sambamba markdup -t ${task.cpus} --tmpdir /tmp $bam ${prefix}.bam"
  } else if (params.markdup == "picard") {
    cmd = "java -Xms${task.memory.giga}g -Xmx${task.memory.giga}g -jar ${params.SCRIPT}/picard/picard.jar MarkDuplicates I=$bam O=${prefix}.bam M=${prefix}.log TMP_DIR=/tmp"
  } else if (params.markdup == "biobambam2") {
    cmd = "${params.BIN}bammarkduplicates2 I=$bam O=${prefix}.bam M=${prefix}.log markthreads=${task.cpus}"
  } else if (params.markdup == "gatk4") {
    cmd = "${params.BIN}gatk MarkDuplicatesSpark --spark-master local[${task.cpus}] -I $bam -O ${prefix}.bam -M ${prefix}.log"
  } else {
    error "Invalid --markdup: ${params.markdup}"
  }
  """
  $cmd
  ${params.BIN}samtools index -@ ${task.cpus} ${prefix}.bam
  """
  stub:
  "touch ${id}.${lib}.input.${params.markdup}.bam ${id}.${lib}.input.${params.markdup}.bam.bai"
}
