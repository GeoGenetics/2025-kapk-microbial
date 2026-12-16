nextflow.enable.dsl=2
params.start = 'assigned'
params.inputs = null
params.outdir = 'section5-output'

process PREPARE {
    tag "$id"
    cpus 8
    input:
    tuple val(id), path(lanes)
    output:
    tuple val(id), path("${id}.R1.fq.gz"), path("${id}.R2.fq.gz")
    script:
    """
    prepare.sh $id
    """
    stub:
    """
    touch ${id}.R1.fq.gz ${id}.R2.fq.gz
    """
}
process ASSEMBLE {
    tag "$arm"
    cpus 24
    publishDir path: { "${params.outdir}/${arm}/assembly" }, mode:'copy'
    input:
    tuple val(arm), path(reads)
    path settings
    output:
    tuple val(arm), path('assembly/final.contigs.fa')
    path 'assembly/options.json'
    script:
    """
    assemble.sh $arm
    """
    stub:
    """
    mkdir assembly && touch assembly/final.contigs.fa assembly/options.json
    """
}
process REFERENCE {
    tag "$arm"
    input:
    tuple val(arm), path(contigs)
    output:
    tuple val(arm), path('target.fa')
    script:
    """
    select.sh $arm '$contigs'
    """
    stub:
    """
    touch target.fa
    """
}
process INDEX {
    cpus 8
    input:
    path contigs
    output:
    path 'idx'
    script:
    '''
    set -euo pipefail
    mkdir idx
    bowtie2-build --threads 8 "$contigs" idx/ref
    awk '/^>/{if(n>m)m=n;n=0;next}{n+=length} END{print (n>m?n:m)}' "$contigs" > idx/span
    '''.replace('$contigs',contigs.toString())
    stub:
    """
    mkdir idx && touch idx/span
    """
}
process MAP {
    tag "$id.$part"
    cpus 10
    input:
    tuple val(id),path(r1),path(r2),val(part),val(skip),val(count)
    path idx
    output:
    tuple val(id), path("part.*.bam")
    script:
    """
    map.sh $id $part $skip $count
    """
    stub:
    """
    touch part.${part}.bam
    """
}
process GATHER {
    tag "$id"
    cpus 4
    input:
    tuple val(id),path(chunks)
    output:
    tuple val(id),path("${id}.bam"),path("${id}.bam.bai"),emit: primary
    tuple val(id),path("${id}.placements.bam"),emit: places
    script:
    """
    gather.sh $id
    """
    stub:
    """
    touch ${id}.bam ${id}.bam.bai ${id}.placements.bam
    """
}
process BIN {
    executor 'slurm'
    clusterOptions '--gres=gpu:a100:1'
    cpus 16
    memory '180 GB'
    input:
    path assembly
    path bams
    path indices
    path target
    output:
    path 'confirmed.fa'
    path 'bins/bin_confidence.tsv'
    script:
    """
    bin.sh '$assembly'
    """
    stub:
    """
    mkdir -p bins && touch confirmed.fa bins/bin_confidence.tsv
    """
}
process WEIGHT {
    tag "$id"
    cpus 8
    input:
    tuple val(id),path(placements)
    path target
    path selector
    path auditor
    output:
    path "${id}.bam"
    path "${id}.excluded.tsv"
    script:
    """
    weight.sh $id
    """
    stub:
    """
    touch ${id}.bam ${id}.excluded.tsv
    """
}
process POLISH {
    tag "$arm"
    cpus 16
    publishDir path: { "${params.outdir}/${arm}" }, mode:'copy'
    input:
    tuple val(arm),path('target.fa'),path(bams)
    path source
    output:
    tuple val(arm),path('callable.fa')
    path 'annotation.fa'
    path 'recovered.tsv'
    path 'assembly_retained.tsv'
    path 'strict.fa', optional: true
    path 'mixed_library_recovery.tsv', optional: true
    path 'summary.tsv'
    path 'sha256.txt'
    script:
    """
    g++ -O2 -std=c++17 recover.cpp -o recover
    polish.sh $arm
    if [[ "$arm" == U && -e mixed_library_recovery.tsv ]] && grep -q '^cf3b6c555152a6951f300fc01e4b811daa3729f3e688290f9d2e50b0a73a8d23  callable.fa' sha256.txt; then
        check.sh U_review target.fa callable.fa
    else
        check.sh $arm target.fa callable.fa
    fi
    """
    stub:
    """
    touch callable.fa annotation.fa recovered.tsv assembly_retained.tsv summary.tsv sha256.txt
    """
}
// Screen missing regions without altering the two frozen MAGs used by POLISH.
process RECRUIT {
    cpus 4
    memory '6 GB'
    publishDir path: "${params.outdir}/recruitment", mode: 'copy'
    input:
    path 'pool.fa'
    path 'O.callable.fa'
    path 'U.assembly.fa'
    path 'bin_confidence.tsv'
    path 'recruit.cpp'
    output:
    path 'candidates.fa'
    path 'candidates.tsv'
    path 'regions.tsv'
    path 'summary.tsv'
    path 'recruitment.sha256'
    path 'pooled.delta'
    script:
    """
    set -euo pipefail
    export TMPDIR="\$PWD"
    echo 'acef8a6b1adc4f4edffea576f4473064443b0e041a41eab797c5d5b13131e26d  pool.fa' | sha256sum -c -
    echo 'ee0c1b42b0ed4f3882cf4fc420248f4f410ebc54ee12a94509582b91aaf3ea15  O.callable.fa' | sha256sum -c -
    check.sh U U.assembly.fa
    g++ -O2 -std=c++17 recruit.cpp -o recruit
    nucmer --maxmatch -t ${task.cpus} -p pooled O.callable.fa pool.fa
    ./recruit
    sha256sum pool.fa O.callable.fa U.assembly.fa bin_confidence.tsv recruit.cpp \
        pooled.delta candidates.fa candidates.tsv regions.tsv summary.tsv > recruitment.sha256
    """
    stub:
    """
    touch candidates.fa candidates.tsv regions.tsv summary.tsv pooled.delta recruitment.sha256
    """
}
process LONG_POOL {
    cpus 1
    publishDir path: "${params.outdir}/recruitment", mode: 'copy'
    input:
    path 'U.assembly.fa'
    path 'candidates.fa'
    path 'candidates.tsv'
    path 'summary.tsv'
    path 'regions.tsv'
    path 'combine.R'
    output:
    path 'KapK-Long-pool.exploratory.fa'
    path 'provenance.tsv'
    path 'Recruitment.pdf'
    script:
    '''
    export TMPDIR="$PWD"
    Rscript combine.R
    '''
    stub:
    """
    touch KapK-Long-pool.exploratory.fa provenance.tsv Recruitment.pdf
    """
}
process VERIFY {
    tag "$arm"
    input:
    tuple val(arm),path(target),path(callable)
    output:
    stdout
    script:
    """
    check.sh $arm '$target' '$callable'
    """
}
workflow {
    if(!params.inputs) error 'Supply --inputs with a staged input directory'
    def root = file(params.inputs,checkIfExists:true)
    def get = {name -> file(root.resolve(name),checkIfExists:true)}
    def ids = ['S13','S16','S17']
    def archived = {a -> tuple(a,get.call("${a}.assembly.fa"),a=='O'?[get.call('119_50.bam')]:ids.collect{get.call(it+'.bam')})}
    def runRecruit = params.start in ['raw','unmerged','recruit']
    def fullPool
    def guide
    def nativeBin
    def membership
    if(params.start=='recruit'){
        fullPool = get.call('pool.fa')
        guide = get.call('O.callable.fa')
        nativeBin = get.call('U.assembly.fa')
        membership = get.call('bin_confidence.tsv')
    } else if(params.start=='verify') {
        VERIFY(channel.of('O','U').map{a -> tuple(a,get.call("${a}.assembly.fa"),get.call("${a}.callable.fa"))}).view()
    } else {
        if(params.start=='assigned') {
            jobs = channel.of('O','U').map{a -> archived.call(a)}
        } else if(params.start in ['raw','unmerged']) {
            if(params.start=='raw'){
                inputs = channel.fromList(ids).map{id ->
                    def lanes = (1..4).collectMany{n -> [1,2].collect{mate -> get.call("${id}_L00${n}_R${mate}_001.fastq.gz")}}
                    tuple(id,lanes)
                }
                pairs = PREPARE(inputs)
            } else {
                pairs = channel.fromList(ids).map{id -> tuple(id,get.call(id+'.R1.fq.gz'),get.call(id+'.R2.fq.gz'))}
            }
            def u = pairs.map{id,x,y->[x,y]}.collect().map{reads -> tuple('U',reads)}
            def o = channel.of(tuple('O',[get.call('3e3ce8e9f7.derep.fq.gz')]))
            ASSEMBLE(u.mix(o),file("$projectDir/megahit.json"))
            def assemblies = ASSEMBLE.out[0]
            def refs = REFERENCE(assemblies)
            def ua = assemblies.filter{a,t->a=='U'}.map{a,t->t}.first()
            def ut = refs.filter{a,t->a=='U'}.map{a,t->t}.first()
            def shardRows = file("$projectDir/shards.tsv").readLines().collect{it.tokenize()}
            def parts = pairs.flatMap{id,x,y ->
                def plan = id=='S16'?shardRows:[['0','0','0']]
                plan.collect{r -> tuple(id,x,y,r[0],r[1],r[2])}
            }
            GATHER(MAP(parts,INDEX(ua)).groupTuple())
            BIN(ua,GATHER.out.primary.map{id,b,i->b}.collect(),GATHER.out.primary.map{id,b,i->i}.collect(),ut)
            fullPool = ua
            nativeBin = ut
            membership = BIN.out[1].first()
            WEIGHT(GATHER.out.places,BIN.out[0].first(),file("$projectDir/target_placements.cpp"),file("$projectDir/audit.cpp"))
            def original = refs.filter{a,t->a=='O'}.map{a,t->tuple(a,t,[get.call('119_50.bam')])}
            def pooled = WEIGHT.out[0].collect().combine(ut).map{x,y,z,t->tuple('U',t,[x,y,z])}
            jobs = original.mix(pooled)
        } else error 'Choose raw, unmerged, assigned, recruit or verify'
        POLISH(jobs,file("$projectDir/recover.cpp"))
        if(runRecruit) guide = POLISH.out[0].filter{a,t->a=='O'}.map{a,t->t}.first()
    }
    if(runRecruit){
        RECRUIT(fullPool,guide,nativeBin,membership,file("$projectDir/recruit.cpp"))
        LONG_POOL(nativeBin,RECRUIT.out[0],RECRUIT.out[1],RECRUIT.out[3],RECRUIT.out[2],file("$projectDir/combine.R"))
    }
}
