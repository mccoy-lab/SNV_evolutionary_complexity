// Shared helpers: donor manifest, per-donor settings, params as JSON for the scripts

nextflow.enable.dsl = 2

import groovy.json.JsonOutput


//


// Split a ';'-separated manifest cell
def splitList(String value) {
    return (value ?: '').split(';').collect { it.trim() }.findAll { it }
}

// Fill a path template: {vcf_dir}, {bam_dir}, {donor}
def fillTemplate(String template, Map values) {
    def out = template
    values.each { k, v -> out = out.replace("{${k}}".toString(), v.toString()) }
    return out
}

// Every .bam file under a donor's BAM folder (searched recursively)
def bamFiles(Map meta) {
    def dir = file(fillTemplate(params.bam_folder, [bam_dir: meta.bam_dir, donor: meta.donor])).toAbsolutePath()
    if (!java.nio.file.Files.isDirectory(dir)) error "BAM folder of ${meta.donor} not found: ${dir}"
    def stream = java.nio.file.Files.walk(dir)
    try {
        return stream.iterator().toList().findAll { java.nio.file.Files.isRegularFile(it) && it.fileName.toString().endsWith('.bam') }
    }
    finally {
        stream.close()
    }
}

// Absolute BAM path of one library of a donor: the one .bam file under the donor's BAM folder whose name holds the
// sample name as a whole word (not followed or preceded by a letter or digit, so A1 does not match A10.bam).
// <sample>.bam wins over other matches. No match, or several, is an error.
def bamPath(Map meta, String sample) {
    def bams  = bamFiles(meta)
    def exact = bams.findAll { it.fileName.toString() == "${sample}.bam".toString() }
    def q     = java.util.regex.Pattern.quote(sample)
    def hits  = exact ?: bams.findAll { it.fileName.toString() ==~ /(.*[^A-Za-z0-9])?${q}([^A-Za-z0-9].*)?\.bam/ }
    if (!hits) error "no BAM of ${sample} (donor ${meta.donor}) under ${params.bam_folder}"
    if (hits.size() > 1) error "several BAMs of ${sample} (donor ${meta.donor}): ${hits.collect { it.toString() }.sort().join(', ')}"
    return hits[0].toString()
}

// Existing BAM index (<bam>.bai or <name>.bai next to the BAM), or '' if there is none
def bamIndex(Map meta, String sample) {
    def bam = bamPath(meta, sample)
    for (bai in [bam + '.bai', bam.replaceAll(/\.bam$/, '') + '.bai']) {
        if (file(bai).exists()) return bai
    }
    return ''
}

// Joint (multiallelic) VCF of one donor
def jointVcfPath(Map meta) {
    return fillTemplate(params.vcf_joint, [vcf_dir: meta.vcf_dir, donor: meta.donor])
}


//


// Donor manifest -> list of meta maps (one per donor)
def readManifest() {

    if (!params.manifest) error "Error: --manifest is required"

    def required = ['dataset', 'donor', 'vcf_dir', 'bam_dir', 'sex']
    def lines    = file(params.manifest, checkIfExists: true).readLines().findAll { it.trim() && !it.trim().startsWith('#') }
    if (!lines) error "manifest: ${params.manifest} lists no donors"

    def header  = lines[0].split(',', -1).collect { it.trim() }
    def missing = required - header
    if (missing) error "manifest: ${params.manifest} has no column ${missing.join(', ')}"

    def donors = [:]
    lines.drop(1).eachWithIndex { line, i ->
        def cells = line.split(',', -1).collect { it.trim() }
        def r     = [header, cells].transpose().collectEntries { h, c -> [(h): c] }
        def where = "manifest ${params.manifest} row ${i + 1}"
        def empty = required.findAll { !r[it] }
        if (empty) error "${where}: ${empty.join(', ')} must be set"
        if (donors.containsKey(r.donor)) error "${where}: donor '${r.donor}' appears more than once"
        if (!(r.sex in ['M', 'F'])) error "${where}: sex must be M or F"

        def meta = [
            donor    : r.donor,
            dataset  : r.dataset,
            vcf_dir  : r.vcf_dir,
            bam_dir  : r.bam_dir,
            sex      : r.sex,
            age      : null,
            normals  : splitList(r.normals).collect { it.split(':')[0].trim() },
            exclude  : splitList(r.exclude_libraries)
        ]
        if (r.age) {
            if (!r.age.isNumber()) error "${where}: age must be a number"
            meta.age = r.age.toDouble()
        }

        // ASCAT: global mode with the donor's overrides. Matched mode needs ascat_normal set to one or more of the
        // donor's normals; several are pooled into one normal named <donor>_pooled_normal.
        def mode = r.ascat_mode ?: params.ascat_mode
        if (!(mode in ['matched', 'unmatched'])) error "${where}: ascat mode must be 'matched' or 'unmatched'"
        def normal_samples = splitList(r.ascat_normal)
        def normal = null
        if (mode == 'matched') {
            if (!normal_samples || normal_samples.any { !(it in meta.normals) })
                error "${where}: matched ASCAT for ${r.donor} needs ascat_normal set to one or more of its normals"
            normal = normal_samples.size() == 1 ? normal_samples[0] : "${r.donor}_pooled_normal".toString()
        }
        else {
            normal_samples = []
        }
        meta.ascat_mode    = mode
        meta.ascat_normals = normal_samples
        meta.ascat_normal  = normal

        donors[r.donor] = meta
    }

    // Site-wise override: SNV alleles added to the phylogenetic input
    donors.each { d, meta -> meta.rescue = [] }
    if (params.rescue_sites) {
        def rl = file(params.rescue_sites, checkIfExists: true).readLines().findAll { it.trim() && !it.startsWith('#') }
        def rh = rl[0].split('\t', -1).collect { it.trim() }
        def rmissing = ['donor', 'chrom', 'pos', 'ref', 'alt'] - rh
        if (rmissing) error "rescue_sites: ${params.rescue_sites} has no column ${rmissing.join(', ')}"
        def skipped = [] as Set
        rl.drop(1).eachWithIndex { line, i ->
            def r     = [rh, line.split('\t', -1).collect { it.trim() }].transpose().collectEntries { h, c -> [(h): c] }
            def where = "rescue_sites row ${i + 1}"
            def ref   = r.ref.toUpperCase()
            def alt   = r.alt.toUpperCase()
            if (!(ref ==~ /[ACGT]/) || !(alt ==~ /[ACGT]/) || ref == alt)
                error "${where}: REF and ALT must be two different single bases (A, C, G, T)"
            if (!(r.pos ==~ /\d+/) || r.pos.toInteger() < 1) error "${where}: pos must be a positive integer"
            if (!donors.containsKey(r.donor)) { skipped << r.donor; return }
            donors[r.donor].rescue << "${r.chrom}\t${r.pos.toInteger()}\t${ref}\t${alt}".toString()
        }
        if (skipped) log.warn "rescue_sites: skipped rows of donors not in this manifest: ${skipped.sort().join(', ')}"
    }
    donors.each { d, meta -> meta.rescue = meta.rescue.unique().sort() }

    return donors.values().toList()
}

// Channel of [meta, joint_vcf, joint_vcf_tbi], one per donor
def createDonorChannel() {
    def donors = readManifest()
    return Channel.fromList(donors.collect { meta ->
        def vcf = jointVcfPath(meta)
        [meta, file(vcf, checkIfExists: true), file(vcf + '.tbi', checkIfExists: true)]
    })
}


//


// All params that start with a prefix, without it, as a Groovy map (resource URLs are not settings)
def paramsGroup(String prefix) {
    return params
        .findAll { k, v -> k.startsWith(prefix) && !k.endsWith('_url') }
        .collectEntries { k, v -> [(k.substring(prefix.length())): v] }
}

// The same, as the JSON object the scripts take with --params. flat = true leaves out list-valued settings
// (the plot scripts parse a flat JSON of numbers)
def paramsJson(String prefix, boolean flat = false) {
    def g = paramsGroup(prefix)
    if (flat) g = g.findAll { k, v -> !(v instanceof List) }
    return JsonOutput.toJson(g)
}

// ASCAT settings of one donor: the global parameters with the donor's mode and normal(s), as JSON
def ascatJson(Map meta) {
    def s = paramsGroup('ascat_')
    s.mode           = meta.ascat_mode
    s.normal         = meta.ascat_normal
    s.normal_samples = meta.ascat_normals
    return JsonOutput.toJson(s)
}


//


// Group the per-chromosome results of a donor, [meta, idx, files...], in VCF order (idx), as soon as the donor's last
// chromosome is in. ch_n: [meta, n chromosomes]. Returns [meta, [files in order], ...], one list per file column.
def gatherInOrder(ch, ch_n) {
    return ch
        .combine(ch_n, by: 0)
        .map { row -> tuple(groupKey(row[0], row[-1]), *row[1..-2]) }
        .groupTuple()
        .map { row ->
            def idx   = row[1]
            def order = (0..<idx.size()).toList().sort(false) { idx[it] }
            tuple(row[0].getGroupTarget(), *row[2..-1].collect { col -> order.collect { col[it] } })
        }
}


//


// VQSR resources of one mode (snp or indel), from the resources table
def vqsrResources(String mode) {
    def lines  = file(params.vqsr_resources, checkIfExists: true).readLines().findAll { it.trim() }
    def header = lines[0].split(',').collect { it.trim() }
    return lines.drop(1)
        .collect { l -> [header, l.split(',').collect { it.trim() }].transpose().collectEntries { h, c -> [(h): c] } }
        .findAll { it.mode == mode }
}

// Every file (and index) of the VQSR resources table, once
def vqsrFiles() {
    return (vqsrResources('snp') + vqsrResources('indel')).collect { [it.file, it.index] }.flatten().unique()
}

// --resource arguments of VariantRecalibrator (files are staged in the task directory)
def vqsrResourceArgs(String mode) {
    return vqsrResources(mode).collect { r ->
        "--resource:${r.name},known=${r.known},training=${r.training},truth=${r.truth},prior=${r.prior} ${r.file}"
    }.join(' ')
}


//
