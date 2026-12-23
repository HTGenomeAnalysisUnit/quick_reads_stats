import hts
from hts/private/hts_concat import BGZF, bgzf_open, bgzf_getline, bgzf_close, hts_itr_t, hts_idx_get_stat, sam_itr_queryi, hts_itr_next, hts_itr_destroy, hts_set_threads
import re
import strutils
import qrs/arg_parse
import qrs/utils
import sets
import tables
import times
import strformat
import std/algorithm
import std/sequtils
import math
import random
from os import createDir, walkPattern, fileExists

const VERSION = "0.2.2"
const READNAMEIDX = (inst: 0, run: 1, flow: 2, lane: 3)
const TARGET_BAM_WINDOWS = 500

type UnreadSpan = tuple
    lo: int
    skip_at_lo: int
    hi: int

type TargetUnreadSpan = tuple
    tid: int
    span: UnreadSpan

type CraiSlice = tuple
    start0: int
    span: int
    nbytes: int64

type XamIter = object
    bam: Bam
    rec: Record
    qiter: ptr hts_itr_t
    bgzfPtr: ptr BGZF
    tid: int
    start: int
    stop: int

type SampleStats = object
    is_fastq: bool
    is_paired_fastq: bool
    n_reads: int64
    n_aligned_reads: int64
    sum_readlen: int64
    min_readlen: int
    base_q_hist: array[256, int64]
    mq_hist: array[256, int64]
    n_dup: int64
    n_proper_pair: int64
    total_fastq_reads: int64
    paired_fastq_reads: int64
    sum_gc_perc: float64
    sum_error_rate: float64
    sum_indels: int64
    read_names: HashSet[string]
    gc_written_idx: int64

type FastqSampledRead = object
    read_len: int
    gc_perc: float64
    qual: seq[uint8]
    run_key: string

type FastqReader = object
    fp: ptr htsFile
    hdr: kstring_t
    seqStr: kstring_t
    plus: kstring_t
    qual: kstring_t
    eof: bool
    path: string

proc initSampleStats(isFastq: bool = false, isPairedFastq: bool = false): SampleStats =
    result.is_fastq = isFastq
    result.is_paired_fastq = isPairedFastq
    result.min_readlen = high(int)

proc randOpen01(): float {.inline.} =
    result = rand(1.0)
    while result <= 0.0 or result >= 1.0:
        result = rand(1.0)

proc expandInputPaths(inputs: seq[string]): seq[string] =
    for pat in inputs:
        if '*' in pat or '?' in pat or '[' in pat:
            var matched: seq[string]
            for f in walkPattern(pat):
                matched.add(f)
            matched.sort()
            if matched.len > 0:
                result.add(matched)
            else:
                result.add(pat)
        else:
            result.add(pat)

proc initXamIter(bam: Bam, rec: Record, tid: int, start: int, stop: int): XamIter {.inline.} =
    result.bam = bam
    result.rec = rec
    result.qiter = sam_itr_queryi(bam.idx, cint(tid), cint(start), cint(stop))
    result.bgzfPtr = if bam.hts.is_bgzf != 0'u32: bam.hts.fp.bgzf else: nil
    result.tid = tid
    result.start = start
    result.stop = stop

proc close(it: var XamIter) {.inline.} =
    if it.qiter != nil:
        hts_itr_destroy(it.qiter)
        it.qiter = nil

proc next(it: var XamIter, outRec: var Record): bool {.inline.} =
    if it.qiter == nil:
        return false
    let slen = hts_itr_next(it.bgzfPtr, it.qiter, it.rec.b, it.bam.hts)
    if slen >= 0:
        outRec = it.rec
        return true
    if slen < -1:
        it.close()
        log("ERROR", fmt"Error ({slen}) decoding alignment record in tid {it.tid}:{it.start}-{it.stop}. For CRAM files, ensure the reference FASTA is available via --fasta or REF_PATH/REF_CACHE.")
        quit QuitFailure
    return false

proc findCraiPath(inbam: string): string =
    if "##idx##" in inbam:
        let parts = inbam.split("##idx##")
        if parts.len == 2 and fileExists(parts[1]):
            return parts[1]
    let basePath = if "##idx##" in inbam: inbam.split("##idx##")[0] else: inbam
    if fileExists(basePath & ".crai"):
        return basePath & ".crai"
    if basePath.toLowerAscii().endsWith(".cram"):
        let alt = basePath[0 ..< basePath.len - 5] & ".crai"
        if fileExists(alt):
            return alt
    return ""

proc loadCraiMetadata(
    craiPath: string,
    targets: seq[Target],
    slicesOut: var seq[seq[CraiSlice]],
    bytesOut: var seq[int64],
    hasMultiRef: var bool
): tuple[ok: bool, totalSlices: int] =
    slicesOut = newSeq[seq[CraiSlice]](targets.len)
    bytesOut = newSeq[int64](targets.len)
    hasMultiRef = false
    if craiPath.len == 0:
        return (false, 0)

    var tidToIdx: Table[int, int]
    for i, t in targets:
        tidToIdx[t.tid] = i

    let fp = bgzf_open(cstring(craiPath), "r")
    if fp == nil:
        return (false, 0)
    var kstr = kstring_t(l: 0, m: 0, s: nil)
    defer:
        if kstr.s != nil:
            free(kstr.s)
        discard bgzf_close(fp)

    var nSlices = 0
    var rlen = bgzf_getline(fp, cint(10), addr kstr)
    while rlen >= 0:
        if kstr.l > 0:
            let line = $kstr.s
            let cols = line.strip().split('\t')
            if cols.len >= 6:
                try:
                    let seqId = parseInt(cols[0])
                    if seqId == -2:
                        hasMultiRef = true
                        inc nSlices
                    elif seqId in tidToIdx:
                        let idx = tidToIdx[seqId]
                        let alnStart1 = parseBiggestInt(cols[1])
                        let alnSpan = parseBiggestInt(cols[2])
                        let sliceBytes = parseBiggestInt(cols[5])
                        let start0 = int(max(0'i64, alnStart1 - 1'i64))
                        let spanInt = int(max(1'i64, min(alnSpan, int64(high(int)))))
                        let nbytes = max(1'i64, sliceBytes)
                        slicesOut[idx].add((start0: start0, span: spanInt, nbytes: nbytes))
                        bytesOut[idx] += nbytes
                        inc nSlices
                except ValueError:
                    discard
        rlen = bgzf_getline(fp, cint(10), addr kstr)

    if rlen < -1:
        return (false, 0)

    for i in 0..<slicesOut.len:
        if slicesOut[i].len > 1:
            slicesOut[i].sort(proc(a, b: CraiSlice): int = cmp(a.start0, b.start0))
    return (true, nSlices)

proc computeCigarStats(r: Record): tuple[is_aligned: bool, error_rate: float, indels: int] {.inline.} =
    if r.flag.unmapped:
        return (false, 0.0, 0)
    var
        aligned_qlen = 0
        cigar_diffs = 0
        ins_bases = 0
        del_bases = 0
        indels = 0
    for el in r.cigar:
        let oplen = el.len
        case el.op
        of CigarOp.match, CigarOp.equal:
            aligned_qlen += oplen
        of CigarOp.diff:
            aligned_qlen += oplen
            cigar_diffs += oplen
        of CigarOp.insert:
            aligned_qlen += oplen
            ins_bases += oplen
            inc indels
        of CigarOp.deletion:
            del_bases += oplen
            inc indels
        else:
            discard

    if aligned_qlen <= 0:
        return (false, 0.0, 0)

    let nm_opt = tag[int](r, "NM")
    let edit_dist = if nm_opt.isSome: max(0, nm_opt.get) else: (cigar_diffs + ins_bases + del_bases)
    result = (true, edit_dist.float / aligned_qlen.float, indels)

proc openFastq(r: var FastqReader, path: string, nthreads: int = 1) =
    r.path = path
    r.eof = false
    if not fileExists(path):
        log("ERROR", fmt"FASTQ file not found: {path}")
        quit QuitFailure
    r.fp = hts_open(cstring(path), "r")
    if r.fp == nil:
        log("ERROR", fmt"Unable to open FASTQ file: {path}")
        quit QuitFailure
    if nthreads > 1:
        discard hts_set_threads(r.fp, cint(nthreads))

proc closeFastq(r: var FastqReader) =
    if r.hdr.s != nil:
        free(r.hdr.s)
        r.hdr.s = nil
    if r.seqStr.s != nil:
        free(r.seqStr.s)
        r.seqStr.s = nil
    if r.plus.s != nil:
        free(r.plus.s)
        r.plus.s = nil
    if r.qual.s != nil:
        free(r.qual.s)
        r.qual.s = nil
    if r.fp != nil:
        discard hts_close(r.fp)
        r.fp = nil

proc stripCR(k: var kstring_t) {.inline.} =
    if k.l > 0 and k.s[int(k.l) - 1] == '\r':
        dec k.l
        k.s[int(k.l)] = '\0'

proc nextRecord(r: var FastqReader): bool =
    if r.eof:
        return false
    var l1 = hts_getline(r.fp, cint(10), addr r.hdr)
    while l1 == 0:
        l1 = hts_getline(r.fp, cint(10), addr r.hdr)
    if l1 == -1:
        r.eof = true
        return false
    if l1 < -1:
        raise newException(IOError, fmt"Error reading FASTQ stream from {r.path}")

    let l2 = hts_getline(r.fp, cint(10), addr r.seqStr)
    let l3 = hts_getline(r.fp, cint(10), addr r.plus)
    let l4 = hts_getline(r.fp, cint(10), addr r.qual)
    if l2 < 0 or l3 < 0 or l4 < 0:
        raise newException(ValueError, fmt"Truncated FASTQ record in {r.path}")

    stripCR(r.hdr)
    stripCR(r.seqStr)
    stripCR(r.plus)
    stripCR(r.qual)

    if r.hdr.l == 0 or r.hdr.s[0] != '@':
        raise newException(ValueError, fmt"Malformed FASTQ header line in {r.path}: {$r.hdr.s}")
    if r.plus.l == 0 or r.plus.s[0] != '+':
        raise newException(ValueError, fmt"Malformed FASTQ '+' separator line in {r.path}")
    if r.seqStr.l != r.qual.l:
        raise newException(ValueError, fmt"FASTQ sequence and quality length mismatch in {r.path} ({r.seqStr.l} vs {r.qual.l})")

    result = true

proc countGcRaw(seqPtr: cstring, seqLen: int): int {.inline.} =
    for i in 0..<seqLen:
        let ch = seqPtr[i]
        if ch == 'G' or ch == 'C' or ch == 'g' or ch == 'c':
            inc result

proc seqStatsHeader(minQ: int): string =
    &"SAMPLE\tMEAN_READLEN\tMIN_READLEN\tMEAN_BASEQ\tMEDIAN_BASEQ\tPERC_BASES_ABOVE_Q{minQ}\tMEAN_MAPQ\tMEDIAN_MAPQ\tDUP_RATE\tPROPER_PAIR_RATE\tMEAN_READ_GC_PERC\tMEAN_ERROR_RATE\tMEAN_INDELS\n"

proc save_seq_stats(x: OrderedTable[string, SampleStats], minQ: int = 30, outprefix: string) =
    var persample_out = open(fmt"{outprefix}.read_stats.tsv", fmWrite)
    defer: persample_out.close()
    persample_out.write(seqStatsHeader(minQ))

    for sid, sdata in x.pairs:
        if sdata.n_reads == 0:
            continue
        let
            mean_readlen = sdata.sum_readlen.float / sdata.n_reads.float
            min_readlen = if sdata.min_readlen == high(int): 0 else: sdata.min_readlen
            meanq = histMean(sdata.base_q_hist)
            medianq = histMedian(sdata.base_q_hist)
            perc_minq = histFracAbove(sdata.base_q_hist, minQ)
            mean_gc = sdata.sum_gc_perc / sdata.n_reads.float

        var
            mean_mq_str = "NA"
            median_mq_str = "NA"
            dup_rate_str = "NA"
            proper_pair_str = "NA"
            mean_err_str = "NA"
            mean_indels_str = "NA"

        if not sdata.is_fastq:
            mean_mq_str = histMean(sdata.mq_hist).formatFloat(precision = 4)
            median_mq_str = $histMedian(sdata.mq_hist)
            dup_rate_str = (sdata.n_dup.float / sdata.n_reads.float).formatFloat(precision = 4)
            proper_pair_str = (sdata.n_proper_pair.float / sdata.n_reads.float).formatFloat(precision = 4)
            if sdata.n_aligned_reads > 0:
                mean_err_str = (sdata.sum_error_rate / sdata.n_aligned_reads.float).formatFloat(precision = 4)
                mean_indels_str = (sdata.sum_indels.float / sdata.n_aligned_reads.float).formatFloat(precision = 4)
        else:
            if sdata.is_paired_fastq and sdata.total_fastq_reads > 0:
                proper_pair_str = (sdata.paired_fastq_reads.float / sdata.total_fastq_reads.float).formatFloat(precision = 4)

        let result_line = &"{sid}\t{mean_readlen.formatFloat(precision = 4)}\t{min_readlen}\t{meanq.formatFloat(precision = 4)}\t{medianq}\t{perc_minq.formatFloat(precision = 4)}\t{mean_mq_str}\t{median_mq_str}\t{dup_rate_str}\t{proper_pair_str}\t{mean_gc.formatFloat(precision = 4)}\t{mean_err_str}\t{mean_indels_str}\n"
        persample_out.write(result_line)

proc save_run_stats(x: OrderedTable[string, SampleStats], outprefix: string) =
    let header_details = "SAMPLE\tINSTRUMENT\tRUN\tFLOWCELL\tLANE\n"
    let header_persample = "SAMPLE\tN_RUNS\tN_FLOWCELLS\tN_LANES\n"

    var details_out = open(fmt"{outprefix}.rundetails.tsv", fmWrite)
    defer: details_out.close()
    var persample_out = open(fmt"{outprefix}.per_sample_run.tsv", fmWrite)
    defer: persample_out.close()

    details_out.write(header_details)
    persample_out.write(header_persample)

    for sid, sdata in x.pairs:
        if sdata.n_reads == 0:
            continue
        var
            run_set: HashSet[string]
            flow_set: HashSet[string]
            n_lanes = 0
        for read_name in sdata.read_names:
            let toks = read_name.split(":")
            if toks.len < 4:
                continue
            inc n_lanes
            run_set.incl(fmt"{toks[READNAMEIDX.inst]}:{toks[READNAMEIDX.run]}")
            flow_set.incl(fmt"{toks[READNAMEIDX.inst]}:{toks[READNAMEIDX.run]}:{toks[READNAMEIDX.flow]}")
            details_out.write(&"{sid}\t{toks[READNAMEIDX.inst]}\t{toks[READNAMEIDX.run]}\t{toks[READNAMEIDX.flow]}\t{toks[READNAMEIDX.lane]}\n")

        persample_out.write(&"{sid}\t{run_set.len}\t{flow_set.len}\t{n_lanes}\n")

proc allocateTargetQuotas(weights: seq[int64], caps: seq[int], hasCaps: bool, maxReads: int): seq[int] =
    let k = weights.len
    result = newSeq[int](k)
    if k == 0 or maxReads <= 0:
        return
    var totalWeight: int64 = 0
    for w in weights:
        if w > 0:
            totalWeight += w
    if totalWeight <= 0:
        return

    var remainders = newSeq[tuple[frac: float, idx: int]](k)
    var assigned = 0
    for i in 0..<k:
        if weights[i] <= 0:
            remainders[i] = (0.0, i)
            continue
        let exact = maxReads.float * (weights[i].float / totalWeight.float)
        var q = int(floor(exact))
        if hasCaps:
            q = min(caps[i], q)
        result[i] = q
        assigned += q
        remainders[i] = (exact - floor(exact), i)

    var rem = maxReads - assigned
    if rem > 0:
        shuffle(remainders)
        remainders.sort(proc(a, b: tuple[frac: float, idx: int]): int = cmp(b.frac, a.frac))
        while rem > 0:
            var progressed = false
            for item in remainders:
                if rem == 0:
                    break
                let idx = item.idx
                if weights[idx] <= 0:
                    continue
                if (not hasCaps) or (result[idx] < caps[idx]):
                    inc result[idx]
                    dec rem
                    progressed = true
            if not progressed:
                break

proc streamBamRecordDirect(
    sdata: var SampleStats,
    r: Record,
    read_seq: var string,
    b_quals: var seq[uint8],
    n: var int,
    interval: var int,
    t0: var float,
    write_run: bool,
    gcOpen: bool,
    gcFile: var File
) {.inline.} =
    inc n
    var (dolog, log_msg) = progress_counter(n, interval, t0)
    if dolog:
        log("INFO", log_msg)

    read_seq = r.sequence(read_seq)
    b_quals = r.base_qualities(b_quals)
    let
        read_len = read_seq.len
        gc_n = read_seq.count({'G', 'C', 'g', 'c'})
        gc_perc = if read_len > 0: gc_n.float / read_len.float else: 0.0

    inc sdata.n_reads
    sdata.sum_readlen += read_len
    if read_len < sdata.min_readlen:
        sdata.min_readlen = read_len
    sdata.mq_hist[int(r.mapping_quality)] += 1
    for q in b_quals:
        sdata.base_q_hist[int(q)] += 1
    if r.flag.dup:
        inc sdata.n_dup
    if r.flag.proper_pair:
        inc sdata.n_proper_pair
    sdata.sum_gc_perc += gc_perc

    let cigStats = computeCigarStats(r)
    if cigStats.is_aligned:
        inc sdata.n_aligned_reads
        sdata.sum_error_rate += cigStats.error_rate
        sdata.sum_indels += cigStats.indels

    if write_run:
        let qn = r.qname
        let (qs, qe) = normFastqNameBounds(cstring(qn), qn.len)
        let rkey = extractRunKey(cstring(qn), qs, qe)
        if rkey.len > 0:
            sdata.read_names.incl(rkey)

    if gcOpen:
        gcFile.write(&"{sdata.gc_written_idx}\t{gc_perc.formatFloat(precision = 4)}\n")
        inc sdata.gc_written_idx

proc hasAnyMappedOnTargets(b: Bam, targets: seq[Target], craiSlices: seq[seq[CraiSlice]], usedCrai: bool, hasMultiRef: bool): bool =
    var probeRec = NewRecord(b.hdr)
    var r: Record
    for i, t in targets:
        if usedCrai and (not hasMultiRef) and craiSlices[i].len == 0:
            continue
        var it = initXamIter(b, probeRec, t.tid, 0, max(1, int(t.length)))
        defer: it.close()
        while it.next(r):
            if not r.flag.unmapped:
                return true
    return false

proc processBamInputs(
    bamInputs: seq[string],
    fastaPath: string,
    nthreads: int,
    max_reads: int,
    write_gc: bool,
    write_run: bool,
    outprefix: string,
    samplemeta: var OrderedTable[string, SampleStats]
) =
    let bamPaths = expandInputPaths(bamInputs)
    let gcOutdir = fmt"{outprefix}.GC_stats"
    if write_gc:
        createDir(gcOutdir)

    if fastaPath.len > 0 and not fileExists(fastaPath):
        log("ERROR", fmt"Reference FASTA file not found: {fastaPath}")
        quit QuitFailure

    var
        b: Bam
        b_quals: seq[uint8]
        read_seq: string
        gcInitialized: HashSet[string]

    let reg_exp = re"(chr){0,1}[0-9X]+$"
    let htsThreads = if nthreads > 1: nthreads else: 0
    let faiArg: cstring = if fastaPath.len > 0: cstring(fastaPath) else: nil

    for inbam in bamPaths:
        echo fmt"Start reading {inbam}"
        if not open(b, cstring(inbam), threads = htsThreads, fai = faiArg, index = true):
            log("ERROR", fmt"Failed to open BAM/CRAM (or its index): {inbam}")
            quit QuitFailure

        if b.hts.is_cram != 0'u32:
            if write_run:
                discard b.set_fields(SAM_QNAME, SAM_FLAG, SAM_RNAME, SAM_POS, SAM_MAPQ, SAM_CIGAR, SAM_SEQ, SAM_QUAL, SAM_AUX)
            else:
                discard b.set_fields(SAM_FLAG, SAM_RNAME, SAM_POS, SAM_MAPQ, SAM_CIGAR, SAM_SEQ, SAM_QUAL, SAM_AUX)

        let targets = b.hdr.targets.filterIt(it.name.match(reg_exp))
        var
            hasIdxStats = (targets.len == 0)
            n_mapped = 0
            target_mapped = newSeq[int](targets.len)
            craiSlices: seq[seq[CraiSlice]]
            craiBytes: seq[int64]
            craiHasMultiRef = false
            craiTotalSlices = 0
            usedCrai = false

        for i, t in targets:
            var mappedU: uint64 = 0
            var unmappedU: uint64 = 0
            let stRet = hts_idx_get_stat(b.idx, cint(t.tid), addr mappedU, addr unmappedU)
            if stRet == 0:
                hasIdxStats = true
                target_mapped[i] = int(mappedU)
                n_mapped += int(mappedU)

        var hasMappedReads = false
        if hasIdxStats:
            hasMappedReads = (n_mapped > 0)
        else:
            let craiPath = findCraiPath(inbam)
            if craiPath.len > 0:
                let craiRes = loadCraiMetadata(craiPath, targets, craiSlices, craiBytes, craiHasMultiRef)
                usedCrai = craiRes.ok
                craiTotalSlices = craiRes.totalSlices
            hasMappedReads = hasAnyMappedOnTargets(b, targets, craiSlices, usedCrai, craiHasMultiRef)

        var rg_def: Table[string, string]
        var sample_ids: HashSet[string]
        var mysample = ""
        let header_str = $b.hdr
        for line in header_str.split("\n"):
            if line.startsWith("@RG"):
                var tag_tb: Table[string, string]
                let tags = line.split("\t")
                for t in tags[1..tags.high]:
                    let x = t.split(":")
                    if x.len >= 2:
                        tag_tb[x[0]] = x[1]
                if "ID" in tag_tb and "SM" in tag_tb:
                    rg_def[tag_tb["ID"]] = tag_tb["SM"]

        echo "=== BAM INFO ==="
        if hasIdxStats:
            echo fmt"Mapped reads: {n_mapped}"
        elif not hasMappedReads:
            echo "Mapped reads: 0"
        elif usedCrai and craiTotalSlices > 0:
            echo fmt"Mapped reads: indexed CRAM ({craiTotalSlices} canonical slices in .crai)"
        else:
            echo "Mapped reads: indexed CRAM (.crai)"
        for key, val in rg_def.pairs():
            echo fmt"RG: {key}, Sample: {val}"
            sample_ids.incl(val)
            mysample = val
        echo "======================"

        if sample_ids.len > 1:
            log("WARN", fmt"More than one sample detected in {inbam}. Skipping this file")
            b.close()
            continue

        if mysample == "":
            mysample = deriveSampleName(inbam)

        if mysample notin samplemeta:
            samplemeta[mysample] = initSampleStats(isFastq = false)

        var gcFile: File
        var gcOpen = false
        if write_gc:
            let gcPath = fmt"{gcOutdir}/{mysample}.GC_stats.tsv"
            if mysample notin gcInitialized:
                gcFile = open(gcPath, fmWrite)
                gcFile.write("READ_IDX\tGC_PERC\n")
                gcInitialized.incl(mysample)
            else:
                gcFile = open(gcPath, fmAppend)
            gcOpen = true

        if not hasMappedReads:
            echo fmt"WARNING: No mapped reads found in {inbam}"
            if gcOpen:
                gcFile.close()
            b.close()
            continue

        var
            t0 = cpuTime()
            n = 0
            interval = 100000
            qrec = NewRecord(b.hdr)
            r: Record

        template sdata(): var SampleStats = samplemeta[mysample]

        if max_reads == -1 or (hasIdxStats and n_mapped <= max_reads):
            for i, t in targets:
                if hasIdxStats and target_mapped[i] <= 0:
                    continue
                if (not hasIdxStats) and usedCrai and (not craiHasMultiRef) and craiSlices[i].len == 0:
                    continue
                var it = initXamIter(b, qrec, t.tid, 0, max(1, int(t.length)))
                defer: it.close()
                while it.next(r):
                    if r.flag.unmapped:
                        continue
                    streamBamRecordDirect(sdata, r, read_seq, b_quals, n, interval, t0, write_run, gcOpen, gcFile)
        else:
            var weights = newSeq[int64](targets.len)
            if hasIdxStats:
                for i in 0..<targets.len:
                    weights[i] = int64(target_mapped[i])
            else:
                var sumCraiBytes: int64 = 0
                if usedCrai and not craiHasMultiRef:
                    for bval in craiBytes:
                        sumCraiBytes += bval
                if sumCraiBytes > 0:
                    weights = craiBytes
                else:
                    for i, t in targets:
                        weights[i] = int64(max(1, int(t.length)))

            let quotas = allocateTargetQuotas(weights, target_mapped, hasIdxStats, max_reads)
            let totalTargetWindows =
                if hasIdxStats: TARGET_BAM_WINDOWS
                else: clamp(max_reads div 2500, 50, TARGET_BAM_WINDOWS)

            var
                carryShortfall = 0
                spareGaps: seq[TargetUnreadSpan]

            for i, t in targets:
                let quota = quotas[i] + carryShortfall
                if quota <= 0 or weights[i] <= 0:
                    continue
                carryShortfall = 0

                let chromLen = max(1, int(t.length))
                if hasIdxStats and quota >= target_mapped[i]:
                    var it = initXamIter(b, qrec, t.tid, 0, chromLen)
                    defer: it.close()
                    while it.next(r):
                        if r.flag.unmapped:
                            continue
                        streamBamRecordDirect(sdata, r, read_seq, b_quals, n, interval, t0, write_run, gcOpen, gcFile)
                    continue

                let useSliceAnchors = (not hasIdxStats) and usedCrai and (not craiHasMultiRef) and (craiSlices[i].len > 0)
                let maxWinForTarget =
                    if useSliceAnchors: min(quota, craiSlices[i].len)
                    else: min(quota, chromLen)
                let desiredWin = int(round(totalTargetWindows.float * (quota.float / max_reads.float)))
                let nWin = clamp(desiredWin, 1, max(1, maxWinForTarget))
                let basePerWin = quota div nWin
                let remPerWin = quota mod nWin

                var
                    collected = 0
                    cursorPos: int64 = -1
                    cursorPosCount = 0
                    hitChromEof = false
                    unreadGaps: seq[UnreadSpan]

                for w in 0..<nWin:
                    let winQuota = basePerWin + (if w < remPerWin: 1 else: 0)
                    if winQuota <= 0:
                        continue

                    var winStart: int
                    if useSliceAnchors:
                        let nSlices = craiSlices[i].len
                        let sLo = (w * nSlices) div nWin
                        let sHi = max(sLo, ((w + 1) * nSlices) div nWin - 1)
                        let sIdx = if sHi > sLo: sLo + rand(sHi - sLo) else: sLo
                        winStart = clamp(craiSlices[i][sIdx].start0, 0, chromLen - 1)
                    else:
                        let segLo = int((int64(w) * int64(chromLen)) div int64(nWin))
                        let segHi = max(segLo, int(((int64(w + 1) * int64(chromLen)) div int64(nWin)) - 1))
                        winStart = if segHi > segLo: segLo + rand(segHi - segLo) else: segLo

                    var queryPos: int
                    var skipSamePos: int
                    if int64(winStart) > cursorPos:
                        if cursorPos < 0:
                            if winStart > 0:
                                unreadGaps.add((lo: 0, skip_at_lo: 0, hi: winStart))
                        else:
                            unreadGaps.add((lo: int(cursorPos), skip_at_lo: cursorPosCount, hi: winStart))
                        queryPos = winStart
                        skipSamePos = 0
                    else:
                        queryPos = int(cursorPos)
                        skipSamePos = cursorPosCount

                    if queryPos >= chromLen:
                        hitChromEof = true
                        break

                    var gotInWin = 0
                    block winQuery:
                        var it = initXamIter(b, qrec, t.tid, queryPos, chromLen)
                        defer: it.close()
                        while it.next(r):
                            if r.flag.unmapped:
                                continue
                            if r.start < int64(queryPos):
                                continue
                            if r.start == int64(queryPos) and skipSamePos > 0:
                                dec skipSamePos
                                continue

                            streamBamRecordDirect(sdata, r, read_seq, b_quals, n, interval, t0, write_run, gcOpen, gcFile)
                            if r.start == cursorPos:
                                inc cursorPosCount
                            else:
                                cursorPos = r.start
                                cursorPosCount = 1
                            inc gotInWin
                            inc collected
                            if gotInWin == winQuota:
                                break

                    if gotInWin < winQuota:
                        hitChromEof = true
                        cursorPos = int64(chromLen)
                        cursorPosCount = 0
                        break

                if (not hitChromEof) and cursorPos < int64(chromLen):
                    if cursorPos < 0:
                        unreadGaps.add((lo: 0, skip_at_lo: 0, hi: chromLen))
                    else:
                        unreadGaps.add((lo: int(cursorPos), skip_at_lo: cursorPosCount, hi: chromLen))

                if collected < quota and unreadGaps.len > 0:
                    shuffle(unreadGaps)
                    var gapIdx = 0
                    while gapIdx < unreadGaps.len and collected < quota:
                        let gap = unreadGaps[gapIdx]
                        inc gapIdx
                        if gap.lo >= gap.hi:
                            continue
                        var skipAtLo = gap.skip_at_lo
                        var lastGapPos: int64 = -1
                        var lastGapPosCount = 0
                        var finishedGap = true
                        block backfillQuery:
                            var it = initXamIter(b, qrec, t.tid, gap.lo, gap.hi)
                            defer: it.close()
                            while it.next(r):
                                if r.flag.unmapped:
                                    continue
                                if r.start < int64(gap.lo):
                                    continue
                                if r.start >= int64(gap.hi):
                                    break
                                if r.start == int64(gap.lo) and skipAtLo > 0:
                                    dec skipAtLo
                                    continue

                                streamBamRecordDirect(sdata, r, read_seq, b_quals, n, interval, t0, write_run, gcOpen, gcFile)
                                if r.start == lastGapPos:
                                    inc lastGapPosCount
                                else:
                                    lastGapPos = r.start
                                    lastGapPosCount = 1
                                inc collected
                                if collected == quota:
                                    finishedGap = false
                                    let newSkip =
                                        if lastGapPos == int64(gap.lo): gap.skip_at_lo + lastGapPosCount
                                        else: lastGapPosCount
                                    if int(lastGapPos) < gap.hi:
                                        spareGaps.add((tid: t.tid, span: (lo: int(lastGapPos), skip_at_lo: newSkip, hi: gap.hi)))
                                    break
                        discard finishedGap

                    while gapIdx < unreadGaps.len:
                        if unreadGaps[gapIdx].lo < unreadGaps[gapIdx].hi:
                            spareGaps.add((tid: t.tid, span: unreadGaps[gapIdx]))
                        inc gapIdx
                elif not hasIdxStats:
                    for gap in unreadGaps:
                        if gap.lo < gap.hi:
                            spareGaps.add((tid: t.tid, span: gap))

                if (not hasIdxStats) and collected < quota:
                    carryShortfall = quota - collected

            if (not hasIdxStats) and carryShortfall > 0 and spareGaps.len > 0:
                shuffle(spareGaps)
                for item in spareGaps:
                    if carryShortfall <= 0:
                        break
                    let gap = item.span
                    if gap.lo >= gap.hi:
                        continue
                    var skipAtLo = gap.skip_at_lo
                    block topupQuery:
                        var it = initXamIter(b, qrec, item.tid, gap.lo, gap.hi)
                        defer: it.close()
                        while it.next(r):
                            if r.flag.unmapped:
                                continue
                            if r.start < int64(gap.lo):
                                continue
                            if r.start >= int64(gap.hi):
                                break
                            if r.start == int64(gap.lo) and skipAtLo > 0:
                                dec skipAtLo
                                continue

                            streamBamRecordDirect(sdata, r, read_seq, b_quals, n, interval, t0, write_run, gcOpen, gcFile)
                            dec carryShortfall
                            if carryShortfall == 0:
                                break

        echo fmt"Reads sampled from {inbam}: {n}"
        if gcOpen:
            gcFile.close()
        b.close()

proc fillSampledRead(dst: var FastqSampledRead, r: FastqReader, write_run: bool) {.inline.} =
    let seqLen = int(r.seqStr.l)
    let gc_n = countGcRaw(r.seqStr.s, seqLen)
    dst.read_len = seqLen
    dst.gc_perc = if seqLen > 0: gc_n.float / seqLen.float else: 0.0
    dst.qual.setLen(seqLen)
    for i in 0..<seqLen:
        let q = clamp(ord(r.qual.s[i]) - 33, 0, 255)
        dst.qual[i] = uint8(q)
    if write_run:
        let (qs, qe) = normFastqNameBounds(r.hdr.s, int(r.hdr.l))
        dst.run_key = extractRunKey(r.hdr.s, qs, qe)

proc streamFastqRecordDirect(sdata: var SampleStats, r: FastqReader, write_run: bool, gcOpen: bool, gcFile: var File) {.inline.} =
    let seqLen = int(r.seqStr.l)
    let gc_n = countGcRaw(r.seqStr.s, seqLen)
    let gc_perc = if seqLen > 0: gc_n.float / seqLen.float else: 0.0

    inc sdata.n_reads
    sdata.sum_readlen += seqLen
    if seqLen < sdata.min_readlen:
        sdata.min_readlen = seqLen
    for i in 0..<seqLen:
        let q = clamp(ord(r.qual.s[i]) - 33, 0, 255)
        sdata.base_q_hist[q] += 1
    sdata.sum_gc_perc += gc_perc

    if write_run:
        let (qs, qe) = normFastqNameBounds(r.hdr.s, int(r.hdr.l))
        let rkey = extractRunKey(r.hdr.s, qs, qe)
        if rkey.len > 0:
            sdata.read_names.incl(rkey)

    if gcOpen:
        gcFile.write(&"{sdata.gc_written_idx}\t{gc_perc.formatFloat(precision = 4)}\n")
        inc sdata.gc_written_idx

proc processFastqInputs(
    fq1Path: string,
    fq2Path: string,
    sampleArg: string,
    nthreads: int,
    max_reads: int,
    write_gc: bool,
    write_run: bool,
    outprefix: string,
    samplemeta: var OrderedTable[string, SampleStats]
) =
    let isPaired = fq2Path.len > 0
    let mysample = if sampleArg.len > 0: sampleArg else: deriveSampleName(fq1Path)

    echo "=== FASTQ INFO ==="
    echo fmt"Sample: {mysample}"
    echo fmt"FASTQ1: {fq1Path}"
    if isPaired:
        echo fmt"FASTQ2: {fq2Path}"
    echo "======================"

    var sdata = initSampleStats(isFastq = true, isPairedFastq = isPaired)

    var fq1: FastqReader
    var fq2: FastqReader
    openFastq(fq1, fq1Path, nthreads)
    defer: closeFastq(fq1)
    if isPaired:
        openFastq(fq2, fq2Path, nthreads)
    defer:
        if isPaired:
            closeFastq(fq2)

    let gcOutdir = fmt"{outprefix}.GC_stats"
    var gcFile: File
    var gcOpen = false
    if write_gc:
        createDir(gcOutdir)
        gcFile = open(fmt"{gcOutdir}/{mysample}.GC_stats.tsv", fmWrite)
        gcFile.write("READ_IDX\tGC_PERC\n")
        gcOpen = true
    defer:
        if gcOpen:
            gcFile.close()

    var
        reservoir: seq[FastqSampledRead]
        streamIdx: int64 = 0
        algL_w: float = 0.0
        nextSampleIdx: int64 = 0
        pendingHashes: HashSet[uint64]
        t0 = cpuTime()
        n = 0
        interval = 100000

    if max_reads > 0:
        reservoir = newSeqOfCap[FastqSampledRead](max_reads)

    template handleRecord(reader: FastqReader) =
        inc n
        var (dolog, log_msg) = progress_counter(n, interval, t0)
        if dolog:
            log("INFO", log_msg)

        if max_reads == -1:
            streamFastqRecordDirect(sdata, reader, write_run, gcOpen, gcFile)
        else:
            if streamIdx < int64(max_reads):
                var item: FastqSampledRead
                fillSampledRead(item, reader, write_run)
                reservoir.add(item)
                if streamIdx == int64(max_reads - 1):
                    algL_w = exp(ln(randOpen01()) / max_reads.float)
                    let denom = ln(1.0 - algL_w)
                    let skip = if denom < 0.0: int64(floor(ln(randOpen01()) / denom)) else: 0'i64
                    nextSampleIdx = int64(max_reads) + skip
            elif streamIdx == nextSampleIdx:
                let slot = rand(max_reads - 1)
                fillSampledRead(reservoir[slot], reader, write_run)
                algL_w = algL_w * exp(ln(randOpen01()) / max_reads.float)
                let denom = ln(1.0 - algL_w)
                let skip = if denom < 0.0: int64(floor(ln(randOpen01()) / denom)) else: 0'i64
                nextSampleIdx = streamIdx + 1'i64 + skip
            inc streamIdx

    if not isPaired:
        while fq1.nextRecord():
            inc sdata.total_fastq_reads
            handleRecord(fq1)
    else:
        while true:
            let got1 = fq1.nextRecord()
            let got2 = fq2.nextRecord()
            if not got1 and not got2:
                break

            if got1 and got2:
                sdata.total_fastq_reads += 2
                let (s1, e1) = normFastqNameBounds(fq1.hdr.s, int(fq1.hdr.l))
                let (s2, e2) = normFastqNameBounds(fq2.hdr.s, int(fq2.hdr.l))
                if sameNormQname(fq1.hdr.s, s1, e1, fq2.hdr.s, s2, e2):
                    sdata.paired_fastq_reads += 2
                else:
                    let h1 = hashNormQname(fq1.hdr.s, s1, e1)
                    if h1 in pendingHashes:
                        pendingHashes.excl(h1)
                        sdata.paired_fastq_reads += 2
                    else:
                        pendingHashes.incl(h1)

                    let h2 = hashNormQname(fq2.hdr.s, s2, e2)
                    if h2 in pendingHashes:
                        pendingHashes.excl(h2)
                        sdata.paired_fastq_reads += 2
                    else:
                        pendingHashes.incl(h2)

                handleRecord(fq1)
                handleRecord(fq2)
            elif got1:
                inc sdata.total_fastq_reads
                if pendingHashes.len > 0:
                    let (s1, e1) = normFastqNameBounds(fq1.hdr.s, int(fq1.hdr.l))
                    let h1 = hashNormQname(fq1.hdr.s, s1, e1)
                    if h1 in pendingHashes:
                        pendingHashes.excl(h1)
                        sdata.paired_fastq_reads += 2
                handleRecord(fq1)
            else:
                inc sdata.total_fastq_reads
                if pendingHashes.len > 0:
                    let (s2, e2) = normFastqNameBounds(fq2.hdr.s, int(fq2.hdr.l))
                    let h2 = hashNormQname(fq2.hdr.s, s2, e2)
                    if h2 in pendingHashes:
                        pendingHashes.excl(h2)
                        sdata.paired_fastq_reads += 2
                handleRecord(fq2)

    if max_reads > 0 and reservoir.len > 0:
        for item in reservoir:
            inc sdata.n_reads
            sdata.sum_readlen += item.read_len
            if item.read_len < sdata.min_readlen:
                sdata.min_readlen = item.read_len
            for q in item.qual:
                sdata.base_q_hist[int(q)] += 1
            sdata.sum_gc_perc += item.gc_perc
            if write_run and item.run_key.len > 0:
                sdata.read_names.incl(item.run_key)
            if gcOpen:
                gcFile.write(&"{sdata.gc_written_idx}\t{item.gc_perc.formatFloat(precision = 4)}\n")
                inc sdata.gc_written_idx

    if sdata.n_reads == 0:
        echo fmt"WARNING: No reads found in FASTQ input for {mysample}"
    else:
        echo fmt"Total FASTQ reads scanned: {sdata.total_fastq_reads} (sampled: {sdata.n_reads})"

    samplemeta[mysample] = sdata

proc main*() =
    echo fmt"Start Quick Reads Stats - VERSION {VERSION}"
    randomize()
    var opts = parseCmdLine()
    opts.logArgs()

    let max_reads = parseInt(opts.subset)
    let minq = parseInt(opts.minq)
    let nthreads = parseInt(opts.threads)
    let start_time = cpuTime()
    var samplemeta: OrderedTable[string, SampleStats]

    if opts.bam.len > 0:
        processBamInputs(opts.bam, opts.fasta, nthreads, max_reads, opts.write_read_gc, opts.write_run_stats, opts.out, samplemeta)
    else:
        processFastqInputs(opts.fastq1, opts.fastq2, opts.sample, nthreads, max_reads, opts.write_read_gc, opts.write_run_stats, opts.out, samplemeta)

    echo "=== SAVING OUTPUT STATS ==="
    var t0 = cpuTime()
    if opts.write_run_stats:
        samplemeta.save_run_stats(opts.out)
        echo fmt"Run stats saved in {elapsed_time(t0)}"
        t0 = cpuTime()

    samplemeta.save_seq_stats(minq, opts.out)
    echo fmt"Sequencing stats saved in {elapsed_time(t0)}"

    if opts.write_read_gc:
        echo "Per-read GC stats streamed to disk"

    echo fmt"Completed in {elapsed_time(start_time)}"

when isMainModule:
    main()
