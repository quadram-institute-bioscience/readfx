## Fastx writer utilities for buffered FASTA/FASTQ output.
## =======================================================
##
## This module provides an efficient `FastxWriter` abstraction that supports:
## - FASTA or FASTQ formatting
## - Plain-text or gzip-compressed output
## - File or stdout destination
## - Buffered chunked writes for throughput
##
## Typical usage:
##
## ```nim
## import readfx/writer
## import readfx/seqtypes
##
## var w = fastxWriter(
##   format = fxfFastq,
##   compression = true,
##   destination = fileDestination("out.fastq.gz"),
##   bufferSize = 4 * 1024 * 1024,
##   compressionLevel = 6
## )
## defer: w.close()
##
## w.writeRecord(FQRecord(name: "r1", sequence: "ACGT", quality: "IIII"))
## ```
import std/[os, osproc, streams]
from gzfast import GzFastWriter, GzFastWriteConfig, defaultGzFastWriteConfig,
  openGzFastWriter, writeData, flush, close

import ../readfx/seqtypes

const
  DefaultBufferSize* = 4 * 1024 * 1024
  DefaultCompressionLevel* = 6
  DefaultFastaWidth* = 60

type
  ## Output format emitted by `FastxWriter`.
  FastxFormat* = enum
    fxfFasta, ## Emit FASTA records
    fxfFastq  ## Emit FASTQ records

  ## Destination kind used by `FastxDestination`.
  FastxDestinationKind* = enum
    fxdStdout, ## Write to stdout
    fxdFile    ## Write to file path

  ## Destination configuration for `FastxWriter`.
  FastxDestination* = object
    case kind*: FastxDestinationKind
    of fxdStdout:
      discard
    of fxdFile:
      path*: string

  FastxBackend = enum
    fxbPlain,
    fxbGzip,
    fxbPigz

  ## Buffered writer for FASTA/FASTQ output.
  ##
  ## Use `fastxWriter` to initialize this object, then call:
  ## - `writeRecord` repeatedly
  ## - `flush` optionally
  ## - `close` once at the end
  FastxWriter* = object
    format*: FastxFormat
    compression*: bool
    destination*: FastxDestination
    bufferSize*: int
    compressionLevel*: int
    compressionThreads*: int
    fastaWidth*: int       ## FASTA line width; 0 = no wrapping
    stripComments*: bool   ## If true, header comments are never written
    fillQuality*: int      ## Phred score used to synthesize FASTQ qualities for
                           ## records without quality (FASTA input); -1 = off
    isOpen*: bool
    backend: FastxBackend
    plainFile: File
    gzWriter: GzFastWriter
    pigzProc: Process
    pigzInput: Stream
    ownsPlainHandle: bool
    outputBuffer: string

  PairedFastxLayout* = enum
    fxpSplit, ## R1 and R2 go to separate destinations
    fxpInterleaved ## R1 followed by R2 in one destination

  PairedFastxWriter* = object
    ## Owns one or two FastxWriters. Do not copy an open writer.
    ## Pair writes are not atomic across destinations: an I/O error may leave
    ## unequal output counts. After such an error, only close is permitted.
    layout: PairedFastxLayout
    first, second: FastxWriter
    open: bool
    failed: bool
    checkNames: bool

proc stdoutDestination*(): FastxDestination =
  ## Create a stdout destination descriptor.
  ##
  ## Returns:
  ##   `FastxDestination(kind: fxdStdout)`
  result = FastxDestination(kind: fxdStdout)

proc fileDestination*(path: string): FastxDestination =
  ## Create a file destination descriptor.
  ##
  ## Args:
  ##   path: Output file path
  ##
  ## Returns:
  ##   `FastxDestination(kind: fxdFile, path: path)`
  result = FastxDestination(kind: fxdFile, path: path)

proc appendWrappedSequence(dst: var string, sequence: string, width: int) =
  if width <= 0:
    dst.add(sequence)
    dst.add('\n')
    return

  var i = 0
  while i < sequence.len:
    let j = min(i + width, sequence.len)
    dst.add(sequence[i ..< j])
    dst.add('\n')
    i = j

proc ensureOpen(w: FastxWriter) =
  if not w.isOpen:
    raise newException(IOError, "FastxWriter is closed")

proc writeChunkPlain(w: var FastxWriter, data: string) =
  if data.len == 0:
    return
  let written = writeBuffer(w.plainFile, cast[pointer](unsafeAddr data[0]), data.len)
  if written != data.len:
    raise newException(IOError, "Short write on plain output stream")

proc writeChunkGzip(w: var FastxWriter, data: string) =
  if data.len == 0:
    return
  discard w.gzWriter.writeData(cast[pointer](unsafeAddr data[0]), data.len)

proc writeChunkPigz(w: var FastxWriter, data: string) =
  if data.len == 0:
    return
  if w.pigzInput.isNil:
    raise newException(IOError, "pigz input stream is not available")
  w.pigzInput.writeData(cast[pointer](unsafeAddr data[0]), data.len)

proc flush*(w: var FastxWriter) =
  ## Flush pending buffered bytes to the destination stream.
  ##
  ## Notes:
  ##   This writes the current application buffer. For gzip streams, final trailer
  ##   bytes are emitted during `close`.
  ensureOpen(w)
  if w.outputBuffer.len == 0:
    return

  case w.backend
  of fxbPlain:
    writeChunkPlain(w, w.outputBuffer)
  of fxbGzip:
    writeChunkGzip(w, w.outputBuffer)
  of fxbPigz:
    writeChunkPigz(w, w.outputBuffer)
    w.pigzInput.flush()

  w.outputBuffer.setLen(0)

proc maybeFlushBuffer(w: var FastxWriter) =
  if w.outputBuffer.len >= w.bufferSize:
    w.flush()

proc appendQualityOrFill(dst: var string, qualLen, seqLen, fill: int) {.inline.} =
  ## Append `seqLen` synthetic quality chars when the record has no quality.
  if qualLen == 0 and fill >= 0:
    let oldLen = dst.len
    dst.setLen(oldLen + seqLen)
    if seqLen > 0:
      for k in oldLen ..< oldLen + seqLen: dst[k] = chr(fill + 33)

proc appendFastqRecord(dst: var string, record: FQRecord, strip = false, fill = -1) =
  dst.add('@')
  dst.add(record.name)
  if not strip and record.comment.len > 0:
    dst.add(' ')
    dst.add(record.comment)
  dst.add('\n')
  dst.add(record.sequence)
  dst.add("\n+\n")
  dst.add(record.quality)
  dst.appendQualityOrFill(record.quality.len, record.sequence.len, fill)
  dst.add('\n')

proc appendPtr(dst: var string, p: ptr char, len: int) {.inline.} =
  ## Append `len` bytes from a pointer field, avoiding an intermediate
  ## string allocation. Nil pointers and non-positive lengths are no-ops.
  if p.isNil or len <= 0:
    return
  let oldLen = dst.len
  dst.setLen(oldLen + len)
  copyMem(dst[oldLen].addr, p, len)

proc appendWrappedSequencePtr(dst: var string, p: ptr char, len: int, width: int) =
  ## FASTA line wrapping directly from a pointer field.
  if width <= 0:
    dst.appendPtr(p, len)
    dst.add('\n')
    return

  var i = 0
  while i < len:
    let j = min(i + width, len)
    dst.appendPtr(addr cast[ptr UncheckedArray[char]](p)[i], j - i)
    dst.add('\n')
    i = j

proc appendFastqRecord(dst: var string, record: FQRecordPtr, strip = false, fill = -1) =
  dst.add('@')
  dst.appendPtr(record.name, record.nameLen)
  if not strip and record.commentLen > 0:
    dst.add(' ')
    dst.appendPtr(record.comment, record.commentLen)
  dst.add('\n')
  dst.appendPtr(record.sequence, record.sequenceLen)
  dst.add("\n+\n")
  dst.appendPtr(record.quality, record.qualityLen)
  dst.appendQualityOrFill(record.qualityLen, record.sequenceLen, fill)
  dst.add('\n')

proc appendFastaRecord(dst: var string, record: FQRecordPtr, width: int, strip = false) =
  dst.add('>')
  dst.appendPtr(record.name, record.nameLen)
  if not strip and record.commentLen > 0:
    dst.add(' ')
    dst.appendPtr(record.comment, record.commentLen)
  dst.add('\n')
  appendWrappedSequencePtr(dst, record.sequence, record.sequenceLen, width)

proc appendFastaRecord(dst: var string, record: FQRecord, width: int, strip = false) =
  dst.add('>')
  dst.add(record.name)
  if not strip and record.comment.len > 0:
    dst.add(' ')
    dst.add(record.comment)
  dst.add('\n')
  appendWrappedSequence(dst, record.sequence, width)

proc validateRecord(w: FastxWriter, record: FQRecord, format: FastxFormat) =
  if record.name.len == 0:
    raise newException(ValueError, "Record name cannot be empty")

  case format
  of fxfFastq:
    if record.quality.len == 0:
      if w.fillQuality >= 0:
        return
      raise newException(ValueError, "FASTQ output requires a non-empty quality string")
    if record.quality.len != record.sequence.len:
      raise newException(ValueError, "FASTQ quality length must match sequence length")
  of fxfFasta:
    discard

proc validateRecord(w: FastxWriter, record: FQRecordPtr, format: FastxFormat) =
  if record.nameLen == 0:
    raise newException(ValueError, "Record name cannot be empty")

  case format
  of fxfFastq:
    if record.qualityLen == 0:
      if w.fillQuality >= 0:
        return
      raise newException(ValueError, "FASTQ output requires a non-empty quality string")
    if record.qualityLen != record.sequenceLen:
      raise newException(ValueError, "FASTQ quality length must match sequence length")
  of fxfFasta:
    discard

proc writeRecordImpl[T: FQRecord | FQRecordPtr](w: var FastxWriter, record: T,
    format: FastxFormat) {.inline.} =
  ensureOpen(w)
  validateRecord(w, record, format)
  case format
  of fxfFastq:
    appendFastqRecord(w.outputBuffer, record, w.stripComments, w.fillQuality)
  of fxfFasta:
    appendFastaRecord(w.outputBuffer, record, w.fastaWidth, w.stripComments)
  maybeFlushBuffer(w)

proc writeRecord*(w: var FastxWriter, record: FQRecord, format: FastxFormat) =
  ## Write one record in an explicit `format`, overriding `w.format` for this
  ## call only (the writer is not mutated). Useful for mixed FASTA/FASTQ output.
  ## Note: mutating `w.format` directly between calls is also supported.
  writeRecordImpl(w, record, format)

proc writeRecord*(w: var FastxWriter, record: FQRecordPtr, format: FastxFormat) =
  ## Pointer-based counterpart of `writeRecord(w, FQRecord, format)`.
  writeRecordImpl(w, record, format)

proc writeRecord*(w: var FastxWriter, record: FQRecord) =
  ## Append one record to the writer.
  ##
  ## Args:
  ##   w: Writer instance
  ##   record: Record to write
  ##
  ## Raises:
  ##   IOError: If the writer is closed or I/O fails
  ##   ValueError: If record validation fails for selected format
  writeRecord(w, record, w.format)

proc writeRecord*(
    w: var FastxWriter,
    name: string,
    sequence: string,
    quality: string = "",
    comment: string = ""
  ) =
  ## Convenience overload to write from scalar fields.
  ##
  ## Args:
  ##   w: Writer instance
  ##   name: Record identifier
  ##   sequence: Sequence string
  ##   quality: FASTQ quality string (required for FASTQ mode)
  ##   comment: Optional header comment
  writeRecord(w, FQRecord(name: name, sequence: sequence, quality: quality, comment: comment))

proc writeRecord*(w: var FastxWriter, record: FQRecordPtr) =
  ## Append one pointer-based record to the writer (zero-copy).
  ##
  ## Fields are copied straight from the pointers into the output buffer
  ## using their cached lengths, without materializing Nim strings — the
  ## high-throughput counterpart to `readFQPtr` and friends.
  ##
  ## Args:
  ##   w: Writer instance
  ##   record: Pointer-based record (e.g. from `readFQPtr`)
  ##
  ## Notes:
  ##   Pointer fields are read immediately at call time and must still be
  ##   valid — call this before advancing the reading iterator.
  ##
  ## Raises:
  ##   IOError: If the writer is closed or I/O fails
  ##   ValueError: If record validation fails for selected format
  writeRecord(w, record, w.format)

proc close*(w: var FastxWriter) =
  ## Flush and close the writer stream.
  ##
  ## It is safe to call `close` multiple times, including after an I/O error.
  ## Cleanup is attempted even if flushing fails; the first error is reported.
  if not w.isOpen:
    return

  var error: ref CatchableError
  template attemptCleanup(action: untyped) =
    try:
      action
    except CatchableError as e:
      if error == nil:
        error = e

  attemptCleanup(w.flush())

  case w.backend
  of fxbPlain:
    if w.ownsPlainHandle and w.plainFile != nil:
      attemptCleanup(flushFile(w.plainFile))
      attemptCleanup(close(w.plainFile))
    elif w.plainFile != nil:
      attemptCleanup(flushFile(w.plainFile))
  of fxbGzip:
    if w.gzWriter != nil:
      attemptCleanup(w.gzWriter.close())
  of fxbPigz:
    if w.pigzInput != nil:
      attemptCleanup(w.pigzInput.flush())
      attemptCleanup(w.pigzInput.close())
    if w.pigzProc != nil:
      attemptCleanup:
        let rc = waitForExit(w.pigzProc)
        if rc != 0:
          raise newException(IOError, "pigz exited with code " & $rc)
      attemptCleanup(close(w.pigzProc))

  w.plainFile = nil
  w.gzWriter = nil
  w.pigzInput = nil
  w.pigzProc = nil
  w.isOpen = false
  w.outputBuffer.setLen(0)
  if error != nil:
    raise error

proc gzipWriterConfig(level: int): GzFastWriteConfig =
  result = defaultGzFastWriteConfig()
  result.level = level

proc tryStartPigzWriter(w: var FastxWriter, destination: FastxDestination): bool =
  if destination.kind != fxdFile:
    return false

  let pigzPath = findExe("pigz")
  if pigzPath.len == 0:
    return false

  let cmd = pigzPath.quoteShell &
            " -p " & $w.compressionThreads &
            " -" & $w.compressionLevel &
            " -c > " & destination.path.quoteShell

  try:
    w.pigzProc = startProcess(cmd, options = {poEvalCommand})
    w.pigzInput = inputStream(w.pigzProc)
    if w.pigzInput == nil:
      close(w.pigzProc)
      w.pigzProc = nil
      return false
    w.backend = fxbPigz
    return true
  except CatchableError:
    if w.pigzProc != nil:
      close(w.pigzProc)
      w.pigzProc = nil
    w.pigzInput = nil
    return false

proc fastxWriter*(
    format: FastxFormat,
    compression: bool = false,
    destination: FastxDestination = stdoutDestination(),
    bufferSize: int = DefaultBufferSize,
    compressionLevel: int = DefaultCompressionLevel,
    compressionThreads: int = 1,
    fastaWidth: int = DefaultFastaWidth,
    stripComments: bool = false,
    fillQuality: int = -1
  ): FastxWriter =
  ## Create and open a configured FASTA/FASTQ writer.
  ##
  ## Args:
  ##   format: Output format (`fxfFasta` or `fxfFastq`)
  ##   compression: Enable gzip compression for output stream
  ##   destination: Output destination (stdout or file)
  ##   bufferSize: Application-level output buffer size in bytes
  ##   compressionLevel: gzip compression level (0..9)
  ##   compressionThreads: Requested compression threads.
  ##     If `> 1`, the writer attempts to use `pigz` for file destinations and
  ##     gracefully falls back to built-in gzfast compression when `pigz` is not
  ##     available or cannot be started.
  ##   fastaWidth: FASTA sequence line width (FASTA mode only); 0 = no wrapping
  ##   stripComments: Omit header comments from every written record (no copy)
  ##   fillQuality: Phred score (0..93) used to synthesize qualities when a
  ##     record without quality is written as FASTQ; -1 (default) disables this
  ##     and such records raise `ValueError`
  ##
  ## Thread safety:
  ##   A `FastxWriter` is NOT thread-safe. Do not share one instance across
  ##   threads; have workers return records/strings and write from one thread.
  ##
  ## Returns:
  ##   Initialized `FastxWriter`
  ##
  ## Raises:
  ##   IOError: If destination stream cannot be opened
  ##   ValueError: If configuration values are invalid
  if bufferSize <= 0:
    raise newException(ValueError, "bufferSize must be > 0")
  if compressionLevel < 0 or compressionLevel > 9:
    raise newException(ValueError, "compressionLevel must be between 0 and 9")
  if compressionThreads <= 0:
    raise newException(ValueError, "compressionThreads must be > 0")
  if fastaWidth < 0:
    raise newException(ValueError, "fastaWidth must be >= 0 (0 = no wrapping)")
  if fillQuality < -1 or fillQuality > 93:
    raise newException(ValueError, "fillQuality must be -1 (off) or 0..93")

  result.format = format
  result.compression = compression
  result.destination = destination
  result.bufferSize = bufferSize
  result.compressionLevel = compressionLevel
  result.compressionThreads = compressionThreads
  result.fastaWidth = fastaWidth
  result.stripComments = stripComments
  result.fillQuality = fillQuality
  result.outputBuffer = newStringOfCap(min(bufferSize, 128 * 1024))

  if compression:
    if result.compressionThreads > 1 and result.tryStartPigzWriter(destination):
      discard
    else:
      result.backend = fxbGzip
      let config = gzipWriterConfig(compressionLevel)
      case destination.kind
      of fxdFile:
        if destination.path.len == 0:
          raise newException(ValueError, "Destination path cannot be empty")
        result.gzWriter = openGzFastWriter(destination.path, config)
      of fxdStdout:
        result.gzWriter = openGzFastWriter(stdout, config, ownsOutput = false)
  else:
    result.backend = fxbPlain
    case destination.kind
    of fxdFile:
      if destination.path.len == 0:
        raise newException(ValueError, "Destination path cannot be empty")
      if not open(result.plainFile, destination.path, fmWrite):
        raise newException(IOError, "Cannot open output file: " & destination.path)
      result.ownsPlainHandle = true
    of fxdStdout:
      result.plainFile = stdout
      result.ownsPlainHandle = false

  result.isOpen = true

proc isOpen*(w: PairedFastxWriter): bool =
  ## Whether the paired writer still owns open streams, including after failure.
  w.open

proc ensureOpen(w: PairedFastxWriter) =
  if not w.open:
    raise newException(IOError, "Paired writer is closed")
  if w.failed:
    raise newException(IOError, "Paired writer failed; close it before continuing")

proc pairedFastxWriter*(
    destination1, destination2: FastxDestination,
    format: FastxFormat = fxfFastq,
    compression: bool = false,
    bufferSize: int = DefaultBufferSize,
    compressionLevel: int = DefaultCompressionLevel,
    compressionThreads: int = 1,
    fastaWidth: int = DefaultFastaWidth,
    stripComments: bool = false,
    fillQuality: int = -1,
    checkNames: bool = false
  ): PairedFastxWriter =
  ## Open split paired output. Each mate uses the same format/compression.
  ## At most one destination can be stdout. Both records are validated before
  ## either is buffered. Name checking accepts matching IDs or /1 and /2 suffixes.
  if destination1.kind == fxdStdout and destination2.kind == fxdStdout:
    raise newException(ValueError, "Split paired output requires distinct destinations")
  for destination in [destination1, destination2]:
    if destination.kind == fxdFile and destination.path.len == 0:
      raise newException(ValueError, "Destination path cannot be empty")
  if destination1.kind == fxdFile and destination2.kind == fxdFile:
    if normalizedPath(absolutePath(destination1.path)) ==
        normalizedPath(absolutePath(destination2.path)):
      raise newException(ValueError, "Split paired output requires distinct file paths")
    if fileExists(destination1.path) and fileExists(destination2.path) and
        sameFile(destination1.path, destination2.path):
      raise newException(ValueError, "Split paired output destinations refer to the same file")
  result.first = fastxWriter(format, compression, destination1, bufferSize,
    compressionLevel, compressionThreads, fastaWidth, stripComments, fillQuality)
  try:
    result.second = fastxWriter(format, compression, destination2, bufferSize,
      compressionLevel, compressionThreads, fastaWidth, stripComments, fillQuality)
  except CatchableError:
    try:
      result.first.close()
    except CatchableError:
      discard
    raise
  result.layout = fxpSplit
  result.checkNames = checkNames
  result.open = true

proc interleavedFastxWriter*(
    destination: FastxDestination = stdoutDestination(),
    format: FastxFormat = fxfFastq,
    compression: bool = false,
    bufferSize: int = DefaultBufferSize,
    compressionLevel: int = DefaultCompressionLevel,
    compressionThreads: int = 1,
    fastaWidth: int = DefaultFastaWidth,
    stripComments: bool = false,
    fillQuality: int = -1,
    checkNames: bool = false
  ): PairedFastxWriter =
  ## Open one output stream, writing each pair in R1/R2 order.
  ## Pointer fields are consumed immediately by writePair, before it returns.
  result.first = fastxWriter(format, compression, destination, bufferSize,
    compressionLevel, compressionThreads, fastaWidth, stripComments, fillQuality)
  result.layout = fxpInterleaved
  result.checkNames = checkNames
  result.open = true

proc checkPairNames(w: PairedFastxWriter, name1, name2: string) =
  if not w.checkNames:
    return
  let first = if name1.len >= 2 and name1[^2..^1] in ["/1", " 1"]: name1[0..^3] else: name1
  let second = if name2.len >= 2 and name2[^2..^1] in ["/2", " 2"]: name2[0..^3] else: name2
  if first != second:
    raise newException(ValueError, "Pair name mismatch: '" & name1 & "' != '" & name2 & "'")

proc validatePair(w: PairedFastxWriter, pair: FQPair) =
  w.first.validateRecord(pair.read1, w.first.format)
  w.first.validateRecord(pair.read2, w.first.format)
  w.checkPairNames(pair.read1.name, pair.read2.name)

proc validatePair(w: PairedFastxWriter, pair: FQPairPtr) =
  w.first.validateRecord(pair.read1, w.first.format)
  w.first.validateRecord(pair.read2, w.first.format)
  if w.checkNames:
    # Cached lengths exclude the terminating NUL.
    var name1 = newString(pair.read1.nameLen)
    var name2 = newString(pair.read2.nameLen)
    copyMem(addr name1[0], pair.read1.name, name1.len)
    copyMem(addr name2[0], pair.read2.name, name2.len)
    w.checkPairNames(name1, name2)

template writeValidatedPair(w, pair: untyped) =
  ensureOpen(w)
  validatePair(w, pair)
  try:
    w.first.writeRecord(pair.read1)
    if w.layout == fxpSplit:
      w.second.writeRecord(pair.read2)
    else:
      w.first.writeRecord(pair.read2)
  except CatchableError:
    w.failed = true
    raise

proc writePair*(w: var PairedFastxWriter, pair: FQPair) =
  ## Validate both mates, then write them in order. Validation errors leave
  ## the writer usable; output errors mark it failed and must be propagated.
  writeValidatedPair(w, pair)

proc writePair*(w: var PairedFastxWriter, pair: FQPairPtr) =
  ## Consume both pointer records immediately; no pointers are retained.
  writeValidatedPair(w, pair)

proc flush*(w: var PairedFastxWriter) =
  ## Flush application buffers. Gzip trailers are finalized by close.
  ensureOpen(w)
  try:
    w.first.flush()
    if w.layout == fxpSplit:
      w.second.flush()
  except CatchableError:
    w.failed = true
    raise

proc close*(w: var PairedFastxWriter) =
  ## Close both streams even if one close fails; report the first error.
  ## Safe to call repeatedly. Close is allowed after a write/flush failure.
  if not w.open:
    return
  var error: ref CatchableError
  try:
    w.first.close()
  except CatchableError as e:
    error = e
  if w.layout == fxpSplit:
    try:
      w.second.close()
    except CatchableError as e:
      if error == nil:
        error = e
  w.open = false
  if error != nil:
    w.failed = true
    raise error
