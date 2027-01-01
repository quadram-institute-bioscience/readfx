## Regression tests for writer options added in the "safe improvements" set:
## fastaWidth=0, stripComments, fillQuality, per-call format override,
## mutable writer.format, and FQRecordPtr.toRecord.

import unittest, os, strutils, sequtils
import ../readfx

let tmp = getTempDir() / "readfx_writer_options"
createDir(tmp)

let faPath = tmp / "in.fa"
let fqPath = tmp / "in.fq"
let longSeq = "ACGT".repeat(50)  # 200 bp
writeFile(faPath, ">s1 cmt here\nACGTACGTAC\n>s2\nGG\n>long desc\n" & longSeq & "\n")
writeFile(fqPath, "@r1 c1\nACGT\n+\nABCD\n@r2\nTT\n+\n##\n")

proc readBack(path: string): seq[FQRecord] =
  for r in readFQ(path): result.add r

# ---------------------------------------------------------------- fastaWidth
suite "fastaWidth":
  test "0 disables wrapping (FQRecord path)":
    let p = tmp / "w0.fa"
    var w = fastxWriter(fxfFasta, destination = fileDestination(p), fastaWidth = 0)
    w.writeRecord(name = "x", sequence = longSeq)
    w.close()
    check readFile(p) == ">x\n" & longSeq & "\n"

  test "0 disables wrapping (FQRecordPtr path)":
    let p = tmp / "w0p.fa"
    var w = fastxWriter(fxfFasta, destination = fileDestination(p), fastaWidth = 0)
    for r in readFQPtr(faPath): w.writeRecord(r)
    w.close()
    check readFile(p).splitLines().anyIt(it == longSeq)

  test "high(int32) still accepted and equivalent to 0":
    let a = tmp / "wa.fa"
    let b = tmp / "wb.fa"
    var w1 = fastxWriter(fxfFasta, destination = fileDestination(a), fastaWidth = 0)
    var w2 = fastxWriter(fxfFasta, destination = fileDestination(b), fastaWidth = high(int32))
    for r in readFQ(faPath):
      w1.writeRecord(r); w2.writeRecord(r)
    w1.close(); w2.close()
    check readFile(a) == readFile(b)

  test "default width 60 still wraps":
    let p = tmp / "w60.fa"
    var w = fastxWriter(fxfFasta, destination = fileDestination(p))
    w.writeRecord(name = "x", sequence = longSeq)
    w.close()
    let lines = readFile(p).strip().splitLines()
    check lines.len == 5          # header + 60+60+60+20
    check lines[1].len == 60
    check lines[4].len == 20

  test "negative width raises":
    expect ValueError:
      discard fastxWriter(fxfFasta, fastaWidth = -1)

  test "0 is accepted in FASTQ mode too":
    var w = fastxWriter(fxfFastq, destination = fileDestination(tmp / "x.fq"), fastaWidth = 0)
    w.close()

# ------------------------------------------------------------- stripComments
suite "stripComments":
  for fmt in [fxfFasta, fxfFastq]:
    for usePtr in [false, true]:
      test "strips comments fmt=" & $fmt & " ptr=" & $usePtr:
        let p = tmp / ("sc_" & $fmt & $usePtr & ".txt")
        var w = fastxWriter(fmt, destination = fileDestination(p), stripComments = true)
        if usePtr:
          for r in readFQPtr(fqPath): w.writeRecord(r)
        else:
          for r in readFQ(fqPath): w.writeRecord(r)
        w.close()
        let back = readBack(p)
        check back.len == 2
        check back[0].name == "r1"
        check back[0].comment == ""
        check back[0].sequence == "ACGT"
        check not readFile(p).contains("c1")

  test "default keeps comments":
    let p = tmp / "keep.fq"
    var w = fastxWriter(fxfFastq, destination = fileDestination(p))
    for r in readFQ(fqPath): w.writeRecord(r)
    w.close()
    check readBack(p)[0].comment == "c1"

  test "does not mutate the source record":
    var rec = FQRecord(name: "a", comment: "keep", sequence: "AC", quality: "II")
    var w = fastxWriter(fxfFastq, destination = fileDestination(tmp / "nm.fq"),
                        stripComments = true)
    w.writeRecord(rec)
    w.close()
    check rec.comment == "keep"

  test "flag can be toggled on an open writer":
    let p = tmp / "toggle.fa"
    var w = fastxWriter(fxfFasta, destination = fileDestination(p))
    w.writeRecord(name = "a", sequence = "A", comment = "c")
    w.stripComments = true
    w.writeRecord(name = "b", sequence = "A", comment = "c")
    w.close()
    check readFile(p) == ">a c\nA\n>b\nA\n"

# -------------------------------------------------------------- fillQuality
suite "fillQuality":
  for usePtr in [false, true]:
    test "FASTA to FASTQ synthesizes quality ptr=" & $usePtr:
      let p = tmp / ("fq_" & $usePtr & ".fq")
      var w = fastxWriter(fxfFastq, destination = fileDestination(p), fillQuality = 40)
      if usePtr:
        for r in readFQPtr(faPath): w.writeRecord(r)
      else:
        for r in readFQ(faPath): w.writeRecord(r)
      w.close()
      let back = readBack(p)
      check back.len == 3
      check back[0].quality == "IIIIIIIIII"
      check back[1].quality == "II"
      check back[2].quality == 'I'.repeat(200)
      for r in back: check r.quality.len == r.sequence.len

  test "boundary values 0 and 93":
    for (q, c) in [(0, '!'), (93, '~')]:
      let p = tmp / ("fb" & $q & ".fq")
      var w = fastxWriter(fxfFastq, destination = fileDestination(p), fillQuality = q)
      w.writeRecord(name = "x", sequence = "ACG")
      w.close()
      check readBack(p)[0].quality == c.repeat(3)

  test "existing quality is preserved":
    let p = tmp / "fpres.fq"
    var w = fastxWriter(fxfFastq, destination = fileDestination(p), fillQuality = 40)
    for r in readFQ(fqPath): w.writeRecord(r)
    w.close()
    let back = readBack(p)
    check back[0].quality == "ABCD"
    check back[1].quality == "##"

  test "mismatched quality length still raises":
    var w = fastxWriter(fxfFastq, destination = fileDestination(tmp / "mm.fq"), fillQuality = 40)
    expect ValueError:
      w.writeRecord(name = "x", sequence = "ACGT", quality = "II")
    w.close()

  test "disabled by default: missing quality raises":
    var w = fastxWriter(fxfFastq, destination = fileDestination(tmp / "off.fq"))
    expect ValueError:
      w.writeRecord(name = "x", sequence = "AC")
    w.close()

  test "ignored in FASTA mode":
    let p = tmp / "fafill.fa"
    var w = fastxWriter(fxfFasta, destination = fileDestination(p), fillQuality = 40)
    w.writeRecord(name = "x", sequence = "AC")
    w.close()
    check readFile(p) == ">x\nAC\n"

  test "out-of-range values raise":
    expect ValueError:
      discard fastxWriter(fxfFastq, fillQuality = 94)
    expect ValueError:
      discard fastxWriter(fxfFastq, fillQuality = -2)

  test "empty name still raises":
    var w = fastxWriter(fxfFastq, destination = fileDestination(tmp / "en.fq"), fillQuality = 30)
    expect ValueError:
      w.writeRecord(name = "", sequence = "AC")
    w.close()

  test "combined with stripComments and gzip":
    let p = tmp / "combo.fq.gz"
    var w = fastxWriter(fxfFastq, compression = true, destination = fileDestination(p),
                        stripComments = true, fillQuality = 30)
    for r in readFQPtr(faPath): w.writeRecord(r)
    w.close()
    let back = readBack(p)
    check back.len == 3
    check back[0].comment == ""
    check back[0].quality == '?'.repeat(10)

# --------------------------------------------------------- format override
suite "per-call format":
  test "override does not mutate writer.format":
    let p = tmp / "ov.txt"
    var w = fastxWriter(fxfFastq, destination = fileDestination(p))
    let rec = FQRecord(name: "s1", comment: "c", sequence: "ACGT", quality: "IIII")
    w.writeRecord(rec, fxfFasta)
    check w.format == fxfFastq
    w.writeRecord(rec)
    w.close()
    check readFile(p) == ">s1 c\nACGT\n@s1 c\nACGT\n+\nIIII\n"

  test "override on FQRecordPtr path":
    let p = tmp / "ovp.fa"
    var w = fastxWriter(fxfFastq, destination = fileDestination(p), fastaWidth = 0)
    for r in readFQPtr(fqPath): w.writeRecord(r, fxfFasta)
    w.close()
    check readFile(p) == ">r1 c1\nACGT\n>r2\nTT\n"

  test "override to FASTQ validates quality":
    var w = fastxWriter(fxfFasta, destination = fileDestination(tmp / "ovq.txt"))
    expect ValueError:
      w.writeRecord(FQRecord(name: "x", sequence: "AC"), fxfFastq)
    w.close()

  test "override to FASTQ honours fillQuality":
    let p = tmp / "ovf.fq"
    var w = fastxWriter(fxfFasta, destination = fileDestination(p), fillQuality = 40)
    w.writeRecord(FQRecord(name: "x", sequence: "AC"), fxfFastq)
    w.close()
    check readFile(p) == "@x\nAC\n+\nII\n"

  test "mutating writer.format between records is supported":
    let p = tmp / "mut.txt"
    var w = fastxWriter(fxfFasta, destination = fileDestination(p))
    w.writeRecord(name = "a", sequence = "AC")
    w.format = fxfFastq
    w.writeRecord(name = "b", sequence = "AC", quality = "II")
    w.format = fxfFasta
    w.writeRecord(name = "c", sequence = "G")
    w.close()
    check readFile(p) == ">a\nAC\n@b\nAC\n+\nII\n>c\nG\n"

# ------------------------------------------------------------------ toRecord
suite "toRecord":
  test "copies all fields":
    var kept: seq[FQRecord]
    for r in readFQPtr(fqPath): kept.add r.toRecord
    check kept.len == 2
    check kept[0].name == "r1"
    check kept[0].comment == "c1"
    check kept[0].sequence == "ACGT"
    check kept[0].quality == "ABCD"
    check kept[1].comment == ""

  test "stored records survive later iterations":
    var kept: seq[FQRecord]
    for r in readFQPtr(faPath): kept.add r.toRecord
    check kept[0].sequence == "ACGTACGTAC"
    check kept[1].sequence == "GG"
    check kept[2].sequence == longSeq
    check kept[0].quality == ""

  test "matches readFQ output":
    var a, b: seq[FQRecord]
    for r in readFQPtr(fqPath): a.add r.toRecord
    for r in readFQ(fqPath): b.add r
    check a.len == b.len
    for i in 0 ..< a.len:
      check a[i].name == b[i].name
      check a[i].comment == b[i].comment
      check a[i].sequence == b[i].sequence
      check a[i].quality == b[i].quality

  test "nil/empty pointer record gives empty strings":
    let r = FQRecordPtr().toRecord
    check r.name == "" and r.sequence == "" and r.quality == "" and r.comment == ""

# ----------------------------------------------------------- paired writers
suite "paired writers forward new options":
  test "pairedFastxWriter stripComments + fillQuality":
    let a = tmp / "p1.fq"
    let b = tmp / "p2.fq"
    var w = pairedFastxWriter(fileDestination(a), fileDestination(b),
                              stripComments = true, fillQuality = 40)
    w.writePair(FQPair(read1: FQRecord(name: "x/1", comment: "c", sequence: "AC"),
                       read2: FQRecord(name: "x/2", comment: "c", sequence: "GT")))
    w.close()
    check readFile(a) == "@x/1\nAC\n+\nII\n"
    check readFile(b) == "@x/2\nGT\n+\nII\n"

  test "interleavedFastxWriter fastaWidth=0 + stripComments":
    let p = tmp / "il.fa"
    var w = interleavedFastxWriter(fileDestination(p), format = fxfFasta,
                                   fastaWidth = 0, stripComments = true)
    w.writePair(FQPair(read1: FQRecord(name: "x/1", comment: "c", sequence: longSeq),
                       read2: FQRecord(name: "x/2", comment: "c", sequence: "GT")))
    w.close()
    check readFile(p) == ">x/1\n" & longSeq & "\n>x/2\nGT\n"

  test "paired FASTQ without fillQuality still raises":
    var w = interleavedFastxWriter(fileDestination(tmp / "ilq.fq"))
    expect ValueError:
      w.writePair(FQPair(read1: FQRecord(name: "x/1", sequence: "AC"),
                         read2: FQRecord(name: "x/2", sequence: "GT")))
    w.close()

removeDir(tmp)
