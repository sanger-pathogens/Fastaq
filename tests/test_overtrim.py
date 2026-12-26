from pyfastaq.sequences import Fasta, Fastq


def test_overtrim():
    fasta = Fasta("read", "ACGT")
    fastq = Fastq("read", "ACGT", "abcd")
    for read in (fasta, fastq):
        read.trim(0, 5)
        assert read.seq == ""
    assert fastq.qual == ""
