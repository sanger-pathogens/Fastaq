import math

from pyfastaq.sequences import Fasta


def test_undefined_gc():
    for seq in ("", "NnnN"):
        read = Fasta("masked", seq)
        assert math.isnan(read.gc_content())
        assert math.isnan(read.gc_content(as_decimal=False))
    assert Fasta("at", "ATNN").gc_content() == 0
    assert Fasta("mixed", "GcATNN").gc_content(as_decimal=False) == 50
