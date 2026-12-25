from pyfastaq.sequences import Fasta


def test_gap_threshold():
    record = Fasta('test', 'AANNCnnnTNNNN')
    gaps = record.gaps(min_length=3)
    assert [(g.start, g.end) for g in gaps] == [(5, 7), (9, 12)]
    assert [len(g) for g in record.gaps()] == [2, 3, 4]
