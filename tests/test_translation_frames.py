from pyfastaq.sequences import Fasta


def test_translation_frames():
    for frame in (0, 1, 2):
        sequence = "A" * frame + "ATGAAA"
        for suffix in ("", "A", "AA"):
            assert Fasta("read", sequence + suffix).translate(frame).seq == "MK"
