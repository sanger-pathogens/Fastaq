from pyfastaq.intervals import Interval, merge_overlapping_in_list


def test_linear_interval_merge():
    class IntervalList(list):
        def pop(self, index=-1):
            raise AssertionError("Avoid shifting the remaining intervals")
    intervals = IntervalList([Interval(20, 22), Interval(4, 6), Interval(1, 3),
                              Interval(3, 5), Interval(21, 23)])
    merge_overlapping_in_list(intervals)
    assert intervals == [Interval(1, 6), Interval(20, 23)]
    merge_overlapping_in_list([])
