"""Selection must follow the displayed RF, including after a page change."""
import numpy as np
import pytest
import rf
from rf.rfstream import RFTrace
from matplotlib.backend_bases import KeyEvent, MouseEvent
from obspy import UTCDateTime

from seismic.receiver_fn import rf_handpick_tool as picker


def _trace(i, baz, duration=40):
    start = UTCDateTime(2020, 1, 1) + i * 60
    header = dict(network='XX', station='TEST', channel='BHR', sampling_rate=10.,
                  starttime=start, onset=start + 10, phase='P', rotation='ZRT',
                  event_id=str(i), distance=65., back_azimuth=baz)
    data = np.exp(-((np.arange(duration * 10 + 1) - 100) / 5.) ** 2)
    return RFTrace(data=data, header=header)


def _drag(ax, first, last):
    canvas = ax.figure.canvas
    for name, t, row in [('button_press_event', 1, first - 0.2),
                         ('motion_notify_event', 3, last + 0.2),
                         ('button_release_event', 3, last + 0.2)]:
        x, y = ax.transData.transform((t, row))
        canvas.callbacks.process(name, MouseEvent(name, canvas, x, y, button=1))


def test_handpick_pages(monkeypatch):
    """Pick, go back, deselect and pick the last trace on a partial page."""
    stream = rf.RFStream([_trace(i, baz) for i, baz in enumerate([70, 20, 40, 10, 50])])
    stream[0].stats.orig_back_azimuth = 30
    stream.append(_trace(5, 15, duration=20))
    pages = []

    def show(**kwargs):
        fig = picker.plt.gcf()
        ax = fig.axes[0]
        pages.append(len(ax.lines))
        if len(pages) == 1:
            _drag(ax, 1, 2)
        elif len(pages) == 2:
            _drag(ax, 1, 1)
            event = KeyEvent('key_press_event', fig.canvas, key='pageup')
            fig.canvas.callbacks.process(event.name, event)
        elif len(pages) == 3:
            assert ax.lines[0].get_color() == 'red'
            _drag(ax, 1, 1)
        elif len(pages) == 5:
            _drag(ax, 1, 1)
        picker.plt.close(fig)

    monkeypatch.setattr(picker.plt, 'show', show)
    ids = picker.pick_events(stream, 2)
    assert pages == [2, 2, 2, 2, 1]
    assert ids == ['1', '0', '4']
    assert stream[0].stats.back_azimuth == 70


def test_invalid_page_size():
    with pytest.raises(ValueError, match='positive'):
        picker.pick_events(rf.RFStream(), 0)


def test_empty_selection(monkeypatch):
    monkeypatch.setattr(picker.plt, 'show', lambda **kwargs: picker.plt.close())
    assert picker.pick_events(rf.RFStream([_trace(0, 10)]), 50) == []
