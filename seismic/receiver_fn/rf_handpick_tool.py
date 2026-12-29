#!/usr/bin/env python
"""Simple tool for hand picking functions from RF plots. Selected plots event IDs are exported
to text file for later use as RF filter in other tools and workflows.
"""
import argparse
import os
import logging

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.widgets import RectangleSelector

import rf

from seismic.receiver_fn import rf_reader
import seismic.receiver_fn.rf_util as rf_util
import seismic.receiver_fn.rf_plot_utils as rf_plot_utils

# pylint: disable=invalid-name, logging-format-interpolation


log = logging.getLogger(__name__)


def on_select(e_down, e_up, select_mask):
    """Event handler for RectangleSelector

    :param e_down: Button down event for start of rectangle
    :type e_down: matplotlib.backend_bases.MouseEvent
    :param e_up: Button up event for end of rectangle
    :type e_up: matplotlib.backend_bases.MouseEvent
    :param select_mask: Boolean mask of selected state of each receiver function in the plot
    :type select_mask: numpy.array(bool)
    """
    assert e_up.inaxes == e_down.inaxes, "Up event in different axes, xy data may be incorrect!"
    log.debug("on_select ({}, {}) to ({}, {})".format(e_down.xdata, e_down.ydata, e_up.xdata, e_up.ydata))
    min_y = np.round(np.min([e_down.ydata, e_up.ydata])).astype(int)
    max_y = np.round(np.max([e_down.ydata, e_up.ydata])).astype(int)
    toggle_range = (max(0, min_y - 1), max(0, min(len(select_mask), max_y)))
    select_mask[toggle_range[0]:toggle_range[1]] = ~select_mask[toggle_range[0]:toggle_range[1]]


def pick_events(stream, page_size):
    """Review a station in pages and return event IDs in displayed order."""
    if page_size < 1:
        raise ValueError("Page size must be positive")
    if not stream:
        return []

    # Apply the plot's ordering, time window and length filter once for the
    # entire station. Otherwise page boundaries could change which rows load.
    ordered = rf_plot_utils.revert_baz(stream)
    trimmed = ordered.slice2(-10., 30., reftime='onset')
    traces = rf_util.get_stackable_stream(trimmed) if trimmed else trimmed
    if len(traces) != len(stream):
        log.warning("Traces omitted outside the common plot length: %d",
                    len(stream) - len(traces))

    selected = np.zeros(len(traces), dtype=bool)
    start = 0
    while start < len(traces):
        stop = min(start + page_size, len(traces))
        # A slice of the station mask is a view, including on the last page.
        step = _show_page(traces[start:stop], selected[start:stop],
                          start, len(traces))
        start = max(0, start - page_size) if step < 0 else stop
    return [str(tr.stats.event_id) for tr, keep in zip(traces, selected) if keep]


def _show_page(page, mask, start, total):
    """Show one page. Closing it advances, Page Up revisits the prior page."""
    fig = rf_plot_utils.plot_rf_stack(page, time_window=None)
    fig.set_size_inches(8, 9)
    # Reserve space for navigation and axis labels, including on dense pages.
    positions = [axis.get_position().bounds for axis in fig.axes]
    for axis, (x, y, width, height) in zip(fig.axes, positions):
        if x == positions[0][0]:  # leave a gap between time and azimuth ticks
            width *= 0.98
        axis.set_position([x, 0.04 + 0.9 * y, width, 0.9 * height])
    ax = fig.axes[0]
    if len(ax.lines) != len(mask):
        plt.close(fig)
        raise ValueError("Expected one plotted trace per event")
    title = "Rows {}-{} of {}   |   Page Up: back   Page Down / close: {}"
    fig.text(0.02, 0.985, title.format(start + 1, start + len(mask),
                                     total, 'next' if start + len(mask) < total else 'finish'),
             va='top', fontsize=9)
    step = 1

    def refresh():
        for line, keep in zip(ax.lines, mask):
            line.set_color('red' if keep else 'black')
        fig.canvas.draw_idle()

    def toggle(down, up):
        on_select(down, up, mask)
        refresh()

    def navigate(event):
        nonlocal step
        if event.key == 'pageup' and start:
            step = -1
        elif event.key != 'pagedown':
            return
        plt.close(fig)

    refresh()
    selector = RectangleSelector(ax, toggle, button=1)
    cid = fig.canvas.mpl_connect('key_press_event', navigate)
    try:
        plt.show(block=True)
    finally:
        fig.canvas.mpl_disconnect(cid)
        selector.disconnect_events()
        plt.close(fig)
    return step


def main(page_size=50):
    """Main entry function for RF picking tool.
    """
    from tkinter import filedialog
    infile = filedialog.askopenfilename(initialdir=".", title="Select RF file", filetypes=(("h5 files", "*.h5"),))
    if not infile:
        return
    output_folder = filedialog.askdirectory(initialdir=os.path.split(infile)[0], title='Select output folder')
    if not output_folder:
        return
    if not os.path.isdir(output_folder):
        log.info("Creating output folder {}".format(output_folder))
        os.makedirs(output_folder, exist_ok=True)
    # end if
    log.info("Output files will be emitted to {}".format(output_folder))

    log.info("Loading %s", infile)
    data_all = rf_reader.read_h5_rf(infile)
    if not data_all:
        return
    data_dict = rf_util.rf_to_dict(data_all)

    stations = sorted(list(data_dict.keys()))

    # Assuming same rotation type for all RFs. This is consistent with the existing workflow.
    rf_rot = data_all[0].stats.rotation

    for st in stations:
        station_db = data_dict[st]

        # Choose RF channel
        channel = rf_util.choose_rf_source_channel(station_db)
        channel_data = station_db[channel]
        # Check assumption
        for tr in channel_data:
            assert tr.stats.rotation == rf_rot, 'Mismatching RF rotation type'

        # Label and filter quality
        rf_util.label_rf_quality_simple_amplitude(rf_rot, channel_data)
        rf_stream = rf.RFStream([tr for tr in channel_data if tr.stats.predicted_quality == 'a'])
        if not rf_stream:
            log.info("No data survived filtering for %s, skipping", st)
            continue

        selected_event_ids = pick_events(rf_stream, page_size)
        log.info("{} streams selected".format(len(selected_event_ids)))
        log.info("Selected event ids:")
        log.info(selected_event_ids)

        network = rf_stream[0].stats.network
        outfile = os.path.join(output_folder, '.'.join([network, st, channel]) + '_event_mask.txt')
        log.info("Writing mask to file {}".format(outfile))
        if os.path.exists(outfile):
            log.warning("Overwriting existing file {} !".format(outfile))
        with open(outfile, 'w') as f:
            f.write('\n'.join(selected_event_ids))
    # end for
# end main

# -------------------------------------
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--page-size', type=int, default=50,
                        help='Maximum receiver functions per page (default: 50)')
    args = parser.parse_args()
    if args.page_size < 1:
        parser.error('--page-size must be positive')

    import tkinter as tk
    logging.basicConfig()
    log.setLevel(logging.INFO)
    root = tk.Tk()
    root.withdraw()
    try:
        main(args.page_size)
    finally:
        root.destroy()
