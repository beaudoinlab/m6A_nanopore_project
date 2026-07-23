# -*- coding: utf-8 -*-

#
# Copyright (C) 2012-2015 Charles E. Vejnar
#
# This Source Code Form is subject to the terms of the Mozilla Public
# License, v. 2.0. If a copy of the MPL was not distributed with this
# file, You can obtain one at http://mozilla.org/MPL/2.0/.
#

"""Utils."""

import copy
import csv
import itertools
import json

def flatten(l1d):
    return list(itertools.chain.from_iterable(l1d))

def set_zip_ext(fname, zip_ext):
    # Remove extension
    if fname.endswith('.gz') or fname.endswith('.xz'):
        fname = fname[:-3]
    # Add extension
    if zip_ext is None:
        return fname
    else:
        return fname + '.' + zip_ext

def merge_dict(a, b):
    c = a.copy()
    c.update(b)
    return c

def write_csv(fname, lines, header=None):
    with open(fname, 'wt') as csvfile:
        csvw = csv.writer(csvfile, quoting=csv.QUOTE_NONNUMERIC)
        if header is not None:
            csvw.writerow(header)
        csvw.writerows(lines)

def write_json(fname, obj, style=None):
    # Parameters
    if style is None:
        style = 'pretty'
    # Styles
    if style == 'pretty':
        sort_keys = True
        indent = 4
        separators = (',', ': ')
    # Dump
    json.dump(obj, open(fname, 'w'), sort_keys=sort_keys, indent=indent, separators=separators)

def get_intervals_union(intervals, copy_and_sort=True):
    """
    Returns union of all intervals.
    
    Intervals have to previously sorted or set copy_and_sort to True.
    """
    if copy_and_sort:
        sorted_intervals = copy.deepcopy(intervals)
        sorted_intervals.sort(key=lambda item: item[0])
    else:
        sorted_intervals = intervals
    y = [sorted_intervals[0]]
    for x in sorted_intervals[1:]:
        if y[-1][1] < x[0]:
            y.append(x)
        elif y[-1][1] == x[0]:
            y[-1][1] = x[1]
        if x[1] > y[-1][1]:
            y[-1][1] = x[1]
    return y

def get_intervals_length(intervals):
    """
    Returns the length covered by all intervals (0-based exclusive).
    """
    length = 0
    for i in intervals:
        length += i[1] - i[0]
    return length

def find_all(s, sub, indices=None, offset=None):
    if indices is None:
        indices = []
    if offset is None:
        offset = 0
    i = s.find(sub, offset)
    while i >= 0:
        indices.append(i)
        i = s.find(sub, i + 1)
    return indices

def base36encode(number, alphabet='0123456789abcdefghijklmnopqrstuvwxyz'):
    """Converts an integer to a base36 string.
    To get a fixed length string '{:0>3}'.format(base36encode(number))"""
    if not isinstance(number, int):
        raise TypeError('number must be an integer')

    base36 = ''
    sign = ''

    if number < 0:
        sign = '-'
        number = -number

    if 0 <= number < len(alphabet):
        return sign + alphabet[number]

    while number != 0:
        number, i = divmod(number, len(alphabet))
        base36 = alphabet[i] + base36

    return sign + base36
