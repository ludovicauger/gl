#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

import os
import sys
import time
import datetime


# functions
def now():
    """Return a datetime.datetime object describing the moment where called."""
    t = time.gmtime()
    t = (t.tm_year, t.tm_mon, t.tm_mday,
         t.tm_hour, t.tm_min, t.tm_sec)
    now = datetime.datetime(*t).isoformat().replace(':', '')


def get_subdir(filename):
    """Get the subdirectory of any file."""
    return filename.split(os.path.sep)[-2]


def clear_lines(num=1, out=sys.stdout):
    """
    Clear the above (including current) **num** lines of output **out**.
    """
    if num > 1:
        for _ in range(num - 1):
            out.write("\r")  # Clear upstream line
            out.write("\033[K")  # Clear to the end of line
            out.write("\033[F")  # Cursor up one line
            out.write("\033[K")  # Clear to the end of line
    elif num == 1:
        out.write("\r")  # Clear upstream line
        out.write("\033[K")  # Clear to the end of line
    else:
        raise ValueError('**num** must be >= 1')
    out.flush()
