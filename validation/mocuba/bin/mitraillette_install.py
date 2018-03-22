#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

import argparse
from mocuba import __version__
from mocuba.config import mitraillette_defaults
from mocuba.jobs_generators.mitraillette import Mitraillette


# Command-line tool
if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="""
            Install or update Mitraillette from a clone.

            Version:
            """ + __version__)
    parser.add_argument('--from',
                        dest='source',
                        default=mitraillette_defaults['KY_mit_install_dir'],
                        help="Directory from which to extract/copy it. " +
                             "Defaults to {}".format(mitraillette_defaults['KY_mit_install_dir']))
    args = parser.parse_args()

    M = Mitraillette(mit_install_dir=None,
                     phantom=True)
    M.install_from_clone(args.source, interactive=True)
