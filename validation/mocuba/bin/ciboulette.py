#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

import argparse

from mocuba import __version__
from mocuba.config import ciboulette_default_subtitle
from mocuba.graphical_interfaces import ciboulette as main


if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="""Browse **cycles** directories looking for jobs output,
                       compute comparisons, then build a html ciboulette file.
                    """ + ciboulette_default_subtitle.split('<br>')[1] +
                    " Version: " + __version__)
    parser.add_argument('cycles',
                        nargs=2,
                        help="""Names of the cycles (directories) to browse and
                                compare. First one is supposed to be the test
                                one and second the reference one.""")
    parser.add_argument('-r',
                        default=None,
                        dest='ref_benches',
                        help="""Specify benches (subdirectories) of reference
                                cycle to restrain to. E.g. :
                                'mitraille_0289,mitraille_0290,mitraille_0294'.
                             """)
    parser.add_argument('-t',
                        default=None,
                        dest='test_benches',
                        help="""Specify benches (subdirectories) of test cycle
                                to restrain to. E.g. :
                                'mitraille_0289,mitraille_0290,mitraille_0294'.
                             """)
    parser.add_argument('-i',
                        dest='intersection',
                        action='store_true',
                        default=False,
                        help='Build for jobs present in both cycles only.')
    parser.add_argument('-o',
                        dest='out',
                        default=None,
                        help="""Store the comparison in the given file name
                                instead of default
                                (./{cycle1}-{cycle2}{suffix}.html).
                                Option -s completes suffix.""")
    parser.add_argument('-s',
                        dest='suffix',
                        default='',
                        help="""Store the comparison in the below file name
                                (./{cycle1}-{cycle2}{suffix}.html).""")
    parser.add_argument('-f',
                        default=None,
                        dest='filter',
                        type=str,
                        help="""Filter on the job names: e.g. 'ADIAB' will parse
                                only jobs that contains 'ADIAB' in name; a '_r'
                                can be added to reverse the filter, i.e.
                                'ADIAB_r' will parse all jobs but those containing
                                'ADIAB'.
                             """)

    args = parser.parse_args()

    cycles = {'test':args.cycles[0],
              'ref':args.cycles[1]}
    benches = {}
    for k in ('ref', 'test'):
        bench = getattr(args, '_'.join([k, 'benches']))
        if bench is not None:
            benches[k] = [b.strip() for b in bench.split(',')]
        else:
            benches[k] = None

    main(cycles,
         intersection=args.intersection,
         benches=benches,
         outname=args.out,
         suffix=args.suffix,
         grep=args.filter)
