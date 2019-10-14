#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

import os
import argparse

from mocuba import __version__
from mocuba.workload_managers.jobs import MaxSimultaneousJobsScheduler
from mocuba.jobs_generators.mitraillette import Mitraillette


# Command-line tool
if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="""Run the Mitraillette jobs present in local directory.
                       Version:
                    """ + __version__)
    parser.add_argument('-n',
                        default=2,
                        dest='simultaneous_jobs',
                        type=int,
                        help="""Number of jobs to be run simultaneously
                                (in parallel).
                             """)
    parser.add_argument('-w',
                        default='all',
                        dest='whichjobs',
                        help="""selects the jobs to be run, among
                                ('all', 'crashed',
                                'only:key, except:[key1, key2...]' (or a subset of),
                                'jobname1,jobname2, ...'
                             """)
    parser.add_argument('-q',
                        action='store_true',
                        dest='quiet',
                        help="""Quiet mode: do not display the interactive
                                monitoring of the jobs.""",
                        default=False)

    args = parser.parse_args()

    if args.whichjobs in ('all', 'crashed'):
        whichjobs = args.whichjobs
    else:
        if ':' in args.whichjobs:
            pairs = args.whichjobs.split(',')
            whichjobs = {p.split(':')[0].strip():p.split(':')[1].strip() for p in pairs}
        else:
            whichjobs = [j.strip() for j in args.whichjobs.split(',')]

    cwd = os.getcwd()
    bench = cwd.split(os.path.sep)[-1]
    cycle = cwd.split(os.path.sep)[-2]
    workdir = os.path.join('/', *cwd.split(os.path.sep)[:-2])

    M = Mitraillette(workdir=workdir, phantom=True)
    B = M.bench_make(whichjobs=whichjobs,
                     scheduler=MaxSimultaneousJobsScheduler(args.simultaneous_jobs),
                     cycle=cycle,
                     benchid=bench)
    B.run(interactive=not args.quiet)
