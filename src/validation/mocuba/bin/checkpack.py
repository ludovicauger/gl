#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

import os
import argparse
import re

from mocuba import __version__, test_bin
from mocuba.config import mitraillette_defaults
from mocuba.jobs_generators import jobs_sets
from mocuba.jobs_generators.mitraillette import Mitraillette


# Command-line tool
if __name__ == '__main__':
    parser = argparse.ArgumentParser(
        description="""Run a set of test jobs with (a) given binary(ies),
                       comparing output to reference outputs.

                       The program can be detached from terminal (quiet mode!)
                       by calling it via *nohup*, e.g.:
                       > nohup checkpack.py -q [options] &

                       Version:
                    """ + __version__)
    parser.add_argument('-c',
                        dest='cycle',
                        default=None,
                        help="""in a Mitraillette jobset case: cycle to be
                                tested, e.g. 'cy45'.
                                This is the main directory in which
                                to arrange the jobs inside {}; an
                                absolute path can also be given to use a
                                different Mitraillette install
                             """.format(mitraillette_defaults['workdir']))
    parser.add_argument('-r',
                        dest='reference',
                        default=None,
                        help="""in a Mitraillette jobset case: reference cycle,
                                e.g.; cy44. This is the main directory in which
                                the reference jobs can be found
                                (NOTE: reference job outputs
                                are the latter ones found therein...);
                                if the cycle only is given, this directory is
                                under {}; either, can be an absolute path,
                                e.g. ~saez/mitraille/cy44.
                             """.format(mitraillette_defaults['workdir']))
    jobset = parser.add_mutually_exclusive_group(required=False)
    jobset.add_argument('-j',
                        default='mitraillette:default',
                        dest='jobset',
                        help="""Set of jobs to be tested.
                                The composition of sets can be found by
                                activating option --list_sets.
                                Default is 'mitraillette:default'.
                             """)
    jobset.add_argument('-l',
                        default=None,
                        dest='list_of_jobs',
                        help="""External file containing the list of jobs to be
                                tested, with name of job_generator as first line,
                                and a job per line. Ex.:
                                mitraillette\n
                                JOB1\n
                                JOB2\n
                             """)
    parser.add_argument('-f',
                        default=None,
                        dest='filter',
                        type=str,
                        help="""Filter on the job names: e.g. 'ADIAB' will run
                                only jobs that contains 'ADIAB' in name; a '_r'
                                can be added to reverse the filter, i.e.
                                'ADIAB_r' will run all jobs but those containing
                                'ADIAB'.
                             """)
    parser.add_argument('-n',
                        default=3,
                        dest='simultaneous_jobs',
                        type=int,
                        help="""Number of jobs to be run simultaneously
                                (in parallel).
                             """)
    parser.add_argument('--list_sets',
                        dest='list_sets',
                        action='store_true',
                        default=False,
                        help='List the composition of checksets.')
    parser.add_argument('-q',
                        action='store_true',
                        dest='quiet',
                        help="""Quiet mode: do not display the live
                                monitoring of the jobs.""",
                        default=False)
    parser.add_argument('-D', '--dry',
                        action='store_true',
                        dest='dry',
                        help="""Dry mode: build scripts, but do not run them.""",
                        default=False)
    parser.add_argument('-b',
                        dest='binary',
                        default=None,
                        help="""Path to the binary to be tested, or to a
                             directory containing binaries with generic
                             gmkpack names.
                             If option is not supplied and called from a pack
                             root, take directory 'bin'.""")
    parser.add_argument('-d', '--jobs_binary_dict',
                        dest='jobs_binary_dict',
                        default=None,
                        help="""If needed, enable to specify binary names
                             (inside binary directory) specific to jobs.
                             The file lines must be formatted as:
                             JOB_NAME BINARY_NAME
                             for each job to be specified.
                             """)

    print('{:-^40}'.format(' checkpack '))
    args = parser.parse_args()
    if args.list_sets:
        for s in sorted(jobs_sets().keys()):
            print('Set =', s)
            for j in sorted(jobs_sets()[s]):
                print('  * {}'.format(j))
        exit()
    if args.list_of_jobs is not None:
        if args.jobset != 'mitraillette:default':
            print('Option jobset (-j) overwritten by list_of_jobs (-l)')
        with open(args.list_of_jobs, 'r') as lst:
            lines = [line.replace('\n', ' ').strip() for line in lst.readlines()]
        (jobs_generator, jobset) = (lines[0], lines[1:])
    else:
        (jobs_generator, jobset) = args.jobset.split(':')
    if ',' in jobset:
        jobset = jobset.split(',')
    if args.binary is None:
        # called from within the pack: binary is pwd/bin
        if os.path.exists('bin') and os.path.isdir('bin'):
            binary = os.path.abspath('bin')
        else:
            raise ValueError('argument -b BINARY must be supplied if not called from a pack root.')
    else:
        binary = os.path.abspath(args.binary)
    if jobs_generator == 'mitraillette':
        if args.jobs_binary_dict is not None:
            Mitraillette.complete_jobs_binary_dict(args.jobs_binary_dict)
        assert args.cycle is not None, "must supply argument 'cycle'."
        if re.match('\d{2}(t\d)?$', args.cycle.lower()):
            args.cycle = 'cy' + args.cycle
        build_arguments = {'cycle': args.cycle.lower()}
    else:
        raise NotImplementedError("not yet: jobset=" + args.jobset)
    out_html = test_bin(jobs_generator,
                        binary=binary,
                        reference=args.reference,
                        jobset=jobset,
                        simultaneous_jobs=args.simultaneous_jobs,
                        interactive=not args.quiet,
                        dry=args.dry,
                        grep=args.filter,
                        **build_arguments)
    if args.binary is None and args.reference is not None and not args.dry:
        # call from the root of a pack & comparison to reference has been done
        if not os.path.exists(os.path.basename(out_html)):
            os.symlink(out_html, os.path.basename(out_html))
