#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division
import six

"""
Wrappers for jobs generators tools.
"""

import os

from arpifs_listings.listings import OutputListing
from mocuba.config import mitraillette_defaults
from mocuba.workload_managers.bench import Bench
from mocuba.workload_managers.jobs import MaxSimultaneousJobsScheduler


class JobsGenerator(object):
    """Abstract class for tools that generate sets of jobs."""

    def __init__(self):
        """
        Minimal methods to be implemented (cf. Mitraillette for an example), to
        be able to build a bench of jobs scripts and run it:
        .bench_build_scripts() --- build the bench and the scripts
        .bench_make() --- generate a Bench object, able to run scripts in parallel
        .bench_run() --- run the bench of scripts created by .bench_build_scripts()

        And also a series of useful introspective tools:
        .find_jobs() --- to find jobs present in a bench
        .find_benches() --- to find the benches present in a directory
        .find_latest_output(s)() --- to find the latest output produced for a
                                     job (resp. a set of jobs)
        ...
        """
        raise NotImplementedError('abstract class.')

    def bench_build_scripts(self):
        """
        Build a new set of jobs, and return the paths to associated scripts.
        """
        raise NotImplementedError('abstract method/class.')

    def bench_make(self,
                   whichjobs='all',
                   scheduler=MaxSimultaneousJobsScheduler(),
                   ignore_jobs=None,
                   **other_kwargs):
        """
        Make a Bench object to run the jobs, given options proper to the
        JobsGenerator to filter them out.

        :param whichjobs: selects the jobs to be run, among
                          ('all', 'crashed',
                          {'only':'key', 'except':[key1, key2...]} (or a subset of),
                          ['jobname1', 'jobname2', ...])
        :param scheduler: scheduler object to rule the launching of jobs
        :param ignore_jobs: can be a list of jobs to ignore, if found in tree

        Other options specific to the actual JobsGenerator
        """
        alljobs = self.find_jobs(**other_kwargs)
        selection = []
        if isinstance(whichjobs, six.string_types):
            if whichjobs == 'all':
                selection = alljobs
            elif whichjobs == 'crashed':
                latest_outputs = self.find_latest_outputs(**other_kwargs)
                for j in latest_outputs.keys():
                    if (latest_outputs[j] is None):
                        selection.append(j)
                    elif not OutputListing(latest_outputs[j], 'norms').look_for_end():
                        selection.append(j)
        elif isinstance(whichjobs, list):
            selection = whichjobs
        elif isinstance(whichjobs, dict):
            keys = ('only', 'except')
            assert set(whichjobs.keys()).issubset(set(keys)), \
                   "only keys allowed for 'whichjobs' are " + str(keys)
            for k in keys:
                if isinstance(whichjobs.get(k, None), six.string_types):
                    whichjobs[k] = [whichjobs[k]]
            selection = []
            for j in alljobs:
                only_ok = all([o in j for o in whichjobs.get('only', [])])
                except_ok = all([e not in j for e in whichjobs.get('except', [])])
                if only_ok and except_ok:
                    selection.append(j)
        if ignore_jobs is not None:
            for j in ignore_jobs:
                selection.remove(j)
        jobs = [j for j in alljobs if j in selection]
        scripts = {j:self.jobname2script(j) for j in jobs}
        patterns = {j:self.pattern_to_parse(j) for j in jobs}
        jobsdir = self.benchpath(**other_kwargs)

        return Bench(jobslist=jobs,
                     scripts=scripts,
                     patterns=patterns,
                     jobsdir=jobsdir,
                     scheduler=scheduler)

    def bench_run(self):
        """
        Run the jobs of the bench.
        """
        raise NotImplementedError('abstract method/class.')


from . import mitraillette


def jobs_sets(mitra_dir_to_lookup=mitraillette_defaults['mit_install_dir']):
    """Return the registered sets of jobs."""
    j_s = {}
    assert os.path.exists(mitra_dir_to_lookup), \
           """No Mitraillette install is found under {},
           maybe check variable MIT_INSTALL_DIR ?""".format(mitra_dir_to_lookup)
    j_s.update({'mitraillette:' + k:v
                for k, v in mitraillette.Mitraillette(
                    mit_install_dir=mitra_dir_to_lookup).jobs_sets.items()})
    return j_s
