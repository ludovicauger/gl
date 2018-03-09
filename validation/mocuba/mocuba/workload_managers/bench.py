#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

import os

from bronx.system import interrupt  # because subprocesses must be killable properly
from bronx.syntax.decorators import nicedeco

from .jobs import MaxSimultaneousJobsScheduler, Job, JobPool

interrupt.logger.setLevel('WARNING')


@nicedeco
def _in_jobsdir(mtd):
    def within(self, *args, **kwargs):
        if self.jobsdir is not None:
            # Go to scripts directory
            cwd = os.getcwd()
            os.chdir(self.jobsdir)
        out = mtd(self, *args, **kwargs)
        if self.jobsdir is not None:
            os.chdir(cwd)
        return out
    return within


class Bench(object):

    def __init__(self,
                 jobslist,
                 scripts,
                 patterns=None,
                 jobsdir=None,
                 scheduler=MaxSimultaneousJobsScheduler()):
        """
        Prepare to run the jobs listed in **jobslist**, given their **scripts**
        (as a dict of) and eventually the **patterns** (as a dict of) to parse
        in their outputs.

        Other options:
        :param jobsdir: the directory in which to find the scripts, so that outputs
                        be in the same place
        :param scheduler: scheduler object to rule the launching of jobs
        """
        self.jobsdir = jobsdir
        self.scheduler = scheduler
        self._set(jobslist=jobslist,
                  scripts=scripts,
                  patterns=patterns)

    @_in_jobsdir
    def _set(self,
             jobslist,
             scripts,
             patterns=None):
        # Consistency
        assert set(jobslist) == set(scripts.keys())
        if patterns is not None:
            assert set(jobslist) == set(patterns.keys())
        else:
            patterns = {j:'norms' for j in jobslist}
        # Build jobs objects and pool
        self.job_pool = JobPool({j:Job(j, scripts[j], pattern_to_parse=patterns[j])
                                 for j in jobslist},
                                scheduler=self.scheduler)

    @_in_jobsdir
    def run(self, interactive=True):
        """
        Run the bench.
        :param interactive: display realtime monitoring
        """
        print('Running {} jobs with scheduling rules: {}'.format(self.job_pool.jobs_number,
                                                                 self.scheduler.rules))
        self.job_pool.run(interactive=interactive)
