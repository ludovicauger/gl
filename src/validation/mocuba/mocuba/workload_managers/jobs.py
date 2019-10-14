#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

"""
Classes for handling jobs.
"""

import sys
import os
import time

from arpifs_listings.listings import OutputListing
from bronx.system import interrupt  # because subprocesses must be killable properly
interrupt.logger.setLevel('WARNING')

from mocuba.config import (autoadjust_jobs_manager_print, refresh_frequency,
                           default_system_workload_manager)
from mocuba.util import clear_lines
from . import SystemWorkloadManager
from . import use_system_workload_manager


class MaxSimultaneousJobsScheduler(object):
    """
    A scheduler that allows a maximum number of jobs to be running
    simultaneously among a pool of jobs.
    """

    def __init__(self, max_number=3):
        """
        **max_number**: maximum number of jobs allowed to be running
        simultaneously.
        """
        self.max_number = max_number

    @property
    def rules(self):
        """Print function."""
        if self.max_number == 1:
            rules = "'Run jobs sequentially.'"
        else:
            rules = "'Run jobs simultaneously, with a maximum of {} in parallel.'".format(self.max_number)
        return rules

    def what_to_run(self, a_pool_of_jobs):
        """
        Each job is evaluated through its *status* attribute.
        :param a_pool_of_jobs: JobPool
        """
        running = [j.name for j in a_pool_of_jobs.values()
                   if j.status in ('running', 'queued')]
        pending = sorted([j.name for j in sorted(a_pool_of_jobs.values())
                          if j.status == 'pending'])
        number_to_run = self.max_number - len(running)
        if number_to_run > 0 and number_to_run < len(pending):
            to_run = pending[:number_to_run]
            pending = pending[number_to_run:]
        elif number_to_run > 0 and number_to_run >= len(pending):
            to_run = pending
            pending = []
        else:  # number_to_run <= 0
            to_run = []
        return (to_run, pending)


class Job(object):
    """
    Handle a job, defined as a script to be run through a
    **system_workload_manager**.

    The job has the following attributes:\n
    - a *name*
    - an associated *script*
    - a *status*, which lies among:\n
      - 'pending': not run yet
      - 'running': currently running within SLURM
      - 'queued': a subcase of 'running', (actually in the SLURM queue)
      - 'ending': terminating
      - 'ended': the job has run (and produced an output)
      - 'unknown': a very temporary status that can eventually (?) arise for the
        time a job has left SLURM but its output is not available yet.
    - an *outputfile*, produced by the script and issued from the SLURM
      directive "#SBATCH -o"
    - an *output*, instance of :class:`arpifs_listings.listings.OutputListing`,
      read from the *outputfile*
    - *crashed*: parsed from *output*
    """

    print_status_sequence_keys = ['JobName', 'JobID', 'Status', 'EndCNT0']
    print_status_sequence_width = {'JobName':60,
                                   'JobID':10,
                                   'Status':12,
                                   'EndCNT0':10}

    @classmethod
    def print_status_header(cls, out=sys.stdout):
        """Print the header of status prints with appropriate formatting."""
        seq = ['{:<{width}}'.format('JobName', width=cls.print_status_sequence_width['JobName'])] \
            + ['{:^{width}}'.format(k, width=cls.print_status_sequence_width[k])
               for k in cls.print_status_sequence_keys[1:]]
        onelined_seq = '|'.join(seq)
        out.write(onelined_seq + '\n')
        out.write('-' * len(onelined_seq) + '\n')

    def __init__(self, name, script,
                 system_workload_manager=use_system_workload_manager(default_system_workload_manager),
                 pattern_to_parse='norms'):
        """
        Build job with it **name** and path to its **script**.

        Options:
        :param system_workload_manager: system workload manager object
                                        (e.g. SLURM)
        :param pattern_to_parse: pattern to parse (and compare) in output
                                 listing
        """
        self.name = name
        self.status = 'pending'
        self.script = os.path.basename(script)
        self.script_path = os.path.abspath(script)
        self._script_dir = os.path.dirname(self.script_path)
        assert isinstance(system_workload_manager, SystemWorkloadManager)
        self.system_workload_manager = system_workload_manager
        self.pattern_to_parse = pattern_to_parse

        # written by run() method
        self.jobid = None
        self.outputfile = None
        # written by _read_output() method
        self.output = None
        self._crashed = None

    def run(self):
        """Run (spawn) the job."""
        self.jobid = self.system_workload_manager.submit(self.script_path)
        self.status = 'queued'
        self.outputfile = self.system_workload_manager.history[self.jobid]['output']

    def cancel(self):
        """Cancel the job (from SLURM)."""
        if self.status in ('running', 'queued'):
            self.system_workload_manager.cancel(self.jobid)

    def check_status(self):
        """Check and update the status of the job."""
        if self.status in ('running', 'queued', 'ending', 'unknown'):
            self.status = self.system_workload_manager.status(self.jobid)

    @property
    def crashed(self):
        """Look out for the job crash/succeed status, if available in output."""
        if self._crashed is None and self.status == 'ended':
            self.read_output()
        elif self._crashed is not None:
            return self._crashed

    def print_status(self, out=sys.stdout):
        """Print status with appropriate formatting."""
        sequence = {'JobName':self.name,
                    'JobID':'-',
                    'Status':str(self.status),
                    'EndCNT0':'-'}
        if self.status == 'ended':
            if self.crashed is True:
                sequence['EndCNT0'] = 'crashed'
            elif self.crashed is False:
                sequence['EndCNT0'] = 'OK'
            elif self.crashed is None:  # parsing not done yet
                sequence['EndCNT0'] = '-'
        if self.status != 'pending':
            sequence['JobID'] = str(self.jobid)
        if self.status == 'running':
            sequence['Status'] += '...'
        formatted_sequence = ['{:<{width}}'.format(sequence['JobName'],
                                                   width=self.print_status_sequence_width['JobName'])] \
                           + ['{:^{width}}'.format(sequence[k],
                                                   width=self.print_status_sequence_width[k])
                              for k in self.print_status_sequence_keys[1:]]
        out.write('|'.join(formatted_sequence))

    def read_output(self):
        """Read output, looking for proper end of the job."""
        assert self.outputfile is not None
        assert os.path.exists(self.outputfile)
        assert self.status == 'ended'
        self.output = OutputListing(self.outputfile,
                                    self.pattern_to_parse)
        self._crashed = not self.output.look_for_end()


class JobPool(dict):
    """Class for gathering and running a series of Jobs."""

    def __init__(self, a_dict,
                 scheduler=MaxSimultaneousJobsScheduler()):
        """
        Initialize from a dict.

        Options:
        :param scheduler: how to schedule the jobs
        """
        self.scheduler = scheduler
        # populate
        for k, v in a_dict.items():
            assert isinstance(v, Job)
            self[k] = v
        # eventually prepare printings
        if autoadjust_jobs_manager_print:
            max_jobname_len = max([len(j) for j in self.keys()])
            Job.print_status_sequence_width['JobName'] = max_jobname_len + 1

    @property
    def jobs_number(self):
        return len(self)

    @property
    def sorted_jobs(self):
        return sorted(self.keys())

    # Local functions definition
    def monitor(self):
        """Update the jobs' status."""
        for j in self.values():
            j.check_status()

    def print_monitoring(self,
                         out=sys.stdout,
                         clear=False,
                         final_newline=False):
        """
        Print the monitoring of jobs.

        :param clear: if True, clear the previous print before printing.
        :param final_newline: if True, print a newline at the end.
        """
        if clear:
            clear_lines(self.jobs_number + 2, out=out)  # +2 is for the header
        Job.print_status_header(out)
        i = 1
        for j in self.sorted_jobs:
            self[j].print_status(out)
            if i < self.jobs_number:
                out.write('\n')
                i += 1
        if final_newline:
            out.write('\n')
        out.flush()

    def run(self, interactive=True, jobsout='jobs_pool.out'):
        """
        Run the jobs.

        :param interactive: interactive display
        :param jobsout: output file for jobs management, in case interactive
                        is False
        """
        if interactive:
            print('Status update every {}s'.format(refresh_frequency))
            self.print_monitoring(clear=False)
        else:
            print('Jobs summary:', os.path.abspath(jobsout))
        with interrupt.SignalInterruptHandler():
            try:
                # Loop on jobs
                while len([j.name for j in self.values() if j.status != 'ended']) > 0:
                    (jobs_to_run, _) = self.scheduler.what_to_run(self)  # What can I run ?
                    for j in jobs_to_run:  # run those
                        self[j].run()
                    time.sleep(0.1)
                    self.monitor()  # check for the latest ended jobs
                    time.sleep(refresh_frequency)  # no need for a fast refresh...
                    if interactive:
                        self.print_monitoring(clear=True)  # and update results printing
                # End loop on jobs
            except (Exception, KeyboardInterrupt) as e:
                self.monitor()
                for j in self.values():
                    if j.status in ('running', 'queued'):
                        j.cancel()
                if isinstance(e, KeyboardInterrupt):
                    exit('Ctrl-C exit...')
                else:
                    raise
        # finalization
        if interactive:
            self.print_monitoring(clear=True, final_newline=True)
        else:
            # save final monitoring
            with open(jobsout, 'w') as out:
                self.print_monitoring(out=out, clear=False, final_newline=True)
