#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

"""
Wrappers for System and Applicative workload managers.
"""


class SystemWorkloadManager(object):
    """Abstract class for system tools that schedule jobs on the machine."""

    def __init__(self):
        """
        Expected final signature required for the object:
        * self.history = {jobid:{'script':,
                                 'output':,
                                 'submitted':(datetime of submission)}}
        """
        self.history = {}

    def submit(self, script):
        """
        Supposed to run the script and return the jobid.
        """
        raise NotImplementedError('abstract class.')

    def cancel(self, jobid):
        """
        Supposed to cancel the job identified by its jobid.
        """
        raise NotImplementedError('abstract class.')

    def status(self):
        """
        Supposed to return the status of job identified by jobid.
        """
        raise NotImplementedError('abstract class.')

from . import slurm


def use_system_workload_manager(name):
    """Return an instance of the named system workload manager."""
    if name == 'SLURM':
        swm = slurm.SLURM()
    else:
        raise ValueError('unknown system workload manager: {}'.format(name))
    return swm

from . import jobs
from . import bench
