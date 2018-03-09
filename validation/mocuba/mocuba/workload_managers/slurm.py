#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

"""
Wrapper for system workload manager SLURM.
"""

import subprocess
import re
import os

from mocuba.util import now
from . import SystemWorkloadManager


class SLURM(SystemWorkloadManager):
    """Object-wrapper for SLURM."""

    status_dict = {'R': 'running',
                   'PD': 'queued',
                   'CG': 'ending'}
    re_output = re.compile('#SBATCH -o (?P<output>.+)$')
    re_output_dot_o_j = re.compile('#SBATCH -o (?P<radics>\w+)(?P<suffix>\.o)\%j$')

    def submit(self, script):
        """Submit the **script**. Return the job id. Wrapper to 'sbatch'."""
        assert os.path.exists(script)
        sbatch_output = subprocess.check_output(['sbatch', script])
        submitted = now()
        jobid = str(sbatch_output.split(' ')[-1]).replace('\n', '')
        output = None
        with open(script, 'r') as s:
            for l in s.readlines():
                # is '#SBATCH -o ...' present in submission cart ?
                re_ok = self.re_output.match(l.strip('\n'))
                if re_ok:
                    output = re_ok.group('output')
                    # try to recognize pattern
                    re_ok_dot_o_j = self.re_output_dot_o_j.match(l.strip('\n'))
                    if re_ok_dot_o_j:
                        radics = re_ok_dot_o_j.group('radics')
                        suffix = re_ok_dot_o_j.group('suffix')
                        output = radics + suffix + jobid
                    break
        if output is None:
            output = 'slurm-' + jobid + '.out'
        output = os.path.join(os.getcwd(), output)
        self.history[jobid] = {'script':script,
                               'submitted':submitted,
                               'output':output}
        return jobid

    def cancel(self, jobid):
        """Cancel the job numbered **jobid**. Wrapper to 'scancel'."""
        subprocess.call(['scancel', str(jobid)])

    def status(self, jobid):
        """Get the status of the job."""
        try:
            squeue_sequence = ['squeue', '-j', str(jobid)]
            squeue_out = subprocess.check_output(squeue_sequence).split('\n')[:-1]
        except subprocess.CalledProcessError:
            # jobid not known in squeue
            if jobid in self.history.keys():
                status = 'ended'
            else:
                status = 'unknown'
        else:
            # no error from squeue
            if len(squeue_out) > 1:  # header + out
                # get status from squeue
                squeue_out = squeue_out[1]
                status = self.status_dict.get(squeue_out.split()[4],
                                              'unknown')
            else:  # header only
                # => no info and no output but no error from squeue: ended or unknown
                if jobid in self.history.keys():
                    status = 'ended'
                else:
                    status = 'unknown'
        return status
