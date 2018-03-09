#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

"""
MOCUBA: MOdel Configurations Unit-tests BenchmArking

A Python package for managing unit-tests in the world of NWP.

Includes:
- wrapper(s) to build test-jobs scripts
- automatic outputs checks including graphical interface
- scheduler to run a bench of jobs
"""

__all__ = []
__version__ = '1.0.0'


from . import config
from . import util
from . import workload_managers
from . import jobs_generators
from . import graphical_interfaces


# test a binary or a set of, given a jobs generator and a jobset
def test_bin(jobs_generator,
             binary,
             reference=None,
             jobset='default',
             simultaneous_jobs=4,
             interactive=True,
             dry=False,
             grep=None,
             **build_arguments):
    """
    Run the **jobset** of test jobs with **binary**, comparing output to
    **reference** outputs.

    :param jobs_generator: name of the tool to use to generate the jobs, among
                           those known in :mod:`mocuba.jobs_generators`
    :param binary: path to the binary to be tested. If several binaries are to
                   be tested depending on the job, that must be
                   supplied as a dict, e.g.
                   {'default':'path/for/default/binary',
                    'JOB_NAME':'path/for/binary/for/this/job'}
    :param reference: main directory in which the reference jobs can be found
                      (NOTE: reference job outputs are the latter
                      ones found therein...). Must be a valid path, either
                      absolute or local but consistent with current directory.
    :param jobset: set of jobs to be tested, cf. jobs_sets relative to the used
                   jobs_generator, or as a list of job names
    :param simultaneous_jobs: number of jobs to be run (submitted) in parallel
    :param interactive: to display interactively the running of the jobs
    :param dry: dry mode build scripts but do not run jobs
    :param grep: filter on the job names: e.g. 'ADIAB' will run only jobs that
                 contains 'ADIAB' in name;
                 a '_r' can be added to reverse the filter, i.e.
                 'ADIAB_r' will run all jobs but those containing 'ADIAB'.
    :param build_arguments: named arguments to be passed to
                            jobs_generator.bench_build_scripts() in addition to
                            binary and jobset.
    """
    import os
    import re

    # Build bench
    if jobs_generator == 'mitraillette':
        if os.path.sep in build_arguments['cycle']:
            assert os.path.isabs(build_arguments['cycle']), \
                "*cycle* must be absolute or 'cy??'"
            workdir = os.path.dirname(build_arguments['cycle'])
            build_arguments['cycle'] = os.path.basename(build_arguments['cycle'])
        else:
            workdir = config.mitraillette_defaults['workdir']
        JG = jobs_generators.mitraillette.Mitraillette(workdir=workdir)
        build_pos_arguments = [binary, build_arguments['cycle']]
        build_named_arguments = {'jobset':jobset, 'grep':grep}
    else:
        raise NotImplementedError('job_generator: ' + jobs_generator)
    JG.bench_build_scripts(*build_pos_arguments,
                           **build_named_arguments)

    out_html = None
    if not dry:
        # Run bench
        scheduler = workload_managers.jobs.MaxSimultaneousJobsScheduler(simultaneous_jobs)
        JG.bench_run(whichjobs='all',
                     scheduler=scheduler,
                     interactive=interactive)
        # Analyse outputs
        out_html = None
        if reference is not None:
            if jobs_generator == 'mitraillette':
                if re.match('.+' + JG.re_benchid + '$', reference):
                    ref_benchid = os.path.basename(reference)
                    reference_path = os.path.dirname(reference)
                else:
                    ref_benchid = None
                    reference_path = reference
                assert (reference.startswith(os.path.sep) or
                        reference.startswith('cy')), \
                        "*reference* must be absolute path or 'cy??'"
                if reference.startswith('cy'):
                    reference_path = JG.cyclepath(reference_path)
                ciboulette = graphical_interfaces.ciboulette
                out_html = ciboulette({'test':JG.cycle_path,
                                       'ref':reference_path},
                                      intersection=True,
                                      benches={'ref':ref_benchid,
                                               'test':JG.benchid},
                                      suffix='_' + JG.benchid2id(JG.benchid))
            else:
                print(' '.join(["No automatic output parser available for",
                                "jobs_generator='{}' =>",
                                "check results manually !"]).format(jobs_generator))

    return out_html
