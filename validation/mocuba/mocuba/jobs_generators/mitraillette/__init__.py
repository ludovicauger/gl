#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division
import six

import os
import subprocess
import stat
import time
import datetime
import re
import copy
import shutil
import sys
import ConfigParser

from mocuba.config import mitraillette_defaults as defaults
from mocuba.workload_managers.jobs import MaxSimultaneousJobsScheduler
from mocuba.jobs_generators import JobsGenerator


class Mitraillette(JobsGenerator):
    """Interface class for jobs generator Mitraillette."""

    re_benchid = 'mitraille_\d{4}'
    re_output = re.compile('O(?P<jobname>\w+).o\d+$')
    jobs_binary_dict = {'default':['MASTERODB', 'MASTER'],
                        'L3_PGDI_LELAM_FRANCE':['PGD'],
                        'GM_RGRI':['RGRI']}
    jobs_pattern_to_parse = {'default':'norms',
                             '.*C401.*':'AD-test',  # any C401
                             '.*C501.*':'TL-test',  # any C501
                             }
    job_suffix = '.cjob'
    protojob_suffix = '.pjob'
    directives_prefix = 'PRO_FILE'

    _local_git = '.get_from_git'
    _local_git_repository = 'arpifs'
    _local_git_clone = os.path.join(_local_git, _local_git_repository)

    # CLASS methods: generic patterns, unbound to a local install
    @classmethod
    def jobname2script(cls, n):
        return n + cls.job_suffix

    @classmethod
    def script2jobname(cls, s):
        return s.rstrip(cls.job_suffix)

    @classmethod
    def output2jobid(cls, filename):
        """Get the num id of job output."""
        return filename.split('.o')[-1]

    @classmethod
    def benchid2id(cls, benchid):
        """Get the num id of bench."""
        if isinstance(benchid, six.string_types):
            benchid = [benchid]
        ids = [b.split('_')[-1] for b in benchid]
        if len(ids) == 1:
            ids = ids[0]
        return ids

    @classmethod
    def pattern_to_parse(cls, jobname, user_jobs_pattern_to_parse=None):
        """Return the pattern to parse associated to a job name."""
        jptp = copy.deepcopy(cls.jobs_pattern_to_parse)
        if user_jobs_pattern_to_parse is not None:
            jptp.update(user_jobs_pattern_to_parse)
        return cls._get_for_job(jptp, jobname)

    @classmethod
    def complete_jobs_binary_dict(cls, user_jobs_binary_dict_filename):
        """
        Complete the jobs_binary_dict with the given file, in which syntax is:
        JOB_NAME BINARY_NAME
        for each job to be specified.
        """
        with open(user_jobs_binary_dict_filename, 'r') as ujbd:
            user_jbd = ujbd.readlines()
        user_jbd = {j[0]:[j[1][:-1]] for j in user_jbd}
        cls.jobs_binary_dict.update(user_jbd)

    @classmethod
    def binaries_for_job(cls, jobname, user_jobs_dict=None):
        """Return the binaries associated to a job name."""

        jbd = copy.deepcopy(cls.jobs_binary_dict)
        if user_jobs_dict is not None:
            jbd.update(user_jobs_dict)
        return cls._get_for_job(jbd, jobname)

    @classmethod
    def _get_for_job(cls, a_dict, jobname):
        reply = None
        if jobname in a_dict.keys():
            reply = a_dict[jobname]
        else:
            for j in a_dict.keys():
                if re.match(j, jobname):
                    reply = a_dict[j]
                    break
            if reply is None:
                reply = a_dict['default']
        return reply

    # INSTANCE methods
    def __init__(self,
                 mit_install_dir=defaults['mit_install_dir'],
                 workdir=defaults['workdir'],
                 phantom=False,
                 mitra_x=defaults['mitra_x']):
        """
        Args:

        :param mit_install_dir: home directory in which is installed mitraillette
        :param workdir: the directory in which to create or browse benches
        :param phantom: if True, there is no need Mitraillette to be fully
                        installed in the **mit_install_dir** directory;
                        of course, all operations therein will not be possible.
        :param mitra_x: name of the mitraillette executable therein
        """
        self.workdir = workdir
        self.mit_install_dir = mit_install_dir
        self.mitra_x = mitra_x
        self.jobs_sets = None

        if not phantom:
            assert os.path.exists(mit_install_dir), \
                """The directory {} (argument **mit_install_dir**, in
                   which is supposed to be installed Mitraillette)"
                   does not exist
                """.format(mit_install_dir)
            assert os.path.exists(os.path.join(self.mit_install_dir, mitra_x)), \
                   """No such mitraillette executable '{}' found in
                      **mit_install_dir**:{}""".format(mitra_x, self.mit_install_dir)
            self._complete_jobs_sets()

        self.local_binary_name = None
        self.binaries = None
        self.cycle = None
        self.cycle_path = None
        self.jobset = None
        self.jobslist = None
        self.phantom_jobs = []
        self.directives_filename = None
        self.benchid = None
        self.benchid_path = None
        self.scripts = None

    def _find_version(self, mit_x):
        with open(mit_x) as m:
            mitraillette_x = m.readlines()
        _re_mitv = re.compile('VERSIONMIT=(?P<version>v\d{6})$')
        version = None
        for l in mitraillette_x:
            _re_ok = _re_mitv.match(l)
            if _re_ok:
                version = _re_ok.group('version')
                break
        assert version is not None, "unable to find version in {}".format(mit_x)
        return version

    def _version(self, sourcedir=None):
        if sourcedir is None:
            sourcedir = self.mit_install_dir
        versionfile = os.path.join(sourcedir, 'protojobs', 'aainfo')
        with open(versionfile, 'r') as v:
            version = re.match('.+\((?P<version>v\d{6})\)', v.readlines()[0].strip()).group('version')
        if version is None:
            version = 'undefined'
        return version

    # INSTALL & UPDATE methods: to install/update the local installation
    def install_from_clone(self, sourcedir=defaults['KY_mit_install_dir'],
                           interactive=False):
        """
        Install Mitraillette, from **sourcedir**.
        """
        # get version from source and compose mit_install_dir from it
        version = self._version(sourcedir)
        print('Mitraillette version = {}'.format(version))
        self.mit_install_dir = os.path.join(os.environ['HOME'],
                                            'mitraillette_' + version)
        print('being installed under {}'.format(self.mit_install_dir))
        if interactive:
            ok = raw_input("Do you want to specify a different install directory ? (y/n) [n]")
            if ok.lower() == 'y':
                d = raw_input("Install directory path:")
                self.mit_install_dir = os.path.abspath(d)
        if os.path.exists(self.mit_install_dir) and os.path.isdir(self.mit_install_dir):
            raise ValueError('Path {} already exists: cannot install in-here (to ensure consistency).'.format(self.mit_install_dir))
        # create install dir
        os.makedirs(self.mit_install_dir)
        os.chdir(self.mit_install_dir)
        # copy from source
        print('copy files...')
        for d in ['namelist', 'protojobs', 'io_serv_tools']:
            shutil.copytree(os.path.join(sourcedir, d), d)
        for f in [self.mitra_x]:  # 'doc_mitraillette.pdf']:
            shutil.copy(os.path.join(sourcedir, f), f)
        os.chmod(self.mitra_x,
                 stat.S_IRWXU + stat.S_IRGRP + stat.S_IROTH)
        # build sets of jobs
        self._complete_jobs_sets()
        # link
        link = defaults['mit_install_dir']
        if interactive and self.mit_install_dir != link:
            ok = raw_input("Do you want to (re)link {} to the current install directory ? (y/n) [y]".
                           format(defaults['mit_install_dir']))
            if ok.lower() in ('y', ''):
                if os.path.exists(link):
                    if os.path.islink(link):
                        os.unlink(link)
                        os.symlink(self.mit_install_dir, link)
                    else:
                        raise Warning('Path {} already exists and is not link: untouched.'.format(link))
                else:
                    os.symlink(self.mit_install_dir, link)
        print('Installation successful !')
        print('Please export variable MIT_INSTALL_DIR={}'.format(self.mit_install_dir))

    def install_from_git(self, cycle, git_repository='mirage/arpifs'):
        """
        Install Mitraillette, version associated with plain **cycle**,
        in self.mitra_home.
        """
        raise DeprecationWarning("Must be updated wrt v042018.")  # TODO:
        # create root dir
        rootdir = os.path.abspath(self.MITRA_HOME)
        print('Mitraillette is being installed under:', self.MITRA_HOME)
        print('Advised: export MITRA_HOME={}'.format(self.MITRA_HOME))
        if not os.path.exists(rootdir):
            os.makedirs(rootdir)
        os.chdir(rootdir)
        # clone from git
        if not os.path.exists(self._local_git):
            os.mkdir(self._local_git)
        os.chdir(self._local_git)
        if not os.path.exists(self._local_git_repository):
            print('Get Mitraillette from git repository: {}...'.format(git_repository))
            subprocess.check_call(['git', 'clone', 'git://' + git_repository])
        self.update(cycle)

    def update_from_git(self, cycle):
        """Update the mitraillette installation, with regards to plain **cycle**."""
        raise DeprecationWarning("Must be updated wrt v042018.")  # TODO:
        os.chdir(self.MITRA_HOME)
        os.chdir(self._local_git_clone)
        print("Update local git repository...")
        subprocess.check_call(['git', 'fetch'])
        print("Point to cycle: {}...".format(cycle))
        subprocess.check_output(['git', 'checkout',
                                 '/'.join(['tags', cycle.upper()])])
        print('Clean repository...')
        for project in os.listdir('.'):
            if project not in ('.git', 'mitraille'):
                shutil.rmtree(project)
        print('Check Mitraillette version...')
        with open('mitraille/procedure/mitraillette.x') as m:
            mitraillette_x = m.readlines()
        _re_mitv = re.compile('VERSIONMIT=(?P<version>v\d{6})$')
        version = None
        for l in mitraillette_x:
            _re_ok = _re_mitv.match(l)
            if _re_ok:
                version = _re_ok.group('version')
                break
        assert version is not None, "unable to find version in mitraillette.x"
        version = self._find_version('mitraille/procedure/mitraillette.x')
        # copy new stuff
        os.chdir(self.MITRA_HOME)
        print('Update working directory...')
        # /namelists
        namelist_dir = os.path.join('namelist', '_'.join([cycle.lower(),
                                                          version]))
        if not os.path.exists(namelist_dir):
            shutil.copytree(os.path.join(self._local_git_clone,
                                         'mitraille',
                                         'namelist'),
                            namelist_dir)
        ln = os.path.join('namelist', cycle.lower())
        if os.path.exists(ln):
            os.remove(ln)
        os.symlink(os.path.basename(namelist_dir), ln)
        # /namelists ref
        with open(os.path.join(self._local_git_clone,
                               'mitraille',
                               'namelist_ref',
                               'aainfo'), 'r') as info:
            valid = info.readlines()[1]
        _re_valid = re.compile('\s*Namelists valid for (?P<cycleref>CY\d{2}T?\d?).\s*\n')
        cycleref = _re_valid.match(valid).group('cycleref')
        namelist_dir_ref = os.path.join('namelist', '_'.join([cycleref.lower(),
                                                              version]))
        if not os.path.exists(namelist_dir_ref):
            shutil.copytree(os.path.join(self._local_git_clone,
                                         'mitraille',
                                         'namelist_ref'),
                            namelist_dir_ref)
        ln = os.path.join('namelist', cycleref.lower())
        if os.path.exists(ln):
            os.remove(ln)
        os.symlink(os.path.basename(namelist_dir_ref), ln)
        # /protojobs
        protojobs_dir = '_'.join(['protojobs', version])
        if not os.path.exists(protojobs_dir):
            shutil.copytree(os.path.join(self._local_git_clone,
                                         'mitraille',
                                         'protojobs'),
                            protojobs_dir)
        ln = 'protojobs'
        if os.path.exists(ln):
            os.remove(ln)
        os.symlink(protojobs_dir, ln)
        # /configs
        dirs = [os.path.join(ln, d) for d in os.listdir(ln)
                if os.path.isdir(os.path.join(ln, d))]
        _re_refdir = re.compile('REFDIR=\$\{HOME\}/mitraille$')
        for d in dirs:
            for f in [os.path.join(d, f) for f in os.listdir(d)
                      if f.startswith('config_')]:
                with open(f, 'r') as of:
                    config = of.readlines()
                for i in range(len(config)):
                    if _re_refdir.match(config[i]):
                        config[i] = 'REFDIR=' + self.MITRA_HOME + '\n'
                        break
                with open(f, 'w') as of:
                    of.writelines(config)
        # /mitraillette.x
        _config = '# Get the configuration'
        for i in range(len(mitraillette_x)):
            if mitraillette_x[i].startswith(_config):
                mitraillette_x[i + 1] = re.sub('\$\{HOME\}/mitraille',
                                               self.MITRA_HOME,
                                               mitraillette_x[i + 1])
                break
        mitraillette_x_version = ('_' + version).join(['mitraillette', '.x'])
        with open(mitraillette_x_version, 'w') as m:
            m.writelines(mitraillette_x)
        os.chmod(mitraillette_x_version,
                 stat.S_IRWXU + stat.S_IRGRP + stat.S_IROTH)
        ln = self.mitra_x
        if os.path.exists(ln):
            os.remove(ln)
        os.symlink(mitraillette_x_version, ln)
        if not os.path.exists(cycle.lower()):
            os.mkdir(cycle.lower())
        self._complete_jobs_sets()

    # BUILD and RUN methods: to generate a new set of jobs and run it
    def bench_build_scripts(self, binaries, cycle,
                            jobset='default',
                            grep=None,
                            local_binary_name='MODEL.X',
                            out=sys.stdout):
        """
        Build a new set of jobs, and return the paths to associated scripts.

        Args:
        :param binaries: binary, binaries directory or set of binaries
                         associated to jobs, e.g.:
                         * 'path/to/mypack/bin' (directory)
                         * 'path/to/MASTER.x'
                         * {'default':'path/to/MASTER.x',
                            'JOB_ZZZ':'other/path/to/bin.x'}
        :param cycle: name of the cycle registered in mitraillette
        :param jobset: set of jobs to be generated, either from predefined
                       job_sets, or as a list of job names
        :param grep: filter on the job names: e.g. 'ADIAB' will run only jobs
                     that contains 'ADIAB' in name;
                     a '_r' can be added to reverse the filter, i.e.
                     'ADIAB_r' will run all jobs but those containing 'ADIAB'.
        :param local_binary_name: local name of the binary in scripts
        """
        self._set(binaries, cycle,
                  jobset=jobset,
                  grep=grep,
                  local_binary_name=local_binary_name)
        self._prepare_directives()
        self._build()
        out.write("".join(['Bench: ', self.benchid_path, '\n']))
        return self.scripts

    def bench_make(self,
                   whichjobs='all',
                   scheduler=MaxSimultaneousJobsScheduler(),
                   ignore_jobs=None,
                   cycle=None,
                   benchid=None):
        """
        Make a Bench object to run the jobs, given options proper to the
        JobsGenerator to filter them out.

        :param whichjobs: selects the jobs to be run, among
                          ('all', 'crashed',
                          {'only':'key', 'except':[key1, key2...]} (or a subset of),
                          ['jobname1', 'jobname2', ...])
        :param scheduler: scheduler object to rule the launching of jobs
        :param ignore_jobs: can be a list of jobs to ignore, if found in tree
        In case the bench has just been built, and **cycle** and **benchid**
        are not provided, the just-built are taken.
        :param cycle: name of the cycle registered in mitraillette
        :param benchid: id of the bench to be run ('mitraille_nnnn')
        """
        if cycle is None:
            cycle = self.cycle
        if benchid is None:
            benchid = self.benchid
        assert cycle is not None, \
               "no cycle has been initialized nor is given => .bench_build_scripts(...) before"
        assert benchid is not None, \
               "no bench has been built nor is given => .bench_build_scripts(...) before"
        to_ignore = copy.copy(self.phantom_jobs)
        if ignore_jobs is not None:
            to_ignore.extend(ignore_jobs)
        return super(Mitraillette, self).bench_make(whichjobs=whichjobs,
                                                    scheduler=scheduler,
                                                    ignore_jobs=to_ignore,
                                                    # mitraillette-specific
                                                    cycle=cycle,
                                                    benchid=benchid)

    def bench_run(self,
                  whichjobs='all',
                  scheduler=MaxSimultaneousJobsScheduler(),
                  interactive=True):
        """
        Run the Mitraillette jobs currently built.

        Other options:
        :param whichjobs: selects the jobs to be run, among
                          ('all', 'crashed',
                          {'only':'key', 'except':[key1, key2...]} (or a subset of),
                          ['jobname1', 'jobname2', ...])
        :param scheduler: scheduler object to rule the launching of jobs
        :param interactive: display an interactive monitoring
        """
        for k, v in defaults['environment'].items():
            os.environ[k] = v
        bench = self.bench_make(whichjobs=whichjobs,
                                scheduler=scheduler)
        os.environ['MIT_UNCHAINED_JOB '] = 'YES'  # this is left out when exiting
        bench.run(interactive=interactive)
        os.remove(os.path.join(self.workdir,
                               'test.x' + self.benchid2id(self.benchid)))

    def cyclepath(self, cycle):
        return os.path.join(self.workdir, cycle.lower())

    def benchpath(self, cycle, benchid):
        return os.path.join(self.cyclepath(cycle), benchid)

    def find_jobs(self, cycle, benchid=None):
        """
        Find jobs present in the **cycle** directory, optionally restricting
        the research to subdir **benchid** ('mitraille_nnnn'); **benchid** can
        also be a list of.
        """
        benches = self.find_benches(cycle, benchid)
        jobs = []
        for b in benches:
            jobs.extend([j.rstrip(self.job_suffix)
                         for j in os.listdir(self.benchpath(cycle, b))
                         if j.endswith(self.job_suffix)])
            jobs.extend([self.re_output.match(j).group('jobname')
                         for j in os.listdir(self.benchpath(cycle, b))
                         if self.re_output.match(j)])
        return set(jobs)

    def find_benches(self, cycle, benchid=None):
        """
        Find the subdirs 'mitraille_nnnn' for **cycle**.
        If **benchid** is given, restrict the research.
        """
        cyclepath = self.cyclepath(cycle)
        assert os.path.isdir(cyclepath), \
               '{} is not an existing directory'.format(cyclepath)
        if benchid is None or benchid == []:
            benches = [p for p in os.listdir(cyclepath)
                       if self._check_bench_exists(cycle, p, fatal=False)]
        elif isinstance(benchid, six.string_types):
            self._check_bench_exists(cycle, benchid, fatal=True)
            benches = [benchid]
        elif isinstance(benchid, list):
            benches = []
            for b in benchid:
                if self._check_bench_exists(cycle, b, fatal=False):
                    benches.append(b)
        return benches

    def find_latest_output(self, job, cycle, benchid=None):
        """
        Find latest output for **job** present in the **cycle** directory,
        optionally restricting the research to
        subdir **benchid** ('mitraille_nnnn'); (**benchid** can also be a
        list of).
        """
        benches = self.find_benches(cycle, benchid)
        job_out = None
        for b in benches:
            for p in os.listdir(self.benchpath(cycle, b)):
                _re = re.match('O' + job + '\.o\d+$', p)
                if _re:
                    j_ok = os.path.join(self.benchpath(cycle, b), p)
                    if job_out is None:
                        job_out = j_ok
                    else:
                        # get job output if more recent
                        if os.path.getmtime(j_ok) > os.path.getmtime(job_out):
                            job_out = j_ok
        return job_out

    def find_latest_outputs(self, cycle, benchid=None, jobset=None):
        """
        Find latest output for jobs of the given **jobset** present
        in **cycle** directory, optionally restricting the research to
        subdir **benchid** ('mitraille_nnnn'); (**benchid** can also be a
        list of).
        :param jobset: set of jobs to be generated, either from predefined
                       job_sets, or as a list of job names. If absent, the
                       research is done for all jobs found in the
                       up-quoted benches directories.
        """
        if jobset is not None:
            assert ((isinstance(jobset, six.string_types) and
                     jobset in self.jobs_sets) or
                    isinstance(jobset, list))
        if jobset is None:
            jobslist = list(self.find_jobs(cycle, benchid))
        elif isinstance(jobset, list):
            jobslist = jobset
        else:
            jobslist = list(self.jobs_sets.get(jobset, {jobset:''}))
        latest_outputs = {}
        for j in jobslist:
            latest_outputs[j] = self.find_latest_output(j, cycle, benchid)
        return latest_outputs

    # INNER methods: A, utilities
    def _check_bench_exists(self, cycle, benchid, fatal=True):
        bench_ok = True
        if not os.path.isdir(self.cyclepath(cycle)):
            bench_ok = False
            if fatal:
                raise OSError('{} is not an existing directory'.format(self.cyclepath(cycle)))
        if not re.match(self.re_benchid + '$', benchid):
            bench_ok = False
            if fatal:
                raise OSError("**benchid** syntax must be 'mitraille_nnnn'")
        if not os.path.isdir(self.benchpath(cycle, benchid)):
            bench_ok = False
            if fatal:
                raise OSError('{} is not an existing directory'.format(self.benchpath(cycle, benchid)))
        return bench_ok

    def _complete_jobs_sets(self):
        cfg = ConfigParser.ConfigParser(allow_no_value=True)
        cfg.read(os.path.join(os.path.dirname(__file__),
                              'jobs_sets.cfg'))  # TODO: move .cfg to mitraillette directory, for jobs sets to be consistent with mitraillette version
        self.jobs_sets = {s:[j.upper() for j in cfg.options(s)]
                          for s in cfg.sections()}
        jobs_guess = [f.rstrip(self.protojob_suffix)
                      for f in os.listdir(os.path.join(self.mit_install_dir,
                                                       'protojobs'))
                      if (f.endswith(self.protojob_suffix) and not
                          f.startswith('z_'))]
        self.jobs_sets['all'] = {j for j in jobs_guess}
        self.jobs_sets['P1+P2'] = {j for j in set(self.jobs_sets['P1'] +
                                                  self.jobs_sets['P2'])}
        self.jobs_sets['P1+P2+P3'] = {j for j in set(self.jobs_sets['P1'] +
                                                     self.jobs_sets['P2'] +
                                                     self.jobs_sets['P3'])}
        self.jobs_sets['default'] = self.jobs_sets[defaults['jobset']]

    # INNER methods: B, build/run
    def _set(self, binaries, cycle,
             jobset='default',
             grep=None,
             local_binary_name='MODEL.X'):
        """Initialize attributes used for the generation of scripts."""
        self.local_binary_name = local_binary_name
        self.binaries = binaries
        self.cycle = cycle.lower()
        self.cycle_path = self.cyclepath(self.cycle)
        if isinstance(jobset, six.string_types) and jobset not in self.jobs_sets:
            jobset = [jobset]  # suppose it is a single job name
        assert ((isinstance(jobset, six.string_types) and
                 jobset in self.jobs_sets) or
                isinstance(jobset, list))
        self.jobset = jobset
        if isinstance(jobset, list):
            self.jobslist = jobset
        else:
            self.jobslist = sorted(self.jobs_sets.get(jobset, {jobset:''}))
        if grep is not None:
            if grep.endswith('_r'):
                self.jobslist = [j for j in self.jobslist if grep[:-2] not in j]
            else:
                self.jobslist = [j for j in self.jobslist if grep in j]
        self.directives_filename = None
        self.benchid = None
        self.benchid_path = None
        self.scripts = {j:None for j in self.jobslist}

        self._set_binaries()

    def _set_binaries(self):
        """Sort binaries with regards to set of jobs."""
        if isinstance(self.binaries, six.string_types):
            # only one binary/directory is given
            if os.path.isdir(self.binaries):
                # directory containing binaries
                bindir = os.path.abspath(self.binaries)
                binaries_therein = os.listdir(bindir)
                self.binaries = {}
                for j in self.jobslist:
                    bs = self.jobs_binary_dict.get(j, self.jobs_binary_dict['default'])
                    bins = set(bs).intersection(set(binaries_therein))
                    # assert one (or+) convenient binary is present in bindir
                    if len(bins) == 0:
                        print("WARNING:",
                              "no convenient binary ({}) has been found in '{}' for job {}".format(
                                  [str(b) for b in bs], bindir, j))
                        self.phantom_jobs.append(j)
                        self.binaries[j] = None
                    else:
                        self.binaries[j] = os.path.join(bindir, sorted(bins)[0])
                assert len([j for j in self.binaries.keys()
                            if self.binaries[j] is not None]) > 0, \
                   "no convenient binary has been found in '{}' for jobset: check paths"
            else:
                # unique binary
                self.binaries = {j:os.path.abspath(self.binaries)
                                 for j in self.jobslist}
        elif isinstance(self.binaries, dict):
            # is a dict, with either each job or a subset and a 'default'
            default_binary = os.path.abspath(self.binaries.get('default', None))
            self.binaries = {j:os.path.abspath(self.binaries.get(j, default_binary))
                             for j in self.jobslist}
            assert None not in self.binaries.values(), \
                   "the set of binaries must either have a 'default' value" + \
                   "or contain one binary per job of the whole jobset"
        if len(set(self.binaries.values())) == 1:
            print('Test binary:', list(self.binaries.values())[0])
        else:
            print('Test binaries:')
            for k in sorted(self.binaries.keys()):
                print(k, ':', self.binaries[k])

    def _prepare_directives(self):
        """Prepare directives script (aka 'PRO_FILE')."""
        directives = []
        for j in self.jobslist:
            jobline = '{:<76}{}'.format(j, self.binaries[j])
            directives.append(jobline)
        t = time.gmtime()
        t = (t.tm_year, t.tm_mon, t.tm_mday,
             t.tm_hour, t.tm_min, t.tm_sec)
        now = datetime.datetime(*t).isoformat().replace(':', '')
        if isinstance(self.jobset, list):
            directives_filename = '_'.join([self.directives_prefix, now])
        else:
            directives_filename = '_'.join([self.directives_prefix, self.jobset, now])
        self.directives_filename = os.path.join(self.workdir,
                                                directives_filename)
        with open(self.directives_filename, 'w') as o:
            o.writelines([j + '\n' for j in directives])

    def _build(self):
        """Build scripts and give back the list of."""
        print("Build Mitraillette scripts (from {}) ...".format(self.mit_install_dir))
        assert os.path.exists(os.path.join(self.mit_install_dir, self.mitra_x)), \
               "script '{}' not found in directory {}".format(self.mitra_x,
                                                              self.mit_install_dir)
        cwd = os.getcwd()
        os.chdir(self.workdir)
        if not os.path.exists(self.cycle.lower()):
            os.mkdir(self.cycle.lower())
        for k, v in defaults['environment'].items():
            os.environ[k] = v
        assert os.environ.get('MIT_INSTALL_DIR', self.mit_install_dir) == self.mit_install_dir, \
            ("Inconsistency between env variable MIT_INSTALL_DIR={} " +
             "and the specified mitraillette install: {}".
             format(os.environ.get('MIT_INSTALL_DIR'),
                    self.mit_install_dir))
        if 'MIT_INSTALL_DIR' not in os.environ:
            os.environ['MIT_INSTALL_DIR'] = self.mit_install_dir
        directives_filename = os.path.relpath(self.directives_filename)
        prep_out = subprocess.check_output([os.path.join(self.mit_install_dir,
                                                         self.mitra_x),
                                            self.cycle.upper(),
                                            directives_filename],
                                           stderr=subprocess.STDOUT)
        prep_out = prep_out.split('\n')
        for l in prep_out:
            bench_numid = re.match('.+BEGINNING OF mitraillette\.x.+id \= (?P<id>\d{4}) \)', l)
            # bench_numid = re.match(' \*\*M_INFO   \*\* BEGINNING OF mitraillette\.x \( id = (?P<id>\d{4}) \)$', l)
            if bench_numid:
                bench_numid = bench_numid.group('id')
                break
        if not bench_numid:
            raise ValueError('Not able to find PID in mitraillette.x output.')
        self.benchid = '_'.join(['mitraille', bench_numid])
        self.benchid_path = os.path.abspath(os.path.join(self.cycle_path,
                                                         self.benchid))
        jobs_ok = self.find_jobs(self.cycle, self.benchid)
        assert len(jobs_ok) > 0, \
               """unable to build any job script with the given
               jobset = '{}'""".format(str(self.jobset))
        assert set(jobs_ok) == set(self.jobslist), \
               """jobs are missing for cycle {}, benchid {} w.r.t. the
               requested jobset.""".format(self.cycle, self.benchid)
        for j in self.jobslist:
            self.scripts[j] = os.path.join(self.benchid_path,
                                           self.jobname2script(j))
        # disable old jobs chaining
        for c in os.listdir(self.benchid_path):
            if c.startswith('chainjob_'):
                os.remove(os.path.join(self.benchid_path, c))
        for f in ['test', 'rank_last', 'rank_file', 'job_end']:
            x = '.x'.join([f, bench_numid])
            os.remove(x)
        testx = ''.join(['test.x', bench_numid])
        with open(testx, 'w') as t:
            t.write('#!/bin/ksh\n')
            t.write('#hacked by MOCUBA: chaining disabled\n')
        os.chmod(testx, stat.S_IRWXU + stat.S_IRGRP + stat.S_IROTH)
        # and clean a bit
        logdir = 'log'
        if not os.path.exists(logdir):
            os.mkdir(logdir)
        directives_filename = os.path.join(logdir,
                                           '_'.join(['directives',
                                                     bench_numid]))
        os.rename(self.directives_filename, directives_filename)
        self.directives_filename = directives_filename
        for f in ['mitraillette.o',
                  '_'.join(['log', 'file', self.cycle.upper(), ''])]:
            f += bench_numid
            os.rename(f, os.path.join(logdir, f))
        os.chdir(cwd)
