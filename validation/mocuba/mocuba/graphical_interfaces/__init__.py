#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division

"""
Graphical interfaces tools.
"""

import os
import string
import math

import arpifs_listings
# error codes
from arpifs_listings.util import PARSING_ERROR_CODE  # 999
from arpifs_listings.util import CRASHED_JOB_ERROR_CODE  # -1
from arpifs_listings.util import MISSING_OUTPUT_ERROR_CODE  # -2
from arpifs_listings.util import FOUND_NAN_ERROR_CODE  # -3
# who's guilty
GUILTY_TEST = 100
GUILTY_REF = 200
GUILTY_BOTH = 300
# who's guilty for what
CRASHED_TESTJOB_ERROR_CODE = CRASHED_JOB_ERROR_CODE - GUILTY_TEST
CRASHED_REFJOB_ERROR_CODE = CRASHED_JOB_ERROR_CODE - GUILTY_REF
CRASHED_BOTHJOB_ERROR_CODE = CRASHED_JOB_ERROR_CODE - GUILTY_BOTH
MISSING_TESTOUTPUT_ERROR_CODE = MISSING_OUTPUT_ERROR_CODE - GUILTY_TEST
MISSING_REFOUTPUT_ERROR_CODE = MISSING_OUTPUT_ERROR_CODE - GUILTY_REF
MISSING_BOTHOUTPUT_ERROR_CODE = MISSING_OUTPUT_ERROR_CODE - GUILTY_BOTH
FOUND_NAN_INTEST_ERROR_CODE = FOUND_NAN_ERROR_CODE - GUILTY_TEST
FOUND_NAN_INREF_ERROR_CODE = FOUND_NAN_ERROR_CODE - GUILTY_REF
FOUND_NAN_INBOTH_ERROR_CODE = FOUND_NAN_ERROR_CODE - GUILTY_BOTH

from mocuba.config import ciboulette_default_subtitle
from mocuba.util import get_subdir
from mocuba.jobs_generators.mitraillette import Mitraillette


# Ciboulette: parse Mitraillette outputs and build html scorecard
def ciboulette(cycles,
               intersection=False,
               benches=None,
               title='Ciboulette',
               subtitle=ciboulette_default_subtitle,
               validation_of=None,
               outname=None,
               suffix='',
               debug=False,
               grep=None):
    """
    Browse **cycles** directories looking for jobs output, compute comparisons,
    then build a html Ciboulette file.

    :param cycles: directories to be tested, given as a dict, e.g.
                   {'test':'cy44',
                    'ref':'cy43t2'}
                   or
                   {'test':'cy45',
                    'ref':'/home/grp/otheruser/mitraille/cy44'}
    :param intersection: whether to build the csv for:
                         - True: only jobs present in both cycles
                         - False: jobs present in at least one of the cycles
    :param benches: to optionally restrain browsing of subdirectories
                    inside **cycles**, e.g.
                    {'test':['mitraille_0273', 'mitraille_0274'],
                     'ref':'mitraille_0287'}
                    will only search for jobs in those benches of cycles.
    :param title: title for the html page
    :param subtitle: subtitle for the html page
    :param validation_of: comment to be printed about what is being validated;
                          default is the test/ref cycles
    :param outname: to specify the output html file name, instead of the
                    default :
                    *cycles['test'] + '-' + cycles['ref'] + suffix + '.html'*
    :param suffix: suffix for the outname default
    :param grep: filter on the job names: e.g. 'ADIAB' will run only jobs
                 that contains 'ADIAB' in name;
                 a '_r' can be added to reverse the filter, i.e.
                 'ADIAB_r' will run all jobs but those containing 'ADIAB'.
    """
    # 0. Internal parameters
    root = 'MIT'
    columns = ['id', 'value',
               'test_cycle', 'test_mdir', 'test_numid',
               'ref_cycle', 'ref_mdir', 'ref_numid']
    template_html = os.path.join(os.path.dirname(os.path.realpath(__file__)),
                                 'ciboulette_tmpl.html')
    errors = {'crashed_value':CRASHED_JOB_ERROR_CODE,
              'crashed_test_value':CRASHED_TESTJOB_ERROR_CODE,
              'crashed_ref_value':CRASHED_REFJOB_ERROR_CODE,
              'crashed_both_value':CRASHED_BOTHJOB_ERROR_CODE,
              'missing_output':MISSING_OUTPUT_ERROR_CODE,
              'missing_test_output':MISSING_TESTOUTPUT_ERROR_CODE,
              'missing_ref_output':MISSING_REFOUTPUT_ERROR_CODE,
              'missing_both_output':MISSING_BOTHOUTPUT_ERROR_CODE,
              'found_nan_intest':FOUND_NAN_INTEST_ERROR_CODE,
              'found_nan_inref':FOUND_NAN_INREF_ERROR_CODE,
              'found_nan_inboth':FOUND_NAN_INBOTH_ERROR_CODE,
              'unknown_status':PARSING_ERROR_CODE}

    # 1. Initialisations
    assert (isinstance(cycles, dict) and set(cycles.keys()) == set(('test', 'ref')))
    basenames_cycles = {k:os.path.basename(v) for k, v in cycles.items()}
    paths_cycles = {'test':os.path.abspath(cycles['test']),
                    'ref':os.path.abspath(cycles['ref'])}
    assert len([d for d in os.listdir(paths_cycles['test']) if d.startswith('mitraille_')]), \
           'Test directory({}) contains no "mitraille_****" bench.'.format(paths_cycles['test'])
    assert len([d for d in os.listdir(paths_cycles['ref']) if d.startswith('mitraille_')]), \
           'Ref directory({}) contains no "mitraille_****" bench.'.format(paths_cycles['ref'])
    print("=== Parsing outputs for Ciboulette ===")
    if validation_of is None:
        validation_of = ' '.join([basenames_cycles['test'],
                                  'vs.',
                                  basenames_cycles['ref']])
    print('Validation of:', validation_of)
    print('Test location:', paths_cycles['test'])
    print('Ref location:', paths_cycles['ref'])
    assert benches is None or (isinstance(benches, dict) and
                               set(benches.keys())).issubset(set(['ref', 'test']))
    if benches is None:
        benches = {'ref':None, 'test':None}
    if outname is None:
        outname = basenames_cycles['test'] + '-' + basenames_cycles['ref'] + suffix + '.html'
        outname = os.path.join(os.path.dirname(paths_cycles['test']), outname)
    print('Output name:', os.path.abspath(outname))
    if 'beaufix' in os.environ.get('HOSTNAME', False):
        print('Link:', os.path.abspath(outname).replace(os.environ['HOME'],
                                                        'ftp:' + os.environ['LOGNAME'] + '@beaufix'))
    with open(template_html, 'r') as t:
        html = string.Template(''.join(t.readlines()))

    # 2. Build set of existing jobs in repositories test and ref
    M = {k:Mitraillette(workdir=os.path.dirname(paths_cycles[k]),
                        phantom=True)
         for k in ('ref', 'test')}
    for k in ('test', 'ref'):
        benches_k = M[k].find_benches(basenames_cycles[k], benchid=benches.get(k))
        print('Benches for', k, '(' + basenames_cycles[k] + '):', sorted([str(b) for b in benches_k]))
    alljobs = {k:M[k].find_jobs(basenames_cycles[k], benches.get(k)) for k in ('test', 'ref')}
    if intersection:
        jobs_set = list(set(alljobs['test']).intersection(set(alljobs['ref'])))
    else:
        jobs_set = list(set(alljobs['test']).union(set(alljobs['ref'])))
    if grep is not None:
        if grep.endswith('_r'):
            jobs_set = [j for j in jobs_set if grep[:-2] not in j]
        else:
            jobs_set = [j for j in jobs_set if grep in j]
    latest_outputs = {k:M[k].find_latest_outputs(basenames_cycles[k], benches.get(k), jobs_set)
                      for k in ('test', 'ref')}
    print('Number of jobs processed: ' + str(len(jobs_set)))

    tree = []
    csv = [','.join(columns) + r',\n',
           root + r',\n']
    crashed_count = 0
    compared_count = 0
    missing_output_count = 0
    failed_comparison_count = 0

    # 3. Loop on jobs
    for j in sorted(jobs_set):
        if debug:
            print('=>', j)
        job_in_csv = {'id':'_'.join([root, j]) + '_job',
                      'value':None,
                      'test_cycle': basenames_cycles['test'],
                      'test_mdir':None,
                      'test_numid':None,
                      'ref_cycle': cycles['ref'],
                      'ref_mdir':None,
                      'ref_numid':None,
                      }
        # complete csv with parents tree
        jsplit = j.split('_')
        depth = len(jsplit)
        for i in range(depth):
            parent = '_'.join(jsplit[:i + 1])
            if parent not in tree:
                tree.append(parent)
                csv.append('_'.join([root, parent]) + r',\n')
        # check status and try to compare norms
        if None not in (latest_outputs['test'][j], latest_outputs['ref'][j]):
            # outputs are present
            outputs = {k:arpifs_listings.listings.OutputListing(latest_outputs[k][j],
                                                                M[k].pattern_to_parse(j))
                       for k in ('test', 'ref')}
            job_in_csv['test_mdir'] = get_subdir(outputs['test'].filename)
            job_in_csv['test_numid'] = M['test'].output2jobid(outputs['test'].filename)
            job_in_csv['ref_mdir'] = get_subdir(outputs['ref'].filename)
            job_in_csv['ref_numid'] = M['ref'].output2jobid(outputs['ref'].filename)
            if outputs['test'].look_for_end() and outputs['ref'].look_for_end():
                # job reached end
                outputs['test'].parse_patterns(flush_after_reading=True)
                outputs['ref'].parse_patterns(flush_after_reading=True)
                if outputs['test'].patterns_count == 0 or outputs['ref'].patterns_count == 0:
                    # case 1: unable to parse
                    job_in_csv['value'] = PARSING_ERROR_CODE
                    failed_comparison_count += 1
                else:
                    # case 2: parsing output OK
                    try:
                        digit = arpifs_listings.listings.compare(outputs['test'],
                                                                 outputs['ref'],
                                                                 which='all',
                                                                 onlymaxdiff=True,
                                                                 mode='get_worst')
                    except Exception:
                        print('Exception encountered while parsing-comparing' +
                              ' {} // {}'.
                              format(outputs['test'].filename,
                                     outputs['ref'].filename))
                        digit = PARSING_ERROR_CODE
                    if digit == FOUND_NAN_ERROR_CODE:
                        if any([n.found_NaN for n in
                                outputs['test'].normset.norms_at_each_step]):
                            digit = FOUND_NAN_INTEST_ERROR_CODE
                        elif any([n.found_NaN for n in
                                  outputs['ref'].normset.norms_at_each_step]):
                            digit = FOUND_NAN_INREF_ERROR_CODE
                        if (any([n.found_NaN for n in
                                 outputs['test'].normset.norms_at_each_step]) and
                            any([n.found_NaN for n in
                                 outputs['ref'].normset.norms_at_each_step])):
                            digit = FOUND_NAN_INBOTH_ERROR_CODE
                    job_in_csv['value'] = int(math.ceil(digit))  # ceil: for C501, to ensure small differences not to appear as 0
                    # Write norms comparisons file
                    # nomenclature example: d.JOBID.468454-cy43t2.468433
                    out_comp = os.path.join(os.path.dirname(outputs['test'].filename),
                                            'd.' + j + '.' + job_in_csv['test_numid'] +
                                            '-' + basenames_cycles['ref'] + '.' + job_in_csv['ref_numid'])
                    if outputs['test'].pattern_type == 'TL-test':
                        out_comp += '.png'
                        mode = 'plot'
                    else:
                        out_comp = open(out_comp, "w")
                        mode = 'text'
                    arpifs_listings.listings.compare(outputs['test'],
                                                     outputs['ref'],
                                                     which='all',
                                                     onlymaxdiff=False,
                                                     mode=mode,
                                                     out=out_comp)
                    compared_count += 1
            else:
                # case 3: crashed job
                if not outputs['test'].look_for_end():  # test crashed
                    job_in_csv['value'] = CRASHED_TESTJOB_ERROR_CODE
                    crashed_count += 1
                else:
                    job_in_csv['value'] = CRASHED_REFJOB_ERROR_CODE
                if not (outputs['test'].look_for_end() or outputs['ref'].look_for_end()):
                    job_in_csv['value'] = CRASHED_BOTHJOB_ERROR_CODE
        else:
            # case 4: missing output
            job_in_csv['value'] = MISSING_OUTPUT_ERROR_CODE
            if latest_outputs['test'][j] is None:
                job_in_csv['test_mdir'] = '__missing_output__'
                job_in_csv['test_numid'] = '__missing_output__'
                job_in_csv['ref_mdir'] = get_subdir(latest_outputs['ref'][j])
                job_in_csv['ref_numid'] = M['test'].output2jobid(latest_outputs['ref'][j])
                job_in_csv['value'] = MISSING_TESTOUTPUT_ERROR_CODE
                missing_output_count += 1
            elif latest_outputs['ref'][j] is None:
                job_in_csv['test_mdir'] = get_subdir(latest_outputs['test'][j])
                job_in_csv['test_numid'] = M['ref'].output2jobid(latest_outputs['test'][j])
                job_in_csv['ref_mdir'] = '__missing_output__'
                job_in_csv['ref_numid'] = '__missing_output__'
                job_in_csv['value'] = MISSING_REFOUTPUT_ERROR_CODE
            if latest_outputs['test'][j] is None and latest_outputs['ref'][j] is None:
                job_in_csv['value'] = MISSING_BOTHOUTPUT_ERROR_CODE
        # complete csv with job information
        line = [str(job_in_csv[k]) for k in columns]
        csv.append(','.join(line) + r'\n')

    inlined_data = "'" + "'+\n'".join(csv) + "'"
    if benches['test'] is not None:
        validation_of += ' [' + str(M['test'].benchid2id(benches['test'])) + ']'
    outhtml = html.substitute(inlined_data=inlined_data,
                              title=title,
                              subtitle=subtitle,
                              validation_of=validation_of,
                              **errors)
    with open(outname, 'w') as out:
        out.write(outhtml)

    print('=== Jobs counts ===')
    print('Compared:', str(compared_count))
    print('Crashed:', str(crashed_count))
    print('Failed comparison:', str(failed_comparison_count))
    print('Missing outputs:', str(missing_output_count))

    return os.path.abspath(outname)
