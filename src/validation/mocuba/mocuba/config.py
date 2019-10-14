#!/usr/bin/env python
# -*- coding: utf-8 -*-

from __future__ import print_function, absolute_import, unicode_literals, division
"""
Contains config parameters for MOCUBA
"""

import os

# GENERAL STUFF
#: autoadjust width of JobName column (workload_managers)
autoadjust_jobs_manager_print = True
#: time in seconds between two checkouts of results (workload_managers)
refresh_frequency = 5

# Mitraillette
#: host for mitraillette
mitraillette_station = os.environ['HOSTNAME']
# ignore node for Bull
for h in ['beaufix', 'prolix']:
    if h in os.environ['HOSTNAME']:
        mitraillette_station = h
        break

#: mitraillette default stuff
mitraillette_defaults = {
    'mit_install_dir':os.environ.get('MIT_INSTALL_DIR',
                                     os.path.join(os.environ['HOME'], 'mitraillette')),
    'KY_mit_install_dir':'/home/gmap/mrpm/yessad/mitraille_cur',
    'mitra_x':'mitraillette.x',
    'local_binary_name':'MODEL.x',
    'jobset':'P1+P2',
    'environment':{'STATION':mitraillette_station,
                   'PMAHOME':'/home/gmap/mrpm/marguina',  # useless now
                   'REKHOME':'/home/gmap/mrpm/khatib'  # useless now
                   }}
mitraillette_defaults['workdir'] = os.environ.get('MIT_WORKDIR',
                                                  mitraillette_defaults['mit_install_dir'])

#: ciboulette default subtitle
ciboulette_default_subtitle = "<br>".join(["- browse mitraillette output -",
                                           "(si boulette il y a, rapidement t'en rendre compte tu pourras)"])
#: default system workload manager to use
default_system_workload_manager = 'SLURM'
