#!/usr/bin/env python
# -*- coding: utf-8 -*-
from __future__ import print_function

import sys

import common
import footprints

tntlog = footprints.loggers.getLogger('tntlog')

# Other known namelist macros (not to be substituted)
_OTHER_KNM = set(['substr6', 'substrA', 'substrC', 'XMP_TYPE', 'XLOPT_SCALAR',
                  'XNCOMBFLEN', 'val_sitr', 'val_sipr', '_lbias_', '_lincr_',
                  'PERTURB'])
KNOWN_NAMELIST_MACROS = common.data.namelists.KNOWN_NAMELIST_MACROS.union(_OTHER_KNM)



###############################################################################
def check(filename):
    """Check some consistencies in namelist keys."""

    messages = []
    
    # read namelist
    container = footprints.proxy.container(filename=filename)
    namelist = common.data.namelists.NamelistContent(macros={k:None for k in KNOWN_NAMELIST_MACROS})
    namelist.slurp(container)

    # LREGETA
    if namelist.has_key('NAMCT0'):
        if namelist['NAMCT0'].has_key('LREGETA') != namelist['NAMCT0'].has_key('LVFE_REGETA'):
            messages.append('   > NAMCT0 !!! LREGETA and LVFE_REGETA must go by pair')
    # LSETTLS/LNESC
    if namelist.has_key('NAMDYNA'):
        settls = [namelist['NAMDYNA'].has_key(k) for k in ['LSETTLS', 'LSETTLSV', 'LSETTLST']]
        nesc = [namelist['NAMDYNA'].has_key(k) for k in ['LNESC', 'LNESCV', 'LNESCT']]
        if not (len(settls+nesc) == sum([int(b) for b in settls+nesc])):
            messages.append('   > NAMDYNA !!! LSETTLS* and LNESC* must go together (6 elements)')
    # NAMGFL
    if namelist.has_key('NAMGFL'):
        if any([k.endswith('%LPT') for k in namelist['NAMGFL'].keys()]):
            messages.append('   > NAMGFL !!! attributes %LPT are prohibited')
        if any([k.endswith('%LPC') for k in namelist['NAMGFL'].keys()]):
            messages.append('   > NAMGFL !!! attributes %LPC are prohibited')
    
    return messages

def check_and_write(filename, out=sys.stdout):
    """Wrapped check and write."""
    out.write(filename)
    checked = check(filename)
    if len(checked) == 0:
        out.write(': OK\n')
    else:
        out.write(':\n')
        for m in checked:
            out.write(m + '\n')



if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description='A namelist checker for some consistencies.',
                                     epilog='End of help for: %(prog)s')
    parser.add_argument('namelists',
                        type=str,
                        nargs='+',
                        help='namelist(s) file(s) to be processed.')
    parser.add_argument('-o',
                        dest='output',
                        type=str,
                        default=None,
                        help='output file.')
    args = parser.parse_args()
    if isinstance(args.output, str):
        out = open(args.output, 'w')
    else:
        out = sys.stdout

    for nam in args.namelists:
        check_and_write(nam, out=out)
