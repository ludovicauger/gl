#!/usr/bin/env python3

'''
a little conversion script to convert the lut.dat ascii
file to fortran code to be included in the
lut_feature_detect.F90 module.
'''

import numpy

infile = "lut.dat"
outfile = "lut.F90"
data = numpy.genfromtxt(infile)

fd_out = open(outfile, 'wt')
for i, profile in enumerate(data.T):
    txt = '    lut_fd(:, {}) = '.format(i+1)+'(/ &\n'
    for j in range(9):
        txt += ('        '+ 
                ', '.join('{:12.10f}_r8_'.format(val)
                          for val in profile[0+j*3:3+j*3]))
        if j < 8:
            txt += ', &\n'
        else:
            txt += '  &\n'
    txt += '        /)\n'
    fd_out.write(txt)

fd_out.close()
