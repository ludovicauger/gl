#!/usr/bin/env python

"""
this tool is intended to check the little uf.bin file produced by the
DirectBinaryIO/TestUnformattedIO.F90 test program.

This program writes 3 integer numbers from fortran to an unformatted
outputfile. This test was implemented because we have seen some strange
incompatibilities when handling binary files. Especially the 4 byte head
and tail that fortran normally adds with each write command, is not
always 4 bytes long ... Some fortran compilers (I recall some early
gfortran versions and also f95) actually wrote 8 bytes here. Note that
this actually is allowed by the fortran standard, binary output is not
guaranteed to be compatible between different platforms/compilers.

This python script has been used while debugging this situation. At the
moment we have no longer such strangely-behaving compilers, but it
seems usefull to keep this script around just in case things like these
pop up again....
"""

import struct

file1 = "../../Test/DirectBinaryIO/uf.bin"
file2 = "../../Test/DirectBinaryIO/uf.bin.expected.AIX_f90"
file3 = "../../Test/DirectBinaryIO/uf.bin.expected.LINUX_pgf90"

def RunTest(file,verbose=False):
    data=open(file).read()
    # read as little endian
    f=r"<5l"
    result_le = struct.unpack(f,data)
    # read with default endianness
    f=r"5l"
    result_de = struct.unpack(f,data)
    # read as big-endian
    f=r">5l"
    result_be = struct.unpack(f,data)

    if (verbose):
        print "result_le: ",result_le
        print "result_de: ",result_de
        print "result_be: ",result_be

    expected_result = (12, 23, 161, 937, 12)

    try:
        assert ( (result_le == expected_result) or
                 (result_be == expected_result)  )
        print "content seems fine for file: ",file
    except:
        print "ERROR in RunTest:"
        print "data: ",data

    # cal struct size
    f=r"<5l"
    size_le = struct.calcsize(f)
    if (verbose):
        print "f: "+f+" size_le: ",size_le

    f=r"5l"
    size_de = struct.calcsize(f)
    if (verbose):
        print "f: "+f+" size_de: ",size_de

    f=r">5l"
    size_be = struct.calcsize(f)
    if (verbose):
        print "f: "+f+" size_be: ",size_be

    expected_size = 20
    try:
        assert( (size_le == 20) and
                (size_de == 20) and
                (size_be == 20)    )
        print "size seems fine for file: ",file
    except:
        print "ERROR in RunTest:"
        print "unexpected size: ",size
        
RunTest(file1)
RunTest(file2)
RunTest(file3)

