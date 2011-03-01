#!/usr/bin/env python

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

