      INTEGER_M, parameter :: big = 2147483647
      INTEGER_M, parameter :: maxsrcs = 99
      INTEGER_M, parameter :: nsubtypes = 255
      INTEGER_M src_count(-1:maxsrcs)
      INTEGER_M src_actual(-1:maxsrcs)
      INTEGER_M duplis(0:nsubtypes,-1:maxsrcs)
      INTEGER_M duplismap(0:nsubtypes,-1:maxsrcs,-1:maxsrcs)
      character(len=8) srcs(-1:maxsrcs)
      character(len=30) subtypenames(0:nsubtypes)
      INTEGER_M sum_subtype_count(0:nsubtypes)
      INTEGER_M subtype_count(0:nsubtypes,-1:maxsrcs)
      INTEGER_M nsrcs
      INTEGER_M sprec(0:maxsrcs)
      common/area0/nsrcs
      common/area1/src_count, src_actual
      common/area2/duplis,duplismap
      common/area3/srcs
      common/area4/subtypenames
      common/area5/sum_subtype_count,subtype_count
      common/area6/sprec

