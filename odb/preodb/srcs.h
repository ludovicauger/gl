      INTEGER_M, parameter :: nsrcs = 24
      INTEGER_M, parameter :: nsubtypes = 255
      INTEGER_M src_count(-1:nsrcs)
      INTEGER_M src_actual(-1:nsrcs)
      INTEGER_M duplis(0:nsubtypes,-1:nsrcs)
      INTEGER_M duplismap(0:nsubtypes,-1:nsrcs,-1:nsrcs)
      character(len=8) srcs(-1:nsrcs)
      character(len=30) subtypenames(0:nsubtypes)
      INTEGER_M sum_subtype_count(0:nsubtypes)
      INTEGER_M subtype_count(0:nsubtypes,-1:nsrcs)
      common/area1/src_count, src_actual
      common/area2/duplis,duplismap
      common/area3/srcs
      common/area4/subtypenames
      common/area5/sum_subtype_count,subtype_count
