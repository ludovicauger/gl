      INTEGER(KIND=JPIM), parameter :: big = 2147483647
      INTEGER(KIND=JPIM), parameter :: maxsrcs = 99
      INTEGER(KIND=JPIM), parameter :: nsubtypes = 255
      INTEGER(KIND=JPIM) src_count(-1:maxsrcs)
      INTEGER(KIND=JPIM) src_actual(-1:maxsrcs)
      INTEGER(KIND=JPIM) duplis(0:nsubtypes,-1:maxsrcs)
      INTEGER(KIND=JPIM) duplismap(0:nsubtypes,-1:maxsrcs,-1:maxsrcs)
      character(len=8) srcs(-1:maxsrcs)
      character(len=30) subtypenames(0:nsubtypes)
      INTEGER(KIND=JPIM) sum_subtype_count(0:nsubtypes)
      INTEGER(KIND=JPIM) subtype_count(0:nsubtypes,-1:maxsrcs)
      INTEGER(KIND=JPIM) nsrcs
      INTEGER(KIND=JPIM) sprec(0:maxsrcs)
      common/area0/nsrcs
      common/area1/src_count, src_actual
      common/area2/duplis,duplismap
      common/area3/srcs
      common/area4/subtypenames
      common/area5/sum_subtype_count,subtype_count
      common/area6/sprec

