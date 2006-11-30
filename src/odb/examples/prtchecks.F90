      SUBROUTINE prtchecks(handle, myproc, nproc, npools)
      USE odb, only : ODB_addview, ODB_print
      implicit none
      integer, intent(in) :: handle, myproc, nproc, npools
      character(len=*), parameter :: dir = '$ODB_SRCPATH/'
      character(len=20) cset(2)
      integer rc

c--   'hdr' & 'body'

      rc = ODB_print(handle,'@hdr',
     $     file=dir//'@hdr')

      rc = ODB_print(handle,'@body',
     $     file=dir//'@body')
      
c--   'has_dollars'

      cset(1) = '$aux = 0'
      cset(2) = '$var = 0'
      rc = ODB_addview(handle, 'has_dollars',
     $     set=cset(1:2),
     $     select='procid, seqno, lat, lon, varno, depar',
     $     from='hdr, body',
     $     where='procid = $var')

      rc = ODB_print(handle, 'has_dollars',
     $     file=dir//'has_dollars.case=a')

      rc = ODB_print(handle, 'has_dollars',
     $     file=dir//'has_dollars.case=b',
     $     pevar='$var')

      rc = ODB_print(handle, 'has_dollars',
     $     file=dir//'has_dollars.case=c',
     $     pevar='$aux')

      rc = ODB_print(handle, 'has_dollars',
     $     file=dir//'has_dollars.case=d',
     $     pevar='not_defined')

c--   'no_dollars'

      cset(1) = '$aux = 0'
      rc = ODB_addview(handle, 'no_dollars',
     $     set=cset(1:1),
     $     select='procid, seqno, lat, lon, varno, depar',
     $     from='hdr, body',
     $     where='procid = 0')

      rc = ODB_print(handle, 'no_dollars',
     $     file=dir//'no_dollars.case=e')

      rc = ODB_print(handle, 'no_dollars',
     $     file=dir//'no_dollars.case=f',
     $     pevar='$var')

      rc = ODB_print(handle, 'no_dollars',
     $     file=dir//'no_dollars.case=g',
     $     pevar='$aux')

      rc = ODB_print(handle, 'no_dollars',
     $     file=dir//'no_dollars.case=h',
     $     pevar='not_defined')

c--   Two new cases with & w/o dollars

      rc = ODB_print(handle, 'has_dollars',
     $     file=dir//'has_dollars.case=i',
     $     replicate_PE=1)

      rc = ODB_print(handle, 'no_dollars',
     $     file=dir//'no_dollars.case=j',
     $     replicate_PE=1)

      END SUBROUTINE prtchecks
