      SUBROUTINE freemem_obsort(klog_io, cdtable_name)

      USE YOMSIZEOF, ONLY : SIZEOF_INT
      USE YOMSEQNO , ONLY : NUM_CMP_SEQNO_LIST,CMP_SEQNO_LIST,
     &                      NSEQNO_OBSORT

      implicit none
      integer, intent(in)       :: klog_io
      character*(*), intent(in) :: cdtable_name
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "memory_usage.h"
      END INTERFACE

c--      write(klog_io,*)'FREEMEM_OBSORT: Table="'//cdtable_name//'"'

      if (cdtable_name == 'NSEQNO_OBSORT') then
         if (ALLOCATED(NSEQNO_OBSORT)) then
            call memory_usage(klog_io,'NSEQNO_OBSORT',
     $           -size(NSEQNO_OBSORT),sizeof_int)
            DEALLOCATE(NSEQNO_OBSORT)
         endif
      else if (cdtable_name == 'CMP_SEQNO_LIST') then
         if (ALLOCATED(CMP_SEQNO_LIST)) then
            call memory_usage(klog_io,'CMP_SEQNO_LIST',
     $           -size(CMP_SEQNO_LIST),sizeof_int)
            DEALLOCATE(CMP_SEQNO_LIST)
            NUM_CMP_SEQNO_LIST = 0
         endif
      endif

      END SUBROUTINE freemem_obsort


