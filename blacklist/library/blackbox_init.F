      SUBROUTINE blackbox_init(KOUT, CDATA_NAME, KDATA,
     $                         KMDI,
     $                         KANDATE, KANTIME,
     $                         KCOMPDATE, KCOMPTIME,
     $                         KFEEDBACK_SIZE, KRETCODE)
      implicit none
      integer, intent(in)       :: KOUT, KDATA, KMDI
      character*(*), intent(in) :: CDATA_NAME(KDATA)
      integer,  intent(out)     :: KANDATE, KANTIME
      integer,  intent(out)     :: KCOMPDATE, KCOMPTIME
      integer,  intent(out)     :: KFEEDBACK_SIZE, KRETCODE
! === END OF INTERFACE BLOCK ===

c--   NAME_INDEX-definition
#include "yomblackbox.h"

      character*80 CL
      integer j, jj, is_char, is_special
      character*5 CL_is_char, CL_is_special

c--   Perform dynamic linking
      KRETCODE = 0
      CALL dynamic_linking(KRETCODE)
      if (KRETCODE /= 0) then
         write(KOUT,*) 'BLACKBOX_INIT: Dynamic linking failed'
         return
      endif

c--   Provide the universal missing data indicator, typically the 2147483647 (2^31-1)
      write(KOUT,*)
     $'BLACKBOX_INIT: Missing Data Indicator (absolute) to be used = ',
     $abs(KMDI)
      CALL fput_mdi(abs(KMDI))       ! C-routine in "dynamic_symbols.c"

c--   Get the analysis date and time for which the BLACKLIST was compiled
      CALL fget_date_and_time(
     $     KANDATE, KANTIME,
     $     KCOMPDATE, KCOMPTIME
     $     )                    ! C-routine in "dynamic_symbols.c"
      write(KOUT,'(1x,a,i12.8,i12.6)')
     $'BLACKBOX_INIT:    Analysis date & time of the BLACKLIST: ',
     $KANDATE, KANTIME
      write(KOUT,'(1x,a,i12.8,i12.6)')
     $'BLACKBOX_INIT: Compilation date & time of the BLACKLIST: ',
     $KCOMPDATE, KCOMPTIME

      CALL fget_symbol_table_len(NAME_INDEX_LEN)      ! C-routine in "dynamic_symbols.c"
      write(KOUT,*)
     $'BLACKBOX_INIT: Number of predefined symbols=',
     $ NAME_INDEX_LEN

      write(KOUT,*)
      write(KOUT,*) 'BLACKBOX_INIT: List of predefined symbols:'
      write(KOUT,1004) 
     $     ' ','Symbol name', 'C-index', 'String ?', 'Special ?',
     $     ' ','===========', '=======', '========', '========='

      do j=0,NAME_INDEX_LEN-1
         call fget_symbol(j, CL, is_char, is_special) ! C-routine in "dynamic_symbols.c"
         CL_is_char = 'No'   
         if (is_char == 1) CL_is_char = 'Yes'
         CL_is_special = 'No'
         if (is_special == 1) CL_is_special = 'Yes'
         write(KOUT,1002) 
     $        trim(adjustl(CL)), j, CL_is_char, CL_is_special
 1002    format(1x,12x,2x,a30,2x,i12,2x,a10,2x,a10)
      enddo

      allocate(NAME_INDEX(0:NAME_INDEX_LEN-1))
      NAME_INDEX(:) = 2147483647

      write(KOUT,*)
      write(KOUT,*)
     $'BLACKBOX_INIT: Number of user supplied symbols=',
     $ KDATA

      write(KOUT,*)
      write(KOUT,*) 'BLACKBOX_INIT: List of user supplied symbols:'
      write(KOUT,1004) 
     $'User index', 'User symbol', 'C-index', 'String ?', 'Special ?',
     $'==========', '===========', '=======', '========', '========='
 1004 format((1x,a12,2x,a30,2x,a12,2x,a10,2x,a10))

      KRETCODE = 0
      do j=1,KDATA
         CL = trim(adjustl(CDATA_NAME(j)))            ! C-routine in "dynamic_symbols.c"
         CALL fget_symbol_info(trim(CL)//char(0), 
     $                         jj, is_char, is_special)
         if (jj >= 0 .and. jj < NAME_INDEX_LEN) then
            NAME_INDEX(jj) = j-1 ! Minus one because of C-indexing in ZDATA[]
         else
            KRETCODE = KRETCODE + 1
         endif
         CL_is_char = 'No'
         if (is_char == 1) CL_is_char = 'Yes'
         if (is_char == 2) CL_is_char = 'ERROR'
         CL_is_special = 'No'
         if (is_special == 1) CL_is_special = 'Yes'
         if (is_special == 2) CL_is_special = 'ERROR'
         write(KOUT,1001) j, trim(CL), jj, CL_is_char, CL_is_special
 1001    format(1x,i12,2x,a30,2x,i12,2x,a10,2x,a10)
      enddo

      write(KOUT,'(/,1x,a,/,(10x,a))')
     1'BLACKBOX_INIT: CONTENTS OF THE BLACKLIST FEEDBACK-vector',' ',
     2'vvv----- Locations in the FEEDBACK-vector',
     3'  0=LINE NUMBER where the blacklisting occurred'
      write(KOUT,'((10x,i3,"=",a," caused blacklisting"))') 
     $(j,trim(adjustl(CDATA_NAME(j))),j=1,KDATA)
      write(KOUT,*)

      KFEEDBACK_SIZE = min(KDATA+1,NAME_INDEX_LEN + 1)

      if (KRETCODE > 0) then
         write(KOUT,*)'BLACKBOX_INIT: ',KRETCODE,' errors were found'
      endif

      END SUBROUTINE blackbox_init


