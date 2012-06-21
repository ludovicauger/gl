      SUBROUTINE matchup_perform(
     $     log_io, ddrlength,
     $     cmalength, cmanobs,
     $     CCMA_ARRAY,
     $     Ecmalength,  Ecmanobs,
     $     ECMA_ARRAY,
     $     obs_Ecma, dim1_obs_Ecma,
     $     input, output)



      USE YOMSTDIN , ONLY : NULOUT   ,OUT_OF_CORE_ECMA,NUM_OUTPUT_FILES,
     &            MAXREPLEN
      USE YOMKEYS  , ONLY : JP_KEY_PTR,JP_KEY_SEQNO
      USE YOMPARALLEL, ONLY : MYPROC
      USE YOMCMHDR , ONLY : NCMRLN   ,NCMONM


      implicit none
      integer, intent(in) :: log_io, ddrlength
      integer, intent(in) :: cmalength, cmanobs
      real, intent(in)    :: CCMA_ARRAY(:)
      integer, intent(in) :: Ecmalength
      real, intent(inout) :: ECMA_ARRAY(:)
      integer, intent(in) ::          dim1_obs_Ecma, Ecmanobs
      integer, intent(in) :: obs_Ecma(dim1_obs_Ecma, Ecmanobs)
      integer, intent(in), OPTIONAL :: input, output
! === END OF INTERFACE BLOCK ===



      INTERFACE
#include "endrun.h"
#include "matchup_report.h"
      END INTERFACE

      INTERFACE KEYSEARCH
#include "int_keysearch.h"
      END INTERFACE

      integer j, jj, obs_seqno, location
      integer i_ptrCcma, report_len_CCMA
      integer i_ptrEcma, report_len_ECMA, i_ptrEcma_saved
      integer error_code
      logical single_report_mode

      if (myproc == 1) write(NULOUT,*)'=== MATCHUP_PERFORM ==='

c-----------------------------------------------------------------------

      single_report_mode = 
     $ (OUT_OF_CORE_ECMA .and. present(input) .and. present(output))

      if (single_report_mode) then
         write(log_io,*)'MATCHUP_PERFORM: Out-of-core ECMA-scheme'
      endif

      i_ptrCcma = 0
      do j=1,cmanobs
         jj = j
         obs_seqno = CCMA_ARRAY(i_ptrCcma + NCMONM)

         CALL keysearch(log_io, obs_seqno, jp_key_seqno,
     $        obs_Ecma, dim1_obs_Ecma, Ecmanobs,
     $        location)

         if (location <= 0) then
            write(log_io,*)
     $      '*** Error in MATCHUP_PERFORM: Pointer to ECMA-report '//
     $      'not found'
            goto 9999
         endif

         i_ptrEcma = obs_Ecma(jp_key_ptr, location)

         if (single_report_mode) then
            CALL cma_set_address(input, ddrlength + i_ptrEcma, 
     $           error_code)
            i_ptrEcma_saved = i_ptrEcma
            i_ptrEcma = 0
            CALL cma_read(input, ECMA_ARRAY(i_ptrEcma + 1),
     $           maxreplen, 1, error_code)
            report_len_ECMA = ECMA_ARRAY(i_ptrEcma + NCMRLN)
            if (error_code /= report_len_ECMA) then
               write(log_io,*)
     $              '*** Error in MATCHUP_PERFORM: '//
     $              'Invalid report retrieved from the ECMA-file'
               goto 9999
            endif
         else
            report_len_ECMA = ECMA_ARRAY(i_ptrEcma + NCMRLN)
         endif

         report_len_CCMA = CCMA_ARRAY(i_ptrCcma + NCMRLN)
         
         error_code = 0
         CALL matchup_report(
     $        log_io, 
     $        CCMA_ARRAY(i_ptrCcma + 1 : i_ptrCcma + report_len_CCMA),
     $        ECMA_ARRAY(i_ptrEcma + 1 : i_ptrEcma + report_len_ECMA),
     $        error_code)

         if (error_code > 0) then
            write(log_io,*)
     $           '*** Error in MATCHUP_PERFORM: Report problems'
            goto 9999
         endif

         if (single_report_mode .and. NUM_OUTPUT_FILES > 0) then
            i_ptrEcma = i_ptrEcma_saved
            CALL cma_set_address(output, ddrlength + i_ptrEcma,
     $           error_code)
            i_ptrEcma = 0
            CALL cma_write(output, ECMA_ARRAY(i_ptrEcma + 1),
     $           report_len_ECMA, -1, 0)
         endif

         i_ptrCcma = i_ptrCcma + report_len_CCMA
      enddo

      write(log_io,*)'MATCHUP_PERFORM: Match-up completed successfully'
      return

 9999 continue
      
      write(log_io,*)'>>> i_ptrCcma, report_len_CCMA=',
     $     i_ptrCcma, report_len_CCMA
      write(log_io,*)'>>> i_ptrEcma, report_len_ECMA=',
     $     i_ptrEcma, report_len_ECMA
      if (single_report_mode) then
         write(log_io,*)'>>> ddrlength, i_ptrEcma_saved=',
     $        ddrlength, i_ptrEcma_saved
      endif
      write(log_io,*)'>>> location=',location
      write(log_io,*)'Error while processing CCMA-report#',jj
      call endrun

      END SUBROUTINE matchup_perform
