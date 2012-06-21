#ifdef SGI_PATCH
#define lib_obsort f_lib_obsort
#endif

      SUBROUTINE lib_obsort(
     I     CD_run_id,
     I     klog_io, kcollect_node,
     O     kinfo,
     I     kinfo_len,
     O     kerror_code,

     I     bufr_in,  bufrfile_in,
     O     bufr_out, bufrfile_out,

     I     ddr_in,  cma_in,  cmafile_in,
     O     ddr_out, cma_out, cmafile_out)


      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,COLLECT_NODE

      implicit none

      character*(*), intent(in) :: CD_run_id
      integer, intent(in)  :: klog_io, kcollect_node

      integer, intent(in)  :: kinfo_len
      integer, intent(out) :: kinfo(kinfo_len)
                                ! Contents of the information vector upon return:
                                ! (1) = Flag used upon supplying the output data
                                !       1 = BUFR-data is stored in an array (array returned)
                                !       2 = BUFR-data is written to a file (filename returned)
                                !       4 = CMA-data (DDR) is stored in an array (array returned)
                                !       8 = CMA-data is stored in an array (array returned)
                                !      16 = CMA-data is written to a file (filename returned)
                                !     IOR = (partial) sum of the previous values
                                ! (2) = total length of BUFR-data (in integer words)
                                ! (3) = # of BUFR messages
                                ! (4) = # of observations/reports in CMA
                                ! (5) = CMA-length (in 64-bit real words)
                                ! (6) = # of DDR's
                                ! (7) = total length of the DDR-blocks
                                ! (8) = max. CMA-report length found

      integer, intent(out) :: kerror_code
      
      integer,       intent(inout), optional :: bufr_in(:)
      character*(*), intent(in), optional    :: bufrfile_in(:)

      integer,       intent(out), optional   :: bufr_out(:)
      character*(*), intent(inout), optional :: bufrfile_out

      real,          intent(in), optional    :: ddr_in(:)
      real,          intent(inout), optional :: cma_in(:)
      character*(*), intent(in), optional    :: cmafile_in(:)

      real,          intent(out), optional   :: ddr_out(:), cma_out(:)
      character*(*), intent(inout), optional :: cmafile_out
! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "init_common.h"
#include "check_namelist.h"
#include "mapsort.h"
#include "matchup.h"
#include "bufrsort.h"
#include "dump_namelist.h"
#include "memory_usage.h"
#include "gen_timeslot_data.h"
      END INTERFACE

      integer j, log_io, iflag
      integer info(8)

#include "timerdefs.h"

c-----------------------------------------------------------------------

      t1 = iusrcl()

      if (myproc == 1) 
     $     write(NULOUT,*)'=== LIB_OBSORT (start) : '//trim(CD_run_id)

      kerror_code = 0
      kinfo(:) = 0

      log_io = klog_io
      info(:) = 0

      write(log_io,'(//,10x,a,//)')
     $     '*** Entering LIB_OBSORT for "'//CD_run_id//'" ...'

      CALL memory_usage(log_io,'LIB_OBSORT(start)',0,0)

      if ( CD_run_id == 'BUFRSORT' .or. 
     $     CD_run_id == 'bufrsort') then
         RUN_TYPE = 0
      else if ( CD_run_id == 'CMA+BUFRSORT' .or.
     $          CD_run_id == 'cma+bufrsort' ) then
         RUN_TYPE = 1
      else if ( CD_run_id == 'CMASORT' .or.
     $          CD_run_id == 'cmasort' ) then
         RUN_TYPE = 2
      else if ( CD_run_id == 'MATCHUP' .or.
     $          CD_run_id == 'matchup' ) then
         RUN_TYPE = 3
      else
         write(log_io,*)'LIB_OBSORT: Unrecognized run id'
         kerror_code = -1
      endif

      if (kerror_code /= 0) goto 9999

c-----------------------------------------------------------------------
c**   Branch off

      if (RUN_TYPE == 0) then

         CALL init_common(log_io, 'BUFRSORT_RUN')
         COLLECT_NODE = kcollect_node
         CALL check_namelist(log_io,kerror_code)
         if (kerror_code /= 0) goto 9999
         write(log_io,*)'LIB_OBSORT: Branching off to BUFRSORT ...'
         call flush(log_io)
         CALL bufrsort(log_io, info, kerror_code,
     $        BUFR_IN=bufr_in,   BUFRFILE_IN=bufrfile_in,
     $        BUFR_OUT=bufr_out, BUFRFILE_OUT=bufrfile_out)

      else if (RUN_TYPE == 1) then

         CALL init_common(log_io, 'SORT_RUN')
         CALL gen_timeslot_data(log_io)
         COLLECT_NODE = kcollect_node
         CALL check_namelist(log_io,kerror_code)
         if (kerror_code /= 0) goto 9999
         write(log_io,*)'LIB_OBSORT: Branching off to MAPSORT#1 ...'
         call flush(log_io)
         CALL mapsort(log_io, info, kerror_code,
     $        BUFR_IN=bufr_in,   BUFRFILE_IN=bufrfile_in,
     $        BUFR_OUT=bufr_out, BUFRFILE_OUT=bufrfile_out,
     $        DDR_IN=ddr_in,   CMA_IN=cma_in,   CMAFILE_IN=cmafile_in,
     $        DDR_OUT=ddr_out, CMA_OUT=cma_out, CMAFILE_OUT=cmafile_out)

      else if (RUN_TYPE == 2) then

         CALL init_common(log_io, 'SORT_RUN')
         CALL gen_timeslot_data(log_io)
         COLLECT_NODE = kcollect_node
         CALL check_namelist(log_io,kerror_code)
         if (kerror_code /= 0) goto 9999
         write(log_io,*)'LIB_OBSORT: Branching off to MAPSORT#2 ...'
         call flush(log_io)
         CALL mapsort(log_io, info, kerror_code,
     $        DDR_IN=ddr_in,   CMA_IN=cma_in,   CMAFILE_IN=cmafile_in, 
     $        DDR_OUT=ddr_out, CMA_OUT=cma_out, CMAFILE_OUT=cmafile_out)

      else if (RUN_TYPE == 3) then

         CALL init_common(log_io, 'MATCHUP_RUN')
c**   There is NO need for timeslot defaults since they 
c     will be anyway picked from CMAs
c--      CALL gen_timeslot_data(log_io)
         COLLECT_NODE = kcollect_node
         CALL check_namelist(log_io,kerror_code)
         if (kerror_code /= 0) goto 9999
         write(log_io,*)'LIB_OBSORT: Branching off to MATCHUP ...'
         call flush(log_io)
         CALL matchup(log_io, info, kerror_code,
     $        CMAFILE_IN=cmafile_in,
     $        CCMA_DDR=ddr_in, CCMA=cma_in,
     $        ECMA_DDR=ddr_out, ECMA=cma_out,
     $        CMAFILE_OUT=cmafile_out)

      else
         write(log_io,*)'LIB_OBSORT: Invalid RUN_TYPE=',RUN_TYPE
         kerror_code = -1
         goto 9999
      endif

      call init_common(log_io, 'DEALLOCATE')

      if (kerror_code /= 0) goto 9999

c-----------------------------------------------------------------------

 9999 continue

      iflag = info(1)

      write(log_io,*) 'LIB_OBSORT: Return code=',kerror_code
      write(log_io,'(1x,a,1x,b10.5," = ",i12)') 
     $                '            Info-flag:',iflag, info(1)
      write(log_io,*) 
     $                '            Bits positions from right-to-left :'
      write(log_io,*) 
     $     '              1 = Output BUFR-data stored into the array'
      write(log_io,*)
     $     '              2 = Output BUFR-data written to the file'
      write(log_io,*)
     $     '              3 = Output CMA''s DDR stored into the array'
      write(log_io,*)
     $     '              4 = Output CMA-data stored into the array'
      write(log_io,*)
     $     '              5 = Output CMA-data written to the file'
      write(log_io,*)'Length of BUFR-data (in integer words) : ',info(2)
      write(log_io,*)'Number of BUFR-messages                : ',info(3)
      write(log_io,*)'Number of observations in the CMA-file : ',info(4)
      write(log_io,*)'Length of CMA-data (in real words)     : ',info(5)
      write(log_io,*)'Number of DDRs found                   : ',info(6)
      write(log_io,*)'Length of DDRs (total)                 : ',info(7)
      write(log_io,*)'The longest CMA-report length          : ',info(8)

      if (IAND(iflag,2) == 2 .and. present(bufrfile_out)) then
         write(log_io,*) 'LIB_OBSORT: Output BUFR-file="'//
     $        trim(adjustl(bufrfile_out))//'"'
      endif

      if (IAND(iflag,16) == 16 .and. present(cmafile_out)) then
         write(log_io,*) 'LIB_OBSORT: Output  CMA-file="'//
     $     trim(adjustl(cmafile_out))//'"'
      endif

      if (kerror_code /= 0) then
         write(log_io,*)'LIB_OBSORT: Error code = ',kerror_code
      endif

      do j=1,min(size(info),size(kinfo),kinfo_len)
         kinfo(j) = info(j)
      enddo

      CALL memory_usage(log_io,'LIB_OBSORT(end)',0,0)

      write(log_io,'(//,10x,a,//)')
     $     '*** Leaving LIB_OBSORT for "'//CD_run_id//'" ...'

      t2 = iusrcl()

      CALL mpe_barrier(kerror_code)

      t2global = iusrcl()
      
      if (myproc == 1) then
         write(NULOUT,9200) 
     $                   '=== '//trim(CD_run_id), 
     $        timediff(t1,t2global), nproc
      endif

      write(log_io,9200) '>>> '//trim(CD_run_id), 
     $     timediff(t1,t2),       nproc
      write(log_io,9300) '    '//trim(CD_run_id),
     $     imbalance(t1,t2,t2global), myproc

      call flush(log_io)

      END SUBROUTINE lib_obsort



