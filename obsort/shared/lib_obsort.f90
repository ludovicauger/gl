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


      USE PARCONST , only : MAXFILENAME_LEN
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE
      USE YOMPARALLEL, ONLY : MYPROC,NPROC,COLLECT_NODE,
     &                        NPROCA, NPROCB
      USE yomvirt, only : VNPROCA, VNPROCB, FORCED_VIRTUAL,
     &                    is_virtual, VNPROC, nrrpes
      USE strhandler, only : toupper, expand_string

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
#include "vmatchup.h"
#include "bufrsort.h"
#include "memory_usage.h"
#include "gen_timeslot_data.h"
      END INTERFACE

      integer j, k, log_io, iflag
      integer nEcma_files, nCcma_files, idx
      integer info(8)
      integer i_vnprocA, i_vnprocB, iret
      logical LL_vpehand, LL_FORCED_VIRTUAL
      character(len=len(CD_run_id)) CL_run_id
      character(len=MAXFILENAME_LEN), allocatable :: ccma_file(:)
      character(len=MAXFILENAME_LEN), allocatable :: ecma_file(:)

#include "timerdefs.h"
#include "physproc.h"

c-----------------------------------------------------------------------

      t1 = iusrcl()

      LL_vpehand = .FALSE.
      i_vnprocA = vnprocA
      i_vnprocB = vnprocB
      LL_FORCED_VIRTUAL = FORCED_VIRTUAL

      if (myproc == 1) 
     $     write(NULOUT,*)'=== LIB_OBSORT (start) : '//trim(CD_run_id)

      kerror_code = 0
      kinfo(:) = 0

      log_io = klog_io
      info(:) = 0

      write(log_io,'(//,10x,a,//)')
     $     '*** Entering LIB_OBSORT for "'//CD_run_id//'" ...'

      CALL memory_usage(log_io,'LIB_OBSORT(start)',0,0)

      CL_run_id = CD_run_id
      CALL toupper(CL_run_id)

      if ( CL_run_id == 'BUFRSORT' ) then 
         RUN_TYPE = 0
      else if ( CL_run_id == 'CMA+BUFRSORT' ) then
         RUN_TYPE = 1
c--   We ain't gonna perform CMA-driven BUFRSORT when 'aving virtual-PEs!
         if (is_virtual) RUN_TYPE = 2
      else if ( CL_run_id == 'CMASORT' ) then
         RUN_TYPE = 2
      else if ( CL_run_id == 'MATCHUP' ) then
         RUN_TYPE = 3
      else if ( CL_run_id == 'VMATCHUP' ) then
         RUN_TYPE = 4
      else
         write(log_io,*)'LIB_OBSORT: Unrecognized run id'
         kerror_code = -1
      endif

      if (kerror_code /= 0) goto 9999

c-----------------------------------------------------------------------


c-----------------------------------------------------------------------
c**   Branch off
c     Make sure that in the BUFRSORT and MATCHUP runs virtual PE
c     handling is always disabled

      call flush(log_io)

      if (RUN_TYPE == 0) then

         CALL swap_fwd()
         CALL init_common(log_io, 'VPROC_PHASE#2')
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

         CALL init_common(log_io, 'VPROC_PHASE#2')
         CALL init_common(log_io, 'CMA+BUFRSORT_RUN')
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

         CALL init_common(log_io, 'VPROC_PHASE#2')
         CALL init_common(log_io, 'CMASORT_RUN')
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

         CALL init_common(log_io, 'VPROC_PHASE#2')
         allocate(ccma_file(vnproc))

c**   CCMA-file(s)
         nCcma_files = 0
         if (is_virtual) then

c--   While we are still genuinely virtual, generate from '%s'
c     a stream of ccma_files in a round-robin fashion

            if (present(cmafile_in)) then
               if (size(cmafile_in) > 0) then
                  idx = index(cmafile_in(1),'.')
                  if (idx > 0) then
                     ccma_file(:) = 
     $                    trim(adjustl(cmafile_in(1)(1:idx)))//'%s'
                  else
                     ccma_file(:) =
     $                    trim(adjustl(cmafile_in(1)(1:idx)))//'.%s'
                  endif

                  CALL expand_string(
     $                 myproc, vnproc,
     $                 0, 0, 
     $                 ccma_file)

                  k = 0
                  do pe=1,vnproc
                     if (physproc(pe) == myproc) then
                        k = k + 1
                        ccma_file(k) = ccma_file(pe)
                     endif
                  enddo

                  nCcma_files = k ! Must be equal to "nrrpes"

                  if (nCcma_files /= nrrpes) then
                     write(log_io,*)
     $                    '*** Error in LIB_OBSORT: '//
     $                    'No. of CCMA-files is incorrect'
                     write(log_io,*)' Must be : "nrrpes" = ',nrrpes
                     write(log_io,*)' Is : "nCcma_files" = ',nCcma_files
                     call endrun
                  endif
               endif
            endif
         else ! *NOT* the virtual-PE case
            if (present(cmafile_in)) then
               nCcma_files = min(1,size(cmafile_in))
               ccma_file(1:nCcma_files) = cmafile_in(1)
            endif
         endif                  ! if (is_virtual) then

c**   ECMA-file(s)
         nEcma_files = 0

         if (present(cmafile_in)) then
            if (size(cmafile_in) > 0) then
c--   The first file is CCMA (can be '%s' --> more than one file)
c--   The rest (if any) are ECMAs
               nEcma_files = size(cmafile_in) - 1
            endif
         endif

         allocate(ecma_file(nEcma_files))

         if (nEcma_files >= 1) then
c--   Implies presence of the "cmafile_in" ...
            ecma_file(:) = cmafile_in(2:)
         endif

         CALL swap_fwd()
         CALL init_common(log_io, 'VPROC_PHASE#2')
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
     $        CCMAFILE_IN=ccma_file(1:nCcma_files),
     $        ECMAFILE_IN=ecma_file(1:nEcma_files),
     $        CCMA_DDR=ddr_in, CCMA=cma_in,
     $        ECMA_DDR=ddr_out, ECMA=cma_out,
     $        CMAFILE_OUT=cmafile_out)

         deallocate(ecma_file)
         deallocate(ccma_file)

      else if (RUN_TYPE == 4) then

         CALL init_common(log_io, 'VPROC_PHASE#2')
         CALL init_common(log_io, 'VMATCHUP_RUN')
         COLLECT_NODE = kcollect_node
         CALL check_namelist(log_io,kerror_code)
         if (kerror_code /= 0) goto 9999
         write(log_io,*)'LIB_OBSORT: Branching off to VMATCHUP ...'
         call flush(log_io)
         CALL vmatchup(log_io, info, kerror_code,
     $        CMAFILE_IN=cmafile_in,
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

c--   Switch the virtual PE handling back to normal (if applicable)
      CALL swap_bwd()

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
     $     '*** Leaving LIB_OBSORT for "'//CL_run_id//'" ...'

      t2 = iusrcl()

      CALL mpe_barrier(kerror_code)

      t2global = iusrcl()
      
      if (myproc == 1) then
         write(NULOUT,9200) 
     $                   '=== '//trim(CL_run_id), 
     $        timediff(t1,t2global), nproc
      endif

      write(log_io,9200) '>>> '//trim(CL_run_id), 
     $     timediff(t1,t2),       nproc
      write(log_io,9300) '    '//trim(CL_run_id),
     $     imbalance(t1,t2,t2global), myproc

      call flush(log_io)

      CONTAINS

      SUBROUTINE swap_fwd
      LL_vpehand = (
     $     FORCED_VIRTUAL .or.
     $     i_vnprocA /= nprocA .or. i_vnprocB /= nprocB)
      if (LL_vpehand) then
c--   Enforce the (vnprocA,vnprocB) for the time being to be (nprocA,nprocB)
c     and FORCED_VIRTUAL to .false.
         vnprocA = nprocA
         vnprocB = nprocB
         FORCED_VIRTUAL = .false.
         write(log_io,*)
     $        '*** Warning in LIB_OBSORT: '//
     $        'Temporarely changed : (VNPROCA,VNPROCB) =',
     $        VNPROCA, VNPROCB,' and FORCED_VIRTUAL=',
     $        FORCED_VIRTUAL
      endif
      END SUBROUTINE swap_fwd

      SUBROUTINE swap_bwd
      if (LL_vpehand) then
         vnprocA = i_vnprocA
         vnprocB = i_vnprocB
         FORCED_VIRTUAL = LL_FORCED_VIRTUAL
         write(log_io,*)
     $        '*** Warning in LIB_OBSORT: '//
     $        'Reset back : (VNPROCA,VNPROCB) =',
     $        VNPROCA, VNPROCB,' and FORCED_VIRTUAL=',
     $        FORCED_VIRTUAL
         CALL init_common(log_io, 'VPROC_PHASE#2')
      endif
      END SUBROUTINE swap_bwd

      END SUBROUTINE lib_obsort



