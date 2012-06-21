      SUBROUTINE read_bufr(
     $     log_io,
     $     bufrlength, bufrnobs,
     $     BUFR_INPUT_ARRAY, BUFR_INPUT_PTR, BUFR_INPUT_LEN,
     $     global_nobs, k_obs)
      
      USE PARCONST , ONLY : MAXFILENAME_LEN
      USE YOMSTDIN , ONLY : NULOUT   ,NUM_INPUT_FILES,BUFR_DATALEN,
     &            BUFR_NOBS,BUFR_GLOBAL_LEN,BUFR_GLOBAL_NOBS,
     &            BUFR_INPUT, SYNC_READ
      USE YOMPARALLEL, ONLY : MYPROC   ,NPROC    ,LMERGE
      USE YOMPER   , ONLY : PER_PROC
      USE YOMSIZEOF, ONLY : SIZEOF_INT
      USE yomvirt  , only : vnproc

      implicit none

      integer, intent(in)  ::
     $     log_io,
     $     bufrnobs
      integer, intent(inout) :: bufrlength
      INTEGER, intent(out) :: BUFR_INPUT_ARRAY(:)
      INTEGER, intent(out) :: BUFR_INPUT_PTR(bufrnobs)
      INTEGER, intent(out) :: BUFR_INPUT_LEN(bufrnobs)
      INTEGER, intent(out), OPTIONAL :: global_nobs
      INTEGER, intent(out), OPTIONAL :: k_obs
! === END OF INTERFACE BLOCK ===

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

      character(len=MAXFILENAME_LEN) filename
      integer error_code, input, iretlock
      integer i, j, i_ptrbufr, i_ptrbufr_nobs, report_len
      logical io_error

      integer msg(2*vnproc), info(0)

#include "timerdefs.h"

      t1 = iusrcl()
      tbytes = 0

      if (myproc == 1) write(NULOUT,*)'=== READ_BUFR ==='

c-----------------------------------------------------------------------
c**   Read all BUFR-file(s) in-core

      write(log_io,*)'READ_BUFR: bufrlength, bufrnobs=',
     $     bufrlength, bufrnobs

      io_error  = .FALSE.
      BUFR_INPUT_LEN(:) = 0

      j = 0
      i_ptrbufr      = BUFR_DATALEN(j,1)
      i_ptrbufr_nobs = BUFR_NOBS(j,1)

      if (i_ptrbufr > 0 .and. i_ptrbufr_nobs > 0) then
         call util_prodlength(
     $        BUFR_INPUT_ARRAY(1), i_ptrbufr*sizeof_int,
     $        'BUFR',
     $        BUFR_INPUT_LEN, i_ptrbufr_nobs,
     $        error_code)

         write(log_io,*)'READ_BUFR: Incore BUFR-array'
         write(log_io,*)'i_ptrbufr_nobs=',i_ptrbufr_nobs

         if (error_code /= i_ptrbufr_nobs) then 
            write(log_io,*)'error_code    =',error_code
            write(log_io,'(1x,a)')
     $      'READ_BUFR: # of BUFR-msgs found disagree'
            call endrun
         endif

c
c**   A known problem: (To be fixed)
c
c     If BUFR-file was originally made on 32-bit or
c     4-byte per INTEGER-word machine, and then read in
c     on a system with 8-byte INTEGER-word, then the BUFR-array
c     is very likely misaligned i.e. not divisible by
c     8-bytes between subsequent BUFR-messages.
c     
c     However, the otherway round works.
c
c     Before this obvious bug is not fixed, an abort will be produced.
c
c**   Note on 3-May-1996: This is probably NOT a bug at all !!
c

         error_code = 0
         do i=1,i_ptrbufr_nobs
            if (mod(BUFR_INPUT_LEN(i),sizeof_int) == 0) then
               BUFR_INPUT_LEN(i) = BUFR_INPUT_LEN(i)/sizeof_int
            else
               error_code = error_code + 1
               write(log_io,*)'#i,bufr_len=',i,BUFR_INPUT_LEN(i)
            endif
         enddo

         if (error_code > 0) then
            write(log_io,'(1x,a,i3)')
     $           'READ_BUFR: Incore BUFR-array lengths may'//
     $           ' not all be divisible by the INTEGER-wordsize of ',
     $           sizeof_int
            write(log_io,*)'           Found problems in ',
     $           error_code,' cases'
            call endrun
         endif

      else
         i_ptrbufr = 0
         i_ptrbufr_nobs = 0
      endif

      do j=1,NUM_INPUT_FILES

         filename = BUFR_INPUT(j)
         CALL oldbufr_open(input, filename, 'rB', 
     $        info, size(info), error_code)
         
c--   Possibly file does not exist, which is ok
         if (error_code == -1) cycle ! j=1,NUM_INPUT_FILES

         if (SYNC_READ) call mpe_lock(0, iretlock)
         if (BUFR_NOBS(j,1) > 0) then
            CALL oldbufr_read(input,
     $           BUFR_INPUT_ARRAY(i_ptrbufr + 1), 
     $           bufrlength - i_ptrbufr,
     $           BUFR_INPUT_LEN(i_ptrbufr_nobs + 1),
     $           BUFR_NOBS(j,1),
     $           -1, error_code)
         else
            error_code = 0
         endif
         if (SYNC_READ) call mpe_unlock(0, iretlock)

         if (error_code /= BUFR_NOBS(j,1)) then
            write(log_io,*)
     $           '*** Error in READ_BUFR: Unable to read BUFRs from '//
     $           'file "'//trim(adjustl(filename))//'"; rc=',
     $           error_code
            io_error = .TRUE. 
            cycle               ! do j=1,NUM_INPUT_FILES
         endif

         BUFR_DATALEN(j,1) = 
     $        sum(BUFR_INPUT_LEN(i_ptrbufr_nobs + 1:
     $                           i_ptrbufr_nobs + error_code))
            
         i_ptrbufr = i_ptrbufr + BUFR_DATALEN(j,1)
         i_ptrbufr_nobs = i_ptrbufr_nobs + error_code

         CALL oldbufr_close(input, error_code)

         tbytes = tbytes + sizeof_int * BUFR_DATALEN(j,1)
      enddo

      if (io_error) CALL endrun

      t2 = iusrcl()
      if (tbytes > 0) then
         write(log_io,9100)'READ_BUFR', timediff(t1,t2),
     $                                  MBsecs(tbytes, t1, t2)
      else
         write(log_io,9000)'READ_BUFR', timediff(t1,t2)
      endif

      if (myproc == 1) then
         if (tbytes > 0) then
            write(NULOUT,9100)'=== READ_BUFR', timediff(t1,t2), 
     $                                         MBsecs(tbytes, t1, t2)
         else
            write(NULOUT,9000)'=== READ_BUFR', timediff(t1,t2)
         endif
      endif

c-----------------------------------------------------------------------
c**   Find out pointers to individual BUFR-reports

      i_ptrbufr = 0
      do j=1,bufrnobs
         BUFR_INPUT_PTR(j) = i_ptrbufr
         report_len = BUFR_INPUT_LEN(j)
         i_ptrbufr = i_ptrbufr + report_len
      enddo

c-----------------------------------------------------------------------
c**   Get global BUFR-array length and number of observations

      j = sum(BUFR_INPUT_LEN(1:bufrnobs))
      if (j < bufrlength) then
         write(log_io,'(1x,a,i12,a,i12,a)')
     $        'READ_BUFR: Actual BUFR input array length reduced '//
     $        'from ',bufrlength,' to ',j,' words'
         bufrlength = j
      else if (j > bufrlength) then
         write(log_io,*)'*** Error in READ_BUFR: BUFR-length array '//
     $        'is very likely corrupted'
         write(log_io,*)'     Expected total BUFR-length =',bufrlength
         write(log_io,*)'sum(BUFR_INPUT_LEN(1:bufrnobs)) =',j
         call endrun
      endif

c-----------------------------------------------------------------------
c**   Return, if a simple read mode was active

      if (.not.present(global_nobs)) return

      PER_PROC(:,:) = 0
      PER_PROC(1,myproc) = bufrlength
      PER_PROC(2,myproc) = bufrnobs
         
      msg = reshape(PER_PROC, shape(msg))
      call GLOBAL('MAX',log_io, msg, size(msg), -1)
      PER_PROC(:,:) = reshape(msg, shape(PER_PROC(:,:)))
         
      BUFR_GLOBAL_LEN  = sum(PER_PROC(1,:))
      BUFR_GLOBAL_NOBS = sum(PER_PROC(2,:))
         
      write(log_io,*)'READ_BUFR: Global BUFR-array length = ',
     $     BUFR_GLOBAL_LEN
      write(log_io,*)'           Number of observations = ',
     $     BUFR_GLOBAL_NOBS
      write(log_io,*)'READ_BUFR: Breakdown per proc.:'
      write(log_io,'((1x,a5,1x, a12,5x,a12))')
     $     'Proc#','BUFR-length','# of obs',
     $     '-----','-----------','--------'
      write(log_io,'(1x,i5,":",i12,5x,i12)') 
     $     (j, PER_PROC(:,j),j=1,vnproc)
      write(log_io,*)

c-----------------------------------------------------------------------
c**   Fill return values

      global_nobs = BUFR_GLOBAL_NOBS

      if (present(k_obs)) then
         k_obs = 0
         if (LMERGE) then
            do j=1,myproc-1
               k_obs = k_obs + PER_PROC(2,j)
            enddo
         endif
      endif

      END SUBROUTINE read_bufr


