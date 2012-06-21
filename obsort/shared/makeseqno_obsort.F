      SUBROUTINE makeseqno_obsort(
     $     klog_io,
     $     kseqno_offset,
     $     bufrfile_in,
     $     bufr_in)


      USE PARCONST , ONLY : MAXFILES
      USE YOMSTDIN , ONLY : NULOUT   ,RUN_TYPE ,NUM_INPUT_FILES,
     &            BUFR_DATALEN,BUFR_NOBS,BUFR_TOTAL_LEN,BUFR_TOTAL_NOBS,
     &            BUFR_INPUT
      USE YOMSEQNO , ONLY : NUM_CMP_SEQNO_LIST,CMP_SEQNO_LIST
      USE YOMPARALLEL, ONLY : MYPROC

      implicit none

      integer, intent(in)       :: klog_io
      integer, intent(inout)    :: kseqno_offset
      character*(*), intent(in), OPTIONAL :: bufrfile_in(:)
      integer, intent(in),       OPTIONAL :: bufr_in(:)

! === END OF INTERFACE BLOCK ===


      INTERFACE
#include "precheck.h"
#include "fill_seqnolist.h"
#include "endrun.h"
#include "freemem_obsort.h"
      END INTERFACE

      integer log_io
      integer jj, obs_seqno_offset, nmsgs
      integer old_RUN_TYPE
      integer bufrlength, bufrnobs

      if (myproc == 1) write(NULOUT,*) '=== MAKESEQNO_OBSORT ==='

c--   Initialize

      log_io = klog_io
      obs_seqno_offset = kseqno_offset
      old_RUN_TYPE = RUN_TYPE

c--   Fetch information from the BUFR-file

      RUN_TYPE = 0
      
      if (present(bufrfile_in)) then
         NUM_INPUT_FILES = size(bufrfile_in)
         if (NUM_INPUT_FILES > MAXFILES) then
            write(log_io,*)
     $           'MAKESEQNO_OBSORT: Number of input files exceeds '//
     $           'precompiled maximum = ',
     $           MAXFILES
            call endrun
         endif       
         BUFR_INPUT(:)  = bufrfile_in(:)
      else
         NUM_INPUT_FILES = 0
      endif

      CALL precheck(log_io,BUFR_IN=bufr_in)

      BUFR_TOTAL_LEN(1)  = sum(BUFR_DATALEN(0:NUM_INPUT_FILES,1))
      BUFR_TOTAL_NOBS(1) = sum(BUFR_NOBS(0:NUM_INPUT_FILES,1))
      if (NUM_INPUT_FILES > 0) 
     $     BUFR_TOTAL_LEN(1)  = BUFR_TOTAL_LEN(1) + BUFR_TOTAL_NOBS(1)

      bufrlength = BUFR_TOTAL_LEN(1)
      bufrnobs   = BUFR_TOTAL_NOBS(1)

c--   Check if extension of the CMP_SEQNO_LIST is needed
c
c     CMP_SEQNO_LIST(:,1) = unique sequence number for a BUFR_message (not for an obs.)
c     CMP_SEQNO_LIST(:,2) = BUFR obs. type
c     CMP_SEQNO_LIST(:,3) = BUFR obs. sub-type
c     CMP_SEQNO_LIST(:,4) = no. of obs. in a BUFR-message
c

      if (ALLOCATED(CMP_SEQNO_LIST)) then     
         if (size(CMP_SEQNO_LIST,dim=1) /= NUM_CMP_SEQNO_LIST) then
            write(log_io,*)
     $           'MAKESEQNO_OBSORT: Old CMP_SEQNO_LIST allocated, '//
     $           'but the length does not match with the value of '//
     $           'NUM_CMP_SEQNO_LIST = ',NUM_CMP_SEQNO_LIST
            write(log_io,*)
     $           '                  size(CMP_SEQNO_LIST) = ',
     $           size(CMP_SEQNO_LIST,dim=1)
            write(log_io,*)
     $           '                   NUM_CMP_SEQNO_LIST  = ',
     $           NUM_CMP_SEQNO_LIST
            write(log_io,*)
     $           '                  Making a fresh start for it.'

            CALL freemem_obsort(log_io, 'CMP_SEQNO_LIST')
         endif
      endif

      if (ALLOCATED(CMP_SEQNO_LIST)) then
         jj = size(CMP_SEQNO_LIST,dim=1)
      else
         jj = 0
      endif

c--   Call a worker routine to handle the filling of the seqno-list

      CALL fill_seqnolist(log_io, 
     $     jj + bufrnobs, bufrnobs, bufrlength,
     $     obs_seqno_offset,
     $     BUFR_IN=bufr_in)

c--   Update variables

      kseqno_offset = obs_seqno_offset
      RUN_TYPE = old_RUN_TYPE

      END SUBROUTINE makeseqno_obsort


