      SUBROUTINE PREPROC_MPP_BUFDBACK


      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,CSCATIO  ,
     &            CSSMIIO  ,CGEOSIO  ,CA1BUIO  ,CA2BUIO  ,CCMAIO   ,
     &            CACMAO   ,CFBBOI   ,CTEMPBF
      USE YOMIOD   , ONLY : NOUT,
     &            lnewcmaio, lnewbufrio, lsyncwrite, lsyncread
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI  ,NANDAT   ,NANTIM   ,
     &            NTBMAR   ,NTFMAR   ,NO6HTSL  ,NOBF
      USE COMRUN   , ONLY : LCOLLECT ,LSPREAD, LVMATCHUP ,LECMAFINT
      USE COMBUFR  , ONLY : NMXGIBUL ,NMXBR
      USE PARCMA   , ONLY : JPXTSL
      USE YOMCMA   , ONLY : NMXGRCML ,NMXCRL
      USE YOMFDBAC , ONLY : LSINGFBF
      USE YOMMKCMA , ONLY : NOSORTSL

      implicit none

      INTERFACE
#include "wtfunc_obsort.h"
#include "lib_obsort.h"
#include "getinfo_obsort.h"
      END INTERFACE

      INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "intarr_setparam_obsort.h"
#include "bool_setparam_obsort.h"
      END INTERFACE

      integer info(8), i_collect_node, iret
      integer i_hour, i_min, i_sec
      integer i_start_time, i_start_date, i_time_delta
      integer i_yyyy,     i_mm,     i_day,     i_day_incr
      integer i_yyyy_new, i_mm_new, i_day_new
      integer i_max_loop, i_nfiles, jslot
      character*14 CL_BUFRfile, CL_ECMAfile, CL_CCMAfile
      character*14 BUFR_in(1), ECMA_in(1)
      character*14 BUFR_out,   ECMA_out
      
      integer i_self_defined_yyyymmdd(JPXTSL)
      integer i_self_defined_hhmmss(JPXTSL)

      WRITE(NOUT,'(''0*** PREPROC_MPP_BUFDBACK'')')

      CALL setparam_obsort(NOUT,'MATCHUP_DATA',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'FINTRAJ_ECMA',LECMAFINT,iret)
      CALL setparam_obsort(NOUT,'LBARRIER',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'MAX_MSGLEN',4 * 1024 * 1024, iret)
      CALL setparam_obsort(NOUT,'MAX_MSGLAG',0,iret)

      CALL setparam_obsort(NOUT,'INCREMENTAL_RUN', LINCREM, iret)
      CALL setparam_obsort(NOUT,'CANARI_RUN', LCANARI, iret)

      CALL setparam_obsort(NOUT,'USE_NEWCMAIO', lnewcmaio, iret)
      CALL setparam_obsort(NOUT,'USE_NEWBUFRIO',lnewbufrio, iret)
      CALL setparam_obsort(NOUT,'SYNC_WRITE',   lsyncwrite, iret)
      CALL setparam_obsort(NOUT,'SYNC_READ',    lsyncread, iret)

      if (LVMATCHUP) then

!--   Perform matchup of virtual CMAs to true CMAs
!     The resulting CMAs (one per PE) are one-2-one with 
!     the BUFR-files left over from the MAKECMA

!--   Assign filenames
         
        ECMA_in(1) =      CCMAIO ( 1)
        ECMA_out   = 'T'//CCMAIO ( 1) ! "T" stands for "TRUE" ECMA

        i_collect_node = -1

        CALL lib_obsort(
     &   'VMATCHUP',
     &   NOUT, i_collect_node,
     &   info, size(info),
     &   iret,
!--   Optional part:
     &   cmafile_in=ECMA_in,
     &   cmafile_out=ECMA_out)

      else if (LSPREAD) then

!--   Spread ECMA and BUFR before doing anything

!--   Check for weight function NAMELIST existence; 
!     usually 'NAMOBSORT_<x>' where <x> is 0 for BUFRSORT
!                                          1 for CMA+BUFRSORT
!                                          2 for CMASORT

        CALL wtfunc_obsort(NOUT,'NAMOBSORT_1',iret)

        if (iret /= 0) then
!--   Just inform; don't abort
          WRITE(NOUT,'(''0PREPROC_MPP_BUFRDBACK:'')')
          WRITE(NOUT,*) 'Weight function setup failed.'
          WRITE(NOUT,*) 'Continuing with defaults.'
        endif

        CALL setparam_obsort(NOUT,'SORT_DATA',.TRUE.,iret)
!--   Calculate start time & date to be supplied for OBSORT
        i_hour = NANTIM/10000 - abs(NTBMAR)/60
        i_min  = mod(NANTIM/100,100) - mod(abs(NTBMAR),60)
        i_sec  = mod(NANTIM,100)
         
        if (i_min < 0) then
          i_min = 60 - abs(i_min)
          i_hour = i_hour - 1
        endif
      
        i_yyyy = NANDAT/10000
        i_mm   = mod(NANDAT/100,100)
        i_day  = mod(NANDAT,100)
         
        if (i_hour < 0) then
          i_hour = 24 - abs(i_hour)
         
          i_day_incr = -1
          CALL updcal2(
     &     i_day,     i_mm,     i_yyyy,
     &     i_day_incr,
     &     i_day_new, i_mm_new, i_yyyy_new)
         
          i_day  = i_day_new
          i_mm   = i_mm_new
          i_yyyy = i_yyyy_new
        endif

        i_start_time = i_hour * 10000 + i_min * 100 + i_sec
        i_start_date = i_yyyy * 10000 + i_mm  * 100 + i_day
         
!--   Supply some parameters for OBSORT
        CALL setparam_obsort(NOUT,'TIME_INIT_YYYYMMDD',
     &   i_start_date,iret)
        CALL setparam_obsort(NOUT,'TIME_INIT_HHMMSS',
     &   i_start_time,iret)
        CALL setparam_obsort(NOUT,'NUM_TIME_SLOTS',
     &   NO6HTSL,iret)
        if (NO6HTSL > 1) then
          i_time_delta = (NTFMAR - NTBMAR)/(NO6HTSL-1)
        else
          i_time_delta = (NTFMAR - NTBMAR)
        endif
        CALL setparam_obsort(NOUT,'TIME_DELTA_4DVAR',
     &   i_time_delta,iret)
        CALL setparam_obsort(NOUT,'TIMERANGE_CHECK',
     &   .TRUE.,iret)

        if (i_time_delta < 0) then
!--   Provide your own values for timeslots' end dates and times
!     and pass them to OBSORT

!--   *** Warning: Not fully implemented yet, thus currently leads to an abort

          i_self_defined_yyyymmdd(:) = 0
          i_self_defined_hhmmss(:) = 0
          CALL setparam_obsort(NOUT,'TIME_SLOT_YYYYMMDD',
     &     i_self_defined_yyyymmdd, NOSORTSL,
     &     iret)
          CALL setparam_obsort(NOUT,'TIME_SLOT_HHMMSS',
     &     i_self_defined_hhmmss, NOSORTSL,
     &     iret)
          write(NOUT,*)
     &     '*** Error: Personal timeslots are not supported yet'
          CALL endrun
        endif

        CALL setparam_obsort(NOUT,'DUPLICATE_CHECK',.TRUE.,iret)
        CALL setparam_obsort(NOUT,'CLUSTER_CHECK',.FALSE.,iret)
        CALL setparam_obsort(NOUT,'CLUSTER_TOL',10000,iret)
        CALL setparam_obsort(NOUT,'TIMECLUSTER_CHECK',.FALSE.,iret)
        CALL setparam_obsort(NOUT,'WRITE_IFS',.FALSE.,iret)

        CALL setparam_obsort(NOUT,'BACKWARD_TIME', NTBMAR, iret)
        CALL setparam_obsort(NOUT,'FORWARD_TIME', NTFMAR, iret)
         
!--   Assign filenames
         
        BUFR_in(1) = CFBBOI ( 1)
        ECMA_in(1) = CCMAIO ( 1)

        BUFR_out   = 'S_'//BUFR_in(1)
        ECMA_out   = 'S_'//ECMA_in(1)

        i_collect_node = -1

        CALL lib_obsort(
     &   'CMA+BUFRSORT',
     &   NOUT, i_collect_node,
     &   info, size(info),
     &   iret,
!--   Optional part:
     &   bufrfile_in=BUFR_in,
     &   cmafile_in=ECMA_in,
     &   bufrfile_out=BUFR_out,
     &   cmafile_out=ECMA_out)

      endif


!--   Gathering information

      if (LVMATCHUP) then
        CL_BUFRfile = CFBBOI ( 1) ! BUFR: To be used by the BUFDBACK
        CL_ECMAfile = 'T'//CCMAIO ( 1) ! ECMA: To be used by the BUFDBACK after the MATCHUP
      else if (LSPREAD) then
        CL_BUFRfile = 'S_'//CFBBOI ( 1) ! BUFR: To be used by the BUFDBACK
        CL_ECMAfile = 'S_'//CCMAIO ( 1) ! ECMA: To be used by the BUFDBACK after the MATCHUP
      else
        CL_BUFRfile = CFBBOI ( 1) ! BUFR: To be used by the BUFDBACK
        CL_ECMAfile = CCMAIO ( 1) ! ECMA: To be used by the BUFDBACK after the MATCHUP
      endif
      CL_CCMAfile = CACMAO ( 1) ! CCMA: To be used internally by the MATCHUP

!--   Get information about ECMA- and BUFR-files
      CALL getinfo_obsort(
     &     NOUT,
     &     info, size(info),
     &     iret,
!--   Optional part:
     &     bufrfile=CL_BUFRfile,
     &     cmafile=CL_ECMAfile)

!--   Update file names to be used
      CFBBOI ( 1) = CL_BUFRfile
      CCMAIO ( 1) = CL_ECMAfile

!--   For post processing purposes (postproc_mpp_feedback.F)

      if (LCOLLECT) then
        if (LSINGFBF) then
          i_max_loop = 1
        else
          i_max_loop = NOBF
        endif

        do jslot=1,i_max_loop
!--   Input files: (BUFR-only)
          if (LSINGFBF) then
            CTEMPBF(jslot) = '_'//CTEMPBF(jslot)
            i_nfiles = 1
          else
            CCONVIO(jslot) = '_'//CCONVIO(jslot)
            CTOVSIO(jslot) = '_'//CTOVSIO(jslot)
            CATOVIO(jslot) = '_'//CATOVIO(jslot)
            CSCATIO(jslot) = '_'//CSCATIO(jslot)
            CSSMIIO(jslot) = '_'//CSSMIIO(jslot)
            CGEOSIO(jslot) = '_'//CGEOSIO(jslot)
            CA1BUIO(jslot) = '_'//CA1BUIO(jslot)
            CA2BUIO(jslot) = '_'//CA2BUIO(jslot)
            i_nfiles = 8
          endif
        enddo
      endif

      WRITE(NOUT,'(''0PREPROC_MPP_BUFDBACK: Resetting dimensions'')')

!--   Set in-memory BUFR-array length
      NMXGIBUL = info(2)

      WRITE(NOUT,'('' BUFR-ARRAY LENGTH (NMXGIBUL) : '',i12)')
     &     NMXGIBUL

!--   Set in-memory CMA-array length
      NMXGRCML = info(5)

      WRITE(NOUT,'('' ECMA-ARRAY LENGTH (NMXGRCML) : '',i12)')
     &     NMXGRCML

!--   Set number of observations in-memory
      NMXBR = info(4)

      WRITE(NOUT,'('' NO. OF ECMA-REPORTS  (NMXBR) : '',i12)')
     &     NMXBR

!--   Set max. report length
      NMXCRL = info(8)

      WRITE(NOUT,'('' MAX. CMA-REPORT LEN (NMXCRL) : '',i12)')
     &     NMXCRL
      
!--   Get information about CCMA-file (only to be used internally by the MATCHUP)
      CALL getinfo_obsort(
     &     NOUT,
     &     info, size(info),
     &     iret,
!--   Optional part:
     &     cmafile=CL_CCMAfile)

      WRITE(NOUT,'(''0PREPROC_MPP_BUFDBACK:'')')

      WRITE(NOUT,'('' CCMA-ARRAY LENGTH            : '',i12)')
     &     info(5)

      END SUBROUTINE PREPROC_MPP_BUFDBACK
