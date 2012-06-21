      SUBROUTINE POSTPROC_MPP_MAKECMA


      USE YOMCIOD  , ONLY : CA2BUIO  ,CCMAIO   ,CACMAO   ,CTEMPBF
      USE YOMIOD   , ONLY : NOUT,
     &            lnewcmaio, lnewbufrio, lsyncwrite, lsyncread
      USE YOMGLP   , ONLY : LINCREM  ,LCANARI  ,NANDAT   ,NANTIM   ,
     &            NTBMAR   ,NTFMAR
      USE COMRUN   , ONLY : LCOLLECT ,LCMASORT
      USE PARCMA   , ONLY : JPXTSL
      USE YOMMKCMA , ONLY : LIFDBACK ,NOSORTSL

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
#include "string_setparam_obsort.h"
      END INTERFACE

      integer info(8)
      integer i_collect_node, iret
      integer i_time_delta, i_start_time, i_start_date
      integer i_yyyy,     i_mm,     i_day,     i_day_incr
      integer i_yyyy_new, i_mm_new, i_day_new
      integer i_hour, i_min, i_sec
      character*14 CL_bufrfile_in(1),  CL_cmafile_in(1)
      character*14 CL_bufrfile_out,    CL_cmafile_out
      integer i_self_defined_yyyymmdd(JPXTSL)
      integer i_self_defined_hhmmss(JPXTSL)

      WRITE(NOUT,'(''0*** POSTPROC_MPP_MAKECMA'')')

      if (.not. LCMASORT) then
        WRITE(NOUT,*)'CMA-sort was requested to be skipped'
        return
      endif


!*          1.0       Re-shuffle CMA & BUFR-data to get better load balance
!                     in the IFS/Screening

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
     &   i_day,     i_mm,     i_yyyy,
     &   i_day_incr,
     &   i_day_new, i_mm_new, i_yyyy_new)
         
        i_day  = i_day_new
        i_mm   = i_mm_new
        i_yyyy = i_yyyy_new
      endif

      i_start_time = i_hour * 10000 + i_min * 100 + i_sec
      i_start_date = i_yyyy * 10000 + i_mm  * 100 + i_day
      
!--   Supply some parameters for OBSORT
      CALL setparam_obsort(NOUT,'TIME_INIT_YYYYMMDD',
     &     i_start_date,iret)
      CALL setparam_obsort(NOUT,'TIME_INIT_HHMMSS',
     &     i_start_time,iret)
      if (NOSORTSL > 1) then
        CALL setparam_obsort(NOUT,'NUM_TIME_SLOTS',
     &   NOSORTSL,iret)
        i_time_delta = (NTFMAR - NTBMAR)/(NOSORTSL-1)
      else
        CALL setparam_obsort(NOUT,'NUM_TIME_SLOTS',
     &   1,iret)
        i_time_delta = (NTFMAR - NTBMAR)
      endif
      CALL setparam_obsort(NOUT,'TIME_DELTA_4DVAR',
     &     i_time_delta,iret)
      CALL setparam_obsort(NOUT,'TIMERANGE_CHECK',
     &     .TRUE.,iret)

      if (i_time_delta < 0) then
!--   Provide your own values for timeslots' end dates and times
!     and pass them to OBSORT

!--   *** Warning: Not fully implemented yet, thus currently leads to an abort


        i_self_defined_yyyymmdd(:) = 0
        i_self_defined_hhmmss(:) = 0

        CALL setparam_obsort(NOUT,'TIME_SLOT_YYYYMMDD',
     &   i_self_defined_yyyymmdd, NOSORTSL,
     &   iret)
        CALL setparam_obsort(NOUT,'TIME_SLOT_HHMMSS',
     &   i_self_defined_hhmmss, NOSORTSL,
     &   iret)

        write(NOUT,*)
     &   '*** Error: Personal timeslots are not supported yet'
        CALL endrun
      endif

      CALL setparam_obsort(NOUT,'DUPLICATE_CHECK',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'CLUSTER_CHECK',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'CLUSTER_TOL',10000,iret)

      CALL setparam_obsort(NOUT,'TIMECLUSTER_CHECK',.FALSE.,iret)

      CALL setparam_obsort(NOUT,'BACKWARD_TIME', NTBMAR, iret)
      CALL setparam_obsort(NOUT,'FORWARD_TIME', NTFMAR, iret)

      CALL setparam_obsort(NOUT,'INCREMENTAL_RUN', LINCREM, iret)
      CALL setparam_obsort(NOUT,'CANARI_RUN', LCANARI, iret)

      CALL setparam_obsort(NOUT,'WRITE_IFS',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'IFS_FILE','obs_boxes',iret)

      CALL setparam_obsort(NOUT,'PRINT_NFIRST_OBS',3,iret)

      CALL setparam_obsort(NOUT,'WRITE_MAP',.FALSE.,iret)

      CALL setparam_obsort(NOUT,'USE_NEWCMAIO', lnewcmaio, iret)
      CALL setparam_obsort(NOUT,'USE_NEWBUFRIO',lnewbufrio, iret)
      CALL setparam_obsort(NOUT,'SYNC_WRITE',   lsyncwrite, iret)
      CALL setparam_obsort(NOUT,'SYNC_READ',    lsyncread, iret)

!--   Input files:
      CL_bufrfile_in(1) = CTEMPBF(1)
      CL_cmafile_in (1) = CCMAIO (1)
      
!--   Output files:

!--   Invent a name for the output BUFR-data per processor
!     Disregard any possible underscore at the beginning
!     (see PREPROC_MPP_MAKECMA() for more discussion)

      if (CTEMPBF(1)(1:1) == '_') then
        CL_bufrfile_out = CTEMPBF(1)(2:)
      else
        CL_bufrfile_out = CTEMPBF(1)
      endif

!--   Invent a name for the output CMA-data per processor
!     Disregard any possible underscore at the beginning
!     (see PREPROC_MPP_MAKECMA() for more discussion)
      if (CCMAIO(1)(1:1) == '_') then
        CL_cmafile_out = CCMAIO(1)(2:)
      else
        CL_cmafile_out = CCMAIO(1)
      endif

!--   Call the actual OBSORT library interface. 
!     It will re-shuffle the CMA+BUFR-data to get better load balance
!     in IFS/Screening.

!     Assume the following conditions:

!     (1) Both CMA- and BUFR-files are involved, and thus the name 'CMA+BUFRSORT'
!     (2) CMA- and BUFR-data for input are taken from the given files
!         *** Note: There IS one such a file pair per processor
!     (3) Re-shuffled CMA- and BUFR-data are placed into the file
!     (4) If LCOLLECT is set to .TRUE., then the processor#1 would get
!         all the CMA- and BUFR-data collected into one place,
!         otherwise a regular CMA+BUFRSORT is triggered.


!--   Everybody gets its own chunk of data after the re-shuffle ...
      i_collect_node = -1
!     ... or only the processor#1
      if (LCOLLECT) i_collect_node = 1

!--   Check for weight function NAMELIST existence; 
!     usually 'NAMOBSORT_<x>' where <x> is 0 for BUFRSORT
!                                          1 for CMA+BUFRSORT
!                                          2 for CMASORT
!--   Perform this only if LCOLLECT is .FALSE.

      if (.not. LCOLLECT) then
        if (LIFDBACK) then
          CALL wtfunc_obsort(NOUT,'NAMOBSORT_1',iret)
        else
          CALL wtfunc_obsort(NOUT,'NAMOBSORT_2',iret)
        endif

        if (iret /= 0) then
!--   Just inform; don't abort
          WRITE(NOUT,'(''0POSTPROC_MPP_MAKECMA:'')')
          WRITE(NOUT,*) 'Weight function setup failed.'
          WRITE(NOUT,*) 'Continuing with defaults.'
        endif
      endif

      if (LIFDBACK) then
        if (CL_bufrfile_in(1) == CL_bufrfile_out) then
          WRITE(NOUT,
     &     '(10x,''Input BUFR-file may get overwritten'')')
        endif

        if (CL_cmafile_in(1) == CL_cmafile_out) then
          WRITE(NOUT,
     &     '(10x,''Input CMA-file may get overwritten'')')
        endif

        CALL lib_obsort(
     &   'CMA+BUFRSORT',
     &   NOUT, i_collect_node,
     &   info, size(info),
     &   iret,
!--   Optional part:
     &   bufrfile_in=CL_bufrfile_in(1:1),
     &   cmafile_in=CL_cmafile_in(1:1),
     &   bufrfile_out=CL_bufrfile_out,
     &   cmafile_out=CL_cmafile_out)

!--   Update global file name strings for completeness
        CA2BUIO(1) = CL_bufrfile_out
        CACMAO(1)  = CL_cmafile_out

      else                      ! BUFR-input was not created at all !!

        if (CL_cmafile_in(1) == CL_cmafile_out) then
          WRITE(NOUT,
     &     '(10x,''Input CMA-file may get overwritten'')')
        endif

        CALL lib_obsort(
     &   'CMASORT',
     &   NOUT, i_collect_node,
     &   info, size(info),
     &   iret,
!--   Optional part:
     &   cmafile_in=CL_cmafile_in(1:1),
     &   cmafile_out=CL_cmafile_out)

!--   Update global file name strings for completeness
        CACMAO(1)  = CL_cmafile_out

      endif


      END SUBROUTINE POSTPROC_MPP_MAKECMA
