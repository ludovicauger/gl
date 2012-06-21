      SUBROUTINE PREPROC_MPP_MAKECMA

      USE PARIOD   , ONLY : JPMXBF6H
      USE YOMCIOD  , ONLY : CCONVIO  ,CTOVSIO  ,CATOVIO  ,CSCATIO  ,
     &            CSSMIIO  ,CGEOSIO  ,CA1BUIO  ,CSIMUIO  ,CCMAIO   ,
     &            CTEMPBF
      USE YOMIOD   , ONLY : NOUT,
     &            lnewcmaio, lnewbufrio, lsyncwrite, lsyncread
      USE YOMGLP   , ONLY : NO6HTSL
      USE COMRUN   , ONLY : LADJMER  ,LCMASORT
      USE PARBUFR  , ONLY : JPXBFPTS
      USE COMBUFR  , ONLY : NMXGIBUL ,NMXBR    ,LCONVF   ,LTOVSF   ,
     &            LATOVF   ,LSCATF   ,LSSMIF   ,LGEOSF   ,LAUXBF
      USE YOMSIM   , ONLY : LSIMULF

      implicit none

      INTERFACE
#include "wtfunc_obsort.h"
#include "lib_obsort.h"
#include "getinfo_obsort.h"
#include "makeseqno_obsort.h"
#include "freemem_obsort.h"
      END INTERFACE

      INTERFACE SETPARAM_OBSORT
#include "int_setparam_obsort.h"
#include "bool_setparam_obsort.h"
      END INTERFACE

      INTERFACE GLOBAL
#include "int_global.h"
      END INTERFACE

!     character*14 CL_bufrfile_in(JPMXBF6H * NO6HTSL)
      character*14 CL_bufrfile_in((JPXBFPTS+1) * NO6HTSL)
      character*14 CL_bufrfile_out
      logical LL_file_exist
      integer i_nfiles, i_collect_node, iret
      integer info(8), j, increment, jslot
      integer ICONV_OFFSET, ITOVS_OFFSET, ISCAT_OFFSET
      integer ISSMI_OFFSET, IA1BU_OFFSET, ISIMU_OFFSET
      integer IATOV_OFFSET, IGEOS_OFFSET
      integer i_max_bufr_array_len, i_max_cma_reports
!     integer i_seqno_offset(JPMXBF6H)
!     integer i_seqno_offset(JPMXBF6H+1)
!     integer i_cross_check(JPMXBF6H+1)
      integer i_seqno_offset(JPXBFPTS+1)
      integer i_cross_check(JPXBFPTS+1)
!     logical LL_file_failure, LL_which_fails(JPMXBF6H+1)
      logical LL_file_failure, LL_which_fails(JPXBFPTS+1)

      WRITE(NOUT,'(''0*** PREPROC_MPP_MAKECMA'')')

!--   Check for weight function NAMELIST existence; 
!     usually 'NAMOBSORT_<x>' where <x> is 0 for BUFRSORT
!                                          1 for CMA+BUFRSORT
!                                          2 for CMASORT

      CALL wtfunc_obsort(NOUT,'NAMOBSORT_0',iret)

      if (iret /= 0) then
!--   Just inform; don't abort
        WRITE(NOUT,'(''0PREPROC_MPP_MAKECMA:'')')
        WRITE(NOUT,*) 'Weight function setup failed.'
        WRITE(NOUT,*) 'Continuing with defaults.'
      endif

      i_max_bufr_array_len = 0

      CALL setparam_obsort(NOUT,'SORT_DATA',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'LBARRIER',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'DUPLICATE_CHECK',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'CLUSTER_CHECK',.FALSE.,iret)
      CALL setparam_obsort(NOUT,'WRITE_IFS',.FALSE.,iret)
      CALL setparam_obsort(NOUT,'L_CMP_SEQNO_LIST',.TRUE.,iret)
      CALL setparam_obsort(NOUT,'MAX_MSGLEN',4 * 1024 * 1024, iret)
      CALL setparam_obsort(NOUT,'MAX_MSGLAG',0,iret)
      CALL setparam_obsort(NOUT,'PRINT_NFIRST_OBS',3,iret)

      CALL setparam_obsort(NOUT,'USE_NEWCMAIO', lnewcmaio, iret)
      CALL setparam_obsort(NOUT,'USE_NEWBUFRIO',lnewbufrio, iret)
      CALL setparam_obsort(NOUT,'SYNC_WRITE',   lsyncwrite, iret)
      CALL setparam_obsort(NOUT,'SYNC_READ',    lsyncread, iret)

      CALL setparam_obsort(NOUT,'WRITE_ZERO_BUFR',.TRUE., iret)

      i_seqno_offset(:) = 0
      increment = 1 000 000     ! Keep this less than 21 million / JPMXBF6H
      i_seqno_offset(1) = 0
!     do j=2,JPMXBF6H
!     do j=2,JPMXBF6H+1
      do j=2,JPXBFPTS+1
        i_seqno_offset(j) = i_seqno_offset(j-1) + increment
      enddo


!*          1.1         INPUT FILES


      i_nfiles = 0

      do JSLOT = 1 , NO6HTSL

        WRITE(NOUT,'(10x,''TIMESLOT #'',i2)') JSLOT

        ICONV_OFFSET = i_seqno_offset(1)
        ITOVS_OFFSET = i_seqno_offset(2)
        IATOV_OFFSET = i_seqno_offset(3)
        ISCAT_OFFSET = i_seqno_offset(4)
        ISSMI_OFFSET = i_seqno_offset(5)
        IGEOS_OFFSET = i_seqno_offset(6)
        IA1BU_OFFSET = i_seqno_offset(7)
        ISIMU_OFFSET = i_seqno_offset(8)
        WRITE(NOUT,'(10x,''CMA SEQ. NO. OFFSET TABLES:'')')
!     do j=1,JPMXBF6H
!     do j=1,JPMXBF6H+1
        do j=1,JPXBFPTS+1
          WRITE(NOUT,'(10x,i5,'' : '',i12)') j, i_seqno_offset(j)
        enddo

        WRITE(NOUT,'(10x,a,L5)') 
     &   'Including CONV-obs ?  LCONVF  = ',LCONVF(JSLOT)
        WRITE(NOUT,'(10x,a,L5)') 
     &   'Including TOVS-obs ?  LTOVSF  = ',LTOVSF(JSLOT)
        WRITE(NOUT,'(10x,a,L5)') 
     &   'Including LEVEL-1C obs ? LATOVF  = ',LATOVF(JSLOT)
        WRITE(NOUT,'(10x,a,L5)') 
     &   'Including SCAT-obs ?  LSCATF  = ',LSCATF(JSLOT)
        WRITE(NOUT,'(10x,a,L5)') 
     &   'Including SSMI/TRMM-obs ?  LSSMIF  = ',LSSMIF(JSLOT)
        WRITE(NOUT,'(10x,a,L5)') 
     &   'Including GEOS-obs ?  LGEOSF  = ',LGEOSF(JSLOT)
        WRITE(NOUT,'(10x,a,L5)') 
     &   'Including AUXB-obs ?  LAUXBF  = ',LAUXBF(JSLOT)

        i_cross_check(:) = 0


!*          1.1.1       CONVENTIONAL OBS.

        IF(LCONVF(JSLOT)) then
          inquire(file=CCONVIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
            i_cross_check(1) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CCONVIO(JSLOT)
            CALL makeseqno_obsort(NOUT,ICONV_OFFSET,
     &           bufrfile_in=CCONVIO(JSLOT:JSLOT))
          else
            WRITE(NOUT,'(10x,''File '',a,
     &           '' was not found on this processor'')') 
     &           trim(CCONVIO(JSLOT))
          endif
        endif

!*          1.1.2       TOVS OBS.

        IF(LTOVSF(JSLOT)) then
          inquire(file=CTOVSIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
            i_cross_check(2) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CTOVSIO(JSLOT)
            CALL makeseqno_obsort(NOUT,ITOVS_OFFSET,
     &           bufrfile_in=CTOVSIO(JSLOT:JSLOT))
          else
            WRITE(NOUT,'(10x,''File '',a,
     &           '' was not found on this processor'')') 
     &           trim(CTOVSIO(JSLOT))
          endif
        endif

!*          1.1.3       LEVEL-1C OBS.

        IF(LATOVF(JSLOT)) then
          inquire(file=CATOVIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
            i_cross_check(3) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CATOVIO(JSLOT)
            CALL makeseqno_obsort(NOUT,IATOV_OFFSET,
     &           bufrfile_in=CATOVIO(JSLOT:JSLOT))
          else
            WRITE(NOUT,'(10x,''File '',a,
     &           '' was not found on this processor'')') 
     &           trim(CATOVIO(JSLOT))
          endif
        endif

!*          1.1.4       SCAT. OBS.

        IF(LSCATF(JSLOT)) then
          inquire(file=CSCATIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
            i_cross_check(4) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CSCATIO(JSLOT)
            CALL makeseqno_obsort(NOUT,ISCAT_OFFSET,
     &           bufrfile_in=CSCATIO(JSLOT:JSLOT))
          else
            WRITE(NOUT,'(10x,''File '',a,
     &           '' was not found on this processor'')') 
     &           trim(CSCATIO(JSLOT))
          endif
        endif

!*          1.1.5       SSMI/TRMM OBS.

        IF(LSSMIF(JSLOT)) then
          inquire(file=CSSMIIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
            i_cross_check(5) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CSSMIIO(JSLOT)
            CALL makeseqno_obsort(NOUT,ISSMI_OFFSET,
     &           bufrfile_in=CSSMIIO(JSLOT:JSLOT))
          else
            WRITE(NOUT,'(10x,''File '',a,
     &           '' was not found on this processor'')') 
     &           trim(CSSMIIO(JSLOT))
          endif
        endif

!*          1.1.6       GEOS OBS.

        IF(LGEOSF(JSLOT)) then
          inquire(file=CGEOSIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
            i_cross_check(6) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CGEOSIO(JSLOT)
            CALL makeseqno_obsort(NOUT,IGEOS_OFFSET,
     &           bufrfile_in=CGEOSIO(JSLOT:JSLOT))
          endif
        endif


!*          1.1.7       AUX. OBS.

        IF(LAUXBF(JSLOT)) then
          inquire(file=CA1BUIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
            i_cross_check(7) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CA1BUIO(JSLOT)
            CALL makeseqno_obsort(NOUT,IA1BU_OFFSET,
     &           bufrfile_in=CA1BUIO(JSLOT:JSLOT))
          else
            WRITE(NOUT,'(10x,''File '',a,
     &           '' was not found on this processor'')') 
     &           trim(CA1BUIO(JSLOT))
          endif
        endif

#ifdef INCLUDE_NOT_WORKING_CODE
!234567890c234567890c234567890c234567890c234567890c234567890c234567890--
!-----------------------------------------------------------------------
!     We skip SIM. OBS. processing for the moment
!-----------------------------------------------------------------------
!234567890c234567890c234567890c234567890c234567890c234567890c234567890--

        goto 120


!*          1.1.8       SIMULATED OBS.

        IF(LSIMULF(JSLOT)) THEN
          inquire(file=CSIMUIO(JSLOT),exist=LL_file_exist)
          if (LL_file_exist) then
!-          i_cross_check(?) = 1
            i_nfiles = i_nfiles + 1
            CL_bufrfile_in(i_nfiles) = CSIMUIO(JSLOT)
            CALL makeseqno_obsort(NOUT,ISIMU_OFFSET,
     &           bufrfile_in=CSIMUIO(JSLOT:JSLOT))
          endif
        endif

 120    continue
#endif

!--   Cross check that one and only one file in a particular PE
!     exist, if corresponding LCONVF, LTOVSF, LSCATF etc. was
!     set to .TRUE.


        CALL global('SUM',NOUT,
     &   i_cross_check,size(i_cross_check),
     &   -1)

        LL_file_failure = .FALSE.
        LL_which_fails(:) = .FALSE.
        if (LCONVF(JSLOT) .and. i_cross_check(1) /= 1) then
          LL_file_failure = .TRUE.
          LL_which_fails(1) = .TRUE.
        endif
        if (LTOVSF(JSLOT) .and. i_cross_check(2) /= 1) then
          LL_file_failure = .TRUE.
          LL_which_fails(2) = .TRUE.
        endif
        if (LATOVF(JSLOT) .and. i_cross_check(3) /= 1) then
          LL_file_failure = .TRUE.
          LL_which_fails(3) = .TRUE.
        endif
        if (LSCATF(JSLOT) .and. i_cross_check(4) /= 1) then
          LL_file_failure = .TRUE.
          LL_which_fails(4) = .TRUE.
        endif
        if (LSSMIF(JSLOT) .and. i_cross_check(5) /= 1) then
          LL_file_failure = .TRUE.
          LL_which_fails(5) = .TRUE.
        endif
        if (LGEOSF(JSLOT) .and. i_cross_check(6) /= 1) then
          LL_file_failure = .TRUE.
          LL_which_fails(6) = .TRUE.
        endif
        if (LAUXBF(JSLOT) .and. i_cross_check(7) /= 1) then
          LL_file_failure = .TRUE.
          LL_which_fails(7) = .TRUE.
        endif

        if (LL_file_failure) then
          WRITE(NOUT,*)
     &     '*** ERROR: BUFR-file count cross-checking failed.'
          WRITE(NOUT,*)
     &     '           There are either no BUFR-file of a'
          WRITE(NOUT,*)
     &     '           particular type found; although requested OR'
          WRITE(NOUT,*)
     &     '           the same type BUFR-file was found on a'
          WRITE(NOUT,*)   
     &     '           multiple processors. The latter may cause the'
          WRITE(NOUT,*)
     &     '           unique sequence number generation to fail.'
          WRITE(NOUT,*)
     &     '           Failed BUFR-file type(s):'
          if (LL_which_fails(1)) then
            WRITE(NOUT,*)
     &           'CONV-obs : # of files found  = ',i_cross_check(1)
          endif
          if (LL_which_fails(2)) then
            WRITE(NOUT,*)
     &           'TOVS-obs : # of files found  = ',i_cross_check(2)
          endif
          if (LL_which_fails(3)) then
            WRITE(NOUT,*)
     &           'LEVEL-1C obs : # of files found = ',i_cross_check(3)
          endif
          if (LL_which_fails(4)) then
            WRITE(NOUT,*)
     &           'SCAT-obs : # of files found  = ',i_cross_check(4)
          endif
          if (LL_which_fails(5)) then
            WRITE(NOUT,*)
     &           'SSMI/TRMM-obs : # of files found  = ',i_cross_check(5)
          endif
          if (LL_which_fails(6)) then
            WRITE(NOUT,*)
     &           'GEOS-obs : # of files found  = ',i_cross_check(6)
          endif
          if (LL_which_fails(7)) then
            WRITE(NOUT,*)
     &           'AUXB-obs : # of files found  = ',i_cross_check(7)
          endif
          CALL endrun
        endif

!--   In the next we pretend, that we only have the AUX obs. left
        LCONVF(JSLOT) = .FALSE.
        LTOVSF(JSLOT) = .FALSE.
        LATOVF(JSLOT) = .FALSE.
        LSCATF(JSLOT) = .FALSE.
        LSSMIF(JSLOT) = .FALSE.
        LGEOSF(JSLOT) = .FALSE.
        LAUXBF(JSLOT) = .TRUE.
        LSIMULF(JSLOT)= .FALSE.

        i_seqno_offset(1) = ICONV_OFFSET
        i_seqno_offset(2) = ITOVS_OFFSET
        i_seqno_offset(3) = IATOV_OFFSET
        i_seqno_offset(4) = ISCAT_OFFSET
        i_seqno_offset(5) = ISSMI_OFFSET
        i_seqno_offset(6) = IGEOS_OFFSET
        i_seqno_offset(7) = IA1BU_OFFSET 
        i_seqno_offset(8) = ISIMU_OFFSET 
        CALL global('MAX',NOUT,
     &   i_seqno_offset,size(i_seqno_offset),
     &   -1)

      enddo                     ! do JSLOT = 1 , NO6HTSL

      WRITE(NOUT,'(''0PREPROC_MPP_MAKECMA:'')')
      WRITE(NOUT,'(10x,''CMA SEQ. NO. OFFSET TABLES AT END:'')')
!     do j=1,JPMXBF6H
!     do j=1,JPMXBF6H+1
      do j=1,JPXBFPTS+1
        WRITE(NOUT,'(10x,i5,'' : '',i12)') j, i_seqno_offset(j)
      enddo

!           2.0        Prepare to use the OBSORT library interface


      JSLOT = 1
      
!--   Everybody gets its own chunk of BUFR-data
      i_collect_node = -1

!--   Invent a name for the output BUFR-data per processor
!     It'll eventually end-up as a AUX1 BUFR-file
!--      CL_bufrfile_out = 'BUFRAUX1.%p'
!      write(CL_bufrfile_out,'("_BAUX_",i2.2,".%p")') JSLOT
      CL_bufrfile_out = '_BSORTED.%p'

!--   Call the actual OBSORT library interface. 
!     It will re-shuffle the BUFR-data to get better load balance
!     in MAKECMA.

!     Assume the following conditions:

!     (1) There's no CMA-files involved, and thus the name 'BUFRSORT'
!     (2) BUFR-data for input is taken from the given files
!         *** Note: There's NOT necessarely files available for every proc.
!     (3) Re-shuffled BUFR-data is placed into the file


      CALL lib_obsort(
     &     'BUFRSORT',
     &     NOUT, i_collect_node,
     &     info, size(info),
     &     iret,
!--   Optional part:
     &     bufrfile_in=CL_bufrfile_in(1:i_nfiles),
     &     bufrfile_out=CL_bufrfile_out)

!--   Update the AUX-file name
      CA1BUIO(JSLOT) = CL_bufrfile_out

      if (LCMASORT) then
!--   Alter the name of the output CMA due to the PBASSIGN
!     Previously the name was CMA01.<proc_id> before AND
!                after the POSTPROC_MPP_MAKECMA()
!     Now we can PBASSIGN the input _CMA01.<proc_id> to point to the 
!     Fujitsu's RAM-disk, whereas the shuffled output CMA01.<proc_id>
!     may go to the real disk.


        CCMAIO(1)  = '_'//CCMAIO(1)

!--   The same as for CMA-output, holds for BUFR-output
        CTEMPBF(1) = '_'//CTEMPBF(1)
      endif

!--   Update maximum in-memory BUFR-array (input) length for any JSLOT
!     and no. of CMA-reports available locally
!--      i_max_bufr_array_len = max(i_max_bufr_array_len, info(2))
      i_max_bufr_array_len = info(2)
      i_max_cma_reports    = info(4)

      WRITE(NOUT,'(''0PREPROC_MPP_MAKECMA: Resetting dimensions'')')

!--   Set no. of 6h periods to one since everything is shuffled now

      NO6HTSL = 1
      WRITE(NOUT,'('' NO. OF TIME SLOTS       (NO6HTSL) : '',i12)')
     &     NO6HTSL

      if (LADJMER) then
!--   Set in-memory BUFR-array (input) length

        NMXGIBUL = i_max_bufr_array_len

        WRITE(NOUT,
     &   '('' MAX. BUFR-ARRAY LENGTH (NMXGIBUL) : '',i12)')
     &   NMXGIBUL

!--   Set max. no. of CMA-reports 
!     (equivalent to the no. of one-to-one OUTPUT BUFR-messages)

        NMXBR = i_max_cma_reports

        WRITE(NOUT,
     &   '('' MAX. NO. OF BUFR-MESSAGES (NMXBR) : '',i12)')
     &   NMXBR

      else

        WRITE(NOUT,*)'The following were NOT touched:'
        WRITE(NOUT,
     &   '('' MAX. BUFR-ARRAY LENGTH (NMXGIBUL) : '',i12)')
     &   NMXGIBUL

        WRITE(NOUT,
     &   '('' MAX. NO. OF BUFR-MESSAGES (NMXBR) : '',i12)')
     &   NMXBR        

      endif

!--   Since BUFRSORT is completely over now, we can safely free some memory
      CALL freemem_obsort(NOUT, 'CMP_SEQNO_LIST')

      END SUBROUTINE PREPROC_MPP_MAKECMA
