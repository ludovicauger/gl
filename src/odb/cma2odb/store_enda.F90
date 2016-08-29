SUBROUTINE store_enda

USE PARKIND1  ,ONLY  : JPIM     ,JPRB
USE YOMHOOK   ,ONLY  : LHOOK,   DR_HOOK

USE YOMDB
USE odbmp, ONLY      : ODBMP_myproc, ODBMP_nproc
USE OML_MOD, ONLY    : OML_MAX_THREADS, OML_MY_THREAD
USE yomct0, only     : LECMWF
USE YOMGRIB  , ONLY  : NENSFNB
USE YOMSCC, ONLY     : NAENSEMBLE
use odb_module

implicit none
#include "getactivedb.h"
#include "setactivedb.h"
#include "getdb.h"
#include "putdb.h"
#include "getatdb.h"
#include "putatdb.h"
#include "append_num.h"
#include "abortdb.h"

INTEGER(KIND=JPIM)              :: ioffset, ihandle, ipoolno,  nmypools, jpool
INTEGER(KIND=JPIM)              :: ihdr, icols, irows_body, iret, info(2), jobs, jenda
REAL(KIND=JPRB)                 :: ZINFO(0)
REAL(KIND=JPRB)                 :: ZHOOK_HANDLE
REAL(KIND=JPRB), ALLOCATABLE    :: storecols(:,:) 
INTEGER(KIND=JPIM), allocatable :: mypools(:)
character(len=128)              :: tblname

#include "openmp_obs.h"

IF (LHOOK) CALL DR_HOOK('STORE_ENDA',0,ZHOOK_HANDLE)

IF (LECMWF) THEN
   
   CALL setactivedb('ECMA')
   ihandle = getactivedb()
   
   !== Pool information
   
   nmypools = ODB_poolinfo(ihandle)
   allocate(mypools(nmypools))
   nmypools = ODB_poolinfo(ihandle, mypools)
   
   do jpool=1,nmypools  ! each MPI processor owns several pools in the merged ECMA (one per observation group)
      ipoolno = mypools(jpool)
      
! Update ensemble links in hdr table
      iret = 0
      CALL GETDB('STORE_ENDA', 1, iret, info, 0, ZINFO, 0, &
           & -1, -1, ipoolno, -1, -1, -1)
      ioffset = 0
      ALLOCATE(storecols(iret, NCOLS_ROBHDR))
      DO jobs=1, iret
! update links in hdr table
         ROBHDR(jobs, MLNK_HDR2ENSEMBLE(1)) = ioffset 
         ROBHDR(jobs, MLNK_HDR2ENSEMBLE(2)) = 1 ! length
         storecols(jobs,1) = ROBHDR(jobs, MLNK_HDR2BODY(1))
         storecols(jobs,2) = ROBHDR(jobs, MLNK_HDR2BODY(2))
         ioffset = ioffset + 1
      ENDDO
      CALL PUTDB('STORE_ENDA', 1, iret, info, 0, ZINFO, 0)
      ! we just update links in ensemble table
      iret = ODB_getsize(ihandle, '@hdr', ihdr, icols, poolno=ipoolno)
      iret = ODB_remove(ihandle, '@ensemble', poolno=IPOOLNO)
      INFO(1) = ihdr
      INFO(2) = IPOOLNO
      CALL GETATDB('@ENSEMBLE', -1, INFO, 2)
      do jobs=1, ihdr
        SATHDR(jobs, MDB_NENSEMBLE_AT_ENSEMBLE) = NAENSEMBLE-1
        if (NENSFNB .eq. 0) then
           do jenda=1, NAENSEMBLE-1 ! NAENSEMBLE is the number of members + control
              SATHDR(jobs, MLNK_ENSEMBLE2ENDA(1, jenda)) = storecols(jobs,1) ! offset
              SATHDR(jobs, MLNK_ENSEMBLE2ENDA(2, jenda)) = storecols(jobs,2) ! len
              SATHDR(jobs, MLNK_ENSEMBLE2SURFBODY_FEEDBACK(1, jenda)) = storecols(jobs,1) ! offset
              SATHDR(jobs, MLNK_ENSEMBLE2SURFBODY_FEEDBACK(2, jenda)) = storecols(jobs,2) ! len
           enddo
         else
           SATHDR(jobs, MLNK_ENSEMBLE2SURFBODY_FEEDBACK(1, NENSFNB)) = storecols(jobs,1) ! offset
           SATHDR(jobs, MLNK_ENSEMBLE2SURFBODY_FEEDBACK(2, NENSFNB)) = storecols(jobs,2)
         endif
      enddo
      deallocate(storecols)
      CALL PUTATDB('@ENSEMBLE', -1, INFO, 2)
      if (NENSFNB > 0) then
! for ensemble we need to keep some ODB columns in the ENDA table
         iret = 0
         CALL GETDB('STORE_ENDA', 0, iret, info, 0, ZINFO, 0, &
              & -1, -1, ipoolno, -1, -1, -1)
         
         if (iret  > 0 ) then
            irows_body = NROWS_ROBODY
            ALLOCATE(storecols(irows_body, NCOLS_ROBODY))
            DO jobs=1, irows_body
               storecols(jobs, 1) = ROBODY(jobs, MDBRST)
               storecols(jobs, 2) = ROBODY(jobs, MDBREV1)
               storecols(jobs, 3) = ROBODY(jobs, MDBVAR)
               storecols(jobs, 4) = ROBODY(jobs,MDBFLG) 
               storecols(jobs, 5) = ROBODY(jobs,MDBDSTA) 
               storecols(jobs, 6) = ROBODY(jobs,MDBDEV1) 
               storecols(jobs, 7) = ROBODY(jobs,MDBTORB) 
               storecols(jobs, 8) = ROBODY(jobs,MDB_BIASCORR_FG_AT_BODY) 
               storecols(jobs, 9) = ROBODY(jobs,MDBOMN) 
               storecols(jobs, 10) = ROBODY(jobs,MDBOMF)
               storecols(jobs, 11) = ROBODY(jobs,MDB_QC_PGE) 
               storecols(jobs, 12) = ROBODY(jobs,MDBOER) 
               storecols(jobs, 13) = ROBODY(jobs,MDBFOE) 
               storecols(jobs, 14) = ROBODY(jobs,MDBFGE) 
            ENDDO
            CALL PUTDB('STORE_ENDA', 0, iret, info, 0, ZINFO, 0)
            CALL append_num(tblname, '@enda_', NENSFNB)

            iret = ODB_remove(ihandle, tblname, poolno=IPOOLNO)
            INFO(1) = irows_body
            INFO(2) = IPOOLNO
            CALL GETATDB('@ENDA', NENSFNB, INFO, 2)
            
            DO jobs=1, irows_body
               ROBODY(jobs, MDB_MEMBER_AT_ENDA(NENSFNB)) = NENSFNB
               ROBODY(jobs, MDB_REPORT_STATUS_AT_ENDA(NENSFNB)) = storecols(jobs, 1)
               ROBODY(jobs, MDB_REPORT_EVENT1_AT_ENDA(NENSFNB)) = storecols(jobs, 2)
               ROBODY(jobs, MDB_OBSVALUE_AT_ENDA(NENSFNB)) = storecols(jobs, 3)
               ROBODY(jobs, MDB_DATUM_ANFLAG_AT_ENDA(NENSFNB)) = storecols(jobs, 4)
               ROBODY(jobs, MDB_DATUM_STATUS_AT_ENDA(NENSFNB)) = storecols(jobs, 5)
               ROBODY(jobs, MDB_DATUM_EVENT1_AT_ENDA(NENSFNB)) = storecols(jobs, 6)
               ROBODY(jobs, MDB_BIASCORR_AT_ENDA(NENSFNB)) = storecols(jobs, 7)
               ROBODY(jobs, MDB_BIASCORR_FG_AT_ENDA(NENSFNB)) = storecols(jobs, 8)
               ROBODY(jobs, MDB_AN_DEPAR_AT_ENDA(NENSFNB)) = storecols(jobs, 9)
               ROBODY(jobs, MDB_FG_DEPAR_AT_ENDA(NENSFNB)) = storecols(jobs, 10)
               ROBODY(jobs, MDB_QC_PGE_AT_ENDA(NENSFNB)) = storecols(jobs, 11)
               ROBODY(jobs, MDB_FINAL_OBS_ERROR_AT_ENDA(NENSFNB)) = storecols(jobs, 12)
               ROBODY(jobs, MDB_OBS_ERROR_AT_ENDA(NENSFNB)) = storecols(jobs, 13)
               ROBODY(jobs, MDB_FG_ERROR_AT_ENDA(NENSFNB)) = storecols(jobs, 14)
            ENDDO
            DEALLOCATE(storecols)
            CALL PUTATDB('@ENDA', NENSFNB, INFO, 2)
         end if
                  
         if (ODBMP_myproc == 1) then
            write(0,*) '*********** STORE_ENDA MEMBER ', NENSFNB, ' DONE ********'
         endif

      endif
   enddo

   deallocate(mypools)
endif
IF (LHOOK) CALL DR_HOOK('STORE_ENDA',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE store_enda
