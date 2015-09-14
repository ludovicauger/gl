SUBROUTINE SMOS_UPDATE(YDGEM,PSMOS_TB_BUF,KSMOS_BUF)

!*****SMOS_UPDATE* - 
!
!     J. Muñoz Sabater   ECMWF  Oct-2009
!
!     PURPOSE.
!     -------
!     PUT BRIGHTNESS TEMPERATURES FROM GRID-POINT SPACE TO ODB 
!     AND STORE DEPARTURES IN ODB
!
!**   INTERFACE.
!**   ---------
!**   *CALL* *SMOS_UPDATE()*  (FROM GP_MODEL)
!
!        Explicit arguments :
!        --------------------
!
!     Modifications :
!          J. Munoz Sabater  26-11-2009 : New dimension por polarisation 
!          J. Munoz Sabater  Octb -2010 : Store fg_depars here and clean
!          O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!
!
!     ------------------------------------------------------------------

USE YOMGEM     , ONLY : TGEM
 USE PARKIND1   ,ONLY : JPIM     ,JPRB
 USE YOMHOOK    ,ONLY : LHOOK,   DR_HOOK
 USE YOMDB
 USE YOMVNMB   , ONLY : NVNUMB
 USE YOMCT3    , ONLY : NSTEP
 USE YOMNMEV   , ONLY : NR1EVENT
 USE YOMLUN    , ONLY : NULOUT
 USE YOMANCS   , ONLY : RMDI
 USE VARNO_MODULE, ONLY : VARNO
 USE YOMSMOS   , ONLY : NPOL_MAX, NANG_MAX, SMOS_OBS_POS, NSMOS_ANG, DELTA_ANG
 !USE PARSMOS    ,ONLY : NSMOS_ANG, DELTA_ANG

 IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
 REAL(KIND=JPRB)   ,INTENT(IN)  :: PSMOS_TB_BUF (YDGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)
 INTEGER(KIND=JPIM),INTENT(IN)  :: KSMOS_BUF    (YDGEM%NGPTOT,0:NPOL_MAX-1,NANG_MAX)

 INTEGER(KIND=JPIM) :: JOBS
 INTEGER(KIND=JPIM)             :: IPOL, IANG, JROF
 INTEGER(KIND=JPIM)             :: IRET, IVNM, ILEN, JBODY, IBODY
 INTEGER(KIND=JPIM)             :: INFO(3)
 INTEGER(KIND=JPIM)             :: ICMBDY
 REAL(KIND=JPRB)                :: ZINFO(0), ZOBSERR, ZOBS
 REAL(KIND=JPRB)                :: ZHOOK_HANDLE, ZOBSANG

#include "getdb.h"
#include "putdb.h"
!
#include "fcobs.func.h"
#include "openmp_obs.h"

 IF (LHOOK) CALL DR_HOOK('SMOS_UPDATE',0,ZHOOK_HANDLE)

!Loop polaristions 
 DO IPOL = 0, NPOL_MAX-1

  INFO(1) = NSTEP
  INFO(2) = NSTEP
  INFO(3) = IPOL
  CALL GETDB('MWAVE_UPDATE_SMOS',0, ILEN, INFO, 3, ZINFO, 0, &
       & -1, -1, -1, -1, -1, -1)  

     WRITE(NULOUT,*) 'SMOS_UPDATE: IPOL,ILEN FROM GETDB,NGPTOT,NSTEP=',IPOL,ILEN,YDGEM%NGPTOT,NSTEP

   DO IANG = 1, NANG_MAX

    ! Start loop per observation in a processor
     DO JOBS=1,ILEN

     ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)

     ! Observation incidence angle
     ZOBSANG = ROBHDR(JOBS,MDB_TB_ANG_SMOS)

     ! Select observations in angular bins
     IF  (ZOBSANG >= (NSMOS_ANG (IANG) - DELTA_ANG) .AND. &
        & ZOBSANG <= (NSMOS_ANG (IANG) + DELTA_ANG)) THEN
 
     ! Grid point index
     JROF = ROBHDR(JOBS,MDB_GP_NUMBER)

       ! If a RMDI is found, but this observation was still selected in smos_process as  
       ! being the closest to a grid point, then I still want to keep the flag as defined in yomsmos
       IF (ROBHDR (JOBS,MDB_TB_FLAG_SMOS) == SMOS_OBS_POS .AND. PSMOS_TB_BUF (JROF,IPOL,IANG)==RMDI) &
         &   ROBHDR (JOBS,MDB_TB_FLAG_SMOS)  = KSMOS_BUF (JROF,IPOL,IANG)

       ! Only active obs is mapped back to obs space 
       ! Protect also in case the observation is not active by the smos screening
       IF (ROBHDR (JOBS,MDB_TB_FLAG_SMOS) == SMOS_OBS_POS .AND. PSMOS_TB_BUF (JROF,IPOL,IANG) /= RMDI) THEN 

         ! Obs flag and first-guess
         ROBHDR (JOBS,MDB_TB_FLAG_SMOS)  = KSMOS_BUF   (JROF,IPOL,IANG)    ! grid-point flag
         ROBHDR (JOBS,MDB_TB_SMOS)       = PSMOS_TB_BUF(JROF,IPOL,IANG)    ! Background value
         ! Reject observations for atmospheric 4DVAR analysis
         ROBHDR (JOBS,MDBRST)  = ZCHSTAT_REJECT (ROBHDR (JOBS,MDBRST))
         ROBHDR (JOBS,MDBREV1) = ZCHEV1 (ROBHDR (JOBS,MDBREV1),NR1EVENT%QC_FAILED)

         DO JBODY=1,ICMBDY
          IBODY = MLNKH2B(JOBS)+(JBODY-1)
          IVNM  = ROBODY(IBODY,MDBVNM)
          ! Retrieve obsvalue
          ZOBS  = ROBODY(IBODY,MDBVAR)

          IF (IVNM == VARNO%BT_REAL) THEN          
            ! Compute and store fg
            ROBODY(IBODY,MDBOMF)  = ZOBS - PSMOS_TB_BUF (JROF,IPOL,IANG) 
            ROBODY(IBODY,MDBDSTA) = ZCHSTAT_REJECT( ROBODY(IBODY,MDBDSTA))
            ZOBSERR = 1_JPRB
            ROBODY (IBODY,MDBOER) = ZOBSERR    ! Initial TB Obserr for reference
          ENDIF

         ENDDO

        ENDIF ! condition only for active observations
      ENDIF ! ang condition

     ENDDO ! observations-loop
  
    ENDDO ! iang-loop

  CALL PUTDB('MWAVE_UPDATE_SMOS', 0, IRET, INFO, 0, ZINFO, 0)

  ENDDO ! ipol-loop

  IF (LHOOK) CALL DR_HOOK('SMOS_UPDATE',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"

END SUBROUTINE SMOS_UPDATE
