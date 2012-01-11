SUBROUTINE SMOS_PROCESS(PSMOS_OBS_BUF,KSMOS_BUF,PSMOS_ANGLE,&
   & PSMOS_FARAD,PSMOS_GEOMET)

!**** *SMOS_PROCESS* - 
!
!     J. Muñoz Sabater   ECMWF    Oct 2009
!
!     PURPOSE.
!     -------
!     GET SMOS OBS FROM ODB TO GRID-POINT SPACE
!
!**   INTERFACE.
!**   ---------
!**   *CALL* * SMOS_PROCESS()*  (FROM GP_MODEL) 
!
!     Explicit arguments :
!
!     Modifications :
!          J. Munoz Sabater  23-11-2009 : New dimension por polarisation 
!          J. Munoz Sabater  11-06-2010 : Added angular configuration
!          J. Munoz Sabater  July -2010 : New structure for smos_process
!          J. Munoz Sabater  Oct  -2010 : Use new frame for ODB
!     ------------------------------------------------------------------

 USE PARKIND1  ,ONLY : JPIM     ,JPRB
 USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 USE YOMDB
 USE YOMANCS  , ONLY : RMDI
 USE YOMGEM    ,ONLY : NGPTOT
 USE YOMECTAB  ,ONLY : YECVAR
 USE YOMSMOS   ,ONLY : NPOL_MAX, NANG_MAX, SMOS_NO_OBS, SMOS_USE, SMOS_OBS_POS
 USE PARSMOS   ,ONLY : NSMOS_ANG, DELTA_ANG
 USE YOMLUN   , ONLY : NULERR 

 IMPLICIT NONE

 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_OBS_BUF (NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_ANGLE   (NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_FARAD   (NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_GEOMET  (NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 INTEGER(KIND=JPIM) ,INTENT(INOUT) :: KSMOS_BUF     (NGPTOT, 0:NPOL_MAX-1, NANG_MAX)

 REAL(KIND=JPRB)                   :: ZHOOK_HANDLE, ZINFO(0)
 REAL(KIND=JPRB)                   :: ZOBSANG
 INTEGER(KIND=JPIM)                :: i_count
 INTEGER(KIND=JPIM)                :: ILEN, JOBS
 INTEGER(KIND=JPIM)                :: IPOL, IANG, JJ 
 INTEGER(KIND=JPIM)                :: JBODY, INFO(3), IRET, IBODY, JROF
 INTEGER(KIND=JPIM)                :: ICMBDY 
 INTEGER(KIND=JPIM), DIMENSION(NGPTOT) :: IPOS_OBS
 REAL(KIND=JPRB),    DIMENSION(NGPTOT) :: ZDIST, ZSEQNO 

INTERFACE
#include "getdb.h"
#include "putdb.h"
END INTERFACE
!
#include "openmp_obs.h"

 IF (LHOOK) CALL DR_HOOK('SMOS_PROCESS',0,ZHOOK_HANDLE)

 ! Initialize local arrays
 PSMOS_OBS_BUF (:,:,:) = RMDI
 KSMOS_BUF     (:,:,:) = IBSET(0, SMOS_NO_OBS)
 PSMOS_ANGLE   (:,:,:) = RMDI
 PSMOS_FARAD   (:,:,:) = RMDI
 PSMOS_GEOMET  (:,:,:) = RMDI

 ! Start loop per polarisation
 DO IPOL = 0, NPOL_MAX-1
 
   INFO(1) =YECVAR%NTSLOTNOS
   INFO(2) =YECVAR%NTSLOTNOE
   INFO(3) =IPOL 

   CALL GETDB('MWAVE_PROCESS_SMOS',0, ILEN, INFO, 3, ZINFO, 0, &
              & -1, -1, -1, -1, -1, -1)

   WRITE(NULERR,*) 'SMOS_PROCESS: ILEN FROM GETDB,NGPTOT=',ipol,ILEN,NGPTOT

   ! Loop for incidence angles to be monitored
   DO IANG = 1, NANG_MAX
   
    ! Initialize reference arrays
    ZDIST   (:) = 99999999
    IPOS_OBS(:) = -999 
    ZSEQNO  (:) = 999999999
    ZOBSANG     = 0.0_JPRB
    i_count     = 0_JPIM

    ! Start loop per observation in a processor
    DO JOBS=1,ILEN

      ! Observation incidence angle
      ZOBSANG = ROBHDR(JOBS,MDB_TB_ANG_SMOS)

      ! Select observations in angular bins
      IF (ZOBSANG >= (NSMOS_ANG (IANG) - DELTA_ANG) .AND. &
        & ZOBSANG <= (NSMOS_ANG (IANG) + DELTA_ANG)) THEN 
       
        i_count = i_count + 1 
        ! Grid point index and distance to gp
        JROF = ROBHDR(JOBS,MDB_GP_NUMBER)

        IF (ROBHDR(JOBS,MDB_GP_DIST) < ZDIST(JROF)) THEN     ! Closer to gp
          ZDIST(JROF)  = ROBHDR(JOBS,MDB_GP_DIST)
          ZSEQNO(JROF) = ROBHDR(JOBS,MDBONM)
          ! Position in array of the closest observation to a grid-point
          IPOS_OBS(JROF) = JOBS 

          ! Angular configuration of active observations
          PSMOS_ANGLE  (JROF,IPOL,IANG) = ROBHDR(JOBS,MDB_TB_ANG_SMOS)
          PSMOS_FARAD  (JROF,IPOL,IANG) = ROBHDR(JOBS,MDB_TB_FAR_SMOS)
          PSMOS_GEOMET (JROF,IPOL,IANG) = ROBHDR(JOBS,MDB_TB_GEO_SMOS)
       
          ! Flag in grid point
          KSMOS_BUF    (JROF,IPOL,IANG) = SMOS_USE
             
             ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
               
               DO JBODY=1,ICMBDY
               IBODY=MLNKH2B(JOBS)+(JBODY-1)
               
                    ! Observed brightness temperatures
                    PSMOS_OBS_BUF(JROF,IPOL,IANG) = ROBODY(IBODY,MDBVAR)

               ENDDO

        ELSEIF ((ROBHDR(JOBS,MDB_GP_DIST) == ZDIST(JROF)) .AND. &
              & (ROBHDR(JOBS,MDBONM) < ZSEQNO(JROF))) THEN

          ZDIST(JROF)  = ROBHDR(JOBS,MDB_GP_DIST)
          ZSEQNO(JROF) = ROBHDR(JOBS,MDBONM)
          ! Position in array of closest obs and lower SEQNO to a grid-point
          IPOS_OBS(JROF) = JOBS   

          ! Angular configuration of active observations with SEQNO lower
          PSMOS_ANGLE  (JROF,IPOL,IANG) = ROBHDR(JOBS,MDB_TB_ANG_SMOS)
          PSMOS_FARAD  (JROF,IPOL,IANG) = ROBHDR(JOBS,MDB_TB_FAR_SMOS)
          PSMOS_GEOMET (JROF,IPOL,IANG) = ROBHDR(JOBS,MDB_TB_GEO_SMOS)
       
          ! Flag in grid-point 
          KSMOS_BUF    (JROF,IPOL,IANG) = SMOS_USE
             !
             ICMBDY=MLNKH2B(JOBS+1)-MLNKH2B(JOBS)
               !
               DO JBODY=1,ICMBDY
               IBODY=MLNKH2B(JOBS)+(JBODY-1)

                  ! Observed brightness temperatures
                    PSMOS_OBS_BUF(JROF,IPOL,IANG) = ROBODY(IBODY,MDBVAR)

               ENDDO

        ENDIF ! potential observation

      ENDIF   ! angular condition

    ENDDO  ! observations loop

    ! Loop per grid-point
    DO JJ=1,NGPTOT 
      IF (IPOS_OBS(JJ)>0) THEN
        ! Borrow a temporal flag for active observations in observation space 
        ROBHDR(IPOS_OBS(JJ),MDB_TB_FLAG_SMOS) = SMOS_OBS_POS
      ENDIF
    ENDDO

    WRITE(NULERR,*) 'SMOS_PROCESS: POL, ANGLEBIN, OBS:',IPOL, IANG, i_count

  ENDDO ! iang-loop
   
  CALL PUTDB('MWAVE_PROCESS_SMOS', 0, IRET, INFO, 0, ZINFO, 0)

 ENDDO ! ipol-loop

 IF (LHOOK) CALL DR_HOOK('SMOS_PROCESS',1,ZHOOK_HANDLE)
 
END SUBROUTINE SMOS_PROCESS
