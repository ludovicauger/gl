SUBROUTINE SMOS_PROCESS(YDGEM,PSMOS_OBS_BUF,KSMOS_BUF,PSMOS_ANGLE,&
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
!          J. Munoz Sabater  Feb  -2012 : Use timeslot for observations and ODB query
!          O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE YOMGEM    , ONLY : TGEM
 USE PARKIND1  ,ONLY : JPIM     ,JPRB
 USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
 USE YOMDB
 USE YOMANCS  , ONLY : RMDI
 USE YOMECTAB  ,ONLY : YECVAR
 USE YOMCT3   , ONLY : NSTEP
 USE YOMSMOS   ,ONLY : NPOL_MAX, NANG_MAX, SMOS_NO_OBS, SMOS_USE, SMOS_OBS_POS,&
                      &NSMOS_ANG, DELTA_ANG
 USE YOMSEKF   ,ONLY : LUSEKF_REF
 !USE PARSMOS   ,ONLY : NSMOS_ANG, DELTA_ANG
 USE YOMLUN   , ONLY : NULOUT 

 IMPLICIT NONE

TYPE(TGEM) , INTENT(INOUT) :: YDGEM
 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_OBS_BUF (YDGEM%NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_ANGLE   (YDGEM%NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_FARAD   (YDGEM%NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 REAL(KIND=JPRB)    ,INTENT(INOUT) :: PSMOS_GEOMET  (YDGEM%NGPTOT, 0:NPOL_MAX-1, NANG_MAX)
 INTEGER(KIND=JPIM) ,INTENT(INOUT) :: KSMOS_BUF     (YDGEM%NGPTOT, 0:NPOL_MAX-1, NANG_MAX)

 REAL(KIND=JPRB)                   :: ZHOOK_HANDLE, ZINFO(0)
 REAL(KIND=JPRB)                   :: ZOBSANG
 INTEGER(KIND=JPIM)                :: I_COUNT
 INTEGER(KIND=JPIM)                :: ILEN, JOBS
 INTEGER(KIND=JPIM)                :: IPOL, IANG, JJ, IKK 
 INTEGER(KIND=JPIM)                :: JBODY, INFO(3), IRET, IBODY, JROF
 INTEGER(KIND=JPIM)                :: ICMBDY 
 INTEGER(KIND=JPIM)                :: INUM_TIMESLOT, IOFFSET
 INTEGER(KIND=JPIM), DIMENSION(YDGEM%NGPTOT) :: IPOS_OBS
 REAL(KIND=JPRB),    DIMENSION(YDGEM%NGPTOT) :: ZDIST, ZSEQNO 

#include "getdb.h"
#include "putdb.h"
!
#include "openmp_obs.h"

 IF (LHOOK) CALL DR_HOOK('SMOS_PROCESS',0,ZHOOK_HANDLE)

 ! Initialize local arrays
 PSMOS_OBS_BUF (:,:,:) = RMDI
 KSMOS_BUF     (:,:,:) = IBSET(0, SMOS_NO_OBS)
 PSMOS_ANGLE   (:,:,:) = RMDI
 PSMOS_FARAD   (:,:,:) = RMDI
 PSMOS_GEOMET  (:,:,:) = RMDI

   IF (.NOT.LUSEKF_REF) THEN
      ! Store NSTEP in ODB to later retrieve it in (one timeslot) SEKF
       CALL GETDB('UPDATE_TIMESLOT_INDEX',0, ILEN, INFO, 0, ZINFO, 0, &
              & -1, -1, -1, -1, -1, -1)
       IF (ILEN > 0) THEN
         INUM_TIMESLOT = MAXVAL(ROBHDR(:,MDB_NUMTSL_AT_DESC))
         IOFFSET=0

         DO JJ=1, ILEN / INUM_TIMESLOT
               DO IKK= YECVAR%NTSLOTNOS , YECVAR%NTSLOTNOE
                 ROBHDR(IKK + IOFFSET,MDB_MODSTEP_AT_TIMESLOT_INDEX) = NSTEP
               ENDDO
           IOFFSET = IOFFSET + INUM_TIMESLOT
         ENDDO
         WRITE(NULOUT,*) 'MODSTEP SMOS_PROCESS: NOS, NOE, NSTEP=',&
          & YECVAR%NTSLOTNOS, YECVAR%NTSLOTNOE, MDB_MODSTEP_AT_TIMESLOT_INDEX, NSTEP
       ENDIF

       CALL PUTDB('UPDATE_TIMESLOT_INDEX',0, IRET, INFO, 0, ZINFO, 0)
   ENDIF


 ! Start loop per polarisation
 DO IPOL = 0, NPOL_MAX-1

   INFO(1) = NSTEP
   INFO(2) = NSTEP
   INFO(3) = IPOL 
   CALL GETDB('MWAVE_PROCESS_SMOS',0, ILEN, INFO, 3, ZINFO, 0, &
              & -1, -1, -1, -1, -1, -1)

!   WRITE(NULOUT,*) 'SMOS_PROCESS: IPOL,ILEN FROM GETDB,NGPTOT,NSTEP=',ipol,ILEN,YRGEM%NGPTOT,NSTEP

   ! Loop for incidence angles to be monitored
   DO IANG = 1, NANG_MAX
   
    ! Initialize reference arrays
    ZDIST   (:) = 99999999
    IPOS_OBS(:) = -999 
    ZSEQNO  (:) = 999999999
    ZOBSANG     = 0.0_JPRB
    I_COUNT     = 0_JPIM

    ! Start loop per observation in a processor
    DO JOBS=1,ILEN

      ! Observation incidence angle
      ZOBSANG = ROBHDR(JOBS,MDB_TB_ANG_SMOS)

      ! Select observations in angular bins
      IF (ZOBSANG >= (NSMOS_ANG (IANG) - DELTA_ANG) .AND. &
        & ZOBSANG <= (NSMOS_ANG (IANG) + DELTA_ANG)) THEN 
       
        I_COUNT = I_COUNT + 1 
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
    IF (.NOT.LUSEKF_REF) THEN
     DO JJ=1,YDGEM%NGPTOT 
       IF (IPOS_OBS(JJ)>0) THEN
         ! Borrow a temporal flag for active observations in observation space 
         ROBHDR(IPOS_OBS(JJ),MDB_TB_FLAG_SMOS) = SMOS_OBS_POS
       ENDIF
     ENDDO
    ENDIF

    WRITE(NULOUT,*) 'SMOS_PROCESS: POL, ANGLEBIN, OBS:',IPOL, IANG, I_COUNT

  ENDDO ! iang-loop
   
  CALL PUTDB('MWAVE_PROCESS_SMOS', 0, IRET, INFO, 0, ZINFO, 0)

 ENDDO ! ipol-loop

 IF (LHOOK) CALL DR_HOOK('SMOS_PROCESS',1,ZHOOK_HANDLE)

#include "openmp_obs_undef.h"


END SUBROUTINE SMOS_PROCESS
