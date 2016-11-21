MODULE VLAMSK_MOD
CONTAINS
SUBROUTINE VLAMSK(KIDIA,KFDIA,KLON,KTILES,KTVL,KTVH,&
 & PTSTEP,PTSKM1M,PTSRF,&
 & PSNM,PRSN,PSNTICE,&
 & PWSAM1M,KSOTY,&
 & YDCST,YDVEG,YDSOIL,LNEMOLIMTHK,&
 & PLAMSK)

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOS_CST   , ONLY : TCST
USE YOS_VEG   , ONLY : TVEG
USE YOS_SOIL  , ONLY : TSOIL
!     ------------------------------------------------------------------

!**   *VLAMSK* - COMPUTE Skin layer conductivity 

!     PURPOSE
!     -------

!     COMPUTE SKIN LAYER CONDUCTIVITY

!     INTERFACE
!     ---------

!     *VLAMSK* IS CALLED BY *SURFEXCDRIVER*

!     INPUT PARAMETERS (INTEGER):

!     *KIDIA*        START POINT
!     *KFDIA*        END POINT
!     *KLON*         NUMBER OF GRID POINTS PER PACKET
!     *KTILES*       NUMBER OF TILES 
!     KTVL    :    Dominant low vegetation type 
!     KTVH    :    Dominant high vegetation type  

!     Real (in) 
!     PTSTEP     : Time step    (s)

!     Reals with tile index (in) 
!     PTSKM1M :    Skin temperature at T-1                    (K)
!     PTSRF   :    Surface temperature at T-1 unde each tile  (K) 

!     Reals (in)
!     PSNTICE :    Snow temperature on top of the sea-ice     (K) 
!     PWSAM1M : Soil moisture 

!     Integers(in)
!     KSOTY  : Soil type 

!     Real with tile index (out) 
!     PLAMSK :        Tiled Skin layer conductivity 

!     METHOD
!     ------

!     SEE DOCUMENTATION

!     E. Dutra , ECMWF, 04/04/2016 

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTVH(:) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTVL(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSTEP
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSNM(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PRSN(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSKM1M(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSRF(:,:)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSNTICE(:) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PWSAM1M(:,:)
INTEGER(KIND=JPIM),INTENT(IN)    :: KSOTY(:)

TYPE(TCST)        ,INTENT(IN)    :: YDCST
TYPE(TVEG)        ,INTENT(IN)    :: YDVEG
TYPE(TSOIL)       ,INTENT(IN)    :: YDSOIL
LOGICAL           ,INTENT(IN)    :: LNEMOLIMTHK
 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PLAMSK(:,:) 

!*    LOCAL STORAGE
!     ----- -------

REAL(KIND=JPRB)  :: ZLARGE,ZLARGESN,ZRTTMEPS,ZSNOW,ZSNOWHVEG,ZSTABEXSN
REAL(KIND=JPRB)  :: ZSNOWSK,ZTMP1,ZTMP2,ZTMP3,ZTMP4

INTEGER(KIND=JPIM) :: JL,JT
REAL(KIND=JPRB) :: ZHOOK_HANDLE


#include "fcsurf.h"

!     ------------------------------------------------------------------

!*       1.     INITIALIZE CONSTANTS
!               ---------- ----------


IF (LHOOK) CALL DR_HOOK('VLAMSK_MOD:VLAMSK',0,ZHOOK_HANDLE)
ASSOCIATE(RTT=>YDCST%RTT,RVLAMSK=>YDVEG%RVLAMSK, RVLAMSKS=>YDVEG%RVLAMSKS, &
          RQSNCR=>YDSOIL%RQSNCR,RHOCI=>YDSOIL%RHOCI, RHOICE=>YDSOIL%RHOICE)

ZLARGE=1.E10_JPRB          ! large number to impose Tsk=SST
ZLARGESN=50._JPRB          ! large number to constrain Tsk variations in case
                           !   of melting snow 
ZRTTMEPS=RTT-0.2_JPRB      ! slightly below zero to start snow melt
ZSNOW=7._JPRB
ZSNOWHVEG=20._JPRB

!     ------------------------------------------------------------------

!          2.    Set-up default values from look-up tables 
!                ------- ---------- ---------- --- -----------

DO JT=1,KTILES
  SELECT CASE(JT)
  
  CASE(1,9)
    PLAMSK(KIDIA:KFDIA,JT)=ZLARGE
  
  CASE(2)
    IF (LNEMOLIMTHK) THEN
      DO JL=KIDIA,KFDIA
        IF (PSNTICE(JL) > 0.0_JPRB) THEN
          ! For now use same conductivity as snow on land
          ! Possible refinement: take fractional snow cover for thin layers of snow into account
           IF (PTSKM1M(JL,JT) >= PTSRF(JL,JT).AND.PTSKM1M(JL,JT) > ZRTTMEPS) THEN
             PLAMSK(JL,JT)=ZLARGESN
           ELSE
             PLAMSK(JL,JT)=ZSNOW ! Snow tile!!
           ENDIF
         ELSE
           IF (PTSKM1M(JL,JT) > PTSRF(JL,JT)) THEN
             PLAMSK(JL,JT)=RVLAMSKS(12)
           ELSE
             PLAMSK(JL,JT)=RVLAMSK(12)
           ENDIF
         ENDIF
      ENDDO
    ELSE
      DO JL=KIDIA,KFDIA
        IF (PTSKM1M(JL,JT) > PTSRF(JL,JT)) THEN
          PLAMSK(JL,JT)=RVLAMSKS(12)
        ELSE
          PLAMSK(JL,JT)=RVLAMSK(12)
        ENDIF
      ENDDO
   ENDIF
   
   CASE(3,4)
    DO JL=KIDIA,KFDIA
      IF(PTSKM1M(JL,JT) > PTSRF(JL,JT) ) THEN
        PLAMSK(JL,JT) = RVLAMSKS(KTVL(JL))
      ELSE
        PLAMSK(JL,JT) = RVLAMSK(KTVL(JL))
      ENDIF
    ENDDO
  
  CASE(5) 
    WHERE(PTSKM1M(KIDIA:KFDIA,JT) >= PTSRF(KIDIA:KFDIA,JT) .AND. PTSKM1M(KIDIA:KFDIA,JT) > ZRTTMEPS )
      PLAMSK(KIDIA:KFDIA,JT) = ZLARGESN
    ELSEWHERE
      PLAMSK(KIDIA:KFDIA,JT) = ZSNOW
    ENDWHERE
    
  CASE(6)
    DO JL=KIDIA,KFDIA
      IF(PTSKM1M(JL,JT) > PTSRF(JL,JT) ) THEN
        PLAMSK(JL,JT) = RVLAMSKS(KTVH(JL))
      ELSE
        PLAMSK(JL,JT) = RVLAMSK(KTVH(JL))
      ENDIF
    ENDDO
  
  CASE(7)
    DO JL=KIDIA,KFDIA
      IF(PTSKM1M(JL,JT) > PTSRF(JL,JT) ) THEN
        PLAMSK(JL,JT) = RVLAMSKS(KTVH(JL))
      ELSE
        IF (YDSOIL%LESNML ) THEN
          ! When the multi-layer is active we avoid ZSNOWHVEG
          ! Avoid instabilities ... To be re-evaluated ... 
          PLAMSK(JL,JT) = RVLAMSK(KTVH(JL))
        ELSE  
          PLAMSK(JL,JT) = ZSNOWHVEG !
        ENDIF
      ENDIF
    ENDDO
  
  CASE(8)
    DO JL=KIDIA,KFDIA
      IF(PTSKM1M(JL,JT) > PTSRF(JL,JT) ) THEN
        PLAMSK(JL,JT) = RVLAMSKS(8)
      ELSE
        PLAMSK(JL,JT) = RVLAMSK(8)
      ENDIF
    ENDDO

  END SELECT
END DO

!* STABILITY FACTOR FOR EXPLICIT SNOW SCHEME AND FOREST-SNOW MIX
!      3. Compute a stability factor for the explicit snow scheme and
!         forest-snow mix to prevent numerical instability for "thin-rough" snow 
!         when running with long time-step (e.g. 1-hour)
JT=7
DO JL=KIDIA,KFDIA
  ZSTABEXSN=PTSTEP/(MAX(RQSNCR,(PSNM(JL,1)/PRSN(JL,1)))*RHOCI*PRSN(JL,1)/RHOICE)
  PLAMSK(JL,JT) = PLAMSK(JL,JT)/(1._JPRB+ZSTABEXSN*PLAMSK(JL,JT))
ENDDO 

!!========================================================
!! New formulations
IF (YDSOIL%LESKTI5) THEN
  JT=5
  DO JL=KIDIA,KFDIA
    ZTMP1 = 1._JPRB/MAX(0.01_JPRB,(PSNM(JL,1)/PRSN(JL,1))) ! 1/DZ
    ZTMP2=RHOCI*PRSN(JL,1)/RHOICE  ! rhoC
    ZSNOWSK=FSNTCOND(PRSN(JL,1))
    PLAMSK(JL,JT)=2._JPRB*ZSNOWSK*ZTMP1
    
!     stability  original
!     ZSTABEXSN=PTSTEP*ZTMP1/ZTMP2
!     print*,'1',PSNM(JL,1)/PRSN(JL,1),PLAMSK(JL,JT),ZSTABEXSN
! stability new 
    
!     ZTMP3=ZTMP1*SQRT(ZSNOWSK*PTSTEP/ZTMP2)  ! x in f(x)
!     ZTMP4=ZTMP3/(1._JPRB+ZTMP3**1.3_JPRB)**(0.7692307692307_JPRB) ! f(x) 1/1.3 == 0.769
!     ZSTABEXSN = ZTMP4 / SQRT(ZSNOWSK*ZTMP2/PTSTEP)
! 
!     PLAMSK(JL,JT) = PLAMSK(JL,JT)/(1._JPRB+ZSTABEXSN*PLAMSK(JL,JT))
!      print*,'2',PLAMSK(JL,JT),ZSTABEXSN
  ENDDO
ENDIF
  
IF (YDSOIL%LESKTI8) THEN
  JT=8
  DO JL=KIDIA,KFDIA
    ZTMP1 = 1._JPRB/YDSOIL%RDAW(1) ! 1/DZ
    ZSNOWSK=MAX(0.19_JPRB,MIN(2._JPRB,FSOILTCOND(PWSAM1M(JL,1),KSOTY(JL))))
    PLAMSK(JL,JT)=2._JPRB*ZSNOWSK*ZTMP1
  ENDDO

ENDIF 



END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('VLAMSK_MOD:VLAMSK',1,ZHOOK_HANDLE)
END SUBROUTINE VLAMSK
END MODULE VLAMSK_MOD
