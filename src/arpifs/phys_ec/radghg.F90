SUBROUTINE RADGHG ( KIDIA, KFDIA, KLON, KTDIA, KLEV, &
  & KRINT, KDLON, KSHIFT,&
  & PAPRS, PGEMU,&
  & PCO2 , PCH4 , PN2O , PNO2 , PC11 , PC12, POZO, PC22, PCL4 )

!***********************************************************************
! CAUTION: THIS ROUTINE WORKS ONLY ON A NON-ROTATED, UNSTRETCHED GRID
!***********************************************************************

!**** *RADGHG* - COMPUTES DISTRIBUTION OF GREENHOUSE GASES FROM CLIMATOLOGY

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!        CALL *RADGHG* FROM *RADINTG*

!        EXPLICIT ARGUMENTS :
!        --------------------
!     ==== INPUTS ===
!     ==== OUTPUTS ===

!        IMPLICIT ARGUMENTS :   NONE
!        --------------------

!     METHOD.
!     -------

!     EXTERNALS.
!     ----------

!          NONE

!     REFERENCE.
!     ----------

!        SEE RADIATION'S PART OF THE MODEL'S DOCUMENTATION AND
!        ECMWF RESEARCH DEPARTMENT DOCUMENTATION OF THE "I.F.S"

!     AUTHOR.
!     -------
!     J.-J. MORCRETTE  E.C.M.W.F.  20080424

!     MODIFICATIONS.
!     --------------
!        D.SALMOND   ECMWF 1999-06-14  Optimisation
!        M.Hamrud    ECMWF 2003-10-01  CY28 Cleaning

!-----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM ,   JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOERADGHG , ONLY : RSINCL ,RCLCO2, RCLCH4, RCLN2O, RCLNO2, &
  & RCLC11, RCLC12, RCLOZO, RCLC22, RCLCCL4, RCLPR

USE YOMCT3    , ONLY : NSTEP
USE YOMLUN    , ONLY : NULOUT

IMPLICIT NONE

!     -----------------------------------------------------------------

!*       0.1   ARGUMENTS.
!              ----------

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KRINT 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSHIFT 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPRS(KLON,0:KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGEMU(KLON) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PCO2(KLON,KLEV), PCH4(KLON,KLEV), PN2O(KLON,KLEV), &
  & PNO2(KLON,KLEV), PC11(KLON,KLEV), PC12(KLON,KLEV), POZO(KLON,KLEV), &
  & PC22(KLON,KLEV), PCL4(KLON,KLEV)

!     ----------------------------------------------------------------- 

!*       0.2   LOCAL ARRAYS.
!              -------------

REAL(KIND=JPRB) :: ZCO2VI(0:91), ZCH4VI(0:91), ZN2OVI(0:91), &
  & ZNO2VI(0:91), ZC11VI(0:91), ZC12VI(0:91), ZOZOVI(0:91), ZC22VI(0:91), ZCL4VI(0:91)
REAL(KIND=JPRB) :: ZVICO2(KLON,0:KLEV), ZVICH4(KLON,0:KLEV), &
  & ZVIN2O(KLON,0:KLEV), ZVINO2(KLON,0:KLEV), ZVIC11(KLON,0:KLEV), &
  & ZVIC12(KLON,0:KLEV), ZVIOZO(KLON,0:KLEV), ZVIC22(KLON,0:KLEV), ZVICL4(KLON,0:KLEV)

INTEGER(KIND=JPIM) :: IL, INLA, JC, JK, JL

REAL(KIND=JPRB) :: ZDP, ZINT, ZSILAT, ZSIN

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RADGHG',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*         0.     SECURITY
!                 --------

!*         1.     LATITUDE INDEX WITHIN OZONE CLIMATOLOGY
!                 ---------------------------------------

ZSIN=PGEMU(KIDIA)
INLA=0
ZSILAT=-9999._JPRB
DO JL=64,1,-1
  IF (ZSIN <= RSINCL(JL+1).AND.ZSIN >= RSINCL(JL)) THEN
    INLA=JL
  ENDIF
ENDDO
IF (INLA == 0) THEN
  CALL ABOR1(' Problem with lat. interpolation in radozc!')
ENDIF
ZSILAT=(ZSIN-RSINCL(INLA))/(RSINCL(INLA+1)-RSINCL(INLA))

!     ------------------------------------------------------------------

!*         2.     LATITUDE INTERPOLATED FIELD
!                 ---------------------------

IF(INLA == 64 .OR. INLA == 1) THEN
  DO JC=0,91
    ZCO2VI(JC)=RCLCO2(INLA,JC)
    ZCH4VI(JC)=RCLCH4(INLA,JC)
    ZN2OVI(JC)=RCLN2O(INLA,JC)
    ZNO2VI(JC)=RCLNO2(INLA,JC)
    ZC11VI(JC)=RCLC11(INLA,JC)
    ZC12VI(JC)=RCLC12(INLA,JC)
    ZOZOVI(JC)=RCLOZO(INLA,JC)
    ZC22VI(JC)=RCLC22(INLA,JC)
    ZCL4VI(JC)=RCLCCL4(INLA,JC)
  ENDDO
ELSE
  DO JC=0,91
    ZCO2VI(JC)=RCLCO2(INLA,JC)+ZSILAT*(RCLCO2(INLA+1,JC)-RCLCO2(INLA,JC))
    ZCH4VI(JC)=RCLCH4(INLA,JC)+ZSILAT*(RCLCH4(INLA+1,JC)-RCLCH4(INLA,JC))
    ZN2OVI(JC)=RCLN2O(INLA,JC)+ZSILAT*(RCLN2O(INLA+1,JC)-RCLN2O(INLA,JC))
    ZNO2VI(JC)=RCLNO2(INLA,JC)+ZSILAT*(RCLNO2(INLA+1,JC)-RCLNO2(INLA,JC))
    ZC11VI(JC)=RCLC11(INLA,JC)+ZSILAT*(RCLC11(INLA+1,JC)-RCLC11(INLA,JC))
    ZC12VI(JC)=RCLC12(INLA,JC)+ZSILAT*(RCLC12(INLA+1,JC)-RCLC12(INLA,JC))
    ZOZOVI(JC)=RCLOZO(INLA,JC)+ZSILAT*(RCLOZO(INLA+1,JC)-RCLOZO(INLA,JC))
    ZC22VI(JC)=RCLC22(INLA,JC)+ZSILAT*(RCLC22(INLA+1,JC)-RCLC22(INLA,JC))
    ZCL4VI(JC)=RCLCCL4(INLA,JC)+ZSILAT*(RCLCCL4(INLA+1,JC)-RCLCCL4(INLA,JC))
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*    3.     REDISTRIBUTE THE VERTIC. INTEGR. CLIM. GHG ON THE MODEL GRID
!            ------------------------------------------------------------

DO JK=0,KLEV
  IL=KSHIFT
  DO JL=KIDIA,KFDIA,KRINT
    IL=IL+1
    DO JC=0,90
      IF( PAPRS(JL,JK) >= RCLPR(JC) .AND. PAPRS(JL,JK) < RCLPR(JC+1)) THEN
        ZINT=(PAPRS(JL,JK)-RCLPR(JC))/(RCLPR(JC+1)-RCLPR(JC)) 
        ZVICO2(IL,JK) = ZCO2VI(JC) + ZINT * (ZCO2VI(JC+1)-ZCO2VI(JC))
        ZVICH4(IL,JK) = ZCH4VI(JC) + ZINT * (ZCH4VI(JC+1)-ZCH4VI(JC))
        ZVIN2O(IL,JK) = ZN2OVI(JC) + ZINT * (ZN2OVI(JC+1)-ZN2OVI(JC))
        ZVINO2(IL,JK) = ZNO2VI(JC) + ZINT * (ZNO2VI(JC+1)-ZNO2VI(JC))
        ZVIC11(IL,JK) = ZC11VI(JC) + ZINT * (ZC11VI(JC+1)-ZC11VI(JC))
        ZVIC12(IL,JK) = ZC12VI(JC) + ZINT * (ZC12VI(JC+1)-ZC12VI(JC))
        ZVIOZO(IL,JK) = ZOZOVI(JC) + ZINT * (ZOZOVI(JC+1)-ZOZOVI(JC))
        ZVIC22(IL,JK) = ZC22VI(JC) + ZINT * (ZC22VI(JC+1)-ZC22VI(JC))
        ZVICL4(IL,JK) = ZCL4VI(JC) + ZINT * (ZCL4VI(JC+1)-ZCL4VI(JC))
      ENDIF
    ENDDO
  ENDDO
ENDDO

!     ------------------------------------------------------------------

!*    4.     COMPUTE THE MASS MIXING RATIO 
!            -----------------------------

DO JK=1,KLEV
  IL=KSHIFT
  DO JL=KIDIA,KFDIA,KRINT
    IL=IL+1
    ZDP=(PAPRS(JL,JK)-PAPRS(JL,JK-1))
    PCO2(IL,JK)=ZVICO2(IL,JK) / ZDP
    PCH4(IL,JK)=ZVICH4(IL,JK) / ZDP
    PN2O(IL,JK)=ZVIN2O(IL,JK) / ZDP
    PNO2(IL,JK)=ZVINO2(IL,JK) / ZDP
    PC11(IL,JK)=ZVIC11(IL,JK) / ZDP
    PC12(IL,JK)=ZVIC12(IL,JK) / ZDP
    POZO(IL,JK)=ZVIOZO(IL,JK) / ZDP
    PC22(IL,JK)=ZVIC22(IL,JK) / ZDP
    PCL4(IL,JK)=ZVICL4(IL,JK) / ZDP
  ENDDO
ENDDO

IF (NSTEP == 0) THEN
  WRITE(NULOUT,9001)
9001 FORMAT(1X,'Through RADGHG')
ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('RADGHG',1,ZHOOK_HANDLE)
END SUBROUTINE RADGHG
