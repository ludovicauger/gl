SUBROUTINE CUDUDVTL &
 & ( KIDIA,    KFDIA,    KLON,     KTDIA,    KLEV,&
 & KTOPM2,   KTYPE,    KCBOT,    LDCUM,    PAPH5,&
 & PUEN5,    PVEN5,    PMFU5,    PMFD5,&
 & PUU5,     PUD5,     PVU5,     PVD5,&
 & PTENU5,   PTENV5,&
 & PDMFEN5,  PDMFDE5,&
 & PAPH,&
 & PUEN,     PVEN,     PMFU,     PMFD,&
 & PUU,      PUD,      PVU,      PVD,&
 & PTENU,    PTENV  )  

!**** *CUDUDVTL* - UPDATES U AND V TENDENCIES,
!                  DOES GLOBAL DIAGNOSTIC OF DISSIPATION
!                  (Tangent linear)

!          J.F. MAHFOUF      E.C.M.W.F.     06/12/96

!          Adapted from 

!          M.TIEDTKE         E.C.M.W.F.     7/86 MODIF. 12/89

!**   INTERFACE.
!     ----------

!          *CUDUDVTL* IS CALLED FROM *CUMASTRNTL*

!     PARAMETER     DESCRIPTION                                   UNITS
!     ---------     -----------                                   -----
!     INPUT PARAMETERS (INTEGER):

!    *KIDIA*        START POINT
!    *KFDIA*        END POINT
!    *KLON*         NUMBER OF GRID POINTS PER PACKET
!    *KTDIA*        START OF THE VERTICAL LOOP
!    *KLEV*         NUMBER OF LEVELS
!    *KTYPE*        TYPE OF CONVECTION
!                       1 = PENETRATIVE CONVECTION
!                       2 = SHALLOW CONVECTION
!                       3 = MIDLEVEL CONVECTION
!    *KCBOT*        CLOUD BASE LEVEL

!    INPUT PARAMETERS (LOGICAL):

!    *LDCUM*        FLAG: .TRUE. FOR CONVECTIVE POINTS 

!    INPUT PARAMETERS (REAL):

!    *PAPH5*        PROVISIONAL PRESSURE ON HALF LEVELS        (Trajectory)  
!    *PUEN5*        PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)   (Trajectory)  
!    *PVEN5*        PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)   (Trajectory)  
!    *PMFU5*        MASSFLUX UPDRAFTS                          (Trajectory)  
!    *PMFD5*        MASSFLUX DOWNDRAFTS                        (Trajectory)  
!    *PUU5*         U-VELOCITY IN UPDRAFTS                     (Trajectory)  
!    *PUD5*         U-VELOCITY IN DOWNDRAFTS                   (Trajectory)  
!    *PVU5*         V-VELOCITY IN UPDRAFTS                     (Trajectory)  
!    *PVD5*         V-VELOCITY IN DOWNDRAFTS                   (Trajectory)  

!    *PAPH*         PROVISIONAL PRESSURE ON HALF LEVELS            PA
!    *PUEN*         PROVISIONAL ENVIRONMENT U-VELOCITY (T+1)       M/S
!    *PVEN*         PROVISIONAL ENVIRONMENT V-VELOCITY (T+1)       M/S
!    *PMFU*         MASSFLUX UPDRAFTS                             KG/(M2*S)
!    *PMFD*         MASSFLUX DOWNDRAFTS                           KG/(M2*S)
!    *PUU*          U-VELOCITY IN UPDRAFTS                         M/S
!    *PUD*          U-VELOCITY IN DOWNDRAFTS                       M/S
!    *PVU*          V-VELOCITY IN UPDRAFTS                         M/S
!    *PVD*          V-VELOCITY IN DOWNDRAFTS                       M/S

!    UPDATED PARAMETERS (REAL):

!    *PTENU5*       TENDENCY OF U-COMP. OF WIND                (Trajectory)  
!    *PTENV5*       TENDENCY OF V-COMP. OF WIND                (Trajectory)  

!    *PTENU*        TENDENCY OF U-COMP. OF WIND                    M/S2
!    *PTENV*        TENDENCY OF V-COMP. OF WIND                    M/S2

!          MODIFICATIONS
!          -------------
!             92-09-21 : Update to Cy44      J.-J. MORCRETTE
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCST   , ONLY : RG

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM)               :: KTDIA ! Argument NOT used
INTEGER(KIND=JPIM),INTENT(IN)    :: KTOPM2 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTYPE(KLON) 
INTEGER(KIND=JPIM),INTENT(IN)    :: KCBOT(KLON) 
LOGICAL           ,INTENT(INOUT) :: LDCUM(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH5(KLON,KLEV+1) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PMFD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVD5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENU5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENV5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFEN5(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDMFDE5(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PAPH(KLON,KLEV+1) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUEN(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVEN(KLON,KLEV) 
REAL(KIND=JPRB)                  :: PMFU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PMFD(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PUD(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVU(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)                  :: PVD(KLON,KLEV) ! Argument NOT used
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENU(KLON,KLEV) 
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PTENV(KLON,KLEV) 
REAL(KIND=JPRB) ::     ZMFUU5(KLON,KLEV),      ZMFDU5(KLON,KLEV),&
 & ZMFUV5(KLON,KLEV),      ZMFDV5(KLON,KLEV)  

REAL(KIND=JPRB) ::     ZMFUU(KLON,KLEV),       ZMFDU(KLON,KLEV),&
 & ZMFUV(KLON,KLEV),       ZMFDV(KLON,KLEV),&
 & ZDUDT(KLON,KLEV),       ZDVDT(KLON,KLEV)  

INTEGER(KIND=JPIM) :: IK, IKB, JK, jl

REAL(KIND=JPRB) :: ZDUDT5, ZDVDT5, ZZP5
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

!         MASS-FLUX APPROACH SWITCHED ON FOR DEEP CONVECTION ONLY
!         -------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('CUDUDVTL',0,ZHOOK_HANDLE)
do jl=kidia,kfdia
  if (ktype(jl) /= 1) ldcum(jl)=.false.
enddo

!*    1.0          CALCULATE FLUXES AND UPDATE U AND V TENDENCIES
!                  ----------------------------------------------

DO JK=KTOPM2,KLEV
  IK=JK-1
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      ZMFUU (JL,JK)=PMFU5(JL,JK)*(           -PUEN (JL,IK))
      ZMFUU5(JL,JK)=PMFU5(JL,JK)*(PUU5(JL,JK)-PUEN5(JL,IK))
      ZMFUV (JL,JK)=PMFU5(JL,JK)*(           -PVEN (JL,IK))
      ZMFUV5(JL,JK)=PMFU5(JL,JK)*(PVU5(JL,JK)-PVEN5(JL,IK))
      ZMFDU (JL,JK)=PMFD5(JL,JK)*(           -PUEN (JL,IK))
      ZMFDU5(JL,JK)=PMFD5(JL,JK)*(PUD5(JL,JK)-PUEN5(JL,IK))
      ZMFDV (JL,JK)=PMFD5(JL,JK)*(           -PVEN (JL,IK))
      ZMFDV5(JL,JK)=PMFD5(JL,JK)*(PVD5(JL,JK)-PVEN5(JL,IK))
    ENDIF
  ENDDO
ENDDO
DO JK=KTOPM2,KLEV
!DIR$ IVDEP
!OCL NOVREC
  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL).AND.JK > KCBOT(JL)) THEN
      IKB=KCBOT(JL)
      ZZP5=((PAPH5(JL,KLEV+1)-PAPH5(JL,JK))/(PAPH5(JL,KLEV+1)-PAPH5(JL,IKB)))
      IF(KTYPE(JL) == 3) THEN
        ZZP5=ZZP5**2
      ENDIF
      ZMFUU (JL,JK)=ZMFUU (JL,IKB)*ZZP5
      ZMFUU5(JL,JK)=ZMFUU5(JL,IKB)*ZZP5
      ZMFUV (JL,JK)=ZMFUV (JL,IKB)*ZZP5
      ZMFUV5(JL,JK)=ZMFUV5(JL,IKB)*ZZP5
      ZMFDU (JL,JK)=ZMFDU (JL,IKB)*ZZP5
      ZMFDU5(JL,JK)=ZMFDU5(JL,IKB)*ZZP5
      ZMFDV (JL,JK)=ZMFDV (JL,IKB)*ZZP5
      ZMFDV5(JL,JK)=ZMFDV5(JL,IKB)*ZZP5
    ENDIF
  ENDDO
ENDDO

DO JK=KTOPM2,KLEV

  IF(JK < KLEV) THEN
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZDUDT5=(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
         & (ZMFUU5(JL,JK+1)-ZMFUU5(JL,JK)+&
         & ZMFDU5(JL,JK+1)-ZMFDU5(JL,JK))  
        ZDVDT5=(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
         & (ZMFUV5(JL,JK+1)-ZMFUV5(JL,JK)+&
         & ZMFDV5(JL,JK+1)-ZMFDV5(JL,JK))  
        PTENU5(JL,JK)=PTENU5(JL,JK)+ZDUDT5
        PTENV5(JL,JK)=PTENV5(JL,JK)+ZDVDT5
      ENDIF
    ENDDO

  ELSE
    DO JL=KIDIA,KFDIA
      IF(LDCUM(JL)) THEN
        ZDUDT5=-(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
         & (ZMFUU5(JL,JK)+ZMFDU5(JL,JK))  
        ZDVDT5=-(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
         & (ZMFUV5(JL,JK)+ZMFDV5(JL,JK))  
        PTENU5(JL,JK)=PTENU5(JL,JK)+ZDUDT5
        PTENV5(JL,JK)=PTENV5(JL,JK)+ZDVDT5
      ENDIF
    ENDDO
  ENDIF

ENDDO

!      computation of the perturbed tendencies
!      ---------------------------------------

DO JK=KTOPM2,KLEV

  DO JL=KIDIA,KFDIA
    IF(LDCUM(JL)) THEN
      IKB=KCBOT(JL)-1
      IF(JK <= IKB) THEN
        ZDUDT(JL,JK) =(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
         & (ZMFUU (JL,JK+1)-ZMFUU (JL,JK)+&
         & ZMFDU (JL,JK+1)-ZMFDU (JL,JK)-&
         & (PDMFEN5(JL,JK)+PDMFDE5(JL,JK))*&
         & PUEN(JL,JK))  
        ZDVDT(JL,JK) =(RG/(PAPH5(JL,JK+1)-PAPH5(JL,JK)))*&
         & (ZMFUV (JL,JK+1)-ZMFUV (JL,JK)+&
         & ZMFDV (JL,JK+1)-ZMFDV (JL,JK)-&
         & (PDMFEN5(JL,JK)+PDMFDE5(JL,JK))*&
         & PVEN(JL,JK))  
        PTENU (JL,JK)=PTENU (JL,JK)+ZDUDT(JL,JK)
        PTENV (JL,JK)=PTENV (JL,JK)+ZDVDT(JL,JK)
      ELSE
        ZZP5=((PAPH5(JL,KLEV+1)-PAPH5(JL,JK))/&
         & (PAPH5(JL,KLEV+1)-PAPH5(JL,IKB)))  
        PTENU (JL,JK)=PTENU (JL,JK)+ZDUDT(JL,IKB)*ZZP5
        PTENV (JL,JK)=PTENV (JL,JK)+ZDVDT(JL,IKB)*ZZP5
      ENDIF
    ENDIF
  ENDDO

ENDDO

IF (LHOOK) CALL DR_HOOK('CUDUDVTL',1,ZHOOK_HANDLE)
END SUBROUTINE CUDUDVTL
