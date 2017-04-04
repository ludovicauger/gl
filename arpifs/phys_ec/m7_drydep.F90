SUBROUTINE M7_DRYDEP &
!---input
  &( YDEPHY,KIDIA , KFDIA, KLON  , KLEV , KTILES, &
  &  LDLAND, & 
  &  PAPH  , PCI  , PDENS , PFRTI, PFWMLT, PLSM , PSNS, &
  &  PTIA  , PTS  , PTSPHY, PWS1 , PWSMX , PXTM1, &
!-- in/output
  &  PFLXM7 &
  & )

!**** *M7_DRYDEP* -  ROUTINE FOR PARAMETRIZATION OF DRY DEPOSITION

!     PURPOSE.
!     --------
!        Dry deposition is (simply) represented by a modification of the 
!        instantaneous surface flux by what comes down from layer just 
!        above the surface

!**** *M7_DRYDEP* -  ROUTINE FOR PARAMETRIZATION OF DRY DEPOSITION

!     METHOD.
!     -------
!       Rewritten and adapted to ECMWF-IFS, JJMorcrette 20100115 
!       Originally from M7 *xt_drydep* and *xt_drydep_presc*
!
!     Authors:
!     --------
!        H. Feicher, MPI    2001/2002
!        P. Stier  , MPI    2001/2002 
 
!**   INTERFACE.
!     ----------
!        CALL *M7_DRYDEP* FROM *M7_EMI*.

! INPUTS:
! -------

! OUTPUTS:
! --------
! PFLXM7(KLON,nm7aer)    : SURFACE FLUX              (xx m-2)

!     EXTERNALS.
!     ----------
!          NONE

!     MODIFICATIONS.
!     -------------

!     SWITCHES.
!     --------

!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YO_AERO_M7,ONLY : NDRYD, NTRAC, NMODE, NM7AER, CPHAS, CTRAC
USE YOMCST   , ONLY : RG, RTT
USE YOEPHY   , ONLY : TEPHY

IMPLICIT NONE

#include "surf_inq.h"

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

!---input fields
TYPE(TEPHY)       ,INTENT(INOUT) :: YDEPHY
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA, KFDIA, KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KTILES 

LOGICAL           ,INTENT(IN)    :: LDLAND(KLON)

REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,0:KLEV), PDENS(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PCI(KLON) , PFRTI(KLON,KTILES), PFWMLT(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(KLON), PSNS(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTIA(KLON), PTS(KLON) , PWS1(KLON), PWSMX(KLON)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PXTM1(KLON,KLEV,NM7AER)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY

!---in/output fields
REAL(KIND=JPRB)   ,INTENT(INOUT) :: PFLXM7(KLON,NM7AER) 

!*       0.5  LOCAL VARIABLES
!        ---------------

INTEGER(KIND=JPIM) :: JL, JT

!LOGICAL :: LLPRINT

REAL(KIND=JPRB) :: ZCSNCRI, ZVDCOARSE, ZVDAITKEN, ZVD2ICE, ZVD4ICE, ZVD2NOF, ZVD4NOF &
  &              , ZVWC2, ZVW02, ZVWC4, ZVW04
REAL(KIND=JPRB) :: ZDZ(KLON), ZMAXVDRY(KLON), ZRAT(KLON), ZVDRD(KLON,2), ZVDRYDEP(KLON) &
  &              , ZDRYDEPFLX(KLON), ZWCAP, ZTFREEZSICE

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_DRYDEP',0,ZHOOK_HANDLE)

ZCSNCRI = 5.85036E-3_JPRB   ! m water equivalent critical snow depth
ZVDCOARSE = 0.01_JPRB       ! V-dep coarse mode [m s-1]
ZVDAITKEN = 0.01_JPRB       ! V-dep aitken mode [m s-1]

ZVWC2 = (0.8E-02_JPRB - 0.2E-02)/(1._JPRB - 0.9_JPRB)
ZVW02 = ZVWC2 - 0.8E-2_JPRB
ZVWC4 = (0.2E-02_JPRB - 0.025E-02)/(1._JPRB - 0.9_JPRB)
ZVW04 = ZVWC4 - 0.2E-2_JPRB

CALL SURF_INQ(YDEPHY%YSURF,PRWCAP=ZWCAP,PRTFREEZSICE=ZTFREEZSICE)

DO JL=KIDIA,KFDIA
  ZMAXVDRY(JL)=(PAPH(JL,KLEV)-PAPH(JL,KLEV-1))&
    &         /(RG*PDENS(JL,KLEV)*PTSPHY)
  ZRAT(JL)=PWS1(JL)/PWSMX(JL)
  ZDZ(JL) =(PAPH(JL,KLEV)-PAPH(JL,KLEV-1))/(RG*PDENS(JL,KLEV))
ENDDO

DO JL=KIDIA,KFDIA

  IF (.NOT.LDLAND(JL)) THEN

!-- over sea
     IF (PTIA(JL) >= (ZTFREEZSICE-0.01_JPRB)) THEN
!---- over sea-ice melting
       ZVD2ICE=0.8E-02_JPRB         ! SO2                 
       ZVD4ICE=0.2E-02_JPRB         ! others
     ELSE
!---- over sea-ice non melting
       ZVD2ICE=0.1E-02_JPRB         ! SO2                 
       ZVD4ICE=0.025E-02_JPRB       ! others
     ENDIF
     ZVDRD(JL,1)=(1._JPRB-PCI(JL))*1.0E-02_JPRB + PCI(JL)*ZVD2ICE
     ZVDRD(JL,2)=(1._JPRB-PCI(JL))*0.2E-02_JPRB + PCI(JL)*ZVD4ICE
  ELSE

!-- over land
!---- over snow
    IF (PSNS(JL) > ZCSNCRI ) THEN
      IF (PFWMLT(JL) > 0._JPRB) THEN
!------ over snow melting
        ZVD2NOF=0.8E-02_JPRB
        ZVD4NOF=0.2E-02_JPRB
      ELSE
!------ over snow non melting
        ZVD2NOF=0.1E-02_JPRB
        ZVD4NOF=0.025E-02_JPRB
      ENDIF
    ELSE
!-- soil
      IF (PTS(JL) <= RTT) THEN
!---- soil frozen
        ZVD2NOF=0.2E-02_JPRB
        ZVD4NOF=0.025E-02_JPRB
      ELSE
        IF (PFRTI(JL,3) > 0.5_JPRB .OR. PWS1(JL) > ZWCAP ) THEN
!---- soil saturated
          ZVD2NOF=0.8E-02_JPRB
          ZVD4NOF=0.2E-02_JPRB
        ELSE
!---- soil dry
          IF ( ZRAT(JL) < 0.9_JPRB) THEN
            ZVD2NOF=0.2E-02_JPRB
            ZVD4NOF=0.025E-02_JPRB
          ELSE
!----- soil partly wet
            ZVD2NOF=ZVWC2*ZRAT(JL)-ZVW02
            ZVD4NOF=ZVWC4*ZRAT(JL)-ZVW04
          ENDIF
        ENDIF
      ENDIF
!-- PDFRTI(..,6) is the fraction covered by snow-free high vegetation
    ENDIF
    ZVDRD(JL,1)=PFRTI(JL,6)*0.8E-02_JPRB+(1._JPRB-PFRTI(JL,6))*ZVD2NOF
    ZVDRD(JL,2)=PFRTI(JL,6)*0.2E-02_JPRB+(1._JPRB-PFRTI(JL,6))*ZVD4NOF
  ENDIF
  ZVDRD(JL,1)=MIN(ZVDRD(JL,1),ZMAXVDRY(JL))
  ZVDRD(JL,2)=MIN(ZVDRD(JL,2),ZMAXVDRY(JL))
ENDDO

DO JT=1,NTRAC
  IF (CPHAS(JT) == 'GAS' .AND. (CTRAC(JT) == 'SO2' .OR. CTRAC(JT) == 'SO4')) THEN
    ZVDRYDEP(KIDIA:KFDIA)=ZVDRD(KIDIA:KFDIA,1)

  ELSEIF (CPHAS(JT) == 'AMS' .OR. CPHAS(JT) == 'ANU') THEN
    IF (NMODE(JT) == 1) THEN
      ZVDRYDEP(KIDIA:KFDIA)=0._JPRB
    ELSEIF (NMODE(JT) == 2) THEN
      ZVDRYDEP(KIDIA:KFDIA)=ZVDAITKEN
    ELSEIF (NMODE(JT) == 4) THEN
      ZVDRYDEP(KIDIA:KFDIA)=ZVDRD(KIDIA:KFDIA,2)
    ELSEIF (NMODE(JT) == 4) THEN
      ZVDRYDEP(KIDIA:KFDIA)=ZVDCOARSE
    ELSEIF (NMODE(JT) == 5) THEN
      ZVDRYDEP(KIDIA:KFDIA)=ZVDAITKEN
    ELSEIF (NMODE(JT) == 6) THEN
      ZVDRYDEP(KIDIA:KFDIA)=ZVDRD(KIDIA:KFDIA,2)
    ELSEIF (NMODE(JT) == 7) THEN
      ZVDRYDEP(KIDIA:KFDIA)=ZVDCOARSE
    ENDIF
  ENDIF

  IF (NDRYD(JT) > 0) THEN
    DO JL=KIDIA,KFDIA
!-- security check to limit the velocity to twice the vertical grid velocity 
!     of the lowest model layer
      ZVDRYDEP(JL) = MIN(ZVDRYDEP(JL), 2._JPRB*ZDZ(JL)/PTSPHY)

!-- calculate the tracer flux to the surface equivalent to the deposition velocity
      ZDRYDEPFLX(JL)=PXTM1(JL,KLEV,JT)*PDENS(JL,KLEV)*ZVDRYDEP(JL)

!-- reduce the emission flux correspondingly
      PFLXM7(JL,JT) = PFLXM7(JL,JT) - ZDRYDEPFLX(JL)
    ENDDO
  ENDIF
ENDDO
                
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('M7_DRYDEP',1,ZHOOK_HANDLE)
END SUBROUTINE M7_DRYDEP
