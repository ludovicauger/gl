SUBROUTINE AER_DRYDEP &
!---inputs
 & ( KIDIA  , KFDIA , KLON  , KLEV  , KDRYDP, KSTEP , &
 &   PAERO  , PCI   , PFAERI, PAPH  , &
 &   PDP    , PGEOH , PLSM  , PRHO  , PTAERI, PTSPHY, &
!-- outputs
 &   PFAERO , PTAERO, PFDRYD  &
 & )


!**** *AER_DRYDEP* -  ROUTINE FOR PARAMETRIZATION OF DRY DEPOSITION

!      Jean-Jacques Morcrette 
!      following O.Boucher's formulation for LMD-Z

!      Dry deposition is (simply) represented by a modification of the 
!      instantaneous surface flux by what comes down from layer just 
!      above the surface

!**   INTERFACE.
!     ----------
!          *AER_DRYDEP* IS CALLED FROM *CALLPAR*.

! INPUTS:
! -------
! PFAERI(KLON,KDRYDP)      : INPUT SURFACE FLUX        (xx m-2)
! PTAERI(KLON,KLEV,KDRYDP) : INPUT TENDENCIES          (xx kg s-1)

! OUTPUTS:
! --------
! PFAERO(KLON,KDRYDP)      : SURFACE FLUX              (xx m-2)
! PTAERO(KLON,KLEV,KDRYDP) : UPDATED TENDENCIES        (xx kg s-1)
! PFDRYD(KLON)             : DIAGNOSTIC DRY DEPOSITION AT THE SURFACE (xx m-2)

!     EXTERNALS.
!     ----------
!          NONE

!     MODIFICATIONS.
!     -------------
!          JJMorcrette 20110725 maximum deposition speed

!     SWITCHES.
!     --------

!     MODEL PARAMETERS
!     ----------------

!-----------------------------------------------------------------------
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOEAERATM, ONLY : YREAERATM
USE YOEAERSNK, ONLY : YREAERSNK
USE YOMCST   , ONLY : RG
USE YOMLUN   , ONLY : NULOUT

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1  ARGUMENTS
!             ---------

!---input fields
INTEGER(KIND=JPIM),INTENT(IN)    :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KFDIA 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM),INTENT(IN)    :: KDRYDP 
INTEGER(KIND=JPIM),INTENT(IN)    :: KSTEP 

REAL(KIND=JPRB)   ,INTENT(IN)    :: PLSM(KLON), PCI(KLON) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAERO(KLON,KLEV,KDRYDP), PTAERI(KLON,KLEV,KDRYDP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PAPH(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PDP(KLON,KLEV), PGEOH(KLON,0:KLEV), PRHO(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFAERI(KLON,KDRYDP)
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTSPHY 

!---output fields
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFAERO(KLON,KDRYDP)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PTAERO(KLON,KLEV,KDRYDP)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PFDRYD(KLON,KDRYDP)

INTEGER(KIND=JPIM) :: JL, JAER
REAL(KIND=JPRB) :: ZAERO, ZFROC, ZOCEA, ZLAND, ZLICE, ZSICE, ZRHO
REAL(KIND=JPRB) :: Z1RG , Z1TSPHY, ZHGT, ZALPHA, ZAERI
REAL(KIND=JPRB) :: ZVDEP(KDRYDP)

REAL(KIND=JPRB) :: ZMAXVDRY(KLON), ZDZ(KLON)

LOGICAL :: LLPRINT


REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_DRYDEP',0,ZHOOK_HANDLE)
ASSOCIATE(NDRYDEP=>YREAERATM%NDRYDEP, &
 & RVDPLIC=>YREAERSNK%RVDPLIC, RVDPLND=>YREAERSNK%RVDPLND, &
 & RVDPOCE=>YREAERSNK%RVDPOCE, RVDPSIC=>YREAERSNK%RVDPSIC)

!- PFAERI   in unit of xx m-2 s-1 (surface flux)
!- PFAERO    in unit of xx m-2 s-1 (surface flux)
!- N.B. Surface emission fluxes are negative upward, so contribution of 
!  dry deposition is to make the surface flux less negative 

LLPRINT=.FALSE.
!DO JL=1,NSTPDBG
!  IF (KSTEP == KSTPDBG(JL)) THEN
!    LLPRINT=.TRUE.
!  ENDIF
!ENDDO

Z1RG   = 1.0_JPRB/RG
Z1TSPHY= 1.0_JPRB/PTSPHY
PTAERO(KIDIA:KFDIA,1:KLEV,1:KDRYDP)=PTAERI(KIDIA:KFDIA,1:KLEV,1:KDRYDP)

DO JL=KIDIA,KFDIA
  ZDZ(JL)=(PAPH(JL,KLEV)-PAPH(JL,KLEV-1)) / (RG*PRHO(JL,KLEV))  
  ZMAXVDRY(JL)= ZDZ(JL) / PTSPHY
ENDDO

DO JAER=1,KDRYDP
  DO JL=KIDIA,KFDIA
    ZAERO = PAERO(JL,KLEV,JAER) + PTSPHY * PTAERI(JL,KLEV,JAER)

    ZLAND= PLSM(JL)
    ZOCEA= 1._JPRB-PLSM(JL)
    ZFROC= ZOCEA*(1._JPRB-PCI(JL))
    ZSICE= ZOCEA*PCI(JL)
    ZLICE= 0._JPRB
    ZRHO = PRHO(JL,KLEV)

    ZVDEP(JAER)= ZLAND * RVDPLND(JAER) + ZFROC * RVDPOCE(JAER) + &
      &    ZSICE * RVDPSIC(JAER) + ZLICE * RVDPLIC(JAER)
    ZVDEP(JAER)= MIN(ZVDEP(JAER),ZMAXVDRY(JL))

! RVDPxxx (from su_aerp, derived from LMDZ in m s-1)
!   formula is consistent: (xx m-2 s-1) - (m s-1) * (xx kg-1) * (kg m-3)
!   PFAERO is then in xx m-2 s-1

    IF (NDRYDEP == 1) THEN

!-- only the surface flux is diminished of the equivalent effect of the dry deposition
!   but the vertical distribution of tendencies is untouched 

      PFAERO(JL,JAER)=PFAERI(JL,JAER) &
        & + ZVDEP(JAER) * ZAERO * ZRHO
      PFDRYD(JL,JAER)=0._JPRB

    ELSE

!-- Alternate formulation
!    using the analytical solution (Flemming et al., 2011, D_GRG_4.6)
!   The tendency in the lowest layer is modified, but the surface flux remains 
!    untouched. 

      ZHGT= PGEOH(JL,KLEV-1) * Z1RG
      ZALPHA= PTSPHY* ZVDEP(JAER)/ZHGT
!-- using Euler forward
!      ZAERI = ZAERO * (1.0_JPRB - ZALPHA)
!-- using Euler backward
!      ZAERI = ZAERO * (1.0_JPRB + ZALPHA)
!-- using Euler centered
!      ZAERI = ZAERO * ((1.0_JPRB - ZALPHA)/(1.0_JPRB + ZALPHA))
!-- using the analytical solution (Flemming et al., 2011, D_GRG_4.6)
      ZAERI = ZAERO * EXP(-1.0_JPRB * ZALPHA)
      PTAERO(JL,KLEV,JAER)= PTAERI(JL,KLEV,JAER) &
       &                  + (ZAERI-PAERO(JL,KLEV,JAER)) * Z1TSPHY
      PFDRYD(JL,JAER)= (ZAERO - ZAERI)*Z1TSPHY * PDP(JL,KLEV) * Z1RG
      PFAERO(JL,JAER)= PFAERI(JL,JAER)
    ENDIF

  ENDDO
ENDDO
IF (LLPRINT) THEN
  WRITE(UNIT=NULOUT,FMT='(1x,''DRYDEP'',I5,9E12.5)') KSTEP,PRHO(KIDIA,KLEV),&
    & (PFAERI(KIDIA,JAER),PFAERO(KIDIA,JAER),ZVDEP(JAER),PAERO(KIDIA,KLEV,JAER),JAER=3,KDRYDP,3)
ENDIF

!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AER_DRYDEP',1,ZHOOK_HANDLE)
END SUBROUTINE AER_DRYDEP
