SUBROUTINE AER_RAD &
 & ( YDEAERSNK,YDEAERSRC,YGFL,KIDIA  , KFDIA  , KLON   , KTDIA, KLEV , KACTAERO, KNWAVL, KTWAVL, KSTART, KSTEP, &
 &   PAP    , PAPH   , PQ     , PT   , PAERO, &
 &   PTAUAER, POMGAER, PASYAER &
 & )

!*** * AER_RAD* - COMPUTATION OF AEROSOL OPTICAL THICKNESSES FOR RADIATION

!**   INTERFACE.
!     ----------
!          *AER_RAD* IS CALLED FROM *CALLPAR*.

!     AUTHOR.
!     -------
!        JEAN-JACQUES MORCRETTE  *ECMWF*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 2008-05-27

!     PURPOSE.
!     --------
!     - computes absorption optical thicknesses at 550 nm for the 6 aerosol
!       types recognized by the UV-radiation processor. 
!-----------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCST   , ONLY : RG
USE YOEAEROP , ONLY : ALF_SU, ALF_OM, ALF_DD, ALF_SS, ALF_BC &
                  & , ASY_SU, ASY_OM, ASY_DD, ASY_SS, ASY_BC &
                  & , OMG_SU, OMG_OM, OMG_DD, OMG_SS, OMG_BC
USE YOEAERSNK, ONLY : TEAERSNK
USE YOEAERSRC, ONLY : TEAERSRC
USE YOM_YGFL , ONLY : TYPE_GFLD
USE YOEPHLI  , ONLY : YREPHLI

IMPLICIT NONE

!-----------------------------------------------------------------------

!*       0.1   ARGUMENTS
!              ---------

TYPE(TEAERSNK)    ,INTENT(INOUT):: YDEAERSNK
TYPE(TEAERSRC)    ,INTENT(INOUT):: YDEAERSRC
TYPE(TYPE_GFLD)   ,INTENT(INOUT):: YGFL
INTEGER(KIND=JPIM),INTENT(IN)  :: KLON 
INTEGER(KIND=JPIM),INTENT(IN)  :: KIDIA 
INTEGER(KIND=JPIM),INTENT(IN)  :: KFDIA
INTEGER(KIND=JPIM),INTENT(IN)  :: KTDIA 
INTEGER(KIND=JPIM),INTENT(IN)  :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)  :: KACTAERO
INTEGER(KIND=JPIM),INTENT(IN)  :: KSTART, KSTEP
INTEGER(KIND=JPIM),INTENT(IN)  :: KNWAVL, KTWAVL(19)

REAL(KIND=JPRB)   ,INTENT(IN)  :: PAP(KLON,KLEV), PAPH(KLON,0:KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PQ(KLON,KLEV) , PT(KLON,KLEV)
REAL(KIND=JPRB)   ,INTENT(IN)  :: PAERO(KLON,KLEV,YGFL%NAERO)

REAL(KIND=JPRB)   ,INTENT(OUT) :: PTAUAER(KLON,6,KLEV), POMGAER(KLON,6,KLEV), PASYAER(KLON,6,KLEV)


!*       0.5   LOCAL VARIABLES
!              ---------------

INTEGER(KIND=JPIM) :: IAER, IBIN, ICAER, IFLAG, ITAER, ITYP, IWAVL, IAE6
INTEGER(KIND=JPIM) :: JAER, JK, JL, JTAB, JAE6
INTEGER(KIND=JPIM) :: INAER(15), IRH(KLON,KLEV)
REAL(KIND=JPRB) :: ZALF(KACTAERO), &
  & ZASY(KACTAERO), ZOMG(KACTAERO), ZQSAT(KLON,KLEV), ZRHCL(KLON,KLEV)
REAL(KIND=JPRB) :: ZAERMSS(KLON,KLEV,KACTAERO), ZAERTAU(KLON,KLEV,KACTAERO), &
  & ZAEROMG(KLON,KLEV,KACTAERO), ZAERASY(KLON,KLEV,KACTAERO)
REAL(KIND=JPRB) :: ZEPSTAU

LOGICAL :: LLPHYLIN
!-----------------------------------------------------------------------

#include "satur.intfb.h"

REAL(KIND=JPRB) :: ZHOOK_HANDLE
!-----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('AER_RAD',0,ZHOOK_HANDLE)
ASSOCIATE(NAERO=>YGFL%NAERO, &
 & RRHTAB=>YDEAERSNK%RRHTAB, &
 & NMAXTAER=>YDEAERSRC%NMAXTAER, NTYPAER=>YDEAERSRC%NTYPAER)

ZEPSTAU=1.E-20_JPRB

LLPHYLIN = YREPHLI%LPHYLIN

!-- units:
!   ------
! ZALF is the extinction coefficient           m2 g-1
! PAERO is the aerosol mass mixing ratio      kg kg-1 

ICAER=0
DO JAER=1,NMAXTAER
  IF (NTYPAER(JAER) /= 0) THEN
    ITAER=NTYPAER(JAER)
    DO IAER=1,ITAER
      ICAER=ICAER+1
      INAER(ICAER)=JAER*10+IAER
    ENDDO
  ENDIF
ENDDO

IRH(KIDIA:KFDIA,1:KLEV)=1
PTAUAER(KIDIA:KFDIA,1:6,1:KLEV)=0._JPRB
POMGAER(KIDIA:KFDIA,1:6,1:KLEV)=0._JPRB
PASYAER(KIDIA:KFDIA,1:6,1:KLEV)=0._JPRB

IFLAG=2
CALL SATUR (KIDIA, KFDIA, KLON  , KTDIA , KLEV, LLPHYLIN, &
  & PAP  , PT    , ZQSAT, IFLAG)  

!-- define RH index from "clear-sky" (not yet!) relative humidity
DO JK=1,KLEV
  DO JL=KIDIA,KFDIA
    ZRHCL(JL,JK)= PQ(JL,JK) / ZQSAT(JL,JK)
    DO JTAB=1,12
      IF (ZRHCL(JL,JK)*100._JPRB > RRHTAB(JTAB)) THEN
        IRH(JL,JK)=JTAB
      ENDIF
    ENDDO
  ENDDO
ENDDO

!-- mass of aerosols in each layer

DO JAER=1,KACTAERO
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      ZAERMSS(JL,JK,JAER) = MAX(ZEPSTAU, PAERO(JL,JK,JAER))*(PAPH(JL,JK)-PAPH(JL,JK-1))/RG 
    ENDDO
  ENDDO
ENDDO
      
!-- IWAVL = 9 corresponds to the reference wavelength (0.55 um) for this way of handling 
!  radiation transfer for aerosols
  IWAVL=9

  DO JAER=1,KACTAERO
    ITYP=INAER(JAER)/10
    IBIN=INAER(JAER)-ITYP*10

    IF (ITYP <= 5) THEN
      IAE6 = ITYP
    ELSEIF (ITYP == 6) THEN
      IAE6 = 4
    ELSEIF (ITYP >= 7) THEN
      IAE6 = 6
    ENDIF

!-- ITYP is the aerosol type 1:SS,   2:DD,   3:OM    4:BC,   5:SU,   6:vFA,   7:vSU,   8=undef,
!   IBIN is the bin index: 1-3:SS, 1-3:DD,   2:OM,   2:BC,   2:SU,   1:vFA,   2:vSU,   1=undef,
!   N.B.: extinction coefficients are in m2 g-1

    DO JK=1,KLEV
      DO JL=KIDIA,KFDIA
        IF (ITYP == 1) THEN
          ZALF(JAER)=ALF_SS(IRH(JL,JK),IWAVL,IBIN)
          ZOMG(JAER)=OMG_SS(IRH(JL,JK),IWAVL,IBIN)
          ZASY(JAER)=ASY_SS(IRH(JL,JK),IWAVL,IBIN)
        ELSEIF (ITYP == 2) THEN
          ZALF(JAER)=ALF_DD(IBIN,IWAVL)
          ZOMG(JAER)=OMG_DD(IBIN,IWAVL)
          ZASY(JAER)=ASY_DD(IBIN,IWAVL)
        ELSEIF (ITYP == 3) THEN
          ZALF(JAER)=ALF_OM(IRH(JL,JK),IWAVL)
          ZOMG(JAER)=OMG_OM(IRH(JL,JK),IWAVL)
          ZASY(JAER)=ASY_OM(IRH(JL,JK),IWAVL)
        ELSEIF (ITYP == 4 .OR. ITYP == 6) THEN   ! tropospheric BC 4 or volcanic-related ash 6
          ZALF(JAER)=ALF_BC(IWAVL)
          ZOMG(JAER)=OMG_BC(IWAVL)
          ZASY(JAER)=ASY_BC(IWAVL)
        ELSEIF (ITYP == 5 .OR. ITYP == 7) THEN   ! tropospheric 5 or volcanic-related 7 SO4
          IF (ITYP == 5 .AND. IBIN ==2) THEN
            ZALF(JAER)=0._JPRB
            ZOMG(JAER)=0._JPRB
            ZASY(JAER)=0._JPRB
          ELSE
            ZALF(JAER)=ALF_SU(IRH(JL,JK),IWAVL)
            ZOMG(JAER)=OMG_SU(IRH(JL,JK),IWAVL)
            ZASY(JAER)=ASY_SU(IRH(JL,JK),IWAVL)
          ENDIF
        ELSEIF (ITYP == 8) THEN                            ! not defined at present
          ZALF(JAER)=0._JPRB
          ZOMG(JAER)=0._JPRB
          ZASY(JAER)=0._JPRB
        ENDIF

!- ZAERTAU (ND = g m-2 * m2 g-1)
        ZAERTAU(JL,JK,JAER) = ZAERMSS(JL,JK,JAER) * 1.E+03_JPRB * ZALF(JAER)
        ZAEROMG(JL,JK,JAER) = ZAERTAU(JL,JK,JAER)*ZOMG(JAER)
        ZAERASY(JL,JK,JAER) = ZAEROMG(JL,JK,JAER)*ZASY(JAER)
      ENDDO
    ENDDO
!--end loop on JK
  ENDDO
!--end loop on JAER

!-- total optical thickness per aerosol type: as sum over all individual components
  DO JAER=1,KACTAERO
    ITYP=INAER(JAER)/10
    IBIN=INAER(JAER)-ITYP*10
    IF (ITYP <= 5) THEN
      IAE6 = ITYP
    ELSEIF (ITYP == 6) THEN
      IAE6 = 4
    ELSEIF (ITYP >= 7) THEN
      IAE6 = 6
    ENDIF

  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      PTAUAER(JL,IAE6,JK)=PTAUAER(JL,IAE6,JK)+ZAERTAU(JL,JK,JAER)
      POMGAER(JL,IAE6,JK)=POMGAER(JL,IAE6,JK)+ZAEROMG(JL,JK,JAER)
      PASYAER(JL,IAE6,JK)=PASYAER(JL,IAE6,JK)+ZAERASY(JL,JK,JAER)
    ENDDO
  ENDDO
ENDDO

DO JAE6=1,6
  DO JK=1,KLEV
    DO JL=KIDIA,KFDIA
      IF( PTAUAER(JL,JAE6,JK) > 0._JPRB .AND. POMGAER(JL,JAE6,JK) > 0._JPRB) THEN
        PASYAER(JL,JAE6,JK)=PASYAER(JL,JAE6,JK)/POMGAER(JL,JAE6,JK)
        POMGAER(JL,JAE6,JK)=POMGAER(JL,JAE6,JK)/PTAUAER(JL,JAE6,JK)
      ELSE
        PASYAER(JL,JAE6,JK)=0._JPRB
        POMGAER(JL,JAE6,JK)=0._JPRB
        PTAUAER(JL,JAE6,JK)=0._JPRB
      ENDIF
    ENDDO

  ENDDO
ENDDO

9002 FORMAT(1X,'just about to come out of AER_RAD')
!-----------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('AER_RAD',1,ZHOOK_HANDLE)
END SUBROUTINE AER_RAD
