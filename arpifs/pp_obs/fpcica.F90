SUBROUTINE FPCICA(KST,KEND,KPROMA,KLEV,KCAPETYPE,PTCLS,PRPCLS,PRHCLS,PT,PRP,&
 &PQV,PCAPE,PCIN)
!
! --------------------------------------------------------------
! **** *FPCICA* COMPUTE CAPE AND CIN.
! --------------------------------------------------------------
! SUBJECT:
!    ROUTINE COMPUTING CAPE AND CIN FOR SELECTED "TYPE" (PARCEL)  
!
! INTERFACE:
!    *CALL* *FPCICA*
!
! --------------------------------------------------------------
! -   INPUT ARGUMENTS
!     ---------------
!
! - DIMENSIONING
!
! KST      : FIRST INDEX OF LOOPS
! KEND     : LAST INDEX OF LOOPS
! KPROMA   : DEPTH OF THE VECTORIZATION ARRAYS
! KLEV     : END OF VERTICAL LOOP AND VERTICAL DIMENSION
!
! - VARIABLES
! KCAPETYPE: TYPE OF CAPE COMPUTATION
! PTCLS    : CLS TEMPERATURE (K)
! PRPCLS   : CLS PRESSURE (PA)
! PRHCLS   : CLS RELATIVE HUMIDITY (NO DIM)
! PT       : TEMPERATURE (K)
! PRP      : PRESSURE (PA)
! PQV      : WATER VAPOUR SPECIFIC HUMIDITY (NO DIM)
!
! --------------------------------------------------------------
! -   OUTPUT ARGUMENTS
!     ---------------
! - VARIABLES
! PCAPE    : CAPE - CONVECTIVE AVAILABLE POTENTIAL ENERGY (J/KG)
!                   (POTENTIALLY AVAILABLE CONVECTIVE KINETIC ENERGY)
! PCIN     : CIN - CONVECTIVE INHIBITION (J/KG)
!
! --------------------------------------------------------------
! -   IMPLICITE ARGUMENTS
!     -------------------
! YOMCAPE
! --------------------------------------------------------------
! EXTERNALS:
!
! METHOD:
!   different types of CAPE and CIN are calculated:
!    - CAPE for the parcel at the lowest model level
!    - CAPE for the most unstable parcel
!            CAPEs are calculated for the parcels released from
!            all model levels in the layer (depth=GCAPEPSD) above
!            the ground.
!            The highest value of CAPE is taken.
!    - CAPE for the CLS parcel 
!
!
! AUTEUR/AUTHOR:   2001-03, N. PRISTOV
!
! MODIFICATIONS:
! --------------------------------------------------------------
!
#include "tsmbkind.h"

USE YOMPHY   , ONLY : LNEIGE
USE YOMCST   , ONLY : RV       ,RCPD     ,RCPV     ,RETV     ,&
            &RCW      ,RCS      ,RLVTT    ,RLSTT    ,RTT      ,&
            &RALPW    ,RBETW    ,RGAMW    ,RALPS    ,RBETS    ,&
            &RGAMS    ,RALPD    ,RBETD    ,RGAMD
USE YOMCAPE  , ONLY : GCAPEPSD

IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KST,KEND,KPROMA,KLEV,KCAPETYPE
REAL_B, INTENT(IN)    :: PQV(KPROMA,KLEV), PT(KPROMA,KLEV), PRP(KPROMA,KLEV)
REAL_B, INTENT(IN)    :: PTCLS(KPROMA), PRHCLS(KPROMA), PRPCLS(KPROMA)
REAL_B, INTENT(OUT)   :: PCIN(KPROMA), PCAPE(KPROMA)

!    LOCAL INTEGER SCALARS
INTEGER_M:: JLON,JLEV,ILEV,IMAX(1),IL(KPROMA)
!    LOCAL REAL SCALARS
REAL_B:: ZDELTA, ZEW
!    LOCAL REAL ARRAYS
REAL_B:: ZT(KPROMA,KLEV+1)
REAL_B:: ZP(KPROMA,KLEV+1)
REAL_B:: ZQV(KPROMA,KLEV+1)
REAL_B:: ZCAPE(KPROMA,KLEV),ZCIN(KPROMA,KLEV)
!---------

#include "fcttrm.h"
!
!-------------------------------------------------
! INITIALIZE TO ZERO.
!-------------------------------------------------
!
PCAPE(KST:KEND)=_ZERO_
PCIN(KST:KEND)=_ZERO_
ZCAPE(KST:KEND,1:KLEV)=_ZERO_
ZCIN(KST:KEND,1:KLEV)=_ZERO_



IF (KCAPETYPE == 1) THEN
!    - CAPE for the parcel at the lowest model level
!
  CALL FPCINCAPE(KST,KEND,KPROMA,KLEV,KLEV,PT,PRP,PQV,PCAPE,PCIN)

ELSEIF (KCAPETYPE == 2) THEN
!    - CAPE for the most unstable parcel
!
! for how many levels CAPE should be computed
  ILEV=1
  IL=1
  DO JLEV=KLEV,1,-1
    DO JLON=KST,KEND
      IL(JLON)=MAX(IL(JLON),JLEV*SIGN(1,-NINT(GCAPEPSD-PRP(JLON,KLEV)&
      &+PRP(JLON,JLEV))))
    ENDDO
  ENDDO
  ILEV=MINVAL(IL)+1
  DO JLEV=KLEV,ILEV,-1
    CALL FPCINCAPE(KST,KEND,KPROMA,KLEV,JLEV,PT,PRP,PQV,&
    &ZCAPE(:,JLEV),ZCIN(:,JLEV))
    DO JLON=KST,KEND
      ZCAPE(JLON,JLEV)=ZCAPE(JLON,JLEV)*MAX(_ZERO_,&
      &SIGN(_ONE_,GCAPEPSD-PRP(JLON,KLEV)+PRP(JLON,JLEV)))
    ENDDO
  ENDDO
  DO JLON=KST,KEND
    IMAX=MAXLOC(ZCAPE(JLON,ILEV:KLEV))+ILEV-1
    PCAPE(JLON)=ZCAPE(JLON,IMAX(1))
    PCIN(JLON)=ZCIN(JLON,IMAX(1))
  ENDDO

ELSEIF (KCAPETYPE == 3) THEN
!    - CAPE for the CLS parcel 
!
  ILEV=KLEV+1
  DO JLON=KST,KEND
    ZP(JLON,ILEV)=PRPCLS(JLON)
    ZT(JLON,ILEV)=PTCLS(JLON)
    IF (LNEIGE) THEN
      ZDELTA=MAX(_ZERO_,SIGN(_ONE_,RTT-PTCLS(JLON)))
    ELSE
      ZDELTA=_ZERO_
    ENDIF
    ZEW= FOEW (PTCLS(JLON),ZDELTA)
    ZQV(JLON,ILEV)=ZEW*PRHCLS(JLON) &
        & /((RETV+_ONE_)*PRPCLS(JLON)-RETV*ZEW*PRHCLS(JLON))
  ENDDO
  DO JLEV=1,KLEV
    DO JLON=KST,KEND
      ZP(JLON,JLEV)=PRP(JLON,JLEV)
      ZT(JLON,JLEV)=PT(JLON,JLEV)
      ZQV(JLON,JLEV)=PQV(JLON,JLEV)
    ENDDO
  ENDDO
  CALL FPCINCAPE(KST,KEND,KPROMA,ILEV,ILEV,ZT,ZP,ZQV,PCAPE,PCIN)
ENDIF

RETURN
END SUBROUTINE FPCICA

