SUBROUTINE SUMISC_SPEC(YDGEOMETRY,KTESTCASE,PTEMP,PDIV,PVOR,PLNSP,POROG)

!     Purpose.
!     --------
!           Initialize spectral fields for idealized test cases

!        Explicit arguments :
!        --------------------


!     Author.
!     -------
!        S.Malardel *ECMWF*

!     Modifications.
!     --------------

USE GEOMETRY_MOD, ONLY : GEOMETRY
USE PARKIND1  , ONLY : JPIM, JPRB
USE YOMHOOK   , ONLY : LHOOK, DR_HOOK
USE YOMLUN    , ONLY : NULERR
USE YOMDYNCORE, ONLY : RDELTA_T, RHS_KAPPA, RPRESSURE_SCALE, NOISEVOR
IMPLICIT NONE

TYPE(GEOMETRY),     INTENT(IN)    :: YDGEOMETRY
INTEGER(KIND=JPIM), INTENT(IN)    :: KTESTCASE
REAL(KIND=JPRB) ,   INTENT(INOUT) :: PTEMP(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) ,   INTENT(INOUT) :: PDIV(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) ,   INTENT(INOUT) :: PVOR(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) ,   INTENT(INOUT) :: PLNSP(YDGEOMETRY%YRDIM%NSPEC2),POROG(YDGEOMETRY%YRDIM%NSPEC2)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JLEV, JWORD

!HS
REAL(KIND=JPRB) :: ZVP00
REAL(KIND=JPRB) :: ZPSP(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZTVERT(YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPRESHX(0:YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZPRS
REAL(KIND=JPRB) :: ZT(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZVORG(YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIMV%NFLEVG)
! noise generator
INTEGER(KIND=JPIM) :: im,ia,ic,iran,itop
!     ------------------------------------------------------------------

#include "abor1.intfb.h"

#include "reespe.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUMISC_SPEC',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, &
 & YDVAB=>YDGEOMETRY%YRVAB)
ASSOCIATE(NRESOL=>YDDIM%NRESOL, NSMAX=>YDDIM%NSMAX, NSPEC2=>YDDIM%NSPEC2, &
 & NFLEVG=>YDDIMV%NFLEVG, NFLEVL=>YDDIMV%NFLEVL, &
 & NGPTOT=>YDGEM%NGPTOT)

!==================================================================
! Case 71: Held-Suarez
!==================================================================
  !  HS initial temperature prescribed as if at the pole
  ! this was necessary for comparison with Eulag
IF (KTESTCASE == 71) THEN

  ZVP00 = 1.E5_JPRB
  ZPRESHX(0)=YDVAB%VAH(0)+YDVAB%VBH(0)*ZVP00
  DO JLEV=NFLEVG,1,-1
    ZPRESHX(JLEV-1)=YDVAB%VAH(JLEV-1)+YDVAB%VBH(JLEV-1)*ZVP00
    ZPRESHX(JLEV)=YDVAB%VAH(JLEV)+YDVAB%VBH(JLEV)*ZVP00
    ZPRS=0.5_JPRB*(ZPRESHX(JLEV)+ZPRESHX(JLEV-1))*RPRESSURE_SCALE
    ZTVERT(JLEV) = MAX ( 200._JPRB,&
     &(315._JPRB- RDELTA_T)* ZPRS**RHS_KAPPA )
  ENDDO

  DO JLEV=1,NFLEVG
    DO JWORD=1,NGPTOT
      ZT(JWORD,JLEV)= ZTVERT(JLEV)
    ENDDO
  ENDDO

! Prescribe surface pressure
! constant surface pressure
  ZVP00 = 1.E5_JPRB
  DO JWORD=1,NGPTOT
    ZPSP(JWORD) = LOG ( ZVP00 )
  ENDDO

!!!! From GP space to SP space
! spectral surface pressure
CALL REESPE(YDGEOMETRY,1,1,PLNSP,ZPSP)
! spectral temperature
CALL REESPE(YDGEOMETRY,NFLEVL,NFLEVG,PTEMP,ZT)
! DIV and OROG in spectral space
PDIV=0._JPRB
POROG=0._JPRB
! VORG in GP space
ZVORG=0._JPRB
IF (NOISEVOR == 1) THEN
    ! noise generator
    ! add some noise in vorticity
    im=86436
    ia=1093
    ic=18254
    iran=1   
    itop=30
    DO JLEV=1,NFLEVG
      DO JWORD=1,NGPTOT
        iran=mod(iran*ia+ic,im)
        ZVORG(JWORD,JLEV) = ZVORG(JWORD,JLEV) + 1.e-5*float(iran)/float(im)
      ENDDO
    ENDDO
ENDIF

  ! spectral
  CALL REESPE(YDGEOMETRY,NFLEVL,NFLEVG,PVOR,ZVORG)

ELSE
  WRITE(NULERR,'('' INVALID SETUP NTESTCASE FOR MISC FAMILY'')')
  CALL ABOR1(' INVALID SETUP NTESTCASE FOR MISC FAMILY')
ENDIF

!     ------------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUMISC_SPEC',1,ZHOOK_HANDLE)
END SUBROUTINE SUMISC_SPEC
