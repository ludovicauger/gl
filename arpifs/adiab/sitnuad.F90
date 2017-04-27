SUBROUTINE SITNUAD(YDGEOMETRY,YDDYN,KLEV,KLON,PD,PT,PSP,KNLON)

!**** *SITNUAD*   - Continuity equation for semi-implicit.ADJOINT

!     Purpose.
!     --------
!           Evaluate operators Tau and Nu in semi-implicit.

!**   Interface.
!     ----------
!        *CALL* *SITNUAD(...)

!        Explicit arguments :
!        --------------------
!        KLEV   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE SAME LEVEL
!        KLON   : DISTANCE IN MEMORY BETWEEN VALUES OF THE DIVERGENCE
!                OR TEMPERATURE AT THE VERTICAL

!           TYPICAL VALUES ARE  NDLSUR,1  FOR GRID POINT ARRAY
!                               1,NFLSUR  FOR SPECTRAL ARRAY

!        PD    : DIVERGENCE
!        PT    : TEMPERATURE
!        PSP   : LOG(SURFACE PRESSURE)
!        KNLON : NUMBER OF VERTICAL COLUMNS TREATED

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Jean-Noel THEPAUT METEO FRANCE/EERM/CRMD
!      Original :  89-12-12

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      K. Yessad (Sep 2008): update comments + cleanings.
!      O. Marsden(Apr 2017): pass full geometry rather than just vertical, for consistency with SITNU
!     ------------------------------------------------------------------

USE GEOMETRY_MOD, ONLY : GEOMETRY
USE YOMDIMV     , ONLY : TDIMV
USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
USE YOMCST      , ONLY : RKAPPA
USE YOMDYN      , ONLY : TDYN
USE YOMCVER     , ONLY : LVERTFE

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)      , INTENT(IN)    :: YDGEOMETRY 
TYPE(TDYN)          , INTENT(IN)    :: YDDYN
INTEGER(KIND=JPIM)  , INTENT(IN)    :: KLEV 
INTEGER(KIND=JPIM)  , INTENT(IN)    :: KLON 
INTEGER(KIND=JPIM)  , INTENT(IN)    :: KNLON 
REAL(KIND=JPRB)     , INTENT(INOUT) :: PD(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)     , INTENT(INOUT) :: PT(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON) 
REAL(KIND=JPRB)     , INTENT(INOUT) :: PSP(KNLON) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSDIV(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG), ZOUT(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG)

INTEGER(KIND=JPIM) :: IDT, JLEV, JLON
REAL(KIND=JPRB) :: ZREC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "verintad.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SITNUAD',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG, &
 & SIALPH=>YDDYN%SIALPH, SIDELP=>YDDYN%SIDELP, SILNPR=>YDDYN%SILNPR, &
 & SIRDEL=>YDDYN%SIRDEL, SIRPRN=>YDDYN%SIRPRN, SITLAF=>YDDYN%SITLAF, &
 & SITR=>YDDYN%SITR)
!     ------------------------------------------------------------------

!*       2.    COMPUTES SURFACE PRESSURE.
!              --------------------------

DO JLON=1,KNLON
  IF(LVERTFE) THEN
    ZOUT(JLON,NFLEVG)=SIRPRN*PSP(JLON)
  ELSE
    ZSDIV(JLON,NFLEVG)=SIRPRN*PSP(JLON)
  ENDIF
  PSP(JLON)=0.0_JPRB
ENDDO
!     ------------------------------------------------------------------

!*       1.    SUM DIVERGENCE.
!              ---------------

IF(LVERTFE) THEN

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT,ZREC)
  DO JLEV=1,NFLEVG
    ZREC=1.0_JPRB/SITLAF(JLEV)
!$OMP DO
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZOUT(JLON,JLEV-1)=RKAPPA*SITR*PT(IDT)*ZREC
    ENDDO
!$OMP END DO
  ENDDO
!$OMP END PARALLEL
  CALL VERINTAD(KNLON,1,KNLON,NFLEVG,ZSDIV(1,1),ZOUT,0,YDGEOMETRY%YRVERT_GEOM%YRVFE)
!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
  DO JLEV=1,NFLEVG
!$OMP DO
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PD(IDT)=PD(IDT)+ZSDIV(JLON,JLEV)*SIDELP(JLEV)*YDGEOMETRY%YRVERT_GEOM%YRVETA%VFE_RDETAH(JLEV)
      PT(IDT)=0.0_JPRB
    ENDDO
!$OMP END DO
  ENDDO
!$OMP END PARALLEL

ELSE

!$OMP PARALLEL PRIVATE(JLEV,JLON,IDT)
  DO JLEV=NFLEVG,1,-1
!OCL NOVREC
!$OMP DO
    DO JLON=1,KNLON
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      PD(IDT)=PD(IDT)+RKAPPA*SITR*SIALPH(JLEV)*PT(IDT)&
       & +SIDELP(JLEV)*ZSDIV(JLON,JLEV)  
      ZSDIV(JLON,JLEV-1)=RKAPPA*SITR*&
       & SIRDEL(JLEV)*SILNPR(JLEV)*PT(IDT)&
       & +ZSDIV(JLON,JLEV)  
      PT(IDT)=0.0_JPRB
    ENDDO
!$OMP END DO
  ENDDO
!$OMP END PARALLEL

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SITNUAD',1,ZHOOK_HANDLE)
END SUBROUTINE SITNUAD

