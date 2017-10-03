SUBROUTINE SISKAPI(YDGEOMETRY,YDDYN,KLEV,KLON,KNLON,PIN,POUT)

!**** *SISKAPI* - Semi-implicit scheme: compute Sstar_kap**-1 X

!     Purpose.
!     --------
!           Semi-implicit scheme: compute Sstar_kap**-1 X
!           This routine is called in the linear system of NHQE model

!           Sstar_kap**-1 Z_l = [I - [ ((Cpd/Rd)-1)/Tstar ] tau]**-1 Z_l

!           For VFD we invert a triangular matrix.

!**   Interface.
!     ----------
!        *CALL* *SISKAPI(...)

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          YDGEOMETRY    : structure containing geometry
!          YDDYN         : structure containing dynamics
!          KLEV,KLON     : couple of dimensions; ex: (NPROMA,1) for grid-point array; (1,NFLEVG) for spectral array
!          KNLON         : number of vertical columns treated
!          PIN           : input array

!        * OUTPUT:
!          POUT          : output array

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation (IDSI)

!     Author.
!     -------
!      K. Yessad (METEO-FRANCE/CNRM/GMAP)
!      Original : march 2017

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDYN       , ONLY : TDYN
USE YOMCVER      , ONLY : LVERTFE
USE YOMCST       , ONLY : RCPD, RD
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)        ,INTENT(IN)    :: YDDYN
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON)

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSUM(KNLON,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZFAC,ZFACC(YDGEOMETRY%YRDIMV%NFLEVG,2)
INTEGER(KIND=JPIM) :: IDT, JLEV, JLON
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SISKAPI',0,ZHOOK_HANDLE)
!     ------------------------------------------------------------------

! * Preliminary computations:
ZFAC=(RD/RCPD)-1.0_JPRB
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV)
DO JLEV=1,YDGEOMETRY%YRDIMV%NFLEVG
  ZFACC(JLEV,1)=1.0_JPRB/(1.0_JPRB+ZFAC*YDDYN%SIALPH(JLEV))
  ZFACC(JLEV,2)=ZFAC*YDDYN%SILNPR(JLEV)/YDDYN%SIDELP(JLEV)
ENDDO
!$OMP END PARALLEL DO

IF (LVERTFE) THEN

  ! * not yet coded ... and maybe not useful
  CALL ABOR1(' SISKAPI: VFE not yet coded!!!')

ELSE

  ! * Level l=1:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON,JLEV,IDT)
  DO JLON=1,KNLON
    IDT=1+(JLON-1)*KLON
    POUT(IDT)=ZFACC(1,1)*PIN(IDT)
    ZSUM(JLON,1)=YDDYN%SIDELP(1)*POUT(IDT)
  ENDDO
!$OMP END PARALLEL DO

  ! * Levels l=2 to NFLEVG:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON,JLEV,IDT)
  DO JLON=1,KNLON
    DO JLEV=2,YDGEOMETRY%YRDIMV%NFLEVG
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      POUT(IDT)=ZFACC(JLEV,1)*(PIN(IDT)-ZFACC(JLEV,2)*ZSUM(JLON,JLEV-1))
      ZSUM(JLON,JLEV)=ZSUM(JLON,JLEV-1)+YDDYN%SIDELP(JLEV)*POUT(IDT)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDIF ! LVERTFE

!      -----------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SISKAPI',1,ZHOOK_HANDLE)
END SUBROUTINE SISKAPI
