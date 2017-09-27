SUBROUTINE SIVDERI(YDGEOMETRY,YDDYN,LDVFE,KLEV,KLON,KNLON,KLBC,KUBC,PIN,POUT)

!**** *SIVDERI* - first order vertical derivative operator in semi-implicit scheme.

!     Purpose.
!     --------
!       Operator 'sivderi' to compute the first-order vertical derivative operator
!       in the semi-implicit scheme of some NH systems for a variable matching X[lbar]=0.5(X[l]+X[l+1]).
!        sivderi X = d X / d log(prehyd_star) = prehyd_star d X / d prehyd_star
!       Several boundary conditions are possible, according to KUBC and KLBC.
!

!**   Interface.
!     ----------
!        *CALL* *SIVDERI(***)

!        Explicit arguments :
!        --------------------
!        * INPUT:
!          YDGEOMETRY    : structure containing geometry.
!          YDDYN         : structure containing dynamics.
!          LDVFE         : VFE treatment of derivative.
!          KLEV,KLON     : couple of dimensions; ex: (NPROMA,1) for grid-point array; (1,NFLEVG) for spectral array
!          KNLON         : number of vertical columns treated
!          KLBC          : 1: X_bottom=X_(l=L); 2: X_bottom=0
!          KUBC          : 1: X_top=X_(l=1); 2: X_top=0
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
!        Arpege/Aladin documentation

!     Author.
!     -------
!        Karim YESSAD (CNRM/GMAP)
!        Original : March 2017
!        This is a completely new code comparing to the former version of SIVDERI (2007-2016)

!     Modifications.
!     --------------
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMDYN       , ONLY : TDYN
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(IN)       :: YDGEOMETRY
TYPE(TDYN),     INTENT(IN)       :: YDDYN
LOGICAL,INTENT(IN)               :: LDVFE
INTEGER(KIND=JPIM),INTENT(IN)    :: KLEV
INTEGER(KIND=JPIM),INTENT(IN)    :: KLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KNLON
INTEGER(KIND=JPIM),INTENT(IN)    :: KLBC
INTEGER(KIND=JPIM),INTENT(IN)    :: KUBC
REAL(KIND=JPRB)   ,INTENT(IN)    :: PIN(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POUT(1+(YDGEOMETRY%YRDIMV%NFLEVG-1)*KLEV+(KNLON-1)*KLON)

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDT, JLEV, JLON

REAL(KIND=JPRB) :: ZIN_F(KNLON,YDGEOMETRY%YRDIMV%NFLEVG)
REAL(KIND=JPRB) :: ZIN_H(KNLON,0:YDGEOMETRY%YRDIMV%NFLEVG)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
!! #include "verder.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SIVDERI',0,ZHOOK_HANDLE)
ASSOCIATE(NFLEVG=>YDGEOMETRY%YRDIMV%NFLEVG,SILNPR=>YDDYN%SILNPR)

!     ------------------------------------------------------------------

!*       1.    VFE DERIVATIVE
!              --------------

IF (LDVFE) THEN
  CALL ABOR1(' SIVDERI: VFE not yet coded')
ENDIF

!     ------------------------------------------------------------------

!*       2.    VFD DERIVATIVE
!              --------------

IF (.NOT.LDVFE) THEN

  ! * Initial memory transfer:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLON=1,KNLON
    DO JLEV=1,NFLEVG
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      ZIN_F(JLON,JLEV)=PIN(IDT)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  ! * Top:
  IF (KUBC == 1) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON)
    DO JLON=1,KNLON
      ZIN_H(JLON,0)=ZIN_F(JLON,1)
    ENDDO
!$OMP END PARALLEL DO
  ELSEIF (KUBC == 2) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON)
    DO JLON=1,KNLON
      ZIN_H(JLON,0)=0.0_JPRB
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

  ! * Half levels 1 to nflevg-1:
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON)
  DO JLEV=1,NFLEVG
    DO JLON=1,KNLON
      ZIN_H(JLON,JLEV)=0.5*(ZIN_F(JLON,JLEV)+ZIN_F(JLON,JLEV+1))
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

  ! * Bottom:
  IF (KLBC == 1) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON)
    DO JLON=1,KNLON
      ZIN_H(JLON,NFLEVG)=ZIN_F(JLON,NFLEVG)
    ENDDO
!$OMP END PARALLEL DO
  ELSEIF (KLBC == 2) THEN
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLON)
    DO JLON=1,KNLON
      ZIN_H(JLON,NFLEVG)=0.0_JPRB
    ENDDO
!$OMP END PARALLEL DO
  ENDIF

  ! * Vertical derivative
!$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JLEV,JLON,IDT)
  DO JLON=1,KNLON
    DO JLEV=1,NFLEVG
      IDT=1+(JLEV-1)*KLEV+(JLON-1)*KLON
      POUT(IDT)=(ZIN_H(JLON,JLEV)-ZIN_H(JLON,JLEV-1))/SILNPR(JLEV)
    ENDDO
  ENDDO
!$OMP END PARALLEL DO

ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SIVDERI',1,ZHOOK_HANDLE)
END SUBROUTINE SIVDERI
