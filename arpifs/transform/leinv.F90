SUBROUTINE LEINV(KM,KFC,PIA,PAOA1,PSOA1,PLEPO,KDIM)

!**** *LEINV* - Inverse Legendre transform.

!     Purpose.
!     --------
!        Inverse Legendre tranform of all variables(kernel).

!**   Interface.
!     ----------
!        CALL LEINV(...)

!        Explicit arguments :  KM - zonal wavenumber (input-c)
!        --------------------  KFC - number of fields to tranform (input-c)
!                              PIA - spectral fields
!                              for zonal wavenumber KM (input)
!                              PAOA1 - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM (output)
!                              PSOA1 - symmetric part of Fourier
!                              fields for zonal wavenumber KM (output)
!                              PLEPO - Legendre polonomials for zonal
!                              wavenumber KM (input-c)

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   MXMAOP - calls SGEMVX (matrix multiply)
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 87-11-27
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 97-01-29 M.Hamrud - cleaning/F90
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGNH    ,NSMAX    ,NLEI1    ,NLEI2   ,NLEI3    ,NLEI4
USE YOMGEM   , ONLY : NDGLU


IMPLICIT NONE

INTEGER_M, INTENT(IN) :: KM,KFC,KDIM
REAL_B, INTENT(IN) :: PIA(NLEI1,KFC)
REAL_B, INTENT(IN) :: PLEPO(0:NLEI3,NLEI4)
REAL_B, INTENT(OUT) :: PSOA1(KDIM,0:NLEI3)
REAL_B, INTENT(OUT) :: PAOA1(KDIM,0:NLEI3)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IDGLU, IFC, ILA, ILEI3P1, ILS, IS, ISKIP, ISL, J1, JGL


!     ------------------------------------------------------------------

!*       1.       PERFORM LEGENDRE TRANFORM.
!                 --------------------------

!*       1.1      PREPARATIONS.

IA = 1+MOD(NSMAX-KM+2,2)
IS = 1+MOD(NSMAX-KM+1,2)
ILA = (NSMAX-KM+2)/2
ILS = (NSMAX-KM+3)/2
ISL = MAX(NDGNH-NDGLU(KM)+1,1)
ILEI3P1 = NLEI3+1


IF(KM == 0)THEN
  ISKIP = 2
  IFC = KFC/2
  DO J1=2,KFC,2
    DO JGL=ISL,NDGNH
      PSOA1(J1,JGL) = _ZERO_
      PAOA1(J1,JGL) = _ZERO_
    ENDDO
  ENDDO
ELSE
  ISKIP = 1
  IFC = KFC
ENDIF

IF (IFC > 0) THEN
!*       1.2      ANTISYMMETRIC PART.

  IDGLU = MIN(NDGNH,NDGLU(KM))
  CALL MXMAOP(PLEPO(ISL,IA),1,2*ILEI3P1,PIA(1+IA,1),2,&
              &NLEI1*ISKIP,PAOA1(1,ISL),KDIM,ISKIP,&
              &IDGLU,ILA,IFC)

!*       1.3      SYMMETRIC PART.

  CALL MXMAOP(PLEPO(ISL,IS),1,2*ILEI3P1,PIA(1+IS,1),2,&
              &NLEI1*ISKIP,PSOA1(1,ISL),KDIM,ISKIP,&
              &IDGLU,ILS,IFC)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LEINV
