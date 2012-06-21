SUBROUTINE LEDIRAD(KM,KFC,PAIA,PSIA,POA1,PLEPO,KDIM)

!**** *LEDIRAD* - Direct Legendre transform.

!     Purpose.
!     --------
!        Direct Legendre tranform of state variables.

!**   Interface.
!     ----------
!        CALL LEDIRAD(KM,PAIA,PSIA,POA1,PLEPO)

!        Explicit arguments :  KM - zonal wavenumber
!        --------------------  KFC - number of field to transform
!                              PAIA - antisymmetric part of Fouri
!                              fields for zonal wavenumber KM
!                              PSIA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              POA1 -  spectral
!                              fields for zonal wavenumber KM
!                              PLEPO - Legendre polonomials

!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   MXMAOP - matrix multiply
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 88-01-28
!        Modified : 91-07-01 Philippe Courtier/Mats Hamrud - Rewrite
!                            for uv formulation
!        Modified : 93-04-05 D. Giard - truncation NTMAX
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGNH    ,NTMAX    ,NLED1    ,NLED2    ,NLED3    ,NLED4
USE YOMGEM   , ONLY : NDGLU


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFC
INTEGER_M :: KM
INTEGER_M :: KDIM


REAL_B :: PSIA(KDIM,0:NLED1),   PAIA(KDIM,0:NLED1)
REAL_B :: PLEPO(NLED3,0:NLED1)
REAL_B :: POA1(NLED4,KFC)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IA, IDGLU, IFC, ILA, ILED1P1, ILS, IS, ISKIP, ISL, J1, JGL


!     ------------------------------------------------------------------

!*       1.       PERFORM LEGENDRE TRANFORM.
!                 --------------------------

!*       1.1      PREPARATIONS.

IA=1+MOD(NTMAX-KM+2,2)
IS=1+MOD(NTMAX-KM+1,2)
ILA=(NTMAX-KM+2)/2
ILS=(NTMAX-KM+3)/2
ISL=MAX(NDGNH-NDGLU(KM)+1,1)
ILED1P1=NLED1+1

IF(KM == 0)THEN
  ISKIP=2
  IFC=KFC/2
  DO JGL=ISL,NDGNH
    DO J1=2,KFC,2
      PSIA(J1,JGL)=_ZERO_
      PAIA(J1,JGL)=_ZERO_
    ENDDO
  ENDDO
ELSE
  ISKIP=1
  IFC=KFC
ENDIF


!*       1.2      ANTISYMMETRIC PART.

IF (IFC > 0) THEN
  IDGLU=MIN(NDGNH,NDGLU(KM))
  CALL MXMAOP(PLEPO(IA,ISL),NLED3,2,POA1(IA,1),2,NLED4*ISKIP &
      &,PAIA(1,ISL),KDIM,ISKIP,IDGLU,ILA,IFC)

!*       1.3      SYMMETRIC PART.

  CALL MXMAOP(PLEPO(IS,ISL),NLED3,2,POA1(IS,1),2,NLED4*ISKIP &
      &,PSIA(1,ISL),KDIM,ISKIP,IDGLU,ILS,IFC)
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LEDIRAD


