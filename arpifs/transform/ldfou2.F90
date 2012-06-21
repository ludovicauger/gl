SUBROUTINE LDFOU2(CDCONF,KM,PAIA,PSIA)

!**** *LDFOU2* - Division by a*cos(theta) of u and v

!     Purpose.
!     --------
!        In Fourier space divide u and v by  a*cos(theta).

!**   Interface.
!     ----------
!        CALL LDFOU2(KM,PAIA,PSIA)

!        Explicit arguments :  CDCONF - configuration of work (see doc.)
!        --------------------  KM - zonal wavenumber
!                              PAIA(0:NLED1,NLED2) - antisymmetric fourier
!                                                   fields
!                              PSIA(NLEI1,NLED2) - symmetric fourier
!                                                   fields

!        Implicit arguments :  RACTHE (YOMLEG) - 1./(a*cos(theta))
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Temperton, 1991, MWR 119 p1303

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 91-07-01
!        Modified : 94-04-06 R. El Khatib - Full-POS configuration 'P'
!        M.Hamrud : 94-11-01 New conf 'G' - vor,div->vor,div
!                    instead of u,v->vor,div
!        MPP Group: 95-10-01 Message Passing option added
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!        R. El Khatib 00-10-23 Fullpos derived types
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE PARFPOS  , ONLY : JPOSDYN
USE YOMDIM   , ONLY : NDGNH    ,NFLEVL   ,NLED1    ,NLED2
USE YOMLEG   , ONLY : RACTHE
USE YOMGEM   , ONLY : NDGLU
USE YOMVPOS  , ONLY : QFPTYPE


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM


REAL_B :: PSIA(NLED2,0:NLED1),   PAIA(NLED2,0:NLED1)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: ISL, J, JGL, JF, IOFF


!     ------------------------------------------------------------------

!*       1.    DIVIDE U V BY A*COS(THETA)
!              --------------------------

ISL=MAX(NDGNH-NDGLU(KM)+1,1)

!*       1.1      U AND V 

IF (CDCONF == 'A'.OR.CDCONF == 'B'.OR.CDCONF == 'C'.OR.CDCONF == 'T') THEN
  DO JGL=ISL,NDGNH
    DO J=1,4*NFLEVL
      PAIA(J,JGL)=PAIA(J,JGL)*RACTHE(JGL)
      PSIA(J,JGL)=PSIA(J,JGL)*RACTHE(JGL)
    ENDDO
  ENDDO

!*       1.2      POST-PROCESSED FIELDS REPRESENTED AS (U,V)

ELSEIF (CDCONF == 'P') THEN

  DO JF=1,JPOSDYN
    IF ( QFPTYPE%ILED(JF) > 0) THEN
      IOFF=2*(QFPTYPE%IGT1(JF)-1)
      DO JGL=ISL,NDGNH
        DO J=1+IOFF,2*QFPTYPE%ISKP(JF)*QFPTYPE%ILEV(JF)+IOFF
          PAIA(J,JGL)=PAIA(J,JGL)*RACTHE(JGL)
          PSIA(J,JGL)=PSIA(J,JGL)*RACTHE(JGL)
        ENDDO        
      ENDDO
    ENDIF
  ENDDO
 
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LDFOU2
