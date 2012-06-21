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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGNH    ,NFLEVL   ,NLED1    ,NLED2
USE YOMLEG   , ONLY : RACTHE
USE YOMGEM   , ONLY : NDGLU
USE YOMFPC   , ONLY : LFPUVDZ  ,LFPUVKP
USE YOMFP4   , ONLY : NGT1FP   ,NGT0FPB  ,NGT03FP
USE YOMVPOS  , ONLY : NLEVUMOM ,NLEVDIVE ,NLEVPSI  ,NLEVABSV ,NLEVVORT ,LFIT3


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KM


REAL_B :: PSIA(NLED2,0:NLED1),   PAIA(NLED2,0:NLED1)
CHARACTER*1 CDCONF

!     LOCAL INTEGER SCALARS
INTEGER_M :: I3FPLED, IABS, IDIV, IPSI, ISL, IVOR, IWIND, J, JGL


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

!*       1.2      POST-PROCESSED U AND V

ELSEIF (CDCONF == 'P'.AND.LFIT3) THEN

!       Post-processing of Wind :
  IF (NLEVUMOM > 0) THEN
    IWIND=0
    DO JGL=ISL,NDGNH
      DO J=1,4*NLEVUMOM
        PAIA(IWIND+J,JGL)=PAIA(IWIND+J,JGL)*RACTHE(JGL)
        PSIA(IWIND+J,JGL)=PSIA(IWIND+J,JGL)*RACTHE(JGL)
      ENDDO
    ENDDO
  ENDIF
!       Post-processing Stream function/Potential velocity
  IF (LFPUVKP.AND.NLEVPSI > 0) THEN
    IPSI=4*NLEVUMOM
    DO JGL=ISL,NDGNH
      DO J=1,4*NLEVPSI
        PAIA(IPSI+J,JGL)=PAIA(IPSI+J,JGL)*RACTHE(JGL)
        PSIA(IPSI+J,JGL)=PSIA(IPSI+J,JGL)*RACTHE(JGL)
      ENDDO
    ENDDO
  ENDIF

  I3FPLED=2*(NGT1FP-NGT0FPB+NGT03FP)

!       Post-processing Divergence
  IF (LFPUVDZ.AND.NLEVDIVE > 0) THEN
    IDIV=I3FPLED-4*NLEVDIVE
    DO JGL=ISL,NDGNH
      DO J=1,4*NLEVDIVE
        PAIA(IDIV+J,JGL)=PAIA(IDIV+J,JGL)*RACTHE(JGL)
        PSIA(IDIV+J,JGL)=PSIA(IDIV+J,JGL)*RACTHE(JGL)
      ENDDO
    ENDDO
  ENDIF
!       Post-processing Relative Vorticity
  IF (LFPUVDZ.AND.NLEVVORT > 0) THEN
    IVOR=I3FPLED-4*NLEVDIVE-4*NLEVVORT
    DO JGL=ISL,NDGNH
      DO J=1,4*NLEVVORT
        PAIA(IVOR+J,JGL)=PAIA(IVOR+J,JGL)*RACTHE(JGL)
        PSIA(IVOR+J,JGL)=PSIA(IVOR+J,JGL)*RACTHE(JGL)
      ENDDO
    ENDDO
  ENDIF
!       Post-processing Absolute Vorticity
  IF (LFPUVDZ.AND.NLEVABSV > 0) THEN
    IABS=I3FPLED-4*NLEVDIVE-4*NLEVVORT-4*NLEVABSV
    DO JGL=ISL,NDGNH
      DO J=1,4*NLEVABSV
        PAIA(IABS+J,JGL)=PAIA(IABS+J,JGL)*RACTHE(JGL)
        PSIA(IABS+J,JGL)=PSIA(IABS+J,JGL)*RACTHE(JGL)
      ENDDO
    ENDDO
  ENDIF
ENDIF

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE LDFOU2
