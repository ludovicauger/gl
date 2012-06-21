SUBROUTINE CHKREL(KSTEP)

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NSEFRE   ,NSMAX
USE YOMLAP   , ONLY : NASN0
USE PTRSPOR  , ONLY : XRNM     ,XENM     ,XDIA
USE YOMLUN   , ONLY : NULOUT

#ifdef DOC
!**** *CHKREL*

!     PURPOSE.
!     --------
!     This routine computes the relative deviation to mean orography.

!**   INTERFACE.
!     ----------
!     CALL CHKREL(KSTEP)
!       KSTEP=1 distance between initial and mean orography
!       KSTEP=2 distance between  final  and mean orography, ratio

!     METHOD.
!     -------

!     AUTHORS.
!     --------
!      D. Giard 99-07-21 from the study of P. Marguinaud and Y. Moudden

!     MODIFICATIONS.
!     --------------

#endif

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M :: KSTEP

!     LOCAL INTEGER SCALARS
INTEGER_M :: JM ,JN
!     LOCAL REAL SCALARS
REAL_B :: ZSUM, ZEPS

!     ------------------------------------------------------------------

ZEPS=1.E-12_JPRB

IF (KSTEP.EQ.1) THEN

  DO JN=0,NSMAX
    ZSUM=_ZERO_ 
    DO JM=-JN,JN
      ZSUM=ZSUM + (XRNM(NASN0(JN)+JM)-XENM(NASN0(JN)+JM))**2
    ENDDO
    XDIA(JN)=SQRT(ZSUM)
  ENDDO

ELSE IF (KSTEP.EQ.2) THEN

  DO JN=0,NSMAX
    ZSUM=_ZERO_ 
    DO JM=-JN,JN
      ZSUM=ZSUM + (XRNM(NASN0(JN)+JM)-XENM(NASN0(JN)+JM))**2
    ENDDO
    XDIA(JN)=SQRT(ZSUM)/MAX(XDIA(JN),ZEPS)
  ENDDO

  WRITE(NULOUT,'('' RELATIVE DEVIATION TO MEAN OROGRAPHY'',&
   &             ''  AS A FUNCTION OF TOTAL WAVENUMBER'',/,&
   &             '' (N,D=(Rf-Rm)/(Ri-Rm))'')')
  WRITE(NULOUT,'(I6,F12.2)') (JN,XDIA(JN),JN=0,NSMAX)

ENDIF

RETURN
END SUBROUTINE CHKREL


