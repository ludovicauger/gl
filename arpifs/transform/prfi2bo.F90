SUBROUTINE PRFI2BO(KFIELD,KM,PAIA,PSIA,PREEL,KDIM)

!**** *PRFI2B* - Prepare input work arrays for direct transform

!     Purpose.
!     --------
!        To extract the Fourier fields for a specific zonal wavenumber
!        and put them in an order suitable for the direct Legendre
!        tranforms, i.e. split into symmetric and anti-symmetric part.

!**   Interface.
!     ----------
!     *CALL* *PRFI2B(..)*

!        Explicit arguments : 
!        -------------------   KFIELD - number of fields
!                              KM - zonal wavenumber
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PREEL - gridpoint array


!        Implicit arguments :  None.
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : 90-07-01
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!        Modified : 04/06/99 D.Salmond : change order of AIA and SIA
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NLED1    ,NLED2
USE YOMGEM   , ONLY : NDGLU    ,NSTAGP   ,NBDYSZ


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KM
INTEGER_M :: KDIM


REAL_B :: PSIA(KDIM,0:NLED1),   PAIA(KDIM,0:NLED1)
REAL_B :: PREEL(NBDYSZ,KFIELD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, II, IJI, IJR, IR, ISL, JF, JGL


!     ------------------------------------------------------------------

!*       1.    EXTRACT SYM./ANTISYM. FIELDS FROM FOURIER ARRAY.
!              ------------------------------------------------

IR=2*KM
II=2*KM+1
ISL=MAX(NDGNH-NDGLU(KM)+1,1)

DO JF=1,KFIELD
  IJR=2*(JF-1)+1
  IJI=IJR+1
!DIR$ IVDEP
!OCL NOVREC
  DO JGL=ISL,NDGNH
    IGLS=NDGL+1-JGL
    PAIA(IJR,JGL)=PREEL(2*KM+1+NSTAGP(JGL ),JF)-PREEL(2*KM+1+NSTAGP(IGLS),JF)
    PAIA(IJI,JGL)=PREEL(2*KM+2+NSTAGP(JGL ),JF)-PREEL(2*KM+2+NSTAGP(IGLS),JF)
    PSIA(IJR,JGL)=PREEL(2*KM+1+NSTAGP(JGL ),JF)+PREEL(2*KM+1+NSTAGP(IGLS),JF)
    PSIA(IJI,JGL)=PREEL(2*KM+2+NSTAGP(JGL ),JF)+PREEL(2*KM+2+NSTAGP(IGLS),JF)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE PRFI2BO


