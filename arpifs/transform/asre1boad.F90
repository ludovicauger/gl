SUBROUTINE ASRE1BOAD(KFIELD,KM,PAOA,PSOA,PREEL,KDIM)

!**** *ASRE1BAD* - Recombine antisymmetric and symmetric parts, adjoint

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1BOAD(LDIO,KFIELD,KGD,KLENB,KM,PAOA,PSOA,PREEL,PBUF)

!        Explicit arguments :
!        -------------------   KFIELD - number of fields
!                              KM - zonal wavenumber
!                              PAOA - antisymmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PSOA - symmetric part of Fourier
!                              fields for zonal wavenumber KM
!                              PREEL - gridpoint array
!        Implicit arguments :  None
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
!        Original : 95-04-13 F. Bouttier  from ASRE1BO
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!        Modified : 04/06/99 D.Salmond : change order of AOA1 and SOA1
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NLEI2    ,NLEI3
USE YOMGEM   , ONLY : NDGLU    ,NSTAGP   ,NBDYSZ


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD,KDIM
INTEGER_M :: KM




REAL_B :: PSOA(KDIM,0:NLEI3),      PAOA(KDIM,0:NLEI3)
REAL_B :: PREEL(NBDYSZ,KFIELD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, II, IJI, IJR, IR, ISL, JFLD, JGL, JJ, JK


!     ------------------------------------------------------------------

!*       1.    RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.
!              ---------------------------------------------------
IR=2*KM
II=2*KM+1
ISL=NDGNH-NDGLU(KM)+1
ISL=MAX(ISL,1)

!     Security
DO JJ=0,NLEI3
  DO JK=1,2*KFIELD
    PSOA(JK,JJ)=_ZERO_
    PAOA(JK,JJ)=_ZERO_
  ENDDO
ENDDO

!*       1.1      RECOMBINE

DO JFLD=1,KFIELD
  IJR=2*(JFLD-1)+1
  IJI=IJR+1
!DIR$ IVDEP
!OCL NOVREC
  DO JGL=ISL,NDGNH
    IGLS=NDGL+1-JGL
    PSOA(IJI,JGL)= PREEL(II+1+NSTAGP(IGLS),JFLD)+&
     &PREEL(II+1+NSTAGP(JGL) ,JFLD)
    PAOA(IJI,JGL)=-PREEL(II+1+NSTAGP(IGLS),JFLD)+&
     &PREEL(II+1+NSTAGP(JGL) ,JFLD)
    PSOA(IJR,JGL)= PREEL(IR+1+NSTAGP(IGLS),JFLD)+&
     &PREEL(IR+1+NSTAGP(JGL) ,JFLD)
    PAOA(IJR,JGL)=-PREEL(IR+1+NSTAGP(IGLS),JFLD)+&
     &PREEL(IR+1+NSTAGP(JGL) ,JFLD)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ASRE1BOAD


