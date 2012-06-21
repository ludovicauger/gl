SUBROUTINE ASRE1BO(KFIELD,KM,PAOA,PSOA,PREEL)

!**** *ASRE1B* - Recombine antisymmetric and symmetric parts

!     Purpose.
!     --------
!        To recombine the antisymmetric and symmetric parts of the
!        Fourier arrays and update the correct parts of the state
!        variables.

!**   Interface.
!     ----------
!        *CALL* *ASRE1BO(..)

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
!        Original : 91-07-01
!        Modified : 95-12-22 M.Hamrud    Change of PREEL layout
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGNH    ,NLEI3
USE YOMGEM   , ONLY : NDGLU    ,NSTAGP   ,NBDYSZ


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFIELD
INTEGER_M :: KM




REAL_B :: PSOA(0:NLEI3,2*KFIELD),      PAOA(0:NLEI3,2*KFIELD)
REAL_B :: PREEL(NBDYSZ,KFIELD)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IGLS, II, IJI, IJR, IR, ISL, JFLD, JGL


!     ------------------------------------------------------------------

!*       1.    RECOMBINATION  OF SYMMETRIC AND ANTSYMMETRIC PARTS.
!              ---------------------------------------------------
IR=2*KM
II=2*KM+1
ISL=NDGNH-NDGLU(KM)+1
ISL=MAX(ISL,1)

!*       1.1      RECOMBINE

DO JFLD=1,KFIELD
  IJR=2*(JFLD-1)+1
  IJI=IJR+1
!DIR$ IVDEP
!OCL NOVREC
  DO JGL=ISL,NDGNH
    IGLS=NDGL+1-JGL
    PREEL(IR+1+NSTAGP(JGL) ,JFLD)=PAOA(JGL,IJR)+PSOA(JGL,IJR)
    PREEL(II+1+NSTAGP(JGL) ,JFLD)=PAOA(JGL,IJI)+PSOA(JGL,IJI)
    PREEL(IR+1+NSTAGP(IGLS),JFLD)=PSOA(JGL,IJR)-PAOA(JGL,IJR)
    PREEL(II+1+NSTAGP(IGLS),JFLD)=PSOA(JGL,IJI)-PAOA(JGL,IJI)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE ASRE1BO


