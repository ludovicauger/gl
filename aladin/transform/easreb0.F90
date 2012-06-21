SUBROUTINE EASREB0(KFLEV,KM,PREEL,PFFT,KSTAGP)

!**** *EASREB0* - Interface between a grid point array and the temporary
!                         working array of FFT
!     Purpose.
!     --------
!        To do the interface between a gridpoint array and the
!        temporary working array of the meridional FFT
!                (called from ESPEREESM)

!**   Interface.
!     ----------
!        *CALL* *EASREB0(KFLEV,KGD,PREEL,PFFT,KFTM)

!        Explicit arguments :
!        -------------------   KFLEV  - number of levels
!                              KGD    - third dimension of gridpoint fields
!                              PREEL  - gridpoint array
!                              PFFT   - temporary working array of the
!                                       meridional FFT
!                              KFTM   - 2*(KM2-KM1+1)

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation

!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *GMAP/COMPAS MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-06
!        Checked : 95-06-07  F90-LD
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
USE YOMGEM   , ONLY : NBDYSZG
USE YEMDIM   , ONLY : NDGLSUR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV
INTEGER_M :: KM




REAL_B :: PREEL(NBDYSZG,KFLEV)
REAL_B :: PFFT((NDGLSUR),2*KFLEV)
INTEGER_M :: KSTAGP(NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JF, JGL, JLEV


!     ------------------------------------------------------------------

!*       1.    INTERFACE BETWEEN THE WORKING ARRAY AND THE GRIDPOINT ARRAY
!              ---------------------------------------------------------

DO JLEV  =1,KFLEV
  JF=2*(JLEV-1)+1
  DO JGL   =1,NDGLG
    PREEL(1+2*KM+KSTAGP(JGL),JLEV)=PFFT(JGL,JF  )
    PREEL(2+2*KM+KSTAGP(JGL),JLEV)=PFFT(JGL,JF+1)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EASREB0
