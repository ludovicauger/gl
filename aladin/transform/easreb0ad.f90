SUBROUTINE EASREB0AD(KFLEV,KM,PREEL,PFFT,KSTAGP)

!**** *EASREB0AD* - Interface between a grid point array and the temporary
!                         working array of FFT - adjoint
!     Purpose.
!     --------
!        To do the interface between a gridpoint array and the
!        temporary working array of the meridional FFT
!                (called from ESPERAD)

!**   Interface.
!     ----------
!        *CALL* *EASREB0AD(KFLEV,KGD,PREEL,PFFT)

!        Explicit arguments :
!        -------------------   KFLEV  - number of levels
!                              KGD    - third dimension of gridpoint fields
!                              PREEL  - gridpoint array
!                              PFFT   - temporary working array of the
!                                       meridional FFT

!        Implicit arguments :  None
!        --------------------

!     Method.
!     -------

!     Externals.   None.
!     ----------

!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation on TL and AD

!     Author.
!     -------
!         Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-12 A. Horanyi: rewrite transforms
!                            according to ARPEGE (based on EASREB0)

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
REAL_B :: PFFT(NDGLSUR,KFLEV*2)
INTEGER_M :: KSTAGP(NDGSAG:NDGENG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JF, JGL, JLEV


!     ------------------------------------------------------------------
!*       1.    INTERFACE BETWEEN THE WORKING ARRAY AND THE GRIDPOINT ARRAY
!              ---------------------------------------------------------

DO JLEV  =1,KFLEV
  JF=2*(JLEV-1)+1
  DO JGL   =1,NDGLG
    PFFT(JGL,JF  )= PREEL(1+2*KM+KSTAGP(JGL),JLEV)
    PFFT(JGL,JF+1)= PREEL(2+2*KM+KSTAGP(JGL),JLEV)
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE EASREB0AD
