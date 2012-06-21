SUBROUTINE EPRFIB0(KFLEV,KM,PREEL,PFFT,KSTAGP)

!**** *EPRFIB0* - Interface between gridpoint array and the temporary
!                     working array of the meridional FFT

!     Purpose.
!     --------
!        To do an interface between the temporary working arrays of the
!        meridional FFT and the grid point arrays (called from EREESPESM)

!**   Interface.
!     ----------
!     *CALL* *EPRFIB0(KFLEV,KGD,PREEL,PFFT,KFTM)*

!        Explicit arguments :
!        -------------------
!                 KFLEV  : number of fields
!                 KGD    : third dimension of gridpoint field
!                 PREEL  : gridpoint array
!                 PFFT   : temporary working array for Fourier transform
!                 KFTM   : 2*(KM2-KM1+1)

!        Implicit arguments :  None.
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
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*

!     Modifications.
!     --------------
!        Original : 92-02-06
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
USE YOMGEM   , ONLY : NBDYSZG
USE YEMDIM   , ONLY : NDGLSUR


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV

REAL_B :: PREEL(NBDYSZG,KFLEV)
REAL_B :: PFFT(2*KFLEV,NDGLSUR)
INTEGER_M :: KM, KSTAGP(NDGSAG:NDGENG)

END SUBROUTINE EPRFIB0
