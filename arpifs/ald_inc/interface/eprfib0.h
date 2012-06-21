SUBROUTINE EPRFIB0(KFLEV,KM,PREEL,PFFT,KSTAGP)
!
!**** *EPRFIB0* - Interface between gridpoint array and the temporary
!                     working array of the meridional FFT
!
!     Purpose.
!     --------
!        To do an interface between the temporary working arrays of the
!        meridional FFT and the grid point arrays (called from EREESPE)
!
!**   Interface.
!     ----------
!     *CALL* *EPRFIB0(KFLEV,KGD,PREEL,PFFT,KFTM)*
!
!        Explicit arguments :
!        -------------------
!                 KFLEV  : number of fields
!                 KGD    : third dimension of gridpoint field
!                 PREEL  : gridpoint array
!                 PFFT   : temporary working array for Fourier transform
!                 KFTM   : 2*(KM2-KM1+1)
!
!        Implicit arguments :  None.
!        --------------------
!
!     Method.
!     -------
!
!     Externals.   None.
!     ----------
!
!     Reference.
!     ----------
!        ARPEGE/ALADIN documentation
!
!     Author.
!     -------
!        Sylvie Malardel and Andras Horanyi *COMPAS/GMAP MICECO*
!
!     Modifications.
!     --------------
!        Original : 92-02-06
!        P. LeMoigne: 98-01-09, dimensionning of PREEL to NBDYSZG
!     ------------------------------------------------------------------
!
#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGSAG   ,NDGENG
USE YEMDIM   , ONLY : NDGLSUR
USE YOMGEM   , ONLY : NBDYSZG
!

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KFLEV

INTEGER_M :: KFLEV
REAL_B :: PREEL(NBDYSZG,KFLEV)
REAL_B :: PFFT(NDGLSUR,2*KFLEV)
INTEGER_M :: KM, KSTAGP(NDGSAG:NDGENG)
!
END SUBROUTINE EPRFIB0
