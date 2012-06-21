SUBROUTINE EPRFIB0AD(KFLEV,KM,PREEL,PFFT,KSTAGP)

!**** *EPRFIB0AD* - Interface between gridpoint array and the temporary
!                     working array of the meridional FFT - adjoint

!     Purpose.
!     --------
!        To do an interface between the temporary working arrays of the
!        meridional FFT and the grid point arrays (called from EREESPAD)

!**   Interface.
!     ----------
!     *CALL* *EPRFIB0AD(KFLEV,KGD,PREEL,PFFT)*

!        Explicit arguments :
!        -------------------
!                 KFLEV  : number of fields
!                 KGD    : third dimension of gridpoint field
!                 PREEL  : gridpoint array
!                 PFFT   : temporary working array for Fourier transform

!        Implicit arguments :  None.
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
!        Andras Horanyi CNRM/GMAP/EXT

!     Modifications.
!     --------------
!        Original : 95-08-11
!        Modified : 96-08-12 A. Horanyi rewrite transforms
!                            according to ARPEGE (based on EPRFIB0)
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGLG    ,NDGSAG   ,NDGENG
USE YOMGEM   , ONLY : NBDYSZG
USE YEMDIM   , ONLY : NDGLSUR


IMPLICIT NONE
INTEGER_M :: KFLEV
REAL_B :: PREEL(NBDYSZG,KFLEV)
REAL_B :: PFFT(NDGLSUR,2*KFLEV)
INTEGER_M :: KM, KSTAGP(NDGSAG:NDGENG)

END SUBROUTINE EPRFIB0AD
