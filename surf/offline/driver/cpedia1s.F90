SUBROUTINE CPEDIA1S(KIDIA,KFDIA)

!**** *CPEDIA1S*  - Controls diagnostics for the surface one-column model

!     Purpose.
!     --------
!        prepares and writes out diagnostic variables

!**   Interface.
!     ----------
!        *CALL* *CPEDIA1S

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department doc of the surface one-column model

!     Author.
!     -------
!        Pedro Viterbo   *ECMWF*

!     Modifications.
!     --------------
!        Bart vd Hurk (KNMI): handle to NetCDF output (14/7/2000)

!     ------------------------------------------------------------------


USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMCT01S , ONLY : NFRPOS   ,NSTART
USE YOMDYN1S , ONLY : NSTEP    ,TSTEP
USE YOMGDI1S , ONLY : GDI1S    ,N2DDI ,&
                      &GDIAUX1S ,N2DDIAUX
USE YOMLOG1S , ONLY : LACCUMW  ,CFOUT 

IMPLICIT NONE

#include "wrtd2cdf.intfb.h"

INTEGER(KIND=JPIM) :: KIDIA,KFDIA

! LOCAL VARIABLES

INTEGER(KIND=JPIM) :: J,IA



!     ------------------------------------------------------------------


!*       1.   PREPARING FOR WRITE OUT (COMPUTES ADITIONAL VARIABLES)
!             ------------------------------------------------------

!*       2.   ACCUMULATE 1D DIAGNOSTIC TENDENCIES.
!             ------------------------------------

DO J=1,N2DDI
  GDI1S(KIDIA:KFDIA,J,2)=GDI1S(KIDIA:KFDIA,J,2)+TSTEP*GDI1S(KIDIA:KFDIA,J,1)
ENDDO

!*       2.   AVERAGE AUXILIARY DIAGNOSTICS
!             ------------------------------------

DO J=1,N2DDIAUX
  GDIAUX1S(KIDIA:KFDIA,J,2)=GDIAUX1S(KIDIA:KFDIA,J,2)+&
   &TSTEP*GDIAUX1S(KIDIA:KFDIA,J,1)
ENDDO


!*       3.   WRITE OUT DIAGNOSTIC VARIABLES AND TENDENCIES.
!             ----------------------------------------------

IA=MOD(NSTEP-NSTART,NFRPOS)
IF (IA == 0) THEN
  IF (.NOT. LACCUMW) THEN
    IF (CFOUT=='netcdf') THEN
      CALL WRTDCDF
    ELSE
      CALL WRTD1S
    ENDIF
  ENDIF
  ! write t2m, d2m, special case for inst. data
  IF(NSTEP /= NSTART .AND. CFOUT=='netcdf' ) THEN 
    CALL WRTD2CDF
  ENDIF
ENDIF



!     ------------------------------------------------------------

RETURN
END SUBROUTINE CPEDIA1S
