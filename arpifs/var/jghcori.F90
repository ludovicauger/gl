SUBROUTINE JGHCORI(LDTOUQ,PSPVOR,PSPDIV,PSPT,PSPQ,PSPO3,PSPSP,&
                   &KSPSTA,KSPEND,KVALUE)

!**** *JGHCORI*   - DIVISION OF NORMALISED BACKGROUND ERRORS
!                   IN SPECTRAL SPACE, FOR A GIVEN ZONAL WAVENUMBER,
!                   BY SQRT OF HORIZONTAL INVERSE CORRELATION MATRIX.

!     PURPOSE.
!     --------

!        Multitasked multiplication by background covariance matrix

!**   INTERFACE.
!     ----------

!        *CALL* *JGHCORI(...)*

!        INPUT:
!               LDTOUQ : .TRUE. The Q field may be modified
!                        .FALSE. The Q field is not touched
!               PSPVOR : Vorticity
!               PSPDIV : Divergence 
!               PSPT   : Temperature
!               PSPQ   : Humidity
!               PSPO3  : Ozone
!               PSPSP  : Surface Pressure
!               KSPSTA : First spectral coefficient treated
!               KSPEND : Last spectral coefficient treated
!               KVALUE : JN-values for each spectral coefficient

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        F. Bouttier Meteo-France, using JGHCOR written by
!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        ORIGINAL    94-10-10.
!        L.Isaksen   95-06-06  Reordering of spectral arrays
!        Mats Hamrud 95-12-15  Remove NFGM .ne. 1, cleaning
!        L.Isaksen   96-05-05  Adapted for Message Passing
!        E. Holm     97-09-05  Ozone included
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,LSPO3
USE YOMJG    , ONLY : LNOQ     ,FGSCNM
USE YOMMP    , ONLY : MYLEVS, NPSP

IMPLICIT NONE

LOGICAL,INTENT(IN) :: LDTOUQ
INTEGER_M,INTENT(IN) :: KSPSTA,KSPEND,KVALUE(:)
REAL_B,INTENT(INOUT) :: PSPVOR(:,:),PSPDIV(:,:)
REAL_B,INTENT(INOUT) :: PSPT(:,:),PSPQ(:,:),PSPO3(:,:),PSPSP(:)
! === END OF INTERFACE BLOCK ===

!     LOCAL INTEGER SCALARS
INTEGER_M :: ILV, IN, JLV, JNM



!-----------------------------------------------------------------

!*    1.    DIVISION BY SQRT OF HORIZONTAL INVERSE CORRELATIONS
!           ---------------------------------------------------
CALL GSTATS(1096,0)
!$OMP PARALLEL DO PRIVATE(JNM,IN,JLV,ILV)
DO JNM=KSPSTA,KSPEND
  IN=KVALUE(JNM)
  DO JLV=1,NFLEVL
    ILV=MYLEVS(JLV)
    PSPVOR(JLV,JNM) = PSPVOR(JLV,JNM)/FGSCNM%VOR(ILV,IN)
    PSPDIV(JLV,JNM) = PSPDIV(JLV,JNM)/FGSCNM%DIV(ILV,IN)
    PSPT(JLV,JNM)   = PSPT(JLV,JNM)  /FGSCNM%TU (ILV,IN)
    IF (LDTOUQ .AND. .NOT.LNOQ) THEN
      PSPQ(JLV,JNM) = PSPQ(JLV,JNM)/FGSCNM%Q(ILV,IN)
    ENDIF
    IF (LSPO3) THEN
      PSPO3(JLV,JNM) = PSPO3(JLV,JNM)/FGSCNM%O3(ILV,IN)
    ENDIF
  ENDDO
  IF(NPSP == 1) THEN
    PSPSP(JNM) = PSPSP(JNM)/FGSCNM%PSU(IN)
  ENDIF
ENDDO
!$OMP END PARALLEL DO
CALL GSTATS(1096,1)


!     ------------------------------------------------------------------

RETURN
END SUBROUTINE JGHCORI
