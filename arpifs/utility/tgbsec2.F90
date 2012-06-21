SUBROUTINE TGBSEC2(KSEC2,KLEN2,PSEC2,KLENR2,KUQUAD,KUDGL,KUDLON,&
                   &KUSMAX,KUSTTYP,PSTRET,PMUCEN,PLOCEN,KUHTYP,&
                   &KULOEN,KDIMLOEN,KUFLEV,PVALH,PVBH,KLEVMN,&
                   &KLEVMX,KULOUT)


#include "tsmbkind.h"

USE YOMCST   , ONLY : RPI

#ifdef DOC

!**** *TGBSEC2*   - Routine to translate grib section 2 into parameters for Arpege/Aladin/Ifs

!     Purpose.
!     --------
!           Initialize geometry of model

!**   Interface.
!     ----------
!        *CALL* *TGBSEC2*

!        Explicit arguments :
!        --------------------

!           KSEC2    : grib integer section 2
!           KLEN2    : dimension of KSEC2
!           PSEC2    : grib real section 2
!           KLENR2   : dimension of PSEC2
!           KUQUAD   : gaussian quadrature
!           KUDGL    : number of latitude
!           KUDLON   : max. number of longitude
!           KUSMAX   : truncation
!           KUSTTYP  : horizontal transformation indicator
!           PSTRET   : stretching factor
!           PMUCEN   : sine of the latitude of the pole of interest
!           PLOCEN   : longitude of the pole of interest
!           KUHTYP   : grid reduction indicator
!           KULOEN   : number of longitude rows for each latitude
!           KDIMLOEN : dimension of KULOEN
!           KUFLEV   : number of vertical levels
!           PVALH    : vertical function *A*
!           PVBH     : vertical function *B*
!           KLEVMN   : lower dimension of PVALH and PVBH
!           KLEVMX   : upper dimension of PVALH and PVBH
!           KULOUT   : output unit number

!        Implicit arguments :
!        --------------------
!          common YOMCST

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUARG

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Ryad El Khatib *METEO-FRANCE*

!     Modifications.
!     --------------
!        Original : 96-01-04
!     ------------------------------------------------------------------
#endif


IMPLICIT NONE


INTEGER_M, INTENT(IN)  :: KLEN2, KLENR2, KDIMLOEN, KLEVMN, KLEVMX
INTEGER_M, INTENT(IN)  :: KULOUT, KSEC2(KLEN2)
REAL_B,    INTENT(IN)  :: PSEC2(KLENR2)
INTEGER_M, INTENT(OUT) :: KUQUAD, KUDGL, KUDLON, KUSMAX, KUSTTYP
INTEGER_M, INTENT(OUT) :: KUHTYP, KULOEN(KDIMLOEN), KUFLEV
REAL_B,    INTENT(OUT) :: PSTRET, PMUCEN, PLOCEN
REAL_B,    INTENT(OUT) :: PVALH(KLEVMN:KLEVMX), PVBH(KLEVMN:KLEVMX)

!     LOCAL INTEGER SCALARS
INTEGER_M :: JLEV, JLON


!      ----------------------------------------------------------------

!*       1.    HORIZONTAL DEFINITION
!              ---------------------

IF    (KSEC2(1) ==  0) THEN
ELSEIF(KSEC2(1) ==  4) THEN      ! Gaussian latitude/longitude grid
  KUQUAD=1
  KUDGL =KSEC2(3)
  IF (KUDGL > KDIMLOEN) THEN
    WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!'
    WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR '
    CALL ABOR1('TGBSEC2: ABOR1 CALLED')
  ENDIF
  KUDLON=2*KSEC2(3)
  KUSMAX=-999
  KUSTTYP=1
  PSTRET=_ONE_
  PMUCEN=_ONE_
  PLOCEN=_ZERO_
  IF(KSEC2(17) == 0) THEN
    KUHTYP=0
    DO JLON=1,KUDGL
      KULOEN(JLON)=KUDLON
    ENDDO
  ELSE
    KUHTYP=2
    DO JLON=1,KUDGL
      KULOEN(JLON)=KSEC2(22+JLON)
    ENDDO
  ENDIF
ELSEIF(KSEC2(1) == 14) THEN      ! Rotated gaussian latitude/longitude grid
  KUQUAD=1
  KUDGL =KSEC2(3)
  IF (KUDGL > KDIMLOEN) THEN
    WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!'
    WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR '
    CALL ABOR1('TGBSEC2: ABOR1 CALLED')
  ENDIF
  KUDLON=2*KSEC2(3)
  KUSMAX=-999
  KUSTTYP=2
  PSTRET=_ONE_
  PMUCEN=SIN(KSEC2(15)*RPI/(1000._JPRB*180._JPRB))
  PLOCEN=KSEC2(16)*RPI/(1000._JPRB*180._JPRB)
  IF(KSEC2(17) == 0) THEN
    KUHTYP=0
    DO JLON=1,KUDGL
      KULOEN(JLON)=KUDLON
    ENDDO
  ELSE
    KUHTYP=2
    DO JLON=1,KUDGL
      KULOEN(JLON)=KSEC2(22+JLON)
    ENDDO
  ENDIF
ELSEIF(KSEC2(1) == 24) THEN      ! Stretched gaussian latitude/longitude grid
  KUQUAD=1
  KUDGL =KSEC2(3)
  IF (KUDGL > KDIMLOEN) THEN
    WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!'
    WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR '
    CALL ABOR1('TGBSEC2: ABOR1 CALLED')
  ENDIF
  KUDLON=2*KSEC2(3)
  KUSMAX=-999
  KUSTTYP=1
  PSTRET=PSEC2(2)
  PMUCEN=_ONE_
  PLOCEN=_ZERO_
  IF(KSEC2(17) == 0) THEN
    KUHTYP=0
    DO JLON=1,KUDGL
      KULOEN(JLON)=KUDLON
    ENDDO
  ELSE
    KUHTYP=2
    DO JLON=1,KUDGL
      KULOEN(JLON)=KSEC2(22+JLON)
    ENDDO
  ENDIF
ELSEIF(KSEC2(1) == 34) THEN      ! Stretched and rotated gaussian latitude/longitude grid
  KUQUAD=1
  KUDGL =KSEC2(3)
  IF (KUDGL > KDIMLOEN) THEN
    WRITE(KULOUT,*) ' KDIMLOEN IS UNDER-DIMENSIONNED !!'
    WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR '
    CALL ABOR1('TGBSEC2: ABOR1 CALLED')
  ENDIF
  KUDLON=2*KSEC2(3)
  KUSMAX=-999
  KUSTTYP=2
  PSTRET=PSEC2(2)
  PMUCEN=SIN(KSEC2(15)*RPI/(1000._JPRB*180._JPRB))
  PLOCEN=KSEC2(16)*RPI/(1000._JPRB*180._JPRB)
  IF(KSEC2(17) == 0) THEN
    KUHTYP=0
    DO JLON=1,KUDGL
      KULOEN(JLON)=KUDLON
    ENDDO
  ELSE
    KUHTYP=2
    DO JLON=1,KUDGL
      KULOEN(JLON)=KSEC2(22+JLON)
    ENDDO
  ENDIF
ELSEIF(KSEC2(1) == 50) THEN      ! Spherical harmonic coefficients
  KUQUAD=-999
  KUDGL =-999
  KUDLON=-999
  KUSMAX=KSEC2(2)
  KUSTTYP=1
  PSTRET=_ONE_
  PMUCEN=_ONE_
  PLOCEN=_ZERO_
  KUHTYP=-999
ELSEIF(KSEC2(1) == 60) THEN      ! Rotated spherical harmonic coefficients
  KUQUAD=-999
  KUDGL =-999
  KUDLON=-999
  KUSMAX=KSEC2(2)
  KUSTTYP=2
  PSTRET=_ONE_
  PMUCEN=SIN(KSEC2(15)*RPI/(1000._JPRB*180._JPRB))
  PLOCEN=KSEC2(16)*RPI/(1000._JPRB*180._JPRB)
  KUHTYP=-999
ELSEIF(KSEC2(1) == 70) THEN     ! Stretched spherical harmonic coefficients
  KUQUAD=-999
  KUDGL =-999
  KUDLON=-999
  KUSMAX=KSEC2(2)
  KUSTTYP=1
  PSTRET=PSEC2(2)
  PMUCEN=_ONE_
  PLOCEN=_ZERO_
  KUHTYP=-999
ELSEIF(KSEC2(1) == 80) THEN    ! Stretched and rotated spherical harmonic coefficients
  KUQUAD=-999
  KUDGL =-999
  KUDLON=-999
  KUSMAX=KSEC2(2)
  KUSTTYP=2
  PSTRET=PSEC2(2)
  PMUCEN=SIN(KSEC2(15)*RPI/(1000._JPRB*180._JPRB))
  PLOCEN=KSEC2(16)*RPI/(1000._JPRB*180._JPRB)
  KUHTYP=-999
ELSE
ENDIF

!*       2.    VERTICAL DEFINITION
!              -------------------

KUFLEV=KSEC2(12)/2-1
IF (KUFLEV > KLEVMX) THEN
  WRITE(KULOUT,*) ' KLEVMX IS UNDER-DIMENSIONNED !!'
  WRITE(KULOUT,*) ' THIS IS AN INTERNAL ERROR '
  CALL ABOR1('TGBSEC2: ABOR1 CALLED')
ENDIF
IF (KLEVMN /= 0) THEN
  WRITE(KULOUT,*) ' INTERNAL ERROR ON KLEVMN '
  CALL ABOR1('TGBSEC2: ABOR1 CALLED')
ENDIF
DO JLEV=0,KUFLEV
  PVALH(JLEV)=PSEC2(JLEV+11)
  PVBH (JLEV)=PSEC2(JLEV+11+KUFLEV+1)
ENDDO

RETURN
END SUBROUTINE TGBSEC2


