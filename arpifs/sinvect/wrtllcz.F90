SUBROUTINE WRTLLCZ (KUNIT,PVEIG)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NSEFRE   ,NSPEC2G  ,NS3D     ,NS2D
USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : NVADIM   ,NVA3D    ,NVA2D
USE YOMLAP   , ONLY : NSPINDXG ,NSPZERO
USE YOMMP    , ONLY : MYPROC   ,MYSETW   ,NPROCM
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,RSEC2
USE YOMMSC   , ONLY : NINTLEN

#ifdef DOC

!**** *WRTLLCZ*


!     Purpose.
!     --------
!           Write a file in a mars format.

!**   Interface.
!     ----------
!        *CALL* *WRTLLCZ*

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Reference.
!     ----------
!        ECMWF research department documentation of the IFS

!     Author.
!     -------
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original   : 92-10-15
!        R Buizza   : 93-10-25
!        L. Isaksen : 95-06-06  Reordering of spectral arrays
!        L. Isaksen : 96-05-05  Adapted for Message Passing
!        R. Buizza  : 96-06-05  Output in GRIB format
!        M. Hamrud  : 02-01-10  Change from obsolete MODNSEC to PREGRBENC
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KUNIT
REAL_B :: PVEIG(NVADIM)


!     ------------------------------------------------------------------
INTEGER_M :: IGRIB(NSPEC2G)
INTEGER_M :: IGRIBOUT(NSPEC2G*(NS3D*NFLEVG+NS2D))
INTEGER_M :: ISEC0(SIZE(NSEC0)),ISEC1(SIZE(NSEC1)),ISEC2(SIZE(NSEC2SPM))
INTEGER_M :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))

REAL_B :: ZSPA3D(NFLEVG,NSEFRE,NS3D), ZSPA2D(NSEFRE,NS2D)
REAL_B :: ZSPVORG(NSPEC2G,NFLEVG)&
    &,ZSPDIVG(NSPEC2G,NFLEVG)&
    &,ZSPTG(NSPEC2G,NFLEVG)&
    &,ZSPQG(NSPEC2G,NFLEVG)&
    &,ZSPP0G(NSPEC2G)&
    &,ZFPDAT(NSPEC2G)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIME, IERR, IOFF, IOMASTER, IPARAM, IWORD,&
             &JFIE, JLEV, JN, JNM, JSP

INTERFACE
#include "pregrbenc.h"
END INTERFACE

!     ------------------------------------------------------------------

!     1. Control
!     ----------

WRITE(NULOUT,'('' >> Sub WRTLLCZ <<'')')
WRITE(NULOUT,'('' - write to unit = '',I10)') KUNIT
!     ------------------------------------------------------------------

!     2. From IFS format to mars format
!     ---------------------------------

!     2.1 Decompose the state vector PVEIG into 3D fields
!           (ZSPA3D) and 2D field (ZSPA2D)

IDIME=0
DO JFIE=1,NS3D
  IF(NVA3D(JFIE) == 1) THEN
    DO JNM=1,NSEFRE
      DO JLEV=1,NFLEVG
        IDIME=IDIME+1
        ZSPA3D(JLEV,JNM,JFIE)=PVEIG(IDIME)
      ENDDO
    ENDDO
  ENDIF
ENDDO

DO JFIE=1,NS2D
  IF(NVA2D(JFIE) == 1) THEN
    DO JNM=1,NSEFRE
      IDIME=IDIME+1
      ZSPA2D(JNM,JFIE)=PVEIG(IDIME)
    ENDDO
  ENDIF
ENDDO

IF(IDIME /= NVADIM) THEN
  WRITE(NULOUT,'('' ERROR NALAN1 IDIME /= NVADIM'')')
  CALL ABOR1('WRTLLCZ: ABOR1 CALLED')
ENDIF

!     2.2 Decompose the 3D fields into vor, div, t, q, and
!         the 2D field into p0 (ALSO CHANGE SPECTRAL ORDERING)

DO JLEV=1,NFLEVG
  DO JSP=1,NSEFRE
    ZSPVORG(NSPINDXG(JSP),JLEV)=ZSPA3D(JLEV,JSP,1)
    ZSPDIVG(NSPINDXG(JSP),JLEV)=ZSPA3D(JLEV,JSP,2)
    ZSPTG  (NSPINDXG(JSP),JLEV)=ZSPA3D(JLEV,JSP,3)
    ZSPQG  (NSPINDXG(JSP),JLEV)=ZSPA3D(JLEV,JSP,4)
  ENDDO
  IF (MYSETW == NPROCM(0)) THEN
    DO JN=0,NSMAX
      ZSPVORG(NSPZERO(JN),JLEV)=_ZERO_
      ZSPDIVG(NSPZERO(JN),JLEV)=_ZERO_
      ZSPTG  (NSPZERO(JN),JLEV)=_ZERO_
      ZSPQG  (NSPZERO(JN),JLEV)=_ZERO_
    ENDDO
  ENDIF
ENDDO

DO JSP=1,NSEFRE
  ZSPP0G(NSPINDXG(JSP))=ZSPA2D(JSP,1)
ENDDO
IF (MYSETW == NPROCM(0)) THEN
  DO JN=0,NSMAX
    ZSPP0G(NSPZERO(JN))=_ZERO_
  ENDDO
ENDIF

!     2.4 Write the singular vectors in GRIB format 

IOMASTER=1

!     Control

!      WRITE(NULOUT,'('' >> WRTLCZTL: ISEC1'')')
!      DO JN=1,55
!        WRITE(NULOUT,'('' ISEC1('',I2,'')='',I9)') JN,ISEC1(JN)
!      ENDDO
IF (MYPROC == IOMASTER) THEN
  IOFF=0

!     - vorticity

  IPARAM=138
  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZFPDAT(JSP)=ZSPVORG(JSP,JLEV)
    ENDDO
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> WRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('WRTLLCZ: GRIBEX ERROR')
    ENDIF
    IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
    IOFF = IOFF+IWORD
  ENDDO

!     - divergence

  IPARAM=155
  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZFPDAT(JSP)=ZSPDIVG(JSP,JLEV)
    ENDDO
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> WRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('WRTLLCZ: GRIBEX ERROR')
    ENDIF
    IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
    IOFF = IOFF+IWORD
  ENDDO

!     - temperature

  IPARAM=130
  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZFPDAT(JSP)=ZSPTG(JSP,JLEV)
    ENDDO
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> WRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('WRTLLCZ: GRIBEX ERROR')
    ENDIF
    IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
    IOFF = IOFF+IWORD
  ENDDO

!     - ln(surface pressure)

  IPARAM=152
  JLEV=1
  DO JSP=1,NSPEC2G
    ZFPDAT(JSP)=ZSPP0G(JSP)
  ENDDO
  CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
   & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
   & ZFPDAT)
!       CALL GRSVCK(0)
  CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
   &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
  IF (IERR > 0) THEN
    WRITE(NULOUT,'('' >> WRTLLCZ: GRIBEX ERROR'')')
    WRITE(NULOUT,'(''             IERR='',I9)') IERR
    CALL ABOR1('WRTLLCZ: GRIBEX ERROR')
  ENDIF
  IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
  IOFF = IOFF+IWORD

!     - specific humidity

  IPARAM=133
  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZFPDAT(JSP)=ZSPQG(JSP,JLEV)
    ENDDO
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(ISEC0,ISEC1,ISEC2,RSEC2,ISEC3,RSEC3,ISEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> WRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('WRTLLCZ: GRIBEX ERROR')
    ENDIF
    IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
    IOFF = IOFF+IWORD
  ENDDO
  CALL PBWRITE(KUNIT,IGRIBOUT,IOFF*NINTLEN,IERR)
  IF( IERR < 0 )THEN
    WRITE(NULOUT,'('' >> WRTLLCZ: PBWRITE ERROR'')')
    WRITE(NULOUT,'('' IPARAM,JLEV,IERR='',3(1X,I9))') IPARAM,JLEV,IERR
    CALL ABOR1(' WRTLLCZ: PBWRITE ERROR')
  ENDIF
ENDIF
!     -----------------------------------------------------------------
RETURN
END SUBROUTINE WRTLLCZ
