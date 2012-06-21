SUBROUTINE EWRTLLCZ (KUNIT,PCV)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX   ,NSPEC2G  ,NS3D     ,NS2D
USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : NVA3D    ,NVA2D
USE YEMLAP   , ONLY : NESPZERO ,NESM0G
USE YOMMP    , ONLY : MYPROC   ,MYSETW   ,NPROCM
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
            &NSEC4    ,RSEC3    ,RSEC2
USE YOMMSC   , ONLY : NINTLEN
USE YEMCVA   , ONLY : NVA1D
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM

#ifdef DOC

!**** *EWRTLLCZ*


!     Purpose.
!     --------
!           Write a file in a mars format.

!**   Interface.
!     ----------
!        *CALL* *EWRTLLCZ*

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
!        C Fischer  : 98-05-19  Add mean wind perturbation in Aladin case
!        C Fischer  : 03-04-07  Adapt to control_vector MP
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

!     DUMMY INTEGER SCALARS
INTEGER_M, INTENT(IN) :: KUNIT
TYPE(control_vector), INTENT(IN) :: PCV

!     ------------------------------------------------------------------
INTEGER_M :: IGRIB(NSPEC2G)
INTEGER_M :: IGRIBOUT(NSPEC2G*(NS3D*NFLEVG+NS2D))

REAL_B :: ZSPA3D(NFLEVG,NSPEC2G,NS3D), ZSPA2D(NSPEC2G,NS2D)
REAL_B :: ZSPVORG(NSPEC2G,NFLEVG)&
    &,ZSPDIVG(NSPEC2G,NFLEVG)&
    &,ZSPTG(NSPEC2G,NFLEVG)&
    &,ZSPQG(NSPEC2G,NFLEVG)&
    &,ZSPP0G(NSPEC2G)&
    &,ZFPDAT(NSPEC2G)
REAL_B :: ZSPA1D(NFLEVG,2)
REAL_B, ALLOCATABLE :: ZBUF(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IDIME, IERR, IOFF, IOMASTER, IPARAM, IWORD,&
             &JFIE, JLEV, JN, JNM, JSP, JM

!     ------------------------------------------------------------------

!     1. Control
!     ----------

WRITE(NULOUT,'('' >> Sub EWRTLLCZ <<'')')
WRITE(NULOUT,'('' - write to unit = '',I10)') KUNIT

IOMASTER=1
!     ------------------------------------------------------------------

!     2. From IFS format to mars format
!     ---------------------------------

IF (MYPROC == IOMASTER) THEN
  ALLOCATE(ZBUF(PCV%nsizeg))
ELSE
  ALLOCATE(ZBUF(1))
ENDIF

CALL GATHER_CTLVEC(PCV,IOMASTER,ZBUF)

!     2.1 Decompose the state vector into 3D fields
!           (ZSPA3D) and 2D field (ZSPA2D)

IF (MYPROC == IOMASTER) THEN
  IDIME=0
  DO JFIE=1,NS2D
    IF(NVA2D(JFIE) == 1) THEN
      DO JNM=1,NSPEC2G
        IDIME=IDIME+1
        ZSPA2D(JNM,JFIE)=ZBUF(IDIME)
      ENDDO
    ENDIF
  ENDDO

  DO JFIE=1,NS3D
    IF(NVA3D(JFIE) == 1) THEN
      DO JNM=1,NSPEC2G
        DO JLEV=1,NFLEVG
          IDIME=IDIME+1
          ZSPA3D(JLEV,JNM,JFIE)=ZBUF(IDIME)
        ENDDO
      ENDDO
    ENDIF
  ENDDO

  DO JFIE=1,2
    DO JLEV=1,NFLEVG
      IF (NVA1D(JFIE,JLEV) == 1) THEN
        IDIME=IDIME+1
        ZSPA1D(JLEV,JFIE)=ZBUF(IDIME)
      ENDIF
    ENDDO
  ENDDO

!     2.2 Decompose the 3D fields into vor, div, t, q, and
!         the 2D field into p0 (ALSO CHANGE SPECTRAL ORDERING)

  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZSPVORG(JSP,JLEV)=ZSPA3D(JLEV,JSP,1)
      ZSPDIVG(JSP,JLEV)=ZSPA3D(JLEV,JSP,2)
      ZSPTG  (JSP,JLEV)=ZSPA3D(JLEV,JSP,3)
      ZSPQG  (JSP,JLEV)=ZSPA3D(JLEV,JSP,4)
    ENDDO

    DO JN=1,2*(NSMAX+1)
      ZSPVORG(NESPZERO(JN),JLEV)=_ZERO_
      ZSPDIVG(NESPZERO(JN),JLEV)=_ZERO_
      ZSPTG  (NESPZERO(JN),JLEV)=_ZERO_
      ZSPQG  (NESPZERO(JN),JLEV)=_ZERO_
    ENDDO

    DO JM=0,NMSMAX
      ZSPVORG(NESM0G(JM)+1,JLEV)=_ZERO_
      ZSPVORG(NESM0G(JM)+3,JLEV)=_ZERO_
      ZSPDIVG(NESM0G(JM)+1,JLEV)=_ZERO_
      ZSPDIVG(NESM0G(JM)+3,JLEV)=_ZERO_
      ZSPTG  (NESM0G(JM)+1,JLEV)=_ZERO_
      ZSPTG  (NESM0G(JM)+3,JLEV)=_ZERO_
      ZSPQG  (NESM0G(JM)+1,JLEV)=_ZERO_
      ZSPQG  (NESM0G(JM)+3,JLEV)=_ZERO_
    ENDDO
  ENDDO

  DO JSP=1,NSPEC2G
    ZSPP0G(JSP)=ZSPA2D(JSP,1)
  ENDDO
  DO JN=1,2*(NSMAX+1)
    ZSPP0G(NESPZERO(JN))=_ZERO_
  ENDDO
  DO JM=0,NMSMAX
    ZSPP0G(NESM0G(JM)+1)=_ZERO_
    ZSPP0G(NESM0G(JM)+3)=_ZERO_
  ENDDO

!     2.4 Write the singular vectors in GRIB format

!     Control

!      WRITE(NULOUT,'('' >> WRTLCZTL: NSEC1'')')
!      DO JN=1,55
!        WRITE(NULOUT,'('' NSEC1('',I2,'')='',I9)') JN,NSEC1(JN)
!      ENDDO

  IOFF=0

!     - vorticity

  IPARAM=138
  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZFPDAT(JSP)=ZSPVORG(JSP,JLEV)
    ENDDO
    CALL MODNSEC(IPARAM,JLEV,'SH','ML',ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> EWRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('EWRTLLCZ: GRIBEX ERROR')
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
    CALL MODNSEC(IPARAM,JLEV,'SH','ML',ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> EWRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('EWRTLLCZ: GRIBEX ERROR')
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
    CALL MODNSEC(IPARAM,JLEV,'SH','ML',ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> EWRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('EWRTLLCZ: GRIBEX ERROR')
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
  CALL MODNSEC(IPARAM,JLEV,'SH','ML',ZFPDAT)
!       CALL GRSVCK(0)
  CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
   &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
  IF (IERR > 0) THEN
    WRITE(NULOUT,'('' >> EWRTLLCZ: GRIBEX ERROR'')')
    WRITE(NULOUT,'(''             IERR='',I9)') IERR
    CALL ABOR1('EWRTLLCZ: GRIBEX ERROR')
  ENDIF
  IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
  IOFF = IOFF+IWORD

!     - specific humidity

  IPARAM=133
  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZFPDAT(JSP)=ZSPQG(JSP,JLEV)
    ENDDO
    CALL MODNSEC(IPARAM,JLEV,'SH','ML',ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> EWRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('EWRTLLCZ: GRIBEX ERROR')
    ENDIF
    IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
    IOFF = IOFF+IWORD
  ENDDO
  CALL PBWRITE(KUNIT,IGRIBOUT,IOFF*NINTLEN,IERR)
  IF( IERR < 0 )THEN
    WRITE(NULOUT,'('' >> EWRTLLCZ: PBWRITE ERROR'')')
    WRITE(NULOUT,'('' IPARAM,JLEV,IERR='',3(1X,I9))')IPARAM,JLEV,IERR
    CALL ABOR1(' EWRTLLCZ: PBWRITE ERROR')
  ENDIF

!     - mean wind

  IPARAM=131
  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G,2
      ZFPDAT(JSP)=ZSPA1D(JLEV,1)
      ZFPDAT(JSP+1)=ZSPA1D(JLEV,2)
    ENDDO
    CALL MODNSEC(IPARAM,JLEV,'SH','ML',ZFPDAT)
!         CALL GRSVCK(0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     &ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)
    IF (IERR > 0) THEN
      WRITE(NULOUT,'('' >> EWRTLLCZ: GRIBEX ERROR'')')
      WRITE(NULOUT,'(''             IERR='',I9)') IERR
      CALL ABOR1('EWRTLLCZ: GRIBEX ERROR')
    ENDIF
    IGRIBOUT(IOFF+1:IOFF+IWORD)=IGRIB(1:IWORD)
    IOFF = IOFF+IWORD
  ENDDO

ENDIF

DEALLOCATE(ZBUF)
!     -----------------------------------------------------------------
RETURN
END SUBROUTINE EWRTLLCZ
