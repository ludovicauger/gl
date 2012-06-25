SUBROUTINE EWRTLLCZ (KUNIT,YD_PCV)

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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        A.Bogatchev   08-Oct-2004 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NSMAX    ,NMSMAX   ,NSPEC2G  ,NS3D     ,NS2D
USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : NVA3D    ,NVA2D    ,NVA1D
USE YEMLAP   , ONLY : NESPZERO ,NESM0G
USE YOMMP    , ONLY : MYPROC
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
 & NSEC4    ,RSEC3    ,RSEC2
USE YOMMSC   , ONLY : NINTLEN
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KUNIT 
TYPE(CONTROL_VECTOR),INTENT(IN)    :: YD_PCV 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IGRIB(NSPEC2G)
INTEGER(KIND=JPIM) :: IGRIBOUT(NSPEC2G*(NS3D*NFLEVG+NS2D))
INTEGER(KIND=JPIM) :: ISEC0(SIZE(NSEC0)),ISEC1(SIZE(NSEC1)),ISEC2(SIZE(NSEC2SPM))
INTEGER(KIND=JPIM) :: ISEC3(SIZE(NSEC3)),ISEC4(SIZE(NSEC4))

REAL(KIND=JPRB) :: ZSPA3D(NFLEVG,NSPEC2G,NS3D), ZSPA2D(NSPEC2G,NS2D)
REAL(KIND=JPRB) :: ZSPVORG(NSPEC2G,NFLEVG)&
 & ,ZSPDIVG(NSPEC2G,NFLEVG)&
 & ,ZSPTG(NSPEC2G,NFLEVG)&
 & ,ZSPQG(NSPEC2G,NFLEVG)&
 & ,ZSPP0G(NSPEC2G)&
 & ,ZFPDAT(NSPEC2G)  
REAL(KIND=JPRB) :: ZSPA1D(NFLEVG,2)
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)

INTEGER(KIND=JPIM) :: IDIME, IERR, IOFF, IOMASTER, IPARAM, IWORD,&
 & JFIE, JLEV, JN, JNM, JSP, JM  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "pregrbenc.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('EWRTLLCZ',0,ZHOOK_HANDLE)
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
  ALLOCATE(ZBUF(YD_PCV%nsizeg))
ELSE
  ALLOCATE(ZBUF(1))
ENDIF

CALL GATHER_CTLVEC(YD_PCV,IOMASTER,ZBUF)

!     2.1 Decompose the state vector into 3D fields
!           (ZSPA3D) and 2D field (ZSPA2D)

IF (MYPROC == IOMASTER) THEN
  IDIME=0
  DO JFIE=1,NVA2D
    DO JNM=1,NSPEC2G
      IDIME=IDIME+1
      ZSPA2D(JNM,JFIE)=ZBUF(IDIME)
    ENDDO
  ENDDO

  DO JFIE=1,NVA3D
    DO JNM=1,NSPEC2G
      DO JLEV=1,NFLEVG
        IDIME=IDIME+1
        ZSPA3D(JLEV,JNM,JFIE)=ZBUF(IDIME)
      ENDDO
    ENDDO
  ENDDO

  DO JFIE=1,NVA1D
    DO JLEV=1,NFLEVG
      IDIME=IDIME+1
      ZSPA1D(JLEV,JFIE)=ZBUF(IDIME)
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
      ZSPVORG(NESPZERO(JN),JLEV)=0.0_JPRB
      ZSPDIVG(NESPZERO(JN),JLEV)=0.0_JPRB
      ZSPTG  (NESPZERO(JN),JLEV)=0.0_JPRB
      ZSPQG  (NESPZERO(JN),JLEV)=0.0_JPRB
    ENDDO

    DO JM=0,NMSMAX
      ZSPVORG(NESM0G(JM)+1,JLEV)=0.0_JPRB
      ZSPVORG(NESM0G(JM)+3,JLEV)=0.0_JPRB
      ZSPDIVG(NESM0G(JM)+1,JLEV)=0.0_JPRB
      ZSPDIVG(NESM0G(JM)+3,JLEV)=0.0_JPRB
      ZSPTG  (NESM0G(JM)+1,JLEV)=0.0_JPRB
      ZSPTG  (NESM0G(JM)+3,JLEV)=0.0_JPRB
      ZSPQG  (NESM0G(JM)+1,JLEV)=0.0_JPRB
      ZSPQG  (NESM0G(JM)+3,JLEV)=0.0_JPRB
    ENDDO
  ENDDO

  DO JSP=1,NSPEC2G
    ZSPP0G(JSP)=ZSPA2D(JSP,1)
  ENDDO
  DO JN=1,2*(NSMAX+1)
    ZSPP0G(NESPZERO(JN))=0.0_JPRB
  ENDDO
  DO JM=0,NMSMAX
    ZSPP0G(NESM0G(JM)+1)=0.0_JPRB
    ZSPP0G(NESM0G(JM)+3)=0.0_JPRB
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
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)  
!         CALL GRSVCK(0)
    CALL GSTATS(1704,0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)  
    CALL GSTATS(1704,1)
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
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)  
!         CALL GRSVCK(0)
    CALL GSTATS(1704,0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)  
    CALL GSTATS(1704,1)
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
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)  
!         CALL GRSVCK(0)
    CALL GSTATS(1704,0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)  
    CALL GSTATS(1704,1)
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
  CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
   & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
   & ZFPDAT)  
!       CALL GRSVCK(0)
  CALL GSTATS(1704,0)
  CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
   & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)  
  CALL GSTATS(1704,1)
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
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)  
!         CALL GRSVCK(0)
    CALL GSTATS(1704,0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)  
    CALL GSTATS(1704,1)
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
    CALL PREGRBENC(IPARAM,JLEV,'SH','ML',&
     & ISEC0,ISEC1,ISEC2,ISEC3,ISEC4,&
     & ZFPDAT)  
!         CALL GRSVCK(0)
    CALL GSTATS(1704,0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'C',IERR)  
    CALL GSTATS(1704,1)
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
IF (LHOOK) CALL DR_HOOK('EWRTLLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE EWRTLLCZ
