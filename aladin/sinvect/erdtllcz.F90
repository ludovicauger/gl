SUBROUTINE ERDTLLCZ (KUNIT,YD_PCV)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NSPEC2G  ,NS3D     ,NS2D
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NPROC
USE YOMCVA   , ONLY : NVA3D    ,NVA2D
USE YOMMP    , ONLY : MYPROC
USE YOMGRB   , ONLY : NSEC0    ,NSEC1    ,NSEC2SPM ,NSEC3    ,&
 & NSEC4    ,RSEC3    ,RSEC2  
USE YOMMSC   , ONLY : NINTLEN
USE YEMCVA   , ONLY : NVA1D
USE YOMTAG   , ONLY : MTAGLCZ
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM
USE MPL_MODULE

#ifdef DOC

!**** *ERDTLLCZ*

!     Purpose.
!     --------
!           Read from the files of the perturbations computed in conf 601
!     a field, and construct a state vector.

!**   Interface.
!     ----------
!        *CALL* *ERDTLLCZ*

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
!        ECMWF research department documentation of the
!     "in core model"

!     Author.
!     -------
!        Roberto Buizza :                   *ECMWF*

!     Modifications.
!     --------------
!        Original : 92-10-10
!        R Buizza : 93-10-25
!        L Isaksen: 95-06-06 Reordering of spectral arrays
!        L Isaksen: 96-05-05 Adapted for Message Passing
!        R Buizza : 96-06-05 Read file in GRIB format
!        C Fischer: 98-05-19 Add mean wind perturbation in Aladin case
!        C Fischer: 03-04-07 Adapt to control_vector MP
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KUNIT 
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PCV 
!     ------------------------------------------------------------------
INTEGER(KIND=JPIM) :: IGRIB(NSPEC2G)

REAL(KIND=JPRB) :: ZSPA3D(NFLEVG,NSPEC2G,NS3D), ZSPA2D(NSPEC2G,NS2D)
REAL(KIND=JPRB) :: ZSPVORG(NSPEC2G,NFLEVG)&
 & ,ZSPDIVG(NSPEC2G,NFLEVG)&
 & ,ZSPTG(NSPEC2G,NFLEVG)&
 & ,ZSPQG(NSPEC2G,NFLEVG)&
 & ,ZSPP0G(NSPEC2G)&
 & ,ZFPDAT(NSPEC2G)  
REAL(KIND=JPRB) :: ZSPA1D(NFLEVG,2)
REAL(KIND=JPRB), ALLOCATABLE :: ZBUF(:)

INTEGER(KIND=JPIM) :: IDIME, IERR, IOMASTER, IRET, ISIZE, ITAG, IWORD, JFIE, JLEV, JNM, JSP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     1. Read from file KUNIT written by NALAN1
!     -------------------------------------------

IF (LHOOK) CALL DR_HOOK('ERDTLLCZ',0,ZHOOK_HANDLE)
IOMASTER=1

!     1.1 Read record with informations

WRITE(NULOUT,'('' >> Sub ERDTLLCZ <<'')')
WRITE(NULOUT,'('' - read from unit = '',I10)') KUNIT

!     1.2 Read a singular vector

!     - vorticity

IF (MYPROC == IOMASTER) THEN
  DO JLEV=1,NFLEVG
    CALL GSTATS(1761,0)
    CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
    CALL GSTATS(1761,1)
    IF(IRET == 0) THEN
!           CALL GRSVCK(0)
      CALL GSTATS(1703,0)
      CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
       & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)  
      CALL GSTATS(1703,1)
      DO JSP=1,NSPEC2G
        ZSPVORG(JSP,JLEV)=ZFPDAT(JSP)
      ENDDO
    ELSE
      WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - VOR'')')
      WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
      CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
    ENDIF
  ENDDO

!     - divergence

  DO JLEV=1,NFLEVG
    CALL GSTATS(1761,0)
    CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
    CALL GSTATS(1761,1)
    IF(IRET == 0) THEN
!           CALL GRSVCK(0)
      CALL GSTATS(1703,0)
      CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
       & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)  
      CALL GSTATS(1703,1)
      DO JSP=1,NSPEC2G
        ZSPDIVG(JSP,JLEV)=ZFPDAT(JSP)
      ENDDO
    ELSE
      WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - DIV'')')
      WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
      CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
    ENDIF
  ENDDO

!     - temperature

  DO JLEV=1,NFLEVG
    CALL GSTATS(1761,0)
    CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
    CALL GSTATS(1761,1)
    IF(IRET == 0) THEN
!           CALL GRSVCK(0)
      CALL GSTATS(1703,0)
      CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
       & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)  
      CALL GSTATS(1703,1)
      DO JSP=1,NSPEC2G
        ZSPTG(JSP,JLEV)=ZFPDAT(JSP)
      ENDDO
    ELSE
      WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - T'')')
      WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
      CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
    ENDIF
  ENDDO

!     - ln(surface pressure)

  CALL GSTATS(1761,0)
  CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
  CALL GSTATS(1761,1)
  IF(IRET == 0) THEN
!         CALL GRSVCK(0)
    CALL GSTATS(1703,0)
    CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
     & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)  
    CALL GSTATS(1703,1)
    DO JSP=1,NSPEC2G
      ZSPP0G(JSP)=ZFPDAT(JSP)
    ENDDO
  ELSE
    WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - ln(sp)'')')
    WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
    CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
  ENDIF

!     - specific humidity

  DO JLEV=1,NFLEVG
    CALL GSTATS(1761,0)
    CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
    CALL GSTATS(1761,1)
    IF(IRET == 0) THEN
!           CALL GRSVCK(0)
      CALL GSTATS(1703,0)
      CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
       & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)  
      CALL GSTATS(1703,1)
      DO JSP=1,NSPEC2G
        ZSPQG(JSP,JLEV)=ZFPDAT(JSP)
      ENDDO
    ELSE
      WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - Q'')')
      WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
      CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
    ENDIF
  ENDDO

!     - mean wind

  DO JLEV=1,NFLEVG
    CALL GSTATS(1761,0)
    CALL PBGRIB (KUNIT,IGRIB,NSPEC2G*NINTLEN,ISIZE,IRET)
    CALL GSTATS(1761,1)
    IF(IRET == 0) THEN
!           CALL GRSVCK(0)
      CALL GSTATS(1703,0)
      CALL GRIBEX(NSEC0,NSEC1,NSEC2SPM,RSEC2,NSEC3,RSEC3,NSEC4,&
       & ZFPDAT,NSPEC2G,IGRIB,NSPEC2G,IWORD,'D',IERR)  
      CALL GSTATS(1703,1)
      DO JSP=1,NSPEC2G,2
        ZSPA1D(JLEV,1)=ZFPDAT(JSP)
        ZSPA1D(JLEV,2)=ZFPDAT(JSP+1)
      ENDDO
    ELSE
      WRITE(NULOUT,'('' >> ERDTLLCZ: PBGRIB ERROR - DIV'')')
      WRITE(NULOUT,'(''   IRET NE 0 - IRET='',I9)') IRET
      CALL ABOR1('ERDTLLCZ: PBGRIB ERROR')
    ENDIF
  ENDDO

!     Control

!        WRITE(NULOUT,'('' >> RDTLCZTL: NSEC1'')')
!        DO JN=1,55
!          WRITE(NULOUT,'('' NSEC1('',I2,'')='',I9)') JN,NSEC1(JN)
!        ENDDO
!     -----------------------------------------------------------------

!     2. From Ensemble format to Lanczos ifs format

  DO JLEV=1,NFLEVG
    DO JSP=1,NSPEC2G
      ZSPA3D(JLEV,JSP,1)=ZSPVORG(JSP,JLEV)
      ZSPA3D(JLEV,JSP,2)=ZSPDIVG(JSP,JLEV)
      ZSPA3D(JLEV,JSP,3)=ZSPTG  (JSP,JLEV)
      ZSPA3D(JLEV,JSP,4)=ZSPQG  (JSP,JLEV)
    ENDDO
  ENDDO

  DO JSP=1,NSPEC2G
    ZSPA2D(JSP,1)=ZSPP0G(JSP)
  ENDDO
!     -----------------------------------------------------------------

!     3. Inverse of the decomposition of the state vector PVEIG into
!        3D fields (ZSPA3D) and 2D field (ZSPA2D)

  ALLOCATE(ZBUF(YD_PCV%NSIZEG))

  IDIME=0
  DO JFIE=1,NVA2D
    DO JNM=1,NSPEC2G
      IDIME=IDIME+1
      ZBUF(IDIME)=ZSPA2D(JNM,JFIE)
    ENDDO
  ENDDO

  DO JFIE=1,NVA3D
    DO JNM=1,NSPEC2G
      DO JLEV=1,NFLEVG
        IDIME=IDIME+1
        ZBUF(IDIME)=ZSPA3D(JLEV,JNM,JFIE)
      ENDDO
    ENDDO
  ENDDO

  DO JFIE=1,NVA1D
    DO JLEV=1,NFLEVG
      IDIME=IDIME+1
      ZBUF(IDIME)=ZSPA1D(JLEV,JFIE)
    ENDDO
  ENDDO

ELSE
  ALLOCATE(ZBUF(1))
ENDIF

!     -----------------------------------------------------------------

!     4. Communicate NSEC1 to other PE's. 
!        AT the moment only NSEC1 is
!        used, and it has the hard coded dimension of 100 !!!

IF (NPROC>1) THEN
  ITAG=MTAGLCZ
  CALL MPL_BROADCAST(NSEC1(1:100),KROOT=IOMASTER,KTAG=ITAG,&
   & CDSTRING='RDTLLCZ:')  
ENDIF

!     -----------------------------------------------------------------

!*    5.    Message pass PVEIG

CALL SCATTER_CTLVEC(YD_PCV,IOMASTER,ZBUF)

DEALLOCATE(ZBUF)

!     -----------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ERDTLLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE ERDTLLCZ
