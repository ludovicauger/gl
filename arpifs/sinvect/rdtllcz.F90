SUBROUTINE RDTLLCZ(YDGEOMETRY,YD_IOSTREAM,YD_PCV)

!**** *RDTLLCZ*

!     Purpose.
!     --------
!           Read from the files of the perturbations computed in conf 601
!     a field, and construct a state vector.

!**   Interface.
!     ----------
!        *CALL* *RDTLLCZ*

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
!      Roberto Buizza :                   *ECMWF*
!      Original : 92-10-10

!     Modifications.
!     --------------
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      01-May-2006 Generalized IO scheme
!      M.Fisher 15-Feb-2013 CVA_DATA
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIMF  , ONLY : YRDIMF
USE YOMLUN   , ONLY : NULOUT
USE YOMCVA   , ONLY : CVA_DATA
USE YOMGRIB  , ONLY : NGRBLNSP, NGRBSP3
USE YOMLCZ   , ONLY : NRITZREAD, NRITZNUMB, NRITZGBH1, NRITZGBH2
USE CONTROL_VECTORS
USE CONTROL_VECTORS_COMM_MOD
USE IOSTREAM_MIX , ONLY : SETUP_IOREQUEST, IO_GET, IO_INQUIRE,&
 &  TYPE_IOSTREAM, TYPE_IOREQUEST, CLOSE_IOREQUEST
USE MPL_MODULE

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)      :: YDGEOMETRY
TYPE(TYPE_IOSTREAM) ,INTENT(INOUT) :: YD_IOSTREAM
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PCV 
!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZSPA3(YDGEOMETRY%YRDIMV%NFLEVL,YDGEOMETRY%YRDIM%NSPEC2,YRDIMF%NS3D), &
 &  ZSPA2(YDGEOMETRY%YRDIM%NSPEC2,CVA_DATA%NVA2D)
INTEGER(KIND=JPIM) :: IGRIB3D(YRDIMF%NS3D),IGRIB2D(1)
INTEGER(KIND=JPIM) :: II, JF,JS,JL,I2D,I3D
TYPE(TYPE_IOREQUEST) :: YL_IOREQUEST

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!     1. Read from file KUNIT written by NALAN1
!     -------------------------------------------

IF (LHOOK) CALL DR_HOOK('RDTLLCZ',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NRESOL=>YDDIM%NRESOL, NSPEC2=>YDDIM%NSPEC2, &
 & NS3D=>YRDIMF%NS3D, &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & NPSP=>YDMP%NPSP)

!     1.1 Read record with informations

WRITE(NULOUT,'('' >> Sub RDTLLCZ <<'')')

!     1.2 Read a singular vector

!     - vorticity

I2D = 1
IGRIB2D(I2D) = NGRBLNSP
I3D = NS3D
IGRIB3D(1:I3D) = NGRBSP3(1:I3D)

CALL SETUP_IOREQUEST(YL_IOREQUEST,'SPECTRAL_FIELDS',LDGRIB=.TRUE.,KRESOL=NRESOL,&
 & KGRIB3D=IGRIB3D(1:I3D),KGRIB2D=IGRIB2D(1:I2D),CDLEVTYPE='ML',KCHUNKSIZE=1)
CALL IO_GET(YD_IOSTREAM,YL_IOREQUEST,PR2=ZSPA2,PR3=ZSPA3)
CALL IO_INQUIRE(YD_IOSTREAM,YL_IOREQUEST,LDREAD=.FALSE.,&
 & KSVCOMP=NRITZREAD,KNUMB=NRITZNUMB,KRITZ1=NRITZGBH1,KRITZ2=NRITZGBH2)
CALL CLOSE_IOREQUEST(YL_IOREQUEST)

!     -----------------------------------------------------------------

!*    5.    

IF (YD_PCV%LINITCV) THEN
  II=0
  IF (NPSP==1) THEN
    DO JF=1,CVA_DATA%NVA2D
      DO JS=1,NSPEC2
        II=II+1
        YD_PCV%INITCV%DATA(II)=ZSPA2(JS,JF)
      ENDDO
    ENDDO
  ENDIF
  IF (NS3D > CVA_DATA%NVA3D) THEN
    CALL ABOR1('CAIN: UNEXPECTED INCONSITENCY NS3D > CVA_DATA%NVA3D ')
  ENDIF
  DO JF=1,NS3D
    DO JS=1,NSPEC2
      DO JL=1,NFLEVL
        II=II+1
        YD_PCV%INITCV%DATA(II)=ZSPA3(JL,JS,JF)
      ENDDO
    ENDDO
  ENDDO
ELSE
  CALL ABOR1('RDTLLCZ:LINITCV FALSE')
ENDIF

!     -----------------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('RDTLLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE RDTLLCZ
