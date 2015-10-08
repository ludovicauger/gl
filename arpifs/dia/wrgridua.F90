SUBROUTINE WRGRIDUA(YDGEOMETRY,YDGFL,YDSURF,YDFACTX)

!**** *WRGRIDUA*  - Write out grid-point fields (GFL) to FA file

!     Purpose.
!     --------
!        To write out grid-point fields (GFL) to FA file           

!**   Interface.
!     ----------
!        *CALL* *WRGRIDUA*

!        Explicit arguments :  
!        ------------------

!        KFILE : an indicator for which  file is to be read         

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
!        Revised data flow in IFS/Arpege (By Mats Hamrud)
!        Arpege/Aladin files package (J. Clochard, R. El Khatib, D. Paradis)

!     Author.
!     -------
!        *Meteo-France*

!     Modifications.
!     --------------
!        Original : 01-03-21 S. Ivatek-Sahdan
!        02-09-30 P. Smolikova - interface to INI2SCAN2M for d4 in NH
!        R. El Khatib 03-08-06 gfl.
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P.Marguinaud  14-Jan-2011 Use WRGRIDUA_MOD
!        P.Marguinaud  11-Sep-2012 Use IOFLDDESC_MOD
!        P.Marguinaud  10-Oct-2013 Use FACTX
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE SURFACE_FIELDS_MIX , ONLY : TSURF
USE YOMGFL  , ONLY : TGFL
USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE IOGRIDUA_MOD, ONLY : IOGRIDUA_COUNT,&
                       & IOGRIDUA_SELECTF,&
                       & IOGRIDUA_SELECTD,&
                       & NIOGRIDUACT_WRITE

USE IOFLDDESC_MOD, ONLY : IOFLDDESC

USE YOMTAG, ONLY : MTAG_MFIO_WRGRIDUA

USE FACTX_MOD, ONLY : FACTX

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
TYPE(TSURF), INTENT(INOUT) :: YDSURF
TYPE (FACTX), INTENT (INOUT) :: YDFACTX
#include "wrgp2fa.intfb.h"


REAL (KIND=JPRB), ALLOCATABLE :: ZREAL (:,:)   ! data fields to be written to file
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
INTEGER (KIND=JPIM)           :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

IF (LHOOK) CALL DR_HOOK('WRGRIDUA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NGPTOT=>YDGEM%NGPTOT)

IFNUM = 0
CALL IOGRIDUA_COUNT(YDGEOMETRY,YDGFL,NIOGRIDUACT_WRITE, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM))

  CALL IOGRIDUA_SELECTD(YDGEOMETRY,YDGFL,NIOGRIDUACT_WRITE, YLFLDSC)

  ALLOCATE (ZREAL (NGPTOT, IFNUM))
  CALL IOGRIDUA_SELECTF(YDGEOMETRY,YDGFL,NIOGRIDUACT_WRITE, ZREAL, YLFLDSC)
  CALL WRGP2FA(YDGEOMETRY,YDSURF,IFNUM, ZREAL, YLFLDSC, YDFACTX, KTAG=MTAG_MFIO_WRGRIDUA)
  DEALLOCATE (ZREAL)

  DEALLOCATE (YLFLDSC)

ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('WRGRIDUA',1,ZHOOK_HANDLE)

END SUBROUTINE WRGRIDUA

