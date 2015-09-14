SUBROUTINE SUGRIDUA(YDGEOMETRY,YDGFL,KFILE)

!**** *SUGRIDUA*  - Initialize grid-point fields (GFL) from FA file

!     Purpose.
!     --------
!          To initialize grid-point fields (GFL) from FA file ; if not required in input
!          the fields are set to zero.

!     Interface.
!     ----------
!        *CALL* *SUGRIDUA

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
!        ABOR1

!     Reference.
!     ----------
!        Revised data flow in IFS/Arpege (By Mats Hamrud)
!        Arpege/Aladin files package (J. Clochard, R. El Khatib, D. Paradis)

!     Author.
!     -------
!      Eric Bazile *Meteo-France*
!      Original : 95-01-12

!     Modifications.
!     --------------
!      P.Smolikova 02-09-30 : Interface to INI2SCAN2M for d4 in NH
!      R. El Khatib 03-08-06 gfl.
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Y. Seity 04-11-16 Initialisation of TKE for AROME
!      Y. Bouteloup 06-April-2006 : No read of GFL in coupling file when NCOUPLING/=1
!      R. El Khatib 10-Aug-2011 NIOLEVG management
!      P. Marguinaud 11-Sep-2012 Refactor using IOGRIDUA_MOD, IOFLDDESC_MOD and RDFA2GP
!      P. Marguinaud 10-Oct-2014 Reading coupling files using the IO server
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
! End Modifications
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL
USE IOGRIDUA_MOD, ONLY : IOGRIDUA_COUNT,&
                       & IOGRIDUA_SELECTD,&
                       & IOGRIDUA_SELECTF,&
                       & NIOGRIDUACT_READ

USE IOFLDDESC_MOD, ONLY : IOFLDDESC
USE ERLBC_MOD, ONLY : YSUGACTX

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
INTEGER(KIND=JPIM), INTENT(IN) :: KFILE 
!------------------------------------------------------------------------------
TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
REAL (KIND=JPRB), ALLOCATABLE :: ZGPBUFL (:,:) ! data fields to be read from file

INTEGER (KIND=JPIM) :: IFNUM
INTEGER (KIND=JPIM) :: IREP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rdfa2gp.intfb.h"
#include "sugridua_fixup.intfb.h"
#include "sugridua_map_part2.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUGRIDUA',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL)

CALL SUGRIDUA_MAP_PART2(YDGEOMETRY,YDGFL,IREP, YSUGACTX)

IF (IREP == 0) THEN
  IF (LHOOK) CALL DR_HOOK('SUGRIDUA',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IFNUM = 0
CALL IOGRIDUA_COUNT(YDGEOMETRY,YDGFL,NIOGRIDUACT_READ, IFNUM, KFILE=KFILE)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM), ZGPBUFL (YDGEM%NGPTOT, IFNUM))

  CALL IOGRIDUA_SELECTD(YDGEOMETRY,YDGFL,NIOGRIDUACT_READ, YLFLDSC, KFILE=KFILE)
  
  CALL RDFA2GP(YDGEOMETRY,IFNUM, ZGPBUFL, YLFLDSC, KFILE=KFILE)

  CALL IOGRIDUA_SELECTF(YDGEOMETRY,YDGFL,NIOGRIDUACT_READ, ZGPBUFL, YLFLDSC, KFILE=KFILE)

  DEALLOCATE (ZGPBUFL, YLFLDSC)

ENDIF

CALL SUGRIDUA_FIXUP(YDGEOMETRY,YDGFL,KFILE)


END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUGRIDUA',1,ZHOOK_HANDLE)
END SUBROUTINE SUGRIDUA

