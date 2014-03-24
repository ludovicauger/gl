SUBROUTINE SUGRIDVA

USE PARKIND1, ONLY : JPIM, JPRB
USE YOMHOOK, ONLY : LHOOK, DR_HOOK
USE YOMGEM   , ONLY : YRGEM

USE IOGRIDVA_MOD, ONLY : NIOGRIDVACT_READ, &
                      & IOGRIDVA_COUNT,   &
                      & IOGRIDVA_SELECTD, &
                      & IOGRIDVA_SELECTF

USE IOFLDDESC_MOD, ONLY : IOFLDDESC


!**** *SUGRIDVA*  - Initialize the clim. gridpoint fields from *FA*

!     Purpose.
!     --------
!           Initialize the clim. gridpoint fields from *FA*

!**   Interface.
!     ----------
!        *CALL* *SUGRIDVA(...)*

!        Explicit arguments :
!        ------------------

!        Implicit arguments :
!        --------------------
!        See 'USE MODULE' above.

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        OPENFA
!        RDGPFA
!        DISGRID
!        FAIRME
!        Is called by SUGRIDF

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Note de travail ARPEGE Nr 12 et 17

!     Author.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*
!        from SUGRCLIADM/SUGRIDVA 

!     Modifications.
!     --------------
!        ORIGINAL : 97-12-03
!        Y. Bouteloup : 02-09-11 xxO3ABC => Climatological ozone profiles
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        P. Marquet   : 02-07-17 add VCLIA for aerosol files
!        M.Hamrud      01-Jul-2006 Revised surface fields
!        R. El Khatib  26-Nov-2008  Cleaning
!        R. El Khatib : 23-Apr-2010 use disgrid_mod instead of disgrid
!        P. Marguinaud: 11-Sep-2012 Refactor using IOGRIDVA_MOD, IOFLDDESC_MOD and RDFA2GP
!     ------------------------------------------------------------------

IMPLICIT NONE

#include "rdfa2gp.intfb.h"

TYPE (IOFLDDESC), ALLOCATABLE :: YLFLDSC (:) 
REAL (KIND=JPRB), ALLOCATABLE :: ZBUFL (:,:)

INTEGER (KIND=JPIM) :: IFNUM

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
!*       1.    PREPARATIONS.
!              ------------

ASSOCIATE(NGPTOTG=>YRGEM%NGPTOTG, NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('SUGRIDVA',0,ZHOOK_HANDLE)

IFNUM = 0 
CALL IOGRIDVA_COUNT (NIOGRIDVACT_READ, IFNUM)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDSC (IFNUM), ZBUFL (NGPTOT, IFNUM))

  CALL IOGRIDVA_SELECTD (NIOGRIDVACT_READ, YLFLDSC)

! read & distribute in local buffers
  CALL RDFA2GP (IFNUM, ZBUFL, YLFLDSC, KFILE=19_JPIM)
    
  

! fill model variables
  CALL IOGRIDVA_SELECTF (NIOGRIDVACT_READ, ZBUFL, YLFLDSC)
  
  DEALLOCATE (ZBUFL, YLFLDSC)

ENDIF 

IF (LHOOK) CALL DR_HOOK('SUGRIDVA',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUGRIDVA
