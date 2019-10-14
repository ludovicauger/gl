SUBROUTINE SUGRIDUA(YDGEOMETRY,YDGFL,YDML_GCONF,YDML_LBC,KFILE)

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
! End Modifications
!------------------------------------------------------------------------------

USE MODEL_GENERAL_CONF_MOD , ONLY : MODEL_GENERAL_CONF_TYPE
USE GEOMETRY_MOD , ONLY : GEOMETRY
<<<<<<< HEAD
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL, ONLY : YGFL 
USE YOM_MSG  , ONLY : GFL_MSG
USE YOMCT0   , ONLY : LMSGINIT
USE IOGRIDUA_MOD, ONLY : IOGRIDUA_COUNT,    &
                       & IOGRIDUA_SELECTD,  &
                       & NIOGRIDUACT_READ
USE IOGRID_MOD,   ONLY : IOGRID_SELECTF,    &
                       & NIOGRIDCT_READ
USE ERLBC_MOD, ONLY : YSUGACTX

USE IOFLDPTR_MOD, ONLY : IOFLDPTR
USE ERLBC_MOD, ONLY : YSUGACTX
=======
USE YOMGFL       , ONLY : TGFL
USE PARKIND1     , ONLY : JPIM, JPRB
USE YOMHOOK      , ONLY : LHOOK, DR_HOOK
USE IOGRIDUA_MOD , ONLY : IOGRIDUA_COUNT,&
                        & IOGRIDUA_SELECTD,&
                        & NIOGRIDUACT_READ
USE IOGRID_MOD   , ONLY : IOGRID_SELECTF,&
                        & NIOGRIDCT_READ

USE IOFLDPTR_MOD , ONLY : IOFLDPTR
USE ERLBC_MOD    , ONLY : YSUGACTX
USE YEMLBC_MODEL   , ONLY : TELBC_MODEL
>>>>>>> mf-CY46T1_bf.02

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE (GEOMETRY)    , INTENT (IN)    :: YDGEOMETRY
TYPE (TGFL)        , INTENT (INOUT) :: YDGFL
TYPE(MODEL_GENERAL_CONF_TYPE),INTENT(INOUT):: YDML_GCONF
TYPE (TELBC_MODEL)     , INTENT (IN)    :: YDML_LBC 
INTEGER (KIND=JPIM), INTENT (IN)    :: KFILE 
!------------------------------------------------------------------------------

TYPE (IOFLDPTR),  ALLOCATABLE :: YLFLDGT (:) 
INTEGER(KIND=JPIM) :: JGFL, JLEV, JKGLO, IBL, IST, IEND, JROF
! EXTRA VARIABLES FOR CLOUD INITIALISATION (Sibbo van der Veen, 2012)
INTEGER(KIND=JPIM) :: IBLMAX, KKFILE
INTEGER(KIND=JPIM) :: IGGP,IOFF,IGFL
INTEGER(KIND=JPIM), ALLOCATABLE :: ILEV(:)           ! fields levels
CHARACTER(LEN=4),  ALLOCATABLE :: CLPREF(:) ! fields name prefix
CHARACTER(LEN=12), ALLOCATABLE :: CLSUFF(:) ! fields name suffix

REAL(KIND=JPRB), ALLOCATABLE :: ZGPFIELDS(:,:),ZGPFIELDS3D(:,:,:) ! data fields to be read from file
REAL (KIND=JPRB), ALLOCATABLE :: ZGPBUFL (:,:) ! data fields to be read from file

INTEGER (KIND=JPIM) :: IFNUM
INTEGER (KIND=JPIM) :: IREP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "rdfa2gp.intfb.h"
#include "sugridua_fixup.intfb.h"
#include "sugridua_map_part2.intfb.h"

IF (LHOOK) CALL DR_HOOK('SUGRIDUA',0,ZHOOK_HANDLE)

CALL SUGRIDUA_MAP_PART2(YDGEOMETRY,YDGFL,YDML_GCONF%YGFL,IREP,YSUGACTX)

IF (IREP == 0) THEN
  IF (LHOOK) CALL DR_HOOK('SUGRIDUA',1,ZHOOK_HANDLE)
  RETURN
ENDIF

IFNUM = 0
CALL IOGRIDUA_COUNT(YDGEOMETRY,YDGFL,YDML_GCONF%YGFL,NIOGRIDUACT_READ,IFNUM,KFILE=KFILE)

IF (IFNUM > 0) THEN

  ALLOCATE (YLFLDGT (IFNUM), ZGPBUFL (YDGEOMETRY%YRGEM%NGPTOT, IFNUM))

  CALL IOGRIDUA_SELECTD(YDGEOMETRY, YDGFL, YDML_GCONF%YGFL, NIOGRIDUACT_READ, YLFLDGT, KFILE=KFILE)
  
  CALL RDFA2GP (YDGEOMETRY, YDML_GCONF%YRRIP, IFNUM, ZGPBUFL, &
              & YLFLDGT%YFLDDSC, KFILE=KFILE, YDML_LBC=YDML_LBC)

  CALL IOGRID_SELECTF (YDGEOMETRY, NIOGRIDCT_READ, ZGPBUFL, YLFLDGT)

  DEALLOCATE (ZGPBUFL, YLFLDGT)

ENDIF

CALL SUGRIDUA_FIXUP(YDGEOMETRY,YDGFL,YDML_GCONF%YGFL,KFILE)

IF (LMSGINIT) THEN 
write (6,*) 'Reading MSGINIT file from sugridua.F90'

  IGGP=3
  IBLMAX = (YDGEOMETRY%YRGEM%NGPTOT-1)/YDGEOMETRY%YRDIM%NPROMA + 1
  ALLOCATE(ZGPFIELDS(YDGEOMETRY%YRGEM%NGPTOT,IGGP))
  ALLOCATE(CLPREF(3),ILEV(3),CLSUFF(3))

  IF(.NOT. ALLOCATED(GFL_MSG))  ALLOCATE(GFL_MSG(YDGEOMETRY%YRDIM%NPROMA,3,IBLMAX))

  ILEV(1)=1
  ILEV(2)=1
  ILEV(3)=1
  CLPREF(1)='CLOU'
  CLPREF(2)='CLOU'
  CLPREF(3)='CLOU'
!  CLSUFF(1)='CLOUD_WATER ' ! cloud amount
!  CLSUFF(2)='CLOUD_FRACTI' ! cloud top temperature
!  CLSUFF(3)='HUMI.SPECIFI'  ! cloud base height
   CLSUFF(1)='DMASK       ' ! cloud amount
   CLSUFF(2)='DTOP        ' ! cloud top temperature
   CLSUFF(3)='DBASE       ' ! cloud base height
!  write(6,*) 'ii',CLPREF(1),CLSUFF(1),ILEV(1),IGGP,KKFILE
  KKFILE=7 
  CALL RDPXFA(ZGPFIELDS,CLPREF,ILEV,CLSUFF,IGGP,KKFILE)
  DEALLOCATE(CLSUFF,CLPREF,ILEV)

   
!**************
DO JKGLO=1,YDGEOMETRY%YRGEM%NGPTOT
!if((ZGPFIELDS(JKGLO,1)>0.5_JPRB).AND. &
if((ZGPFIELDS(JKGLO,1)>0.8_JPRB).AND. &
 & (ABS(ZGPFIELDS(JKGLO,1)+999.0_JPRB)>0.1_JPRB).AND.&
 & (ABS(ZGPFIELDS(JKGLO,2)+999.0_JPRB)>0.1_JPRB).AND.&
 & (ABS(ZGPFIELDS(JKGLO,3)+999.0_JPRB)>0.1_JPRB)) THEN ! Cloud obs
if (ZGPFIELDS(JKGLO,2)>=ZGPFIELDS(JKGLO,3)) then ! 'Cloud' obs
ZGPFIELDS(JKGLO,1)=1.0_JPRB
else
ZGPFIELDS(JKGLO,1)=-999.0_JPRB
ZGPFIELDS(JKGLO,2)=-999.0_JPRB
ZGPFIELDS(JKGLO,3)=-999.0_JPRB
endif
!ELSE IF ((ZGPFIELDS(JKGLO,1)>=0.0_JPRB).AND.(ZGPFIELDS(JKGLO,1)<=0.5_JPRB)) THEN ! 'No Cloud' obs
ELSE IF ((ZGPFIELDS(JKGLO,1)>=0.0_JPRB).AND.(ZGPFIELDS(JKGLO,1)<=0.8_JPRB)) THEN ! 'No Cloud' obs
ZGPFIELDS(JKGLO,1)=0.0_JPRB
ZGPFIELDS(JKGLO,2)=-999.0_JPRB
ZGPFIELDS(JKGLO,3)=-999.0_JPRB
ELSE ! Missing data
ZGPFIELDS(JKGLO,1)=-999.0_JPRB
ZGPFIELDS(JKGLO,2)=-999.0_JPRB
ZGPFIELDS(JKGLO,3)=-999.0_JPRB

ENDIF
ENDDO

  DO JKGLO=1,YDGEOMETRY%YRGEM%NGPTOT,YDGEOMETRY%YRDIM%NPROMA
    IBL=(JKGLO-1)/YDGEOMETRY%YRDIM%NPROMA+1
    IST=1
    IEND=MIN(YDGEOMETRY%YRDIM%NPROMA,YDGEOMETRY%YRGEM%NGPTOT-JKGLO+1)
    IGFL=0
    DO JGFL=1,3 ! YGFL%NUMFLDS
      IGFL=IGFL+1
      IOFF=IGFL-1
      JLEV=1
       DO JROF=IST,IEND
         GFL_MSG(JROF,IGFL,IBL)=ZGPFIELDS(JROF+JKGLO-1,IOFF+JLEV)
       ENDDO
    ENDDO
  ENDDO

  DEALLOCATE(ZGPFIELDS)
ENDIF  !  END READING CLOUD MASK AND SYNOP
CALL SUGRIDUA_FIXUP (YDGEOMETRY, YDGFL, KFILE)

IF (LHOOK) CALL DR_HOOK('SUGRIDUA',1,ZHOOK_HANDLE)

END SUBROUTINE SUGRIDUA
