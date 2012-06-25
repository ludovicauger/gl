SUBROUTINE ERLBC(KFILE)

!**** *ERLBC* - Read LBC
!     Purpose :  read lateral boundary data and write them to the
!     -------    compacted file within a time-step (level CNT4)

!** Interface :
!   ----------
!              *CALL* *ERLBC
!              Explicit arguments :   None
!              -------------------
!              Implicit arguments :  None
!              -------------------
!     Method.
!     ------
!     Externals.
!     ---------
!            ELSIRF   : Read  data from Aladin files
!            ELSWA3   : Write lateral boundary compacted file
!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 95-02-14
!        Modified : 95-06-08  F90-LD
!        Modified : 96-05-22  V.I. & L.D. clean coupling
!        R. El Khatib : 99-04-07 ELSRWBUF => ELSWA3
!        Modified : 03-05-07  R. Brozkova, upper air data
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        Modified : 07-Sept-2004 Jm Audoin store GFL
!        Modified : 07-Octt-2004 A. Bogatchev rm empty interface block
!        R. El Khatib 03-Jul-2009 Bugfix for vertical distribution
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NPROMA ,NFLEVG   ,NFLSUR   ,NSPEC2   ,NS3D     ,NS2D &
 & ,NFLEVL
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1
USE YEMSPBC  , ONLY : SPA3BC   ,SPA2BC   ,SPA1BC   
USE YOMGEM , ONLY : NGPTOT
USE YOM_YGFL , ONLY : YGFL ,YGFLC
USE YOMGFL , ONLY : GFL

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFILE

!----------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZGPF(:,:)   ! data fields to be stored

INTEGER(KIND=JPIM) :: JGFL, IGFL, JLEV, IOFF, JKGLO, IBL, IST, IEND, JROF
INTEGER(KIND=JPIM) :: IGPFIELDS
LOGICAL :: LLFIRST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "elsirf.intfb.h"
#include "elswa3.intfb.h"

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ERLBC',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------
!*    1.a  Allocate SPA3BC, SPA2BC, SPA1BC
!    -----------------------------------
ALLOCATE(SPA3BC(NFLSUR,NSPEC2,NS3D))
ALLOCATE(SPA2BC(NSPEC2,NS2D))
ALLOCATE(SPA1BC(NFLEVL,2))
!----------------------------------------------------------------------
!*     1.b Allocate ZGPF  for grid points only
!    -----------------------
IGPFIELDS=YGFL%NUMGPFLDS*NFLEVG
ALLOCATE(ZGPF(NGPTOT,IGPFIELDS))

!----------------------------------------------------------------------
!*    2.a Save the content of SPA3, SPA2, SPA1:
!    -----------------------------------------------------

SPA3BC = SPA3
SPA2BC = SPA2
SPA1BC = SPA1

!---------------------------------------------------------
!*    2.b Save the content of GFL:
!    -----------------------------------------------------
DO JKGLO=1,NGPTOT,NPROMA
 IBL=(JKGLO-1)/NPROMA+1
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IGFL=0
  DO JGFL=1,YGFL%NUMFLDS
  SELECT CASE (YGFLC(JGFL)%LGP)
  CASE(.TRUE.)
     IGFL=IGFL+1
     IOFF=(IGFL-1)*NFLEVG
      DO JLEV=1,NFLEVG
       DO JROF=IST,IEND
        ZGPF(JROF+JKGLO-1,IOFF+JLEV)=GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)
        ENDDO
       ENDDO
     END SELECT
 ENDDO
ENDDO
!----------------------------------------------------------------------
!*    3. Read and write boundary file
!    --------------------------------

LLFIRST=.FALSE.

CALL ELSIRF(KFILE,LLFIRST)

CALL ELSWA3

!----------------------------------------------------------------------
!*    4.a Restore common SPA3, SPA2, SPA1
!    -----------------------------------

SPA3 = SPA3BC
SPA2 = SPA2BC
SPA1 = SPA1BC

DEALLOCATE(SPA3BC)
DEALLOCATE(SPA2BC)
DEALLOCATE(SPA1BC)

!----------------------------------------------------------------------
!*    4.b Restore  GFL
!    -----------------------------------
DO JKGLO=1,NGPTOT,NPROMA
IBL=(JKGLO-1)/NPROMA+1
  IST=1
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IGFL=0
  DO JGFL=1,YGFL%NUMFLDS
  SELECT CASE (YGFLC(JGFL)%LGP)
  CASE(.TRUE.)
     IGFL=IGFL+1
    IOFF=(IGFL-1)*NFLEVG
      DO JLEV=1,NFLEVG
       DO JROF=IST,IEND
        GFL(JROF,JLEV,YGFLC(JGFL)%MP,IBL)=ZGPF(JROF+JKGLO-1,IOFF+JLEV)
        ENDDO
       ENDDO
     END SELECT
 ENDDO
ENDDO

IF ( ALLOCATED(ZGPF)) DEALLOCATE(ZGPF)

!------------------------

IF (LHOOK) CALL DR_HOOK('ERLBC',1,ZHOOK_HANDLE)
END SUBROUTINE ERLBC
