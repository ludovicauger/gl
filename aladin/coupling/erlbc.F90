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
!            SUEINIF   : Read  data from Aladin files
!            ELSWA3   : Write lateral boundary compacted file

!     Reference.
!     ---------
!     Documentation of ARPEGE/ALADIN

!     Author.
!     ------
!      R. Bubnova    *CNRM/GMAP/EXT*  METEO-FRANCE
!      Original : 95-02-14

!     Modifications.
!     -------------
!      Modified : 03-05-07  R. Brozkova, upper air data
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      Modified : 07-Sept-2004 Jm Audoin store GFL
!      Modified : 07-Octt-2004 A. Bogatchev rm empty interface block
!      R. El Khatib 03-Jul-2009 Bugfix for vertical distribution
!      K. Yessad (Jan 2011): new architecture for LBC modules and set-up.
!      A.Bogatchev 11-04-2013 phasing cy40, coherence with modified modules
!                             and renamed namelists and functions
!      B. Bochenek (Oct 2013): cubic interpolation added
!----------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE ELBC0A_MOD,ONLY : LCCPL
USE ELBC0B_MOD,ONLY : NEFRCL
USE YOMCT0   , ONLY : NSTOP
USE YOMCT3   , ONLY : NSTEP
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : NS3D     ,NS2D
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPA1
USE YOMGEM   , ONLY : YRGEM
USE YOM_YGFL , ONLY : YGFL ,YGFLC
USE YOMGFL   , ONLY : GFL

!----------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KFILE

!----------------------------------------------------------------------

REAL(KIND=JPRB),ALLOCATABLE :: ZGPF(:,:)   ! data fields to be stored
REAL(KIND=JPRB),ALLOCATABLE :: ZSPA3BC(:,:,:),ZSPA2BC(:,:),ZSPA1BC(:,:)

INTEGER(KIND=JPIM) :: JGFL, IGFL, JLEV, IOFF, JKGLO, IBL, IST, IEND, JROF
LOGICAL :: LLFIRST
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!----------------------------------------------------------------------

#include "sueinif.intfb.h"
#include "elswa3.intfb.h"

!----------------------------------------------------------------------
ASSOCIATE(NFLEVG=>YRDIMV%NFLEVG, NFLEVL=>YRDIMV%NFLEVL, NFLSUR=>YRDIMV%NFLSUR, &
 & NSPEC2=>YRDIMV%NSPEC2, NPROMA=>YRDIM%NPROMA, NGPTOT=>YRGEM%NGPTOT)
IF (LHOOK) CALL DR_HOOK('ERLBC',0,ZHOOK_HANDLE)
!----------------------------------------------------------------------

!*    1    ALLOCATIONS
!          -----------

ALLOCATE(ZSPA3BC(NFLSUR,NSPEC2,NS3D))
ALLOCATE(ZSPA2BC(NSPEC2,NS2D))
ALLOCATE(ZSPA1BC(NFLEVL,2))
ALLOCATE(ZGPF(NGPTOT,YGFL%NUMGPFLDS*NFLEVG))

!----------------------------------------------------------------------

!*    2   Save the content of SPA3, SPA2, SPA1, GFL
!         -----------------------------------------

ZSPA3BC = SPA3
ZSPA2BC = SPA2
ZSPA1BC = SPA1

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
!        ----------------------------

LLFIRST=.FALSE.
IF ((LCCPL).AND.(NSTEP>=(NSTOP-NEFRCL))) THEN
  CALL ELSWA3
ELSE
  CALL SUEINIF(KFILE,LLFIRST)
  CALL ELSWA3
ENDIF

!----------------------------------------------------------------------

!*    4   Restore SPA3, SPA2, SPA1, GFL and deallocations

SPA3 = ZSPA3BC
SPA2 = ZSPA2BC
SPA1 = ZSPA1BC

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

DEALLOCATE(ZSPA3BC)
DEALLOCATE(ZSPA2BC)
DEALLOCATE(ZSPA1BC)
DEALLOCATE(ZGPF)

!----------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ERLBC',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE ERLBC
