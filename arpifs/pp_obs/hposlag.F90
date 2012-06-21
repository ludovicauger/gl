SUBROUTINE HPOSLAG(KAFPB1,CDCONF,PFPBUF1)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NDGSAFPH ,NDGENFPH
USE YOMMP    , ONLY : NFPOFF
USE YOMFPDIM , ONLY : NFPBFIN

#ifdef DOC

!**** *HPOSLAG*  - FULL-POS: 
!                  HORIZONTAL INTERPOLATION AT PP. POINTS - LAGGED PART

!                  Calculations are DM-local if distributed memory.

!     PURPOSE.
!     --------
!        MANAGEMENT OF THE HORIZONTAL INTERPOLATIONS AND THE PBL DISPLACEMENT

!**   INTERFACE.
!     ----------
!       *CALL* *HPOSLAG*

!        EXPLICIT ARGUMENTS
!        --------------------
!          Variables KFPB1,CDCONF are DM-global.
!          Variables KGL1,KGL2,KAFPB1,PFPBUF1 are DM-local.

!          All dummy arguments are input variables.

!          KAFPB1 : horizontal dimension of a field in the buffer
!          CDCONF : configuration of work
!          PFPBUF1: interpolation buffer containing the fields to interpolate  

!        IMPLICIT ARGUMENTS
!        --------------------
!          See #include below.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!      Calls FPOSHOR.
!      Is called by SCAN2MDM.

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        See documentation about FULL-POS.

!     AUTHOR.
!     -------
!        RYAD EL KHATIB *METEO-FRANCE*

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 94-04-08
!        Modified FEB 1997 by K. YESSAD:
!          - PFPBUF1 dimensioned with KAFPB1, remove KPROMH.
!          - parallelisation of FULL-POS.
!        K.YESSAD : (AUGUST 1997):
!          - cleaning for cy18: corrections of false comments.
!        R. El Khatib 98-10-08 Remove useless KSTGLO, replace by KGL1, case NFPWIDE=0
!        R. El Khatib 00-07-28 specific configuration 'G' for buffer 2
!      R. El Khatib : 03-01-29 Remove SM aspects.
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

! * DUMMY (INPUT):
INTEGER(KIND=JPIM),INTENT(IN)    :: KAFPB1 
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PFPBUF1(KAFPB1,NFPBFIN) 
INTEGER(KIND=JPIM) :: ISTALAT(NDGSAFPH:NDGENFPH)

INTEGER(KIND=JPIM) :: JGLLOC
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "fposhor.intfb.h"

!     ------------------------------------------------------------------

!*       0. PRELIMINARY INITIALISATIONS. 
!           ----------------------------

IF (LHOOK) CALL DR_HOOK('HPOSLAG',0,ZHOOK_HANDLE)
DO JGLLOC=NDGSAFPH,NDGENFPH
  ISTALAT(JGLLOC)=NFPOFF(JGLLOC)
ENDDO

!     ------------------------------------------------------------------

!*       2. HORIZONTAL INTERPOLATIONS
!           -------------------------

CALL GSTATS(1911,0)
CALL FPOSHOR(NDGSAFPH,NDGENFPH,PFPBUF1,KAFPB1,ISTALAT,CDCONF)
CALL GSTATS(1911,1)

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('HPOSLAG',1,ZHOOK_HANDLE)
END SUBROUTINE HPOSLAG
