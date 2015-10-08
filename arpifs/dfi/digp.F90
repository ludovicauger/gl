SUBROUTINE DIGP(YDGEOMETRY,YDGFL,KDIR,KGPP,PGFLGP)

!**** *DIGP*  - Save upper air grid point field

!     Purpose.
!     --------
!        Store or restore grid-point fields (GFL) in a buffer           

!**   Interface.
!     ----------
!        *CALL* *DIGP*

!        Explicit arguments :  
!        ------------------
!             KDIR direction of copy 1 GFLGP  ==> buffer 
!                                   -1 buffer ==> GFLGP
!             PGFLGP : Buffer for GFLGP fields
!             KGPP   : Size of the buffer

!        Implicit arguments :
!        ------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------

!     Author.
!     -------
!        *Meteo-France*

!     Modifications.
!     --------------
!        Original : 01-April-2006 Y. Bouteloup
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!        O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!------------------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE YOMGFL   , ONLY : TGFL
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOM_YGFL , ONLY : YGFL

!------------------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT) :: YDGEOMETRY
TYPE(TGFL) , INTENT(INOUT) :: YDGFL
INTEGER(KIND=JPIM),INTENT(IN)    :: KGPP
INTEGER(KIND=JPIM),INTENT(IN)    :: KDIR
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLGP(YDGEOMETRY%YRGEM%NGPTOT,KGPP)
!------------------------------------------------------------------------------
INTEGER(KIND=JPIM) :: JGFL, IGFL, JLEV, IOFF, JKGLO, IBL, IST, IEND, JROF

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

#include "abor1.intfb.h"

!------------------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('DIGP',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM,YDDIMV=>YDGEOMETRY%YRDIMV,YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)
ASSOCIATE(NUMFLDS=>YGFL%NUMFLDS, YCOMP=>YGFL%YCOMP, YQ=>YGFL%YQ, &
 & NPROMA=>YDDIM%NPROMA, &
 & NFLEVG=>YDDIMV%NFLEVG, &
 & NGPTOT=>YDGEM%NGPTOT, &
 & GFL=>YDGFL%GFL)
!------------------------------------------------------------------------------

!        1.    Save GFL to buffer
!              ------------------------

IF (KDIR == 1) THEN
   DO JKGLO=1,NGPTOT,NPROMA
     IBL=(JKGLO-1)/NPROMA+1
     IST=1
     IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
     IGFL=0
     DO JGFL=1,NUMFLDS
       SELECT CASE (YCOMP(JGFL)%LGP)
       CASE(.TRUE.)
         IF (YCOMP(JGFL)%MP /= YQ%MP) THEN
         IGFL=IGFL+1
         IOFF=(IGFL-1)*NFLEVG
         DO JLEV=1,NFLEVG
           DO JROF=IST,IEND
             PGFLGP(JROF+JKGLO-1,IOFF+JLEV)=GFL(JROF,JLEV,YCOMP(JGFL)%MP,IBL)
           ENDDO
         ENDDO
        ENDIF
       END SELECT
     ENDDO
   ENDDO
ELSEIF (KDIR == -1) THEN
   DO JKGLO=1,NGPTOT,NPROMA
     IBL=(JKGLO-1)/NPROMA+1
     IST=1
     IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
     IGFL=0
     DO JGFL=1,NUMFLDS
       SELECT CASE (YCOMP(JGFL)%LGP)
       CASE(.TRUE.)
        IF (YCOMP(JGFL)%MP /= YQ%MP) THEN
         IGFL=IGFL+1
         IOFF=(IGFL-1)*NFLEVG
         DO JLEV=1,NFLEVG
           DO JROF=IST,IEND
             GFL(JROF,JLEV,YCOMP(JGFL)%MP,IBL)=PGFLGP(JROF+JKGLO-1,IOFF+JLEV)
           ENDDO
         ENDDO
        ENDIF
       END SELECT
     ENDDO
   ENDDO
ELSE
   CALL ABOR1(' DIGP : Value not expected for kdir')
ENDIF

!------------------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('DIGP',1,ZHOOK_HANDLE)
END SUBROUTINE DIGP
