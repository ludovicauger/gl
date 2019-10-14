SUBROUTINE ESPTRLCZ(YDGEOMETRY,YD_PVIN,KWTRMIN,KWTRMAX)

!**** *ESPTRLCZ*

!     Purpose.
!     --------
!           Truncate a spectral state vector.
!       ESPTRLCZ replaces ESPTRLCZTL and ESPTRLCZAD which were identical.
!       This version is local and does not require global communication
!       before or after being called...

!**   Interface.
!     ----------
!        *CALL* *ESPTRLCZ*

!        Explicit arguments :
!        --------------------
!        PVIN  : FULL INPUT SPECTRAL ARRAY - TRUNCATED OUTPUT
!        KWTRMIN:LOWER LIMIT OF BAND-PASS (ELLIPTIC TOTAL WN)
!        KWTRMAX:UPPER LIMIT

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
!        Claude Fischer :                   *CNRM/GMAP*
!         after routine SPTRLCZ

!     Modifications.
!     --------------
!        Original : 03-03-26
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        C.Soci     07-Oct-2004 CY29 number of arguments in allocate_spec updated 
!        B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!                               and renamed function
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCVA, ONLY: CVA_DATA 
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=), SPECTRAL_FIELD, DEALLOCATE_SPEC, ALLOCATE_SPEC
USE CONTROL_VECTORS_MOD

!     ------------------------------------------------------------------

IMPLICIT NONE
TYPE(GEOMETRY), INTENT(INOUT)      :: YDGEOMETRY
TYPE(CONTROL_VECTOR),INTENT(INOUT) :: YD_PVIN
INTEGER(KIND=JPIM),INTENT(IN)      :: KWTRMIN 
INTEGER(KIND=JPIM),INTENT(IN)      :: KWTRMAX 

!     ------------------------------------------------------------------

TYPE(SPECTRAL_FIELD) :: YL_ZSPEC
INTEGER(KIND=JPIM) :: JF, IM, JNM, IN, IKSTAR
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
#include "fkstar.func.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESPTRLCZ',0,ZHOOK_HANDLE)
ASSOCIATE(YRLAP=>YDGEOMETRY%YRLAP,YRLEP=>YDGEOMETRY%YRELAP)
!     ------------------------------------------------------------------

CALL ALLOCATE_SPEC(YL_ZSPEC, YD_PVIN%STRUCT%NFLEVL, YD_PVIN%STRUCT%NFLEVG, &
 & YD_PVIN%STRUCT%NUMP, YD_PVIN%STRUCT%MYMS, YD_PVIN%NSMAX, YD_PVIN%NMSMAX, &
 & YD_PVIN%STRUCT%NALLMS,YD_PVIN%STRUCT%NPTRMS,YD_PVIN%STRUCT%NUMLL, &
 & YD_PVIN%STRUCT%NPTRLL, YD_PVIN%STRUCT%NPSURF,YD_PVIN%NS3D,YD_PVIN%NS2D, &
 & YD_PVIN%STRUCT%NGRB)
YL_ZSPEC=YD_PVIN%INITCV%DATA(:)

!     ------------------------------------------------------------------

DO JF=1,YL_ZSPEC%NS3D
  DO JNM=1,YL_ZSPEC%NSPEC2
    IM=YRLEP%MVALUE(JNM)
    IN=YRLAP%NVALUE(JNM)
    IKSTAR=FKSTAR(IN,IM,YL_ZSPEC%NSMAX,YL_ZSPEC%NMSMAX)
    IF (IKSTAR>=KWTRMIN .AND. IKSTAR<=KWTRMAX) THEN
      YL_ZSPEC%SP3D(:,JNM,JF) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

DO JF=1,YL_ZSPEC%NS2D
  DO JNM=1,YL_ZSPEC%NSPEC2
    IM=YRLEP%MVALUE(JNM)
    IN=YRLAP%NVALUE(JNM)
    IKSTAR=FKSTAR(IN,IM,YL_ZSPEC%NSMAX,YL_ZSPEC%NMSMAX)
    IF (IKSTAR>=KWTRMIN .AND. IKSTAR<=KWTRMAX) THEN
      YL_ZSPEC%SP2D(JNM,JF) = 0.0_JPRB
    ENDIF
  ENDDO
ENDDO

YD_PVIN%INITCV%DATA(:)=YL_ZSPEC

IF (KWTRMIN > 0) THEN
  DO JF=1,YL_ZSPEC%NS1D
    YL_ZSPEC%SP1D(:,JF) = 0.0_JPRB
  ENDDO
  IF (YD_PVIN%LAM1D) YD_PVIN%LAMCV(:) = 0.0_JPRB
ENDIF

CALL DEALLOCATE_SPEC(YL_ZSPEC)

!     ------------------------------------------------------------------
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('ESPTRLCZ',1,ZHOOK_HANDLE)
END SUBROUTINE ESPTRLCZ
