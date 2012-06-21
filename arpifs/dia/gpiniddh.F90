SUBROUTINE GPINIDDH(KST,KEND &
                   &,KDDHI,PDHSF,PDHCV,PNEB,PCLCT &
                   &,kstglo)
!****
!     ------------------------------------------------------------------

!     INITIALIZING THE LOCATION & WEIGHT VECTORS.
!     DIAGNOSTICS PAR DOMAINES HORIZONTAUX
!     ------------------------------------

!       -------------------------------------------------------
!     GOAL
!     ----

!     INPUT PARAMETERS
!     ----------------

!     ARGUMENTS IMPLICITES
!     --------------------

!     AUTRES ENTREES
!     --------------

!     OUTPUT
!     ------

!     WRITTEN BY
!     ----------

!     MODIFIED
!     --------
!     98-01-02 J.M. Piriou: pole points weights are initialized to a zero value.
!     Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!      - modification of a comment.
!        R. El Khatib : 01-08-07 Pruning options

!     ------------------------------------------------------------------
!     IDDHI(NPROMA) : DISTRIBUTION OF INTERNAL AREAS INDEXES
!     PDHSF(NPROMA) : DISTRIBUTION OF HORIZONTAL MEANS WEIGHTS
!     PDHCV(NPROMA,0:NFLEVG,NDHCVSU): VERTICAL FIELDS FOR ACCUMULATION

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDGL     ,NDGUN    ,NDGUX    ,NDLUN    ,&
            &NDLUX    ,NFLEVG   ,NPROMA
USE YOMMDDH  , ONLY : NDHCVSUN ,NDDHI    ,HDSF


IMPLICIT NONE


!     DUMMY INTEGER SCALARS
INTEGER_M :: KEND
INTEGER_M :: KST
INTEGER_M :: KSTGLO



!     Diagnostics DDH
!     ---------------

INTEGER_M :: KDDHI(NPROMA)
REAL_B :: PDHSF(NPROMA)
REAL_B :: PDHCV(NPROMA,0:NFLEVG,NDHCVSUN)
REAL_B :: PNEB   (NPROMA,NFLEVG)
REAL_B :: PCLCT (NPROMA)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IBIN, IGL, ILON, IROF, JGL, JLEV, JLON, JROF, JSU


DO JROF=KST,KEND
  KDDHI(JROF)=NDDHI(JROF+KSTGLO-1)
  PDHSF(JROF)=HDSF(JROF+KSTGLO-1)
ENDDO



!        INITIALISATION OF INTERMEDIATE COMPUTATION ARRAYS
!        IN ORDER TO MAKE THE ACCUMULATION EASIER

DO JSU=1,NDHCVSUN
  DO JROF=KST,KEND
    PDHCV(JROF,0   ,JSU)=_ZERO_
  ENDDO
ENDDO

DO  JLEV=1,NFLEVG
  DO JROF=KST,KEND
    PNEB(JROF,JLEV)=_ZERO_
  ENDDO
ENDDO

DO JROF=KST,KEND
  PCLCT(JROF)=_ZERO_
ENDDO


RETURN
END SUBROUTINE GPINIDDH


