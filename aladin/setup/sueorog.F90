SUBROUTINE SUEOROG(YDGEOMETRY,PSPOR,POROG,POROGL,POROGM,POROGLL,POROGLM,POROGMM)

!**** *SUEOROG*  - Routine to initialize the grid-point orography fields.

!     Purpose.
!     --------
!           Initialize the grid-point orography fields of the model.

!**   Interface.
!     ----------
!        *CALL* *SUEOROG(.....)*

!        Explicit arguments :
!        --------------------
!               PSPOR  - spectral orography field

!        Implicit arguments :
!        --------------------
!                 none
!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!       EINV_TRANS, EDIR_TRANS of transpack 

!     Reference.
!     ----------
!        ARPEGE/ALADIN  documentation

!     Author.
!     -------
!      V. Ducrocq   *CNRM/GMAP* METEO-FRANCE
!      Original : 92-07-16

!     Modifications.
!     --------------
!      G. Radnoti   : 01-03-11 transpack + remove LMESSP
!      A. Bogatchev : 03-04-14 Initializing IVSETSC and introducing it in 
!                     calling sequence of  EINV_TRANS, EDIR_TRANS after G.R.  
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      G.Mozdzynski (Feb 2011): OOPS cleaning, use of derived type TOROG
!      A. Bogatchev 11-04-2013 phasing cy40, coherence with modified modules 
!                              and renamed namelists and functions
!      B. Bochenek (Apr 2015): Phasing: move some variables.
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      R. El Khatib 14-May-2018 move allocations to sugeometry and initializations to suorog
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMMP0   , ONLY : MYSETV, NPRTRV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY)    ,INTENT(INOUT) :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPOR(YDGEOMETRY%YRDIM%NSPEC2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROG  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGL (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGM (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGLL(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGMM(YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: POROGLM(YDGEOMETRY%YRGEM%NGPTOT)

!     ------------------------------------------------------------------


REAL(KIND=JPRB) :: ZSPOR(1,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZRMOUT(YDGEOMETRY%YRGEM%NGPTOT,3,1)
REAL(KIND=JPRB) :: ZSPOR2(2,YDGEOMETRY%YRDIM%NSPEC2)
REAL(KIND=JPRB) :: ZRMIN2(YDGEOMETRY%YRGEM%NGPTOT,2,1)
REAL(KIND=JPRB) :: ZRMOUT2(YDGEOMETRY%YRGEM%NGPTOT,6,1)

INTEGER(KIND=JPIM) :: ILF,ISTG,IFLDPP,IREST,IGF
INTEGER(KIND=JPIM) :: INUMLF(NPRTRV),IVSETSC(2)
INTEGER(KIND=JPIM) :: JROCB
INTEGER(KIND=JPIM) :: JKGLO, IEND, IBL

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "einv_trans.h"
#include "edir_trans.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEOROG',0,ZHOOK_HANDLE)

ASSOCIATE(NSPEC2=>YDGEOMETRY%YRDIM%NSPEC2, NPROMA=>YDGEOMETRY%YRDIM%NPROMA, &
         &NGPBLKS=>YDGEOMETRY%YRDIM%NGPBLKS,NRESOL=>YDGEOMETRY%YRDIM%NRESOL, &
         & NGPTOT=>YDGEOMETRY%YRGEM%NGPTOT)
!     ------------------------------------------------------------------

!*       1.1    FILL POROG.. ARRAYS.
!               ---------------------

! * orography and horizontal gradient of orography:
ZSPOR (1,1:NSPEC2)=PSPOR(1:NSPEC2)
ZRMOUT=0.0_JPRB
IVSETSC(1)=NPRTRV
ILF=0
IF (MYSETV == NPRTRV) THEN
  ILF=1
ENDIF
ISTG=2
IGF=ISTG-1
CALL EINV_TRANS(PSPSCALAR=ZSPOR(1:ILF,:),PGP=ZRMOUT,LDSCDERS=.TRUE.,KRESOL=NRESOL,KPROMA=NGPTOT,KVSETSC=IVSETSC(1:IGF))
POROG(1:NGPTOT)=ZRMOUT(1:NGPTOT,1,1)
POROGM(1:NGPTOT)=ZRMOUT(1:NGPTOT,2,1)
POROGL(1:NGPTOT)=ZRMOUT(1:NGPTOT,3,1)

! * horizontal second-order derivatives of orography:
IF (LNHDYN) THEN
  ZRMIN2(1:NGPTOT,1,1)=POROGM(1:NGPTOT)
  ZRMIN2(1:NGPTOT,2,1)=POROGL(1:NGPTOT)
  ZSPOR2=0.0_JPRB
  IFLDPP=2/NPRTRV
  IREST=2-IFLDPP*NPRTRV
  DO JROCB=1,NPRTRV
    IF( JROCB <= IREST )THEN
      INUMLF(JROCB)=IFLDPP+1
    ELSE
      INUMLF(JROCB)=IFLDPP
    ENDIF
  ENDDO
  ILF = INUMLF(MYSETV)
  ISTG = 1
  DO JROCB=1,NPRTRV
    IVSETSC(ISTG:ISTG+INUMLF(JROCB)-1) = JROCB
    ISTG = ISTG+INUMLF(JROCB)
  ENDDO
  IGF=ISTG-1
  CALL EDIR_TRANS(PSPSCALAR=ZSPOR2(1:ILF,:),PGP=ZRMIN2,KRESOL=NRESOL,KPROMA=NGPTOT,KVSETSC=IVSETSC(1:IGF))
  ZRMOUT2=0.0_JPRB
  CALL EINV_TRANS(PSPSCALAR=ZSPOR2(1:ILF,:),PGP=ZRMOUT2,KRESOL=NRESOL,KPROMA=NGPTOT,LDSCDERS=.TRUE.,KVSETSC=IVSETSC(1:IGF))
  POROGMM(1:NGPTOT)=ZRMOUT2(1:NGPTOT,3,1)
  POROGLM(1:NGPTOT)=ZRMOUT2(1:NGPTOT,4,1)
  POROGLL(1:NGPTOT)=ZRMOUT2(1:NGPTOT,6,1) 
ENDIF

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEOROG',1,ZHOOK_HANDLE)
END SUBROUTINE SUEOROG
