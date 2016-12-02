SUBROUTINE SUEOROG(YDGEOMETRY,PSPOR)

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
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMCT0   , ONLY : LNHDYN
USE YOMMP0   , ONLY : MYSETV, NPRTRV

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),    INTENT(INOUT)    :: YDGEOMETRY
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPOR(YDGEOMETRY%YRDIM%NSPEC2) 

!     ------------------------------------------------------------------

REAL(KIND=JPRB) :: ZZOROG    (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGL   (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGM   (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGLL  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGMM  (YDGEOMETRY%YRGEM%NGPTOT)
REAL(KIND=JPRB) :: ZZOROGLM  (YDGEOMETRY%YRGEM%NGPTOT)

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

!*       1.1    FILL ZZOROG.. ARRAYS.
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
ZZOROG(1:NGPTOT)=ZRMOUT(1:NGPTOT,1,1)
ZZOROGM(1:NGPTOT)=ZRMOUT(1:NGPTOT,2,1)
ZZOROGL(1:NGPTOT)=ZRMOUT(1:NGPTOT,3,1)

! * horizontal second-order derivatives of orography:
IF (LNHDYN) THEN
  ZRMIN2(1:NGPTOT,1,1)=ZZOROGM(1:NGPTOT)
  ZRMIN2(1:NGPTOT,2,1)=ZZOROGL(1:NGPTOT)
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
  ZZOROGMM(1:NGPTOT)=ZRMOUT2(1:NGPTOT,3,1)
  ZZOROGLM(1:NGPTOT)=ZRMOUT2(1:NGPTOT,4,1)
  ZZOROGLL(1:NGPTOT)=ZRMOUT2(1:NGPTOT,6,1) 
ENDIF

!*       1.2    ALLOCATE YROROG AND FILL IT.
!               ----------------------------

ALLOCATE(YDGEOMETRY%YROROG(NGPBLKS))

! * orography and horizontal gradient of orography:
DO JKGLO=1,NGPTOT,NPROMA
  IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  IBL=(JKGLO-1)/NPROMA+1
  ALLOCATE(YDGEOMETRY%YROROG(IBL)%OROG (1:IEND))
  ALLOCATE(YDGEOMETRY%YROROG(IBL)%OROGL(1:IEND))
  ALLOCATE(YDGEOMETRY%YROROG(IBL)%OROGM(1:IEND))
  YDGEOMETRY%YROROG(IBL)%OROG (1:IEND)=ZZOROG (JKGLO:JKGLO+IEND-1)
  YDGEOMETRY%YROROG(IBL)%OROGL(1:IEND)=ZZOROGL(JKGLO:JKGLO+IEND-1)
  YDGEOMETRY%YROROG(IBL)%OROGM(1:IEND)=ZZOROGM(JKGLO:JKGLO+IEND-1)
ENDDO

! * horizontal second-order derivatives of orography:
DO JKGLO=1,NGPTOT,NPROMA
  IF(LNHDYN) THEN
    IEND=MIN(NPROMA,NGPTOT-JKGLO+1)
  ELSE
    IEND=1
  ENDIF
  IBL=(JKGLO-1)/NPROMA+1
  ALLOCATE(YDGEOMETRY%YROROG(IBL)%OROGLL(1:IEND))
  ALLOCATE(YDGEOMETRY%YROROG(IBL)%OROGLM(1:IEND))
  ALLOCATE(YDGEOMETRY%YROROG(IBL)%OROGMM(1:IEND))
  IF(LNHDYN) THEN
    YDGEOMETRY%YROROG(IBL)%OROGLL(1:IEND)=ZZOROGLL(JKGLO:JKGLO+IEND-1)
    YDGEOMETRY%YROROG(IBL)%OROGLM(1:IEND)=ZZOROGLM(JKGLO:JKGLO+IEND-1)
    YDGEOMETRY%YROROG(IBL)%OROGMM(1:IEND)=ZZOROGMM(JKGLO:JKGLO+IEND-1)
  ENDIF
ENDDO

!     ------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUEOROG',1,ZHOOK_HANDLE)
END SUBROUTINE SUEOROG

