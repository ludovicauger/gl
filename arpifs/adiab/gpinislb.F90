SUBROUTINE GPINISLB(&
 ! --- INPUT ---------------------------------------------------------
 & KST,KEN,PTE,LDTL, &
 & PGFL,  &
 & PUT9    ,PVT9     ,PTT9,    &
 & PSPDT9  ,PSVDT9   ,PNHX9 ,PSPT9, &
 & PVVEL0   ,PZPRE0F, &
 ! --- OUTPUT --------------------------------------------------------
 & PB2U1   ,PB2V1    ,PB2T1    ,PGFLT1,&
 & PB2PD1  ,PB2VD1   ,PGMVNHX1, &
 & PB2SP1  , &
 & PB2,PQICE,PQLI,PQRAIN,PQSNOW, &
 ! --- OPTIONAL INPUT ------------------------------------------------
 & PGWFT0,PGDW0,PGWS0,PGWFT9,PGDW9,PGWS9)

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDYNA  , ONLY : LNHX, LNH_PDVD, LGWADV
USE YOMCT0   , ONLY : LSLAG, LTWOTL, LNHDYN
USE YOMCVER  , ONLY : LVERTFE, LVFE_GW
USE YOM_YGFL , ONLY : YGFL
USE YOMDYN   , ONLY : YRDYN
USE PTRSLB2  , ONLY : YRPTRSLB2

!**** *GPINISLB* - 

!     Purpose.
!     --------

!      Setups "SLB2" buffer and also PQLI and PQICE.

!**   Interface.
!     ----------
!        *CALL* *GPINISLB(...)*

!        Explicit arguments :
!        --------------------

!        * INPUT:
!         KST       : first element of work.
!         KEN       : last element of work.
!         PTE       : 1. or 0. according to different configurations.
!         LDTL      : F=direct code; T=TL code
!         PGFL      : unified_treatment grid-point fields at t
!         PUT9 to PSPT9: t-dt prognostic variables.
!         PVVEL0    : "omega/prehyd" on layers at t.
!         PZPRE0F   : hydrostatic pressure at full levels at t.

!        * OUTPUT:
!         PB2U1 to PB2SP1: GFL and GMV at t+dt.
!         PB2       : "SLB2" buffer.
!         PQICE     : specific humidity of solid water for radiation.
!         PQLI      : specific humidity of liquid water for radiation.
!         PQRAIN    : specific humidity of rain for radiation.
!         PQSNOW    : specific humidity of snow for radiation.
!        * OPTIONAL INPUT:
!         PGWFT0    : "gw" at full levels at t.
!         PGDW0     : "g dw" at full levels at t.
!         PGWS0     : "g w_surf" at t.
!         PGWFT9    : "gw" at full levels at t-dt.
!         PGDW9     : "g dw" at full levels at t-dt.
!         PGWS9     : "g w_surf" at t-dt.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!     Reference.
!     ----------
       
!     Author.
!     -------
!     Anonymous   *ECMWF/METEO-FRANCE ?*

!     Modifications.
!     --------------
!   C. Fischer : 02-06-28 add doc header, a comment for TL and rename NHS var
!   K. Yessad  : 02-11-13 cleanings + improve vectorization.
!   M.Hamrud      01-Oct-2003 CY28 Cleaning
!   K. Yessad  : Jul 2004 cleanings.
!   J. Vivoda  : 20-Feb-2005 3TL Eul PC scheme
!   F. Bouyssel: 22-Mar-2005 Correction for non advected var. in SL 
!   R. Brozkova: 18-Jul-2005 VDAUX arrays => "X" term regular GMV arrays
!   N. Wedi and K. Yessad (Jan 2008): different dev for NH model and PC scheme
!   M. Ahlgrimm  31-Oct-2011 add rain, snow and PEXTRA to DDH output
!     -------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTE 
LOGICAL           ,INTENT(IN)    :: LDTL 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL0(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZPRE0F(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2U1(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2V1(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2T1(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(YRDIM%NPROMA,YRDIMV%NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2PD1(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2VD1(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVNHX1(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2SP1(YRDIM%NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2(YRDIM%NPROMA,YRPTRSLB2%NFLDSLB2) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQICE(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLI(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQRAIN(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQSNOW(YRDIM%NPROMA,YRDIMV%NFLEVG)
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PGWFT0(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PGDW0(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PGWS0(YRDIM%NPROMA) 
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PGWFT9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PGDW9(YRDIM%NPROMA,YRDIMV%NFLEVG) 
REAL(KIND=JPRB),OPTIONAL,INTENT(IN) :: PGWS9(YRDIM%NPROMA) 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JGFL,JLEV
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPINISLB',0,ZHOOK_HANDLE)
ASSOCIATE(NDIM=>YGFL%NDIM, NDIM1=>YGFL%NDIM1, NUMFLDS=>YGFL%NUMFLDS, &
 & YCOMP=>YGFL%YCOMP, YI=>YGFL%YI, YL=>YGFL%YL, YR=>YGFL%YR, YS=>YGFL%YS, &
 & NPROMA=>YRDIM%NPROMA, &
 & NFLEVG=>YRDIMV%NFLEVG, &
 & NCURRENT_ITER=>YRDYN%NCURRENT_ITER, &
 & MSLB2GDW=>YRPTRSLB2%MSLB2GDW, MSLB2GWF=>YRPTRSLB2%MSLB2GWF, &
 & MSLB2GWS=>YRPTRSLB2%MSLB2GWS, MSLB2VVEL=>YRPTRSLB2%MSLB2VVEL, &
 & NFLDSLB2=>YRPTRSLB2%NFLDSLB2)

!     ------------------------------------------------------------------

!*          1.     PB2[X]1 for prognostic variables.
!                  --------------------------------- 

!*          1.1    PB2[X]1 for GMV variables (U,V,T,NH variables).

IF (LSLAG) THEN
  PB2U1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  PB2V1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  PB2T1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  IF(LNHDYN) THEN
    PB2PD1(KST:KEN,1:NFLEVG) = 0.0_JPRB
    PB2VD1(KST:KEN,1:NFLEVG) = 0.0_JPRB
    IF (LNHX) PGMVNHX1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  ENDIF
ELSE !Eulerian
  IF( NCURRENT_ITER==0 )THEN 
    PB2U1(KST:KEN,1:NFLEVG)=PUT9(KST:KEN,1:NFLEVG)*PTE
    PB2V1(KST:KEN,1:NFLEVG)=PVT9(KST:KEN,1:NFLEVG)*PTE
    PB2T1(KST:KEN,1:NFLEVG)=PTT9(KST:KEN,1:NFLEVG)*PTE
    IF(LNHDYN) THEN
      PB2PD1(KST:KEN,1:NFLEVG)=PSPDT9(KST:KEN,1:NFLEVG)*PTE
      PB2VD1(KST:KEN,1:NFLEVG)=PSVDT9(KST:KEN,1:NFLEVG)*PTE
      IF (LNHX) PGMVNHX1(KST:KEN,1:NFLEVG)=PNHX9(KST:KEN,1:NFLEVG)*PTE
    ENDIF
  ELSE
    PB2U1(KST:KEN,1:NFLEVG)=0.0_JPRB
    PB2V1(KST:KEN,1:NFLEVG)=0.0_JPRB
    PB2T1(KST:KEN,1:NFLEVG)=0.0_JPRB
    IF(LNHDYN) THEN
      PB2PD1(KST:KEN,1:NFLEVG)=0.0_JPRB
      PB2VD1(KST:KEN,1:NFLEVG)=0.0_JPRB
      IF (LNHX) PGMVNHX1(KST:KEN,1:NFLEVG)=0.0_JPRB
    ENDIF
  ENDIF
ENDIF

!*          1.2    PB2[X]1 for GFL variables, and also PQLI, PQICE.

! input for MF_PHYS and CPG_DIA (useless if NCURRENT_ITER>0).
IF(YL%LACTIVE) THEN
  IF (LSLAG.AND.LTWOTL) THEN
    PQLI(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YL%MP)
  ELSE
    PQLI(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YL%MP9)
  ENDIF
ELSE
  PQLI(KST:KEN,1:NFLEVG)=0.0_JPRB
ENDIF
IF(YI%LACTIVE) THEN
  IF (LSLAG.AND.LTWOTL) THEN
    PQICE(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YI%MP)
  ELSE
    PQICE(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YI%MP9)
  ENDIF
ELSE
  PQICE(KST:KEN,1:NFLEVG)=0.0_JPRB
ENDIF
IF(YR%LACTIVE) THEN
   IF (LSLAG.AND.LTWOTL) THEN
      PQRAIN(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YR%MP)
   ELSE
      PQRAIN(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YR%MP9)
   ENDIF
ELSE
   PQRAIN(KST:KEN,1:NFLEVG)=0.0_JPRB
ENDIF
IF(YS%LACTIVE) THEN
   IF (LSLAG.AND.LTWOTL) THEN
      PQSNOW(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YS%MP)
   ELSE
      PQSNOW(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YS%MP9)
   ENDIF
ELSE
   PQSNOW(KST:KEN,1:NFLEVG)=0.0_JPRB
ENDIF
IF (LSLAG.AND.LTWOTL) THEN
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LADV) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP1) = 0.0_JPRB
    ELSEIF(YCOMP(JGFL)%LT1) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP1) = &
       & PGFL(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP)*PTE  
    ENDIF
  ENDDO
ELSEIF(LSLAG.AND.(.NOT.LTWOTL)) THEN
  DO JGFL=1,NUMFLDS
    IF(YCOMP(JGFL)%LADV) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP1) = 0.0_JPRB
    ELSEIF(YCOMP(JGFL)%LT1) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP1) = &
       & PGFL(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP9)*PTE  
    ENDIF
  ENDDO
ELSE !Eularian
  IF( NCURRENT_ITER == 0 )THEN
    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LT1) THEN
        PGFLT1(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP1)=&
         & PGFL(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP9)*PTE  
      ENDIF
    ENDDO
  ELSE
    DO JGFL=1,NUMFLDS
      IF(YCOMP(JGFL)%LT1) THEN
        PGFLT1(KST:KEN,1:NFLEVG,YCOMP(JGFL)%MP1)=0.0_JPRB
      ENDIF
    ENDDO
  ENDIF
ENDIF

!*          1.3    PB2[X]1 for continuity equation (GMVS).

IF (LSLAG) THEN
  PB2SP1(KST:KEN)=0.0_JPRB
ELSE
  IF( NCURRENT_ITER == 0 )THEN
    PB2SP1(KST:KEN)=PSPT9(KST:KEN)*PTE
  ELSE
    PB2SP1(KST:KEN)=0.0_JPRB
  ENDIF      
ENDIF

!*          2.     PB2[X] for other purposes.
!                  -------------------------- 

!*          2.1    PB2VVEL.

!cf this do loop is furiously non linear, but useless in tl model
IF (.NOT.LDTL) THEN
  ! Non linear: TL code is in CPG_GP_TL.
  DO JLEV=1,NFLEVG
    PB2(KST:KEN,MSLB2VVEL+JLEV-1)=PVVEL0(KST:KEN,JLEV)*PZPRE0F(KST:KEN,JLEV)
  ENDDO
ENDIF

!*          2.2    (gw), (g w_surf) and (g dw).

IF (.NOT.LDTL.AND.LNHDYN.AND.LNH_PDVD.AND.LGWADV.AND.LVERTFE.AND.LVFE_GW) THEN
  ! Not yet coded in the TL code.
  IF (LSLAG.AND.LTWOTL) THEN
    IF (.NOT.(PRESENT(PGWFT0).AND.PRESENT(PGDW0).AND.PRESENT(PGWS0))) &
     & CALL ABOR1(' GPINISLB 2a: missing optional input arguments!')
    DO JLEV=1,NFLEVG
      PB2(KST:KEN,MSLB2GWF+JLEV-1)=PGWFT0(KST:KEN,JLEV)
      PB2(KST:KEN,MSLB2GDW+JLEV-1)=PGDW0(KST:KEN,JLEV)
    ENDDO
    PB2(KST:KEN,MSLB2GWS)=PGWS0(KST:KEN)
  ELSEIF (LSLAG.AND.(.NOT.LTWOTL)) THEN
    IF (.NOT.(PRESENT(PGWFT9).AND.PRESENT(PGDW9).AND.PRESENT(PGWS9))) &
     & CALL ABOR1(' GPINISLB 2b: missing optional input arguments!')
    DO JLEV=1,NFLEVG
      PB2(KST:KEN,MSLB2GWF+JLEV-1)=PGWFT9(KST:KEN,JLEV)
      PB2(KST:KEN,MSLB2GDW+JLEV-1)=PGDW9(KST:KEN,JLEV)
    ENDDO
    PB2(KST:KEN,MSLB2GWS)=PGWS9(KST:KEN)
  ENDIF
ENDIF

!     -------------------------------------------------------------------------

END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('GPINISLB',1,ZHOOK_HANDLE)
END SUBROUTINE GPINISLB
