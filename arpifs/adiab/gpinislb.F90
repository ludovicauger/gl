SUBROUTINE GPINISLB(&
 ! --- INPUT ---------------------------------------------------------
 & KST,KEN,PTE, &
 & PGFL,  &
 & PUT9    ,PVT9     ,PTT9,    &
 & PSPDT9  ,PSVDT9   ,PNHX9 ,PSPT9, &
 & PVVEL0   ,PZPRE0F, &
 ! --- OUTPUT --------------------------------------------------------
 & PB2U1   ,PB2V1    ,PB2T1    ,PGFLT1,&
 & PB2PD1  ,PB2VD1   ,PGMVNHX1, &
 & PB2SP1  , &
 & PB2VVEL ,PQICE    ,PQLI, &
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)  

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA  
USE YOMDYNA  , ONLY : NVDVAR   ,LGWADV
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LNHDYN
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YL       ,YI
USE YOMDYN   , ONLY : NCURRENT_ITER

#ifdef DOC
!**** *GPINISLB* - 

!     Purpose.
!     --------

!      Setups "SLB2" buffer and also PQLI and PQICE.
!      Roughly:
!      - sl2tl:           pslb2X1=pXt0*(PTE*PLS) (X other than ql,qi,qa)
!                         pslb2X1=pXt0*(PTE*PLSAMV) (ql,qi,qa)
!                         pqli=plt0; pqice=pit0 when useful, zero otherwise
!      - leap-frog:       pslb2X1=pXt9*(PTE*PLS) (X other than ql,qi,qa)
!                         pslb2X1=pXt9*(PTE*PLSAMV) (ql,qi,qa)
!                         pqli=plt0; pqice=pit0 when useful, zero otherwise
!      - lslag or lsprt:  pslb2X0=pXt0 for U,V,T or RT/Rd,prehyd when useful
!      - in all cases:    pslb2vvel=omega at t (omega=Dprehyd/Dt)

!**   Interface.
!     ----------
!        *CALL* *GPINISLB(...)*

!        Explicit arguments :
!        --------------------

!         (!!! input and output dummy arguments to be documented later)
!              See CPG_GP for more information.

!         INPUT-TEST:
!          CDLOCK     : contains the name of the current subroutine;
!                       is used to check the number of dummy arguments.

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
!     C. Fischer : 02-06-28 add doc header, a comment for TL and rename NHS var
!     K. Yessad  : 02-11-13 cleanings + improve vectorization.
!     M.Hamrud      01-Oct-2003 CY28 Cleaning
!     K. Yessad  : Jul 2004 cleanings.
!     J. Vivoda  : 20-Feb-2005 3TL Eul PC scheme
!     F. Bouyssel: 22-Mar-2005 Correction for non advected var. in SL 
!     R. Brozkova: 18-Jul-2005 VDAUX arrays => "X" term regular GMV arrays
!     -------------------------------------------------------------------------
#endif

IMPLICIT NONE

! (!!! declarations of dummy arguments to be reordered later cf. the list)

INTEGER(KIND=JPIM),INTENT(IN)    :: KST 
INTEGER(KIND=JPIM),INTENT(IN)    :: KEN 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTE 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PGFL(NPROMA,NFLEVG,YGFL%NDIM) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PUT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PTT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPDT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSVDT9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PNHX9(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PSPT9(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PVVEL0(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(IN)    :: PZPRE0F(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2U1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2V1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2T1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGFLT1(NPROMA,NFLEVG,YGFL%NDIM1) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2PD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2VD1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PGMVNHX1(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2SP1(NPROMA) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PB2VVEL(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQICE(NPROMA,NFLEVG) 
REAL(KIND=JPRB)   ,INTENT(OUT)   :: PQLI(NPROMA,NFLEVG) 
CHARACTER(LEN=8)  ,INTENT(IN)    :: CDLOCK 

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: JGFL
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPINISLB',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPINISLB') CALL ABOR1('GPINISLB: BAD NUMBER OF ARGUMENTS!')

!     -------------------------------------------------------------------------

!*          1.1    PB2[X]1 for U,V,T,q,O3,ql,qi,qa,NH variables.
!                  and also PQLI, PQICE.

IF (LSLAG.AND.LTWOTL) THEN
  PB2U1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  PB2V1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  PB2T1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  IF(YL%LACTIVE) THEN
    PQLI(KST:KEN,1:NFLEVG) = PGFL(KST:KEN,1:NFLEVG,YL%MP)
  ELSE
    PQLI(KST:KEN,1:NFLEVG) = 0.0_JPRB
  ENDIF
  IF(YI%LACTIVE) THEN
    PQICE(KST:KEN,1:NFLEVG) = PGFL(KST:KEN,1:NFLEVG,YI%MP)
  ELSE
    PQICE(KST:KEN,1:NFLEVG) = 0.0_JPRB
  ENDIF
  IF(LNHDYN) THEN
    PB2PD1(KST:KEN,1:NFLEVG) = 0.0_JPRB
    PB2VD1(KST:KEN,1:NFLEVG) = 0.0_JPRB
    IF (NVDVAR==4.AND. .NOT.LGWADV) THEN
      PGMVNHX1(KST:KEN,1:NFLEVG) = 0.0_JPRB
    ENDIF
  ENDIF
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1) = 0.0_JPRB
    ELSEIF(YGFLC(JGFL)%LT1) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1) = &
       & PGFL(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP)*PTE  
    ENDIF
  ENDDO

ELSEIF(LSLAG.AND.(.NOT.LTWOTL)) THEN
  PB2U1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  PB2V1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  PB2T1(KST:KEN,1:NFLEVG) = 0.0_JPRB
  IF(YL%LACTIVE) THEN
    PQLI(KST:KEN,1:NFLEVG)= PGFL(KST:KEN,1:NFLEVG,YL%MP)
  ELSE
    PQLI(KST:KEN,1:NFLEVG)= 0.0_JPRB
  ENDIF
  IF(YI%LACTIVE) THEN
    PQICE(KST:KEN,1:NFLEVG)= PGFL(KST:KEN,1:NFLEVG,YI%MP)
  ELSE
    PQICE(KST:KEN,1:NFLEVG)= 0.0_JPRB
  ENDIF
  IF(LNHDYN) THEN
    PB2PD1(KST:KEN,1:NFLEVG)=0.0_JPRB
    PB2VD1(KST:KEN,1:NFLEVG)=0.0_JPRB
    IF (NVDVAR==4.AND. .NOT.LGWADV) THEN
      PGMVNHX1(KST:KEN,1:NFLEVG)=0.0_JPRB
    ENDIF
  ENDIF

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1) = 0.0_JPRB
    ELSEIF(YGFLC(JGFL)%LT1) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1) = &
       & PGFL(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP9)*PTE  
    ENDIF
  ENDDO

ELSE !Eularian

  IF( NCURRENT_ITER==0 )THEN 
    PB2U1(KST:KEN,1:NFLEVG)=PUT9(KST:KEN,1:NFLEVG)*PTE
    PB2V1(KST:KEN,1:NFLEVG)=PVT9(KST:KEN,1:NFLEVG)*PTE
    PB2T1(KST:KEN,1:NFLEVG)=PTT9(KST:KEN,1:NFLEVG)*PTE
    IF(LNHDYN) THEN
      PB2PD1(KST:KEN,1:NFLEVG)=PSPDT9(KST:KEN,1:NFLEVG)*PTE
      PB2VD1(KST:KEN,1:NFLEVG)=PSVDT9(KST:KEN,1:NFLEVG)*PTE
      IF (NVDVAR==4) THEN
        PGMVNHX1(KST:KEN,1:NFLEVG)=PNHX9(KST:KEN,1:NFLEVG)*PTE
      ENDIF
    ENDIF
  ELSE
    PB2U1(KST:KEN,1:NFLEVG)=0.0_JPRB
    PB2V1(KST:KEN,1:NFLEVG)=0.0_JPRB
    PB2T1(KST:KEN,1:NFLEVG)=0.0_JPRB
    IF(LNHDYN) THEN
      PB2PD1(KST:KEN,1:NFLEVG)=0.0_JPRB
      PB2VD1(KST:KEN,1:NFLEVG)=0.0_JPRB
      IF (NVDVAR==4) THEN
        PGMVNHX1(KST:KEN,1:NFLEVG)=0.0_JPRB
      ENDIF
    ENDIF
  ENDIF

  IF(YL%LACTIVE) THEN
    PQLI(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YL%MP)
  ELSE
    PQLI(KST:KEN,1:NFLEVG) = 0.0_JPRB
  ENDIF
  IF(YI%LACTIVE) THEN
    PQICE(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YI%MP)
  ELSE
    PQICE(KST:KEN,1:NFLEVG) = 0.0_JPRB
  ENDIF
  IF(LNHDYN) THEN
    PB2PD1(KST:KEN,1:NFLEVG)=PSPDT9(KST:KEN,1:NFLEVG)*PTE
    PB2VD1(KST:KEN,1:NFLEVG)=PSVDT9(KST:KEN,1:NFLEVG)*PTE
    IF (NVDVAR==4) THEN
      PGMVNHX1(KST:KEN,1:NFLEVG)=PNHX9(KST:KEN,1:NFLEVG)*PTE
    ENDIF
  ENDIF

  IF( NCURRENT_ITER == 0 )THEN
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LT1) THEN
        PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1)=&
         & PGFL(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP9)*PTE  
      ENDIF
    ENDDO
  ELSE
    DO JGFL=1,YGFL%NUMFLDS
      IF(YGFLC(JGFL)%LT1) THEN
        PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1)=0.0_JPRB
      ENDIF
    ENDDO
  ENDIF

ENDIF

!*          1.2    PB2[X]1 for continuity equation.

IF (LSLAG) THEN
  PB2SP1(KST:KEN)=0.0_JPRB
ELSE
  IF( NCURRENT_ITER == 0 )THEN
    PB2SP1(KST:KEN)=PSPT9(KST:KEN)*PTE
  ELSE
    PB2SP1(KST:KEN)=0.0_JPRB
  ENDIF      
ENDIF

!*          3.1    PB2VVEL.

!cf this do loop is furiously non linear, but useless in tl model
PB2VVEL(KST:KEN,1:NFLEVG)=PVVEL0(KST:KEN,1:NFLEVG)*PZPRE0F(KST:KEN,1:NFLEVG)

!     -------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('GPINISLB',1,ZHOOK_HANDLE)
END SUBROUTINE GPINISLB
