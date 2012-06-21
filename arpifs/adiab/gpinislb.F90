SUBROUTINE GPINISLB(&
 ! --- INPUT ---------------------------------------------------------
 & CDCONF,KST,KEN,PTE, &
 & PUT0    ,PVT0     ,PTT0     ,PGFL,  &
 & PSPDT0  ,PSVDT0   ,PSVDAUX0 ,PSPT0, &
 & PUT9    ,PVT9     ,PTT9,    &
 & PSPDT9  ,PSVDT9   ,PSVDAUX9 ,PSPT9, &
 & PRT0    ,PVVEL0   ,PZPRE0F, &
 ! --- OUTPUT --------------------------------------------------------
 & PB2U1   ,PB2V1    ,PB2T1    ,PGFLT1,&
 & PB2PD1  ,PB2VD1   ,PB2VDAUX1, &
 & PB2SP1  , &
 & PB2VVEL ,PQICE    ,PQLI, &
 ! --- INPUT-TEST ----------------------------------------------------
 & CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NPROMA  
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSPRT    ,LNHDYN
USE YOMCST   , ONLY : RD
USE YOMSC2   , ONLY : NFLDSLB1
USE YOM_YGFL , ONLY : YGFL     ,YGFLC    ,YL       ,YI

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
!           

!**   Interface.
!     ----------
!        *CALL* *GPINISLB(...)*

!        Explicit arguments :
!        --------------------

!         (!!! input and output dummy arguments to be documented later)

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
!     -------------------------------------------------------------------------
#endif

IMPLICIT NONE

! (!!! declarations of dummy arguments to be reordered later cf. the list)

! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
INTEGER_M,INTENT(IN) :: KST
INTEGER_M,INTENT(IN) :: KEN
REAL_B,INTENT(IN) :: PTE
REAL_B,INTENT(IN) :: PUT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PGFL (NPROMA,NFLEVG,YGFL%NDIM)
REAL_B,INTENT(IN) :: PSPDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDAUX0(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSPT0(NPROMA)
REAL_B,INTENT(IN) :: PUT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSPDT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDAUX9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSPT9(NPROMA)
REAL_B,INTENT(IN) :: PRT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVVEL0(NPROMA,  NFLEVG)
REAL_B,INTENT(IN) :: PZPRE0F(NPROMA,NFLEVG)

! * OUTPUT:
REAL_B,INTENT(OUT) :: PB2U1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PB2V1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PB2T1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PGFLT1  (NPROMA,NFLEVG,YGFL%NDIM1)
REAL_B,INTENT(OUT) :: PB2PD1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PB2VD1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PB2VDAUX1(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PB2SP1 (NPROMA)
REAL_B,INTENT(OUT) :: PB2VVEL(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PQICE    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PQLI     (NPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL 
REAL_B :: ZRD
INTEGER_M :: JGFL

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPINISLB') CALL ABOR1('GPINISLB: BAD NUMBER OF ARGUMENTS!')

!     -------------------------------------------------------------------------

!*          1.1    PB2[X]1 for U,V,T,q,O3,ql,qi,qa,NH variables.
!                  and also PQLI, PQICE.

IF (LTWOTL) THEN
  PB2U1(KST:KEN,1:NFLEVG) = _ZERO_
  PB2V1(KST:KEN,1:NFLEVG) = _ZERO_
  PB2T1(KST:KEN,1:NFLEVG) = _ZERO_
  IF(YL%LACTIVE) THEN
    PQLI(KST:KEN,1:NFLEVG) = PGFL(KST:KEN,1:NFLEVG,YL%MP)
  ELSE
    PQLI(KST:KEN,1:NFLEVG) = _ZERO_
  ENDIF
  IF(YI%LACTIVE) THEN
    PQICE(KST:KEN,1:NFLEVG) = PGFL(KST:KEN,1:NFLEVG,YI%MP)
  ELSE
    PQICE(KST:KEN,1:NFLEVG) = _ZERO_
  ENDIF
  IF(LNHDYN) THEN
    PB2PD1(KST:KEN,1:NFLEVG) = _ZERO_
    PB2VD1(KST:KEN,1:NFLEVG) = _ZERO_
    IF (NVDVAR==4) THEN
      PB2VDAUX1(KST:KEN,1:NFLEVG) = _ZERO_
    ENDIF
  ENDIF
  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LT1) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1) = _ZERO_
    ENDIF
  ENDDO
ELSEIF(LSLAG) THEN
  PB2U1(KST:KEN,1:NFLEVG) = _ZERO_
  PB2V1(KST:KEN,1:NFLEVG) = _ZERO_
  PB2T1(KST:KEN,1:NFLEVG) = _ZERO_
  IF(YL%LACTIVE) THEN
    PQLI(KST:KEN,1:NFLEVG)= PGFL(KST:KEN,1:NFLEVG,YL%MP)
  ELSE
    PQLI(KST:KEN,1:NFLEVG)= _ZERO_
  ENDIF
  IF(YI%LACTIVE) THEN
     PQICE(KST:KEN,1:NFLEVG)= PGFL(KST:KEN,1:NFLEVG,YI%MP)
  ELSE
    PQICE(KST:KEN,1:NFLEVG)= _ZERO_
  ENDIF
  IF(LNHDYN) THEN
    PB2PD1(KST:KEN,1:NFLEVG)=_ZERO_
    PB2VD1(KST:KEN,1:NFLEVG)=_ZERO_
    IF (NVDVAR==4) THEN
      PB2VDAUX1(KST:KEN,1:NFLEVG)=_ZERO_
    ENDIF
  ENDIF

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LADV) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1) = _ZERO_
    ELSEIF(YGFLC(JGFL)%LT1) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1) = &
       & PGFL(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP)*PTE
    ENDIF
  ENDDO

ELSE !Eularian

  PB2U1(KST:KEN,1:NFLEVG)=PUT9(KST:KEN,1:NFLEVG)*PTE
  PB2V1(KST:KEN,1:NFLEVG)=PVT9(KST:KEN,1:NFLEVG)*PTE
  PB2T1(KST:KEN,1:NFLEVG)=PTT9(KST:KEN,1:NFLEVG)*PTE
  IF(YL%LACTIVE) THEN
    PQLI(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YL%MP)
  ELSE
    PQLI(KST:KEN,1:NFLEVG) = _ZERO_
  ENDIF
  IF(YI%LACTIVE) THEN
    PQICE(KST:KEN,1:NFLEVG)=PGFL(KST:KEN,1:NFLEVG,YI%MP)
  ELSE
    PQICE(KST:KEN,1:NFLEVG) = _ZERO_
  ENDIF
  IF(LNHDYN) THEN
    PB2PD1(KST:KEN,1:NFLEVG)=PSPDT9(KST:KEN,1:NFLEVG)*PTE
    PB2VD1(KST:KEN,1:NFLEVG)=PSVDT9(KST:KEN,1:NFLEVG)*PTE
    IF (NVDVAR==4) THEN
      PB2VDAUX1(KST:KEN,1:NFLEVG)=PSVDAUX9(KST:KEN,1:NFLEVG)*PTE
    ENDIF
  ENDIF

  DO JGFL=1,YGFL%NUMFLDS
    IF(YGFLC(JGFL)%LT1) THEN
      PGFLT1(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP1)=&
       & PGFL(KST:KEN,1:NFLEVG,YGFLC(JGFL)%MP9)*PTE
    ENDIF
  ENDDO
ENDIF

!*          1.2    PB2[X]1 for continuity equation.

IF (LSLAG) THEN
  PB2SP1(KST:KEN)=_ZERO_
ELSE
  PB2SP1(KST:KEN)=PSPT9(KST:KEN)*PTE
ENDIF


!*          3.1    PB2VVEL.

!cf this do loop is furiously non linear, but useless in tl model
PB2VVEL(KST:KEN,1:NFLEVG)=PVVEL0(KST:KEN,1:NFLEVG)*PZPRE0F(KST:KEN,1:NFLEVG)

!     -------------------------------------------------------------------------

END SUBROUTINE GPINISLB
