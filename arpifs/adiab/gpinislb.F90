SUBROUTINE GPINISLB(&
 ! --- INPUT ---------------------------------------------------------
 & CDCONF,KST,KEN,LDADNMI,PLS,PLSAMV,PTE &
 &,PUT0    ,PVT0     ,PTT0     ,PQT0    ,PO3T0    ,PLT0    ,PIT0   &
 &,PAT0    ,PSPDT0    ,PSVDT0    ,PSVDAUX0,PSVT0   ,PSPT0  &
 &,PUT9    ,PVT9     ,PTT9     ,PQT9    ,PO3T9    ,PLT9    ,PIT9   &
 &,PAT9    ,PSPDT9    ,PSVDT9    ,PSVDAUX9,PSVT9   ,PSPT9 &
 &,PRT0    ,PVVEL0   ,PZPRE0F &
 ! --- OUTPUT --------------------------------------------------------
 &,PSLB2U1 ,PSLB2V1  ,PSLB2T1  ,PSLB2Q1 ,PSLB2O31 ,PSLB2L1 ,PSLB2I1 &
 &,PSLB2A1 ,PSLB2PD1 ,PSLB2VD1 ,PSLB2VDAUX1 &
 &,PSLB2SV1,PSLB2SP1 ,PSLB2U0 ,PSLB2V0  &
 &,PSLB2T0 ,PSLB2SP0 &
 &,PSLB2VVEL,PQICE    ,PQLI &
 ! --- INPUT-TEST ----------------------------------------------------
 &,CDLOCK)


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NFPASS   ,NPROMA   ,LGPO3    ,&
            &LGPL     ,LGPI     ,LGPA     ,LSPO3    ,LSPL     ,&
            &LSPI     ,LSPA
USE YOMDYNA  , ONLY : NVDVAR
USE YOMCT0   , ONLY : LSLAG    ,LTWOTL   ,LSPRT    ,LNHDYN
USE YOMCST   , ONLY : RD
USE YOMSC2   , ONLY : NFLDSLB1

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
LOGICAL,INTENT(IN) :: LDADNMI
REAL_B,INTENT(IN) :: PLS
REAL_B,INTENT(IN) :: PLSAMV
REAL_B,INTENT(IN) :: PTE
REAL_B,INTENT(IN) :: PUT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PQT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PO3T0(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PLT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PIT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PAT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSPDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDT0(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDAUX0(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVT0(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN) :: PSPT0(NPROMA)
REAL_B,INTENT(IN) :: PUT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PTT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PQT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PO3T9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PLT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PIT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PAT9 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSPDT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDT9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVDAUX9(NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PSVT9(NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(IN) :: PSPT9(NPROMA)
REAL_B,INTENT(IN) :: PRT0 (NPROMA,NFLEVG)
REAL_B,INTENT(IN) :: PVVEL0(NPROMA,  NFLEVG)
REAL_B,INTENT(IN) :: PZPRE0F(NPROMA,NFLEVG)

! * OUTPUT:
REAL_B,INTENT(OUT) :: PSLB2U1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2V1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2T1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2Q1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2O31 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2L1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2I1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2A1  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2PD1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2VD1 (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2VDAUX1(NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2SV1 (NPROMA,NFLEVG,NFPASS)
REAL_B,INTENT(OUT) :: PSLB2SP1 (NPROMA)
REAL_B,INTENT(OUT) :: PQICE    (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PQLI     (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2U0  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2V0  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2T0  (NPROMA,NFLEVG)
REAL_B,INTENT(OUT) :: PSLB2SP0 (NPROMA)
REAL_B,INTENT(OUT) :: PSLB2VVEL(NPROMA,NFLEVG)

! * INPUT-TEST:
CHARACTER*8,INTENT(IN) :: CDLOCK

!     ------------------------------------------------------------------

! * LOCAL REAL SCALARS:
REAL_B :: ZRD

!     ------------------------------------------------------------------

!     CHECK RELIABILITY OF INPUT ARGUMENTS.

IF(CDLOCK /= 'GPINISLB') CALL ABOR1('GPINISLB: BAD NUMBER OF ARGUMENTS!')

!     -------------------------------------------------------------------------

!*          1.1    PSLB2[X]1 for U,V,T,q,O3,ql,qi,qa,NH variables.
!                  and also PQLI, PQICE.

IF (LTWOTL) THEN
  PSLB2U1(KST:KEN,1:NFLEVG)=PUT0(KST:KEN,1:NFLEVG)*(PTE*PLS)
  PSLB2V1(KST:KEN,1:NFLEVG)=PVT0(KST:KEN,1:NFLEVG)*(PTE*PLS)
  PSLB2T1(KST:KEN,1:NFLEVG)=PTT0(KST:KEN,1:NFLEVG)*(PTE*PLS)
  PSLB2Q1(KST:KEN,1:NFLEVG)=PQT0(KST:KEN,1:NFLEVG)*(PTE*PLS)
  IF(LSPO3.OR.LGPO3) THEN
    PSLB2O31(KST:KEN,1:NFLEVG)=PO3T0(KST:KEN,1:NFLEVG)*(PTE*PLS)
  ENDIF
  IF(LSPL.OR.LGPL) THEN
    PSLB2L1(KST:KEN,1:NFLEVG)=PLT0(KST:KEN,1:NFLEVG)*(PTE*PLSAMV)
    PQLI(KST:KEN,1:NFLEVG)   =PLT0(KST:KEN,1:NFLEVG)
  ELSE
    PQLI(KST:KEN,1:NFLEVG)=_ZERO_
  ENDIF
  IF(LSPI.OR.LGPI) THEN
    PSLB2I1(KST:KEN,1:NFLEVG)=PIT0(KST:KEN,1:NFLEVG)*(PTE*PLSAMV)
    PQICE(KST:KEN,1:NFLEVG)  =PIT0(KST:KEN,1:NFLEVG)
  ELSE
    PQICE(KST:KEN,1:NFLEVG)=_ZERO_
  ENDIF
  IF(LSPA.OR.LGPA) THEN
    PSLB2A1(KST:KEN,1:NFLEVG)=PAT0(KST:KEN,1:NFLEVG)*(PTE*PLSAMV)
  ENDIF
  IF(LNHDYN) THEN
    PSLB2PD1(KST:KEN,1:NFLEVG)=PSPDT0(KST:KEN,1:NFLEVG)*(PTE*PLS)
    PSLB2VD1(KST:KEN,1:NFLEVG)=PSVDT0(KST:KEN,1:NFLEVG)*(PTE*PLS)
    IF (NVDVAR==4) THEN
      PSLB2VDAUX1(KST:KEN,1:NFLEVG)=PSVDAUX0(KST:KEN,1:NFLEVG)*(PTE*PLS)
    ENDIF
  ENDIF
ELSE
  PSLB2U1(KST:KEN,1:NFLEVG)=PUT9(KST:KEN,1:NFLEVG)*(PTE*PLS)
  PSLB2V1(KST:KEN,1:NFLEVG)=PVT9(KST:KEN,1:NFLEVG)*(PTE*PLS)
  PSLB2T1(KST:KEN,1:NFLEVG)=PTT9(KST:KEN,1:NFLEVG)*(PTE*PLS)
  PSLB2Q1(KST:KEN,1:NFLEVG)=PQT9(KST:KEN,1:NFLEVG)*(PTE*PLS)
  IF(LSPO3.OR.LGPO3) THEN
    PSLB2O31(KST:KEN,1:NFLEVG)=PO3T9(KST:KEN,1:NFLEVG)*(PTE*PLS)
  ENDIF
  IF(LSPL.OR.LGPL) THEN
    PSLB2L1(KST:KEN,1:NFLEVG)=PLT9(KST:KEN,1:NFLEVG)*(PTE*PLSAMV)
    PQLI(KST:KEN,1:NFLEVG)=PLT0(KST:KEN,1:NFLEVG)
  ELSE
    PQLI(KST:KEN,1:NFLEVG)=_ZERO_
  ENDIF
  IF(LSPI.OR.LGPI) THEN
    PSLB2I1(KST:KEN,1:NFLEVG)=PIT9(KST:KEN,1:NFLEVG)*(PTE*PLSAMV)
    PQICE(KST:KEN,1:NFLEVG)=PIT0(KST:KEN,1:NFLEVG)
  ELSE
    PQICE(KST:KEN,1:NFLEVG)=_ZERO_
  ENDIF
  IF(LSPA.OR.LGPA) THEN
    PSLB2A1(KST:KEN,1:NFLEVG)=PAT9(KST:KEN,1:NFLEVG)*(PTE*PLSAMV)
  ENDIF
  IF(LNHDYN) THEN
    PSLB2PD1(KST:KEN,1:NFLEVG)=PSPDT9(KST:KEN,1:NFLEVG)*(PTE*PLS)
    PSLB2VD1(KST:KEN,1:NFLEVG)=PSVDT9(KST:KEN,1:NFLEVG)*(PTE*PLS)
    IF (NVDVAR==4) THEN
      PSLB2VDAUX1(KST:KEN,1:NFLEVG)=PSVDAUX9(KST:KEN,1:NFLEVG)*(PTE*PLS)
    ENDIF
  ENDIF
ENDIF

!*          1.2    PSLB2[X]1 for continuity equation.

IF (LTWOTL) THEN
  PSLB2SP1(KST:KEN)=PSPT0(KST:KEN)*(PTE*PLS)
ELSE
  PSLB2SP1(KST:KEN)=PSPT9(KST:KEN)*(PTE*PLS)
ENDIF

!*          1.3    PSLB2[X]1 for passive scalars.

IF (LTWOTL) THEN
  PSLB2SV1(KST:KEN,1:NFLEVG,1:NFPASS)=PSVT0(KST:KEN,1:NFLEVG,1:NFPASS)*(PTE*PLS)
ELSE
  PSLB2SV1(KST:KEN,1:NFLEVG,1:NFPASS)=PSVT9(KST:KEN,1:NFLEVG,1:NFPASS)*(PTE*PLS)
ENDIF

!*          2.1    PSLB2[X]0 for U,V,T, continuity eqn when useful.

! (lslag,lsprt,ldadnmi.or.cdconf='M')=(F,F,F): nothing done
! (lslag,lsprt,ldadnmi.or.cdconf='M')=(T,F,F): nothing done
! (lslag,lsprt,ldadnmi.or.cdconf='M')=(F,T,F): store T0
! (lslag,lsprt,ldadnmi.or.cdconf='M')=(T,T,F): store T0
! (lslag,lsprt,ldadnmi.or.cdconf='M')=(F,F,T): nothing done
! (lslag,lsprt,ldadnmi.or.cdconf='M')=(T,F,T): store U0,V0,prehyd0,T0
! (lslag,lsprt,ldadnmi.or.cdconf='M')=(F,T,T): store U0,V0,prehyd0,RT0/Rd
! (lslag,lsprt,ldadnmi.or.cdconf='M')=(T,T,T): store U0,V0,prehyd0,RT0/Rd

IF (LSLAG.OR.LSPRT) THEN

  IF (LDADNMI.OR.CDCONF == 'M') THEN

    PSLB2U0(KST:KEN,1:NFLEVG)=PUT0(KST:KEN,1:NFLEVG)
    PSLB2V0(KST:KEN,1:NFLEVG)=PVT0(KST:KEN,1:NFLEVG)

    PSLB2SP0(KST:KEN)=PSPT0(KST:KEN)

    IF (LSPRT) THEN
      ZRD=_ONE_/RD
      PSLB2T0(KST:KEN,1:NFLEVG)=PRT0(KST:KEN,1:NFLEVG)*ZRD
    ELSE
      PSLB2T0(KST:KEN,1:NFLEVG)=PTT0(KST:KEN,1:NFLEVG)
    ENDIF

  ELSE

    IF (LSPRT) THEN
      PSLB2T0(KST:KEN,1:NFLEVG)=PTT0(KST:KEN,1:NFLEVG)
    ENDIF

  ENDIF
ENDIF

!*          3.1    PSLB2VVEL.

!cf this do loop is furiously non linear, but useless in tl model
PSLB2VVEL(KST:KEN,1:NFLEVG)=PVVEL0(KST:KEN,1:NFLEVG)*PZPRE0F(KST:KEN,1:NFLEVG)

!     -------------------------------------------------------------------------

RETURN
END SUBROUTINE GPINISLB
