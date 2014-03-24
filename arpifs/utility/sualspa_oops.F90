SUBROUTINE SUALSPA_OOPS

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMCT0   , ONLY : LNHDYN, NPRINTLEV, LALLOPR , LELAM
USE YOMDIM   , ONLY : YRDIM
USE YOMDIMV  , ONLY : YRDIMV
USE YOMDIMF  , ONLY : NFTHER, NS3D, LSPT
USE YOMSP    , ONLY : SPA3, SPVOR, SPDIV, SPHV, SPT, SPQ, SPO3, SPL, SPI, &
 & SPA1, SPUB, SPVB, SPSPD, SPSVD, SPNHX, SPGFL, SPVOR_FLT, SPDIV_FLT
USE YOMLUN   , ONLY : NULOUT
USE YOMDYNA  , ONLY : LNHX, LGRADSP
USE YOM_YGFL , ONLY : YGFL, YQ, YL, YI, YO3
USE YOMGRIB  , ONLY : NGRBVO, NGRBD, NGRBT, NGRBQ, NGRBO3, &
 & NGRBCLWC, NGRBCIWC, NGRB118, NGRB119, NGRBSP3
USE YOMSP_PTRS, ONLY : MSPTR_VOR, MSPTR_DIV, MSPTR_T, MSPTR_SPD, &
 & MSPTR_SVD ,MSPTR_GFL, MSPTR_UB, MSPTR_VB

!**** *SUALSPA_OOPS * - Routine to allocate space for SPA3

!     Purpose.
!     --------
!           Allocate space for SPA3

!**   Interface.
!     ----------
!        *CALL* *SUALSPA_OOPS*

!     Explicit arguments :  None
!     --------------------

!     Implicit arguments :
!     --------------------

!     Method.
!     -------
!     Externals.
!     ----------

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*
!      Original : 87-10-26

!     Modifications.
!     --------------
!      R. El Khatib  01-08-20 make Ozone pointer point somewhere in any case for safety
!      P.Smolikova 02-09-30 SPA3AUX allocation for d4 in NH
!      M.Hamrud   03-08-01 GFL introduction
!      C.Fischer  03-09-30 Aladin mean wind profiles spa1
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      G.Radnoti  04-03-19 nflevg becomes nflevl for Aladin B-level
!      R.Brozkova 05-07-17 "X" part of div.: SPNHX to NFTHER (prev. SPVDAUX)
!      J.Hague    13-08-05 OOPS version which does not allocate SPAs
!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IPT, JF,JN,JV,IOFF

LOGICAL :: LLP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

ASSOCIATE(NFLSUR=>YRDIMV%NFLSUR, NFLEVL=>YRDIMV%NFLEVL, &
 & NSPEC2=>YRDIM%NSPEC2)
IF (LHOOK) CALL DR_HOOK('SUALSPA_OOPS',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

LLP = NPRINTLEV >= 1.OR. LALLOPR

! * Individual GMV SP(X), and SPHV:
IF ( ALLOCATED(NGRBSP3)) DEALLOCATE(NGRBSP3)
ALLOCATE(NGRBSP3(NS3D))

IF (NS3D >= 1) THEN
  MSPTR_VOR = 1
  NGRBSP3(MSPTR_VOR)=NGRBVO
ENDIF
IF (NS3D >= 2) THEN
  MSPTR_DIV = 2
  NGRBSP3(MSPTR_DIV)=NGRBD
ENDIF
IPT = 3
IF(LSPT) THEN
  MSPTR_T = IPT
  NGRBSP3(IPT)=NGRBT
  IPT = IPT+1
ELSE
  MSPTR_T = 1
ENDIF
IF(LNHDYN) THEN
  MSPTR_SPD = IPT
  NGRBSP3(IPT)=NGRB118 ! Temporary until proper grib code assigned
  IPT=IPT+1
  MSPTR_SVD = IPT
  NGRBSP3(IPT)=NGRB119 ! Temporary until proper grib code assigned
  IPT=IPT+1
  IF(LNHX) THEN
    NGRBSP3(IPT)=-99 ! There is no grib code.
    IPT=IPT+1
  ENDIF
ELSE
  MSPTR_SPD = 1
  MSPTR_SVD = 1
ENDIF

! * SPGFL and individual GFL SP(X).
IOFF=2+NFTHER
IF(YGFL%NUMSPFLDS > 0) THEN
  MSPTR_GFL = IOFF+1
ELSE
  MSPTR_GFL = 1
ENDIF
IF(YQ%LSP) THEN
  NGRBSP3(IOFF+YQ%MPSP)=NGRBQ
ENDIF
IF(YO3%LSP) THEN
  NGRBSP3(IOFF+YO3%MPSP)=NGRBO3
ENDIF
IF(YL%LSP) THEN
  NGRBSP3(IOFF+YL%MPSP)=NGRBCLWC
ENDIF
IF(YI%LSP) THEN
  NGRBSP3(IOFF+YI%MPSP)=NGRBCIWC
ENDIF

IF( LGRADSP ) THEN
  ALLOCATE(SPVOR_FLT(1:NFLSUR,1:NSPEC2))
  ALLOCATE(SPDIV_FLT(1:NFLSUR,1:NSPEC2))
  IF(LLP) THEN
    WRITE(NULOUT,9990) 'SPVOR_FLT     ',SIZE(SPVOR_FLT     ),SHAPE(SPVOR_FLT  )
    WRITE(NULOUT,9990) 'SPDIV_FLT     ',SIZE(SPDIV_FLT     ),SHAPE(SPDIV_FLT  )
  ENDIF
ENDIF

9990 FORMAT(1X,'ARRAY ',A10,' ALLOCATED ',8I8)

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUALSPA_OOPS',1,ZHOOK_HANDLE)
END ASSOCIATE
END SUBROUTINE SUALSPA_OOPS

