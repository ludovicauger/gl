SUBROUTINE SUPTRGPNH(KGPNH,KGPN3Y,KGPNRR,KGPNGL,KGPNGM,KGPNWW,&
 & KGPNH_U , KGPNH_V , KGPNH_T, KGPNH_PD, KGPNH_VD, KGPNH_SP, &
 & KFGPNH)

! SUPTRGPNH - Pointers of PTRGPNH.
!             See PTRGPNH for comments of dummy arguments.
!             KFGPNH is the number of 2D fields contained in GPNH.
!             (matches with NFGPNH of YOMDIM).

! Purpose
! -------

! Interface
! ---------

! Externals
! ---------

! Method
! ------
!   Pointers for GPNH buffer

! Reference
! ---------

! Author
! ------
!      Nov-2001 J. VIVODA (with name ald/adiab/ESTR_POINTERS).

! Modifications
! -------------
!   01-Oct-2003 M. Hamrud  CY28 Cleaning
!   10-Jun-2004 J. Masek   NH cleaning (LPC_NOTR)
!   06-Jul-2004 K. Yessad  Becomes an ARP/ALD setup routine
!                          (old name was ESTR_POINTERS).
! End Modifications
!------------------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM     ,JPRB
USE YOMCT0   , ONLY : LNHDYN   ,LPC_OLD  ,LPC_FULL
USE YOMDYN   , ONLY : LPC_XIDT
USE YOMDIM   , ONLY : NFLEVG
USE YOMHOOK  , ONLY : LHOOK    ,DR_HOOK

!------------------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNH 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPN3Y 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNRR 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNGL 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNGM 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNWW 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNH_U 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNH_V 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNH_T 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNH_PD 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNH_VD 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KGPNH_SP 
INTEGER(KIND=JPIM),INTENT(OUT)   :: KFGPNH

!------------------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IDEFAULT, ITMP

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPTRGPNH',0,ZHOOK_HANDLE)

!------------------------------------------------------------------------------

IDEFAULT = -1

! 0. Set default values
KGPNH           = IDEFAULT
KGPN3Y          = IDEFAULT
KGPNRR          = IDEFAULT
KGPNGL          = IDEFAULT
KGPNGM          = IDEFAULT
KGPNWW          = IDEFAULT
KGPNH_U         = IDEFAULT
KGPNH_V         = IDEFAULT
KGPNH_T         = IDEFAULT
KGPNH_PD        = IDEFAULT
KGPNH_VD        = IDEFAULT
KGPNH_SP        = IDEFAULT

! 1. Set_pointers

KGPNH= 1
ITMP = 1
KFGPNH=0

IF( LPC_OLD.AND.LNHDYN )THEN

  KGPN3Y = KGPNH
  KGPNRR = KGPN3Y+NFLEVG
  KGPNGL = KGPNRR+NFLEVG
  KGPNGM = KGPNGL+NFLEVG
  KGPNWW = KGPNGM+NFLEVG
  KFGPNH = KFGPNH+5*NFLEVG

ELSEIF( LPC_FULL.AND.LPC_XIDT )THEN

  KGPNH_U = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_V = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_T = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_SP= ITMP;    ITMP = ITMP + NFLEVG
  KFGPNH = KFGPNH+4*NFLEVG

  IF( LNHDYN )THEN
    KGPNH_PD = ITMP; ITMP = ITMP + NFLEVG
    KGPNH_VD = ITMP; ITMP = ITMP + NFLEVG
    KFGPNH = KFGPNH+2*NFLEVG
  ENDIF

ENDIF

!------------------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUPTRGPNH',1,ZHOOK_HANDLE)

END SUBROUTINE SUPTRGPNH

