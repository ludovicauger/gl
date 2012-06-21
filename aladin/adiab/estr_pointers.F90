SUBROUTINE ESTR_POINTERS(KGPNH,KGPN3Y,KGPNRR,KGPNGL,KGPNGM,KGPNWW,&
 & KGPNH_U , KGPNH_V , KGPNH_T, KGPNH_PD, KGPNH_VD, KGPNH_SP &
 & )  

!**** *ESTR_POINTERS* - Pointers for PGPNH buffer

!     Purpose.
!     --------
!**   Interface.
!     ----------

!        Explicit arguments :  
!        --------------------  

!        Implicit arguments :
!        --------------------

!        Method.
!        -------
!             Pointers for GPNH buffer

!        Externals.
!        ----------
!             SC2RDG
!             SC2WRG
!             Called by CPGLAG

!        Reference.
!        ----------

!        Author.
!        -------
!        J. VIVODA  

!        Original : November 2001
!     ------------------------------------------------------------------

!        Modifications.
!        --------------
!        M.Hamrud      01-Oct-2003 CY28 Cleaning

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG
USE YOMCT0   , ONLY : LNHDYN ,LPC_OLD, LPC_NOTR, LPC_FULL, LPC_XIDT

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
INTEGER(KIND=JPIM) :: IDEFAULT, ITMP
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('ESTR_POINTERS',0,ZHOOK_HANDLE)
IDEFAULT = -1

!     0. Set default values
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

!     1.  Set_pointers

KGPNH= 1
ITMP = 1

IF( LPC_OLD.AND.LNHDYN )THEN

  KGPN3Y = KGPNH
  KGPNRR = KGPN3Y+NFLEVG
  KGPNGL = KGPNRR+NFLEVG
  KGPNGM = KGPNGL+NFLEVG
  KGPNWW = KGPNGM+NFLEVG

ELSEIF( LPC_NOTR )THEN

  KGPNH_U = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_V = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_T = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_SP= ITMP;    ITMP = ITMP + 1

  IF( LNHDYN )THEN
    KGPNH_PD = ITMP; ITMP = ITMP + NFLEVG
    KGPNH_VD = ITMP; ITMP = ITMP + NFLEVG
  ENDIF

ELSEIF( LPC_FULL.AND.LPC_XIDT )THEN

  KGPNH_U = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_V = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_T = ITMP;    ITMP = ITMP + NFLEVG
  KGPNH_SP= ITMP;    ITMP = ITMP + NFLEVG

  IF( LNHDYN )THEN
    KGPNH_PD = ITMP; ITMP = ITMP + NFLEVG
    KGPNH_VD = ITMP; ITMP = ITMP + NFLEVG
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('ESTR_POINTERS',1,ZHOOK_HANDLE)
END SUBROUTINE ESTR_POINTERS
