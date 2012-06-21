SUBROUTINE INI2SCAN2M(CDCONF,LDHFP,&
                      &KGT1,KUT1,KVT1,KSPT1,KTT1,KQT1,KO3T1,KLT1,&
                      &KIT1,KAT1,KSPD1,KSVD1,KSVT1,KVVELPP,KTPP,&
                      &KGPUA,KFLDSGT1,KVDAUX1,KFLDSGT1AUX)

!**** *INI2SCAN2M*  - Initialise pointers for t+dt variables.

!     Purpose.
!     --------
!           Initialise pointers for t+dt variables.

!           This initialisation has to be done according the order
!           which is used in the direct spectral transforms.
!           For spectral non-auxiliary variables, the "standard" order is the
!           following one:
!           U,V,ln(prehyds),
!           passive scalars,
!           thermodynamic variables (T,q,O3,ql,qi,qa)
!           additional NH variables (SPD,SVD)

!**   Interface.
!     ----------
!        *CALL* *INI2SCAN2M

!        Explicit arguments :
!        --------------------
!        * INPUT:
!        CDCONF,LDHFP:
!        * OUTPUT:
!        KGT1,KUT1,KVT1,KSPT1,KTT1,KQT1,KO3T1,KLT1,
!        KIT1,KAT1,KSPD1,KSVD1,KSVT1,KVVELPP,KTPP,
!        KGPUA,KFLDSGT1,KVDAUX1,KFLDSGT1AUX

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        None

!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original : ???
!        K. YESSAD (02-04-2003): bug correction + cleanings
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMCT0   , ONLY : LSPRT    ,LNHDYN
USE YOMDIM   , ONLY : NUNDEFLD  ,NFLEVG   ,NFTHER   ,NFPASS   ,LGPUA    ,&
            &LGPQ     ,LGPO3    ,LGPL     ,LGPI     ,LGPA     ,&
            &LSPQ     ,LSPO3    ,LSPL     ,LSPI     ,LSPA 
USE YOMAUX   , ONLY : LVDAUX


IMPLICIT NONE


! * INPUT:
CHARACTER*1,INTENT(IN) :: CDCONF
LOGICAL,INTENT(IN) :: LDHFP

! * OUTPUT:
INTEGER_M,INTENT(OUT) :: KGT1
INTEGER_M,INTENT(OUT) :: KUT1
INTEGER_M,INTENT(OUT) :: KVT1
INTEGER_M,INTENT(OUT) :: KSPT1
INTEGER_M,INTENT(OUT) :: KTT1
INTEGER_M,INTENT(OUT) :: KQT1
INTEGER_M,INTENT(OUT) :: KO3T1
INTEGER_M,INTENT(OUT) :: KLT1
INTEGER_M,INTENT(OUT) :: KIT1
INTEGER_M,INTENT(OUT) :: KAT1
INTEGER_M,INTENT(OUT) :: KSPD1
INTEGER_M,INTENT(OUT) :: KSVD1
INTEGER_M,INTENT(OUT) :: KSVT1
INTEGER_M,INTENT(OUT) :: KVVELPP
INTEGER_M,INTENT(OUT) :: KTPP
INTEGER_M,INTENT(OUT) :: KGPUA
INTEGER_M,INTENT(OUT) :: KFLDSGT1
INTEGER_M,INTENT(OUT) :: KVDAUX1
INTEGER_M,INTENT(OUT) :: KFLDSGT1AUX

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IPTR, IPTX, JV

!-------------------------------------------------------------------

! Initialise pointers to sensible values to avoid array bounds violations

KGT1   =NUNDEFLD
KUT1   =NUNDEFLD
KVT1   =NUNDEFLD
KSPT1  =NUNDEFLD
KSVT1  =NUNDEFLD
KTT1   =NUNDEFLD
KQT1   =NUNDEFLD
KO3T1  =NUNDEFLD
KLT1   =NUNDEFLD
KIT1   =NUNDEFLD
KAT1   =NUNDEFLD
KSPD1  =NUNDEFLD
KSVD1  =NUNDEFLD
KVVELPP=NUNDEFLD
KTPP   =NUNDEFLD
KGPUA  =NUNDEFLD
KVDAUX1=NUNDEFLD

KGT1 = 1
KUT1 = KGT1
KVT1 = KUT1 + NFLEVG
KSPT1= KVT1 + NFLEVG
IF (NFPASS >= 1) THEN
  KSVT1= KSPT1+ 1
ENDIF
KTT1 = KSPT1 + 1 + NFLEVG*NFPASS
IPTX = KTT1
IF (LSPQ) THEN
  KQT1 = IPTX + NFLEVG
  IPTX = KQT1
ENDIF
IF (LSPO3) THEN
  KO3T1 = IPTX + NFLEVG
  IPTX  = KO3T1
ENDIF
IF (LSPL) THEN
  KLT1 = IPTX + NFLEVG
  IPTX = KLT1
ENDIF
IF (LSPI) THEN
  KIT1 = IPTX + NFLEVG
  IPTX = KIT1
ENDIF
IF (LSPA) THEN
  KAT1 = IPTX + NFLEVG
  IPTX = KAT1
ENDIF
IF (LNHDYN) THEN
  KSPD1= IPTX + NFLEVG
  IPTX = KSPD1
  KSVD1= IPTX + NFLEVG
  IPTX = KSVD1
ENDIF
KFLDSGT1 = 2*NFLEVG+1+NFTHER*NFLEVG+NFPASS*NFLEVG
IF (CDCONF == 'C') THEN
  KVVELPP  = KGT1 + KFLDSGT1
  KFLDSGT1 = KFLDSGT1 + NFLEVG
ENDIF
IF (CDCONF == 'C'.AND.LSPRT) THEN
  KTPP     = KGT1 + KFLDSGT1
  KFLDSGT1 = KFLDSGT1 + NFLEVG
ENDIF
IF (LGPUA.AND..NOT.LDHFP) THEN
  KGPUA = KGT1 + KFLDSGT1
  IPTR = KGPUA
  IF (LGPQ) THEN
    KQT1 = IPTR
    IPTR = KQT1+NFLEVG
  ENDIF
  IF (LGPO3) THEN
    KO3T1 = IPTR
    IPTR = KO3T1+NFLEVG
  ENDIF
  IF (LGPL) THEN
    KLT1 = IPTR
    IPTR = KLT1+NFLEVG
  ENDIF
  IF (LGPI) THEN
    KIT1 = IPTR
    IPTR = KIT1+NFLEVG
  ENDIF
  IF (LGPA) THEN
    KAT1 = IPTR
    IPTR = KAT1+NFLEVG
  ENDIF
ENDIF

IPTX=1

IF (LVDAUX) THEN
  KVDAUX1= IPTX
  IPTX = IPTX+NFLEVG
ENDIF

KFLDSGT1AUX=IPTX-1

!     ------------------------------------------------------------------

END SUBROUTINE INI2SCAN2M
