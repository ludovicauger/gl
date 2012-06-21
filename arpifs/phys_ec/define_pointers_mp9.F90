#ifdef RS6K
@PROCESS NOCHECK
#endif
SUBROUTINE DEFINE_POINTERS_MP9(KYQ_MP9,KYL_MP9,KYI_MP9,KYA_MP9, &
 & KYO3_MP9,KYEXT_MP9,KYGFLC_MP9)

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMCT0   , ONLY : LTWOTL   ,LPC_FULL
USE YOMDYN   , ONLY : NCURRENT_ITER
USE YOM_YGFL , ONLY : YGFL, YGFLC, YQ, YO3, YL, YI, YA, YEXT, NGFL_EXT

#ifdef DOC
!**** *DEFINE_POINTERS_MP9* - ECMWF PHYSICS

!     Purpose.
!     --------
!           Define local pointers KY[X]_MP9 for the input data used in
!           the EC lagged physics. These pointers are equal either to
!           Y[X]%MP9 or Y[X]%MP according to LTWOTL and NCURRENT_ITER.
!           For example, in a SL2TL scheme, the input data which is
!           not t+dt data is ALWAYS "t" data (predictor and corrector
!           steps if PC scheme). In this case:
!           - predictor step: "t" data match with the pointer Y[X]%MP;
!             so KY[X]_MP9=Y[X]%MP.
!           - corrector step: "t" data match with the pointer Y[X]%MP9;
!             so KY[X]_MP9=Y[X]%MP9.
!           In a leap-frog scheme, the input data which is
!           not t+dt data is ALWAYS "t-dt" data (LPC_FULL is not yet
!           implemented when a leap-frog scheme is used with lagged
!           EC physics). In this case KY[X]_MP9=Y[X]%MP9.

!**   Interface.
!     ----------
!        *CALL* *DEFINE_POINTERS_MP9*

!        Explicit arguments :
!        --------------------
!         OUTPUT:
!          KY[X]_MP9 : the pointers.

!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by EC_PHYS and some routines called under EC_PHYS.

!     Reference.
!     ----------

!     Author.
!     -------
!        K. Yessad (CNRM/GMAP) and Deborah Salmond *ECMWF* (FEB 2006).

!     Modifications.
!     --------------
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)    :: KYQ_MP9
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)    :: KYL_MP9
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)    :: KYI_MP9
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)    :: KYA_MP9
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)    :: KYO3_MP9
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)    :: KYEXT_MP9(NGFL_EXT)
INTEGER(KIND=JPIM),OPTIONAL,INTENT(OUT)    :: KYGFLC_MP9(YGFL%NUMFLDS)

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEFINE_POINTERS_MP9',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1.    Interface to global arrays.
!              ---------------------------

! * For a SL2TL (resp. leap-frog scheme) scheme,
!   the following pointers must ALWAYS match with
!   quantities at time t (resp t-dt).

! * Specific humidity:
IF (PRESENT(KYQ_MP9)) THEN
  IF (LTWOTL) THEN
    IF (LPC_FULL) THEN
      IF (NCURRENT_ITER == 0) THEN
        KYQ_MP9=YQ%MP
      ELSE
        KYQ_MP9=YQ%MP9
      ENDIF
    ELSE
      ! In this case, YQ%MP9=YQ%MP.
      KYQ_MP9=YQ%MP9
    ENDIF
  ELSE
    ! * Leap-frog scheme: LPC_FULL with lagged EC physics not yet coded.
    KYQ_MP9=YQ%MP9
  ENDIF
ENDIF

! * Liquid water:
IF (PRESENT(KYL_MP9)) THEN
  IF (LTWOTL) THEN
    IF (LPC_FULL) THEN
      IF (NCURRENT_ITER == 0) THEN
        KYL_MP9=YL%MP
      ELSE
        KYL_MP9=YL%MP9
      ENDIF
    ELSE
      ! In this case, YL%MP9=YL%MP.
      KYL_MP9=YL%MP9
    ENDIF
  ELSE
    ! * Leap-frog scheme: LPC_FULL with lagged EC physics not yet coded.
    KYL_MP9=YL%MP9
  ENDIF
ENDIF

! * Ice:
IF (PRESENT(KYI_MP9)) THEN
  IF (LTWOTL) THEN
    IF (LPC_FULL) THEN
      IF (NCURRENT_ITER == 0) THEN
        KYI_MP9=YI%MP
      ELSE
        KYI_MP9=YI%MP9
      ENDIF
    ELSE
      ! In this case, YI%MP9=YI%MP.
      KYI_MP9=YI%MP9
    ENDIF
  ELSE
    ! * Leap-frog scheme: LPC_FULL with lagged EC physics not yet coded.
    KYI_MP9=YI%MP9
  ENDIF
ENDIF

! * Cloud fraction:
IF (PRESENT(KYA_MP9)) THEN
  IF (LTWOTL) THEN
    IF (LPC_FULL) THEN
      IF (NCURRENT_ITER == 0) THEN
        KYA_MP9=YA%MP
      ELSE
        KYA_MP9=YA%MP9
      ENDIF
    ELSE
      ! In this case, YA%MP9=YA%MP.
      KYA_MP9=YA%MP9
    ENDIF
  ELSE
    ! * Leap-frog scheme: LPC_FULL with lagged EC physics not yet coded.
    KYA_MP9=YA%MP9
  ENDIF
ENDIF

! * Ozone:
IF (PRESENT(KYO3_MP9)) THEN
  IF (LTWOTL) THEN
    IF (LPC_FULL) THEN
      IF (NCURRENT_ITER == 0) THEN
        KYO3_MP9=YO3%MP
      ELSE
        KYO3_MP9=YO3%MP9
      ENDIF
    ELSE
      ! In this case, YO3%MP9=YO3%MP.
      KYO3_MP9=YO3%MP9
    ENDIF
  ELSE
    ! * Leap-frog scheme: LPC_FULL with lagged EC physics not yet coded.
    KYO3_MP9=YO3%MP9
  ENDIF
ENDIF

! * Extra GFL variables:
IF (NGFL_EXT > 0 .AND. PRESENT(KYEXT_MP9)) THEN
  IF (LTWOTL) THEN
    IF (LPC_FULL) THEN
      IF (NCURRENT_ITER == 0) THEN
        KYEXT_MP9(1:NGFL_EXT)=YEXT(1:NGFL_EXT)%MP
      ELSE
        KYEXT_MP9(1:NGFL_EXT)=YEXT(1:NGFL_EXT)%MP9
      ENDIF
    ELSE
      ! In this case, YEXT%MP9=YEXT%MP.
      KYEXT_MP9(1:NGFL_EXT)=YEXT(1:NGFL_EXT)%MP9
    ENDIF
  ELSE
    ! * Leap-frog scheme: LPC_FULL with lagged EC physics not yet coded.
    KYEXT_MP9(1:NGFL_EXT)=YEXT(1:NGFL_EXT)%MP9
  ENDIF
ENDIF

! * All GFL variables:
IF (YGFL%NUMFLDS > 0 .AND. PRESENT(KYGFLC_MP9)) THEN
  IF (LTWOTL) THEN
    IF (LPC_FULL) THEN
      IF (NCURRENT_ITER == 0) THEN
        KYGFLC_MP9(1:YGFL%NUMFLDS)=YGFLC(1:YGFL%NUMFLDS)%MP
      ELSE
        KYGFLC_MP9(1:YGFL%NUMFLDS)=YGFLC(1:YGFL%NUMFLDS)%MP9
      ENDIF
    ELSE
      ! In this case, YGFLC%MP9=YGFLC%MP.
      KYGFLC_MP9(1:YGFL%NUMFLDS)=YGFLC(1:YGFL%NUMFLDS)%MP9
    ENDIF
  ELSE
    ! * Leap-frog scheme: LPC_FULL with lagged EC physics not yet coded.
    KYGFLC_MP9(1:YGFL%NUMFLDS)=YGFLC(1:YGFL%NUMFLDS)%MP9
  ENDIF
ENDIF

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('DEFINE_POINTERS_MP9',1,ZHOOK_HANDLE)
END SUBROUTINE DEFINE_POINTERS_MP9
