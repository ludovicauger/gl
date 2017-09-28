SUBROUTINE CPVPOSPR(KFPCONF,YDFPFIELDS,CDCONF)

!**** *CPVPOSPR*  - COMPUTE FIELD POINTERS FOR VERTICAL POST-PROCESSING

!     PURPOSE.
!     --------
!        Compute the pointers of the post-processing fields so that
!        the fields are stored one after the others in the arrays
!        - GT1 (fitted fields) 
!        - GAUX (not fitted fields).
!        - DYNFP (horizontally post-processed fields).
!        Fields not requested are pointing at adress 0
!         To fit the spectral transforms ordering, fields are ordered in GT1 as follows : 
!          all "U", then all "V", then all scalars

!**   INTERFACE.
!     ----------
!       *CALL* *CPVPOSPR*

!        EXPLICIT ARGUMENTS
!        --------------------
!           INPUT  :
!           KFPCONF : configuration of the post-processing :
!                     0 : vertical interpolation only (<CFPFMT='MODEL'>)
!                     1 : gridpoint post-processing, possibly with spectral filters (<NFPOS=1>)
!                     2 : gridpoint/spectral post-processing (spectral outputs possible) (<NFPOS=2>)
!        CDCONF   : Configuration of work for vertical post-processing

!        IMPLICIT ARGUMENTS
!        -----------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------
!      RYAD EL KHATIB *METEO-FRANCE*
!      ORIGINAL : 94-04-08

!     MODIFICATIONS.
!     --------------
!    R. El Khatib : 01-03-28 compute QFPTYPE%IGT1 in the proper order to fit the spectral transforms
!    R. El Khatib : 01-04-04 QFPTYPE%IGT1(0) after inverse spectral transform
!    R. El Khatib : 02-21-20 Fullpos B-level distribution + remove IO scheme
!    R. El Khatib : 03-04-17 Fullpos improvemnts
!    M.Hamrud      01-Oct-2003 CY28 Cleaning
!      R. El Khatib 17-Jul-2013 FABEC post-processing
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE TYPE_FPFIELDS      , ONLY : TFPFIELDS
USE YOMVPOS  , ONLY : QFPTYPE ,NFPOSDYN ,NFPTRDYN
USE YOMFPDIM , ONLY : NFPVECG ,NFPIVECG

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN)    :: KFPCONF
TYPE (TFPFIELDS)  , INTENT(IN)    :: YDFPFIELDS
CHARACTER(LEN=1)  ,INTENT(IN)    :: CDCONF 
INTEGER(KIND=JPIM) :: IPTRGPX  ! last pointer for GAUX
INTEGER(KIND=JPIM) :: IPTRGFP  ! last pointer for DYNFP
INTEGER(KIND=JPIM) :: J, INC, IJ, JL, ISPREAD, IFIT
INTEGER(KIND=JPIM) :: IVOR     ! last pointer of vorticity fields in GT1
INTEGER(KIND=JPIM) :: IDIV     ! last pointer of divergence fields in GT1
INTEGER(KIND=JPIM) :: ISCA1    ! last pointer of scalar fields in GT1
INTEGER(KIND=JPIM) :: IUMOM    ! last pointer of U momenta in GT0
INTEGER(KIND=JPIM) :: IVMOM    ! last pointer of V momenta in GT0
INTEGER(KIND=JPIM) :: ISCA0    ! last pointer of scalar fields in GT0
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "sufpfit.intfb.h"

!     ------------------------------------------------------------------

!*       1.    COMPUTE POINTERS
!              ----------------

IF (LHOOK) CALL DR_HOOK('CPVPOSPR',0,ZHOOK_HANDLE)

CALL SUFPFIT(YDFPFIELDS,CDCONF,IFIT)
IPTRGPX=1
IPTRGFP=1
IVOR=1
IDIV=NFPVECG+1
ISCA1=2*NFPVECG+1
IUMOM=1
IVMOM=NFPIVECG+1
ISCA0=2*NFPIVECG+1
QFPTYPE%IGT1(:,:)=0
QFPTYPE%IGFP(:)=0
IF (CDCONF /= 'Z' .AND. CDCONF /= 'E' .AND. CDCONF /= 'L' &
  & .AND. CDCONF /= 'D') THEN
! Reset pointers IGPX is allowed because they are not input data
  QFPTYPE%IGPX(:)=0
ENDIF

IF (CDCONF == 'M') THEN

! Compute pointers for GAUX only
  DO J=1,NFPOSDYN  
    IJ=NFPTRDYN(J)
    QFPTYPE%IGPX(IJ)= IPTRGPX
    IPTRGPX         = IPTRGPX + QFPTYPE%ILEV(IJ)
  ENDDO

ELSEIF ((CDCONF == 'Z' .OR. CDCONF == 'E' .OR. CDCONF == 'L' &
   & .OR. CDCONF == 'D') .AND. IFIT /= 2) THEN

! Compute pointers for %IGFP only (all fields in gridpoints)
  DO J=1,NFPOSDYN  
    IJ=NFPTRDYN(J)
    QFPTYPE%IGFP(IJ)=IPTRGFP
    IPTRGFP=IPTRGFP+QFPTYPE%ILEV(IJ)
  ENDDO

ELSE

! Compute pointers for GT1/GT0 & GAUX
  DO J=1,NFPOSDYN
    IJ=NFPTRDYN(J)
    IF (QFPTYPE%ISF(IJ) >= 1) THEN
!     Pointers % transforms : 
      INC=QFPTYPE%ILEV(IJ)
      ISPREAD=0
      IF (IFIT /= 2) THEN
!       No "stretching effect" on the target grids
        DO  JL=1, INC
          ISPREAD=ISPREAD+QFPTYPE%ISPD(JL,IJ)
        ENDDO
      ENDIF
      SELECT CASE (QFPTYPE%ILED(IJ))
      CASE (0)
!         Scalar
        QFPTYPE%IGT1(IJ,1)=ISCA1
        ISCA1=ISCA1+INC
        IF (KFPCONF == 1 .OR. IFIT == 1) THEN
          QFPTYPE%IGT1(IJ,0)=ISCA0
          ISCA0=ISCA0+ISPREAD
        ENDIF
      CASE (:-1)
!         V from (U,V)<=>(Vor,Div) : 
!         set Vor then Div for direct transforms
        QFPTYPE%IGT1(-QFPTYPE%ILED(IJ),1)=IVOR
        IVOR=IVOR+INC
        QFPTYPE%IGT1(IJ,1)=IDIV
        IDIV=IDIV+INC
        IF (KFPCONF == 1 .OR. IFIT == 1) THEN
!         set U then V for inverse transforms
          QFPTYPE%IGT1(-QFPTYPE%ILED(IJ),0)=IUMOM
          IUMOM=IUMOM+ISPREAD
          QFPTYPE%IGT1(IJ,0)=IVMOM
          IVMOM=IVMOM+ISPREAD
        ENDIF
      CASE (2,3)
!         (U,V) for individual Vor or Div : set Vor then Div
        QFPTYPE%IGT1(IJ,1)=IVOR
        IVOR=IVOR+INC
        QFPTYPE%IGT1(IJ,2)=IDIV
        IDIV=IDIV+INC
!         set as scalar in inverse transforms because only 1 field selected
        IF (KFPCONF == 1 .OR. IFIT == 1) THEN
          QFPTYPE%IGT1(IJ,0)=ISCA0
          ISCA0=ISCA0+ISPREAD
        ENDIF
      END SELECT
    ELSEIF(QFPTYPE%ISF(IJ) == 0) THEN 
      IF (CDCONF == 'Z' .OR. CDCONF == 'E' .OR. CDCONF == 'L' &
        & .OR. CDCONF == 'D') THEN
        QFPTYPE%IGFP(IJ)=IPTRGFP
        IPTRGFP=IPTRGFP+QFPTYPE%ILEV(IJ)
      ELSE
! ? useful ?
        QFPTYPE%IGPX(IJ)=IPTRGPX
        IPTRGPX=IPTRGPX+QFPTYPE%ILEV(IJ)
      ENDIF
    ENDIF
  ENDDO

ENDIF

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('CPVPOSPR',1,ZHOOK_HANDLE)
END SUBROUTINE CPVPOSPR
