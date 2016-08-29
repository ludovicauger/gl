SUBROUTINE FPTRATOD(KC,KFLDS,PFIELD_ARR,PADD,PFIELD_DEP)

!**** *FPTRATOD*  - FULL-POS TRANSPOSITION.
!                   Arrival geometry DM-distribution towards
!                   departure geometry DM-distribution.

!     PURPOSE.
!     --------

!**   INTERFACE.
!     ----------
!       *CALL* *FPTRATOD*

!        EXPLICIT ARGUMENTS
!        --------------------
!         INPUT:
!          KC:         1: one call of DIWRGRFP+DISGRIDFP per field
!                      2: one call of DIWRGRFP+DISGRIDFP for all fields
!          KFLDS:      number of fields to be transposed.
!          PFIELD_ARR: array with departure geometry DM-distribution.
!          PADD      : padding value for Boyd window

!         OUTPUT:
!          PFIELD_DEP: array with arrival geometry DM-distribution.

!        IMPLICIT ARGUMENTS
!        --------------------
!        See lower #include.

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        Documentation about FULL-POS.

!     AUTHOR.
!     -------
!        K. Yessad (CNRM/GMAP)
!        ORIGINAL : 21-Mar-2007
!        P.Marguinaud : Fix array dimensions in call

!     MODIFICATIONS.
!     --------------
!      R. El Khatib 27-Sep-2013 Boyd periodization in Fullpos-2 (differentiation
!      between interpolation grid and output grid)
!      T. Wilhelmsson and K. Yessad (Oct 2013) Geometry and setup refactoring.
!     End modifications
!     ------------------------------------------------------------------

USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMFPG   , ONLY : NFPRGPG, NFPRGPL, NFPRGPLX, NFPRGPL_DEP, NFPRGPLX_DEP, NFPRGPG_DEP
USE YOMFPD   , ONLY : NFPLUX  ,NFPGUX  ,NFPBWX   ,NFPBWY, NLON, NLAT
USE YOMFPC   , ONLY : NFPBOYD
USE YOMMP0   , ONLY : MYPROC, NPROC
USE YOMTAG   , ONLY : MTAGDISTGP, MTAGDISTGP_DEP
USE YOMFPGIND, ONLY : NFPRGPIND, NFPRGPNUM, NFPRGPIND_DEP, NFPRGPNUM_DEP

!     ------------------------------------------------------------------

IMPLICIT NONE

INTEGER(KIND=JPIM),INTENT(IN) :: KC
INTEGER(KIND=JPIM),INTENT(IN) :: KFLDS
REAL(KIND=JPRB),INTENT(IN)    :: PFIELD_ARR(NFPRGPL,KFLDS)
REAL(KIND=JPRB),INTENT(IN)    :: PADD
REAL(KIND=JPRB),INTENT(OUT)   :: PFIELD_DEP(NFPRGPL_DEP,KFLDS)

!     ------------------------------------------------------------------

REAL(KIND=JPRB), TARGET  :: ZFIELDG(NFPRGPG,1)
REAL(KIND=JPRB), POINTER :: ZFIELDG_DEP(:,:) 
INTEGER(KIND=JPIM) :: IAFPIO(KFLDS)
LOGICAL :: LLMASK(KFLDS)

INTEGER(KIND=JPIM) :: ISTRIN, JFIELD
INTEGER(KIND=JPIM) :: JLON, ILONF, ILATF,IND, IND1, IBWXO, IBWYO, JGL
INTEGER(KIND=JPIM) :: INFG, INFL, INFD(NPROC), IFLDOFF(NPROC)
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "disgridfp.intfb.h"
#include "diwrgrfp.intfb.h"
#include "abor1.intfb.h"

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPTRATOD',0,ZHOOK_HANDLE)

!     ------------------------------------------------------------------

!*       1. READ OR COMPUTE OUTPUT CLIMATOLOGY
!           ----------------------------------



IF (KC /= 1) THEN

  CALL ABOR1('FPTRATOD : KC/=1 NOT CODED')

ELSEIF (KFLDS > 0) THEN

  ! One call of DIWRGRFP+DISGRIDFP per field.
  INFG=1
  IFLDOFF(1:NPROC)=0
  ISTRIN=NPROC
  IAFPIO(:) = -999
  LLMASK(:) = .FALSE.
  DO JFIELD=1,KFLDS
    IAFPIO(JFIELD) = MOD(JFIELD-1,ISTRIN)+1
    LLMASK(JFIELD) = MYPROC /= IAFPIO(JFIELD)
  ENDDO

  DO JFIELD=1,KFLDS
    ! INFL is 1 when the current proc collects the DM-global array ZFIELDG,
    !  0 otherwise
    ! (if 0, DISGRIDFP only receives data, DIWRGRFP only sends data).
    IF (.NOT.LLMASK(JFIELD)) THEN
      INFL=1
    ELSE
      INFL=0
    ENDIF
    ! INFD is 1 for the proc which collects the DM-global array ZFIELDG,
    !  0 otherwise.
    INFD(1:NPROC)=0
    INFD(IAFPIO(JFIELD))=1
    CALL DIWRGRFP(MTAGDISTGP,INFG,NFPRGPG,NFPRGPL,NFPRGPLX,INFL, &
     & NFPRGPIND,NFPRGPNUM,INFD,IFLDOFF,PFIELD_ARR(:,JFIELD),ZFIELDG)
    IF (NFPBOYD /= 1) THEN
      ZFIELDG_DEP => ZFIELDG
    ELSE
      ALLOCATE(ZFIELDG_DEP(NFPRGPG_DEP,1))
!     Copy + padding of Boyd window
      ZFIELDG_DEP(:,:)=PADD
      IBWXO=2*NFPBWX+(NLON(1)-NFPLUX)
      IBWYO=2*NFPBWY+(NLAT(1)-NFPGUX)
      DO JLON=1+IBWXO,NLON(1)+IBWXO
        ILONF=MODULO(JLON-1-NFPBWX-(NLON(1)-NFPLUX),NLON(1))+1
        DO JGL=1+IBWYO,NLAT(1)+IBWYO
          ILATF=MODULO(JGL-1-NFPBWY-(NLAT(1)-NFPGUX),NLAT(1))+1
          IND1=(NFPLUX+2*NFPBWX+2*(NLON(1)-NFPLUX))*(JGL-1)+JLON
          IND=NLON(1)*(ILATF-1)+ILONF
          ZFIELDG_DEP(IND1,1)=ZFIELDG(IND,1)
        ENDDO
      ENDDO
    ENDIF
    CALL DISGRIDFP(MTAGDISTGP_DEP,INFG,NFPRGPG_DEP,NFPRGPL_DEP,NFPRGPLX_DEP,INFL, &
     & NFPRGPIND_DEP,NFPRGPNUM_DEP,INFD,IFLDOFF,ZFIELDG_DEP,PFIELD_DEP(:,JFIELD))
    IF (NFPBOYD == 1) THEN
      DEALLOCATE(ZFIELDG_DEP)
    ENDIF
  ENDDO

ENDIF

! ---------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('FPTRATOD',1,ZHOOK_HANDLE)
END SUBROUTINE FPTRATOD
