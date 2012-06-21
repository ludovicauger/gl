SUBROUTINE ESPOS

#ifdef DOC

!**** *ESPOS*  - SPECTRAL POST-PROCESSING - FULL POS

!     PURPOSE.
!     --------
!        To filter the post-processed fields in spectral space

!**   INTERFACE.
!     ----------
!       *CALL* *ESPOS*

!        EXPLICIT ARGUMENTS  :
!        --------------------

!        IMPLICIT ARGUMENTS
!        --------------------

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------

!     REFERENCE.
!     ----------
!        ARPEGE/ALADIN documentation

!     AUTHOR.
!     -------
!        g radnoti

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 95-02-13
!        Checked  : 95-06-11  F90-LD
!        Modified : 96-02-16 Andras Horanyi, reordering of spectral arrays
!      R. El Khatib 99-12-06 Protections for 2D model
!      R. El Khatib : 00-08-18 derived type
!      R. El Khatib : 01-05-04 Enable post-processing of filtered spectra
!      R. El Khatib : 01-08-07 Pruning options
!    R. El Khatib : 03-04-17 Fullpos improvments
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------
#endif

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMAFN   , ONLY : TFP_DYNDS
USE YOMDIM   , ONLY : NSMAX    ,NSPEC2   ,NMSMAX
USE YOMLAP   , ONLY : NVALUE
USE YOMFPSP  , ONLY : SPBFP
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN ,MYSFSET
USE YEMLAP   , ONLY : MVALUE

IMPLICIT NONE

INTEGER(KIND=JPIM) :: IN, JDOM, JSE, J, IJ, JL, ISPB, IM, IFPSPB

REAL(KIND=JPRB) :: ZB, ZARG
REAL(KIND=JPRB) :: ZN2, Z1SNX2, ZARGN
REAL(KIND=JPRB) :: ZM2, Z1SMX2, ZARGM
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

!*       0.    LAM-SPECIFIC PREPARATIONS
!              -------------------------

IF (LHOOK) CALL DR_HOOK('ESPOS',0,ZHOOK_HANDLE)
SELECT CASE (NMSMAX)
CASE (0)
  Z1SMX2=0.0_JPRB
CASE DEFAULT
  Z1SMX2=1.0_JPRB/REAL(NMSMAX,JPRB)**2
END SELECT

!*       1.    COMPUTATIONS FOR NON-DERIVATIVES
!              --------------------------------

Z1SNX2=1.0_JPRB/REAL(NSMAX**2,JPRB)
IFPSPB=SIZE(SPBFP,DIM=1)

ISPB=1
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  SELECT CASE (QFPTYPE%ISF(IJ))
  CASE (1:)
    SELECT CASE (QFPTYPE%ISF(IJ))
    CASE (2)
      ZB=-0.5_JPRB*TFP_DYNDS(IJ)%ZFK
    END SELECT
    DO JL=1,QFPTYPE%ILEV(IJ)
      IF (QFPTYPE%ISET(JL,IJ)==MYSFSET) THEN
        DO JDOM=1,QFPTYPE%ISPD(JL,IJ)
          SELECT CASE (QFPTYPE%ISF(IJ))
          CASE (2)
            DO JSE=1,NSPEC2
              IN=NVALUE(JSE)
              ZN2=REAL(IN,JPRB)**2
              ZARGN=ZN2*Z1SNX2
              IM=MVALUE(JSE)
              ZM2=REAL(IM,JPRB)**2
              ZARGM=ZM2*Z1SMX2
              ZARG=ZARGM+ZARGN
              SPBFP(ISPB,JSE)=SPBFP(ISPB,JSE)*EXP(ZB*ZARG) 
            ENDDO
          END SELECT
          ISPB=ISPB+1
        ENDDO
      ENDIF
    ENDDO
  END SELECT
ENDDO
IF (ISPB-1 /= IFPSPB) CALL ABOR1('ESPOS:INTERNAL ERROR IN ISPB')

IF (LHOOK) CALL DR_HOOK('ESPOS',1,ZHOOK_HANDLE)
END SUBROUTINE ESPOS
