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
!     ------------------------------------------------------------------
#endif


#include "tsmbkind.h"

USE YOMAFN   , ONLY : TFP_DYNDS
USE YOMDIM   , ONLY : NSMAX    ,NUMP     ,NSPEC2   ,NMSMAX
USE YOMLAP   , ONLY : NVALUE
USE YOMFPSP  , ONLY : SPBFP
USE YOMVPOS  , ONLY : QFPTYPE  ,NFPOSDYN ,NFPTRDYN ,MYSFSET
USE YEMLAP   , ONLY : MVALUE


IMPLICIT NONE


!     LOCAL INTEGER SCALARS
INTEGER_M :: IN, JDOM, JSE, J, IJ, JL, ISPB, IM, IFPSPB

!     LOCAL REAL SCALARS
REAL_B :: ZB, ZARG
REAL_B :: ZN2, Z1SNX2, ZARGN
REAL_B :: ZM2, Z1SMX2, ZARGM

!     ------------------------------------------------------------------

!*       0.    LAM-SPECIFIC PREPARATIONS
!              -------------------------

SELECT CASE (NMSMAX)
  CASE (0)
    Z1SMX2=_ZERO_
  CASE DEFAULT
    Z1SMX2=_ONE_/REAL(NMSMAX,JPRB)**2
END SELECT

!*       1.    COMPUTATIONS FOR NON-DERIVATIVES
!              --------------------------------

Z1SNX2=_ONE_/REAL(NSMAX**2,JPRB)
IFPSPB=SIZE(SPBFP,DIM=1)

ISPB=1
DO J=1,NFPOSDYN
  IJ=NFPTRDYN(J)
  SELECT CASE (QFPTYPE%ISF(IJ))
    CASE (1:)
      SELECT CASE (QFPTYPE%ISF(IJ))
        CASE (2)
          ZB=-_HALF_*TFP_DYNDS(IJ)%ZFK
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

RETURN
END SUBROUTINE ESPOS
