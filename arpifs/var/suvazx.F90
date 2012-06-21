SUBROUTINE SUVAZX

!**** *SUVAZX*  - Initialize the control variable

!     Purpose.
!     --------
!           Initialize the control variable (first step of the descent).

!**   Interface.
!     ----------
!        *CALL* *SUVAZX

!     Method.
!     -------
!        We need to set up :
!       * all the model fields to define the trajectory, 
!       * and VAZX as initial control variable for the minimizer.

!        We can reconstruct the model fields from a VAZX file, or the
!        other way around, or read both.

!        There is no longer a simple correspondence between VAZX (which may 
!        contain more than model fields) and the model fields (which may
!        require surface fields, clouds, etc, that are not in the control
!        variable).

!     Author.
!     -------
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!        Original   : 87-10-15
!        L. Isaksen : 95-06-06 - Reordering of spectral arrays
!        M. Hamrud  : 95-10-01 - Interface block for SUSPEC
!        L. Isaksen : 96-02-02 - Message passing option added
!        F. Rabier  : 96-09-25 - Read orography for L801TL
!        R. El Khatib : 98-04-02 - Cleanup ALADIN
!        E. Holm    : 97-11-28 - Ozone included
!        M.Hamrud   : 98-03-01 - Attempt at making understandable
!        E.Andersson: 98-07-06 - TOVS control variable
!        M. Torki   : 99-04-16 - Option to use Multi-incremental
!        A. Horanyi : 99-07-02 - Setting the mean wind to zero for ALADIN
!        F. Bouttier: 00-05-15 - Rewrite, cloud fields and use model fields
!        M. Fisher  : 01-02-07 - Combine GETMINC and GETMINI
!        Y.Tremolet   02-08-06 - Use control_vectors.
!        P.Smolikova: 02-09-30 - Interface to SUSPEC for d4 in NH
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFD2D    ,NSPEC2
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
            &SPT      ,SPGFL   ,&
            &SPSPD    ,SPSVD    ,SPSP     ,SPOR    ,&
            &SPA1     ,SPUB     ,SPVB
USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LSIMOB   ,LELAM
USE YOMVAR   , ONLY : NUPTRA   ,LAVCGL   ,LTOVSCV  ,LMODERR
USE YOMPHY   , ONLY : LREASUR
USE YOMCVA   , ONLY : NVAPARAM, VAZX
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPSP
USE YOMVRTL  , ONLY : L801TL
USE YOMJG    , ONLY : LJGNRSGP
USE YOMIOMI  , ONLY : LREADVAZX, LREADSP
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES
USE YOMTVRAD , ONLY : TOVSCVX
USE YOMAUX   , ONLY : SPVDAUX
USE ESTIM_PARAM, ONLY: ESTPARAM, EPARAMMN
USE MODEL_ERROR, ONLY: LQEQB, SPMODERR
USE CONTROL_VECTORS
USE YOM_YGFL , ONLY : YGFL

IMPLICIT NONE

INTERFACE
#include "suspec.h"
#include "sugridf.h"
#include "getmini.h"
END INTERFACE

LOGICAL LLINOR,LLSPOR,LLJGNRSGP
INTEGER_M :: ii
!      ----------------------------------------------------------------

!*       1.    Preinitializations.
!              -------------------

IF (LMODERR .AND. NUPTRA>0 .AND. .NOT.LREADVAZX) &
  & CALL ABOR1('LMODERR requires LREADVAZX for NUPTRA>0')

! Spectral arrays are preset to zero.
IF(NPSP == 1) THEN       ! I have surface pressure on my processor
  SPA2(:,1:NFD2D)=_ZERO_
ELSE
  SPA2(:,:)=-99999._JPRB
ENDIF
SPA3(:,:,:)=_ZERO_
IF (LMODERR) SPMODERR=_ZERO_
IF (LELAM) SPA1(:,:)=_ZERO_
IF (LTOVSCV) TOVSCVX(:,:)=_ZERO_
DO ii=1,NVAPARAM
  ESTPARAM(ii)=_ZERO_
ENDDO

! The control variable is preset to zero.
VAZX=_ZERO_

! Decide on orography setup.
LLINOR=.FALSE.
IF (L801TL) LLINOR=.TRUE.
IF (LELAM) LLINOR =.TRUE.

! The non-analysed fields are read as in suinif, from ICMGGVAxxIMIN/IMIUA files.
! They usually contain the background, but they could be an analysis.
WRITE(NULOUT,*) 'MODEL FIELDS ARE INITIALIZED BY SUVAZX'
IF(LREASUR) CALL SUGRIDF(.TRUE.,1,SPOR,LLINOR,LLSPOR)  ! read surface fields
IF( YGFL%NUMGPFLDS>0 ) THEN
  IF(NCONF == 601 ) THEN
    CALL SUGRIDU(0)
  ELSE
    CALL SUGRIDU(1)
  ENDIF
ENDIF

!      ----------------------------------------------------------------

!*       2.    Setup of non-minimization jobs.

IF (NCONF /= 131) THEN
  WRITE(NULOUT,*) 'SUVAZX: read ICMSH file into SPA3'
  CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPGFL,&
   &SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)
  WRITE(NULOUT,*) 'SUVAZX: call CHAVAR to fill vazx using spa3'
  CALL CHAVAR (VAZX)

!      ----------------------------------------------------------------

!*       3.    Setup of cold minimization jobs.

ELSE
  IF (LSIMOB) CALL ABOR1('SUVAZX: LSIMOB no longer supported in conf 131.')

  IF(NUPTRA == 0) THEN
    IF(LGUESS) THEN
      WRITE(NULOUT,*) 'SUVAZX: copy first-guess from spa7 to spa3'
      CALL SP7TO3
    ELSE
      WRITE(NULOUT,*) 'SUVAZX: read ICMSH file into SPA3'
      CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPGFL,&
       &SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,&
       &LLSPOR)
    ENDIF

!      ----------------------------------------------------------------

!*       4.    Setup of warm minimization jobs.

  ELSE

    IF (LREADVAZX) THEN
      WRITE(NULOUT,*) 'SUVAZX: set up vazx from binary files'
      CALL GETMINI(VAZX)
      IF (.NOT.LREADSP) THEN
        WRITE(NULOUT,*) 'SUVAZX: set up spa3 from vazx using CHAVARIN'
        CALL CHAVARIN(VAZX)
      ELSE
        IF (LMODERR) THEN
          IF (.NOT.LQEQB) SPMODERR=VAZX%moderr
          CALL cvarmerrin(SPMODERR)
        ENDIF
        DO ii=1,NVAPARAM
          ESTPARAM(ii)=VAZX%PARAMS(ii)*EPARAMMN(ii)
        ENDDO
      ENDIF
    ENDIF

    IF (LREADSP) THEN
      WRITE(NULOUT,*) 'SUVAZX: set up spa3 from ICMSH file'
      CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPGFL,&
       &SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)
      IF (.NOT.LREADVAZX) THEN
        WRITE(NULOUT,*) 'SUVAZX: set up vazx from spa3 using CHAVAR'
        LLJGNRSGP=LJGNRSGP
        LJGNRSGP=.TRUE.      ! safer on q and o3 fields.
        CALL CHAVAR (VAZX)  ! this call corrupts spa3.
        LJGNRSGP=LLJGNRSGP
        WRITE(NULOUT,*) 'SUVAZX: restore spa3 from ICMSH file'
        CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPGFL,&
           &SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)
      ENDIF
    ENDIF
  ENDIF

ENDIF

RETURN
END SUBROUTINE SUVAZX
