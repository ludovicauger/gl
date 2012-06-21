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
!     ------------------------------------------------------------------

#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEV    ,NFD2D    ,NSPEC2   ,LGPUA
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
            &SPT      ,SPQ      ,SPO3     ,SPW      ,SPS      ,&
            &SPSPD    ,SPSVD    ,SPSV     ,SPSP     ,SPOR
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LSIMOB   ,LELAM
USE YOMVAR   , ONLY : NUPTRA   ,LAVCGL   ,LTOVSCV  ,LMULTINC
USE YOMPHY   , ONLY : LREASUR
USE YOMCVA   , ONLY : VAZX
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPSP
USE YOMVRTL  , ONLY : L801TL
USE YOMCAIN  , ONLY : CAININ   ,CAIN
USE YOMJG    , ONLY : LJGNRSGP
USE YOMIOMI  , ONLY : LWARM, LREADVAZX, LREADSP
USE YOMWAVELET,ONLY : LJBWAVELET, N_WAVELET_SCALES
USE YOMTVRAD , ONLY : TOVSCVX
USE YEMSP    , ONLY : SPA1
USE YOM_DISTRIBUTED_VECTORS

IMPLICIT NONE

INTERFACE
#include "suspec.h"
#include "sugridf.h"
END INTERFACE

LOGICAL LLINOR,LLSPOR,LLJGNRSGP
!      ----------------------------------------------------------------

!*       1.    Preinitializations.
!              -------------------

! Spectral arrays are preset to zero.
IF(NPSP == 1) THEN       ! I have surface pressure on my processor
  SPA2(:,1:NFD2D)=_ZERO_
ELSE
  SPA2(:,:)=-99999._JPRB
ENDIF
SPA3(:,:,:)=_ZERO_
IF (LELAM) SPA1(:,:)=_ZERO_
IF (LTOVSCV) TOVSCVX(:,:)=_ZERO_

! The control variable is preset to zero.
VAZX%LOCAL(:)=_ZERO_

! Decide on orography setup.
LLINOR=.FALSE.
IF (L801TL) LLINOR=.TRUE.
IF (LELAM) LLINOR =.TRUE.

! The non-analysed fields are read as in suinif, from ICMGGVAxxIMIN/IMIUA files.
! They usually contain the background, but they could be an analysis.
WRITE(NULOUT,*) 'MODEL FIELDS ARE INITIALIZED BY SUVAZX'
IF(LREASUR) CALL SUGRIDF(.TRUE.,1,SPOR,LLINOR,LLSPOR)  ! read surface fields
IF(LGPUA) THEN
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
  CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,&
   &SPSPD,SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)
  WRITE(NULOUT,*) 'SUVAZX: call CHAVAR to fill vazx using spa3'
  CALL CHAVAR (VAZX)

  ! Protect against obsolete configurations (to be repaired later)
  IF ((NCONF==101).OR.(NCONF==151)) &
    &CALL ABOR1('Error SUVAZX: configs 101 and 151 no longer supported.')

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
      CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,&
       &SPSPD,SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,&
       &LLSPOR)
    ENDIF

!      ----------------------------------------------------------------

!*       4.    Setup of warm minimization jobs.

  ELSE
    ! TOVSCVX will be set up later, in sim4d after mkglobstab.

    IF (LREADVAZX) THEN
      WRITE(NULOUT,*) 'SUVAZX: set up vazx from binary files'
      IF (LMULTINC) THEN
        CALL GETMINC
      ELSE
        CALL GETMINI
      ENDIF
      IF (.NOT.LREADSP) THEN
        WRITE(NULOUT,*) 'SUVAZX: set up spa3 from vazx using CHAVARIN'
        CALL CHAVARIN(VAZX)
      ENDIF
    ENDIF

    IF (LREADSP) THEN
      WRITE(NULOUT,*) 'SUVAZX: set up spa3 from ICMSH file'
      CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,&
       &SPSPD,SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)
      IF (.NOT.LREADVAZX) THEN
        WRITE(NULOUT,*) 'SUVAZX: set up vazx from spa3 using CHAVAR'
        LLJGNRSGP=LJGNRSGP
        LJGNRSGP=.TRUE.      ! safer on q and o3 fields.
        CALL CHAVAR (VAZX)  ! this call corrupts spa3.
        LJGNRSGP=LLJGNRSGP
        WRITE(NULOUT,*) 'SUVAZX: restore spa3 from ICMSH file'
        CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPQ,SPO3,SPW,SPS,&
           &SPSPD,SPSVD,SPSV,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)
      ENDIF
    ENDIF
  ENDIF

ENDIF

RETURN
END SUBROUTINE SUVAZX
