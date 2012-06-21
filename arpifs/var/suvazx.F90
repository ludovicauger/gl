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
!       * and YVAZX as initial control variable for the minimizer.

!        We can reconstruct the model fields from a YVAZX file, or the
!        other way around, or read both.

!        There is no longer a simple correspondence between YVAZX (which may 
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
!        M.Janiskova: 03-05    - call for sugridu when LENCLD2
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!        Y.Tremolet    18-Mar-2004 Model error
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDIM   , ONLY : NFD2D    
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
 & SPT      ,SPGFL   ,&
 & SPSPD    ,SPSVD    ,SPSP     ,SPOR    ,&
 & SPA1     ,SPUB     ,SPVB  
USE YOMCT0   , ONLY : NCONF    ,LGUESS   ,LSIMOB   ,LELAM
USE YOMVAR   , ONLY : NUPTRA   ,LTOVSCV  ,LMODERR  ,LTSCV
USE YOMPHY   , ONLY : LREASUR
USE YOMCVA   , ONLY : NVAPARAM, YVAZX
USE YOMLUN   , ONLY : NULOUT
USE YOMMP    , ONLY : NPSP
USE YOMVRTL  , ONLY : L801TL
USE YOMJG    , ONLY : LJGNRSGP
USE YOMIOMI  , ONLY : LREADVAZX, LREADSP
USE YOMTVRAD , ONLY : TOVSCVX
USE YOMAUX   , ONLY : SPVDAUX
USE MODEL_ERROR, ONLY: SPMODERR, GPMODERR
USE SPECTRAL_FIELDS
USE GRIDPOINT_FIELDS
USE CONTROL_VECTORS
USE YOPHNC   , ONLY : LENCLD2
USE YOM_YGFL , ONLY : YGFL

USE TRAJECTORY, ONLY: ALLOCATE_TRAJECTORY,DEALLOCATE_TRAJECTORY
USE TRAJ_DATA, ONLY: TRAJ_GMV
USE YOMTS    , ONLY : TSCVX


IMPLICIT NONE

#include "abor1.intfb.h"
#include "addbgs.intfb.h"
#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "getmini.intfb.h"
#include "sugridf.intfb.h"
#include "sugridu.intfb.h"
#include "suspec.intfb.h"

LOGICAL :: LLINOR,LLSPOR,LLJGNRSGP
REAL(KIND=JPRB) :: ZHOOK_HANDLE
!      ----------------------------------------------------------------

!*       1.    Preinitializations.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUVAZX',0,ZHOOK_HANDLE)

! Spectral arrays are preset to zero.
IF(NPSP == 1) THEN       ! I have surface pressure on my processor
  SPA2(:,1:NFD2D)=0.0_JPRB
ELSE
  SPA2(:,:)=-99999._JPRB
ENDIF
SPA3(:,:,:)=0.0_JPRB
IF (LMODERR) THEN
  SPMODERR=0.0_JPRB
  GPMODERR=0.0_JPRB
ENDIF
IF (LELAM) SPA1(:,:)=0.0_JPRB
IF (LTOVSCV) TOVSCVX(:,:)=0.0_JPRB
IF (LTSCV) TSCVX(:)=0.0_JPRB

! The control variable is preset to zero.
YVAZX=0.0_JPRB

! Decide on orography setup.
LLINOR=.FALSE.
IF (L801TL) LLINOR=.TRUE.
IF (LELAM) LLINOR =.TRUE.

! The non-analysed fields are read as in suinif, from ICMGGVAxxIMIN/IMIUA files.
! They usually contain the background, but they could be an analysis.
WRITE(NULOUT,*) 'MODEL FIELDS ARE INITIALIZED BY SUVAZX'
IF(LREASUR) CALL SUGRIDF(.TRUE.,1,SPOR,LLINOR,LLSPOR)  ! read surface fields
IF( YGFL%NUMGPFLDS>0 .OR. LENCLD2 ) THEN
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
   & SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)  
  WRITE(NULOUT,*) 'SUVAZX: call CHAVAR to fill YVAZX using spa3'
  CALL CHAVAR (YVAZX)

!      ----------------------------------------------------------------

!*       3.    Setup of cold minimization jobs.

ELSE
  IF (LSIMOB) CALL ABOR1('SUVAZX: LSIMOB no longer supported in conf 131.')

  IF(NUPTRA == 0) THEN
    IF(LGUESS) THEN
      WRITE(NULOUT,*) 'SUVAZX: copy first-guess from spa7 to spa3'
      CALL ADDBGS
    ELSE
      WRITE(NULOUT,*) 'SUVAZX: read ICMSH file into SPA3'
      CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPGFL,&
       & SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,&
       & LLSPOR)  
    ENDIF

!      ----------------------------------------------------------------

!*       4.    Setup of warm minimization jobs.

  ELSE

    IF (.NOT.ALLOCATED(TRAJ_GMV) ) THEN
      CALL ALLOCATE_TRAJECTORY
    ENDIF

    IF (LREADVAZX) THEN
      WRITE(NULOUT,*) 'SUVAZX: set up YVAZX from binary files'
      CALL GETMINI(YVAZX)
      IF (.NOT.LREADSP) THEN
        WRITE(NULOUT,*)'SUVAZX: set up spa3 from YVAZX using CHAVARIN'
        CALL CHAVARIN(YVAZX)
      ENDIF
    ENDIF

    IF (LREADSP) THEN
      WRITE(NULOUT,*) 'SUVAZX: set up spa3 from ICMSH file'
      CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPGFL,&
       & SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)  
      IF (.NOT.LREADVAZX) THEN
        WRITE(NULOUT,*) 'SUVAZX: set up YVAZX from spa3 using CHAVAR'
        LLJGNRSGP=LJGNRSGP
        LJGNRSGP=.TRUE.      ! safer on q and o3 fields.
        CALL CHAVAR (YVAZX)  ! this call corrupts spa3.
        LJGNRSGP=LLJGNRSGP
        WRITE(NULOUT,*) 'SUVAZX: restore spa3 from ICMSH file'
        CALL SUSPEC(.TRUE.,1,SPVOR,SPDIV,SPT,SPGFL,&
         & SPSPD,SPSVD,SPVDAUX,SPSP,SPOR,SPUB,SPVB,LLINOR,LLSPOR)  
      ENDIF
    ENDIF

    IF (ALLOCATED(TRAJ_GMV) ) THEN
      CALL DEALLOCATE_TRAJECTORY
    ENDIF

  ENDIF

! Parameter increments initially set to zero

  IF (NVAPARAM>0) THEN
    YVAZX%PARAMS(:) = 0.0_JPRB
    WRITE(NULOUT,*) 'SUVAZX: Parameter section of cv set to zero'
  ENDIF

ENDIF

IF (LHOOK) CALL DR_HOOK('SUVAZX',1,ZHOOK_HANDLE)
END SUBROUTINE SUVAZX
