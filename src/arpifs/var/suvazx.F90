SUBROUTINE SUVAZX(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YD_CVA_STRUCT,YDVARBC,YD_JB_STRUCT,YDTCV,YDTCV_BGC)

!**** *SUVAZX*  - Initialize the control variable

!     Purpose.
!     --------
!           Initialize the control variable (first step of the descent).

!**   Interface.
!     ----------
!        *CALL* *SUVAZX (YD_CVA_struct)

!**   Arguments
!     ---------
!         YD_CVA_struct  -- pointer to a struct of type CVA_STRUCT_TYPE

!     Method.
!     -------
!        We need to set up :
!       * all the model fields to define the trajectory, 
!       * and YD_CVA_struct%YVAZX as initial control variable for the minimizer.

!        We can reconstruct the model fields from a YD_CVA_struct%YVAZX file, or the
!        other way around, or read both.

!        There is no longer a simple correspondence between YD_CVA_struct%YVAZX (which may 
!        contain more than model fields) and the model fields (which may
!        require surface fields, clouds, etc, that are not in the control
!        variable).

!     Author.
!     -------
!      Mats Hamrud and Philippe Courtier  *ECMWF*  87-10-15

!     Modifications.
!     --------------
!      M. Fisher  : 01-02-07 - Combine GETMINC and GETMINI
!      Y.Tremolet   02-08-06 - Use control_vectors.
!      P.Smolikova: 02-09-30 - Interface to SUSPEC for d4 in NH
!      M.Janiskova: 03-05    - call for sugridu when LENCLD2
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      M.Hamrud      10-Jan-2004 CY28R1 Cleaning
!      Y.Tremolet    18-Mar-2004 Model error
!      G. Radnoti    08-Dec-2006 Model error, 4d-state-vector==> YD_CVA_struct%YVAZX%MODERR=0
!      M. Fisher     15-Feb-2-013 put global arrays in a structure
!      LF. Meunier   01-Sep-2014 Switch for an incremental VarBC solution (lincr)
!      A. Geer       27 Jul 2015 More OOPS cleaning: VARBC by argument
!      O. Marsden    August 2016 Removed use of SPA3, replaced with YDFIELDS%YRSPEC  

!     ------------------------------------------------------------------

<<<<<<< HEAD

=======
USE TYPE_MODEL   , ONLY : MODEL
>>>>>>> mf-CY46T1_bf.02
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE VARBC_CLASS,ONLY: CLASS_VARBC
USE TOVSCV_MOD,ONLY : TOVSCV
USE TOVSCV_BGC_MOD,ONLY : TOVSCV_BGC
USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
<<<<<<< HEAD
USE YOMDIMF     , ONLY : YRDIMF
USE YOMSP       , ONLY : SPA3
USE YOMCT0      , ONLY : NCONF, LSIMOB, LELAM, LECMWF, NCNTVAR
USE YOMVAR      , ONLY : NUPTRA, LTOVSCV, LMODERR, LTSCV, LCHRESINCR
=======
USE YOMCT0      , ONLY : NCONF, LSIMOB, LELAM, LECMWF
USE YOMVAR      , ONLY : NUPTRA, LTOVSCV, LMODERR
>>>>>>> mf-CY46T1_bf.02
USE YOMCVA      , ONLY : CVA_DATA, CVA_STRUCT_TYPE
USE YOMJG       , ONLY : TYPE_JB_STRUCT
USE YOMLCZ      , ONLY : LFORCE
USE YOMLUN      , ONLY : NULOUT
USE YOMIOMI     , ONLY : LREADSP
USE YOMSPJB     , ONLY : BACKGROUND
USE YOMTRAJ     , ONLY : TRAJEC
<<<<<<< HEAD
USE CONTROL_VECTORS
=======
USE YOMACV      , ONLY : LJB_ACV
USE TRAJECTORY_MOD, ONLY: LTRAJHR

USE CONTROL_VECTORS_MOD
>>>>>>> mf-CY46T1_bf.02
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(GEOMETRY)       , INTENT(INOUT) :: YDGEOMETRY  !!  INOUT needed for call to SUINIF
TYPE(FIELDS)         , INTENT(INOUT) :: YDFIELDS
TYPE(MTRAJ)          , INTENT(INOUT) :: YDMTRAJ
TYPE(MODEL)           ,INTENT(INOUT) :: YDMODEL
TYPE(CVA_STRUCT_TYPE), INTENT(INOUT), POINTER :: YD_CVA_STRUCT
TYPE(CLASS_VARBC)    , INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT) , INTENT(INOUT) :: YD_JB_STRUCT
TYPE(TOVSCV),OPTIONAL    , INTENT(INOUT) :: YDTCV
TYPE(TOVSCV_BGC),OPTIONAL, INTENT(IN)    :: YDTCV_BGC

REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"
#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "getmini.intfb.h"
#include "suinif.intfb.h"

!      ----------------------------------------------------------------

!*       1.    Preinitializations.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUVAZX',0,ZHOOK_HANDLE)
ASSOCIATE(YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDDIMF=>YDMODEL%YRML_GCONF%YRDIMF)

ASSOCIATE(NFD2D=>YDDIMF%NFD2D,NPSP=>YDMP%NPSP)
! Spectral arrays are preset to zero.
IF(NPSP == 1) THEN       ! I have surface pressure on my processor
  IF(LJB_ACV) THEN
    YDFIELDS%YRSPEC%SP2D(:,1)=0.0_JPRB
    YDFIELDS%YRSPEC%SP2D(:,3:)=0.0_JPRB
  ELSE 
    YDFIELDS%YRSPEC%SP2D(:,1:NFD2D)=0.0_JPRB   !! was SPA3
  ENDIF
ELSE
  YDFIELDS%YRSPEC%SP2D(:,:)=-99999._JPRB
ENDIF
YDFIELDS%YRSPEC%SP3D(:,:,:)=0.0_JPRB
IF (LELAM) YDFIELDS%YRSPEC%SP1D(:,:)=0.0_JPRB
IF (LTOVSCV) YDTCV%TOVSCVX(:,:)=0.0_JPRB

!*             Allocate global control vectors
!              -------------------------------

  CALL ALLOCATE_CTLVEC(YD_CVA_STRUCT%YVAZX)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YVAZX      ',YD_CVA_STRUCT%YVAZX%NSIZEL

  CALL ALLOCATE_CTLVEC(YD_CVA_STRUCT%YVAZG)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YVAZG      ',YD_CVA_STRUCT%YVAZG%NSIZEL

  CALL ALLOCATE_CTLVEC(YD_CVA_STRUCT%YVAZ0)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YVAZ0      ',YD_CVA_STRUCT%YVAZ0%NSIZEL

! The control variable is preset to zero. (constant VARBC keeps YD_CVA_struct%YVAZX%PARAMS)
YD_CVA_STRUCT%YVAZX=0.0_JPRB

!      ----------------------------------------------------------------
IF (.NOT.LECMWF .OR. (NCONF /= 131) .OR. .NOT. LTRAJHR ) THEN
! The non-analysed fields are read as in suinif, from ICMGGVAxxIMIN/IMIUA files.
! They usually contain the background, but they could be an analysis.
  WRITE(NULOUT,*) 'MODEL FIELDS ARE INITIALIZED BY SUVAZX'
  CALL SUINIF(YDGEOMETRY,YDGFL,YDSURF,YDFIELDS%YRSPEC,YDFIELDS%YRCFU,YDFIELDS%YRXFU,YDMODEL,1)
ENDIF

!*       2.    Setup of non-minimization jobs.

IF (NCONF /= 131) THEN

  WRITE(NULOUT,*) 'SUVAZX: call CHAVAR to fill YD_CVA_struct%YVAZX using spa3 / ydfields%yrspec'
  CALL CHAVAR(YDGEOMETRY,YDFIELDS,YDGMV5,YDMODEL,YD_CVA_STRUCT%YVAZX,BACKGROUND,TRAJEC(0),YDVARBC,YD_JB_STRUCT,YDTCV,YDTCV_BGC)

!      ----------------------------------------------------------------

ELSE
  IF (LSIMOB) CALL ABOR1('SUVAZX: LSIMOB no longer supported in conf 131.')

!*       4.    Setup of warm minimization jobs.

  IF (NUPTRA>0) THEN
    WRITE(NULOUT,*) 'SUVAZX: set up YD_CVA_struct%YVAZX from binary files'
    CALL GETMINI(YDGEOMETRY,YDMODEL%YRML_GCONF%YRRIP,YD_CVA_STRUCT%YVAZX,YD_JB_STRUCT)
    IF (.NOT.LREADSP) THEN
<<<<<<< HEAD
      WRITE(NULOUT,*)'SUVAZX: set up spa3 from YD_CVA_struct%YVAZX using CHAVARIN'
      IF (LFORCE.AND.LCHRESINCR) NCNTVAR=1
      CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDGFL,YDGMV,YD_CVA_STRUCT%YVAZX,BACKGROUND,TRAJEC(0),YDVARBC,YD_JB_STRUCT)
=======
      WRITE(NULOUT,*)'SUVAZX: set up spa3 / ydfields%yrspec from YD_CVA_struct%YVAZX using CHAVARIN'
      CALL CHAVARIN(YDGEOMETRY,YDMTRAJ,YDFIELDS,YDMODEL,YD_CVA_STRUCT%YVAZX,BACKGROUND, &
       & TRAJEC(0),YDVARBC,YD_JB_STRUCT,YDTCV,YDTCV_BGC)
>>>>>>> mf-CY46T1_bf.02
    ENDIF
  ENDIF

  IF (CVA_DATA%NVAPARAM>0) THEN
    CALL GSTATS(1936,0)
    YD_CVA_STRUCT%YVAZX%PARAMS(:) = 0.0_JPRB
    ! If lincr=.T., parameter increments are initialized using the output of the 
    ! previous trajectory:
    ! (In theory, it should be enough to use the value provided by getmini but
    !  there are differences compared to (aparam5 - aparam0) because
    !  parameters in the VarBC file are stored with 4 sig. digits)
    IF (NUPTRA>0) THEN
      CALL YDVARBC%PARAM_INIT(YD_CVA_STRUCT%YVAZX%PARAMS)
    ENDIF
    CALL GSTATS(1936,1)
  ENDIF

  YD_CVA_STRUCT%YVAZ0=YD_CVA_STRUCT%YVAZX
  IF (YD_JB_STRUCT%CONFIG%LCTLFG) YD_CVA_STRUCT%YVAZX=0.0_JPRB 
  IF (LMODERR) YD_CVA_STRUCT%YVAZX%MODERR(:)=0.0_JPRB 
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVAZX',1,ZHOOK_HANDLE)
END SUBROUTINE SUVAZX
