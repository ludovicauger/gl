SUBROUTINE SUVAZX (YDFIELDS,YDMTRAJ,STRUCT)

!**** *SUVAZX*  - Initialize the control variable

!     Purpose.
!     --------
!           Initialize the control variable (first step of the descent).

!**   Interface.
!     ----------
!        *CALL* *SUVAZX (struct)

!**   Arguments
!     ---------
!         struct  -- pointer to a struct of type CVA_STRUCT_TYPE

!     Method.
!     -------
!        We need to set up :
!       * all the model fields to define the trajectory, 
!       * and struct%YVAZX as initial control variable for the minimizer.

!        We can reconstruct the model fields from a struct%YVAZX file, or the
!        other way around, or read both.

!        There is no longer a simple correspondence between struct%YVAZX (which may 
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
!      G. Radnoti    08-Dec-2006 Model error, 4d-state-vector==> struct%YVAZX%MODERR=0
!      M. Fisher     15-Feb-2-013 put global arrays in a structure
!      LF. Meunier   01-Sep-2014 Switch for an incremental VarBC solution (lincr)
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!     ------------------------------------------------------------------

USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1    , ONLY : JPIM, JPRB
USE YOMHOOK     , ONLY : LHOOK, DR_HOOK
USE YOMDIMF     , ONLY : YRDIMF
USE YOMSP       , ONLY : SPA3
USE YOMCT0      , ONLY : NCONF, LSIMOB, LELAM, LECMWF
USE YOMVAR      , ONLY : NUPTRA, LTOVSCV, LMODERR, LTSCV
USE YOMCVA      , ONLY : CVA_DATA, CVA_STRUCT_TYPE
USE YOMJG       , ONLY : JB_STRUCT
USE YOMLUN      , ONLY : NULOUT
USE YOMMP       , ONLY : YRMP
USE YOMIOMI     , ONLY : LREADSP
USE YOMSATS     , ONLY : TOVSCVX
USE YOMTS       , ONLY : TSCVX
USE VARBC_TABLE , ONLY : YVARBC
USE VARBC_SETUP , ONLY : NOBGROUP

USE CONTROL_VECTORS
USE SPECTRAL_FIELDS_MOD, ONLY : SPECTRAL_FIELD, ASSIGNMENT(=)

IMPLICIT NONE

TYPE(FIELDS), INTENT(INOUT)                   :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)                    :: YDMTRAJ
TYPE(CVA_STRUCT_TYPE), POINTER, INTENT(INOUT) :: STRUCT
REAL(KIND=JPRB) :: ZHOOK_HANDLE
INTEGER(KIND=JPIM) :: JG, JP, INP, JPARAM(NOBGROUP)

#include "abor1.intfb.h"
#include "chavar.intfb.h"
#include "chavarin.intfb.h"
#include "getmini.intfb.h"
#include "suinif.intfb.h"

!      ----------------------------------------------------------------

!*       1.    Preinitializations.
!              -------------------

IF (LHOOK) CALL DR_HOOK('SUVAZX',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, &
 & YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF)
ASSOCIATE(NFD2D=>YRDIMF%NFD2D, &
 & NPSP=>YRMP%NPSP)

! Spectral arrays are preset to zero.
IF(NPSP == 1) THEN       ! I have surface pressure on my processor
  SPA3%SP2D(:,1:NFD2D)=0.0_JPRB
ELSE
  SPA3%SP2D(:,:)=-99999._JPRB
ENDIF
SPA3%SP3D(:,:,:)=0.0_JPRB
IF (LELAM) SPA3%SP1D(:,:)=0.0_JPRB
IF (LTOVSCV) TOVSCVX(:,:)=0.0_JPRB
IF (LTSCV) TSCVX(:)=0.0_JPRB

!*             Allocate global control vectors
!              -------------------------------

  CALL ALLOCATE_CTLVEC(STRUCT%YVAZX)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YVAZX      ',STRUCT%YVAZX%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YVAZG)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YVAZG      ',STRUCT%YVAZG%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YVAZ0)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',8I8)') 'YVAZ0      ',STRUCT%YVAZ0%NSIZEL

! The control variable is preset to zero. (constant VARBC keeps struct%YVAZX%PARAMS)
STRUCT%YVAZX=0.0_JPRB

!      ----------------------------------------------------------------
IF (.NOT.LECMWF .OR. (NCONF /= 131) ) THEN
! The non-analysed fields are read as in suinif, from ICMGGVAxxIMIN/IMIUA files.
! They usually contain the background, but they could be an analysis.
  WRITE(NULOUT,*) 'MODEL FIELDS ARE INITIALIZED BY SUVAZX'
  CALL SUINIF(YDGFL,YDGFL5,YDSURF,1,SPA3)
ENDIF

!*       2.    Setup of non-minimization jobs.

IF (NCONF /= 131) THEN

  WRITE(NULOUT,*) 'SUVAZX: call CHAVAR to fill struct%YVAZX using spa3'
  CALL CHAVAR(YDGFL,YDGMV,YDGMV5,STRUCT%YVAZX)

!      ----------------------------------------------------------------

ELSE
  IF (LSIMOB) CALL ABOR1('SUVAZX: LSIMOB no longer supported in conf 131.')

!*       4.    Setup of warm minimization jobs.

  IF (NUPTRA>0) THEN
    WRITE(NULOUT,*) 'SUVAZX: set up struct%YVAZX from binary files'
    CALL GETMINI(STRUCT%YVAZX)
    IF (.NOT.LREADSP) THEN
      WRITE(NULOUT,*)'SUVAZX: set up spa3 from struct%YVAZX using CHAVARIN'
      CALL CHAVARIN(YDMTRAJ,YDGFL,YDGMV,STRUCT%YVAZX)
    ENDIF
  ENDIF

  IF (CVA_DATA%NVAPARAM>0) THEN
    CALL GSTATS(1936,0)
    STRUCT%YVAZX%PARAMS(:) = 0.0_JPRB
    ! If lincr=.T., parameter increments are initialized using the output of the 
    ! previous trajectory:
    ! (In theory, it should be enough to use the value provided by getmini but
    !  there are differences compared to (aparam5 - aparam0) because
    !  parameters in the VarBC file are stored with 4 sig. digits)
    IF (NUPTRA>0) THEN
      JPARAM(1) = 0
      ! Mapping between control vector and VarBC structures
      DO JG = 1, NOBGROUP - 1
        JPARAM(JG+1) = JPARAM(JG) + YVARBC(JG)%NPARAM
      ENDDO
      ! Initialisation (and change of variables for the parameters)
      !$OMP PARALLEL DO SCHEDULE(STATIC) PRIVATE(JG,INP,JP)
      DO JG = 1, NOBGROUP
        IF (YVARBC(JG)%LLINCR) THEN
          INP = YVARBC(JG)%NPARAM
          DO JP = 1, INP
            STRUCT%YVAZX%PARAMS(JPARAM(JG)+JP) = SUM(YVARBC(JG)%ACHGVAR(JP,1:INP) * (&
              & YVARBC(JG)%APARAM5(1:INP) - YVARBC(JG)%APARAM0(1:INP)))
          ENDDO
        ENDIF
      ENDDO
    ENDIF
    CALL GSTATS(1936,1)
  ENDIF

  STRUCT%YVAZ0=STRUCT%YVAZX
  IF (JB_STRUCT%CONFIG%LCTLFG) STRUCT%YVAZX=0.0_JPRB 
  IF (LMODERR) STRUCT%YVAZX%MODERR(:)=0.0_JPRB 
ENDIF

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUVAZX',1,ZHOOK_HANDLE)
END SUBROUTINE SUVAZX
