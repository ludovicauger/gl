SUBROUTINE SUESCAL(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,STRUCT,YDVARBC,YD_JB_STRUCT,YDTCV)

!**** *SUESCAL*  - Initialize scalar product for variational job
!                           for ALADIN
!     Purpose.
!     --------
!           Initialize scalar product used for e.g. the minimization
!        and testing of adjoints.
!**   Interface.
!     ----------
!        *CALL* *SUESCAL

!        Explicit arguments :
!        --------------------
!        None

!        Implicit arguments :
!        --------------------
!        Array SCALP in YOMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    
!     ----------
!     Reference.
!     ----------
!        Documentation of TL and AD for ALADIN

!     Author.
!     -------
!      Andras Horanyi CNRM/GMAP/EXT (based on SUSCAL)
!      Original : 95-07-20

!     Modifications.
!     --------------
!      Modified : 02-03-13 C. Fischer merge ecain* into cain*
!      Modified : 03-04-07 C. Fischer adapt to control_vector + q-norm for 801
!      M.Hamrud      01-Oct-2003 CY28 Cleaning
!      A.Bogatchev   08-Oct-2004 rm call to SCALMERR
!      M.Janousek    30-May-2005 Introduction of YOMSPJB
!      K.Yessad : Oct 2006: remove scories of old (d0,P0) NH code.
!      S.Ivatek-S. 10-Apr-2007 bf NFLEVG --> NFLEVL
!      V.Guidard     21-Sep-2007 Add VarBC
!      S.Martinez    03-Jun-2008 Remove all references to ESTIM_PARAM and ESTPARAM
!      A.Deckmyn     01-Oct-2008 Wavelet Jb for ALADIN
!      K.Yessad (Feb 2010): bug correction
!      S.Martinez    27-Sep-2010 inline content of removed routine SPA2CV
!      T. Montmerle (May 2011) : oopsimization
!      B. Bochenek 11-04-2013 - Phasing cy40, coherence with modified modules
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      O. Marsden: June 2015 CY42 YRGMV, YRGFL, YRSURF, YRGMV5, and YRGFL5 are now passed by argument
!      A. Ambar: 15-Mar-2018 (CY46) Refactoring and introducing new routines SUESCAL_JB and SUESCAL_NORMS.
!     Y. Michel, MF, June 2018 Extention of the control variable for sqrt EnVar
!     ------------------------------------------------------------------

USE TYPE_MODEL   , ONLY : MODEL
USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS, FIELDS_CREATE, FIELDS_DELETE
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
USE YOMCT0   , ONLY : LECMWF   ,NCONF
USE YOMCVA   , ONLY : CVA_DATA ,SCALP_STRUCT_TYPE
<<<<<<< HEAD
USE YOMVAR   , ONLY : LTOVSCV  ,LJCDFI   ,LMODERR  ,LTSCV    ,LVARBC   ,LCVALPHA
=======
USE YOMVAR   , ONLY : LTOVSCV  ,LJCDFI ,LMODERR  ,LVARBC, LINITCV, NUPTRA, LENSCV
>>>>>>> mf-CY46T1_bf.02
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE YOMLCZ   , ONLY : LSCALC
USE YOMJG    , ONLY : TYPE_JB_STRUCT  ! WJBCONF%LJBWAVELET, JB_DATA%SPJB
USE TOVSCV_MOD,  ONLY : TOVSCV
USE CONTROL_VECTORS_COMM_MOD
USE CONTROL_VECTORS_MOD
USE TRAJECTORY_MOD, ONLY : GET_TRAJ_GRID
USE VARIABLES_MOD, ONLY : VARIABLES, VARIABLES_CREATE, VARIABLES_DELETE
USE YOMTRAJ, ONLY : TRAJEC

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),       INTENT(INOUT) :: YDGEOMETRY
TYPE(FIELDS),         INTENT(INOUT) :: YDFIELDS
TYPE(MODEL),          INTENT(INOUT) :: YDMODEL
TYPE(MTRAJ),          INTENT(INOUT) :: YDMTRAJ
TYPE(CLASS_VARBC),    INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT),  INTENT(INOUT) :: YD_JB_STRUCT
TYPE(TOVSCV),OPTIONAL, INTENT(INOUT) :: YDTCV
TYPE(SCALP_STRUCT_TYPE),    POINTER :: STRUCT
TYPE(FIELDS) :: YL_TRAJ
TYPE(VARIABLES) :: YL_VARS

TYPE(CONTROL_VECTOR) :: YL_ZSCAL

INTEGER(KIND=JPIM) :: IESCA, IN, II, ISIZE

INTEGER(KIND=JPIM) :: JF, JL, JS

REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "ewrtllcz.intfb.h"
#include "ewrtsv.intfb.h"
#include "suprepjcdfi.intfb.h"
#include "suscalmerr.intfb.h"
#include "suescal_jb.intfb.h"
#include "suescal_norms.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUESCAL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5, &
 & YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, YDSURF=>YDFIELDS%YRSURF, &
 & YDDIM=>YDGEOMETRY%YRDIM, YRLEP=>YDGEOMETRY%YRELAP, &
 & YRLAP=>YDGEOMETRY%YRLAP, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDDYN=>YDMODEL%YRML_DYN%YRDYN, &
 & YDVAB=>YDGEOMETRY%YRVAB)

ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL, &
 & NUMP=>YDDIM%NUMP, NSPEC2=>YDDIM%NSPEC2, &
 & NPSP=>YDMP%NPSP, MYLEVS=>YDMP%MYLEVS, &
 & SIDELP=>YDDYN%SIDELP, SITR=>YDDYN%SITR, SIRPRG=>YDDYN%SIRPRG, &
 & SIRPRN=>YDDYN%SIRPRN)
!     ------------------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!     ------------------------------------------------------------------

!*       2.    Allocate scalar product array.
!              ------------------------------

  CALL ALLOCATE_CTLVEC(STRUCT%YSCALP)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',12I12)') 'YSCALP  ',STRUCT%YSCALP%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YRSCALP)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',12I12)') 'YRSCALP ',STRUCT%YRSCALP%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YSCALPSQRT)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',12I12)') 'SCALPSQRT_',STRUCT%YSCALPSQRT%NSIZEL

  CALL ALLOCATE_CTLVEC(STRUCT%YRSCALPSQRT)
  WRITE(NULOUT,'(1X,''ARRAY '',A10,'' ALLOCATED '',12I12)') 'RSCALPSQRT',STRUCT%YRSCALPSQRT%NSIZEL



!*    2.05    Initialize scalar product array.
!             --------------------------------

!*   Copy trajectory into a FIELDS structure
CALL VARIABLES_CREATE(YL_VARS, .TRUE.)
CALL FIELDS_CREATE(YL_TRAJ,YDGEOMETRY,YDMODEL,YL_VARS)
CALL GET_TRAJ_GRID(YDGEOMETRY,YDMODEL%YRML_GCONF,TRAJEC(0),YDGMV,YDGMV5,&
                 & YL_TRAJ%YRGMV%GMV,YL_TRAJ%YRGMV%GMVS,YL_TRAJ%YRGFL%GFL,NUPTRA)

IF (LINITCV) THEN
CALL SUESCAL_JB(YDGEOMETRY,STRUCT%YSCALP%INITCV,YD_JB_STRUCT)
CALL SUESCAL_NORMS(YDGEOMETRY,YDDYN,STRUCT%YSCALP%INITCV,YD_JB_STRUCT)
ENDIF

!*    Delete temporary FIELDS structure
CALL VARIABLES_DELETE(YL_VARS)
CALL FIELDS_DELETE(YL_TRAJ)
!*


IF (LENSCV) THEN
   STRUCT%YSCALP%ENSCV%DATA(:)=1.0_JPRB
ENDIF
 

IF (LMODERR) THEN
  CALL ABOR1('SUESCAL:suscalmerr.F90 MUST BE CHECKED FOR LAM')
  CALL SUSCALMERR(YDMP,STRUCT%YSCALP)
ENDIF

IF (LTOVSCV)    STRUCT%YSCALP%TOVSCV(:)=1.0_JPRB
STRUCT%YSCALP%LAMCV(       1:NFLEVL  )=YD_JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,1)
STRUCT%YSCALP%LAMCV(NFLEVL+1:2*NFLEVL)=YD_JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,2)
IF (CVA_DATA%NVAPARAM>0) STRUCT%YSCALP%PARAMS(:)=1.0_JPRB
<<<<<<< HEAD
IF (LTSCV)      STRUCT%YSCALP%TSCV(:)=1.0_JPRB
IF (LCVALPHA)  STRUCT%YSCALP%ALPHA(:)=1.0_JPRB
=======
IF (LVARBC) CALL YDVARBC%PARAM_ONE
>>>>>>> mf-CY46T1_bf.02

!     Overwrite JB_STRUCT%JB_DATA%SPJB%SP3D-SPJB%SP2D and SPA1JB to define the inner product for the Jc
!     cost function based on the digital filter.

IF (LJCDFI) THEN
  CALL SUPREPJCDFI(YDGEOMETRY,YDMODEL%YRML_GCONF,YDDYN,NULOUT)
ENDIF

!     2.1   For nconf=801, scalp multiplied by 2 to get the gradient equal to
!           the final difference field at nstep=nstop
!           J=SCALP*(Xnstop - Xref)**2 ===> GradJ = Xnstop - Xref

IF (NCONF == 801) THEN
  STRUCT%YSCALP%DATA=2.0_JPRB*STRUCT%YSCALP%DATA
ENDIF

!*    2.2   Check positivness.

IF (MINVAL(STRUCT%YSCALP%DATA)<0.0_JPRB) CALL ABOR1('SUESCAL:SCALP NEGATIVE')

!*    2.3   Get the SCALP for the wavelet Jb control variable
! ad : Currently not necessary for LAM wavelet Jb
!IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
!  DO JSCALE=1,N_WAVELET_SCALES+1
!    CALL CAIN(SCALP_STRUCT%YSCALP)
!!yt    CALL CAININ(SCALP_STRUCT%YSCALP,JSCALE)
!    CALL ABOR1('LJBWAVELET not supported yet')
!  ENDDO
!ENDIF

STRUCT%YSCALPSQRT%DATA = SQRT(STRUCT%YSCALP%DATA)
CALL INVERSE(STRUCT%YSCALP, STRUCT%YRSCALP)
CALL INVERSE(STRUCT%YSCALPSQRT, STRUCT%YRSCALPSQRT)

!     2.4   Write the weigth SCALP

IF(NCONF == 601) THEN
  IF(LSCALC) THEN
    IF (LECMWF) THEN

! grib format

      IESCA=NULUSR3
      WRITE(NULOUT,9910)
      WRITE(NULOUT,9915) IESCA
      OPEN(IESCA,FORM='UNFORMATTED')
      WRITE(IESCA) 1
      CALL EWRTLLCZ (IESCA,STRUCT%YSCALP)
      CLOSE(IESCA)
    ELSE

! FA Format

      WRITE(NULOUT,'('' >> Sub SUESCAL: ecriture fic FA'')')
      CALL ALLOCATE_CTLVEC(YL_ZSCAL)

      ISIZE=SIZE(YL_ZSCAL%INITCV%DATA)

      ! inlining content of removed subroutine SPA2CV
      II=0
      IF (NPSP==1) THEN
        DO JF=1,CVA_DATA%NVA2D
          DO JS=1,NSPEC2
            II=II+1
            YL_ZSCAL%INITCV%DATA(II)=YD_JB_STRUCT%JB_DATA%SPJB%SP2D(JS,JF)
          ENDDO
        ENDDO
      ENDIF
      ! 3D fields
      DO JF=1,CVA_DATA%NVA3D
        DO JS=1,NSPEC2
          DO JL=1,NFLEVL
            II=II+1
            YL_ZSCAL%INITCV%DATA(II)=YD_JB_STRUCT%JB_DATA%SPJB%SP3D(JL,JS,JF)
          ENDDO
        ENDDO
      ENDDO
      IF (II/=ISIZE) CALL ABOR1('SUESCAL: WRONG LENGTH')
      ! end of inlining

      IF (LMODERR) THEN
         CALL ABOR1('SUESCAL:suscalmerr.F90 MUST BE CHECKED FOR LAM')
         CALL SUSCALMERR(YDMP,STRUCT%YSCALP)
      ENDIF
      IF (LTOVSCV) YL_ZSCAL%TOVSCV(:)=1.0_JPRB
      YL_ZSCAL%LAMCV(       1:NFLEVL  )=YD_JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,1)
      YL_ZSCAL%LAMCV(NFLEVL+1:2*NFLEVL)=YD_JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,2)
      IF (CVA_DATA%NVAPARAM>0) YL_ZSCAL%PARAMS(:)=1.0_JPRB
<<<<<<< HEAD
      IF (LTSCV) YL_ZSCAL%TSCV(:)=1.0_JPRB
      IF (LCVALPHA)  YL_ZSCAL%alpha(:)=1.0_JPRB 
=======
>>>>>>> mf-CY46T1_bf.02

      CALL EWRTSV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YDMODEL,YL_ZSCAL,0)
      CALL DEALLOCATE_CTLVEC(YL_ZSCAL)
    ENDIF
  ENDIF
ENDIF

!     ------------------------------------------------------------------

9910 FORMAT(' >> Subroutine SUESCAL <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)

!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUESCAL',1,ZHOOK_HANDLE)
END SUBROUTINE SUESCAL
