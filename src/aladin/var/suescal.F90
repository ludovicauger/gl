SUBROUTINE SUESCAL(YDGEOMETRY,YDFIELDS,YDMTRAJ,STRUCT,YDVARBC,YD_JB_STRUCT)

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
!     ------------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE FIELDS_MOD , ONLY : FIELDS
USE MTRAJ_MOD  , ONLY : MTRAJ
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDYN   , ONLY : YRDYN
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
USE YOMCT0   , ONLY : LECMWF   ,NCONF    ,NCNTVAR  ,LGUESS   ,LNHDYN   ,LBACKG
USE YOMCST   , ONLY : RCPD     ,RLVTT
USE YOMCVA   , ONLY : CVA_DATA ,SCALP_STRUCT_TYPE
USE YOMVAR   , ONLY : LTOVSCV  ,LJCDFI   ,LMODERR  ,LTSCV    ,LVARBC   ,LCVALPHA
USE VARBC_CLASS, ONLY : CLASS_VARBC
USE YOMLCZ   , ONLY : NLANNORM ,COEQTERM ,LSCALC   ,LFORCE   ,L_UNPREDICTABLE_COMPONENTS
USE YOMJG    , ONLY : JB_STRUCT ,TYPE_JB_STRUCT  ! WJBCONF%LJBWAVELET, JB_DATA%SPJB
USE YOMSATS  , ONLY : TOVSCVX
USE YOMVERT  , ONLY : YRVAB
!  USE YOMMODERR, ONLY: SPMODERR,NCOMP_MODERR 
USE CONTROL_VECTORS_COMM_MOD
USE CONTROL_VECTORS
USE YOMTS    , ONLY : TSCVX

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY), INTENT(INOUT)    :: YDGEOMETRY
TYPE(FIELDS), INTENT(INOUT)      :: YDFIELDS
TYPE(MTRAJ), INTENT(INOUT)       :: YDMTRAJ
TYPE(CLASS_VARBC), INTENT(INOUT) :: YDVARBC
TYPE(TYPE_JB_STRUCT), INTENT(INOUT) :: YD_JB_STRUCT
TYPE(SCALP_STRUCT_TYPE), POINTER :: STRUCT

TYPE(CONTROL_VECTOR) :: YL_ZSCAL

INTEGER(KIND=JPIM) :: IESCA, IM, IN, INM, JLEV, JMLOC, JN, ILEV, II,&
    & ISIZE
INTEGER(KIND=JPIM) :: JF, JG, JJ, JL, JS

REAL(KIND=JPRB) :: ZMFACT, ZSIQR, ZQFACT, ZFRAC, ZPRES
REAL(KIND=JPRB) :: ZHOOK_HANDLE

!     ------------------------------------------------------------------

#include "abor1.intfb.h"
#include "escaljgs.intfb.h"
#include "ewrtllcz.intfb.h"
#include "ewrtsv.intfb.h"
#include "scaljgg.intfb.h"
#include "suprepjcdfi.intfb.h"
#include "suscalmerr.intfb.h"

!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUESCAL',0,ZHOOK_HANDLE)
ASSOCIATE(YDGFL5=>YDMTRAJ%YRGFL5,YDGMV5=>YDMTRAJ%YRGMV5, YDGFL=>YDFIELDS%YRGFL,YDGMV=>YDFIELDS%YRGMV, &
 & YDSURF=>YDFIELDS%YRSURF, YDDIM=>YDGEOMETRY%YRDIM, &
 & YRLEP=>YDGEOMETRY%YRELAP, YRLAP=>YDGEOMETRY%YRLAP, &
 & YDDIMV=>YDGEOMETRY%YRDIMV, YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP)

ASSOCIATE( &
 & NFLEVL=>YDDIMV%NFLEVL, &
 & NUMP=>YDDIM%NUMP, NSPEC2=>YDDIM%NSPEC2, &
 & NPSP=>YDMP%NPSP, MYLEVS=>YDMP%MYLEVS, &
 & SIDELP=>YRDYN%SIDELP, SITR=>YRDYN%SITR, SIRPRG=>YRDYN%SIRPRG, &
 & SIRPRN=>YRDYN%SIRPRN)
!     ------------------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

CALL GSTATS(1830,0)

IF (LNHDYN) THEN
  ! * NH model not yet coded for NPDVAR=2; NVDVAR=3 or 4.
  !   for 3D model configurations calling SUESCAL (i.e. 131, 401, 501, 601, 801)
  CALL ABOR1(' SUESCAL: NH model not yet coded for the current configuration!')
ENDIF

JB_STRUCT%JB_DATA%SPJB=1.0_JPRB

!!!  got some strange compilation mistake here. not used further => commented 
!IF (LMODERR) THEN
!  DO JJ=1, NCOMP_MODERR
!    SPMODERR(JJ) = 1.0_JPRB  
!  ENDDO
!ENDIF

IF(LTOVSCV) TOVSCVX(:,:)=1.0_JPRB
IF (LTSCV) TSCVX(:)=1.0_JPRB
!IF (.NOT.LVARBC) THEN
!  DO JJ=1,CVA_DATA%NVAPARAM
!    ESTPARAM(JJ)=1.0_JPRB
!  ENDDO
!ENDIF
ZSIQR=1.E-5_JPRB

IF (LVARBC) CALL YDVARBC%PARAM_ONE

!     Energy in configuration 601 - Modification Roberto Buizza
!     C. Fischer
!     - if NLANNORM=1 norm=wet (601)/dry(801) total energy
!     - if NLANNORM=2 norm=kinetic energy
!     - if NLANNORM=3 norm=squared vorticity
!     12/10/99

!*       1.1  SCALAR PRODUCT ENERGY: 3D MODEL

! ky: SUESCAL is never called in conf 001 so the following code is relevant
!     only for conf 131, 401, 501, 601, 801 if 3D model.

IF((NCONF == 131 .AND..NOT.LGUESS).OR.(&
   & NCONF == 601 .AND. .NOT.L_UNPREDICTABLE_COMPONENTS) .OR.&
   & ANY(SPREAD(NCONF,1,4) == (/1,401,501,801/))) THEN  
  JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
  DO JMLOC=1,NUMP
    IM=YRLAP%MYMS(JMLOC)
    DO JN=0,YRLEP%NCPL4M(IM)-1
      INM=YRLEP%NESM0(IM)+JN
      IN=INT(JN/4)
      ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
        JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(ILEV)/2.0_JPRB)
        JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(ILEV)/2.0_JPRB)
        IF(NCONF == 601) THEN
          IF(NLANNORM == 1) THEN
            JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
            JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=COEQTERM*ZMFACT&
             & *( (RLVTT**2)/(RCPD*SITR) )&
             & *SIDELP(ILEV)/2.0_JPRB  
          ELSEIF(NLANNORM == 2) THEN
            JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
            JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
          ELSEIF(NLANNORM == 3) THEN
            JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=ZMFACT*SIDELP(ILEV)/2.0_JPRB
            JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
            JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
            JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
          ENDIF
        ELSEIF(NCONF == 801) THEN
          JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
          ZQFACT=0.0_JPRB
          ZFRAC =0.8
          ZPRES=YRVAB%VAH(ILEV)+YRVAB%VBH(ILEV)*1013.0E2
          IF ((ZPRES>3.E4).AND.(ZPRES<=8.E4)) THEN
            ZQFACT=(ZPRES-30000.)/50000.
          ELSEIF(ZPRES>8.E4) THEN
            ZQFACT=((ZFRAC-1.)*ZPRES+1013.0E2-&
             & 80000.*ZFRAC)/(1013.0E2-80000.)  
          ENDIF
          IF (ZQFACT /= 0.0_JPRB) ZQFACT=1./ZQFACT 

          JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=  COEQTERM*ZMFACT*ZQFACT&
           & *( (RLVTT**2)/(RCPD*SITR) )&
           & *SIDELP(ILEV)/2.0_JPRB  
        ELSE
          JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
          JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=ZMFACT*RLVTT*SIDELP(ILEV)/ZSIQR/2.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  IF (NPSP == 1) THEN
    DO JMLOC=1,NUMP
      IM=YRLAP%MYMS(JMLOC)
      DO JN=0,YRLEP%NCPL4M(IM)-1
        INM=YRLEP%NESM0(IM)+JN
        IN=INT(JN/4)
        ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
        IF(NCONF == 601) THEN
          IF(NLANNORM == 1) THEN
            JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
          ELSEIF(NLANNORM == 2 .OR. NLANNORM == 3) THEN
            JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
          ENDIF
        ELSE
          JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
        ENDIF
        IF(LFORCE) JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF

IF(NCONF == 601 .AND. NLANNORM == 3) THEN
  JB_STRUCT%JB_DATA%SPJB%SP1D=0.0_JPRB
ELSEIF((NCONF == 131.AND..NOT.LGUESS).OR.&
   & ANY(SPREAD(NCONF,1,5) == (/1,401,501,601,801/))) THEN  
  DO JLEV=1,NFLEVL
    JB_STRUCT%JB_DATA%SPJB%SP1D(JLEV,:)=SIDELP(JLEV)/2.0_JPRB
  ENDDO
ENDIF

IF( NCONF == 801 .AND. LBACKG) THEN
  NCNTVAR=2
  CALL ESCALJGS(YDGEOMETRY)
  NCNTVAR=1
  JB_STRUCT%JB_DATA%SPJB%Q(:,:)=COEQTERM*JB_STRUCT%JB_DATA%SPJB%Q(:,:)
ENDIF

!*       1.2   VORTICITY EQUATION MODEL (not coded for LAM models)
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

!*       1.3   SHALLOW-WATER MODEL (not coded for LAM models)

!*       1.4   3-D VARIATIONAL JOB

IF (NCONF == 131.AND.LGUESS)THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations

  IF (NCNTVAR == 1) THEN
    CALL SCALJGG(YDGEOMETRY,YD_JB_STRUCT)
  ENDIF
!        COMPUTE INNER PRODUCT FOR JG - spectral space computations

  IF (.NOT. JB_STRUCT%WJBCONF%LJBWAVELET) CALL ESCALJGS(YDGEOMETRY)
ENDIF

!*       1.5   FORECAST MODEL ENTROPY JOB

IF (NCONF==601 .AND. L_UNPREDICTABLE_COMPONENTS) THEN
  WRITE (NULOUT,*) 'UNPREDICTABLE COMPONENTS JOB: SCALAR PRODUCT IS SPECTRAL INNER PRODUCT'
  NCNTVAR=2
  CALL ESCALJGS(YDGEOMETRY)
  NCNTVAR=1
ENDIF
CALL GSTATS(1830,1)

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



!*       2.    Initialize scalar product array.
!              --------------------------------

IF (JB_STRUCT%WJBCONF%LJBWAVELET) THEN
  II=SIZE(STRUCT%YSCALP%INITCV%DATA)
  DO JJ=1,II
    STRUCT%YSCALP%INITCV%DATA(JJ)=1.0_JPRB
  ENDDO
ELSE
 STRUCT%YSCALP%INITCV%DATA=JB_STRUCT%JB_DATA%SPJB
ENDIF
                                                                                                                   
IF (LMODERR)    CALL SUSCALMERR(YDMP,STRUCT%YSCALP)
IF (LTOVSCV)    STRUCT%YSCALP%TOVSCV(:)=1.0_JPRB
STRUCT%YSCALP%LAMCV(       1:NFLEVL  )=JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,1)
STRUCT%YSCALP%LAMCV(NFLEVL+1:2*NFLEVL)=JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,2)
IF (CVA_DATA%NVAPARAM>0) STRUCT%YSCALP%PARAMS(:)=1.0_JPRB
IF (LTSCV)      STRUCT%YSCALP%TSCV(:)=1.0_JPRB
IF (LCVALPHA)  STRUCT%YSCALP%ALPHA(:)=1.0_JPRB

!     Overwrite JB_STRUCT%JB_DATA%SPJB%SP3D-SPJB%SP2D and SPA1JB to define the inner product for the Jc
!     cost function based on the digital filter.

IF (LJCDFI) THEN
  CALL SUPREPJCDFI(YDGEOMETRY,NULOUT)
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
            YL_ZSCAL%INITCV%DATA(II)=JB_STRUCT%JB_DATA%SPJB%SP2D(JS,JF)
          ENDDO
        ENDDO
      ENDIF
      ! 3D fields
      DO JF=1,CVA_DATA%NVA3D
        DO JS=1,NSPEC2
          DO JL=1,NFLEVL
            II=II+1
            YL_ZSCAL%INITCV%DATA(II)=JB_STRUCT%JB_DATA%SPJB%SP3D(JL,JS,JF)
          ENDDO
        ENDDO
      ENDDO
      IF (II/=ISIZE) CALL ABOR1('SUESCAL: WRONG LENGTH')
      ! end of inlining

      IF (LMODERR) CALL SUSCALMERR(YDMP,YL_ZSCAL)
      IF (LTOVSCV) YL_ZSCAL%TOVSCV(:)=1.0_JPRB
      YL_ZSCAL%LAMCV(       1:NFLEVL  )=JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,1)
      YL_ZSCAL%LAMCV(NFLEVL+1:2*NFLEVL)=JB_STRUCT%JB_DATA%SPJB%SP1D(1:NFLEVL,2)
      IF (CVA_DATA%NVAPARAM>0) YL_ZSCAL%PARAMS(:)=1.0_JPRB
      IF (LTSCV) YL_ZSCAL%TSCV(:)=1.0_JPRB
      IF (LCVALPHA)  YL_ZSCAL%alpha(:)=1.0_JPRB 

      CALL EWRTSV(YDGEOMETRY,YDFIELDS,YDMTRAJ,YL_ZSCAL,0,YDVARBC)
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
