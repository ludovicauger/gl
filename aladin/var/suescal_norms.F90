SUBROUTINE SUESCAL_NORMS (YDGEOMETRY,YDDYN,YDJBCTLVEC,YD_JB_STRUCT)

!**** *SUESCAL_NORMS*  - Initialize scalar product for Jb

!     Purpose.
!     --------
!           Initialize scalar product used for Jb

!**   Interface.
!     ----------
!        CALL SUESCAL_NORMS (YDGEOMETRY,YDDYN,YDJBCTLVEC,YD_JB_STRUCT)


!        Explicit arguments :
!        --------------------
!           YDGEOMETRY     - (IN)
!           YDDYN          - (INOUT)
!           YDJBCTLVEC     - (OUT)   The diagonal of the scalar product weight matrix
!           YD_JB_STRUCT   - (INOUT) Jb structure

!        Implicit arguments :
!        --------------------
!        Too many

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
!      Abdenour AMBAR 2018-03-16 (Split out from SUESCAL_JB and based on SUSCAL_NORMS)

!     Modifications.
!     --------------
!
!    ----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK
USE YOMDYN   , ONLY : TDYN
USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS   ,LNHDYN   ,LBACKG
USE YOMCST   , ONLY : RCPD     ,RLVTT
USE YOMVAR   , ONLY : LINITCV
USE YOMLCZ   , ONLY : NLANNORM ,COEQTERM ,LFORCE
USE YOMJG    , ONLY : TYPE_JB_STRUCT  ! WJBCONF%LJBWAVELET, JB_DATA%SPJB
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE CONTROL_VECTORS_COMM_MOD
USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR

!     ------------------------------------------------------------------

IMPLICIT NONE

TYPE(GEOMETRY),       INTENT(IN)   :: YDGEOMETRY
TYPE(TDYN),           INTENT(INOUT):: YDDYN
TYPE(TYPE_JB_STRUCT), INTENT(INOUT):: YD_JB_STRUCT

TYPE(JB_CONTROL_VECTOR), POINTER :: YDJBCTLVEC

INTEGER(KIND=JPIM) :: IESCA, IM, IN, INM, JLEV, JMLOC, JN, ILEV

REAL(KIND=JPRB) :: ZMFACT, ZSIQR, ZQFACT, ZFRAC, ZPRES
REAL(KIND=JPRB) :: ZHOOK_HANDLE

LOGICAL         :: LLINISCAL ! check if one of the blocks is execuded

!     ------------------------------------------------------------------
#include "abor1.intfb.h"
#include "escaljgs.intfb.h"
!     ------------------------------------------------------------------
IF (LHOOK) CALL DR_HOOK('SUESCAL_NORMS',0,ZHOOK_HANDLE)
ASSOCIATE(YDDIM=>YDGEOMETRY%YRDIM, YRLEP=>YDGEOMETRY%YRELAP, &
 & YRLAP=>YDGEOMETRY%YRLAP, YDDIMV=>YDGEOMETRY%YRDIMV, &
 & YDGEM=>YDGEOMETRY%YRGEM, YDMP=>YDGEOMETRY%YRMP, YDVAB=>YDGEOMETRY%YRVAB)

ASSOCIATE(NFLEVL=>YDDIMV%NFLEVL, &
 & NUMP=>YDDIM%NUMP, NSPEC2=>YDDIM%NSPEC2, &
 & NPSP=>YDMP%NPSP, MYLEVS=>YDMP%MYLEVS, &
 & SIDELP=>YDDYN%SIDELP, SITR=>YDDYN%SITR, SIRPRG=>YDDYN%SIRPRG, &
 & SIRPRN=>YDDYN%SIRPRN)
!     ------------------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

CALL GSTATS(1830,0)

IF (LNHDYN) THEN
  ! * NH model not yet coded for NPDVAR=2; NVDVAR=3 or 4.
  !   for 3D model configurations calling SUESCAL (i.e. 131, 401, 501, 601, 801)
  CALL ABOR1('SUESCAL_NORMS: NH model not yet coded for the current configuration!')
ENDIF

YD_JB_STRUCT%JB_DATA%SPJB=1.0_JPRB
ZSIQR=1.E-5_JPRB
LLINISCAL=.FALSE.

!     Energy in configuration 601 - Modification Roberto Buizza
!     C. Fischer
!     - if NLANNORM=1 norm=wet (601)/dry(801) total energy
!     - if NLANNORM=2 norm=kinetic energy
!     - if NLANNORM=3 norm=squared vorticity
!     12/10/99

!*       1.1  SCALAR PRODUCT ENERGY: 3D MODEL

! ky: SUESCAL_JB is never called in conf 001 so the following code is relevant
!     only for conf 131, 401, 501, 601, 801 if 3D model.

IF((NCONF == 131 .AND..NOT.LGUESS).OR.(&
   & NCONF == 601 ) .OR. &
   & ANY(SPREAD(NCONF,1,4) == (/1,401,501,801/))) THEN  
  LLINISCAL=.TRUE.
  YD_JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
  DO JMLOC=1,NUMP
    IM=YRLAP%MYMS(JMLOC)
    DO JN=0,YRLEP%NCPL4M(IM)-1
      INM=YRLEP%NESM0(IM)+JN
      IN=INT(JN/4)
      ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
      DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
       YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(ILEV)/2.0_JPRB)
       YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*(YRLEP%RLEPINM(YRLEP%NPME(IM)+JN/4)*SIDELP(ILEV)/2.0_JPRB)
        IF(NCONF == 601) THEN
          IF(NLANNORM == 1) THEN
           YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
           YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=COEQTERM*ZMFACT &
             & *( (RLVTT**2)/(RCPD*SITR) )&
             & *SIDELP(ILEV)/2.0_JPRB  
          ELSEIF(NLANNORM == 2) THEN
           YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
           YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
          ELSEIF(NLANNORM == 3) THEN
           YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=ZMFACT*SIDELP(ILEV)/2.0_JPRB
           YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
           YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
           YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
          ENDIF
        ELSEIF(NCONF == 801) THEN
         YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
          ZQFACT=0.0_JPRB
          ZFRAC =0.8
          ZPRES=YDVAB%VAH(ILEV)+YDVAB%VBH(ILEV)*1013.0E2
          IF ((ZPRES>3.E4).AND.(ZPRES<=8.E4)) THEN
            ZQFACT=(ZPRES-30000.)/50000.
          ELSEIF(ZPRES>8.E4) THEN
            ZQFACT=((ZFRAC-1.)*ZPRES+1013.0E2-&
             & 80000.*ZFRAC)/(1013.0E2-80000.)  
          ENDIF
          IF (ZQFACT /= 0.0_JPRB) ZQFACT=1./ZQFACT 

         YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=  COEQTERM*ZMFACT*ZQFACT &
           & *( (RLVTT**2)/(RCPD*SITR) )&
           & *SIDELP(ILEV)/2.0_JPRB  
        ELSE
         YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
         YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=ZMFACT*RLVTT*SIDELP(ILEV)/ZSIQR/2.0_JPRB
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
           YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
          ELSEIF(NLANNORM == 2 .OR. NLANNORM == 3) THEN
           YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
          ENDIF
        ELSE
         YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
        ENDIF
        IF(LFORCE)YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
      ENDDO
    ENDDO
  ENDIF
ENDIF

IF(NCONF == 601 .AND. NLANNORM == 3) THEN
  LLINISCAL=.TRUE.
  YD_JB_STRUCT%JB_DATA%SPJB%SP1D=0.0_JPRB
ELSEIF((NCONF == 131.AND..NOT.LGUESS).OR.&
  & ANY(SPREAD(NCONF,1,5) == (/1,401,501,601,801/))) THEN  
  LLINISCAL=.TRUE.
    DO JLEV=1,NFLEVL
    YD_JB_STRUCT%JB_DATA%SPJB%SP1D(JLEV,:)=SIDELP(JLEV)/2.0_JPRB
    ENDDO
ENDIF

IF( NCONF == 801 .AND. LBACKG) THEN
  LLINISCAL=.TRUE.
  NCNTVAR=2
  CALL ESCALJGS (YDGEOMETRY,YD_JB_STRUCT)
  NCNTVAR=1
  YD_JB_STRUCT%JB_DATA%SPJB%Q(:,:)=COEQTERM*YD_JB_STRUCT%JB_DATA%SPJB%Q(:,:)
ENDIF

!*       1.2   VORTICITY EQUATION MODEL (not coded for LAM models)
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

!*       1.3   SHALLOW-WATER MODEL (not coded for LAM models)

CALL GSTATS(1830,1)
!      -----------------------------------------------------------

!*       2.05  Initialize scalar product array.
!              --------------------------------

IF (LINITCV .AND. LLINISCAL) THEN
  YDJBCTLVEC%DATA=YD_JB_STRUCT%JB_DATA%SPJB
ENDIF

!     ------------------------------------------------------------------
9910 FORMAT(' >> Subroutine SUESCAL_NORMS <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!     ------------------------------------------------------------------

END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUESCAL_NORMS',1,ZHOOK_HANDLE)
END SUBROUTINE SUESCAL_NORMS
