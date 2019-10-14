SUBROUTINE SUSCAL_NORMS(YDGEOMETRY,YDDYN,YDJBCTLVEC,YD_JB_STRUCT)

!**** *SUSCAL_NORMS*  - Initialize scalar product for Jb

!     Purpose.
!     --------
!           Initialize scalar product used for Jb

!**   Interface.
!     ----------
!        CALL SUSCAL_NORMS (YDGEOMETRY,YDDYN,,YDJBCTLVEC,YD_JB_STRUCT)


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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!      Simon Lang 2017-06-02 (split out from SUSCAL_JB)

!     Modifications.
!     --------------

!    ----------------------------------------------------------------

USE GEOMETRY_MOD , ONLY : GEOMETRY
USE PARKIND1 , ONLY : JPIM, JPRB
USE YOMHOOK  , ONLY : LHOOK, DR_HOOK
USE YOMDYN   , ONLY : TDYN
USE YOMLUN   , ONLY : NULOUT   
USE YOMCT0   , ONLY : NCONF, NCNTVAR, LGUESS, LBACKG
USE YOMCST   , ONLY : RCPD, RLVTT
USE YOMVAR   , ONLY : LINITCV
USE YOMLCZ   , ONLY : NLANNORM, COEQTERM, LFORCE
USE YOMJG    , ONLY : TYPE_JB_STRUCT
USE SPECTRAL_FIELDS_MOD, ONLY : ASSIGNMENT(=)
USE JB_CONTROL_VECTORS_BASE_MOD, ONLY: JB_CONTROL_VECTOR

IMPLICIT NONE

TYPE(GEOMETRY)      ,INTENT(IN)    :: YDGEOMETRY
TYPE(TDYN)          ,INTENT(INOUT) :: YDDYN
TYPE(TYPE_JB_STRUCT),INTENT(INOUT) :: YD_JB_STRUCT

TYPE(JB_CONTROL_VECTOR), POINTER :: YDJBCTLVEC

INTEGER(KIND=JPIM) :: ILEV, IM, INM, JIR, JLEV, JMLOC, JN

REAL(KIND=JPRB) :: ZMFACT, ZRGEO, ZSIQR, ZQFACT, ZFRAC, ZPRES
REAL(KIND=JPRB) :: ZHOOK_HANDLE
LOGICAL         :: LLINISCAL ! check if one of the blocks is execuded

!      -----------------------------------------------------------

#include "scaljgs.intfb.h"

!      -----------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUSCAL_NORMS',0,ZHOOK_HANDLE)
ASSOCIATE(YDLAP=>YDGEOMETRY%YRLAP, YDVAB=>YDGEOMETRY%YRVAB)
ASSOCIATE(NSMAX=>YDGEOMETRY%YRDIM%NSMAX, NUMP=>YDGEOMETRY%YRDIM%NUMP, &
 & NFLEVL=>YDGEOMETRY%YRDIMV%NFLEVL, &
 & REFGEO=>YDDYN%REFGEO, SIDELP=>YDDYN%SIDELP, SIRPRG=>YDDYN%SIRPRG, &
 & SIRPRN=>YDDYN%SIRPRN, SITR=>YDDYN%SITR, &
 & MYMS=>YDLAP%MYMS, NASM0=>YDLAP%NASM0, &
 & RLAPIN=>YDLAP%RLAPIN, &
 & MYLEVS=>YDGEOMETRY%YRMP%MYLEVS, NPSP=>YDGEOMETRY%YRMP%NPSP)
!      -----------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

CALL GSTATS(1830,0)
YD_JB_STRUCT%JB_DATA%SPJB = 1.0_JPRB
ZSIQR=1.E-5_JPRB
LLINISCAL=.FALSE.

!     Energy in configuration 601 - Modification Roberto Buizza
!     - if NLANNORM=1 norm=total energy with q-term
!     - if NLANNORM=2 norm=kinetic energy
!     - if NLANNORM=3 norm=squared vorticity
!     - if NLANNORM=4 norm=squared stream-function
!     - if NLANNORM=5 norm=rotational kinetic energy
!     - if NLANNORM=6 norm=analytical function (to be coded)

!*       1.1  SCALAR PRODUCT ENERGY 3D

IF((NCONF == 131 .AND..NOT.LGUESS).OR.(&
   & NCONF == 601) .OR.&
   & ANY(SPREAD(NCONF,1,4) == (/1,401,501,801/))) THEN  
  LLINISCAL=.TRUE.
  YD_JB_STRUCT%JB_DATA%SPJB = 0.0_JPRB
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        DO JLEV=1,NFLEVL
          ILEV=MYLEVS(JLEV)
          IF(NCONF == 601) THEN
            IF(NLANNORM == 1) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=COEQTERM*ZMFACT&
               & *( (RLVTT**2)/(RCPD*SITR) )&
               & *SIDELP(ILEV)/2.0_JPRB  
            ELSEIF(NLANNORM == 2) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 3) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*SIDELP(ILEV)/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 4) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=+ZMFACT*(RLAPIN(JN)**2)*SIDELP(ILEV)/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 5) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=0.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=0.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=0.0_JPRB
            ELSEIF(NLANNORM == 6) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=1.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=1.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=1.0_JPRB
              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=1.0_JPRB
            ENDIF
          ELSE
            YD_JB_STRUCT%JB_DATA%SPJB%VOR(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
            YD_JB_STRUCT%JB_DATA%SPJB%DIV(JLEV,INM)=-ZMFACT*RLAPIN(JN)*SIDELP(ILEV)/2.0_JPRB
            YD_JB_STRUCT%JB_DATA%SPJB%T(JLEV,INM)=ZMFACT*RCPD*SIDELP(ILEV)/SITR/2.0_JPRB
            IF(NCONF == 801) THEN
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

              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=  COEQTERM*ZMFACT*ZQFACT&
               & *( (RLVTT**2)/(RCPD*SITR) )&
               & *SIDELP(ILEV)/2.0_JPRB  
            ELSE
              YD_JB_STRUCT%JB_DATA%SPJB%Q(JLEV,INM)=ZMFACT*RLVTT*SIDELP(ILEV)/ZSIQR/2.0_JPRB
            ENDIF
          ENDIF
        ENDDO
      ENDDO
    ENDDO
  ENDDO

  IF (NPSP==1) THEN
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
      DO JIR=0,MIN(1,IM)
        DO JN=IM,NSMAX
          INM=NASM0(IM)+(JN-IM)*2+JIR
          IF(NCONF == 601) THEN
            IF(NLANNORM == 1) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
            ELSEIF(NLANNORM > 1.AND.NLANNORM <= 5) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
            ELSEIF(NLANNORM == 6) THEN
              YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=1.0_JPRB
            ENDIF
          ELSE
            YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=ZMFACT*SIRPRG/SIRPRN/2.0_JPRB
          ENDIF
          IF(LFORCE) YD_JB_STRUCT%JB_DATA%SPJB%SP(INM)=0.0_JPRB
        ENDDO
      ENDDO
    ENDDO
  ENDIF

  IF( NCONF == 801 .AND. LBACKG) THEN
    NCNTVAR=2
    CALL SCALJGS (YDGEOMETRY,YD_JB_STRUCT)
    NCNTVAR=1
    YD_JB_STRUCT%JB_DATA%SPJB%Q(:,:)=COEQTERM*YD_JB_STRUCT%JB_DATA%SPJB%Q(:,:)
  ENDIF

ENDIF

!*       1.2   VORTICITY EQUATION MODEL
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

IF(ANY(SPREAD(NCONF,1,3) == (/202,422,522/))) THEN
  LLINISCAL=.TRUE.
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        YD_JB_STRUCT%JB_DATA%SPJB%VOR(1,INM)=-ZMFACT*RLAPIN(JN)/2.0_JPRB
        YD_JB_STRUCT%JB_DATA%SPJB%DIV(1,INM)=0.0_JPRB
        IF (NPSP == 1) YD_JB_STRUCT%JB_DATA%SPJB%SP(  INM)=0.0_JPRB
      ENDDO
    ENDDO
  ENDDO
ENDIF

!*       1.3   SHALLOW-WATER

IF(ANY(SPREAD(NCONF,1,3) == (/201,421,521/))) THEN
!        --- SCALAR PRODUCT ENERGY ---
  LLINISCAL=.TRUE.
  ZRGEO=REFGEO
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    ZMFACT=1.0_JPRB+REAL(MIN(1,IM),JPRB)
    DO JIR=0,MIN(1,IM)
      DO JN=IM,NSMAX
        INM=NASM0(IM)+(JN-IM)*2+JIR
        YD_JB_STRUCT%JB_DATA%SPJB%VOR(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/2.0_JPRB
        YD_JB_STRUCT%JB_DATA%SPJB%DIV(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/2.0_JPRB
        IF (NPSP == 1) THEN
          YD_JB_STRUCT%JB_DATA%SPJB%SP (  INM)= ZMFACT/2.0_JPRB
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDIF

CALL GSTATS(1830,1)

!      -----------------------------------------------------------

!*       2.05  Initialize scalar product array.
!              --------------------------------

IF (LINITCV .AND. LLINISCAL) THEN
  YDJBCTLVEC%DATA=YD_JB_STRUCT%JB_DATA%SPJB
ENDIF

!      -----------------------------------------------------------
9910 FORMAT(' >> Subroutine SUSCAL_NORMS <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
END ASSOCIATE
END ASSOCIATE
IF (LHOOK) CALL DR_HOOK('SUSCAL_NORMS',1,ZHOOK_HANDLE)
END SUBROUTINE SUSCAL_NORMS
