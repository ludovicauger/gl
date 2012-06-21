SUBROUTINE SUESCAL


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NUMP
USE YOMDYN   , ONLY : SIDELP   ,REFGEO   ,SITR     ,&
            &SIRPRG   ,SIRPRN   ,SITLAF
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS   ,LNHDYN
USE YOMCT0B  , ONLY : LECMWF
USE YOMCST   , ONLY : RCPD     ,RLVTT    ,RD       ,RG
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M   ,RLEPINM  ,NESM0    ,NPME     ,RLEPDIM
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
            &SPT      ,SPQ      ,SPSP     ,SPOR     ,SPSVD    ,&
            &SPSPD
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT,SCALP_DV ,&
            &SCALPSQRT_DV       ,NVATOVV ,NVATOV   ,NVAFRE   ,NVAFIE,&
            &RSCALPSQRT_DV
USE YOMVAR   , ONLY : LTOVSCV
USE YOMLCZ   , ONLY : NLANNORM ,COEQTERM ,LSCALC   ,LFORCE
USE YOM_DISTRIBUTED_VECTORS
USE YOMCAIN  , ONLY : CAININ
USE YOMTVRAD , ONLY : TOVSCVX

USE YOMVAR   , ONLY : LJCDFI

#ifdef DOC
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

!     Externals.    CAININ - inverse of the Canonical injection
!     ----------
!     Reference.
!     ----------
!        Documentation of TL and AD for ALADIN

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT (based on SUSCAL)

!     Modifications.
!     --------------
!        Original : 95-07-20
!        Modified : 96-02-01 A. Horanyi, reordering of spectral arrays
!        Modified : 97-05-05 S. Issara,  3DVAR ALADIN
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 98-05-11 C. Fischer weighting factor ZMFACT
!        Modified : 98-06-15 C. Soci, phasing with CY19 of Arpege/Ifs
!     E.Andersson 98-07-06 : TOVS control variable
!        Modified : 98-09-01 C. Fischer write SCALP in FA format (601)
!        Modified : 99-05-31 C. Fischer non-hydrostatic norms
!        Modified : 99-08-02 C. Fischer Jc-DFI scalar product setup
!        Modified : 99-10-12 C. Fischer correct call to ewrtsv+new norm "3"
!        Modified : 00-05-18 C. Fischer add q-term in total energy for e601
!     Modified 01-08-30 by K. YESSAD: pruning and some other cleanings.
!        Modified : 02-03-13 C. Fischer merge ecain* into cain*
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL_B, ALLOCATABLE :: ZSCAL(:)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IESCA, IM, IN, INM, JLEV, JMLOC, JN

!     LOCAL REAL SCALARS
REAL_B :: ZMFACT, ZRGEO, ZSIQR

!      -----------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

SPA3(:,:,:)=_ONE_
SPA2(:,:)=_ONE_
SPUB(:)=_ONE_
SPVB(:)=_ONE_
IF(LTOVSCV) TOVSCVX(:,:)=_ONE_
ZSIQR=1.E-5_JPRB


!     Energy in configuration 601 - Modification Roberto Buizza
!     C. Fischer
!     - if NLANNORM=1 norm=wet (601)/dry(801) total energy
!     - if NLANNORM=2 norm=kinetic energy
!     - if NLANNORM=3 norm=squared vorticity
!     12/10/99

!*       1.1  SCALAR PRODUCT ENERGY 3D

IF((NCONF == 131.AND..NOT.LGUESS).OR.&
 &ANY(SPREAD(NCONF,1,5) == (/1,401,501,601,801/))) THEN
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      INM=NESM0(IM)+JN
      IN=INT(JN/4)
      ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
      DO JLEV=1,NFLEVG
        SPVOR(JLEV,INM)=-ZMFACT*(RLEPINM(NPME(IM)+JN/4)*SIDELP(JLEV)/_TWO_)
        SPDIV(JLEV,INM)=-ZMFACT*(RLEPINM(NPME(IM)+JN/4)*SIDELP(JLEV)/_TWO_)
        IF (LNHDYN) THEN
          SPSVD(JLEV,INM)=ZMFACT &
           &*(RD*RD*SITR*SITR*SIDELP(JLEV)*SIDELP(JLEV)&
           &/(RG*RG*SITLAF(JLEV)*SITLAF(JLEV)))*&
           &SIDELP(JLEV)/_TWO_
        ENDIF
        IF(NCONF == 601) THEN
          IF(NLANNORM == 1) THEN
            SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(JLEV)/SITR/_TWO_
            SPQ(JLEV,INM)=COEQTERM*ZMFACT &
              &*( (RLVTT**2)/(RCPD*SITR) )&
              &*SIDELP(JLEV)/_TWO_
            IF (LNHDYN) THEN
              SPSPD(JLEV,INM)=ZMFACT*(RD*RD*SITR/RCPD)*SIDELP(JLEV)/_TWO_
            ENDIF
          ELSEIF(NLANNORM == 2) THEN
            SPT(JLEV,INM)=_ZERO_
            SPQ(JLEV,INM)=_ZERO_
            IF (LNHDYN) THEN
              SPSPD(JLEV,INM)=_ZERO_
            ENDIF
          ELSEIF(NLANNORM == 3) THEN
            SPVOR(JLEV,INM)=ZMFACT*SIDELP(JLEV)/_TWO_
            SPDIV(JLEV,INM)=_ZERO_
            SPT(JLEV,INM)=_ZERO_
            SPQ(JLEV,INM)=_ZERO_
            IF (LNHDYN) THEN
              SPSVD(JLEV,INM)=_ZERO_
              SPSPD(JLEV,INM)=_ZERO_
            ENDIF
          ENDIF
        ELSEIF(NCONF == 801) THEN
          SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(JLEV)/SITR/_TWO_
          IF (LNHDYN) THEN
            SPSPD(JLEV,INM)=ZMFACT*(RD*RD*SITR/RCPD)*SIDELP(JLEV)/_TWO_
          ENDIF
          SPQ(JLEV,INM)=_ZERO_
        ELSE
          SPT(JLEV,INM)=ZMFACT*RCPD*SIDELP(JLEV)/SITR/_TWO_
          IF (LNHDYN) THEN
            SPSPD(JLEV,INM)=ZMFACT*(RD*RD*SITR/RCPD)*SIDELP(JLEV)/_TWO_
          ENDIF
          SPQ(JLEV,INM)=ZMFACT*RLVTT*SIDELP(JLEV)/ZSIQR/_TWO_
        ENDIF
      ENDDO
    ENDDO
  ENDDO
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      INM=NESM0(IM)+JN
      IN=INT(JN/4)
      ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
      IF(NCONF == 601) THEN
        IF(NLANNORM == 1) THEN
          SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/_TWO_
        ELSEIF(NLANNORM == 2 .OR. NLANNORM == 3) THEN
          SPSP(INM)=_ZERO_
        ENDIF
      ELSE
        SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/_TWO_
      ENDIF
      IF(LFORCE) SPSP(INM)=_ZERO_
    ENDDO
  ENDDO
ENDIF


IF(NCONF == 601 .AND. NLANNORM == 3) THEN
  SPUB(:)=_ZERO_
  SPVB(:)=_ZERO_
ELSEIF((NCONF == 131.AND..NOT.LGUESS).OR.&
 &ANY(SPREAD(NCONF,1,5) == (/1,401,501,601,801/))) THEN
  DO JLEV=1,NFLEVG
    SPUB(JLEV)=SIDELP(JLEV)/_TWO_
    SPVB(JLEV)=SIDELP(JLEV)/_TWO_
  ENDDO
ENDIF



!*       1.2   VORTICITY EQUATION MODEL
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

IF(ANY(SPREAD(NCONF,1,3) == (/202,422,522/)))THEN
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      INM=NESM0(IM)+JN
      IN=INT(JN/4)
      ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
      SPVOR(1,INM)=-ZMFACT*(RLEPINM(NPME(IM)+JN/4)/_TWO_)
      SPDIV(1,INM)=_ZERO_
      SPSP (  INM)=_ZERO_
    ENDDO
  ENDDO
ENDIF

!*       1.3   SHALLOW-WATER

IF(ANY(SPREAD(NCONF,1,3) == (/201,421,521/)))THEN
!        --- SCALAR PRODUCT ENERGY ---
  ZRGEO=REFGEO
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      INM=NESM0(IM)+JN
      IN=INT(JN/4)
      ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
      SPVOR(1,INM)=-ZMFACT*(RLEPINM(NPME(JN)+IM/4)*ZRGEO/_TWO_)
      SPDIV(1,INM)=-ZMFACT*(RLEPINM(NPME(JN)+IM/4)*ZRGEO/_TWO_)
      SPSP (  INM)= ZMFACT/_TWO_
    ENDDO
  ENDDO
ENDIF

!*       1.5   3-D VARIATIONAL JOB

IF(NCONF == 131.AND.LGUESS)THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations
  IF (NCNTVAR == 1) CALL ESCALJGS
!        COMPUTE INNER PRODUCT FOR JG - spectral space computations
  CALL ESCALJGS
ENDIF

!      -----------------------------------------------------------

!*       2.    Initialize scalar product array.
!              --------------------------------

ALLOCATE(ZSCAL(NVADIM))
CALL CAININ (ZSCAL)

!     Overwrite SPA3-SPA2 and SPA1 to define the inner product for the Jc
!     cost function based on the digital filter.

IF (LJCDFI) THEN
  CALL SUPREPJCDFI(NULOUT)
ENDIF

!     2.1   For nconf=801, scalp multiplied by 2 to get the gradient equal to
!           the final difference field at nstep=nstop
!           J=SCALP*(Xnstop - Xref)**2 ===> GradJ = Xnstop - Xref

IF (NCONF == 801) THEN
  ZSCAL(:)=_TWO_*ZSCAL(:)
ENDIF

!*    2.2   Check positivness.

IF(NVADIM > 0) THEN
  IF(MINVAL(ZSCAL(:)) < _ZERO_)THEN
    WRITE(UNIT=NULOUT,FMT='('' SCALP NEGATIVE '')')
    CALL ABOR1('SUESCAL')
  ENDIF
ENDIF


SCALP(:) = ZSCAL(:)
SCALPSQRT(:) = SQRT(SCALP(:))
SCALP_DV = SCALP
SCALPSQRT_DV = SCALPSQRT

WHERE (SCALPSQRT_DV%local(:) /= _ZERO_ )
  RSCALPSQRT_DV%local(:) = _ONE_ / SCALPSQRT_DV%local(:)
ELSEWHERE
  RSCALPSQRT_DV%local(:) = _ZERO_
ENDWHERE

DEALLOCATE(ZSCAL)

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
      CALL EWRTLLCZ (IESCA,SCALP)
      CLOSE(IESCA)
    ELSE

! FA Format

      WRITE(NULOUT,'('' >> Sub SUESCAL: ecriture fic FA'')')
      ALLOCATE (ZSCAL(NVADIM))
      CALL CAININ(ZSCAL)
      CALL EWRTSV(ZSCAL,NVADIM,0)
      DEALLOCATE (ZSCAL)
    ENDIF
  ENDIF
ENDIF
!      -----------------------------------------------------------
9910 FORMAT(' >> Subroutine SUESCAL <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
RETURN
END SUBROUTINE SUESCAL
