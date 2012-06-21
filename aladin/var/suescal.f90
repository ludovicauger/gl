SUBROUTINE SUESCAL


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NUMP
USE YOMDYN   , ONLY : SIDELP   ,REFGEO   ,SITR     ,SIQR     ,&
            &SIRPRG   ,SIRPRN   ,SITLAF
USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS   ,LNHDYN
USE YOMCT0B  , ONLY : LECMWF
USE YOMSENS  , ONLY : NPSCAL   ,LOROCTV
USE YOMCST   , ONLY : RCPD     ,RLVTT    ,RD       ,RG
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPL4M   ,RLEPINM  ,NESM0    ,NPME     ,RLEPDIM
USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,&
            &SPT      ,SPQ      ,SPSP     ,SPOR     ,SPSVD    ,&
            &SPSPD
USE YEMSP    , ONLY : SPUB     ,SPVB
USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT, SCALP_DV,SCALPSQRT_DV
USE YOMLCZ   , ONLY : NLANNORM ,LSCALC
USE YOM_DISTRIBUTED_VECTORS
USE YEMECAIN , ONLY : ECAININ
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
!        Modified : 98-09-01 C. Fischer write SCALP in FA format (601)
!        Modified : 99-05-31 C. Fischer non-hydrostatic norms
!        Modified : 99-08-02 C. Fischer Jc-DFI scalar product setup
!     ------------------------------------------------------------------
#endif

IMPLICIT NONE

REAL_B :: ZSCAL(NVADIM)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IESCA, IM, IN, INM, JLEV, JMLOC, JN

!     LOCAL REAL SCALARS
REAL_B :: ZMFACT, ZRGEO

!      -----------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

SPA3(:,:,:)=_ONE_
SPA2(:,:)=_ONE_


!     Energy in configuration 601 - Modification Roberto Buizza
!     - if NLANNORM=1 norm=totall energy
!     - if NLANNORM=2 norm=kinetic energy
!     25/02/92

!*       1.1  SCALAR PRODUCT ENERGY 3D

IF(NCONF == 1.OR.(NCONF == 101.AND..NOT.LGUESS).OR.&
                 &(NCONF == 131.AND..NOT.LGUESS).OR.&
   &NCONF == 301.OR.NCONF == 351 &
   &.OR.NCONF == 401.OR.NCONF == 501 &
   &.OR.NCONF == 601.OR.NCONF == 801) THEN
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
            IF (LNHDYN) THEN
              SPSPD(JLEV,INM)=ZMFACT*(RD*RD*SITR/RCPD)*SIDELP(JLEV)/_TWO_
            ENDIF
          ELSEIF(NLANNORM == 2) THEN
            SPT(JLEV,INM)=_ZERO_
            IF (LNHDYN) THEN
              SPSPD(JLEV,INM)=_ZERO_
            ENDIF
          ENDIF
          SPQ(JLEV,INM)=_ZERO_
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
          SPQ(JLEV,INM)=ZMFACT*RLVTT*SIDELP(JLEV)/SIQR/_TWO_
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
        ELSEIF(NLANNORM == 2) THEN
          SPSP(INM)=_ZERO_
        ENDIF
      ELSE
        SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/_TWO_
      ENDIF
    ENDDO
  ENDDO
ENDIF


DO JLEV=1,NFLEVG
  SPUB(JLEV)=SIDELP(JLEV)/_TWO_
  SPVB(JLEV)=SIDELP(JLEV)/_TWO_
ENDDO



!*       1.2   VORTICITY EQUATION MODEL
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

IF(NCONF == 122.OR.NCONF == 202 &
  &.OR.NCONF == 322.OR.NCONF == 422.OR.NCONF == 522 &
  &.OR.NCONF == 622)THEN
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

IF(NCONF == 121.OR.NCONF == 201 &
  &.OR.NCONF == 321.OR.NCONF == 421.OR.NCONF == 521 &
  &.OR.NCONF == 621.OR.NCONF == 821)THEN
  IF(NPSCAL == 1)THEN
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
        IF(LOROCTV)THEN
          SPOR( INM)= ZMFACT/_TWO_
        ENDIF
      ENDDO
    ENDDO
  ELSEIF(NPSCAL == 2)THEN
    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
      DO JN=0,NCPL4M(IM)-1
        INM=NESM0(IM)+JN
        IN=INT(JN/4)
        ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
        SPVOR(1,INM)= ZMFACT
        SPDIV(1,INM)= ZMFACT
        SPSP (  INM)= ZMFACT
        IF(LOROCTV)THEN
          SPOR( INM)= ZMFACT
        ENDIF
      ENDDO
    ENDDO
  ENDIF
ENDIF

!*       1.4   LINEAR GRAVITY WAVE
!           (SCALAR PRODUCT ENERGY)

IF(NCONF == 123.OR.NCONF == 203 &
  &.OR.NCONF == 323.OR.NCONF == 423.OR.NCONF == 523 &
  &.OR.NCONF == 623)THEN
  ZRGEO=1.E+5_JPRB
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    DO JN=0,NCPL4M(IM)-1
      INM=NESM0(IM)+JN
      IN=INT(JN/4)
      ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
      SPDIV(1,INM)=-ZMFACT*(RLEPINM(NPME(JN)+IM/4)*ZRGEO/_TWO_)
      SPSP (  INM)= ZMFACT/_TWO_
    ENDDO
  ENDDO
ENDIF

!*       1.5   3-D VARIATIONAL JOB

IF(NCONF == 151.OR.(NCONF == 101.AND.LGUESS)&
               &.OR.(NCONF == 131.AND.LGUESS))THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations
  IF (NCNTVAR == 1.OR. NCNTVAR == 3) CALL ESCALJGS
!        COMPUTE INNER PRODUCT FOR JG - spectral space computations
  CALL ESCALJGS
ENDIF

!     1.6    Kalman filter
!            -------------

IF(NCONF/100 == 3.AND.NCONF /= 351)THEN
  SPA3(:,:,:)=_ONE_
  SPA2(:,:)=_ONE_
ENDIF

!      -----------------------------------------------------------

!*       2.    Initialize scalar product array.
!              --------------------------------


CALL ECAININ(SCALP)

!     Overwrite SPA3-SPA2 and SPA1 to define the inner product for the Jc
!     cost function based on the digital filter.

IF (LJCDFI) THEN
  CALL SUPREPJCDFI(NULOUT)
ENDIF

!     2.1   For nconf=801, scalp multiplied by 2 to get the gradient equal to
!           the final difference field at nstep=nstop
!           J=SCALP*(Xnstop - Xref)**2 ===> GradJ = Xnstop - Xref

IF (NCONF == 801) THEN
  SCALP(:)=_TWO_*SCALP(:)
ENDIF

!*    2.2   Check positivness.

IF(NVADIM > 0) THEN
  IF(MINVAL(SCALP) < _ZERO_)THEN
    WRITE(UNIT=NULOUT,FMT='('' SCALP NEGATIVE '')')
    CALL ABOR1('SUESCAL')
  ENDIF
ENDIF

!*    2.3   Precalculate SQRT of SCALP

!OCL NOALIAS
SCALPSQRT(:) = SQRT(SCALP(:))

SCALP_DV = SCALP
SCALPSQRT_DV = SCALPSQRT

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
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPL4M(IM)-1
          INM=NESM0(IM)+JN
          IN =INT(JN/4)
          ZMFACT=REAL(2**(MIN(1,IM)),JPRB)*REAL(2**(MIN(1,IN)),JPRB)
          DO JLEV=1,NFLEVG
            SPVOR(JLEV,INM)=SPVOR(JLEV,INM)&
             &*RLEPDIM(NPME(IM)+IN)&
             &*RLEPDIM(NPME(IM)+IN)*RLEPDIM(NPME(IM)+IN)
            SPDIV(JLEV,INM)=SPDIV(JLEV,INM)&
             &*RLEPDIM(NPME(IM)+IN)&
             &*RLEPDIM(NPME(IM)+IN)*RLEPDIM(NPME(IM)+IN)
          ENDDO
        ENDDO
      ENDDO
      CALL ECAININ(ZSCAL)
      CALL EWRTSV(ZSCAL,NVADIM,0)
    ENDIF
  ENDIF
ENDIF
!      -----------------------------------------------------------
9910 FORMAT(' >> Subroutine SUESCAL <<')
9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
RETURN
END SUBROUTINE SUESCAL
