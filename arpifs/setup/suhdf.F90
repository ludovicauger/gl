#ifdef RS6K
@PROCESS NOOPTIMIZE
#endif
!OCL  NOUNROLL,NOPREEX,NOEVAL
SUBROUTINE SUHDF


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NDLON    ,NFLEVL   ,NFLEVG   ,NSMAX
USE YOMGEM   , ONLY : VBH      ,VAH      ,VP00
USE YOMLUN   , ONLY : NULOUT
USE YOMCT0   , ONLY : NOPGMR   ,LNHDYN   ,LRFRIC
USE YOMCT0B  , ONLY : LECMWF
USE YOMDYN   , ONLY : RDIVOR    ,RDIDIV   ,RDITG    ,RDIQ     ,&
            &RDIO3    ,RDIPD    ,RDIVD    ,RDISV    ,RDISP    ,&
            &RCORDIT  ,RCORDIH  ,RCORDIF  ,RDUVOR   ,RDUDIV   ,&
            &RDUT     ,RDUQ     ,RDUO3    ,RDUPD    ,RDUVD    ,&
            &RDUSV    ,RDUSP    ,RKRF     ,NSREFDHU ,&
            &NSREFDH  ,REXPDH   ,HDIRVOR  ,HDIRDIV  ,HDIRT    ,&
            &HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRVD   ,HDIRSV   ,&
            &HDIRSP   ,REXPDHU  ,SLEVDHU  ,SLEVDHU2 ,HDURVOR  ,&
            &HDURDIV  ,HDURT    ,HDURQ    ,HDURO3   ,HDURPD   ,&
            &HDURVD   ,HDURSV   ,HDURSP   ,FRANDH   ,SLEVDH   ,&
            &SLEVDH2
USE YOMSTA   , ONLY : STPRE    ,RTSUR    ,RTTROP   ,RDTDZ1
USE YOMCST   , ONLY : RG       ,RD
USE YOMMP    , ONLY : MYLEVS

#ifdef DOC

!**** *SUHDF*   - Initialize horizontal diffusion

!     Purpose.
!     --------

!         COMPUTES HORIZONTAL DIFFUSION COEFFICIENTS BY USE OF SHAPE FUNCTION
!          (copied from *SUDYN* without any change)


!**   Interface.
!     ----------
!        *CALL* *SUHDF

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------
!        Called by SUDYN.

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!        G. Radnoti CNRM/GMAP MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        K. YESSAD: 08/03/1993. Additional horizontal diffusion
!                   on not stretched sphere.
!        JPH.PIEDELIEVRE: 93-03-25 : HORIZONTAL DIFFUSION
!        K. YESSAD: 17/02/1994. Different coefficients for T and q in
!                   horizontal diffusion.
!        K. YESSAD: 18/02/1994. New definition for PDISPE,PDICPE and
!                   new functions PDISPVOR,PDICPVOR.
!                   Change definition of constants HDIR(...), HDCR(...),
!                    now times.
!        K. YESSAD (APRIL 1994): Some cleaning + unified horizontal diffusion.
!        R. BUBNOVA(JANUARY 1995): Set up for non hydrostatic variables.
!        K. YESSAD (NOV 1995): 
!                  - Removal of HDC horizontal diffusion scheme.
!                  - NEXPDH changed into REXPDH.
!        M. Hortal: 96-05-16 Terms for the new thermodynamic equation
!        M. Hortal: 96-10-23 Change PDISPEL (for linear grid)
!        L. Isaksen: 96-12-12 Recoded to local level structure (NFLEVL)
!        A. Untch: 97-11-26 Diffusion for models with top at p<0.1hPa
!        C. Temperton: 98-10-12 Repair shallow-water equation model!
!        M. SZCZECH: 00-04-18 Horizontal diffusion for thermodynamic ozon
!        R. El Khatib : 01-08-07 Pruning options
!     ------------------------------------------------------------------

#endif


IMPLICIT NONE

!     ------------------------------------------------------------------

REAL_B :: PDILEV(NFLEVG)
REAL_B :: ZPRESH(0:NFLEVG)

!     LOCAL INTEGER SCALARS
INTEGER_M :: IL, ILEV, INSDH, INSDHU, ISTDV2, JL, JLEV,&
             &JLEVG, JN, KL, KMAX, KN

!     LOCAL LOGICAL SCALARS
LOGICAL :: LLGRID, LLMESO

!     LOCAL REAL SCALARS
REAL_B :: PEXPDH, ZALPHA, ZBDH, ZBDHU, ZBDHUVOR, ZBDHVOR,&
          &ZDILEV, ZEFOLD, ZEFOLV, ZENSTDF, ZEPS, ZP1DH, &
          &ZP1DHU, ZP2DH, ZP2DHU, ZPB, ZPBH, ZPKDH, &
          &ZPKDHU, ZPKDHUVOR, ZPKDHVOR, ZPRES, ZPRS, &
          &ZRFH, ZRFHH, ZRFP0, ZRFPLM, ZRFTAU, ZRFZ1, &
          &ZTB, ZTBH, ZZL

!     LOCAL REAL FUNCTIONS
REAL_B :: PDISPE
REAL_B :: PDISPEE
REAL_B :: PDISPEL
REAL_B :: PDISPEX
REAL_B :: PDISPVOR



!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS

PDISPE(KN,KMAX,PEXPDH)=( MAX ( _ZERO_ ,&
   &(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB))-FRANDH)&
    &/(_ONE_-FRANDH) ) )**PEXPDH
PDISPVOR(KN,KMAX,PEXPDH)=( MAX ( _ZERO_ ,&
 &(SQRT(MAX(_ZERO_,REAL(KN*(KN+1)-2,JPRB)/REAL(KMAX*(KMAX+1)-2,JPRB)))-FRANDH)&
    &/(_ONE_-FRANDH) ) )**PEXPDH
PDISPEL(KN,KMAX,PEXPDH,KL)=&
  &_ONE_* (MAX(_ZERO_,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 &**PEXPDH      *(PDILEV(KL)-_ONE_)+&
  &_ZERO_*(MAX(_ZERO_,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 &**(PEXPDH*3/2)*(PDILEV(KL)-_ONE_)+&
  &_ONE_*(MAX(_ZERO_,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 &**(PEXPDH    )
PDISPEE(KN,KMAX,PEXPDH,KL)=&
  &_ONE_* (MAX(_ZERO_,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 &**PEXPDH      *(PDILEV(KL)-_ONE_)+&
  &_ZERO_*(MAX(_ZERO_,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
 &**(PEXPDH*3/2)*(PDILEV(KL)-_ONE_)
PDISPEX(KN,KMAX,PEXPDH,KL)=&
  &5._JPRB* (MAX(_ZERO_,(SQRT(REAL(KN*(KN+1),JPRB)/REAL(KMAX*(KMAX+1),JPRB)))))&
  &**2*MAX(9._JPRB-KL,_ZERO_)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

IF (LECMWF) THEN
  IF(NFLEVG == 19) THEN
    ZENSTDF=2._JPRB
    ISTDV2=6
  ELSE
    ZENSTDF=1.3_JPRB
    ISTDV2=MIN(9,NFLEVG)
!         ZENSTDF=SQRT(2.)
!         ISTDV2=MIN(10,NFLEVG)
  ENDIF
  LLMESO=_HALF_*VAH(1) <= 10.5_JPRB
  IF(LLMESO) THEN
    WRITE(NULOUT,*) ' SUHDF: ',' PDILEV COMPUTED AS FUNCTION OF PRESSURE: '
! FOR MODELS WITH TOP ABOVE 0.105hPa PDILEV INCREASES LINEARLY 
! IN LOG10(PRESSURE) FROM 1. AT 10hPa TO 16. AT 0.1hPa.
    ZPRESH(0)=VAH(0)+VBH(0)*VP00
    DO JLEV=1,NFLEVG
      ZPRESH(JLEV)=VAH(JLEV)+VBH(JLEV)*VP00
      ZPRES=_HALF_*(ZPRESH(JLEV)+ZPRESH(JLEV-1))
      ZDILEV=_ONE_+7.5_JPRB*(3._JPRB-LOG10(ZPRES))
      PDILEV(JLEV)=MIN(16._JPRB,MAX(_ONE_,ZDILEV))
    ENDDO
    WRITE(NULOUT,'(A/(5E24.14))') ' PDILEV: ',(PDILEV(JLEV),JLEV=1,NFLEVG)
  ELSE
    DO JLEV=1,NFLEVG
      PDILEV(JLEV)=MIN(16._JPRB,ZENSTDF**MAX(0,ISTDV2-JLEV))
    ENDDO
  ENDIF
ELSE
  LLMESO=.FALSE.
  DO JLEV=1,NFLEVG
    PDILEV(JLEV)=_ONE_
  ENDDO
ENDIF

!     ------------------------------------------------------------------

!*       2.    UNIFIED HORIZONTAL DIFFUSION.
!              -----------------------------


LLGRID=NSMAX > (NDLON+3)/3
WRITE(NULOUT,*) ' SUHDF, LLGRID=',LLGRID,' NSMAX=',NSMAX,' NDLON=',NDLON
WAVE_LOOP : DO JN=0,NSMAX

  IF(LECMWF) THEN

    LEVEL_LOOP1 : DO JLEV=1,NFLEVL
      ILEV=MYLEVS(JLEV)
      IF (NFLEVG > 1) THEN
        IF(HDIRVOR > _ONE_) THEN
          RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
        ELSE
          RDIVOR(JLEV,JN)=_ZERO_
        ENDIF
        IF(HDIRDIV > _ONE_) THEN
          IF(LLMESO.AND.(NSMAX > 200)) THEN
            RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+&
             &PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
          ELSE
            RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)/HDIRDIV
          ENDIF
        ELSE
          IF(LLMESO.AND.(NSMAX > 200)) THEN
            RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+&
             &PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRVOR
          ELSE
            RDIDIV(JLEV,JN)=PDISPEE(JN,NSMAX,REXPDH,ILEV)/HDIRVOR
          ENDIF
        ENDIF
        IF(HDIRQ  > _ONE_) THEN
          RDIQ  (JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRQ
        ELSE
          RDIQ  (JLEV,JN)=_ZERO_
        ENDIF
        IF(HDIRO3 > _ONE_) THEN
          RDIO3  (JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRO3
        ELSE
          RDIO3 (JLEV,JN)=_ZERO_
        ENDIF
        IF(HDIRSV > _ONE_) THEN
          RDISV (JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRSV
        ELSE
          RDISV (JLEV,JN)=_ZERO_
        ENDIF
        IF(LNHDYN) THEN
          IF(HDIRPD > _ONE_) THEN
            RDIPD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRPD
          ELSE
            RDIPD(JLEV,JN)=_ZERO_
          ENDIF
          IF(HDIRVD > _ONE_) THEN
            RDIVD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRVD
          ELSE
            RDIVD(JLEV,JN)=_ZERO_
          ENDIF
        ENDIF
      ELSE
! Code for shallow-water equations:
        IF(HDIRVOR > _ONE_) THEN
          RDIVOR(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRVOR
        ELSE
          RDIVOR(JLEV,JN)=_ZERO_
        ENDIF
        IF(HDIRDIV > _ONE_) THEN
          RDIDIV(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)/HDIRDIV
        ELSE
          RDIDIV(JLEV,JN)=_ZERO_
        ENDIF
! end of code for shallow-water equations
      ENDIF
    ENDDO LEVEL_LOOP1

    DO JLEVG=1,NFLEVG
      IF(HDIRT  > _ONE_) THEN
        RDITG (JLEVG,JN)=PDISPEL(JN,NSMAX,REXPDH,JLEVG)/HDIRT
      ELSE
        RDITG(JLEVG,JN)=PDISPEE(JN,NSMAX,REXPDH,JLEVG)/HDIRVOR
      ENDIF
    ENDDO

    IF (NOPGMR == 2) THEN

      LEVEL_LOOP2 : DO JLEV=1,NFLEVL
        ILEV=MYLEVS(JLEV)
        IF(HDURVOR > _ONE_) THEN
          RDUVOR(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURVOR
        ELSE
          RDUVOR(JLEV,JN)=_ZERO_
        ENDIF
        IF(HDURDIV > _ONE_) THEN
          RDUDIV(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURDIV
        ELSE
          RDUDIV(JLEV,JN)=_ZERO_
        ENDIF
        IF(HDURT  > _ONE_) THEN
          RDUT(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURT
        ELSE
          RDUT(JLEV,JN)=_ZERO_
        ENDIF
        IF(HDURQ  > _ONE_) THEN
          RDUQ(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURQ
        ELSE
          RDUQ(JLEV,JN)=_ZERO_
        ENDIF
        IF(HDURO3 > _ONE_) THEN
          RDUO3(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURO3
        ELSE
          RDUO3(JLEV,JN)=_ZERO_
        ENDIF
        IF(HDURSV > _ONE_) THEN
          RDUSV(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURSV
        ELSE
          RDUSV(JLEV,JN)=_ZERO_
        ENDIF
        IF(LNHDYN) THEN
          IF(HDURPD > _ONE_) THEN
            RDUPD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURPD
          ELSE
            RDUPD(JLEV,JN)=_ZERO_
          ENDIF
          IF(HDURVD > _ONE_) THEN
            RDUVD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURVD
          ELSE
            RDUVD(JLEV,JN)=_ZERO_
          ENDIF
        ENDIF
      ENDDO LEVEL_LOOP2

    ENDIF

  ELSE

    LEVEL_LOOP3 : DO JLEV=1,NFLEVL

!           All "RDI..." and "RDU..." arrays dimensioned with NFLEVL.

      ILEV=MYLEVS(JLEV)
      IF (NFLEVG > 1) THEN

        ZEPS=1.E-6_JPRB

        ZP1DH=MAX(_TWO_*ZEPS,SLEVDH*VP00)
        ZP2DH=MIN(MAX(ZEPS,SLEVDH2*VP00),ZP1DH-ZEPS)
        INSDH=MIN(NSREFDH,NSMAX)
        IF(STPRE(ILEV) >= ZP1DH) THEN
!               LOW LAYER (BELOW SLEVDH) :
!               THE DIFFUSION COEFFICIENT IS A(JN)
!               AND THE TRUNCATION IS NSMAX
          ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)
        ELSEIF(STPRE(ILEV) >= ZP2DH) THEN
!               MEDIUM LAYER :
!               THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
          ZBDHVOR=ZP2DH*ZP1DH*&
           &(PDISPVOR(JN,INSDH,REXPDH)-PDISPVOR(JN,NSMAX,REXPDH))&
           &/MAX(ZEPS,ZP1DH*PDISPVOR(JN,INSDH,REXPDH)&
           &-ZP2DH*PDISPVOR(JN,NSMAX,REXPDH))
          ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)*(ZP1DH-ZBDHVOR)&
           &/(STPRE(ILEV)-ZBDHVOR)
          ZBDH=ZP2DH*ZP1DH*&
           &(PDISPE(JN,INSDH,REXPDH)-PDISPE(JN,NSMAX,REXPDH))/&
           &MAX(ZEPS,ZP1DH*PDISPE(JN,INSDH,REXPDH)&
           &-ZP2DH*PDISPE(JN,NSMAX,REXPDH))
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)*(ZP1DH-ZBDH)/(STPRE(ILEV)-ZBDH)
        ELSE
!               HIGH LAYER (ABOVE SLEVDH2) :
!               THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!               AND THE TRUNCATION IS MIN(NSMAX,NSREFDH)
          ZPKDHVOR=PDISPVOR(JN,INSDH,REXPDH)*ZP1DH/STPRE(ILEV)
          ZPKDH=PDISPE(JN,INSDH,REXPDH)*ZP1DH/STPRE(ILEV)
        ENDIF

        IF (NOPGMR == 2) THEN
          ZP1DHU=MAX(_TWO_*ZEPS,SLEVDHU*VP00)
          ZP2DHU=MIN(MAX(ZEPS,SLEVDHU2*VP00),ZP1DHU-ZEPS)
          INSDHU=MIN(NSREFDHU,NSMAX)
          IF(STPRE(ILEV) >= ZP1DHU) THEN
!                 LOW LAYER (BELOW SLEVDHU) :
!                 THE DIFFUSION COEFFICIENT IS A(JN)
!                 AND THE TRUNCATION IS NSMAX
            ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)
            ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)
          ELSEIF(STPRE(ILEV) >= ZP2DHU) THEN
!                 MEDIUM LAYER :
!                 THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
            ZBDHUVOR=ZP2DHU*ZP1DHU* (PDISPVOR(JN,INSDHU,REXPDHU)&
             &-PDISPVOR(JN,NSMAX,REXPDHU))&
             &/MAX(ZEPS,ZP1DHU*PDISPVOR(JN,INSDHU,REXPDHU)&
             &-ZP2DHU*PDISPVOR(JN,NSMAX,REXPDHU))
            ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)*&
             &(ZP1DHU-ZBDHUVOR)/(STPRE(ILEV)-ZBDHUVOR)
            ZBDHU=ZP2DHU*ZP1DHU* (PDISPE(JN,INSDHU,REXPDHU)&
             &-PDISPE(JN,NSMAX,REXPDHU))/&
             &MAX(ZEPS,ZP1DHU*PDISPE(JN,INSDHU,REXPDHU)&
             &-ZP2DHU*PDISPE(JN,NSMAX,REXPDHU))
            ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)*(ZP1DHU-ZBDHU)/&
             &(STPRE(ILEV)-ZBDHU)
          ELSE
!                 HIGH LAYER (ABOVE SLEVDHU2) :
!                 THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!                 AND THE TRUNCATION IS MIN(NSMAX,NSREFDHU)
            ZPKDHUVOR=PDISPVOR(JN,INSDHU,REXPDHU)*ZP1DHU/STPRE(ILEV)
            ZPKDHU=PDISPE(JN,INSDHU,REXPDHU)*ZP1DHU/STPRE(ILEV)
          ENDIF
        ENDIF

      ELSE
        ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)
        ZPKDH=PDISPE(JN,NSMAX,REXPDH)
        IF (NOPGMR == 2) THEN
          ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)
          ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)
        ENDIF
      ENDIF

      IF (HDIRVOR > _ONE_) THEN
        RDIVOR(JLEV,JN)=ZPKDHVOR/HDIRVOR
      ELSE
        RDIVOR(JLEV,JN)=_ZERO_
      ENDIF
      IF (HDIRDIV > _ONE_) THEN
        RDIDIV(JLEV,JN)=ZPKDH/HDIRDIV
      ELSE
        RDIDIV(JLEV,JN)=_ZERO_
      ENDIF
      IF (HDIRQ > _ONE_) THEN
        RDIQ  (JLEV,JN)=ZPKDH/HDIRQ
      ELSE
        RDIQ  (JLEV,JN)=_ZERO_
      ENDIF
      IF (HDIRO3 > _ONE_) THEN
        RDIO3 (JLEV,JN)=ZPKDH/HDIRO3
      ELSE
        RDIO3 (JLEV,JN)=_ZERO_
      ENDIF
      IF (HDIRSV > _ONE_) THEN
        RDISV (JLEV,JN)=ZPKDH/HDIRSV
      ELSE
        RDISV (JLEV,JN)=_ZERO_
      ENDIF

      IF(LNHDYN) THEN
        IF (HDIRPD > _ONE_) THEN
          RDIPD (JLEV,JN)=ZPKDH/HDIRPD
        ELSE
          RDIPD (JLEV,JN)=_ZERO_
        ENDIF
        IF (HDIRVD > _ONE_) THEN
          RDIVD (JLEV,JN)=ZPKDH/HDIRVD
        ELSE
          RDIVD (JLEV,JN)=_ZERO_
        ENDIF
      ENDIF

      IF (NOPGMR == 2) THEN

        IF (HDURVOR > _ONE_) THEN
          RDUVOR(JLEV,JN)=ZPKDHUVOR/HDURVOR
        ELSE
          RDUVOR(JLEV,JN)=_ZERO_
        ENDIF
        IF (HDURDIV > _ONE_) THEN
          RDUDIV(JLEV,JN)=ZPKDHU/HDURDIV
        ELSE
          RDUDIV(JLEV,JN)=_ZERO_
        ENDIF
        IF (HDURT > _ONE_) THEN
          RDUT  (JLEV,JN)=ZPKDHU/HDURT
        ELSE
          RDUT  (JLEV,JN)=_ZERO_
        ENDIF
        IF (HDURQ > _ONE_) THEN
          RDUQ  (JLEV,JN)=ZPKDHU/HDURQ
        ELSE
          RDUQ  (JLEV,JN)=_ZERO_
        ENDIF
        IF (HDURO3 > _ONE_) THEN
          RDUO3 (JLEV,JN)=ZPKDHU/HDURO3
        ELSE
          RDUO3 (JLEV,JN)=_ZERO_
        ENDIF
        IF (HDURSV > _ONE_) THEN
          RDUSV (JLEV,JN)=ZPKDHU/HDURSV
        ELSE
          RDUSV (JLEV,JN)=_ZERO_
        ENDIF
        IF(LNHDYN) THEN
          IF (HDURPD > _ONE_) THEN
            RDUPD (JLEV,JN)=ZPKDHU/HDURPD
          ELSE
            RDUPD (JLEV,JN)=_ZERO_
          ENDIF
          IF (HDURVD > _ONE_) THEN
            RDUVD (JLEV,JN)=ZPKDHU/HDURVD
          ELSE
            RDUVD (JLEV,JN)=_ZERO_
          ENDIF
        ENDIF

      ENDIF
    ENDDO LEVEL_LOOP3

    LEVEL_LOOP4 : DO JLEVG=1,NFLEVG

!           All "RDI..." and "RDU..." arrays dimensioned with NFLEVG.

      IF (NFLEVG > 1) THEN

        ZEPS=1.E-6_JPRB

        ZP1DH=MAX(_TWO_*ZEPS,SLEVDH*VP00)
        ZP2DH=MIN(MAX(ZEPS,SLEVDH2*VP00),ZP1DH-ZEPS)
        INSDH=MIN(NSREFDH,NSMAX)
        IF(STPRE(JLEVG) >= ZP1DH) THEN
!               LOW LAYER (BELOW SLEVDH) :
!               THE DIFFUSION COEFFICIENT IS A(JN)
!               AND THE TRUNCATION IS NSMAX
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)
        ELSEIF(STPRE(JLEVG) >= ZP2DH) THEN
!               MEDIUM LAYER :
!               THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
          ZBDH=ZP2DH*ZP1DH*&
           &(PDISPE(JN,INSDH,REXPDH)-PDISPE(JN,NSMAX,REXPDH))/&
           &MAX(ZEPS,ZP1DH*PDISPE(JN,INSDH,REXPDH)&
           &-ZP2DH*PDISPE(JN,NSMAX,REXPDH))
          ZPKDH=PDISPE(JN,NSMAX,REXPDH)*(ZP1DH-ZBDH)/(STPRE(JLEVG)-ZBDH)
        ELSE
!               HIGH LAYER (ABOVE SLEVDH2) :
!               THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!               AND THE TRUNCATION IS MIN(NSMAX,NSREFDH)
          ZPKDH=PDISPE(JN,INSDH,REXPDH)*ZP1DH/STPRE(JLEVG)
        ENDIF

      ELSE
        ZPKDH=PDISPE(JN,NSMAX,REXPDH)
      ENDIF

      IF (HDIRT > _ONE_) THEN
        RDITG  (JLEVG,JN)=ZPKDH/HDIRT
      ELSE
        RDITG  (JLEVG,JN)=_ZERO_
      ENDIF

    ENDDO LEVEL_LOOP4

  ENDIF

  IF (HDIRSP > _ONE_) THEN
    RDISP(JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRSP
  ELSE
    RDISP(JN)=_ZERO_
  ENDIF

  IF (NOPGMR == 2) THEN

    IF (HDURSP > _ONE_) THEN
      RDUSP(JN)=PDISPE(JN,NSMAX,REXPDHU)/HDURSP
    ELSE
      RDUSP(JN)=_ZERO_
    ENDIF

  ENDIF

ENDDO WAVE_LOOP

IF(LECMWF) THEN
  DO JL=NFLEVL,1,-1
    IL=MYLEVS(JL)
    IF (IL <= ISTDV2) THEN
      IF(RDIVOR(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLV=_ONE_/RDIVOR(JL,NSMAX)/3600._JPRB
      ELSE
        ZEFOLV=0._JPRB
      ENDIF
      IF(RDIDIV(JL,NSMAX) > 1E-7_JPRB) THEN
        ZEFOLD=_ONE_/RDIDIV(JL,NSMAX)/3600._JPRB
      ELSE
        ZEFOLD=0._JPRB
      ENDIF
      WRITE(NULOUT,*) '  E-FOLDING TIME FOR VORTICITY=',ZEFOLV,&
       &' HOURS AT LEVEL ',IL
      WRITE(NULOUT,*) '    FOR DIVERGENCE=',ZEFOLD
    ENDIF
  ENDDO
ENDIF

IF (NFLEVG > 1) THEN
  ZALPHA=-RDTDZ1*RD/RG
  RCORDIH(0)=0._JPRB
  DO JLEV=1,NFLEVG
    ZPB=_HALF_*(VAH(JLEV)+VAH(JLEV-1)+(VBH(JLEV)+VBH(JLEV-1))*VP00)
    ZPBH=VAH(JLEV)+VBH(JLEV)*VP00
    ZTB=RTSUR*(ZPB/VP00)**ZALPHA
    ZTBH=RTSUR*(ZPBH/VP00)**ZALPHA
    RCORDIF(JLEV)=_HALF_*(VBH(JLEV)+VBH(JLEV-1))*ZALPHA*ZTB*VP00/ZPB
    RCORDIH(JLEV)=VBH(JLEV)*ZALPHA*ZTBH*VP00/ZPBH
    IF (ZTB > RTTROP) THEN
      ZZL=_HALF_*(VBH(JLEV)+VBH(JLEV-1))*ZALPHA*ZTB*VP00/ZPB
    ELSE
      ZZL=0._JPRB
    ENDIF
    RCORDIT(JLEV)=ZZL
  ENDDO
ELSE
  RCORDIT(1)=1._JPRB
ENDIF

!     ------------------------------------------------------------------

!*       3.    RAYLEIGH FRICTION
!              -----------------

IF(LRFRIC) THEN
  ZRFHH=7._JPRB
  ZRFP0=1.e+5_JPRB
  ZRFZ1=61._JPRB
  ZRFH =7.7_JPRB
  ZRFTAU=3._JPRB*86400._JPRB

! Rayleigh friction only for p < 9.9hPa!
  ZRFPLM=990._JPRB

  RKRF(:)=_ZERO_
  IF(_HALF_*VAH(1) < ZRFPLM) THEN
    ZPRESH(0)=VAH(0)+VBH(0)*VP00
    DO JLEV=1,NFLEVG
      ZPRESH(JLEV)=VAH(JLEV)+VBH(JLEV)*VP00
      ZPRS=_HALF_*(ZPRESH(JLEV)+ZPRESH(JLEV-1))
      IF(ZPRS < ZRFPLM) then
        RKRF(JLEV)=(_ONE_-TANH((ZRFZ1-ZRFHH*LOG(ZRFP0/ZPRS))/ZRFH))/ZRFTAU
      ENDIF
    ENDDO
  ELSE
    LRFRIC=.FALSE.
    WRITE(UNIT=NULOUT,FMT='('' NO RAYLEIGH FRICTION APPLIED ''&
     &,''BECAUSE THE TOP OF THE MODEL IS BELOW '',F4.2 &
     &,''hPa. LRFRIC SET TO FALSE!'')')  ZRFPLM/100._JPRB
  ENDIF
  WRITE(NULOUT,*) ' RAYLEIGH FRICTION: RKRF(JLEV)'
  WRITE(NULOUT,'(5E24.14)')  (RKRF(JLEV),JLEV=1,NFLEVG)
ENDIF

RETURN
END SUBROUTINE SUHDF
