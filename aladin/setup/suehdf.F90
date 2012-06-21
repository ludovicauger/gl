!option! -O nomove
SUBROUTINE SUEHDF

!**** *SUEHDF*   - Initialize horizontal diffusion for the dynamics
!                  in the Aladin geometry.
!     Purpose.
!     --------



!**   Interface.
!     ----------
!        *CALL* *SUEHDF

!        Explicit arguments :
!        --------------------


!        Implicit arguments :
!        --------------------

!     Method.
!     -------
!        See documentation

!     Externals.
!     ----------

!        None

!     Reference.
!     ----------
!        ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!        I. Ihasz CNRM/GMAP MICECO

!     Modifications.
!     --------------
!        Original     : 92-11-13
!        P. Le Moigne : 94-05-03 Change definition of constants
!                       HDIR(...), now times.
!        R. Bubnova   : 95-02-04 Consistency with ARPEGE (in vertical),
!                                NH variables and cleaning.
!        A. Horanyi   : 96-02-01 A. Horanyi, reordering of spectral arrays
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        L. Gerard & D. Banciu: 98-11-30:
!            RPRESCR additional critical level for enhanced diffusion
!        M. Szczech 01-03-15 thermodynamical ozone
!        R. El Khatib : 01-08-07 Pruning options
!        F. Vana      : 03-08-25 new vertical profile of diffusion
!        G. Radnoti    : 03-09-23 GFL introduction
!     ------------------------------------------------------------------


#include "tsmbkind.h"

USE YOMDIM   , ONLY : NFLEVG   ,NMSMAX   ,NSMAX    ,NUMP
USE YOMDYNA  , ONLY : LSLHD
USE YOMDYN   , ONLY : REXPDH   ,HDIRVOR  ,HDIRDIV  ,HDIRT    ,&
            &HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRVD   ,HDIRSP   ,&
            &FRANDH   ,SLEVDH   ,&
            &HHDDIV   ,HHDVOR   ,HHDT     ,HHDQ     ,HHDO3    ,&
            &HHDPD    ,HHDVD    ,REXPDHT  ,VPSHDOT
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    , RDIEGFL    ,&
            &RDIPDE   ,RDIVDE   ,RDISPE
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM    ,NPME
USE YOMCT0   , ONLY : LNHDYN
USE YOMGEM   , ONLY : VP00
USE YOMSTA   , ONLY : STPRE
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY : YGFL     ,YQ       ,YO3

IMPLICIT NONE

!     ------------------------------------------------------------------

! * LOCAL INTEGER SCALARS:
INTEGER_M :: IM, IN, JLEV, JMLOC, JN

! * LOCAL REAL SCALARS:
REAL_B :: ZEPS, ZP1DH, ZP1DHCR, ZPKDH, ZPRESCR, &
         &ZREXPDH, ZHHDDIV, ZHHDVOR, ZHHDT, ZHHDQ, &
         &ZHHDO3, ZHHDPD, ZHHDVD, ZMIXA

!     ------------------------------------------------------------------

! * FUNCTIONS:
#include "fchdif.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

IF(ALLOCATED(RDIEGFL)) RDIEGFL(:,:,:) = _ZERO_

IF(NFLEVG == 1) THEN

!ocl noeval, nopreex
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
#ifdef SX4
!cdir NOVECTOR
#endif
    DO JN  =0,NCPLM(IM)-1
      IN=NPME(IM)+JN
      IF (HDIRVOR > _ONE_) THEN
        RDIVORE(1,IN)=BDISPE(IM,JN)/HDIRVOR
      ELSE
        RDIVORE(1,IN)=_ZERO_
      ENDIF
      IF (HDIRDIV > _ONE_) THEN
        RDIDIVE(1,IN)=BDISPE(IM,JN)/HDIRDIV
      ELSE
        RDIDIVE(1,IN)=_ZERO_
      ENDIF
      IF (HDIRT > _ONE_) THEN
        RDITE  (1,IN)=BDISPE(IM,JN)/HDIRT
      ELSE
        RDITE  (1,IN)=_ZERO_
      ENDIF
      IF (YQ%LSP) THEN
        IF(HDIRQ  > _ONE_) THEN
          RDIEGFL (1,IN,YQ%MPSP)=BDISPE(IM,JN)/HDIRQ
        ELSE
          RDIEGFL (1,IN,YQ%MPSP)=_ZERO_
        ENDIF
      ENDIF
      IF (YO3%LSP) THEN
        IF(HDIRO3 > _ONE_) THEN
          RDIEGFL(1,IN,YO3%MPSP)=BDISPE(IM,JN)/HDIRO3
        ELSE
          RDIEGFL(1,IN,YO3%MPSP)=_ZERO_
        ENDIF
      ENDIF
      IF(LNHDYN) THEN
        IF (HDIRPD > _ONE_) THEN
          RDIPDE (1,IN)=BDISPE(IM,JN)/HDIRPD
        ELSE
          RDIPDE (1,IN)=_ZERO_
        ENDIF
        IF (HDIRVD > _ONE_) THEN
          RDIVDE (1,IN)=BDISPE(IM,JN)/HDIRVD
        ELSE
          RDIVDE (1,IN)=_ZERO_
        ENDIF
      ENDIF
    ENDDO
  ENDDO

ELSE

  ZEPS=1.E-6_JPRB

  ZP1DH=MAX(_TWO_*ZEPS,SLEVDH*VP00)
  ZPRESCR=_ZERO_
  ZP1DHCR=MAX(ZEPS,ZPRESCR)

  DO JLEV=1,NFLEVG

    IF (LSLHD) THEN
      ZMIXA=PMIX(JLEV)
      ZREXPDH =ZMIXA*REXPDH+(_ONE_-ZMIXA)*REXPDHT
      ZHHDDIV =ZMIXA       +(_ONE_-ZMIXA)*HHDDIV
      ZHHDVOR =ZMIXA       +(_ONE_-ZMIXA)*HHDVOR
      ZHHDT   =ZMIXA       +(_ONE_-ZMIXA)*HHDT
      ZHHDQ   =ZMIXA       +(_ONE_-ZMIXA)*HHDQ
      ZHHDO3  =ZMIXA       +(_ONE_-ZMIXA)*HHDO3
      IF(LNHDYN) THEN
        ZHHDPD=ZMIXA       +(_ONE_-ZMIXA)*HHDPD
        ZHHDVD=ZMIXA       +(_ONE_-ZMIXA)*HHDVD
      ENDIF
    ELSE
      ZREXPDH =REXPDH
      ZHHDDIV =_ONE_
      ZHHDVOR =_ONE_
      ZHHDT   =_ONE_
      ZHHDQ   =_ONE_
      ZHHDO3  =_ONE_
      IF(LNHDYN) THEN
        ZHHDPD=_ONE_
        ZHHDVD=_ONE_
      ENDIF
    ENDIF

    DO JMLOC=1,NUMP
      IM=MYMS(JMLOC)
#ifdef SX4
!cdir NOVECTOR
#else
!ocl noeval, nopreex
#endif
      DO JN  =0,NCPLM(IM)-1
        IN=NPME(IM)+JN

        IF(STPRE(JLEV) >= ZP1DH) THEN

          !* Low layer (below SLEVDH) :
          ZPKDH=BDISPE(IM,JN)

          IF (HDIRVOR > _ONE_) THEN
            RDIVORE(JLEV,IN)=ZPKDH/HDIRVOR
          ELSE
            RDIVORE(JLEV,IN)=_ZERO_
          ENDIF
          IF (HDIRDIV > _ONE_) THEN
            RDIDIVE(JLEV,IN)=ZPKDH/HDIRDIV
          ELSE
            RDIDIVE(JLEV,IN)=_ZERO_
          ENDIF
          IF (HDIRT > _ONE_) THEN
            RDITE  (JLEV,IN)=ZPKDH/HDIRT
          ELSE
            RDITE  (JLEV,IN)=_ZERO_
          ENDIF
          IF (YQ%LSP) THEN
            IF(HDIRQ  > _ONE_) THEN
              RDIEGFL(JLEV,IN,YQ%MPSP)=ZPKDH/HDIRQ
            ELSE
              RDIEGFL(JLEV,IN,YQ%MPSP)=_ZERO_
            ENDIF
          ENDIF
          IF (YO3%LSP) THEN
            IF(HDIRO3 > _ONE_) THEN
              RDIEGFL(JLEV,IN,YO3%MPSP)=ZPKDH/HDIRO3
            ELSE
              RDIEGFL(JLEV,IN,YO3%MPSP)=_ZERO_ 
            ENDIF
          ENDIF
          IF(LNHDYN) THEN
            IF (HDIRPD > _ONE_) THEN
              RDIPDE (JLEV,IN)=ZPKDH/HDIRPD
            ELSE
              RDIPDE (JLEV,IN)=_ZERO_
            ENDIF
            IF (HDIRVD > _ONE_) THEN
              RDIVDE (JLEV,IN)=ZPKDH/HDIRVD
            ELSE
              RDIVDE (JLEV,IN)=_ZERO_
            ENDIF
          ENDIF

        ELSE

          !* High layer (above SLEVDH) :
          IF(STPRE(JLEV) >= ZP1DHCR) THEN
            ZPKDH=BDISPE(IM,JN)*ZP1DH/STPRE(JLEV)
          ELSE
            ZPKDH=BDISPE(IM,JN)*_HALF_*(VP00/ZP1DHCR+ZP1DHCR/VP00 &
             &*(ZP1DH/STPRE(JLEV))*(ZP1DH/STPRE(JLEV)))
          ENDIF

          IF (HDIRVOR > _ONE_) THEN
            RDIVORE(JLEV,IN)=ZPKDH*ZHHDVOR/HDIRVOR
          ELSE
            RDIVORE(JLEV,IN)=_ZERO_
          ENDIF
          IF (HDIRDIV > _ONE_) THEN
            RDIDIVE(JLEV,IN)=ZPKDH*ZHHDDIV/HDIRDIV
          ELSE
            RDIDIVE(JLEV,IN)=_ZERO_
          ENDIF
          IF (HDIRT > _ONE_) THEN
            RDITE  (JLEV,IN)=ZPKDH*ZHHDT/HDIRT
          ELSE
            RDITE  (JLEV,IN)=_ZERO_
          ENDIF
          IF (YQ%LSP) THEN
            IF(HDIRQ  > _ONE_) THEN
              RDIEGFL(JLEV,IN,YQ%MPSP)=ZPKDH*ZHHDQ/HDIRQ
            ELSE
              RDIEGFL(JLEV,IN,YQ%MPSP)=_ZERO_
            ENDIF
          ENDIF
          IF (YO3%LSP) THEN
            IF(HDIRO3 > _ONE_) THEN
              RDIEGFL(JLEV,IN,YO3%MPSP)=ZPKDH*ZHHDO3/HDIRO3
            ELSE
              RDIEGFL(JLEV,IN,YO3%MPSP)=_ZERO_ 
            ENDIF
          ENDIF
          IF(LNHDYN) THEN
            IF (HDIRPD > _ONE_) THEN
              RDIPDE (JLEV,IN)=ZPKDH*ZHHDPD/HDIRPD
            ELSE
              RDIPDE (JLEV,IN)=_ZERO_
            ENDIF
            IF (HDIRVD > _ONE_) THEN
              RDIVDE (JLEV,IN)=ZPKDH*ZHHDVD/HDIRVD
            ELSE
              RDIVDE (JLEV,IN)=_ZERO_
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (HDIRSP > _ONE_) THEN
  WRITE(NULOUT,*) 'SUEHDF:    ****WARNING****               '
  WRITE(NULOUT,*) 'DIFFUSING SURFACE PRESSURE IS DANGEROUS -'
  WRITE(NULOUT,*) 'IT IS BETTER TO ABORT YOUR TRIAL: IF YOU '
  WRITE(NULOUT,*) 'REALLY WISH IT, MODIFY SUEHDF ON YOUR OWN'
  WRITE(NULOUT,*) 'RISK AND DO NOT COMPLAIN ABOUT RESULTS ! '
  CALL ABOR1
ENDIF
DO JMLOC=1,NUMP
  IM=MYMS(JMLOC)
#ifdef SX4
!cdir NOVECTOR
#else
!ocl noeval, nopreex
#endif
  DO JN  =0,NCPLM(IM)-1
    IN=NPME(IM)+JN
    IF (HDIRSP > _ONE_) THEN
      RDISPE (IN)     =BDISPE(IM,JN)/HDIRSP
    ELSE
      RDISPE (IN)=_ZERO_
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

RETURN
END SUBROUTINE SUEHDF

