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
!        M.Hamrud      01-Oct-2003 CY28 Cleaning
!     ------------------------------------------------------------------

USE PARKIND1  ,ONLY : JPIM     ,JPRB
USE YOMHOOK   ,ONLY : LHOOK,   DR_HOOK

USE YOMDIM   , ONLY : NFLEVG   ,NMSMAX   ,NSMAX    ,NUMP
USE YOMDYNA  , ONLY : LSLHD
USE YOMDYN   , ONLY : REXPDH   ,HDIRVOR  ,HDIRDIV  ,HDIRT    ,&
 & HDIRQ    ,HDIRO3   ,HDIRPD   ,HDIRVD   ,HDIRSP   ,&
 & FRANDH   ,SLEVDH   ,&
 & HHDDIV   ,HHDVOR   ,HHDT     ,HHDQ     ,HHDO3    ,&
 & HHDPD    ,HHDVD    ,REXPDHT  ,VPSHDOT  
USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    , RDIEGFL    ,&
 & RDIPDE   ,RDIVDE   ,RDISPE  
USE YOMLAP   , ONLY : MYMS
USE YEMLAP   , ONLY : NCPLM    ,NPME
USE YOMCT0   , ONLY : LNHDYN
USE YOMGEM   , ONLY : VP00
USE YOMSTA   , ONLY : STPRE
USE YOMLUN   , ONLY : NULOUT
USE YOM_YGFL , ONLY :      YQ       ,YO3

IMPLICIT NONE

!     ------------------------------------------------------------------

INTEGER(KIND=JPIM) :: IM, IN, JLEV, JMLOC, JN

REAL(KIND=JPRB) :: ZEPS, ZP1DH, ZP1DHCR, ZPKDH, ZPRESCR, &
 & ZREXPDH, ZHHDDIV, ZHHDVOR, ZHHDT, ZHHDQ, &
 & ZHHDO3, ZHHDPD, ZHHDVD, ZMIXA  
REAL(KIND=JPRB) :: ZHOOK_HANDLE

#include "abor1.intfb.h"

!     ------------------------------------------------------------------

! * FUNCTIONS:
#include "fchdif.h"

!     ------------------------------------------------------------------

!*       1.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHDF',0,ZHOOK_HANDLE)
IF(ALLOCATED(RDIEGFL)) RDIEGFL(:,:,:) = 0.0_JPRB

IF(NFLEVG == 1) THEN

!ocl noeval, nopreex
  DO JMLOC=1,NUMP
    IM=MYMS(JMLOC)
    #ifdef SX4
!cdir NOVECTOR
    #endif
    DO JN  =0,NCPLM(IM)-1
      IN=NPME(IM)+JN
      IF (HDIRVOR > 1.0_JPRB) THEN
        RDIVORE(1,IN)=BDISPE(IM,JN)/HDIRVOR
      ELSE
        RDIVORE(1,IN)=0.0_JPRB
      ENDIF
      IF (HDIRDIV > 1.0_JPRB) THEN
        RDIDIVE(1,IN)=BDISPE(IM,JN)/HDIRDIV
      ELSE
        RDIDIVE(1,IN)=0.0_JPRB
      ENDIF
      IF (HDIRT > 1.0_JPRB) THEN
        RDITE  (1,IN)=BDISPE(IM,JN)/HDIRT
      ELSE
        RDITE  (1,IN)=0.0_JPRB
      ENDIF
      IF (YQ%LSP) THEN
        IF(HDIRQ  > 1.0_JPRB) THEN
          RDIEGFL (1,IN,YQ%MPSP)=BDISPE(IM,JN)/HDIRQ
        ELSE
          RDIEGFL (1,IN,YQ%MPSP)=0.0_JPRB
        ENDIF
      ENDIF
      IF (YO3%LSP) THEN
        IF(HDIRO3 > 1.0_JPRB) THEN
          RDIEGFL(1,IN,YO3%MPSP)=BDISPE(IM,JN)/HDIRO3
        ELSE
          RDIEGFL(1,IN,YO3%MPSP)=0.0_JPRB
        ENDIF
      ENDIF
      IF(LNHDYN) THEN
        IF (HDIRPD > 1.0_JPRB) THEN
          RDIPDE (1,IN)=BDISPE(IM,JN)/HDIRPD
        ELSE
          RDIPDE (1,IN)=0.0_JPRB
        ENDIF
        IF (HDIRVD > 1.0_JPRB) THEN
          RDIVDE (1,IN)=BDISPE(IM,JN)/HDIRVD
        ELSE
          RDIVDE (1,IN)=0.0_JPRB
        ENDIF
      ENDIF
    ENDDO
  ENDDO

ELSE

  ZEPS=1.E-6_JPRB

  ZP1DH=MAX(2.0_JPRB*ZEPS,SLEVDH*VP00)
  ZPRESCR=0.0_JPRB
  ZP1DHCR=MAX(ZEPS,ZPRESCR)

  DO JLEV=1,NFLEVG

    IF (LSLHD) THEN
      ZMIXA=PMIX(JLEV)
      ZREXPDH =ZMIXA*REXPDH+(1.0_JPRB-ZMIXA)*REXPDHT
      ZHHDDIV =ZMIXA       +(1.0_JPRB-ZMIXA)*HHDDIV
      ZHHDVOR =ZMIXA       +(1.0_JPRB-ZMIXA)*HHDVOR
      ZHHDT   =ZMIXA       +(1.0_JPRB-ZMIXA)*HHDT
      ZHHDQ   =ZMIXA       +(1.0_JPRB-ZMIXA)*HHDQ
      ZHHDO3  =ZMIXA       +(1.0_JPRB-ZMIXA)*HHDO3
      IF(LNHDYN) THEN
        ZHHDPD=ZMIXA       +(1.0_JPRB-ZMIXA)*HHDPD
        ZHHDVD=ZMIXA       +(1.0_JPRB-ZMIXA)*HHDVD
      ENDIF
    ELSE
      ZREXPDH =REXPDH
      ZHHDDIV =1.0_JPRB
      ZHHDVOR =1.0_JPRB
      ZHHDT   =1.0_JPRB
      ZHHDQ   =1.0_JPRB
      ZHHDO3  =1.0_JPRB
      IF(LNHDYN) THEN
        ZHHDPD=1.0_JPRB
        ZHHDVD=1.0_JPRB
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

          IF (HDIRVOR > 1.0_JPRB) THEN
            RDIVORE(JLEV,IN)=ZPKDH/HDIRVOR
          ELSE
            RDIVORE(JLEV,IN)=0.0_JPRB
          ENDIF
          IF (HDIRDIV > 1.0_JPRB) THEN
            RDIDIVE(JLEV,IN)=ZPKDH/HDIRDIV
          ELSE
            RDIDIVE(JLEV,IN)=0.0_JPRB
          ENDIF
          IF (HDIRT > 1.0_JPRB) THEN
            RDITE  (JLEV,IN)=ZPKDH/HDIRT
          ELSE
            RDITE  (JLEV,IN)=0.0_JPRB
          ENDIF
          IF (YQ%LSP) THEN
            IF(HDIRQ  > 1.0_JPRB) THEN
              RDIEGFL(JLEV,IN,YQ%MPSP)=ZPKDH/HDIRQ
            ELSE
              RDIEGFL(JLEV,IN,YQ%MPSP)=0.0_JPRB
            ENDIF
          ENDIF
          IF (YO3%LSP) THEN
            IF(HDIRO3 > 1.0_JPRB) THEN
              RDIEGFL(JLEV,IN,YO3%MPSP)=ZPKDH/HDIRO3
            ELSE
              RDIEGFL(JLEV,IN,YO3%MPSP)=0.0_JPRB 
            ENDIF
          ENDIF
          IF(LNHDYN) THEN
            IF (HDIRPD > 1.0_JPRB) THEN
              RDIPDE (JLEV,IN)=ZPKDH/HDIRPD
            ELSE
              RDIPDE (JLEV,IN)=0.0_JPRB
            ENDIF
            IF (HDIRVD > 1.0_JPRB) THEN
              RDIVDE (JLEV,IN)=ZPKDH/HDIRVD
            ELSE
              RDIVDE (JLEV,IN)=0.0_JPRB
            ENDIF
          ENDIF

        ELSE

          !* High layer (above SLEVDH) :
          IF(STPRE(JLEV) >= ZP1DHCR) THEN
            ZPKDH=BDISPE(IM,JN)*ZP1DH/STPRE(JLEV)
          ELSE
            ZPKDH=BDISPE(IM,JN)*0.5_JPRB*(VP00/ZP1DHCR+ZP1DHCR/VP00 &
             & *(ZP1DH/STPRE(JLEV))*(ZP1DH/STPRE(JLEV)))  
          ENDIF

          IF (HDIRVOR > 1.0_JPRB) THEN
            RDIVORE(JLEV,IN)=ZPKDH*ZHHDVOR/HDIRVOR
          ELSE
            RDIVORE(JLEV,IN)=0.0_JPRB
          ENDIF
          IF (HDIRDIV > 1.0_JPRB) THEN
            RDIDIVE(JLEV,IN)=ZPKDH*ZHHDDIV/HDIRDIV
          ELSE
            RDIDIVE(JLEV,IN)=0.0_JPRB
          ENDIF
          IF (HDIRT > 1.0_JPRB) THEN
            RDITE  (JLEV,IN)=ZPKDH*ZHHDT/HDIRT
          ELSE
            RDITE  (JLEV,IN)=0.0_JPRB
          ENDIF
          IF (YQ%LSP) THEN
            IF(HDIRQ  > 1.0_JPRB) THEN
              RDIEGFL(JLEV,IN,YQ%MPSP)=ZPKDH*ZHHDQ/HDIRQ
            ELSE
              RDIEGFL(JLEV,IN,YQ%MPSP)=0.0_JPRB
            ENDIF
          ENDIF
          IF (YO3%LSP) THEN
            IF(HDIRO3 > 1.0_JPRB) THEN
              RDIEGFL(JLEV,IN,YO3%MPSP)=ZPKDH*ZHHDO3/HDIRO3
            ELSE
              RDIEGFL(JLEV,IN,YO3%MPSP)=0.0_JPRB 
            ENDIF
          ENDIF
          IF(LNHDYN) THEN
            IF (HDIRPD > 1.0_JPRB) THEN
              RDIPDE (JLEV,IN)=ZPKDH*ZHHDPD/HDIRPD
            ELSE
              RDIPDE (JLEV,IN)=0.0_JPRB
            ENDIF
            IF (HDIRVD > 1.0_JPRB) THEN
              RDIVDE (JLEV,IN)=ZPKDH*ZHHDVD/HDIRVD
            ELSE
              RDIVDE (JLEV,IN)=0.0_JPRB
            ENDIF
          ENDIF
        ENDIF
      ENDDO
    ENDDO
  ENDDO
ENDIF

IF (HDIRSP > 1.0_JPRB) THEN
  WRITE(NULOUT,*) 'SUEHDF:    ****WARNING****               '
  WRITE(NULOUT,*) 'DIFFUSING SURFACE PRESSURE IS DANGEROUS -'
  WRITE(NULOUT,*) 'IT IS BETTER TO ABORT YOUR TRIAL: IF YOU '
  WRITE(NULOUT,*) 'REALLY WISH IT, MODIFY SUEHDF ON YOUR OWN'
  WRITE(NULOUT,*) 'RISK AND DO NOT COMPLAIN ABOUT RESULTS ! '
  CALL ABOR1('SUEHDF : SOMTHING WRONG WITH SURFACE PRESSURE DIFFUSION')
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
    IF (HDIRSP > 1.0_JPRB) THEN
      RDISPE (IN)     =BDISPE(IM,JN)/HDIRSP
    ELSE
      RDISPE (IN)=0.0_JPRB
    ENDIF
  ENDDO
ENDDO

!     ------------------------------------------------------------------

IF (LHOOK) CALL DR_HOOK('SUEHDF',1,ZHOOK_HANDLE)
END SUBROUTINE SUEHDF

