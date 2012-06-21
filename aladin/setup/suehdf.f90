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
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVG   ,NMSMAX   ,NSMAX    ,NUMP
      USE YOMDYN   , ONLY : REXPDH   ,HDIRVOR  ,HDIRDIV  ,HDIRT    ,
     &            HDIRQ    ,HDIRPD   ,HDIRVD   ,HDIRSV   ,HDIRSP   ,
     &            FRANDH   ,SLEVDH   ,RPRESCR
      USE YEMDYN   , ONLY : RDIVORE  ,RDIDIVE  ,RDITE    ,RDIQE    ,
     &            RDIPDE   ,RDIVDE   ,RDISVE   ,RDISPE
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPLM    ,NPME
      USE YOMCT0   , ONLY : LNHDYN
      USE YOMGEM   , ONLY : VP00
      USE YOMSTA   , ONLY : STPRE
      USE YOMLUN   , ONLY : NULOUT

      IMPLICIT LOGICAL(L)

!     ------------------------------------------------------------------
#include "fchdif.h"

!*       1.    INITIALIZE HORIZONTAL DIFFUSION.
!              --------------------------------


      IF(NFLEVG.EQ.1) THEN

!ocl noeval, nopreex
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JN  =0,NCPLM(IM)-1
            IN=NPME(IM)+JN
            IF (HDIRVOR.GT.1.) THEN
              RDIVORE(1,IN)=BDISPE(IM,JN)/HDIRVOR
            ELSE
              RDIVORE(1,IN)=0.
            ENDIF
            IF (HDIRDIV.GT.1.) THEN
              RDIDIVE(1,IN)=BDISPE(IM,JN)/HDIRDIV
            ELSE
              RDIDIVE(1,IN)=0.
            ENDIF
            IF (HDIRT.GT.1.) THEN
              RDITE  (1,IN)=BDISPE(IM,JN)/HDIRT
            ELSE
              RDITE  (1,IN)=0.
            ENDIF
            IF (HDIRQ.GT.1.) THEN
              RDIQE  (1,IN)=BDISPE(IM,JN)/HDIRQ
            ELSE
              RDIQE  (1,IN)=0.
            ENDIF
            IF(LNHDYN) THEN
              IF (HDIRPD.GT.1.) THEN
                RDIPDE (1,IN)=BDISPE(IM,JN)/HDIRPD
              ELSE
                RDIPDE (1,IN)=0.
              ENDIF
              IF (HDIRVD.GT.1.) THEN
                RDIVDE (1,IN)=BDISPE(IM,JN)/HDIRVD
              ELSE
                RDIVDE (1,IN)=0.
              ENDIF
            ENDIF
            IF (HDIRSV.GT.1.) THEN
              RDISVE (1,IN)=BDISPE(IM,JN)/HDIRSV
            ELSE
              RDISVE (1,IN)=0.
            ENDIF
          ENDDO
        ENDDO

      ELSE

        ZEPS=1.E-6

        ZP1DH=MAX(2.*ZEPS,SLEVDH*VP00)
        ZP1DHCR=MAX(ZEPS,RPRESCR)

        DO JLEV=1,NFLEVG

          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
!ocl noeval, nopreex
            DO JN  =0,NCPLM(IM)-1
              IN=NPME(IM)+JN

              IF(STPRE(JLEV).GE.ZP1DH) THEN
!* Low layer (below SLEVDH) :
                ZPKDH=BDISPE(IM,JN)
              ELSE
!* High layer (above SLEVDH) :
                IF(STPRE(JLEV).GE.ZP1DHCR) THEN
                   ZPKDH=BDISPE(IM,JN)*ZP1DH/STPRE(JLEV)
                ELSE
                 ZPKDH=BDISPE(IM,JN)*0.5*(VP00/ZP1DHCR+ZP1DHCR/VP00
     *               *(ZP1DH/STPRE(JLEV))*(ZP1DH/STPRE(JLEV)))
                ENDIF
              ENDIF

!*** functions:

              IF (HDIRVOR.GT.1.) THEN
                RDIVORE(JLEV,IN)=ZPKDH/HDIRVOR
              ELSE
                RDIVORE(JLEV,IN)=0.
              ENDIF
              IF (HDIRDIV.GT.1.) THEN
                RDIDIVE(JLEV,IN)=ZPKDH/HDIRDIV
              ELSE
                RDIDIVE(JLEV,IN)=0.
              ENDIF
              IF (HDIRT.GT.1.) THEN
                RDITE  (JLEV,IN)=ZPKDH/HDIRT
              ELSE
                RDITE  (JLEV,IN)=0.
              ENDIF
              IF (HDIRQ.GT.1.) THEN
                RDIQE  (JLEV,IN)=ZPKDH/HDIRQ
              ELSE
                RDIQE  (JLEV,IN)=0.
              ENDIF
              IF(LNHDYN) THEN
                IF (HDIRPD.GT.1.) THEN
                  RDIPDE (JLEV,IN)=ZPKDH/HDIRPD
                ELSE
                  RDIPDE (JLEV,IN)=0.
                ENDIF
                IF (HDIRVD.GT.1.) THEN
                  RDIVDE (JLEV,IN)=ZPKDH/HDIRVD
                ELSE
                  RDIVDE (JLEV,IN)=0.
                ENDIF
              ENDIF
              IF (HDIRSV.GT.1.) THEN
                RDISVE (JLEV,IN)=ZPKDH/HDIRSV
              ELSE
                RDISVE (JLEV,IN)=0.
              ENDIF

            ENDDO
          ENDDO
        ENDDO
      ENDIF

      IF (HDIRSP.GT.1.) THEN
        WRITE(NULOUT,*) 'SUEHDF:    ****WARNING****               '
        WRITE(NULOUT,*) 'DIFFUSING SURFACE PRESSURE IS DANGEROUS -'
        WRITE(NULOUT,*) 'IT IS BETTER TO ABORT YOUR TRIAL: IF YOU '
        WRITE(NULOUT,*) 'REALLY WISH IT, MODIFY SUEHDF ON YOUR OWN'
        WRITE(NULOUT,*) 'RISK AND DO NOT COMPLAIN ABOUT RESULTS ! '
        CALL ABOR1
      ENDIF
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
!ocl noeval, nopreex
        DO JN  =0,NCPLM(IM)-1
          IN=NPME(IM)+JN
          IF (HDIRSP.GT.1.) THEN
            RDISPE (IN)     =BDISPE(IM,JN)/HDIRSP
          ELSE
            RDISPE (IN)=0.
          ENDIF
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE SUEHDF
