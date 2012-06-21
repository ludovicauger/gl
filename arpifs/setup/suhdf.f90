!OCL  NOUNROLL,NOPREEX,NOEVAL
      SUBROUTINE SUHDF


      USE YOMDIM   , ONLY : NDLON    ,NFLEVL   ,NFLEVG   ,NSMAX
      USE YOMGEM   , ONLY : VBH      ,VAH      ,VETAF    ,VP00
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NOPGMR   ,LNHDYN   ,LRFRIC
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMDYN   , ONLY : RDIVOR   ,RDIDIV   ,RDITG    ,RDIQ     ,
     &            RDIPD    ,RDIVD    ,RDISV    ,RDISP    ,RCORDIT  ,
     &            RCORDIH  ,RCORDIF  ,RDUVOR   ,RDUDIV   ,RDUT     ,
     &            RDUQ     ,RDUPD    ,RDUVD    ,RDUSV    ,RDUSP    ,
     &            RKRF     ,NSREFDHU ,NLOSP    ,NSREFDH  ,REXPDH   ,
     &            HDIRVOR  ,HDIRDIV  ,HDIRT    ,HDIRQ    ,HDIRPD   ,
     &            HDIRVD   ,HDIRSV   ,HDIRSP   ,REXPDHU  ,SLEVDHU  ,
     &            SLEVDHU2 ,HDURVOR  ,HDURDIV  ,HDURT    ,HDURQ    ,
     &            HDURPD   ,HDURVD   ,HDURSV   ,HDURSP   ,FRANDH   ,
     &            SLEVDH   ,SLEVDH2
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
!     ------------------------------------------------------------------

#endif

      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------------

      REAL PDILEV(NFLEVG)

!*    HORIZONTAL DIFFUSION SHAPE FUNCTIONS

      PDISPE(KN,KMAX,PEXPDH)=( MAX ( 0. ,
     &   (SQRT(REAL(KN*(KN+1))/REAL(KMAX*(KMAX+1)))-FRANDH)
     &    /(1.-FRANDH) ) )**PEXPDH
      PDISPVOR(KN,KMAX,PEXPDH)=( MAX ( 0. ,
     & (SQRT(MAX(0.,REAL(KN*(KN+1)-2)/REAL(KMAX*(KMAX+1)-2)))-FRANDH)
     &    /(1.-FRANDH) ) )**PEXPDH
      PDISPEL(KN,KMAX,PEXPDH,KL)=
     &  1.* (MAX(0.,(SQRT(REAL(KN*(KN+1))/REAL(KMAX*(KMAX+1))))))
     & **PEXPDH      *(PDILEV(KL)-1.)+
     &  0.*(MAX(0.,(SQRT(REAL(KN*(KN+1))/REAL(KMAX*(KMAX+1))))))
     & **(PEXPDH*3/2)*(PDILEV(KL)-1.)+
     &  1.*(MAX(0.,(SQRT(REAL(KN*(KN+1))/REAL(KMAX*(KMAX+1))))))
     & **(PEXPDH    )
      PDISPEE(KN,KMAX,PEXPDH,KL)=
     &  1.* (MAX(0.,(SQRT(REAL(KN*(KN+1))/REAL(KMAX*(KMAX+1))))))
     & **PEXPDH      *(PDILEV(KL)-1.)+
     &  0.*(MAX(0.,(SQRT(REAL(KN*(KN+1))/REAL(KMAX*(KMAX+1))))))
     & **(PEXPDH*3/2)*(PDILEV(KL)-1.)
      PDISPEX(KN,KMAX,PEXPDH,KL)=
     &  5.* (MAX(0.,(SQRT(REAL(KN*(KN+1))/REAL(KMAX*(KMAX+1))))))
     &  **2*MAX(9.-KL,0.)

!     ------------------------------------------------------------------

!     ------------------------------------------------------------------

!*       1.    PRELIMINARY INITIALISATIONS.
!              ----------------------------

      IF (LECMWF) THEN
        IF(NFLEVG.EQ.19) THEN
          ZENSTDF=2.
          ISTDV2=6
        ELSE
          ZENSTDF=1.3
          ISTDV2=MIN(9,NFLEVG)
!         ZENSTDF=SQRT(2.)
!         ISTDV2=MIN(10,NFLEVG)
        ENDIF
        LLMESO=0.5*VAH(1).LE.10.5
        IF(LLMESO) THEN
          WRITE(NULOUT,*) ' SUHDF: ',
     &          ' PDILEV COMPUTED AS FUNCTION OF PRESSURE: ' 
! FOR MODELS WITH TOP ABOVE 0.105hPa PDILEV INCREASES LINEARLY 
! IN LOG10(PRESSURE) FROM 1. AT 10hPa TO 16. AT 0.1hPa.
          DO JLEV=1,NFLEVG
            ZDILEV=1.+7.5*(3.-LOG10(VETAF(JLEV)*VP00))
            PDILEV(JLEV)=MIN(16.,MAX(1.,ZDILEV))
          ENDDO
          WRITE(NULOUT,*) ' PDILEV: ',(PDILEV(JLEV),JLEV=1,NFLEVG)
        ELSE
          DO JLEV=1,NFLEVG
            PDILEV(JLEV)=MIN(16.,ZENSTDF**MAX(0,ISTDV2-JLEV))
          ENDDO
        ENDIF
      ELSE
        LLMESO=.FALSE.
        DO JLEV=1,NFLEVG
          PDILEV(JLEV)=1.
        ENDDO
      ENDIF

!     ------------------------------------------------------------------

!*       2.    UNIFIED HORIZONTAL DIFFUSION.
!              -----------------------------


      LLGRID=NSMAX.GT.(NDLON+3)/3
      WRITE(NULOUT,*) ' SUHDF, LLGRID=',LLGRID,' NSMAX=',NSMAX,
     &          ' NDLON=',NDLON    
      WAVE_LOOP : DO JN=0,NSMAX

        IF(LECMWF) THEN

          LEVEL_LOOP1 : DO JLEV=1,NFLEVL
            ILEV=MYLEVS(JLEV)
            IF (NFLEVG.GT.1) THEN
              IF(HDIRVOR.GT.1.) THEN
                RDIVOR(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)
     &                        /HDIRVOR
              ELSE
                RDIVOR(JLEV,JN)=0.
              ENDIF
              IF(HDIRDIV.GT.1.) THEN
                IF(LLMESO.AND.(NSMAX.GT.200)) THEN
                  RDIDIV(JLEV,JN)=(PDISPEL(JN,NSMAX,REXPDH,ILEV)+
     &                     PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRDIV
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEL(JN,NSMAX,REXPDH,ILEV)
     &                     /HDIRDIV
                ENDIF
              ELSE
                IF(LLMESO.AND.(NSMAX.GT.200)) THEN
                  RDIDIV(JLEV,JN)=(PDISPEE(JN,NSMAX,REXPDH,ILEV)+
     &                     PDISPEX(JN,NSMAX,REXPDH,ILEV))/HDIRVOR
                ELSE
                  RDIDIV(JLEV,JN)=PDISPEE(JN,NSMAX,REXPDH,ILEV)
     &                     /HDIRVOR
                ENDIF
              ENDIF
              IF(HDIRQ .GT.1.) THEN
                RDIQ  (JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)
     &                       /HDIRQ
              ELSE
                RDIQ  (JLEV,JN)=0.
              ENDIF
              IF(HDIRSV.GT.1.) THEN
                RDISV (JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)
     &                       /HDIRSV
              ELSE
                RDISV (JLEV,JN)=0.
              ENDIF
              IF(LNHDYN) THEN
                IF(HDIRPD.GT.1.) THEN
                  RDIPD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)
     &                      /HDIRPD
                ELSE
                  RDIPD(JLEV,JN)=0.
                ENDIF
                IF(HDIRVD.GT.1.) THEN
                  RDIVD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)
     &                        /HDIRVD
                ELSE
                  RDIVD(JLEV,JN)=0.
                ENDIF
              ENDIF
            ELSE
! Code for shallow-water equations:
              IF(HDIRVOR.GT.1.) THEN
                RDIVOR(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)
     &                       /HDIRVOR
              ELSE
                RDIVOR(JLEV,JN)=0.0
              ENDIF
              IF(HDIRDIV.GT.1.) THEN
                RDIDIV(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDH)
     &                       /HDIRDIV
              ELSE
                RDIDIV(JLEV,JN)=0.0
              ENDIF
! end of code for shallow-water equations
            ENDIF
          ENDDO LEVEL_LOOP1

          DO JLEVG=1,NFLEVG
            IF(HDIRT .GT.1.) THEN
              RDITG (JLEVG,JN)=PDISPEL(JN,NSMAX,REXPDH,JLEVG)
     &                         /HDIRT
            ELSE
              RDITG(JLEVG,JN)=PDISPEE(JN,NSMAX,REXPDH,JLEVG)
     &                       /HDIRVOR
            ENDIF
          ENDDO

          IF (NOPGMR.EQ.2) THEN

            LEVEL_LOOP2 : DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
              IF(HDURVOR.GT.1.) THEN
                RDUVOR(JLEV,JN)=
     &          PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURVOR
              ELSE
                RDUVOR(JLEV,JN)=0.
              ENDIF
              IF(HDURDIV.GT.1.) THEN
                RDUDIV(JLEV,JN)=
     &          PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)/HDURDIV
              ELSE
                RDUDIV(JLEV,JN)=0.
              ENDIF
              IF(HDURT .GT.1.) THEN
                RDUT(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)
     &                       /HDURT
              ELSE
                RDUT(JLEV,JN)=0.
              ENDIF
              IF(HDURQ .GT.1.) THEN
                RDUQ(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)
     &                       /HDURQ
              ELSE
                RDUQ(JLEV,JN)=0.
              ENDIF
              IF(HDURSV.GT.1.) THEN
                RDUSV(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)
     &                        /HDURSV
              ELSE
                RDUSV(JLEV,JN)=0.
              ENDIF
              IF(LNHDYN) THEN
                IF(HDURPD.GT.1.) THEN
                  RDUPD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)
     &                          /HDURPD
                ELSE
                  RDUPD(JLEV,JN)=0.
                ENDIF
                IF(HDURVD.GT.1.) THEN
                  RDUVD(JLEV,JN)=PDILEV(ILEV)*PDISPE(JN,NSMAX,REXPDHU)
     &                          /HDURVD
                ELSE
                  RDUVD(JLEV,JN)=0.
                ENDIF
              ENDIF
            ENDDO LEVEL_LOOP2

          ENDIF

        ELSE

          LEVEL_LOOP3 : DO JLEV=1,NFLEVL

!           All "RDI..." and "RDU..." arrays dimensioned with NFLEVL.

            ILEV=MYLEVS(JLEV)
            IF (NFLEVG.GT.1) THEN

              ZEPS=1.E-6

              ZP1DH=MAX(2.*ZEPS,SLEVDH*VP00)
              ZP2DH=MIN(MAX(ZEPS,SLEVDH2*VP00),ZP1DH-ZEPS)
              INSDH=MIN(NSREFDH,NSMAX)
              IF(STPRE(ILEV).GE.ZP1DH) THEN
!               LOW LAYER (BELOW SLEVDH) :
!               THE DIFFUSION COEFFICIENT IS A(JN)
!               AND THE TRUNCATION IS NSMAX
                ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)
                ZPKDH=PDISPE(JN,NSMAX,REXPDH)
              ELSEIF(STPRE(ILEV).GE.ZP2DH) THEN
!               MEDIUM LAYER :
!               THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
                ZBDHVOR=ZP2DH*ZP1DH*
     &           (PDISPVOR(JN,INSDH,REXPDH)-PDISPVOR(JN,NSMAX,REXPDH))
     &           /MAX(ZEPS,ZP1DH*PDISPVOR(JN,INSDH,REXPDH)
     &           -ZP2DH*PDISPVOR(JN,NSMAX,REXPDH))
                ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)*(ZP1DH-ZBDHVOR)
     &           /(STPRE(ILEV)-ZBDHVOR)
                ZBDH=ZP2DH*ZP1DH*
     &           (PDISPE(JN,INSDH,REXPDH)-PDISPE(JN,NSMAX,REXPDH))/
     &           MAX(ZEPS,ZP1DH*PDISPE(JN,INSDH,REXPDH)
     &           -ZP2DH*PDISPE(JN,NSMAX,REXPDH))
                ZPKDH=PDISPE(JN,NSMAX,REXPDH)*(ZP1DH-ZBDH)/
     &           (STPRE(ILEV)-ZBDH)
              ELSE
!               HIGH LAYER (ABOVE SLEVDH2) :
!               THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!               AND THE TRUNCATION IS MIN(NSMAX,NSREFDH)
                ZPKDHVOR=PDISPVOR(JN,INSDH,REXPDH)*ZP1DH/STPRE(ILEV)
                ZPKDH=PDISPE(JN,INSDH,REXPDH)*ZP1DH/STPRE(ILEV)
              ENDIF

              IF (NOPGMR.EQ.2) THEN
                ZP1DHU=MAX(2.*ZEPS,SLEVDHU*VP00)
                ZP2DHU=MIN(MAX(ZEPS,SLEVDHU2*VP00),ZP1DHU-ZEPS)
                INSDHU=MIN(NSREFDHU,NSMAX)
                IF(STPRE(ILEV).GE.ZP1DHU) THEN
!                 LOW LAYER (BELOW SLEVDHU) :
!                 THE DIFFUSION COEFFICIENT IS A(JN)
!                 AND THE TRUNCATION IS NSMAX
                  ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)
                  ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)
                ELSEIF(STPRE(ILEV).GE.ZP2DHU) THEN
!                 MEDIUM LAYER :
!                 THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
                  ZBDHUVOR=ZP2DHU*ZP1DHU* (PDISPVOR(JN,INSDHU,REXPDHU)
     &             -PDISPVOR(JN,NSMAX,REXPDHU))
     &             /MAX(ZEPS,ZP1DHU*PDISPVOR(JN,INSDHU,REXPDHU)
     &             -ZP2DHU*PDISPVOR(JN,NSMAX,REXPDHU))
                  ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)*
     &             (ZP1DHU-ZBDHUVOR)/(STPRE(ILEV)-ZBDHUVOR)
                  ZBDHU=ZP2DHU*ZP1DHU* (PDISPE(JN,INSDHU,REXPDHU)
     &              -PDISPE(JN,NSMAX,REXPDHU))/
     &              MAX(ZEPS,ZP1DHU*PDISPE(JN,INSDHU,REXPDHU)
     &              -ZP2DHU*PDISPE(JN,NSMAX,REXPDHU))
                  ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)*(ZP1DHU-ZBDHU)/
     &              (STPRE(ILEV)-ZBDHU)
                ELSE
!                 HIGH LAYER (ABOVE SLEVDHU2) :
!                 THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!                 AND THE TRUNCATION IS MIN(NSMAX,NSREFDHU)
                  ZPKDHUVOR=PDISPVOR(JN,INSDHU,REXPDHU)*ZP1DHU
     &              /STPRE(ILEV)
                  ZPKDHU=PDISPE(JN,INSDHU,REXPDHU)*ZP1DHU/STPRE(ILEV)
                ENDIF
              ENDIF

            ELSE
              ZPKDHVOR=PDISPVOR(JN,NSMAX,REXPDH)
              ZPKDH=PDISPE(JN,NSMAX,REXPDH)
              IF (NOPGMR.EQ.2) THEN
                ZPKDHUVOR=PDISPVOR(JN,NSMAX,REXPDHU)
                ZPKDHU=PDISPE(JN,NSMAX,REXPDHU)
              ENDIF
            ENDIF

            IF (HDIRVOR.GT.1.) THEN
              RDIVOR(JLEV,JN)=ZPKDHVOR/HDIRVOR
            ELSE
              RDIVOR(JLEV,JN)=0.
            ENDIF
            IF (HDIRDIV.GT.1.) THEN
              RDIDIV(JLEV,JN)=ZPKDH/HDIRDIV
            ELSE
              RDIDIV(JLEV,JN)=0.
            ENDIF
            IF (HDIRQ.GT.1.) THEN
              RDIQ  (JLEV,JN)=ZPKDH/HDIRQ
            ELSE
              RDIQ  (JLEV,JN)=0.
            ENDIF
            IF (HDIRSV.GT.1.) THEN
              RDISV (JLEV,JN)=ZPKDH/HDIRSV
            ELSE
              RDISV (JLEV,JN)=0.
            ENDIF

            IF(LNHDYN) THEN
              IF (HDIRPD.GT.1.) THEN
                RDIPD (JLEV,JN)=ZPKDH/HDIRPD
              ELSE
                RDIPD (JLEV,JN)=0.
              ENDIF
              IF (HDIRVD.GT.1.) THEN
                RDIVD (JLEV,JN)=ZPKDH/HDIRVD
              ELSE
                RDIVD (JLEV,JN)=0.
              ENDIF
            ENDIF

            IF (NOPGMR.EQ.2) THEN

              IF (HDURVOR.GT.1.) THEN
                RDUVOR(JLEV,JN)=ZPKDHUVOR/HDURVOR
              ELSE
                RDUVOR(JLEV,JN)=0.
              ENDIF
              IF (HDURDIV.GT.1.) THEN
                RDUDIV(JLEV,JN)=ZPKDHU/HDURDIV
              ELSE
                RDUDIV(JLEV,JN)=0.
              ENDIF
              IF (HDURT.GT.1.) THEN
                RDUT  (JLEV,JN)=ZPKDHU/HDURT
              ELSE
                RDUT  (JLEV,JN)=0.
              ENDIF
              IF (HDURQ.GT.1.) THEN
                RDUQ  (JLEV,JN)=ZPKDHU/HDURQ
              ELSE
                RDUQ  (JLEV,JN)=0.
              ENDIF
              IF (HDURSV.GT.1.) THEN
                RDUSV (JLEV,JN)=ZPKDHU/HDURSV
              ELSE
                RDUSV (JLEV,JN)=0.
              ENDIF
              IF(LNHDYN) THEN
                IF (HDURPD.GT.1.) THEN
                  RDUPD (JLEV,JN)=ZPKDHU/HDURPD
                ELSE
                  RDUPD (JLEV,JN)=0.
                ENDIF
                IF (HDURVD.GT.1.) THEN
                  RDUVD (JLEV,JN)=ZPKDHU/HDURVD
                ELSE
                  RDUVD (JLEV,JN)=0.
                ENDIF
              ENDIF

            ENDIF
          ENDDO LEVEL_LOOP3

          LEVEL_LOOP4 : DO JLEVG=1,NFLEVG

!           All "RDI..." and "RDU..." arrays dimensioned with NFLEVG.

            IF (NFLEVG.GT.1) THEN

              ZEPS=1.E-6

              ZP1DH=MAX(2.*ZEPS,SLEVDH*VP00)
              ZP2DH=MIN(MAX(ZEPS,SLEVDH2*VP00),ZP1DH-ZEPS)
              INSDH=MIN(NSREFDH,NSMAX)
              IF(STPRE(JLEVG).GE.ZP1DH) THEN
!               LOW LAYER (BELOW SLEVDH) :
!               THE DIFFUSION COEFFICIENT IS A(JN)
!               AND THE TRUNCATION IS NSMAX
                ZPKDH=PDISPE(JN,NSMAX,REXPDH)
              ELSEIF(STPRE(JLEVG).GE.ZP2DH) THEN
!               MEDIUM LAYER :
!               THE DIFFUSION COEFFICIENT IS A(JN)/(PRESSURE-B(JN))
                ZBDH=ZP2DH*ZP1DH*
     &           (PDISPE(JN,INSDH,REXPDH)-PDISPE(JN,NSMAX,REXPDH))/
     &           MAX(ZEPS,ZP1DH*PDISPE(JN,INSDH,REXPDH)
     &           -ZP2DH*PDISPE(JN,NSMAX,REXPDH))
                ZPKDH=PDISPE(JN,NSMAX,REXPDH)*(ZP1DH-ZBDH)/
     &           (STPRE(JLEVG)-ZBDH)
              ELSE
!               HIGH LAYER (ABOVE SLEVDH2) :
!               THE DIFFUSION COEFFICIENT IS A(JN)/PRESSURE
!               AND THE TRUNCATION IS MIN(NSMAX,NSREFDH)
                ZPKDH=PDISPE(JN,INSDH,REXPDH)*ZP1DH/STPRE(JLEVG)
              ENDIF

            ELSE
              ZPKDH=PDISPE(JN,NSMAX,REXPDH)
            ENDIF

            IF (HDIRT.GT.1.) THEN
              RDITG  (JLEVG,JN)=ZPKDH/HDIRT
            ELSE
              RDITG  (JLEVG,JN)=0.
            ENDIF

          ENDDO LEVEL_LOOP4

        ENDIF

        IF (HDIRSP.GT.1.) THEN
          RDISP(JN)=PDISPE(JN,NSMAX,REXPDH)/HDIRSP
        ELSE
          RDISP(JN)=0.
        ENDIF

        IF (NOPGMR.EQ.2) THEN

          IF (HDURSP.GT.1.) THEN
            RDUSP(JN)=PDISPE(JN,NSMAX,REXPDHU)/HDURSP
          ELSE
            RDUSP(JN)=0.
          ENDIF

        ENDIF

      ENDDO WAVE_LOOP

      IF(LECMWF) THEN
        DO JL=NFLEVL,1,-1
          IL=MYLEVS(JL)
          IF (IL.LE.ISTDV2) THEN
            IF(RDIVOR(JL,NSMAX).GT.1E-7) THEN
              ZEFOLV=1./RDIVOR(JL,NSMAX)/3600.
            ELSE
              ZEFOLV=0.
            ENDIF
            IF(RDIDIV(JL,NSMAX).GT.1E-7) THEN
              ZEFOLD=1./RDIDIV(JL,NSMAX)/3600.
            ELSE
              ZEFOLD=0.
            ENDIF
            WRITE(NULOUT,*) '  E-FOLDING TIME FOR VORTICITY=',ZEFOLV,
     &      ' HOURS AT LEVEL ',IL
            WRITE(NULOUT,*) '    FOR DIVERGENCE=',ZEFOLD
          ENDIF
        ENDDO
      ENDIF

      IF (NFLEVG.GT.1) THEN
        ZALPHA=-RDTDZ1*RD/RG
        RCORDIH(0)=0.
        DO JLEV=1,NFLEVG
          ZPB=0.5*(VAH(JLEV)+VAH(JLEV-1)+(VBH(JLEV)+VBH(JLEV-1))*VP00)
          ZPBH=VAH(JLEV)+VBH(JLEV)*VP00
          ZTB=RTSUR*(ZPB/VP00)**ZALPHA
          ZTBH=RTSUR*(ZPBH/VP00)**ZALPHA
          RCORDIF(JLEV)=0.5*(VBH(JLEV)+VBH(JLEV-1))*ZALPHA*ZTB*VP00/ZPB
          RCORDIH(JLEV)=VBH(JLEV)*ZALPHA*ZTBH*VP00/ZPBH
          IF (ZTB.GT.RTTROP) THEN
            ZZL=0.5*(VBH(JLEV)+VBH(JLEV-1))*ZALPHA*ZTB*VP00/ZPB
            IF (NLOSP.EQ.1) THEN
              ZZL=ZZL/VP00
            ENDIF
          ELSE
            ZZL=0.
          ENDIF
          RCORDIT(JLEV)=ZZL
        ENDDO
      ELSE
        RCORDIT(1)=1.
      ENDIF

!     ------------------------------------------------------------------

!*       3.    RAYLEIGH FRICTION
!              -----------------

      IF(LRFRIC) THEN
        ZRFHH=7.
        ZRFP0=1.e+5
        ZRFZ1=61.
        ZRFH =7.7
        ZRFTAU=3.*86400.

! Rayleigh friction only for p < 9.9hPa!
        ZRFPLM=990.

        RKRF(:)=0.0
        IF(VETAF(1)*VP00.LT.ZRFPLM) THEN
          DO JLEV=1,NFLEVG
            ZPRS=VETAF(JLEV)*VP00
            IF(ZPRS.LT.ZRFPLM) then
              RKRF(JLEV)=(1.-TANH((ZRFZ1-ZRFHH
     &         *LOG(ZRFP0/ZPRS))/ZRFH))/ZRFTAU
            ENDIF
          ENDDO      
        ELSE
          LRFRIC=.FALSE.
          WRITE(UNIT=NULOUT,FMT='('' NO RAYLEIGH FRICTION APPLIED ''
     &    ,''BECAUSE THE TOP OF THE MODEL IS BELOW '',F4.2
     &    ,''hPa. LRFRIC SET TO FALSE!'')')  ZRFPLM/100.
        ENDIF
          WRITE(NULOUT,*) ' RAYLEIGH FRICTION: RKRF(JLEV)'
          WRITE(NULOUT,*)  (RKRF(JLEV),JLEV=1,NFLEVG)
      ENDIF

      RETURN
      END SUBROUTINE SUHDF
