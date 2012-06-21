      SUBROUTINE COSTRAJG(PRVOR,PRDIV,PRT,PGVOR,PGDIV,PGT)


      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,
     &            NGSTTPNT ,NGSQQPNT
      USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMJG    , ONLY : LJGBAL   ,LJGUTRP  ,NFGMASS  ,NFGGRAV  ,
     &            EPSBALM  ,EPSBALW
      USE YOMGEM   , ONLY : RSTRET
      USE YOMMP    , ONLY : MYLEVS

#ifdef DOC

!**** *COSTRAJG*  - FIRST GUESS COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE FIRST GUESS TERM AND ITS GRADIENT

!**   Interface.
!     ----------
!        *CALL* *COSTRAJG

!        Explicit arguments :
!        --------------------
!                         PRVOR,PRDIV,PRT: On input contains the
!                                          Rossby projection of the
!                                          normalized increments
!                         PGVOR,PGDIV,PGT: On input contains the
!                                          Gravity projection of the
!                                          normalized increments

!                                          On output contains the gradient
!                                          with respect to these

!        Implicit arguments :
!        --------------------
!                      SPVOR,SPDIV,SPT:    On input contains the residual
!                                          of the normalized increments

!                                          On output contains the gradient
!                                          with respect to these
!        None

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
!        Bill Heckley           *ECMWF*
!        Jean-Noel Thepaut      *METEO-FRANCE. EERM/CRMD*

!     Modifications.
!     --------------
!        Original : 90-06-11
!        Bill Heckley      1991 - Vertical coupling of Jg
!        Bill Heckley  06:02:92 - Provision for use of mass variable P
!        Bill Heckley  28:02:92 - Jg split into balanced and unbalanced parts
!        P.Courtier    20:07:92 - reduce memory of fgscnm and cleaning.
!        P Courtier/Bill Heckley/E Anderson 17:09:92 - correction to mass/wind
!                                 split of balanced/unbalanced parts
!        Bill Heckley  18:09:92 - Hough projection now done in CVAR3/CVAR3AD
!        Bill Heckley  01:02:93 - Bugfix to multivariate Jg, partioning of
!                                 variances. Now gives same magnitude of
!                                 wind increments as univariate Jg.
!        Bill Heckley  04:03:93 - Horizontal correlation matrix now a part
!                                 of control variable computation.
!        Bill Heckley  02:03:93 - Jg is now partitioned in vertical mode
!                                 space to give multivariate and univariate
!                                 components.
!        L.Isaksen     06:06:95 - Reordering of spectral arrays
!        M.Fisher      20:09:95 - use EPSBAL with univariate tropics
!        Mats Hamrud   95-12-15   Remove NFGM .ne. 1, cleaning
!        M.Fisher      20:09:95 - use EPSBAL with univariate tropics
!        J.N. Thepaut  13:12:95 - no fancy tricks when the model is stretched.
!        L.Isaksen     04:04:96 - Adapted for Message Passing
!        M.Fisher      01:08:96 - use vorticity correlations for vorticity
!                                 and divergence instead of wind correlations.
!        E.Andersson   25:07:96 - Fujitsu vectorisation
!     ------------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)

      REAL PRVOR(NFLEVL,NSPEC2),PRDIV(NFLEVL,NSPEC2)
      REAL PRT(NFLEVL,NSPEC2)
      REAL PGVOR(NFLEVL,NSPEC2),PGDIV(NFLEVL,NSPEC2)
      REAL PGT(NFLEVL,NSPEC2)

      REAL ZBALRM(0:NSMAX),     ZBALGM(0:NSMAX)
      REAL ZBALRW(0:NSMAX),     ZBALGW(0:NSMAX)
      REAL ZJB1(NFLEVL),        ZJB2(NFLEVL)

!    -------------------------------------------------------------

      IF (LJGBAL) THEN

!    -------------------------------------------------------------

        IF (
     &     NGMCOS(NGSJGPNT,NGSVRPNT).NE.2 .OR.
     &     NGMCOS(NGSJGPNT,NGSDVPNT).NE.2 .OR.
     &     NGMCOS(NGSJGPNT,NGSTTPNT).NE.2    ) THEN
          WRITE(NULOUT,'('' FOR MULTIVARIATE Jg THE MASS'',
     &    '' VARIABLE MUST BE P'',/,
     &    '' AND VORTICITY, DIVERGENCE AND P MUST ALL BE INCLUDED'',
     &    '' IN THE Jg COST FUNCTION'')')
          CALL ABOR1(' COSTRAJG ')
        ENDIF

!*      1.     Calculate Jg and the gradient of (Jg)R with respect to R
!                           and the gradient of (Jg)G with respect to G
!                           and the gradient of (Jg)z with respect to X
!                           where z is the (univariate) residual
!             --------------------------------------------------------

        NFGMASS=2
        IGRAV0 = NFGGRAV
        IGRAV1 = NFGGRAV+1
        IGRAV2 = NFGGRAV+2

!       1.01   The IMODEU highest vertical eigenvectors will be analysed
!              univariately (i.e. those with lowest eigenvalue, and
!              finest vertical structure)

        IF (ABS(RSTRET-1.) .LE. 0.01) THEN 
          IF(LECMWF) THEN
            IMODEU=11
          ELSE
            IMODEU=7
          ENDIF
          IGRAV0W=11
        ELSE
          IMODEU=NFLEVG
          IGRAV0W=IGRAV0
        ENDIF
        ZBALU  = 1.0

!*       1.02  SPECTRALLY VARYING EPSBAL

        DO JN=0,NSMAX
          ZBALRM(JN) = 0.5/(1. - EPSBALM(JN))
          ZBALGM(JN) = 0.5/EPSBALM(JN)
          ZBALRW(JN) = 0.5/(1. - EPSBALW(JN))
          ZBALGW(JN) = 0.5/EPSBALW(JN)
        ENDDO

!*       1.1   VORTICITY FIELD AND DIVERGENCE FIELD

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZMET=1.+REAL(MIN(1,IM))
          DO JIR=0,MIN(1,IM)
            DO JN =IM,NSMAX
              IF ((IM.EQ.0.AND.JN.LE.IGRAV0) .OR.
     &            (IM.EQ.1.AND.JN.LE.IGRAV1) .OR.
     &            (IM.EQ.2.AND.JN.LE.IGRAV2)) THEN
                ZRV=ZBALU
                ZRD=ZBALU
                ZGV=ZBALU
                ZGD=ZBALU
                ZUV=ZBALU
                ZUD=ZBALU
              ELSE
                ZRV=ZBALRW(JN)
                ZRD=0.
                ZGV=0.
                ZGD=ZBALGW(JN)
                IF (LJGUTRP) THEN
                  ZUV=ZBALRW(JN)
                  ZUD=ZBALGW(JN)
                ELSE
                  ZUV=ZBALU
                  ZUD=ZBALU
                ENDIF
              ENDIF

              INM = NASM0(IM)+(JN-IM)*2+JIR
!OCL NOALIAS
              DO JLEV=1,NFLEVL
                IF(MYLEVS(JLEV).GE.IMODEU) THEN
                  ZRVL=1.0
                  ZRDL=1.0
                  ZGVL=1.0
                  ZGDL=1.0
                  ZUVL=1.0
                  ZUDL=1.0
                ELSE
                  ZRVL=ZRV
                  ZRDL=ZRD
                  ZGVL=ZGV
                  ZGDL=ZGD
                  ZUVL=ZUV
                  ZUDL=ZUD
                ENDIF
                ZJB1(JLEV)= RINCLJB(1)*
     &             ( ZRVL*PRVOR(JLEV,INM)*PRVOR(JLEV,INM) +
     &               ZGVL*PGVOR(JLEV,INM)*PGVOR(JLEV,INM) +
     &               ZUVL*SPVOR(JLEV,INM)*SPVOR(JLEV,INM)  )*ZMET

                ZJB2(JLEV)= RINCLJB(2)*
     &             ( ZRDL*PRDIV(JLEV,INM)*PRDIV(JLEV,INM) +
     &               ZGDL*PGDIV(JLEV,INM)*PGDIV(JLEV,INM) +
     &               ZUDL*SPDIV(JLEV,INM)*SPDIV(JLEV,INM)  )*ZMET

!               COMPUTE GRADIENT WITH RESPECT TO ROSSBY COMPONENT

                PRVOR(JLEV,INM)= ZRVL*RINCLJB(1)*PRVOR(JLEV,INM)*2.
                PRDIV(JLEV,INM)= ZRDL*RINCLJB(2)*PRDIV(JLEV,INM)*2.

!               COMPUTE GRADIENT WITH RESPECT TO GRAVITY COMPONENT

                PGVOR(JLEV,INM)= ZGVL*RINCLJB(1)*PGVOR(JLEV,INM)*2.
                PGDIV(JLEV,INM)= ZGDL*RINCLJB(2)*PGDIV(JLEV,INM)*2.

!               COMPUTE GRADIENT WITH RESPECT TO UNIVARIATE COMPONENT

                SPVOR(JLEV,INM)= ZUVL*RINCLJB(1)*SPVOR(JLEV,INM)*2.
                SPDIV(JLEV,INM)= ZUDL*RINCLJB(2)*SPDIV(JLEV,INM)*2.
              ENDDO
              FJBCOST(1,JMLOC) = FJBCOST(1,JMLOC)+SUM(ZJB1(:))
              FJBCOST(2,JMLOC) = FJBCOST(2,JMLOC)+SUM(ZJB2(:))
            ENDDO
          ENDDO
        ENDDO

!*      1.2   Mass field P

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZMET=1.+REAL(MIN(1,IM))
          DO JIR=0,MIN(1,IM)
            DO JN =IM,NSMAX
              IF (JN.LE.IGRAV0W) THEN
                ZR=ZBALGM(JN)*(IGRAV0W-JN)/REAL(IGRAV0W)
                ZG=ZBALGM(JN)
              ELSEIF (JN.LE.NFGMASS) THEN
                ZR=ZBALRM(JN)
                ZG=ZBALGM(JN)
              ELSE
                ZR=0.
                ZG=ZBALGM(JN)
              ENDIF
              INM = NASM0(IM)+(JN-IM)*2+JIR
!OCL NOALIAS
              DO JLEV=1,NFLEVL
                IF(MYLEVS(JLEV).GE.IMODEU) THEN
                  ZRL=1.0
                  ZGL=1.0
                ELSE
                  ZRL=ZR
                  ZGL=ZG
                ENDIF
                ZJB1(JLEV)= RINCLJB(3)*
     &             (   ZRL*PRT(JLEV,INM)*PRT(JLEV,INM) +
     &                 ZGL*PGT(JLEV,INM)*PGT(JLEV,INM) +
     &              ZBALU*SPT(JLEV,INM)*SPT(JLEV,INM) )*ZMET

!               COMPUTE GRADIENT WITH RESPECT TO ROSSBY COMPONENT
                PRT(JLEV,INM) = ZRL*RINCLJB(3)*PRT(JLEV,INM)*2.

!               COMPUTE GRADIENT WITH RESPECT TO GRAVITY COMPONENT
                PGT(JLEV,INM) = ZGL*RINCLJB(3)*PGT(JLEV,INM)*2.

!               COMPUTE GRADIENT WITH RESPECT TO UNIVARIATE COMPONENT
                SPT(JLEV,INM) = ZBALU*RINCLJB(3)*SPT(JLEV,INM)*2.
              ENDDO
              FJBCOST(3,JMLOC) = FJBCOST(3,JMLOC)+SUM(ZJB1(:))
            ENDDO
          ENDDO
        ENDDO

!*        1.4   SPECIFIC HUMIDITY FIELD

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZMET=1.+REAL(MIN(1,IM))
            DO JIR=0,MIN(1,IM)
              DO JN =IM,NSMAX
                INM = NASM0(IM)+(JN-IM)*2+JIR
!OCL NOALIAS
                DO JLEV=1,NFLEVL
                  ZJB1(JLEV)= RINCLJB(4)*
     &               SPQ(JLEV,INM)*SPQ(JLEV,INM)*ZMET
                  SPQ(JLEV,INM) = RINCLJB(4)*SPQ(JLEV,INM)*2.
                ENDDO
                FJBCOST(4,JMLOC) = FJBCOST(4,JMLOC)+SUM(ZJB1(:))
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!    -------------------------------------------------------------
      ELSE
!    -------------------------------------------------------------


!*       2.    Compute univariate Jg
!              ---------------------

!*       2.1   VORTICITY FIELD

        IF(NGMCOS(NGSJGPNT,NGSVRPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZMET=1.+REAL(MIN(1,IM))
            DO JIR=0,MIN(1,IM)
              DO JN =IM,NSMAX
                INM = NASM0(IM)+(JN-IM)*2+JIR
                DO JLEV=1,NFLEVL
                  FJBCOST(1,JMLOC) = FJBCOST(1,JMLOC) +
     &            RINCLJB(1)*SPVOR(JLEV,INM)*SPVOR(JLEV,INM)*ZMET
                  SPVOR(JLEV,INM)= RINCLJB(1)*SPVOR(JLEV,INM)*2.
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*       2.2   DIVERGENCE FIELD

        IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZMET=1.+REAL(MIN(1,IM))
            DO JIR=0,MIN(1,IM)
              DO JN =IM,NSMAX
                INM = NASM0(IM)+(JN-IM)*2+JIR
                DO JLEV=1,NFLEVL
                  FJBCOST(2,JMLOC) = FJBCOST(2,JMLOC) +
     &             RINCLJB(2)*SPDIV(JLEV,INM)*SPDIV(JLEV,INM)*ZMET
                  SPDIV(JLEV,INM)  = RINCLJB(2)*SPDIV(JLEV,INM)*2.
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*       2.3   Mass field P

        IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZMET=1.+REAL(MIN(1,IM))
            DO JIR=0,MIN(1,IM)
              DO JN =IM,NSMAX
                INM = NASM0(IM)+(JN-IM)*2+JIR
                DO JLEV=1,NFLEVL
                  FJBCOST(3,JMLOC) = FJBCOST(3,JMLOC) + 
     &            RINCLJB(3)*SPT(JLEV,INM)*SPT(JLEV,INM)*ZMET
                  SPT(JLEV,INM) = RINCLJB(3)*SPT(JLEV,INM)*2.
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*       2.4   SPECIFIC HUMIDITY FIELD

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZMET=1.+REAL(MIN(1,IM))
            DO JIR=0,MIN(1,IM)
              DO JN =IM,NSMAX
                INM = NASM0(IM)+(JN-IM)*2+JIR
                DO JLEV=1,NFLEVL
                  FJBCOST(4,JMLOC) = FJBCOST(4,JMLOC) +
     &              RINCLJB(4)*SPQ(JLEV,INM)*SPQ(JLEV,INM)*ZMET
                  SPQ(JLEV,INM) = RINCLJB(4)*SPQ(JLEV,INM)*2.
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!      -----------------------------------------------------------

      ENDIF

!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE COSTRAJG
