      SUBROUTINE ECOSTRAJG(PRVOR,PRDIV,PRT,PGVOR,PGDIV,PGT)


      USE YOMDIM   , ONLY : NFLEVL   ,NFLEVG   ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCOS   , ONLY : NGMCOS   ,NGSJGPNT ,NGSVRPNT ,NGSDVPNT ,
     &            NGSTTPNT ,NGSQQPNT
      USE YOMCOSJB , ONLY : FJBCOST  ,RINCLJB
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT      ,SPQ
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YEMLAP   , ONLY : NESM0    ,NCPL4M
      USE YOMJG    , ONLY : LJGBAL   ,LJGUTRP  ,NFGMASS  ,NFGGRAV  ,
     &            EPSBALM  ,EPSBALW
      USE YOMGEM   , ONLY : RSTRET
      USE YOMMP    , ONLY : MYLEVS

#ifdef DOC

!**** *ECOSTRAJG*  - FIRST GUESS COST FUNCTION IN SPECTRAL SPACE

!     Purpose.
!     --------
!     EVALUATE THE FIRST GUESS TERM AND ITS GRADIENT

!**   Interface.
!     ----------
!        *CALL* *ECOSTRAJG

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
!       Samir Issara           *CNRM/GMAP/EXT* (based on COSTRAJG)

!     Modifications.
!     --------------
!        Original : 97-05-14
!        Modified : 97-11-13  A. Horanyi phasing with ARPEGE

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
          CALL ABOR1(' ECOSTRAJG ')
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
          DO JN=0,NCPL4M(IM)-1
            JN4=JN/4
            IF ((IM.EQ.0.AND.JN4.LE.IGRAV0) .OR.
     &          (IM.EQ.1.AND.JN4.LE.IGRAV1) .OR.
     &          (IM.EQ.2.AND.JN4.LE.IGRAV2)) THEN
              ZRV=ZBALU
              ZRD=ZBALU
              ZGV=ZBALU
              ZGD=ZBALU
              ZUV=ZBALU
              ZUD=ZBALU
            ELSE
              ZRV=ZBALRW(JN4)
              ZRD=0.
              ZGV=0.
              ZGD=ZBALGW(JN4)
              IF (LJGUTRP) THEN
                ZUV=ZBALRW(JN4)
                ZUD=ZBALGW(JN4)
              ELSE
                ZUV=ZBALU
                ZUD=ZBALU
              ENDIF
            ENDIF

            INM = NESM0(IM)+JN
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
     &           ( ZRVL*PRVOR(JLEV,INM)*PRVOR(JLEV,INM) +
     &             ZGVL*PGVOR(JLEV,INM)*PGVOR(JLEV,INM) +
     &             ZUVL*SPVOR(JLEV,INM)*SPVOR(JLEV,INM)  )

              ZJB2(JLEV)= RINCLJB(2)*
     &           ( ZRDL*PRDIV(JLEV,INM)*PRDIV(JLEV,INM) +
     &             ZGDL*PGDIV(JLEV,INM)*PGDIV(JLEV,INM) +
     &             ZUDL*SPDIV(JLEV,INM)*SPDIV(JLEV,INM)  )

!             COMPUTE GRADIENT WITH RESPECT TO ROSSBY COMPONENT

              PRVOR(JLEV,INM)= ZRVL*RINCLJB(1)*PRVOR(JLEV,INM)*2.
              PRDIV(JLEV,INM)= ZRDL*RINCLJB(2)*PRDIV(JLEV,INM)*2.

!             COMPUTE GRADIENT WITH RESPECT TO GRAVITY COMPONENT

              PGVOR(JLEV,INM)= ZGVL*RINCLJB(1)*PGVOR(JLEV,INM)*2.
              PGDIV(JLEV,INM)= ZGDL*RINCLJB(2)*PGDIV(JLEV,INM)*2.

!             COMPUTE GRADIENT WITH RESPECT TO UNIVARIATE COMPONENT

              SPVOR(JLEV,INM)= ZUVL*RINCLJB(1)*SPVOR(JLEV,INM)*2.
              SPDIV(JLEV,INM)= ZUDL*RINCLJB(2)*SPDIV(JLEV,INM)*2.
            ENDDO
              FJBCOST(1,JMLOC) = FJBCOST(1,JMLOC)+SUM(ZJB1(:))
              FJBCOST(2,JMLOC) = FJBCOST(2,JMLOC)+SUM(ZJB2(:))
          ENDDO
        ENDDO

!*      1.2   Mass field P

        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JN=0,NCPL4M(IM)-1
            JN4=JN/4
            IF (JN4.LE.IGRAV0W) THEN
              ZR=ZBALGM(JN4)*(IGRAV0W-JN4)/REAL(IGRAV0W)
              ZG=ZBALGM(JN4)
            ELSEIF (JN4.LE.NFGMASS) THEN
              ZR=ZBALRM(JN4)
              ZG=ZBALGM(JN4)
            ELSE
              ZR=0.
              ZG=ZBALGM(JN4)
            ENDIF
            INM = NESM0(IM)+JN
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
     &              ZBALU*SPT(JLEV,INM)*SPT(JLEV,INM) )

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

!*        1.4   SPECIFIC HUMIDITY FIELD

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JN = 0, NCPL4M(IM)-1
              INM = NESM0(IM)+JN
!OCL NOALIAS
              DO JLEV=1,NFLEVL
                ZJB1(JLEV)= RINCLJB(4)*SPQ(JLEV,INM)*SPQ(JLEV,INM)
                SPQ(JLEV,INM) = RINCLJB(4)*SPQ(JLEV,INM)*2.
              ENDDO
              FJBCOST(4,JMLOC) = FJBCOST(4,JMLOC)+SUM(ZJB1(:))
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
            DO JN =0, NCPL4M(IM)-1
              INM = NESM0(IM)+JN
              JN4=JN/4
              DO JLEV=1,NFLEVL
                FJBCOST(1,JMLOC) = FJBCOST(1,JMLOC) +
     &          RINCLJB(1)*SPVOR(JLEV,INM)*SPVOR(JLEV,INM)
                SPVOR(JLEV,INM)= RINCLJB(1)*SPVOR(JLEV,INM)*2.
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*       2.2   DIVERGENCE FIELD

        IF(NGMCOS(NGSJGPNT,NGSDVPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JN =0, NCPL4M(IM)-1
              INM = NESM0(IM)+JN
              JN4=JN/4
              DO JLEV=1,NFLEVL
                FJBCOST(2,JMLOC) = FJBCOST(2,JMLOC) +
     &           RINCLJB(2)*SPDIV(JLEV,INM)*SPDIV(JLEV,INM)
                SPDIV(JLEV,INM)  = RINCLJB(2)*SPDIV(JLEV,INM)*2.
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*       2.3   Mass field P

        IF(NGMCOS(NGSJGPNT,NGSTTPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JN =0,NCPL4M(IM)-1
              INM = NESM0(IM)+JN
              DO JLEV=1,NFLEVL
                FJBCOST(3,JMLOC) = FJBCOST(3,JMLOC) + 
     &          RINCLJB(3)*SPT(JLEV,INM)*SPT(JLEV,INM)
                SPT(JLEV,INM) = RINCLJB(3)*SPT(JLEV,INM)*2.
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!*       2.4   SPECIFIC HUMIDITY FIELD

        IF(NGMCOS(NGSJGPNT,NGSQQPNT).EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JN =0,NCPL4M(IM)
              INM = NESM0(IM)+JN
              DO JLEV=1,NFLEVL
                FJBCOST(4,JMLOC) = FJBCOST(4,JMLOC) +
     &          RINCLJB(4)*SPQ(JLEV,INM)*SPQ(JLEV,INM)
                SPQ(JLEV,INM) = RINCLJB(4)*SPQ(JLEV,INM)*2.
              ENDDO
            ENDDO
          ENDDO
        ENDIF

!      -----------------------------------------------------------

      ENDIF

!      -----------------------------------------------------------

      RETURN
      END SUBROUTINE ECOSTRAJG
