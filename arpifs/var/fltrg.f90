      SUBROUTINE FLTRG

!**** *FLTRG*    -  HOUGH FILTER OF INCREMENTS

!     PURPOSE.
!     --------

!        TO IMPROVE THE OVERALL CONVERGENCE PROPERTIES BY ENSURING
!        THAT THE INITIAL MINIMIZATION STEPS ARE IN THE RIGHT
!        (ROSSBY) DIRECTION

!**   INTERFACE.
!     ----------

!        *CALL* *FLTRG*

!        INPUT:    JO GRADIENT IN SP3

!        OUTPUT:   FILTERED JO GRADIENT IN SP3

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *CVARU2* - convert T, ln(Ps) to mass field P
!             *SPX2RG*  - split fileds into Rossby and Gravity components
!             *CVARU21*- transform from P top T and ln Ps


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        W. HECKLEY    *ECMWF*

!     MODIFICATIONS.
!     --------------

!        Original:  12:10:92 Bill Heckley          ECMWF
!        Bill Heckley, Erik Andersson, Philippe Courtier 07:06:93 - revised
!                                 approach to 2 delta eta noise problem
!        Bill Heckley  07:06:93   separation of code into lower level routines
!        Erik Andersson 01:02:94  Spectrally varying EPSBAL
!        Mike Fisher    20:01:95  control TRJDIFS with LSUBFG
!        L. Isaksen     06:06:95  reordering of spectral arrays
!        E. Andersson   08:07:96  Fujitsu vectorisation

!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT
      USE YOMLAP   , ONLY : NASM0    ,MYMS
      USE YOMJG    , ONLY : LSUBFG   ,NFGGRAV  ,EPSBALM  ,EPSBALW
      USE YOMNMIA  , ONLY : NVMODJB  ,NVMODJBPP,LTIDEDG  ,LINITER  ,
     &            LNPROJ   ,LRPROJ   ,LGPROJ   ,LFLTBAL  ,LIFILT
      USE YOMVRTL  , ONLY : LTLINT
      USE YOMMP    , ONLY : NUMVMOJB

      IMPLICIT LOGICAL(L)


      REAL ZRVOR(NFLEVL,NSPEC2),ZRDIV(NFLEVL,NSPEC2)
      REAL ZRT(NFLEVL,NSPEC2)
      REAL ZGVOR(NFLEVL,NSPEC2),ZGDIV(NFLEVL,NSPEC2)
      REAL ZGT(NFLEVL,NSPEC2)
      REAL ZSP(NFLEVL,NSPEC2), ZSPSP(NSPEC2)
      REAL ZBALGM(0:NSMAX),   ZBALGW(0:NSMAX)

!     ------------------------------------------------------------------

!*    1.    COMPUTE DIFFERENCES IN SPECTRAL SPACE -
!           ---------------------------------------

!*    4DVAR:
!*          COMPUTE THE DIFFERENCE BETWEEN THE FIRST GUESS (SP7)
!*          AND START POINT (SP5) OF THE TRAJECTORY, RESULT IN SP3.
!*    3DVAR:
!*          COMPUTE THE DIFFERENCE BETWEEN THE FIRST GUESS (SP7)
!*          AND CONTROL VARIABLE (SP3), RESULT IN SP3.
      IF(LSUBFG .AND. .NOT.LTLINT) THEN
        CALL TRJDIFS
      ENDIF

!     ------------------------------------------------------------------

!*    2.    CONVERT FROM TEMPERATURE AND ln(Ps) TO P
!           ----------------------------------------

      CALL CVARU2

!     ------------------------------------------------------------------

!*       3.    Split fields into Rossby and Gravity components
!              -----------------------------------------------

!*       3.1   Save original NMI settings
!              --------------------------
      LLNITER = LINITER
      LLNPROJ = LNPROJ
      LLRPROJ = LRPROJ
      LLGPROJ = LGPROJ
      LLTDEDG = LTIDEDG
      LLFILT  = LIFILT

!*       3.2   SET SWITCHES FOR PROJECTION
!              ---------------------------
      LFLTBAL = .TRUE.
      LINITER = .FALSE.
      LNPROJ  = .TRUE.
      LTIDEDG = .FALSE.
      LIFILT  = .FALSE.

!*       3.3   Split fields
!              ------------

      CALL SPX2RG(ZRVOR,ZRDIV,ZRT,ZGVOR,ZGDIV,ZGT,NVMODJB,NVMODJBPP,
     &            NUMVMOJB)

!*       3.4   Restore original NMI settings
!              -----------------------------
      LFLTBAL = .FALSE.
      LINITER = LLNITER
      LNPROJ  = LLNPROJ
      LRPROJ  = LLRPROJ
      LGPROJ  = LLGPROJ
      LTIDEDG = LLTDEDG
      LIFILT  = LLFILT

!    -------------------------------------------------------------

!*    4.    Recombine the Rossby and Gravity components with
!           appropriate weights
!           ------------------------------------------------

      IGRAV0 = NFGGRAV
      IGRAV1 = NFGGRAV+1
      IGRAV2 = NFGGRAV+2
      ZBALU  = 1.0
      ZBALR  = ZBALU

!*       4.01  SPECTRALLY VARYING EPSBAL
      DO JN=0,NSMAX
        ZBALGM(JN) = SQRT(EPSBALM(JN)/(1.-EPSBALM(JN)))
        ZBALGW(JN) = SQRT(EPSBALW(JN)/(1.-EPSBALW(JN)))
      ENDDO

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            IF (IM.EQ.0.AND.JN.LE.IGRAV0) THEN
              ZR=ZBALU
              ZGM=ZBALU
              ZGW=ZBALU
            ELSEIF (IM.EQ.1.AND.JN.LE.IGRAV1) THEN
              ZR=ZBALU
              ZGM=ZBALU
              ZGW=ZBALU
            ELSEIF (IM.EQ.2.AND.JN.LE.IGRAV2) THEN
              ZR=ZBALU
              ZGM=ZBALU
              ZGW=ZBALU
            ELSE
              ZR=ZBALR
              ZGM=ZBALGM(JN)
              ZGW=ZBALGW(JN)
            ENDIF
            INM=NASM0(IM)+(JN-IM)*2+JIR

!*          VORTICITY FIELD, DIVERGENCE FIELD, and Mass field P

!OCL NOALIAS
            DO JLEV=1,NFLEVL
              SPVOR(JLEV,INM) = ZR*ZRVOR(JLEV,INM) + ZGW*ZGVOR(JLEV,INM)
     &             + ZBALU*SPVOR(JLEV,INM)
              SPDIV(JLEV,INM) = ZR*ZRDIV(JLEV,INM) + ZGW*ZGDIV(JLEV,INM)
     &             + ZBALU*SPDIV(JLEV,INM)
              SPT(JLEV,INM) = ZR*ZRT(JLEV,INM) + ZGM*ZGT(JLEV,INM)
     &             + ZBALU*SPT(JLEV,INM)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!     ------------------------------------------------------------------

!*    5.    Convert from P to T and ln(Ps)
!           ------------------------------

      CALL CVARU2I

!     ------------------------------------------------------------------

!*    6.    ADD THE FIRST GUESS FIELD -
!           ---------------------------

      IF(LSUBFG .AND. .NOT.LTLINT) THEN
        CALL ADDFGS
      ENDIF

!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE FLTRG
