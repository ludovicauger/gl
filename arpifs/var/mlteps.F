      SUBROUTINE MLTEPS

!**** *MLTEPS*  - WEIGHT ROSSBY AND GRAVITY COMPONENTS IN CHANGE OF
!                 VARIABLE

!     PURPOSE.
!     --------

!     SPLIT INCREMENTS INTO ROSSBY AND GRAVITY WAVE COMPONENTS, MULTIPLY
!     COMPONENTS BY APPROPRIATE WEIGHTS AND RECOMBINE

!**   INTERFACE.
!     ----------

!        *CALL* *MLTEPS*

!        INPUT:  SPVOR, SPDIV, SPT

!        OUTPUT: SPVOR, SPDIV, SPT

!     METHOD.
!     -------


!     EXTERNALS.
!     ----------
!             *FLTLBAL* - calculate linearly balanced mass from vorticity


!     REFERENCE.
!     ----------

!        ECMWF Research Department documentation of the IFS

!     AUTHOR.
!     -------

!        Mike Fisher *ECMWF*

!     MODIFICATIONS.
!     --------------

!        11:07:94 Mike Fisher --- original
!        15:05:95 Mike Fisher --- make MLTEPS and MLTEPSIN exact inverses
!        06:06:95 L.Isaksen   --- Reordering of spectral arrays
!        12:12:95 M.Hamrud    --- Bugfix NSEFRE->NSPEC2
!        02:02:96 L.Isaksen   --- Adapted for Message Passing
!        30:05:96 Mike Fisher --- Removed calls to CVARU2 and CVARU2I
!     ------------------------------------------------------------------


      USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NSPEC2   ,NUMP
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPT
      USE YOMJG    , ONLY : NFGMASS  ,NFGGRAV  ,EPSBALM  ,EPSBALW
      USE YOMLAP   , ONLY : NASM0    ,MYMS

      IMPLICIT LOGICAL(L)


      REAL ZGVOR(NFLEVL,NSPEC2),ZGDIV(NFLEVL,NSPEC2)
      REAL ZGT(NFLEVL,NSPEC2)

      REAL ZBALRM(0:NSMAX),     ZBALGM(0:NSMAX)
     &    ,ZBALRW(0:NSMAX),     ZBALGW(0:NSMAX)

!     ------------------------------------------------------------------

!*    1.    Spectrally varying EPSBAL
!           -------------------------

      NFGMASS=2
      IGRAV0 = NFGGRAV
      IGRAV1 = NFGGRAV+1
      IGRAV2 = NFGGRAV+2
      ZBALU  = SQRT(1.0)

      DO JN=0,NSMAX
        ZBALRM(JN) = SQRT(0.5/(1. - EPSBALM(JN)))
        ZBALGM(JN) = SQRT(0.5/EPSBALM(JN))
        ZBALRW(JN) = SQRT(0.5/(1. - EPSBALW(JN)))
        ZBALGW(JN) = SQRT(0.5/EPSBALW(JN))
      ENDDO

!     ------------------------------------------------------------------

!     2.  Construct balanced component of mass from vorticity
!         ---------------------------------------------------

      ZGDIV(:,:) = SPDIV(:,:)
      ZGT  (:,:) = SPT  (:,:)

      CALL FLTLBAL

!*    3.  Tides are treated univariately
!         ------------------------------

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            IF ((IM.EQ.0.AND.JN.LE.IGRAV0) .OR.
     &          (IM.EQ.1.AND.JN.LE.IGRAV1) .OR.
     &          (IM.EQ.2.AND.JN.LE.IGRAV2)) THEN

              IMN = NASM0(IM)+(JN-IM)*2+JIR
              DO JLEV=1,NFLEVL
                SPT  (JLEV,IMN) = 0.
              ENDDO
            ENDIF
          ENDDO
        ENDDO
      ENDDO

!*    4.    Weight the components and recombine
!           -----------------------------------

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            IF (IM.EQ.0.AND.JN.LE.IGRAV0) THEN
              ZRW=ZBALU
              ZGW=ZBALU
              ZRM=ZBALU
              ZGM=ZBALU
            ELSEIF (IM.EQ.1.AND.JN.LE.IGRAV1) THEN
              ZRW=ZBALU
              ZGW=ZBALU
              ZRM=ZBALU
              ZGM=ZBALU
            ELSEIF (IM.EQ.2.AND.JN.LE.IGRAV2) THEN
              ZRW=ZBALU
              ZGW=ZBALU
              ZRM=ZBALU
              ZGM=ZBALU
            ELSEIF (JN.LE.NFGMASS) THEN
              ZRW=ZBALRW(JN)
              ZGW=ZBALGW(JN)
              ZRM=ZBALRM(JN)
              ZGM=ZBALGM(JN)
            ELSE
              ZRW=ZBALRW(JN)
              ZGW=ZBALGW(JN)
              ZRM=0.
              ZGM=ZBALGM(JN)
            ENDIF

            IMN = NASM0(IM)+(JN-IM)*2+JIR
            DO JLEV=1,NFLEVL
              SPVOR(JLEV,IMN) = SPVOR(JLEV,IMN)*ZRW
              SPDIV(JLEV,IMN) = ZGDIV(JLEV,IMN)*ZGW
              SPT(JLEV,IMN)   = (ZGT(JLEV,IMN)-SPT(JLEV,IMN))*ZGM
     &                         + SPT(JLEV,IMN)*ZRM
            ENDDO
          ENDDO
        ENDDO
      ENDDO

      RETURN
      END SUBROUTINE MLTEPS
