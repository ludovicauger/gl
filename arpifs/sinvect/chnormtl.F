      SUBROUTINE CHNORMTL (PVIN,PVOUT)


      USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NUMP
      USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIRPRG   ,SIRPRN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RCPD     ,RLVTT
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,
     &            SPT      ,SPQ      ,SPSP
      USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMLCZ   , ONLY : NEWNORMT0,COENEWQTERM
      USE YOMMP    , ONLY : MYLEVS
      USE YOMCAIN  , ONLY : CAININ

#ifdef DOC

!**** *CHNORMTL*  - CHange-NORM Tangent Linear operator for conf 601 (SVs)

!     Purpose.
!     --------
!           Re-define the norm at initial time when computing SVs
!**   Interface.
!     ----------
!        *CALL* *CHNORMTL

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
!        ECMWF Research Department documentation of the IFS

!     Author.
!     -------
!        Roberto Buizza                     *ECMWF*

!     Modifications.
!     --------------
!        Original : 96-03-07
!        L. Isaksen 96-05-05  Adapted for Message Passing
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
!     ------------------------------------------------------------
      REAL PVIN(NVADIM), PVOUT(NVADIM), ZNEWSCALP(NVADIM)
!     ------------------------------------------------------------

!*    1. Initialize spectral array (used as work space).
!     --------------------------------------------------

!*    1.0  Default values.

      SPA3(:,:,:) = 1.0
      SPA2(:,:)   = 1.0

!     - if NEWNORMT0=1 norm=total energy with q-term
!     - if NEWNORMT0=2 norm=kinetic energy
!     - if NEWNORMT0=3 norm=squared vorticity
!     - if NEWNORMT0=4 norm=squared stream-function
!     - if NEWNORMT0=5 norm=rotational kinetic energy
!     - if NEWNORMT0=6 norm=analytical function (to be coded)

!*    1.1  Define new weights

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMFACT=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            DO JLEV=1,NFLEVL
              ILEV=MYLEVS(JLEV)
              IF(NEWNORMT0.EQ.1) THEN
                SPVOR(JLEV,INM)=-ZMFACT
     &                          *RLAPIN(JN)*SIDELP(ILEV)/2.
                SPDIV(JLEV,INM)=-ZMFACT
     &                          *RLAPIN(JN)*SIDELP(ILEV)/2.
                SPT(JLEV,INM)=ZMFACT
     &                        *RCPD*SIDELP(ILEV)/SITR/2.
                SPQ(JLEV,INM)=COENEWQTERM*ZMFACT
     &                        *( (RLVTT**2)/(RCPD*SITR) )
     &                        *SIDELP(ILEV)/2.
              ELSEIF(NEWNORMT0.EQ.2) THEN
                SPVOR(JLEV,INM)=-ZMFACT
     &                          *RLAPIN(JN)*SIDELP(ILEV)/2.
                SPDIV(JLEV,INM)=-ZMFACT
     &                          *RLAPIN(JN)*SIDELP(ILEV)/2.
                SPT(JLEV,INM)=0.
                SPQ(JLEV,INM)=0.
              ELSEIF(NEWNORMT0.EQ.3) THEN
                SPVOR(JLEV,INM)=-ZMFACT
     &                          *SIDELP(ILEV)/2.
                SPDIV(JLEV,INM)=0.
                SPT(JLEV,INM)=0.
                SPQ(JLEV,INM)=0.
              ELSEIF(NEWNORMT0.EQ.4) THEN
                SPVOR(JLEV,INM)=+ZMFACT
     &                          *(RLAPIN(JN)**2)*SIDELP(ILEV)/2.
                SPDIV(JLEV,INM)=0.
                SPT(JLEV,INM)=0.
                SPQ(JLEV,INM)=0.
              ELSEIF(NEWNORMT0.EQ.5) THEN
                SPVOR(JLEV,INM)=-ZMFACT
     &                          *RLAPIN(JN)*SIDELP(ILEV)/2.
                SPDIV(JLEV,INM)=0.
                SPT(JLEV,INM)=0.
                SPQ(JLEV,INM)=0.
              ELSEIF(NEWNORMT0.EQ.6) THEN
                SPVOR(JLEV,INM)=1.
                SPDIV(JLEV,INM)=1.
                SPT(JLEV,INM)=1.
                SPQ(JLEV,INM)=1.
              ENDIF
            ENDDO
          ENDDO      
        ENDDO  
      ENDDO  

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        ZMFACT=1.+REAL(MIN(1,IM))
        DO JIR=0,MIN(1,IM)
          DO JN=IM,NSMAX
            INM=NASM0(IM)+(JN-IM)*2+JIR
            IF(NEWNORMT0.EQ.1) THEN
              SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/2.
            ELSEIF(NEWNORMT0.GT.1.AND.NEWNORMT0.LE.5) THEN
              SPSP(INM)=0.
            ELSEIF(NEWNORMT0.EQ.6) THEN
              SPSP(INM)=1.
            ENDIF
          ENDDO
        ENDDO      
      ENDDO  
!     ------------------------------------------------------------

!*    2. Initialize scalar product array.
!     -----------------------------------


      CALL CAININ (ZNEWSCALP)

!*    2.1 Check positivness.

      IF(NVADIM.GT.0.) THEN
        IS = ISMIN(NVADIM,SCALP,1)
        IF(SCALP(IS).LT.0.)THEN
          WRITE(UNIT=NULOUT,FMT='('' NEWSCALP NEGATIVE '')')
          CALL ABOR1('CHNORMTL')
        ENDIF
      ENDIF
!     ------------------------------------------------------------

!*    3. Apply the operator to the input vector:
!            PVOUT=E_NEW(-1/2)*E(1/2)*PVIN
!        where E represents the SCALP weights.

      DO JN=1,NVADIM
        IF( (ZNEWSCALP(JN).EQ.0.).OR.(SCALP(JN).EQ.0.) ) THEN
          ZFACT=0.
        ELSE
          ZFACT=SCALPSQRT(JN) / SQRT( ABS( ZNEWSCALP(JN) ) )
        ENDIF
        PVOUT(JN)=ZFACT*PVIN(JN)
      ENDDO
!     ------------------------------------------------------------
      RETURN
      END SUBROUTINE CHNORMTL
