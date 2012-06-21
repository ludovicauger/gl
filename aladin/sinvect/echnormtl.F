      SUBROUTINE ECHNORMTL(PVIN,PVOUT)

      USE YOMDIM   , ONLY : NFLEVG    ,NUMP
      USE YOMDYN   , ONLY : SIDELP   ,SITR     ,SIQR     ,
     &            SIRPRG   ,SIRPRN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCST   , ONLY : RCPD     ,RLVTT
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPL4M   ,RLEPINM  ,NESM0    ,NPME
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,
     &            SPT      ,SPQ      ,SPSP     ,SPOR
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT
      USE YOMLCZ   , ONLY : NEWNORMT0
      USE YEMECAIN , ONLY : ECAININ

#ifdef DOC

!**** *ECHNORMTL*  - CHange-NORM Tangent Linear operator for conf 601 (SVs)

!     Purpose.
!     --------
!           Re-define the norm at initial time when computing SVs
!**   Interface.
!     ----------
!        *CALL* *ECHNORMTL

!        Explicit arguments :
!        --------------------
!        Input: PVIN weighted by SCALP (see SUESCALP)
!        Output:PVOUT weighted by ZNEWSCALP

!        Implicit arguments :
!        --------------------
!        Array SCALP in YOMCVA

!     Method.
!     -------
!        See documentation

!     Externals.    ECAININ - inverse of the Canonical injection
!     ----------
!     Reference.
!     ----------
!        ECMWF Research Department documentation of the IFS
!        CNRM/GMAP technical notes on SV computation in Aladin

!     Author.
!     -------
!        Claude Fischer                     *Meteo-France*
!        based on SUESCAL and CHNORMTL

!     Modifications.
!     --------------
!        Original : 98-04-30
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

!*       1.1  SCALAR PRODUCT ENERGY 3D

      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPL4M(IM)-1
          INM=NESM0(IM)+JN
          IN=INT(JN/4)
          ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
          DO JLEV=1,NFLEVG
            SPVOR(JLEV,INM)=-ZMFACT
     &       *(RLEPINM(NPME(IM)+JN/4)*
     &       SIDELP(JLEV)/2.)
            SPDIV(JLEV,INM)=-ZMFACT
     &       *(RLEPINM(NPME(IM)+JN/4)*
     &       SIDELP(JLEV)/2.)
            IF(NEWNORMT0.EQ.1) THEN
              SPT(JLEV,INM)=ZMFACT
     &         *RCPD*SIDELP(JLEV)/SITR/2.
            ELSEIF(NEWNORMT0.EQ.2) THEN
              SPT(JLEV,INM)=0.
            ENDIF
            SPQ(JLEV,INM)=0.

          ENDDO
        ENDDO
      ENDDO
      DO JMLOC=1,NUMP
        IM=MYMS(JMLOC)
        DO JN=0,NCPL4M(IM)-1
          INM=NESM0(IM)+JN
          IN=INT(JN/4)
          ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
          IF(NEWNORMT0.EQ.1) THEN
            SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/2.
          ELSEIF(NEWNORMT0.EQ.2) THEN
            SPSP(INM)=0.
          ENDIF
        ENDDO
      ENDDO


      DO JLEV=1,NFLEVG
        SPUB(JLEV)=SIDELP(JLEV)/2.
        SPVB(JLEV)=SIDELP(JLEV)/2.
      ENDDO

!     ------------------------------------------------------------

!*    2. Initialize scalar product array.
!     -----------------------------------


      CALL ECAININ(ZNEWSCALP)

!*    2.1 Check positivness.

      IF(NVADIM.GT.0.) THEN
        IS = ISMIN(NVADIM,ZNEWSCALP,1)
        IF(ZNEWSCALP(IS).LT.0.)THEN
          WRITE(UNIT=NULOUT,FMT='('' NEWSCALP NEGATIVE '')')
          CALL ABOR1('ECHNORMTL')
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
      END SUBROUTINE ECHNORMTL
