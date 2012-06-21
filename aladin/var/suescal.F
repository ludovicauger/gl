      SUBROUTINE SUESCAL


      USE YOMDIM   , ONLY : NFLEVG    ,NUMP
      USE YOMDYN   , ONLY : SIDELP   ,REFGEO   ,SITR     ,SIQR     ,
     &            SIRPRG   ,SIRPRN
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
      USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMSENS  , ONLY : NPSCAL   ,LOROCTV
      USE YOMCST   , ONLY : RCPD     ,RLVTT
      USE YOMLAP   , ONLY : MYMS
      USE YEMLAP   , ONLY : NCPL4M   ,RLEPINM  ,NESM0    ,NPME     ,
     &            RLEPDIM
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,
     &            SPT      ,SPQ      ,SPSP     ,SPOR
      USE YEMSP    , ONLY : SPUB     ,SPVB
      USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT, SCALP_DV,
     &                      SCALPSQRT_DV
      USE YOMLCZ   , ONLY : NLANNORM ,LSCALC
      USE YOM_DISTRIBUTED_VECTORS
      USE YEMECAIN , ONLY : ECAININ
#ifdef DOC
!**** *SUESCAL*  - Initialize scalar product for variational job
!                           for ALADIN
!     Purpose.
!     --------
!           Initialize scalar product used for e.g. the minimization
!        and testing of adjoints.
!**   Interface.
!     ----------
!        *CALL* *SUESCAL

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
!        Documentation of TL and AD for ALADIN

!     Author.
!     -------
!        Andras Horanyi CNRM/GMAP/EXT (based on SUSCAL)

!     Modifications.
!     --------------
!        Original : 95-07-20
!        Modified : 96-02-01 A. Horanyi, reordering of spectral arrays
!        Modified : 97-05-05 S. Issara,  3DVAR ALADIN
!        Modified : 98-11-21 R. El Khatib set BACK NCPLM, NPME as global adresses
!        Modified : 98-05-11 C. Fischer weighting factor ZMFACT
!        Modified : 98-06-15 C. Soci, phasing with CY19 of Arpege/Ifs
!        Modified : 98-09-01 C. Fischer write SCALP in FA format (601)
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL ZSCAL(NVADIM)
!      -----------------------------------------------------------

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

      SPA3(:,:,:)=1.
      SPA2(:,:)=1.


!     Energy in configuration 601 - Modification Roberto Buizza
!     - if NLANNORM=1 norm=totall energy
!     - if NLANNORM=2 norm=kinetic energy
!     25/02/92

!*       1.1  SCALAR PRODUCT ENERGY 3D

      IF(NCONF.EQ.1.OR.(NCONF.EQ.101.AND..NOT.LGUESS).OR.
     &                 (NCONF.EQ.131.AND..NOT.LGUESS).OR.
     &   NCONF.EQ.301.OR.NCONF.EQ.351
     &   .OR.NCONF.EQ.401.OR.NCONF.EQ.501
     &   .OR.NCONF.EQ.601.OR.NCONF.EQ.801) THEN
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JN=0,NCPL4M(IM)-1
            INM=NESM0(IM)+JN
            IN=INT(JN/4)
            ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
            DO JLEV=1,NFLEVG
              SPVOR(JLEV,INM)=-ZMFACT
     &         *(RLEPINM(NPME(IM)+JN/4)*
     &         SIDELP(JLEV)/2.)   
              SPDIV(JLEV,INM)=-ZMFACT
     &         *(RLEPINM(NPME(IM)+JN/4)*
     &         SIDELP(JLEV)/2.)
              IF(NCONF.EQ.601) THEN
                IF(NLANNORM.EQ.1) THEN
                  SPT(JLEV,INM)=ZMFACT
     &             *RCPD*SIDELP(JLEV)/SITR/2.
                ELSEIF(NLANNORM.EQ.2) THEN
                  SPT(JLEV,INM)=0.
                ENDIF
                SPQ(JLEV,INM)=0.
              ELSEIF(NCONF.EQ.801) THEN
                SPT(JLEV,INM)=ZMFACT
     &           *RCPD*SIDELP(JLEV)/SITR/2.
                SPQ(JLEV,INM)=0.
              ELSE
                SPT(JLEV,INM)=ZMFACT
     &           *RCPD*SIDELP(JLEV)/SITR/2.
                SPQ(JLEV,INM)=ZMFACT
     &           *RLVTT*SIDELP(JLEV)/SIQR/2.
              ENDIF
            ENDDO
          ENDDO
        ENDDO
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JN=0,NCPL4M(IM)-1
            INM=NESM0(IM)+JN
            IN=INT(JN/4)
            ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
            IF(NCONF.EQ.601) THEN
              IF(NLANNORM.EQ.1) THEN
                SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/2.
              ELSEIF(NLANNORM.EQ.2) THEN
                SPSP(INM)=0.
              ENDIF
            ELSE
              SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/2.
            ENDIF
          ENDDO
        ENDDO
      ENDIF


      DO JLEV=1,NFLEVG
        SPUB(JLEV)=SIDELP(JLEV)/2.
        SPVB(JLEV)=SIDELP(JLEV)/2.
      ENDDO



!*       1.2   VORTICITY EQUATION MODEL
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

      IF(NCONF.EQ.122.OR.NCONF.EQ.202
     &  .OR.NCONF.EQ.322.OR.NCONF.EQ.422.OR.NCONF.EQ.522
     &  .OR.NCONF.EQ.622)THEN
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JN=0,NCPL4M(IM)-1
            INM=NESM0(IM)+JN
            IN=INT(JN/4)
            ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
            SPVOR(1,INM)=-ZMFACT*(RLEPINM(NPME(IM)+JN/4)/2.)
            SPDIV(1,INM)=0.
            SPSP (  INM)=0.
          ENDDO
        ENDDO
      ENDIF

!*       1.3   SHALLOW-WATER

      IF(NCONF.EQ.121.OR.NCONF.EQ.201
     &  .OR.NCONF.EQ.321.OR.NCONF.EQ.421.OR.NCONF.EQ.521
     &  .OR.NCONF.EQ.621.OR.NCONF.EQ.821)THEN
        IF(NPSCAL.EQ.1)THEN
!        --- SCALAR PRODUCT ENERGY ---
          ZRGEO=REFGEO
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JN=0,NCPL4M(IM)-1
              INM=NESM0(IM)+JN
              IN=INT(JN/4)
              ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
              SPVOR(1,INM)=-ZMFACT
     &         *(RLEPINM(NPME(JN)+IM/4)*ZRGEO/2.)
              SPDIV(1,INM)=-ZMFACT
     &         *(RLEPINM(NPME(JN)+IM/4)*ZRGEO/2.)
              SPSP (  INM)= ZMFACT/2.
              IF(LOROCTV)THEN
                SPOR( INM)= ZMFACT/2.
              ENDIF
            ENDDO
          ENDDO
        ELSEIF(NPSCAL.EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            DO JN=0,NCPL4M(IM)-1
              INM=NESM0(IM)+JN
              IN=INT(JN/4)
              ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
              SPVOR(1,INM)= ZMFACT
              SPDIV(1,INM)= ZMFACT
              SPSP (  INM)= ZMFACT
              IF(LOROCTV)THEN
                SPOR( INM)= ZMFACT
              ENDIF
            ENDDO
          ENDDO
        ENDIF
      ENDIF

!*       1.4   LINEAR GRAVITY WAVE
!           (SCALAR PRODUCT ENERGY)

      IF(NCONF.EQ.123.OR.NCONF.EQ.203
     &  .OR.NCONF.EQ.323.OR.NCONF.EQ.423.OR.NCONF.EQ.523
     &  .OR.NCONF.EQ.623)THEN
        ZRGEO=1.E+5
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          DO JN=0,NCPL4M(IM)-1
            INM=NESM0(IM)+JN
            IN=INT(JN/4)
            ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
            SPDIV(1,INM)=-ZMFACT
     &       *(RLEPINM(NPME(JN)+IM/4)*ZRGEO/2.)
            SPSP (  INM)= ZMFACT/2.
          ENDDO
        ENDDO
      ENDIF

!*       1.5   3-D VARIATIONAL JOB

      IF(NCONF.EQ.151.OR.(NCONF.EQ.101.AND.LGUESS)
     &               .OR.(NCONF.EQ.131.AND.LGUESS))THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations
        IF (NCNTVAR.EQ.1 .OR. NCNTVAR.EQ.3) CALL ESCALJGS
!        COMPUTE INNER PRODUCT FOR JG - spectral space computations
        CALL ESCALJGS
      ENDIF

!     1.6    Kalman filter
!            -------------

      IF(NCONF/100.EQ.3.AND.NCONF.NE.351)THEN
        SPA3(:,:,:)=1.
        SPA2(:,:)=1.
      ENDIF

!      -----------------------------------------------------------

!*       2.    Initialize scalar product array.
!              --------------------------------


      CALL ECAININ(SCALP)

!     2.1   For nconf=801, scalp multiplied by 2 to get the gradient equal to
!           the final difference field at nstep=nstop
!           J=SCALP*(Xnstop - Xref)**2 ===> GradJ = Xnstop - Xref

      IF (NCONF.EQ.801) THEN
          SCALP(:)=2.0*SCALP(:)
      ENDIF

!*    2.2   Check positivness.

      IF(NVADIM.GT.0) THEN
        IF(MINVAL(SCALP).LT.0.)THEN
          WRITE(UNIT=NULOUT,FMT='('' SCALP NEGATIVE '')')
          CALL ABOR1('SUESCAL')
        ENDIF
      ENDIF

!*    2.3   Precalculate SQRT of SCALP 

!OCL NOALIAS
        SCALPSQRT(:) = SQRT(SCALP(:))

	SCALP_DV = SCALP
	SCALPSQRT_DV = SCALPSQRT

!     2.4   Write the weigth SCALP

      IF(NCONF.EQ.601) THEN
        IF(LSCALC) THEN
          IF (LECMWF) THEN

! grib format

            IESCA=NULUSR3
            WRITE(NULOUT,9910)
            WRITE(NULOUT,9915) IESCA
            OPEN(IESCA,FORM='UNFORMATTED')
            WRITE(IESCA) 1
            CALL EWRTLLCZ (IESCA,SCALP)
            CLOSE(IESCA)
          ELSE

! FA Format

            WRITE(NULOUT,'('' >> Sub SUESCAL: ecriture fic FA'')')
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              DO JN=0,NCPL4M(IM)-1
                INM=NESM0(IM)+JN
                IN =INT(JN/4)
                ZMFACT=REAL(2**(MIN(1,IM)))*REAL(2**(MIN(1,IN)))
                DO JLEV=1,NFLEVG
                  SPVOR(JLEV,INM)=SPVOR(JLEV,INM)
     &            *RLEPDIM(NPME(IM)+IN)
     &            *RLEPDIM(NPME(IM)+IN)*RLEPDIM(NPME(IM)+IN)
                  SPDIV(JLEV,INM)=SPDIV(JLEV,INM)
     &            *RLEPDIM(NPME(IM)+IN)
     &            *RLEPDIM(NPME(IM)+IN)*RLEPDIM(NPME(IM)+IN)
                ENDDO
              ENDDO
            ENDDO
            CALL ECAININ(ZSCAL)
            CALL EWRTSV(ZSCAL,NVADIM,0)
          ENDIF
        ENDIF
      ENDIF
!      -----------------------------------------------------------
 9910 FORMAT(' >> Subroutine SUESCAL <<')
 9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
      RETURN
      END SUBROUTINE SUESCAL
