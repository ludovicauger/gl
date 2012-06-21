      SUBROUTINE SUSCAL


      USE YOMDIM   , ONLY : NFLEVL   ,NSMAX    ,NUMP     ,LSPO3    ,
     &            NFD2D
      USE YOMDIMO  , ONLY : NOBTOV
      USE YOMDYN   , ONLY : SIDELP   ,REFGEO   ,SITR     ,SIQR     ,
     &            SIRPRG   ,SIRPRN
      USE YOMLUN   , ONLY : NULOUT
      USE YOMCT0   , ONLY : NCONF    ,NCNTVAR  ,LGUESS
      USE YOMSENS  , ONLY : NPSCAL   ,LOROCTV
      USE YOMCST   , ONLY : RCPD     ,RLVTT
      USE YOMLAP   , ONLY : NASM0    ,MYMS     ,RLAPIN   ,RLAPDI
      USE YOMSP    , ONLY : SPA3     ,SPA2     ,SPVOR    ,SPDIV    ,
     &            SPT      ,SPQ      ,SPO3     ,SPSP     ,SPOR
      USE YOMCVA   , ONLY : NVADIM   ,SCALP    ,SCALPSQRT,SCALP_DV ,
     &            SCALPSQRT_DV       ,NVATOVV
      USE YOMVAR   , ONLY : LTOVSCV
      USE YOMLCZ   , ONLY : NLANNORM ,COEQTERM ,LSCALC
      USE YOMMP    , ONLY : MYPROC   ,MYLEVS   ,NPSP
      USE YOMGRB   , ONLY : NSEC1
      USE YOMCT0B  , ONLY : LECMWF
      USE YOMCAIN  , ONLY : CAININ
      USE YOM_DISTRIBUTED_VECTORS
      USE YOMTVRAD , ONLY : TOVSCVX

#ifdef DOC

!**** *SUSCAL*  - Initialize scalar product for variational job

!     Purpose.
!     --------
!           Initialize scalar product used for e.g. the minimization
!        and testing of adjoints.
!**   Interface.
!     ----------
!        *CALL* *SUSCAL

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
!        Mats Hamrud and Philippe Courtier  *ECMWF*

!     Modifications.
!     --------------
!     Original    87-10-15
!     W.HECKLEY   91-02-20
!     R.Buizza    92-02-25 : For computation of optimal pert
!     P.Courtier  92-06-15 : Bug if NLOSP=1
!     W.HECKLEY   92-09-22 : Provision for NCNTVAR=3
!     L.Labbe     93-04-13 : Term for orography in S.W.
!     F.Rabier    93-12-10 : For configutaion 801
!     L.Isaksen   95-06-06 : Reordering of spectral arrays
!     M.Hamrud    95-12-12 : Prep. for distr.mem.
!     M.Hamrud    95-12-15 : Remove  NCNTVAR=3
!     L.Isaksen   96-02-20 : Adapted for Message Passing
!     R.Buizza    96-03-08 : More norm choices for conf 601 (SVs)
!     R.B. & J.F.Mahfouf 96-03-08 : Wq weights for conf 601 (SVs)
!     R. Buizza   96-07-31 : Wq weights written in GRIB (conf 601)
!     E.Andersson 96-08-01 : Precalculate SQRT(SCALP)
!     E.Holm      97-12-15 : Ozone included 
!     M.Hamrud    98-01-10 : Scalp etc. also as distributed vectors
!     M.Hamrud    98-03-06 : Stop over-writing spectral orography 
!     E.Andersson 98-07-06 : TOVS control variable
!     T. Bergot   98-08    : SCALP in FA format (601)
!    ----------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL ZSCAL(NVADIM)

!*       1.    Initialize spectral array (used as work space).
!              -----------------------------------------------

!*       1.0   DEFAULT VALUES.

      SPA3(:,:,:) = 1.0
      IF(NPSP.EQ.1) THEN       ! I have surface pressure on my processor
        IF(LOROCTV)THEN
          SPA2(:,:)   = 1.0
        ELSE
          SPA2(:,1:NFD2D)=1.0
        ENDIF
      ENDIF
      IF(LTOVSCV) TOVSCVX(:,:)=1.0

!     Energy in configuration 601 - Modification Roberto Buizza
!     - if NLANNORM=1 norm=total energy with q-term
!     - if NLANNORM=2 norm=kinetic energy
!     - if NLANNORM=3 norm=squared vorticity
!     - if NLANNORM=4 norm=squared stream-function
!     - if NLANNORM=5 norm=rotational kinetic energy
!     - if NLANNORM=6 norm=analytical function (to be coded)

!*       1.1  SCALAR PRODUCT ENERGY 3D

      IF((NCONF.EQ.101.AND..NOT.LGUESS).OR.
     &   (NCONF.EQ.131.AND..NOT.LGUESS).OR.
     & ANY(SPREAD(NCONF,1,7).EQ.(/1,301,351,401,501,601,801/))) THEN
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZMFACT=1.+REAL(MIN(1,IM))
          DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
              INM=NASM0(IM)+(JN-IM)*2+JIR
              DO JLEV=1,NFLEVL
                ILEV=MYLEVS(JLEV)
                IF(NCONF.EQ.601) THEN
                  IF(NLANNORM.EQ.1) THEN
                    SPVOR(JLEV,INM)=-ZMFACT
     &                              *RLAPIN(JN)*SIDELP(ILEV)/2.
                    SPDIV(JLEV,INM)=-ZMFACT
     &                              *RLAPIN(JN)*SIDELP(ILEV)/2.
                    SPT(JLEV,INM)=ZMFACT
     &                            *RCPD*SIDELP(ILEV)/SITR/2.
                    SPQ(JLEV,INM)=COEQTERM*ZMFACT
     &                            *( (RLVTT**2)/(RCPD*SITR) )
     &                            *SIDELP(ILEV)/2.
                    IF (LSPO3) THEN
                      SPO3(JLEV,INM)=0.
                    ENDIF
                  ELSEIF(NLANNORM.EQ.2) THEN
                    SPVOR(JLEV,INM)=-ZMFACT
     &                              *RLAPIN(JN)*SIDELP(ILEV)/2.
                    SPDIV(JLEV,INM)=-ZMFACT
     &                              *RLAPIN(JN)*SIDELP(ILEV)/2.
                    SPT(JLEV,INM)=0.
                    SPQ(JLEV,INM)=0.
                    IF (LSPO3) THEN
                      SPO3(JLEV,INM)=0.
                    ENDIF
                  ELSEIF(NLANNORM.EQ.3) THEN
                    SPVOR(JLEV,INM)=-ZMFACT
     &                              *SIDELP(ILEV)/2.
                    SPDIV(JLEV,INM)=0.
                    SPT(JLEV,INM)=0.
                    SPQ(JLEV,INM)=0.
                    IF (LSPO3) THEN
                      SPO3(JLEV,INM)=0.
                    ENDIF
                  ELSEIF(NLANNORM.EQ.4) THEN
                    SPVOR(JLEV,INM)=+ZMFACT
     &                              *(RLAPIN(JN)**2)*SIDELP(ILEV)/2.
                    SPDIV(JLEV,INM)=0.
                    SPT(JLEV,INM)=0.
                    SPQ(JLEV,INM)=0.
                    IF (LSPO3) THEN
                      SPO3(JLEV,INM)=0.
                    ENDIF
                  ELSEIF(NLANNORM.EQ.5) THEN
                    SPVOR(JLEV,INM)=-ZMFACT
     &                              *RLAPIN(JN)*SIDELP(ILEV)/2.
                    SPDIV(JLEV,INM)=0.
                    SPT(JLEV,INM)=0.
                    SPQ(JLEV,INM)=0.
                    IF (LSPO3) THEN
                      SPO3(JLEV,INM)=0.
                    ENDIF
                  ELSEIF(NLANNORM.EQ.6) THEN
                    SPVOR(JLEV,INM)=1.
                    SPDIV(JLEV,INM)=1.
                    SPT(JLEV,INM)=1.
                    SPQ(JLEV,INM)=1.
                    IF (LSPO3) THEN
                      SPO3(JLEV,INM)=0.
                    ENDIF
                  ENDIF
                ELSE
                  SPVOR(JLEV,INM)=-ZMFACT
     &                            *RLAPIN(JN)*SIDELP(ILEV)/2.
                  SPDIV(JLEV,INM)=-ZMFACT
     &                            *RLAPIN(JN)*SIDELP(ILEV)/2.
                  SPT(JLEV,INM)=ZMFACT
     &                            *RCPD*SIDELP(ILEV)/SITR/2.
                  IF(NCONF.EQ.801) THEN
                    SPQ(JLEV,INM)=0.
                  ELSE
                    SPQ(JLEV,INM)=ZMFACT
     &                            *RLVTT*SIDELP(ILEV)/SIQR/2.
                  ENDIF
                  IF (LSPO3) THEN
                    SPO3(JLEV,INM)=0.
                  ENDIF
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
              IF(NCONF.EQ.601) THEN
                IF(NLANNORM.EQ.1) THEN
                  SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/2.
                ELSEIF(NLANNORM.GT.1.AND.NLANNORM.LE.5) THEN
                  SPSP(INM)=0.
                ELSEIF(NLANNORM.EQ.6) THEN
                  SPSP(INM)=1.
                ENDIF
              ELSE
                SPSP(INM)=ZMFACT*SIRPRG/SIRPRN/2.
              ENDIF
            ENDDO
          ENDDO      
        ENDDO  
      ENDIF
!*       1.2   VORTICITY EQUATION MODEL
!           (SCALAR PRODUCT ENSTROPHY OR ENERGY)

      IF(ANY(SPREAD(NCONF,1,6).EQ.(/122,202,322,422,522,622/))) THEN
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZMFACT=1.+REAL(MIN(1,IM))
          DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
              INM=NASM0(IM)+(JN-IM)*2+JIR
              SPVOR(1,INM)=-ZMFACT*RLAPIN(JN)/2.
              SPDIV(1,INM)=0.
              IF (NPSP.EQ.1) SPSP (  INM)=0.
            ENDDO
          ENDDO      
        ENDDO  
      ENDIF

!*       1.3   SHALLOW-WATER

      IF(ANY(SPREAD(NCONF,1,7).EQ.(/121,201,321,421,521,621,821/))) THEN
        IF(NPSCAL.EQ.1)THEN
!        --- SCALAR PRODUCT ENERGY ---
          ZRGEO=REFGEO
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZMFACT=1.+REAL(MIN(1,IM))
            DO JIR=0,MIN(1,IM)
              DO JN=IM,NSMAX
                INM=NASM0(IM)+(JN-IM)*2+JIR
                SPVOR(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/2.
                SPDIV(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/2.
                IF (NPSP.EQ.1) THEN
                  SPSP (  INM)= ZMFACT/2.
                  IF(LOROCTV)THEN
                    SPOR( INM)= ZMFACT/2.
                  ENDIF
                ENDIF
              ENDDO
            ENDDO      
          ENDDO  
        ELSEIF(NPSCAL.EQ.2)THEN
          DO JMLOC=1,NUMP
            IM=MYMS(JMLOC)
            ZMFACT=1.+REAL(MIN(1,IM))
            DO JIR=0,MIN(1,IM)
              DO JN=IM,NSMAX
                INM=NASM0(IM)+(JN-IM)*2+JIR
                SPVOR(1,INM)= ZMFACT
                SPDIV(1,INM)= ZMFACT
                IF (NPSP.EQ.1) THEN
                  SPSP (  INM)= ZMFACT
                  IF(LOROCTV)THEN
                    SPOR( INM)= ZMFACT
                  ENDIF
                ENDIF
              ENDDO
            ENDDO      
          ENDDO  
        ENDIF
      ENDIF

!*       1.4   LINEAR GRAVITY WAVE
!           (SCALAR PRODUCT ENERGY)

      IF(ANY(SPREAD(NCONF,1,6).EQ.(/123,203,323,423,523,623/))) THEN
        ZRGEO=1.E+5
        DO JMLOC=1,NUMP
          IM=MYMS(JMLOC)
          ZMFACT=1.+REAL(MIN(1,IM))
          DO JIR=0,MIN(1,IM)
            DO JN=IM,NSMAX
              INM=NASM0(IM)+(JN-IM)*2+JIR
              SPDIV(1,INM)=-ZMFACT*RLAPIN(JN)*ZRGEO/2.
              IF (NPSP.EQ.1) SPSP (  INM)= ZMFACT/2.
            ENDDO
          ENDDO      
        ENDDO  
      ENDIF

!*       1.5   3-D VARIATIONAL JOB

      IF(NCONF.EQ.151.OR.(NCONF.EQ.101.AND.LGUESS)
     &               .OR.(NCONF.EQ.131.AND.LGUESS)) THEN
!        COMPUTE INNER PRODUCT FOR JG - grid point computations

        IF (NCNTVAR.EQ.1) THEN
          CALL SCALJGG
        ENDIF  
!        COMPUTE INNER PRODUCT FOR JG - spectral space computations

        CALL SCALJGS

      ENDIF

!     1.6    Kalman filter
!            -------------

      IF (NCONF/100.EQ.3.AND.NCONF.NE.351) THEN
        SPA3(:,:,:) = 1.0
        IF (NPSP.EQ.1) SPA2(:,:) = 1.0
      ENDIF

!      -----------------------------------------------------------

!*       2.    Initialize scalar product array.
!              --------------------------------


      CALL CAININ (SCALP)

!     2.1   For nconf=801, scalp multiplied by 2 to get the gradient equal to
!           the final difference field at nstep=nstop
!           J=SCALP*(Xnstop - Xref)**2 ===> GradJ = Xnstop - Xref

      IF (NCONF.EQ.801) THEN
        SCALP(:)=2.0*SCALP(:)
      ENDIF

!*    2.2   Check positivness.

      IF(NVADIM.GT.0.) THEN
        IF(MINVAL(SCALP(:)).LT.0.)THEN
          CALL ABOR1('SUSCAL:SCALP NEGATIVE')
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

            IOMASTER=1
            IF(MYPROC.EQ.IOMASTER) THEN
              IRET=0
              CALL PBOPEN(IESCA,'scalw','W',IRET)
              IF(IRET.NE.0) THEN
                WRITE(NULOUT,'('' >> Sub SUSCAL: PBOPEN FAILED'',
     &                       '' on scalw'')')
                WRITE(NULOUT,'(''                IRET='',I10)') IRET
                CALL ABOR1('SUSCAL: PBOPEN ERROR')
              ENDIF

!     Set some local sectors: set the singular vector number NSEC1(42),
!     and the ritz value NSEC1(54,55) to 0

              NSEC1(42)=0
              NSEC1(54)=0
              NSEC1(55)=0

!     Write using wrtllcz subroutine

              CALL WRTLLCZ(IESCA,SCALP)
              IRET=0
              CALL PBCLOSE(IESCA,IRET)
              IF(IRET.NE.0) THEN
                WRITE(NULOUT,'('' >> Sub SUSCAL: PBSCLOSE FAILED'',
     &                       '' on scalw'')')
                WRITE(NULOUT,'(''                IRET='',I10)') IRET
                CALL ABOR1('SUSCAL: PBSCLOSE ERROR')
                WRITE(NULOUT,'(''                IRET='',I10)') IRET
              ENDIF
            ENDIF
          ELSE

! FA format

            WRITE(NULOUT,'('' >> Sub SUSCAL: ecriture fic FA'')')
            DO JMLOC=1,NUMP
              IM=MYMS(JMLOC)
              ZMFACT=1.+REAL(MIN(1,IM))
              DO JIR=0,MIN(1,IM)
                DO JN=IM,NSMAX
                  INM=NASM0(IM)+(JN-IM)*2+JIR
                  DO JLEV=1,NFLEVL
                    ILEV=MYLEVS(JLEV)
                    SPVOR(JLEV,INM)=SPVOR(JLEV,INM)
     &                              *RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)
                    SPDIV(JLEV,INM)=SPDIV(JLEV,INM)
     &                              *RLAPDI(JN)*RLAPDI(JN)*RLAPDI(JN)
                  ENDDO
                ENDDO
              ENDDO
            ENDDO
            CALL CAININ(ZSCAL)
            CALL WRTSV(ZSCAL,NVADIM,0)
          ENDIF
        ENDIF
      ENDIF
!      -----------------------------------------------------------
 9910 FORMAT(' >> Subroutine SUSCAL <<')
 9915 FORMAT(' - write SCALP in unit IESCA= ',I3)
!      -----------------------------------------------------------
      RETURN
      END SUBROUTINE SUSCAL
