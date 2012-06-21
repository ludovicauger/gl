      SUBROUTINE ECHKEVO(KSTEP,PSTEP)


      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NFLEV    ,NFTHER   ,
     &            NFPASS   ,NFLSUR   ,NSPEC2
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR3
      USE YOMCT0   , ONLY : CNMEXP   ,NSTOP    ,LELAM
      USE YOMCT2   , ONLY : NSTAR2
      USE YOMOP    , ONLY : CNMCA
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMDYN   , ONLY : NLOSP
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMGC    , ONLY : GELAM    ,GELAT    ,GM       ,GNORDL   ,
     &            GNORDM
      USE YOMSP    , ONLY : SPVOR    ,SPDIV    ,SPHV     ,SPSV     ,SPSP
      USE YOMCHK   , ONLY : LECHKTND ,LECHKPS  ,NXCHK    ,NYCHK    ,
     &            NNFCHK   ,TENDCHK  ,NFRQCHK  ,NFLDCHK  ,NGPCHK   ,
     &            NLENCHK  ,NGRPO

#ifdef DOC

!**** *ECHKEVO*  Writes certain gridpoint values and horizontal RMS tendencies
!                to file for diagnostics. (works from global spectral arrays)

!     Purpose.
!     --------
!     Time evolution diagnostics

!**   Interface.
!     ----------
!        *CALL* *ECHKEVO(KSTEP,PSTEP)*

!        Explicit arguments :
!        --------------------
!        KSTEP: current step
!        PSTEP: timestep

!        Implicit arguments :
!        --------------------
!        None

!     Method.
!     -------

!     Externals.
!     ----------
!       SPEREESM/ESPEREESM, SPEUVSM/ESPVDDUV : inverse spectral transforms
!       EINTFAC : Aladin interface routine

!     Reference.
!     ----------
!       ARPEGE/ALADIN DOCUMENTATION

!     Author.
!     -------
!       Gabor Radnoti GMAP/MICECO

!     Modifications.
!     --------------
!        Original : 92-12-24
!        D. Giard : 94-09-15 computing mean absolute tendency
!                            YEMCTEND moved to YEMCHK
!        D. Giard : 95-02-20 tendency diagnostics optional (LECHKTND)
!        D. Giard : 95-04-13 correction for pole points
!        L. Isaksen : 95-06-06 reordering of spectral arrays
!        D. Giard : 95-12-04 LECHKPS to get Ps instead of ln(Ps)
!        D. Giard : 96-01-29 more informations about geometry
!        G. Ganev : 98-04-29 bug in call ESPVDUV: missing CDCONF
!        Modified 98-08-10 by K. YESSAD: removal of LRPOLE option.
!         - removal of LRPOLE in YOMCT0.
!         - removal of LRPOLE in 'CALL SPEUVSM' and .FALSE. in 'CALL SPEREESM'.
!     ------------------------------------------------------------------
#endif
      IMPLICIT LOGICAL(L)
      REAL ZDIAG(NLENCHK),ZGEOM(5*NGPCHK+1)
      REAL ZSPEC(NSPEC2),ZSPVOR(NSPEC2),ZSPDIV(NSPEC2),ZSPDUMY(NSPEC2)
      REAL ZREEL(NBDYSZ),ZREDUMY(NBDYSZ)
      REAL ZUVM(NFLEV,2)
      INTEGER IDATEF(11),IDOC(7+NFLDCHK+2*NGPCHK)
      CHARACTER CLFNAM*16,CLF1*5,CLF2*4,CLF3*7,CLNOMA*16,CLNSTEP*4

!           0. Initial set up of local arrays
!              ------------------------------

      DO J=1,NLENCHK
        ZDIAG(J)= 0.
      ENDDO

!           1. Open output file at initial time step
!              -------------------------------------

      IF (KSTEP.EQ.NSTAR2) THEN
! Open file
        INIMES = 1
        INBARP = NSTOP+4
        INBARI = 0
        CLF1= 'ICMSH'
        CLF2= CNMEXP(1:4)
        CLF3= 'CHKOUT2'
        WRITE(CLFNAM,'(A5,A4,A7)') CLF1,CLF2,CLF3
        CALL FAITOU(IREP,NULUSR3,.TRUE.,CLFNAM,'UNKNOWN',
     &              .TRUE.,.TRUE.,INIMES,INBARP,INBARI,CNMCA)
! Date
        IDATEF(1) = NINDAT/10000
        IDATEF(2) = (NINDAT-10000*IDATEF(1))/100
        IDATEF(3) = NINDAT-10000*IDATEF(1)-100*IDATEF(2)
        IDATEF(4) = NSSSSS/3600
        IDATEF(5) = 0
        IDATEF(6) = 1
        IDATEF(7) = 0
        IDATEF(8) = 0
        IDATEF(9) = 1
        IDATEF(10)= 0
        IDATEF(11)= 0
        CALL FANDAR(IREP,NULUSR3,IDATEF)
! Required diagnostics
        IDOC(1)= NFRQCHK
        IDOC(2)= NFLDCHK
        IDOC(3)= NGPCHK
        IDOC(4)= NFLEV
        IDOC(5)= NFTHER
        IDOC(6)= NFPASS
!C check conversion from ln(Ps) to Ps
        ILOSP= NLOSP
        IF (LECHKPS) ILOSP= 1  
        IDOC(7)= ILOSP
        LECHKPS= LECHKPS .AND. ILOSP.GT.NLOSP
!C fields and gridpoints
        DO JF=1,NFLDCHK
          IDOC(JF+7)= NNFCHK(JF)
        ENDDO
        DO J=1,NGPCHK
          IDOC(2*J-1+7+NFLDCHK)= NXCHK(J)
          IDOC(2*J  +7+NFLDCHK)= NYCHK(J)
        ENDDO
        CLNOMA='REDOCU0000000000'
        CALL FAISAN(IREP,NULUSR3,CLNOMA,IDOC,7+NFLDCHK+2*NGPCHK)
! Time-step
        CLNOMA='RESTEP0000000000'
        CALL FAISAN(IREP,NULUSR3,CLNOMA,PSTEP,1)
! Geometry
        DO J=1,NGPCHK
          INR= NXCHK(J)+NSTAGP(NYCHK(J)) 
          ZGEOM(J         )= GELAM (INR)
          ZGEOM(J+  NGPCHK)= GELAT (INR)
          ZGEOM(J+2*NGPCHK)= GM    (INR)
          ZGEOM(J+3*NGPCHK)= GNORDL(INR)
          ZGEOM(J+4*NGPCHK)= GNORDM(INR)
        ENDDO
        ZGEOM(5*NGPCHK+1)= 0.
        CLNOMA='REGEOM0000000000'
        CALL FAISAN(IREP,NULUSR3,CLNOMA,ZGEOM,5*NGPCHK+1)

        NGRPO= 0
        DO JGL=1,NDGL
          NGRPO = NGRPO + NLOEN(JGL)
        ENDDO
        WRITE(NULOUT,*) ' TOTAL NUMBER OF GRIDPOINTS : ',NGRPO
        WRITE(NULOUT,*) '  '
      ENDIF

!              Loop over 2d fields
!              -------------------

      DO JF=1,NFLDCHK

        LLCOP= .FALSE.
        LLSPR= .FALSE.

!           2. Copy required spectral fields
!              -----------------------------

        IFLD= NNFCHK(JF)
        ILEV= MOD(IFLD,NFLEV)
        ITYP= 1 + (IFLD-1)/NFLEV
        IF (ILEV.EQ.0) ILEV= NFLEV

! vorticity:
        IF (ITYP.EQ.1) THEN
          LLCOP= .TRUE.
          LLSPR= .TRUE.
          DO JSE=1,NSPEC2
            ZSPEC(JSE)= SPVOR(ILEV,JSE)
          ENDDO

! divergence:
        ELSEIF (ITYP.EQ.2) THEN
          LLCOP= .TRUE.
          LLSPR= .TRUE.
          DO JSE=1,NSPEC2
            ZSPEC(JSE)= SPDIV(ILEV,JSE)
          ENDDO

! u:
        ELSEIF (ITYP.EQ.3) THEN
          IF (LELAM) THEN
            LLCOP= .TRUE.
            LLSPR= .TRUE.
            CALL EINTFAC(ZUVM,1)
            ZUM= ZUVM(ILEV,1)
            ZVM= ZUVM(ILEV,2)
            DO JSE=1,NSPEC2
              ZSPVOR(JSE)= SPVOR(ILEV,JSE)
              ZSPDIV(JSE)= SPDIV(ILEV,JSE)
            ENDDO
            CALL ESPVDUV('A',1,1,ZSPVOR,ZSPDIV,ZUM,ZVM)
            CALL EINTFAC(ZUVM,-1)
          ELSE
            LLCOP=.TRUE.
            CALL SPEUVSM(SPVOR(ILEV,1),SPDIV(ILEV,1),ZREEL,ZREDUMY,
     &       NFLSUR,1,1)
          ENDIF

! v:
        ELSEIF (ITYP.EQ.4) THEN
          IF (LELAM) THEN
            LLCOP= .TRUE.
            LLSPR= .TRUE.
            CALL EINTFAC(ZUVM,1)
            ZUM= ZUVM(ILEV,1)
            ZVM= ZUVM(ILEV,2)
            DO JSE=1,NSPEC2
              ZSPVOR(JSE)= SPVOR(ILEV,JSE)
              ZSPDIV(JSE)= SPDIV(ILEV,JSE)
            ENDDO
            CALL ESPVDUV('A',1,1,ZSPVOR,ZSPDIV,ZUM,ZVM)
            CALL EINTFAC(ZUVM,-1)
          ELSE
            LLCOP= .TRUE.
            CALL SPEUVSM(SPVOR(ILEV,1),SPDIV(ILEV,1),ZREDUMY,ZREEL,
     &       NFLSUR,1,1)
          ENDIF

! thermodynamic variables:
        ELSEIF (ITYP.LE.(4+NFTHER)) THEN
          LLCOP= .TRUE.
          LLSPR= .TRUE.
          DO JSE=1,NSPEC2
            ZSPEC(JSE)= SPHV(ILEV,JSE,ITYP-4)
          ENDDO

! passive scalars:
        ELSEIF (ITYP.LE.(4+NFTHER+NFPASS)) THEN
          LLCOP= .TRUE.
          LLSPR= .TRUE.
          DO JSE=1,NSPEC2
            ZSPEC(JSE)= SPSV(ILEV,JSE,ITYP-4-NFTHER)
          ENDDO

! surface pressure:
        ELSEIF (IFLD.EQ.1+(4+NFTHER+NFPASS)*NFLEV) THEN
          LLCOP= .TRUE.
          LLSPR= .TRUE.
          DO JSE=1,NSPEC2
            ZSPEC(JSE)= SPSP(JSE)
          ENDDO
        ENDIF

!           3. Inverse spectral transform
!              --------------------------

        IF (LLSPR) THEN
          IF (LELAM) THEN
            CALL ESPEREESM(1,1,ZSPEC,ZREEL)
          ELSE
            CALL SPEREESM(1,1,ZSPEC,ZREEL)
          ENDIF
        ENDIF

! from ln(Ps) to Ps, if required
        IF (IFLD.EQ.1+(4+NFTHER+NFPASS)*NFLEV .AND. LECHKPS) THEN
          DO JGL=1,NDGL
            DO JLON=1,NLOEN(JGL)
              INR= JLON+NSTAGP(JGL) 
              ZREEL(INR)= EXP(ZREEL(INR))
            ENDDO
          ENDDO
        ENDIF

        IF  (LLCOP) THEN

!           4. Pick up gridpoint values
!              ------------------------

          DO J=1,NGPCHK
            IND= 2*NFLDCHK + (JF-1)*NGPCHK + J
            INR= NXCHK(J)+NSTAGP(NYCHK(J))
            ZDIAG(IND)= ZREEL(INR)
          ENDDO

!           5. Global tendency diagnostics
!              ---------------------------

!   1/ ROOT-MEAN-SQUARE TENDENCY  2/ MEAN ABSOLUTE TENDENCY

          ZSUMR= 0.
          ZSUMA= 0.
          IF (LECHKTND) THEN
            DO JGL=1,NDGL
              DO JLON=1,NLOEN(JGL)
                INZ= (JF-1)*NDGL*NDLON + (JGL-1)*NDLON + JLON
                INR= JLON+NSTAGP(JGL) 
                IF (KSTEP.GT.0) THEN
                  ZSUMR= ZSUMR +    (ZREEL(INR)-TENDCHK(INZ))**2
                  ZSUMA= ZSUMA + ABS(ZREEL(INR)-TENDCHK(INZ))
                ENDIF
                TENDCHK(INZ)= ZREEL(INR)
              ENDDO
            ENDDO
          ENDIF
          IND= 2*JF-1
          ZDIAG(IND  )= SQRT(ZSUMR/REAL(NGRPO))
          ZDIAG(IND+1)= ZSUMA/REAL(NGRPO)

        ENDIF

      ENDDO

!           6. Write out for diagnostics
!              -------------------------

      WRITE(CLNSTEP,'(I4)') KSTEP
      CLNOMA='RE'//CLNSTEP//'0000000000'
      CALL FAISAN(IREP,NULUSR3,CLNOMA,ZDIAG,NLENCHK)
      IF (KSTEP.EQ.NSTOP) CALL FAIRME(IREP,NULUSR3,'UNKNOWN')

      RETURN
      END SUBROUTINE ECHKEVO
