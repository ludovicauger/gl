      SUBROUTINE EWRPLPPSM(CDCONF)

!**** *EWRPLPPSM*  - WRITES OUT THE PRESSURE LEVEL POST-PROCESSED FIELDS
!                 OF ALADIN

!     PURPOSE.
!     --------
!        CODE IN GRIB FORMAT AND WRITE OUT TO AN ARPEGE FILE
!        THE PRESSURE LEVEL POST-PROCESSED FIELDS OF ALADIN

!**   INTERFACE.
!     ----------
!        *CALL* *EWRPLPPSM(CDCONF)

!        EXPLICIT ARGUMENTS :     CDCONF - CONFIGURATION OF CALL
!        --------------------


!        IMPLICIT ARGUMENTS :      THE SPECTRAL ARRAY.
!        --------------------      the post-processed array(s)

!     METHOD.
!     -------
!        SEE DOCUMENTATION

!     EXTERNALS.
!     ----------
!        ESPVDUV  calculation of u and v from vor and div in spectral space

!     REFERENCE.
!     ----------
!        Documentation ARPEGE/aladin

!     AUTHOR.
!     -------
!        ION and M.Janousek

!     MODIFICATIONS.
!     --------------
!        ORIGINAL : 92-09 (Based on WRPLPP)
!        94-05-09 by R. Bubnova: a bell shape anti-snake filter
!        Modified : 95-06-12  F90-LD
!                   96-02-01 A. Horanyi, reordering of spectral arrays
!     ------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT   ,NPPPSH   ,NULFPOS
      USE YOMCT0   , ONLY : CFPNCF   ,NCONF    ,LFDBOP   ,LRPOLE   ,
     &            LMDYPP   ,LMESSP
      USE YOMCT1   , ONLY : LRFILAF
      USE YOMCT3   , ONLY : NSTEP
      USE YOMDIM   , ONLY : NDGL     ,NDGLG    ,NDGSA    ,NDLON    ,
     &            NFLEV    ,NFPASS   ,NFLSUR   ,NMSMAX   ,NSMAX    ,
     &            NSPEC2   ,NS3D     ,NS2D     ,NSAUX    ,NUMP
      USE YOMLAP   , ONLY : MYMS
      USE YOMSP    , ONLY : SPAUX    ,SPVOR    ,SPDIV    ,SPT      ,
     &            SPQ      ,SPSV     ,SPSP
      USE YOMDYN   , ONLY : TSTEP
      USE YEMDYN   , ONLY : RBELL1   ,RBELL2
      USE YOMOP    , ONLY : CFNPL    ,CNMCA    ,LINC
      USE YOMPPC   , ONLY : M3DSPP   ,MPLEV    ,NO3DSP   ,NOPLEV   ,
     &            LMSLP    ,LMOVIE
      USE YOMRIP   , ONLY : NINDAT   ,NSSSSS
      USE YOMVAR   , ONLY : NSIM4D
      USE YOMGEM   , ONLY : NLOEN    ,NSTAGP   ,NBDYSZ
      USE YOMGC    , ONLY : GM
      USE YOMPPDY  , ONLY : CILIPDY  ,NFPPYU   ,NCOMPDY  ,NDYLSTP  ,
     &            LWPDYPP  ,LWPDYDI
      USE YEMLAP   , ONLY : NCPLM    ,NESM0

      IMPLICIT LOGICAL(L)

      CHARACTER*1 CDCONF
      CHARACTER CLFNSH*16
      CHARACTER CLINC*4
      CHARACTER CLPAS*16
      LOGICAL LLSCVA(NFPASS+1)
      REAL ZREEA(NDLON*NDGLG)
      REAL ZREEB3(NBDYSZ,NFLEV)
      REAL ZREEB2(NBDYSZ)
      REAL ZUCOM(NFLSUR,NSPEC2), ZVCOM(NFLSUR,NSPEC2)
      REAL ZSUCOM(NSPEC2),ZSVCOM(NSPEC2)
      REAL ZREEU(NBDYSZ,NFLEV)
      REAL ZREEV(NBDYSZ,NFLEV)
      REAL ZMREEU(NBDYSZ)
      REAL ZMREEV(NBDYSZ)
      REAL ZUPHYS(NDLON*NDGL), ZVPHYS(NDLON*NDGL)
      REAL ZREAL(NDLON*NDGLG)
      REAL ZFPDAT(NSPEC2)
      INTEGER IDATEF(11)

!     ------------------------------------------------------------------

      IF (LMESSP) THEN
         CALL EWRPLPPDM(CDCONF)
        RETURN
      ENDIF

!*       1.    PREPARATIONS.
!              --------------



!*       1.1   OPEN FILES.

      IF (LMOVIE) GOTO 130
      IREP=0
      CLFNSH=CFNPL
      IF (NSTEP.LT.0) THEN
        CLFNSH(10:10)='-'
        IINC=ABS(NSTEP)
      ELSEIF (NCONF/100.EQ.1) THEN
        IMTS=NINT(REAL(NSTEP)*TSTEP/60.)
        IINC=(IMTS/60)*100+MOD(IMTS,60)
      ELSEIF (LINC) THEN
        IINC=NINT(REAL(NSTEP)*TSTEP/3600.)
      ELSE
        IINC=NSTEP
      ENDIF
      WRITE(CLFNSH(7:9),'(I3.3)') NSIM4D
      WRITE(CLFNSH(11:14),'(I4.4)') IINC
      WRITE(UNIT=NULOUT,FMT='('' WRITE P-L. DATA ON FILE '',A16)')
     &      CLFNSH
      INBARP = NFLEV * NS3D + NS2D
      INIMES = 1
      INBARI = 0
      CALL FAITOU(IREP,NPPPSH,.TRUE.,CLFNSH,'UNKNOWN',.TRUE.,.TRUE.,
     &            INIMES,INBARP,INBARI,CNMCA)
      CALL LFIMST(IREP,NPPPSH,.FALSE.)

!*       1.2   DECIDE ON SUITABLE TIME UNIT.

      ISEC=NSTEP*TSTEP

!    YEAR
      IDATEF(1) = NINDAT / 10000
!    MONTH
      IDATEF(2) = (NINDAT - 10000*IDATEF(1) ) / 100
!    DAY IN THE MONTH
      IDATEF(3) = NINDAT - 10000*IDATEF(1) - 100*IDATEF(2)
!    HOUR IN THE DAY   (0 OR 12)
      IDATEF(4) = NSSSSS / 3600
!    MINUTE IN THE HOUR  (0)
      IDATEF(5) = 0

      ISEC=ISEC/3600
      IF (ISEC.LE.0) THEN
!  ANALYSE INITIALISEE
        IDATEF(6) = 1
        IDATEF(7) = 0
        IDATEF(8) = 0
        IDATEF(9) = 1
      ELSE
!  PREVISION A N HEURES D ECHEANCE (OU A N JOURS)
        IF (ISEC.LT.65000) THEN
          IDATEF(6) = 1
          IDATEF(7) = ISEC
        ELSE
          IDATEF(6) = 2
          IDATEF(7) = ISEC/24
        ENDIF
        IDATEF(8) = 0
        IDATEF(9) = 10
      ENDIF
      IDATEF(10) = 0
      IDATEF(11) = 0
      CALL FANDAR(IREP,NPPPSH,IDATEF)

!*       1.3   CHECK WHICH PARAMETRS REQUESTED.
 130  CONTINUE
      LLMSLP=.FALSE.
      LLVOR=.FALSE.
      LLDIV=.FALSE.
      LLTEMP=.FALSE.
      LLGEOP=.FALSE.
      LLVWND=.FALSE.
      LLSHUM=.FALSE.
      LLRHUM=.FALSE.
      IF (LMSLP) LLMSLP=.TRUE.
      DO JVAR=1,NFPASS
        LLSCVA(JVAR)=.FALSE.
      ENDDO
      DO J=1,NO3DSP
        IF(M3DSPP(J).EQ.129) LLGEOP=.TRUE.
        IF(M3DSPP(J).EQ.130) LLTEMP=.TRUE.
        IF(M3DSPP(J).EQ.133) LLSHUM=.TRUE.
        IF(M3DSPP(J).EQ.135) LLVWND=.TRUE.
        IF(M3DSPP(J).EQ.138) LLVOR=.TRUE.
        IF(M3DSPP(J).EQ.155) LLDIV=.TRUE.
        IF(M3DSPP(J).EQ.157) LLRHUM=.TRUE.
        DO JVAR=1,NFPASS
          IF(M3DSPP(J).EQ.(300+JVAR))      LLSCVA(JVAR)=.TRUE.
        ENDDO
      ENDDO

!      -----------------------------------------------------------

!*       2.    WRITE DATA ON PRESSURE LEVELS.
!              ---------------------------------------

!*       2.0   A BELL SHAPE FILTER.



      DO JMLOC = 1, NUMP
        JM=MYMS(JMLOC)
        IF (LMESSP) THEN
          KM=JMLOC
        ELSE
          KM=JM
        ENDIF
        DO JN = 0, NCPLM(KM)-1
          ZARG =   REAL(JN)**2/REAL(NSMAX)**2 + REAL(JM)**2/
     &     REAL(NMSMAX)**2
          ZTLUM1 = EXP(-RBELL1*ZARG/2.)
          ZTLUM2 = EXP(-RBELL2*ZARG/2.)
          ISTART = NESM0(JM)+4*JN
          IEND   = ISTART + 3
          DO INDEX = ISTART, IEND
            DO JLEV  = 1, NOPLEV

              DO JFF   = 1, NSAUX
                SPAUX(JLEV,INDEX,JFF) = SPAUX(JLEV,INDEX,JFF)*ZTLUM1
              ENDDO

              SPT(JLEV,INDEX)   = SPT(JLEV,INDEX)*ZTLUM1
              SPQ(JLEV,INDEX)   = SPQ(JLEV,INDEX)*ZTLUM1
              SPDIV(JLEV,INDEX) = SPDIV(JLEV,INDEX)*ZTLUM1

            ENDDO

            SPSP(INDEX) = SPSP(INDEX)*ZTLUM2

          ENDDO
        ENDDO
      ENDDO


!*       2.1   CODE AND WRITE OUT GEOPOTENTIAL.


      IF (LLGEOP) THEN
        CALL ESPEREESM(NFLSUR,NFLEV,SPAUX(1,1,1),ZREEB3)
        DO JLEV=1, NOPLEV
          DO JI=1,NDLON
            DO JJ=1,NDGL
              jk=((jj-1)*ndlon+ji)
              ZREEA(jk) = ZREEB3(JI+NSTAGP(JJ),JLEV)
            ENDDO
          ENDDO
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,1)
            ENDDO
            CALL EWMOVIESM('GEOPOTENTIAL',JLEV,ZFPDAT)
          ELSE
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &                  'GEOPOTENTIEL',ZREEA,.FALSE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.2   CODE AND WRITE OUT TEMPERATURE.

      IF (LLTEMP) THEN
        CALL ESPEREESM(NFLSUR,NFLEV,SPT,ZREEB3)
        DO JLEV=1, NOPLEV
          DO JI=1,NDLON
            DO JJ=1,NDGL
              jk=((jj-1)*ndlon+ji)
              ZREEA(jk) = ZREEB3(JI+NSTAGP(JJ),JLEV)
            ENDDO
          ENDDO
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPT(JLEV,JSP)
            ENDDO
            CALL EWMOVIESM('TEMPERATURE',JLEV,ZFPDAT)
          ELSE
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &                'TEMPERATURE',ZREEA,.FALSE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.3   CODE AND WRITE OUT SPECIFIC HUMIDITY.

      IF (LLSHUM) THEN
        CALL ESPEREESM(NFLSUR,NFLEV,SPQ,ZREEB3)
        DO JLEV=1, NOPLEV
          DO JI=1,NDLON
            DO JJ=1,NDGL
              jk=((jj-1)*ndlon+ji)
              ZREEA(jk) = ZREEB3(JI+NSTAGP(JJ),JLEV)
            ENDDO
          ENDDO
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPQ(JLEV,JSP)
            ENDDO
            CALL EWMOVIESM('SPECIFIC HUMIDITY',JLEV,ZFPDAT)
          ELSE
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &                  'HUMI_SPECIFIQUE',ZREEA,.FALSE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.4   CODE AND WRITE OUT VERTICAL VELOCITY.

      IF (LLVWND) THEN
        CALL ESPEREESM(NFLSUR,NFLEV,SPAUX(1,1,3),ZREEB3)
        DO JLEV=1, NOPLEV
          DO JI=1,NDLON
            DO JJ=1,NDGL
              jk=((jj-1)*ndlon+ji)
              ZREEA(jk) = ZREEB3(JI+NSTAGP(JJ),JLEV)
            ENDDO
          ENDDO
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,3)
            ENDDO
            CALL EWMOVIESM('VERTICAL VELOCITY',JLEV,ZFPDAT)
          ELSE
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &                  'VITESSE_VERTICALE',ZREEA,.FALSE.)
          ENDIF
        ENDDO
      ENDIF

!*       2.5   CODE AND WRITE OUT RELATIVE HUMIDITY.

      IF (LLRHUM) THEN
        CALL ESPEREESM(NFLSUR,NFLEV,SPAUX(1,1,2),ZREEB3)
        DO JLEV=1, NOPLEV
          DO JI=1,NDLON
            DO JJ=1,NDGL
              jk=((jj-1)*ndlon+ji)
              ZREEA(jk) = ZREEB3(JI+NSTAGP(JJ),JLEV)
            ENDDO
          ENDDO
          IF (LMOVIE) THEN
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=SPAUX(JLEV,JSP,2)
            ENDDO
            CALL EWMOVIESM('RELATIVE HUMIDITY',JLEV,ZFPDAT)
          ELSE
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &                  'HUMI_RELATIVE',ZREEA,.FALSE.)
          ENDIF
        ENDDO
      ENDIF

!*      2.6   CODE AND WRITE OUT WIND COMPONENTS

!   (PHYSICAL WIND COMPONENTS IN THE ORIGINAL ARPEGE/aladin COORDINATE SYSTEM)


      IF (LLVOR .AND. LLDIV) THEN
        CALL ESPVDUV(CDCONF,NFLSUR,NFLEV,SPVOR,SPDIV,
     &   ZUCOM,ZVCOM)
        CALL ESPEREESM(NFLSUR,NFLEV,ZUCOM,ZREEU)
        CALL ESPEREESM(NFLSUR,NFLEV,ZVCOM,ZREEV)
        IF (.NOT.LMOVIE) THEN
          DO JLEV=1, NOPLEV
            DO JI=1,NDLON
              DO JJ=1,NDGL
                jk=((jj-1)*ndlon+ji)
                ZUPHYS(jk) = ZREEU(JI+NSTAGP(JJ),JLEV)
     &           *GM(JI+NSTAGP(JJ))
                ZVPHYS(jk) = ZREEV(JI+NSTAGP(JJ),JLEV)
     &           *GM(JI+NSTAGP(JJ))
              ENDDO
            ENDDO
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &                  'WIND_U_COMPONENT',ZUPHYS,.FALSE.)
            CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &                  'WIND_V_COMPONENT',ZVPHYS,.FALSE.)
          ENDDO
        ELSE
          ZMREEU=0.
          DO JLEV=1, NOPLEV
            DO JI=1,NDLON
              DO JJ=1,NDGL
                jk=((jj-1)*ndlon+ji)
                ZMREEU(jk) = ZREEU(JI+NSTAGP(JJ),JLEV)
     &           *GM(JI+NSTAGP(JJ))
              ENDDO
            ENDDO
            CALL EREESPESM(1,1,ZSUCOM,ZMREEU)    
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=ZSUCOM(JSP)
            ENDDO
            CALL EWMOVIESM('WIND U COMPONENT',JLEV,ZFPDAT)
          ENDDO
!C
!C
          ZMREEV=0.
          DO JLEV=1, NOPLEV
            DO JI=1,NDLON
              DO JJ=1,NDGL
                jk=((jj-1)*ndlon+ji)
                ZMREEV(jk) = ZREEV(JI+NSTAGP(JJ),JLEV)
     &           *GM(JI+NSTAGP(JJ))
              ENDDO
            ENDDO
            CALL EREESPESM(1,1,ZSVCOM,ZMREEV)
            DO JSP=1,NSPEC2
              ZFPDAT(JSP)=ZSVCOM(JSP)
            ENDDO
            CALL EWMOVIESM('WIND V COMPONENT',JLEV,ZFPDAT)
          ENDDO
        ENDIF
      ENDIF

!*       2.7   CODE AND WRITE OUT MEAN SEA LEVEL PRESSURE.

      IF (LLMSLP) THEN
        CALL ESPEREESM(1,1,SPSP,ZREEB2)
        DO JI=1,NDLON
          DO JJ=1,NDGL
            jk=((jj-1)*ndlon+ji)
            ZREEA(jk) = ZREEB2(JI+NSTAGP(JJ))
          ENDDO
        ENDDO
        IF (LMOVIE) THEN
          DO JSP=1,NSPEC2
            ZFPDAT(JSP)=SPSP(JSP)
          ENDDO
          CALL EWMOVIESM('SEA PRESSURE',-1,ZFPDAT)
        ELSE
          CALL FAIENC(IREP,NPPPSH,'MSL',1,
     &     'PRESSURE',ZREEA,.FALSE.)
        ENDIF
      ENDIF

!*       2.8   CODE AND WRITE OUT SCALAR VARIABLES.

      DO JVAR=1,NFPASS
        IF (LLSCVA(JVAR)) THEN
          WRITE(UNIT=CLPAS,FMT='(''SCALAIRE.'',I1)') JVAR
          CALL ESPEREESM(NFLSUR,NFLEV,SPSV,ZREEB3)
          DO JLEV=1, NOPLEV
            DO JI=1,NDLON
              DO JJ=1,NDGL
                jk=((jj-1)*ndlon+ji)
                ZREEA(jk) = ZREEB3(JI+NSTAGP(JJ),JLEV)
              ENDDO
            ENDDO
            IF (LMOVIE) THEN
! NOT IMPLEMENTED
            ELSE
              CALL FAIENC(IREP,NPPPSH,'P',MPLEV(JLEV),
     &         CLPAS,ZREEA,.FALSE.)
            ENDIF
          ENDDO
        ENDIF
      ENDDO


!--------------------------------------------------------------------
!*    6.0- WRITE ON FILE MODERN DYN. MET. POST-PROCESSED FIELDS



!     some print out first
      IF ( LMDYPP .AND. LWPDYDI .AND. NCOMPDY.GT.0 ) THEN
        CALL PP2DIOD
      ENDIF

      IF ( LMDYPP .AND. LWPDYPP ) THEN

        IF ( NCOMPDY.EQ.0 ) THEN
          WRITE (NULOUT,*) ' '
          WRITE (NULOUT,*) ' WR-pp - 2D DYN. MET FIELDS : ',
     &     ' THEY SHOULD GO ON FILE BUT HAVE NOT BEEN COMPUTED '
          WRITE (NULOUT,*) ' '

        ELSE
          WRITE (NULOUT,*) ' '
          WRITE (NULOUT,*) ' WRpp - 2D DYN MET FIELDS TO BE WRITTEN'
          WRITE (NULOUT,*) ' COMPUTED AT TIME STEP ',NDYLSTP
          WRITE (NULOUT,*) ' CURRENT STEP : ',NSTEP
          WRITE (NULOUT,*) ' '

          IF (LMOVIE) THEN
! NOT IMPLEMENTED
          ELSEIF ( LFDBOP ) THEN
!  NOT IMPLEMENTED
          ELSE
            LLPOLE = LRPOLE .AND. NDGSA.LE.0
            IF ( LLPOLE ) THEN
              WRITE (NULOUT,*) ' POLES ARE WRITTEN '
              IDEB = 0
              IFIN = NDGL + 1
            ELSE
              WRITE (NULOUT,*) ' POLES ARE COMPUTED AND WRITTEN '
              IDEB = 1
              IFIN = NDGL
            ENDIF

            DO JFDY = 1, NFPPYU

              IF ( LLPOLE ) THEN
                INDEX = 0
              ELSE
                INDEX = NLOEN(1)
                ZXPDY1 = 0.
                ZXPDY2 = 0.
                DO JLON = 1, NLOEN(1)
                  ZXPDY1 = ZXPDY1 + XPPMDY(JLON+NSTAGP(1),JFDY)/NLOEN(1)
                  ZXPDY2 = ZXPDY2 + XPPMDY(JLON+NSTAGP(NDGL),JFDY)/
     &             NLOEN(1)
                ENDDO
              ENDIF

              DO JGL = IDEB, IFIN
                DO JLON = 1, NLOEN(JGL)
                  ZREAL(INDEX+JLON) = XPPMDY(JLON+NSTAGP(JGL),JFDY)
                ENDDO
                INDEX = INDEX + NLOEN(JGL)
              ENDDO
              IF ( .NOT.LLPOLE ) THEN
                DO JLON = 1, NLOEN(1)
                  ZREAL(JLON) = ZXPDY1
                  ZREAL(INDEX+JLON) = ZXPDY2
                ENDDO
              ENDIF

              IFLD = NPDYRQ( JFDY )
              WRITE (NULOUT,*) ' WRITE FIELD ',JFDY,' : ',
     &         CILIPDY(IFLD)
              CALL FAIENC (IREP,NPPPSH,'DM2D',1,CILIPDY(IFLD),
     &         ZREAL,.FALSE.)

            ENDDO
          ENDIF
        ENDIF

      ENDIF

!     ------------------------------------------------------------------

!*       3.    CLOSE  FILES.
!              -------------

      IF (LMOVIE) THEN
! NOTHING TO DO
      ELSE
        IF (LRFILAF) THEN
          CALL LFILAF(IREP,NPPPSH,.FALSE.)
        ENDIF
        CALL FAIRME(IREP,NPPPSH,'UNKNOWN')
      ENDIF 

      IF (NSTEP.GE.0) THEN
        OPEN (UNIT=NULFPOS,FILE=CFPNCF,FORM='FORMATTED')
        REWIND(NULFPOS)
        WRITE(CLINC,'(I4.4)') IINC
        WRITE(NULFPOS,'(A4)') CLINC
        CLOSE(UNIT=NULFPOS,STATUS='KEEP')
      ENDIF
!     ------------------------------------------------------------------

      RETURN
      END SUBROUTINE EWRPLPPSM
