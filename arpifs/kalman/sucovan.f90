      SUBROUTINE SUCOVAN(PATSPE)

!**** *SUCOVAN*  - Build vorticity covariance matrix from gdpt z500 stderr

!     Purpose.
!     --------
!           Initialize the Kalman Filter

!**   Interface.
!     ----------
!        *CALL* *SUCOVAN(PATSPE:input)

!     Explicit arguments :
!     --------------------
!        PATSPE: estimate the correlation attenuation in spectral space

!     Implicit arguments :
!     --------------------
!        input: sig-z500 (binary data) from file in NFCER0
!        input: RADINIT,NFITVAR parameters from common YOMKAL
!        output: RCOVK matrix

!     Method.
!     -------
!       Iterative with constraint on correlations
!        a.Read gdpt sigma field from file
!        b.Compute gaussian correlation for Psi for one longitude
!        c.Expand into full matrix using gdpt sigma field
!        d.Convert into spectral space using COVRESP
!        e.Check resulting stddev using COVSPRE
!        f.Iterize using fixed point algorithm on input stdev
!        g.Check resulting correlations


!     Externals.
!     ----------
!        COVRESP,COVSPRE,COVANG,BALAD

!     Reference.
!     ----------
!        METEO-FRANCE/GMAP internal documentation

!     Author.
!     -------
!        Francois Bouttier *Meteo-France*

!     Modifications.
!     --------------
!        Original : 92-04-07 Francois Bouttier
!        Modified 94-09-06 F.Bouttier    update interface with BALAD
!        Modified 95-06-06 L. Isaksen - Reordering of spectral arrays
!     ------------------------------------------------------------------

      USE YOMDIM   , ONLY : NDGL     ,NDLON    ,NSMAX    ,NSEFRE
      USE YOMLUN   , ONLY : NULOUT   ,NULUSR2  ,NULUSR5
      USE YOMCVA   , ONLY : RCOVK
      USE YOMKAL   , ONLY : RADINIT  ,NFITVAR
      USE YOMLAP   , ONLY : NASN0    ,RLAPDI
      USE YOMCST   , ONLY : ROMEGA   ,RA       ,RG
      USE YOMGC    , ONLY : GEMU
      USE YOMGEM   , ONLY : NSTAGP

      IMPLICIT LOGICAL(L)
      REAL ZFIT(NDLON,NDGL),ZCHA(NDLON,NDGL)
      REAL ZIN(NDLON,NDGL),ZPSI(NDLON,NDGL),ZOUT(NDLON,NDGL)
      REAL ZCOR(NDLON,NDGL,NDGL)
      REAL ZPDG(NDLON,NDGL,NDLON,NDGL)
      REAL Z500(NSEFRE),ZVOR(NSEFRE)
!     ------------------------------------------------------------------

!*      1. Initializations.
!          ----------------

      WRITE(NULOUT,*) 'SUCOVAN : SETUP THE SPECTRAL COV MATRIX'
      WRITE(NULOUT,*) 'FOLLOWING SPECIFIED HEIGHT ERROR FIELD'
      IF (NFITVAR.GT.1) THEN
        WRITE(NULOUT,*) ' An improved fitting of the spectral matrix'
        WRITE(NULOUT,*)'will be performed using ',NFITVAR,' iterations'
      ENDIF
      ITER=0

!         1.1 Read the binary field

      WRITE(NULOUT,*)'Reading jdate,NDLONxNDGL field in file ERRINI000'
      OPEN(NULUSR2,FILE='ERRINI000',FORM='UNFORMATTED')
      READ(NULUSR2) IDATE
      READ(NULUSR2) ZFIT
      CLOSE(NULUSR2)
      WRITE(NULOUT,*) 'Read is ok : jdate=',IDATE
      WRITE(NULOUT,*) 'Sample of the read field :'
      DO JGL=1,10
        WRITE(NULOUT,111) (ZFIT(JJ,JGL),JJ=1,8)
111     FORMAT(1X,8E9.2)
      ENDDO
      WRITE(NULOUT,*) ' '

!         1.2 Initialize first-guess std dev field for recurrence

      DO JLON=1,NDLON
        DO JGL=1,NDGL
          ZIN(JLON,JGL)=ZFIT(JLON,JGL)
        ENDDO
      ENDDO

!*      2. Build correlation matrix for one longitude
!          ------------------------------------------

      DO JLON=1,NDLON
        DO JGL1=1,NDGL
          DO JGL2=1,NDGL
            CALL COVANG(1,JGL1,JLON,JGL2,ZCOSA)
            ZDIST=RA*ACOS(ZCOSA)
!           Compensate for subsequent spectral damping
            ZCOR(JLON,JGL1,JGL2)=
     &            EXP(-(ZDIST*ZDIST)/(2.*RADINIT*RADINIT))/PATSPE
          ENDDO
        ENDDO
      ENDDO

!*      3. Expand into gridpoint correlation matrix ZPDG
!          ---------------------------------------------

 301  CONTINUE
      WRITE(NULOUT,*) 'ITERATION NO.',ITER+1
      DO JLON1=1,NDLON
        DO JGL1=1,NDGL
          DO JLON2=1,NDLON
            DO JGL2=1,NDGL
              ZPDG(JLON1,JGL1,JLON2,JGL2)=ZCOR(IABS(JLON1-JLON2)+1,
     &             JGL1,JGL2)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!*      4. Multiply by gdpt stdev streamfunction field from ZIN
!          -------------------------------------------------------

!         4.1 Convert ZIN into Psi500 using g & modified Coriolis factor

      DO J1=1,NDGL
        ZF=2.*ROMEGA*MAX(ABS(GEMU(1+NSTAGP(J1))),.5)
        DO J2=1,NDLON
          ZPSI(J2,J1)=ZIN(J2,J1)*RG/ZF
        ENDDO
      ENDDO

!         4.2 Multiply correlation by standard error

      DO J1=1,NDLON
        DO J2=1,NDGL
          DO J3=1,NDLON
            DO J4=1,NDGL
              ZPDG(J1,J2,J3,J4)=ZPDG(J1,J2,J3,J4)*ZPSI(J1,J2)*ZPSI(J3,
     &             J4)
            ENDDO
          ENDDO
        ENDDO
      ENDDO

!*      5. Convert into spectral vorticity
!          -------------------------------

!         5.1 Into spectral space

      CALL COVRESP(ZPDG)

!         5.2 Into vorticity

      DO JN=0,NSMAX
        DO JM=-JN,JN
          DO JJ=1,NSEFRE
            RCOVK(NASN0(JN)+JM,JJ)=RCOVK(NASN0(JN)+JM,JJ)*RLAPDI(JN)
            RCOVK(JJ,NASN0(JN)+JM)=RCOVK(JJ,NASN0(JN)+JM)*RLAPDI(JN)
          ENDDO
        ENDDO
      ENDDO

!         5.3 Save matrix on disk if it is the last iteration

      IF (ITER.EQ.NFITVAR-1) THEN
        WRITE(NULOUT,*) 'SAVING RCOVK ON NULUSR5 BEFORE LAST CHECK...'
        CLOSE(NULUSR5)
        OPEN(NULUSR5,FORM='UNFORMATTED')
        WRITE(NULUSR5) RCOVK
      ENDIF

!*      6. Check resulting gdpt variances ZOUT using balance
!          -------------------------------------------------

!          6.1 Into z500 space with matrix balance

      DO J1=1,NSEFRE
        DO J2=1,NSEFRE
          ZVOR(J2)=RCOVK(J1,J2)
        ENDDO
        CALL BALAD(.FALSE.,1./RG,1,NSMAX,NASN0,NSEFRE,ZVOR,Z500)
        DO J2=1,NSEFRE
          RCOVK(J1,J2)=Z500(J2)
        ENDDO
      ENDDO

      DO J1=1,NSEFRE
        DO J2=1,NSEFRE
          ZVOR(J2)=RCOVK(J2,J1)
        ENDDO
        CALL BALAD(.FALSE.,1./RG,1,NSMAX,NASN0,NSEFRE,ZVOR,Z500)
        DO J2=1,NSEFRE
          RCOVK(J2,J1)=Z500(J2)
        ENDDO
      ENDDO

!          6.2 Into gridpoint space

      CALL COVSPRE(ZPDG)

!          6.3 Check the actual standard deviations

      DO JLON=1,NDLON
        DO JGL=1,NDGL
          ZOUT(JLON,JGL)=SQRT(ZPDG(JLON,JGL,JLON,JGL))
        ENDDO
      ENDDO
      ZMEA=0.
      ZMX=0.
      DO J1=1,NDLON
        DO J2=1,NDGL
          ZDEL=ABS(ZFIT(J1,J2)-ZOUT(J1,J2))
          ZMEA=ZMEA+ZDEL
          IF (ZDEL.GT.ZMX) ZMX=ZDEL
        ENDDO
      ENDDO
      WRITE(NULOUT,*) 'CHECK STDEV ACCURACY :'
      WRITE(NULOUT,*) '  MEAN ERROR : ',ZMEA/REAL(NDLON*NDGL)
      WRITE(NULOUT,*) '  MAX ERROR : ',ZMX

!     7. Iterize for more accuracy : add the missing stderror to ZIN

      ITER=ITER+1
      IF (ITER.LT.NFITVAR) THEN
        DO J1=1,NDLON
          DO J2=1,NDGL
            ZIN(J1,J2)=ZIN(J1,J2)+(ZFIT(J1,J2)-ZOUT(J1,J2))
          ENDDO
        ENDDO
        GOTO 301
      ENDIF

!       7.5 Retrieve matrix from disk

      WRITE(NULOUT,*) 'RECOVERING PREVIOUS RCOVK FROM NULUSR5'
      REWIND(NULUSR5)
      READ(NULUSR5) RCOVK
      CLOSE(NULUSR5)

!      8. Correlations check : find most non-gaussian correl

      ZMAX=0.
      JX1=1
      JX2=1
      DO J1=1,NDLON
        DO J2=1,NDGL
          ZCHA(J1,J2)=0.
          DO JLON=1,NDLON
            DO JGL=1,NDGL
              ZCO=ZPDG(JLON,JGL,J1,J2)/(ZOUT(JLON,JGL)*ZOUT(J1,J2))
              ZCHA(J1,J2)=ZCHA(J1,J2)+ABS(ZCOR(ABS(JLON-J1),JGL,J2)-ZCO)
            ENDDO
          ENDDO
          ZCHA(J1,J2)=ZCHA(J1,J2)/REAL(NDLON*NDGL)
          IF (ZCHA(J1,J2).GT.ZMAX) THEN
            ZMAX=ZCHA(J1,J2)
            JX1=J1
            JX2=J2
          ENDIF
        ENDDO
      ENDDO
      WRITE(NULOUT,*) 'MOST DIFFERENT CORREL FOUND AT ',JX1,':',JX2
      WRITE(NULOUT,*) 'WITH GREATEST DIFFERENCE =',ZCHA(JX1,JX2)

!       9. The End

      WRITE(NULOUT,*) 'RCOVK HAS BEEN SET UP AS COVARIANCE MATRIX'
      RETURN
      END SUBROUTINE SUCOVAN
