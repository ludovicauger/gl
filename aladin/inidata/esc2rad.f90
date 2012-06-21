      SUBROUTINE ESC2RAD(KTIMLEV,LDIO,KDGL,KFIELDS,PLSGA,KPROMA)


!**** *ESC2RAD* - Write in Large scale gridpoint array ( I/O file or buffer)

!     Purpose : Write in Large scale gridpoint array ( I/O file or buffer)
!     -------   Project linearly in time the sensitivity to the Large Scale
!                forcing that is stored in PLSGA
!
!               Funny enough, this "time"-projection of the instantaneous
!               gradient with respect to the lateral boundaries is not
!               recommended in the Gustafsson paper (without much details).
!               It is however proposed as a convenient bypass for the adjoint
!               LBC formulation.
!               This routine therefore provides new values for the LBC
!               gradients on the Intermediate and Extension zones at
!               every timestep, BUT these gradients are defined for the
!               two coupling times in the model. Thus, the routine provides
!               gradients for 24, 18, 12, 6, 0 if the adjoint is run over
!               a 24 hour trajectory with a 6 hourly coupling.

!** Interface :
!   ----------
!              *CALL* *ESC2RAD(....)
!              Explicit arguments :
!              -------------------
!                       KTIMLEV - 0 or 1 if called from time t0 or t1 resp.
!                       LDIO - .TRUE. if I/O Scheme         (input)
!                       KDGL  - first y of packet            (input)
!                       KFIELDS - number of horizontal fields in PLSGA (input)
!                       PLSGA -  "local to a task" array (output)
!                       KPROMA - grid point buffer size
!
!              Implicit arguments :  A few ...
!              -------------------
!     Method.
!     ------
!     Externals. None
!     ---------
!     Reference.
!     ---------
!     Gustafsson et al.: "Sensitivity of forecast errors to initial and
!                         lateral boundary conditions"
!     in Tellus, vol. 50A, pp 167-185, 1998
!     Author.
!     ------
!        C. Fischer  *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 98-11-19
!                   after the cleaned esc2r from cycle AL09
!----------------------------------------------------------------------

      USE YOMLUN   , ONLY : NULOUT
      USE YOMDIM   , ONLY : NDGSAL
      USE YEMCT3   , ONLY : EWB1     ,EWB2     ,LESWLS
      USE YOMCT0   , ONLY : NCONF
      USE YEMGT3B  , ONLY : NBZONLW  ,NBZONLE  ,NELOEN   ,NBZONC   ,
     &            NEDLST   ,GT3BUF
      USE YEMDYN   , ONLY : NEFRCL
      USE YOMDYN   , ONLY : TSTEP
      USE YOMINI   , ONLY : LBIAS
      USE YEMCT0   , ONLY : LQCPL

      IMPLICIT LOGICAL(L)

      REAL PLSGA(KPROMA,KFIELDS)

!----------------------------------------------------------------------

!*     1. Initialize
!        -----------

      IGT3=0
      ICST=0
      IROF=0

!----------------------------------------------------------------------

!*     2. Copy into gridpoint buffer
!        --------------------------


      IF ( NCONF.NE.701 ) THEN
        IF (LQCPL) THEN
          IF (KTIMLEV.EQ.0)THEN
            ZWB2=EWB2
          ELSE
            IF (TSTEP.GT.0.0) THEN
              ZWB2=EWB2+1
            ELSE
              ZWB2=EWB2-1
            ENDIF
          ENDIF
          ZWB1=ZWB2**2
        ELSE
          IF (KTIMLEV.EQ.0) THEN
            ZWB1=EWB1
            ZWB2=EWB2
          ELSE
!        *** KTIMLEV = 1 ***
            IF (TSTEP.GT.0.0) THEN
              ZINC=1./REAL(NEFRCL)
            ELSE
              ZINC=-1./REAL(NEFRCL)
            ENDIF
!ms
!ms  IF INCREMENTAL DFI => extrapolation forward => ZINC vice versa
!ms
            IF (LBIAS) ZINC=-1.*ZINC
!ms
            ZWB1=EWB1-ZINC
            ZWB2=EWB2+ZINC
          ENDIF
        ENDIF
      ENDIF

      IGT3=0
      DO JGL=NDGSAL,KDGL-1
        DO JJ=1,NBZONLW(JGL)
          IGT3=IGT3+1
        ENDDO
        DO JJ=1,NBZONLE(JGL)
          IGT3=IGT3+1
        ENDDO
        DO JJ=1,NELOEN(JGL)
          IGT3=IGT3+1
        ENDDO
      ENDDO
      IGT3=IGT3*KFIELDS

      IF (.NOT.LDIO) THEN
        IF (LQCPL) THEN
          ISTART =NEDLST*KFIELDS
        ELSE
          IF (LESWLS) THEN
            ISTART1=NEDLST*KFIELDS
            ISTART2=0
          ELSE
            ISTART2=NEDLST*KFIELDS
            ISTART1=0
          ENDIF
        ENDIF

        DO JFLD=1,KFIELDS
          DO JJ=1,NBZONLW(KDGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN
              GT3BUF(ISTART2+ICST+IGT3)=PLSGA(IROF,JFLD)
            ELSE
              if (LQCPL) THEN
                GT3BUF(ISTART+ICST+IGT3)=ZWB1*PLSGA(IROF,JFLD)
                GT3BUF(2*ISTART+ICST+IGT3)=ZWB2*PLSGA(IROF,JFLD)
                GT3BUF(ICST+IGT3)=PLSGA(IROF,JFLD)
              ELSE
                GT3BUF(ISTART1+ICST+IGT3)=ZWB1*PLSGA(IROF,JFLD)
                GT3BUF(ISTART2+ICST+IGT3)=ZWB2*PLSGA(IROF,JFLD)
              ENDIF
            ENDIF
          ENDDO
!cf
          DO JJ=1,NBZONLE(KDGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN
              GT3BUF(ISTART2+ICST+IGT3)=PLSGA(IROF,JFLD)
            ELSE
              IF (LQCPL) THEN
                GT3BUF(ISTART+ICST+IGT3)=ZWB1*PLSGA(IROF,JFLD)
                GT3BUF(2*ISTART+ICST+IGT3)=ZWB2*PLSGA(IROF,JFLD)
                GT3BUF(ICST+IGT3)=PLSGA(IROF,JFLD)
              ELSE
                GT3BUF(ISTART1+ICST+IGT3)=ZWB1*PLSGA(IROF,JFLD)
                GT3BUF(ISTART2+ICST+IGT3)=ZWB2*PLSGA(IROF,JFLD)
              ENDIF
            ENDIF
          ENDDO
          DO JJ=1,NELOEN(KDGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN
              GT3BUF(ISTART2+ICST+IGT3)=PLSGA(IROF,JFLD)
            ELSE
              IF (LQCPL) THEN
                GT3BUF(ISTART+ICST+IGT3)=ZWB1*PLSGA(IROF,JFLD)
                GT3BUF(2*ISTART+ICST+IGT3)=ZWB2*PLSGA(IROF,JFLD)
                GT3BUF(ICST+IGT3)=PLSGA(IROF,JFLD)
              ELSE
                GT3BUF(ISTART1+ICST+IGT3)=ZWB1*PLSGA(IROF,JFLD)
                GT3BUF(ISTART2+ICST+IGT3)=ZWB2*PLSGA(IROF,JFLD)
              ENDIF
            ENDIF
          ENDDO
          IROF=0
        ENDDO
        ICST=IGT3
      ELSE

        WRITE(NULOUT,*) ' LDIO = TRUE IS NOT IMPLEMENTED IN ',
     &   'ESC2RAD  --  CHECK YOUR LEIOLS NAMELIST PARAMETER'
        CALL ABOR1('ESC2RAD: NO IO ON LARGE SCALE FIELDS')

      ENDIF

      RETURN
      END SUBROUTINE ESC2RAD
