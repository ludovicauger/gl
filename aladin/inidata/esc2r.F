      SUBROUTINE ESC2R(KTIMLEV,LDIO,KDGL,KFIELDS,PLSGA,KPROMA)


!**** *ESC2R* - Read in Large scale gridpoint array from I/O file or buffer

!     Purpose : Read in Large scale gridpoint array from I/O file or buffer
!     -------   Interpolate lineary in time, and put in "local to a task"
!                array  PLSGA.

!** Interface :
!   ----------
!              *CALL* *ESC2R(....)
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
!     Documentation of ARPEGE/ALADIN
!     Author.
!     ------
!        V. Ducrocq  *CNRM/GMAP*  METEO-FRANCE

!     Modifications.
!     -------------
!        Original : 92-04-16
!          G. Radnoti: 94-01-14 including linear interpolation to time t1
!          V. Ivanovici: 94-06-23 corection of the wights for the backward
!                                 integration during DFI
!          Modified : 95-06-03  F90-LD
!          Modified : 96-06-11  L.D. ->AL06
!ms        Modified : 97-05-??  M.Siroka : incremental DFI for LELAM
!          Modified : 97-09-05  D.Dvorak -> quadratic interpolation of LBC
!          Modified : 98-11-19  C.Fischer: cleaning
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
      PLSGA=0.
      ICST=0
      IROF=0

!----------------------------------------------------------------------

!*     2. Copy from gridpoint buffer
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
              PLSGA(IROF,JFLD)=GT3BUF(ISTART2+ICST+IGT3)
            ELSE
              if (LQCPL) THEN
                PLSGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART+ICST+IGT3)
     &           +ZWB2*GT3BUF(2*ISTART+ICST+IGT3)+GT3BUF(ICST+IGT3)
              ELSE
                PLSGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART1+ICST+IGT3)+
     &           ZWB2*GT3BUF(ISTART2+ICST+IGT3)
              ENDIF
            ENDIF
          ENDDO
          DO JJ=1,NBZONC(KDGL)
            IROF=IROF+1
            PLSGA(IROF,JFLD)=0.
          ENDDO
          DO JJ=1,NBZONLE(KDGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN
              PLSGA(IROF,JFLD)=GT3BUF(ISTART2+ICST+IGT3)
            ELSE
              IF (LQCPL) THEN
                PLSGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART+ICST+IGT3)
     &           +ZWB2*GT3BUF(2*ISTART+ICST+IGT3)+GT3BUF(ICST+IGT3)
              ELSE
                PLSGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART1+ICST+IGT3)+
     &           ZWB2*GT3BUF(ISTART2+ICST+IGT3)
              ENDIF
            ENDIF
          ENDDO 
          DO JJ=1,NELOEN(KDGL)
            IGT3=IGT3+1
            IROF=IROF+1
            IF ( NCONF.EQ.701 ) THEN 
              PLSGA(IROF,JFLD)=GT3BUF(ISTART2+ICST+IGT3)
            ELSE
              IF (LQCPL) THEN
                PLSGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART+ICST+IGT3)
     &           +ZWB2*GT3BUF(2*ISTART+ICST+IGT3)+GT3BUF(ICST+IGT3)
              ELSE
                PLSGA(IROF,JFLD)=ZWB1*GT3BUF(ISTART1+ICST+IGT3)+
     &           ZWB2*GT3BUF(ISTART2+ICST+IGT3)
              ENDIF
            ENDIF
          ENDDO
          IROF=0
        ENDDO
        ICST=IGT3
      ELSE

        WRITE(NULOUT,*) ' LDIO = TRUE IS NOT IMPLEMENTED IN ',
     &   'ESC2R  --  CHECK YOUR LEIOLS NAMELIST PARAMETER'
        CALL ABOR1('ESC2R: NO IO ON LARGE SCALE FIELDS')

      ENDIF

      RETURN
      END SUBROUTINE ESC2R
